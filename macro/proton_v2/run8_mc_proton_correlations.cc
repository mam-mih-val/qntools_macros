//
// Created by Misha on 3/7/2023.
//

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <exception>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <TFileCollection.h>
#include <TGeoManager.h>
#include <TGeoMatrix.h>
#include <TGeoNode.h>
#include <THashList.h>
#include <TString.h>

#include <DataContainer.hpp>
#include <QnDataFrame.hpp>
#include "correlation_helper.h"
#include "bmn_env.h"
#include "vector_generators.h"
#include "corrections.h"

namespace {

struct FhcalModulePosition {
  double x{};
  double y{};
  double z{};
};

// Read the FHCAL module centres in the global (cave) frame.
//
// The original modulePos helper in convertBmn_run8.C uses the local
// translation of each module inside the FHCAL mother volume.  If the
// FHCAL face is tilted, that local translation does not describe the
// actual azimuthal position seen from the interaction point.  Here the
// global matrix of the module container is combined with the local
// module matrix, so the returned x/y are the global module centres.
std::vector<FhcalModulePosition> read_fhcal_global_positions(
    const std::string& geometry_file,
    const std::string& detector_tag = "fhcal" ){
  auto* geo = TGeoManager::Import( geometry_file.c_str(), "FAIRGeom" );
  if( !geo )
    throw std::runtime_error( "Cannot read geometry file: " + geometry_file );

  auto* cave = geo->GetTopNode();
  if( !cave )
    throw std::runtime_error( "No top node in geometry file: " + geometry_file );

  TString path = "/";
  path += cave->GetName();

  TGeoNode* detector = nullptr;
  for( int i=0; i<cave->GetNdaughters(); ++i ){
    auto* daughter = cave->GetDaughter( i );
    TString name = daughter->GetName();
    name.ToLower();
    if( name.Contains( detector_tag.c_str() ) ){
      detector = daughter;
      break;
    }
  }
  if( !detector )
    throw std::runtime_error( "No FHCAL detector node in geometry file" );
  path += "/";
  path += detector->GetName();

  if( detector->GetNdaughters() < 1 )
    throw std::runtime_error( "FHCAL detector node has no daughters" );
  detector = detector->GetDaughter( 0 );
  path += "/";
  path += detector->GetName();

  TString detector_name = detector->GetName();
  if( detector_name.Contains( "box" ) ){
    if( detector->GetNdaughters() < 1 )
      throw std::runtime_error( "FHCAL box node has no daughters" );
    detector = detector->GetDaughter( detector->GetNdaughters() - 1 );
    path += "/";
    path += detector->GetName();
  }

  if( !geo->cd( path ) )
    throw std::runtime_error( "Cannot navigate to FHCAL module container" );
  const TGeoHMatrix mother_global = *geo->GetCurrentMatrix();

  std::map<int, FhcalModulePosition> positions;
  for( int i=0; i<detector->GetNdaughters(); ++i ){
    auto* daughter = detector->GetDaughter( i );
    TGeoHMatrix global = mother_global;
    global.Multiply( daughter->GetMatrix() );
    const auto* translation = global.GetTranslation();
    positions[daughter->GetNumber()] =
      { translation[0], translation[1], translation[2] };
  }

  geo->GetListOfVolumes()->Delete();
  geo->GetListOfShapes()->Delete();
  delete geo;

  const auto max_id = positions.empty() ? 0 : positions.rbegin()->first;
  std::vector<FhcalModulePosition> result( max_id );
  for( const auto& [id, position] : positions ){
    if( id > 0 && static_cast<size_t>( id ) <= result.size() )
      result.at( id - 1 ) = position;
  }
  return result;
}

struct FhcalModuleSet {
  std::string subevent;
  std::string label;
  double fraction{};
  std::vector<int> modules;
};

std::vector<int> sample_modules(
    const std::vector<int>& modules, double fraction, std::mt19937& rng ){
  if( fraction >= 1.0 )
    return modules;
  const auto n = std::max<int>(
    1, static_cast<int>( std::lround( fraction * modules.size() ) ) );
  auto sampled = modules;
  std::shuffle( sampled.begin(), sampled.end(), rng );
  sampled.resize( n );
  std::sort( sampled.begin(), sampled.end() );
  return sampled;
}

}  // namespace

void run8_mc_proton_correlations( std::string list, std::string str_effieciency_file, std::string str_calib_file,
                                  std::string str_geometry_file = "/home/mikhail/qntools_macros/geometry/full_geometry.root" ){

  std::cout << "starting execution" << std::endl;

  constexpr size_t NHARM = 8;
  constexpr size_t Q_NHARM = 1;

  const auto l = double{ 5e-2 };
  auto harmonics = std::vector<size_t>(NHARM);
  auto harmonics_q = std::vector<size_t>(Q_NHARM);
  
  std::iota( harmonics.begin(), harmonics.end(), 1 );
  std::iota( harmonics_q.begin(), harmonics_q.end(), 1 );

  auto f1_mod = std::vector<int>(10);
  std::iota( f1_mod.begin(), f1_mod.end(), 45 );
  auto f2_mod = std::vector<int>(34);
  std::iota( f2_mod.begin(), f2_mod.end(), 1 );
  auto f3_mod = std::vector<int>(10);
  std::iota( f3_mod.begin(), f3_mod.end(), 35 );

  const std::vector<std::pair<std::string, std::vector<int>>> subevents{
    { "F1", f1_mod },
    { "F2", f2_mod },
    { "F3", f3_mod },
  };
  const std::vector<std::pair<std::string, double>> fractions{
    { "f025", 0.25 },
    { "f050", 0.50 },
    { "f075", 0.75 },
    { "f100", 1.00 },
  };

  std::mt19937 rng( 42 );
  auto module_sets = std::vector<FhcalModuleSet>{};
  for( const auto& [subevent, modules] : subevents ){
    for( const auto& [label, fraction] : fractions ){
      module_sets.push_back( {
        subevent, label, fraction,
        sample_modules( modules, fraction, rng )
      } );
    }
  }

  // Use the global FHCAL module centres for the azimuthal angles.  The
  // fhcalModX/Y columns from the input tree are local coordinates; they
  // do not account for a tilt/translation of the FHCAL face.
  const auto fhcal_geometry = read_fhcal_global_positions( str_geometry_file, "fhcal" );
  std::vector<float> fhcal_geo_x( fhcal_geometry.size() + 1, 0.f );
  std::vector<float> fhcal_geo_y( fhcal_geometry.size() + 1, 0.f );
  for( size_t i=0; i<fhcal_geometry.size(); ++i ){
    fhcal_geo_x[i+1] = fhcal_geometry[i].x;
    fhcal_geo_y[i+1] = fhcal_geometry[i].y;
  }
  std::cout << "Read " << fhcal_geometry.size()
            << " FHCAL module positions from " << str_geometry_file << std::endl;

  std::unique_ptr<TFile> effieciency_file{TFile::Open( str_effieciency_file.c_str(), "READ" )};
  TH2* efficiency_histo{nullptr};
  
  effieciency_file->GetObject("h2_efficiency_2212_good", efficiency_histo);
  if( !efficiency_histo )
    std::cerr << "Warning: No was found in file " << str_effieciency_file << "\n";

  std::string treename = "t";
  TFileCollection collection( "collection", "", list.c_str() );
  auto* chain = new TChain( treename.c_str() );
  chain->AddFileInfoList( collection.GetList() );
  ROOT::RDataFrame d( *chain );
  std::cout << "Preparing the RDF" << std::endl;
  
  auto dd = GenerateBmnExtendedTreeMC(d, efficiency_histo);

  auto sampled_d = Qn::Correlation::Resample(dd, 100);

  const auto fhcal_geo_component = []( const std::vector<float>& values ){
    return [values]( const ROOT::VecOps::RVec<int>& module_ids ){
      auto result = ROOT::VecOps::RVec<float>( module_ids.size(), 0.f );
      for( size_t i=0; i<module_ids.size(); ++i ){
        const auto id = module_ids[i];
        if( id > 0 && static_cast<size_t>( id ) < values.size() )
          result[i] = values[id];
      }
      return result;
    };
  };
  sampled_d = sampled_d.Define( "fhcalModX_geo", fhcal_geo_component( fhcal_geo_x ), { "fhcalModId" } );
  sampled_d = sampled_d.Define( "fhcalModY_geo", fhcal_geo_component( fhcal_geo_y ), { "fhcalModId" } );

  sampled_d = sampled_d.Define( "F1w", fhcal_weight_generator(f1_mod), { "fhcalModId", "fhcalModE" } );
  sampled_d = sampled_d.Define( "F2w", fhcal_weight_generator(f2_mod), { "fhcalModId", "fhcalModE" } );
  sampled_d = sampled_d.Define( "F3w", fhcal_weight_generator(f3_mod), { "fhcalModId", "fhcalModE" } );

  sampled_d = sampled_d.Define( "F1phi", subevent_centered_phi(f1_mod), { "fhcalModId", "fhcalModX_geo", "fhcalModY_geo" } );
  sampled_d = sampled_d.Define( "F2phi", subevent_centered_phi(f2_mod), { "fhcalModId", "fhcalModX_geo", "fhcalModY_geo" } );
  sampled_d = sampled_d.Define( "F3phi", subevent_centered_phi(f3_mod), { "fhcalModId", "fhcalModX_geo", "fhcalModY_geo" } );

  for( const auto& set : module_sets ){
    const auto name = set.subevent + "_" + set.label;
    sampled_d = sampled_d.Define(
      name + "w", fhcal_weight_generator( set.modules ),
      { "fhcalModId", "fhcalModE" } );
    sampled_d = sampled_d.Define(
      name + "phi", subevent_centered_phi( set.modules ),
      { "fhcalModId", "fhcalModX_geo", "fhcalModY_geo" } );
  }

  DefineVector( sampled_d, "ini_F1", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"F1phi", "F1w"} );
  DefineVector( sampled_d, "ini_F2", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"F2phi", "F2w"} );
  DefineVector( sampled_d, "ini_F3", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"F3phi", "F3w"} );

  for( const auto& set : module_sets ){
    const auto name = set.subevent + "_" + set.label;
    DefineVector( sampled_d, "ini_" + name,
      q_vector< std::vector<float>, std::vector<double> >( harmonics_q ),
      { name + "phi", name + "w" } );
  }
  
  DefineVector( sampled_d, "ini_Tpos", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"trPhi", "trTposW"} );
  DefineVector( sampled_d, "ini_Tneg", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"trPhi", "trTnegW"} );

  DefineVector(sampled_d, "ini_proton", u_vector< std::vector<float> >( harmonics ), std::vector<std::string>{"trPhi"s} );
  DefineVector( sampled_d, "psi_rp", psi_rp_vector< double >( harmonics ), std::vector<std::string>{"psiRP"s} );

  auto calib_file = std::unique_ptr<TFile, std::function<void(TFile*)> >{ TFile::Open( str_calib_file.c_str(), "READ"), [](auto f){ f->Close(); } };
  auto [vec_pca_mean, vec_pca_cov] = ReadMeanCov<NHARM>("proton", calib_file.get());
  auto p_pca_container = MakeCorrectionContainer<NHARM>( vec_pca_mean, vec_pca_cov, PrincipalComponents<NHARM>{}, 0.99 );
  auto p_pca_builder = CorrectorBuilder<NHARM>( p_pca_container );
  sampled_d = sampled_d.Define( "pca_proton", p_pca_builder.IssueUVectorCorrector<uvector_t, float, ROOT::VecOps::RVec<float>, ROOT::VecOps::RVec<float> >(), { "ini_proton", "centrality", "trProtonY", "trPt" } );

  auto [vec_f1_mean, vec_f1_cov] = ReadMeanCov<2*Q_NHARM>("F1", calib_file.get());
  auto f1_correction_container = MakeCorrectionContainer<Q_NHARM>( vec_f1_mean, vec_f1_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto f1_corr_builder = CorrectorBuilder<Q_NHARM>( f1_correction_container );
  sampled_d = sampled_d.Define( "F1", f1_corr_builder.IssueQVectorCorrector<qvector_t, float>(), { "ini_F1", "centrality" } );

  auto [vec_f2_mean, vec_f2_cov] = ReadMeanCov<2*Q_NHARM>("F2", calib_file.get());
  auto f2_correction_container = MakeCorrectionContainer<Q_NHARM>( vec_f2_mean, vec_f2_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto f2_corr_builder = CorrectorBuilder<Q_NHARM>( f2_correction_container );
  sampled_d = sampled_d.Define( "F2", f2_corr_builder.IssueQVectorCorrector<qvector_t, float>(), { "ini_F2", "centrality" } );

  auto [vec_f3_mean, vec_f3_cov] = ReadMeanCov<2*Q_NHARM>("F3", calib_file.get());
  auto f3_correction_container = MakeCorrectionContainer<Q_NHARM>( vec_f3_mean, vec_f3_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto f3_corr_builder = CorrectorBuilder<Q_NHARM>( f3_correction_container );
  sampled_d = sampled_d.Define( "F3", f3_corr_builder.IssueQVectorCorrector<qvector_t, float>(), { "ini_F3", "centrality" } );

  for( const auto& set : module_sets ){
    const auto name = set.subevent + "_" + set.label;
    if( set.subevent == "F1" ){
      sampled_d = sampled_d.Define( name,
        f1_corr_builder.IssueQVectorCorrector<qvector_t, float>(),
        { "ini_" + name, "centrality" } );
    } else if( set.subevent == "F2" ){
      sampled_d = sampled_d.Define( name,
        f2_corr_builder.IssueQVectorCorrector<qvector_t, float>(),
        { "ini_" + name, "centrality" } );
    } else {
      sampled_d = sampled_d.Define( name,
        f3_corr_builder.IssueQVectorCorrector<qvector_t, float>(),
        { "ini_" + name, "centrality" } );
    }
  }

  auto [vec_tp_mean, vec_tp_cov] = ReadMeanCov<2*Q_NHARM>("Tpos", calib_file.get());
  auto tp_correction_container = MakeCorrectionContainer<Q_NHARM>( vec_tp_mean, vec_tp_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto tp_corr_builder = CorrectorBuilder<Q_NHARM>( tp_correction_container );
  sampled_d = sampled_d.Define( "Tpos", tp_corr_builder.IssueQVectorCorrector<qvector_t, float>(), { "ini_Tpos", "centrality" } );

  auto [vec_tn_mean, vec_tn_cov] = ReadMeanCov<2*Q_NHARM>("Tneg", calib_file.get());
  auto tn_correction_container = MakeCorrectionContainer<Q_NHARM>( vec_tn_mean, vec_tn_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto tn_corr_builder = CorrectorBuilder<Q_NHARM>( tn_correction_container );
  sampled_d = sampled_d.Define( "Tneg", tn_corr_builder.IssueQVectorCorrector<qvector_t, float>(), { "ini_Tneg", "centrality" } );

  // Proton weight for the Fy-binned check: keep the weight only for
  // protons with pT > 0.4 GeV/c and y > 0.
  sampled_d = sampled_d.Define( "trProtonWeight_y0_pT04",
    []( const std::vector<double>& vec_w,
        const ROOT::VecOps::RVec<float>& vec_pT,
        const ROOT::VecOps::RVec<float>& vec_y ){
      auto result = vec_w;
      const auto n = std::min( { vec_w.size(), vec_pT.size(), vec_y.size() } );
      for( size_t i=0; i<n; ++i ){
        if( !( vec_pT[i] > 0.4 && vec_y[i] > 0.0 ) )
          result[i] = 0.;
      }
      return result;
    }, { "trProtonWeight", "trPt", "trProtonY" } );

  // Aliases of the F-vectors for the Fy-binned correlations.
  auto qvector_copy = []( const qvector_t& vec ){ return vec; };
  sampled_d = sampled_d.Define( "F1_Fy", qvector_copy, { "F1" } );
  sampled_d = sampled_d.Define( "F2_Fy", qvector_copy, { "F2" } );
  sampled_d = sampled_d.Define( "F3_Fy", qvector_copy, { "F3" } );

  auto proton_axes = CorrelationAxes<float, ROOT::VecOps::RVec<float>, ROOT::VecOps::RVec<float>>{
    .axes_columns={ "centrality", "trProtonY", "trPt" },
    .axes=std::vector<Qn::AxisD>{
      Qn::AxisD{ "centrality", 6, 0, 60 },
      Qn::AxisD{ "y", std::vector<double>{ 0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1 } },
      Qn::AxisD{ "pT", std::vector<double>{ 0, 0.2, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5 } },
    }
  };

  auto qvector_axes = CorrelationAxes<float>{
    .axes_columns={ "centrality" },
    .axes=std::vector<Qn::AxisD>{
      Qn::AxisD{ "centrality", 6, 0, 60 },
    }
  };

  auto fy_axes = CorrelationAxes<float, double, double, double>{
    .axes_columns={ "centrality", "F1_y1", "F2_y1", "F3_y1" },
    .axes=std::vector<Qn::AxisD>{
      Qn::AxisD{ "centrality", 6, 0, 60 },
      Qn::AxisD{ "F1y", 10, -0.5, 0.5 },
      Qn::AxisD{ "F2y", 10, -0.5, 0.5 },
      Qn::AxisD{ "F3y", 10, -0.5, 0.5 },
    }
  };

  auto proton_weight = Weight<std::vector<double>>{ "trProtonWeight" };
  auto proton_weight_y0_pT04 = Weight<std::vector<double>>{ "trProtonWeight_y0_pT04" };
  auto qvector_weight = Weight<double>{ "One" };

  auto begin = std::chrono::steady_clock::now();

  auto handler = CorrelationHandler{ sampled_d, 100 };
  handler
    .AddCorrelation( MeansDecorator<uvector_t>{ "pca_proton", { 1, 2 } }, proton_weight, proton_axes)
    .AddCorrelation( MeansDecorator<uvector_t>{ "ini_proton", { 1, 2 } }, proton_weight, proton_axes)
    .AddCorrelation( CovarianceDecorator<uvector_t>{ "pca_proton", { 1, 2 } }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, uvector_t>{ std::vector<std::string>{ "pca_proton", "ini_proton" }, { 1, 1 } }, proton_weight, proton_axes)

    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "psi_rp"}, {1, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "psi_rp"}, {2, 2} }, proton_weight, proton_axes)

    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "psi_rp"}, {1, 2} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "psi_rp"}, {1, 3} }, proton_weight, proton_axes)
    
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{ "pca_proton", "F1" }, { 1, 1 } }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{ "pca_proton", "F2" }, { 1, 1 } }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{ "pca_proton", "F3" }, { 1, 1 } }, proton_weight, proton_axes)

    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1", "F2"}, {2, 1, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1", "F3"}, {2, 1, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2", "F3"}, {2, 1, 1} }, proton_weight, proton_axes)

    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "F2"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "F3"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F2", "F3"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "Tpos"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F2", "Tpos"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F3", "Tpos"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "Tneg"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F2", "Tneg"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F3", "Tneg"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    .AddCorrelation( CovarianceDecorator<qvector_t>{ "Tpos", { 1 } }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "Tneg", { 1 } }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    // Moments for Cov(u_y F_i,y, F_i,y^2) on the proton axes
    // (centrality, y, pT).
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {2, 2} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2"}, {1, 1}, {2, 2} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {2, 2} }, proton_weight, proton_axes)

    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1", "F2"}, {1, 1, 1}, {2, 1, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1", "F3"}, {1, 1, 1}, {2, 1, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2", "F3"}, {1, 1, 1}, {2, 1,  1} }, proton_weight, proton_axes)

    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {4, 4} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2"}, {1, 1}, {4, 4} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {4, 4} }, proton_weight, proton_axes)

    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {5, 5} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2"}, {1, 1}, {5, 5} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {5, 5} }, proton_weight, proton_axes)

    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {6, 6} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2"}, {1, 1}, {6, 6} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {6, 6} }, proton_weight, proton_axes)

    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {7, 7} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2"}, {1, 1}, {7, 7} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {7, 7} }, proton_weight, proton_axes)

    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {8, 8} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2"}, {1, 1}, {8, 8} }, proton_weight, proton_axes)
    // .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {8, 8} }, proton_weight, proton_axes)

    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "psi_rp"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F2", "psi_rp"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F3", "psi_rp"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "psi_rp"}, {1, 2} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F2", "psi_rp"}, {1, 2} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F3", "psi_rp"}, {1, 2} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "psi_rp"}, {1, 3} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F2", "psi_rp"}, {1, 3} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F3", "psi_rp"}, {1, 3} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    .AddCorrelation( CorrelationDecorator<qvector_t>{ std::vector<std::string>{"F1"}, {1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t>{ std::vector<std::string>{"F2"}, {1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t>{ std::vector<std::string>{"F3"}, {1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "F1", { 1 } }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "F2", { 1 } }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "F3", { 1 } }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)

    .AddCorrelation( CorrelationDecorator<qvector_t>{ std::vector<std::string>{"ini_F1"}, {1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t>{ std::vector<std::string>{"ini_F2"}, {1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t>{ std::vector<std::string>{"ini_F3"}, {1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
  ;

  for( const auto& set : module_sets ){
    const auto name = set.subevent + "_" + set.label;
    handler
      .AddCorrelation(
        CorrelationDecorator<uvector_t, qvector_t>{
          std::vector<std::string>{ "pca_proton", name }, { 1, 1 } },
        proton_weight, proton_axes )
      .AddCorrelation(
        CorrelationDecorator<qvector_t, qvector_t>{
          std::vector<std::string>{ name, "psi_rp" }, { 1, 1 } },
        qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE );
  }

  auto f_phi = []( std::vector<double> ux, std::vector<double> uy ){
    auto phi = std::vector<double>{};
    phi.reserve(ux.size());
    for( auto i=0; i<ux.size(); ++i ){
      phi.push_back( atan2( uy[i], ux[i] ) );
    }
    return phi;
  };
  sampled_d = sampled_d.Define( "ini_proton_phi", f_phi, { "ini_proton_x1", "ini_proton_y1" } );
  sampled_d = sampled_d.Define( "pca_proton_phi", f_phi, { "pca_proton_x1", "pca_proton_y1" } );

  auto histo1d = std::vector<ROOT::RDF::RResultPtr<::TH1D>>{};
  auto histo2d = std::vector<ROOT::RDF::RResultPtr<::TH2D>>{};

  histo2d.push_back( sampled_d.Histo2D( {"h2_modE_modId", ";Module ID; E_{loss}", 55, 0, 55, 300, 0, 30 }, "fhcalModId", "fhcalModE" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_qx_qy_f1", ";Q_{x}; Q_{y}", 300, -1.5, 1.5, 300, -1.5, 1.5 }, "F1_x1", "F1_y1" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_qx_qy_f2", ";Q_{x}; Q_{y}", 300, -1.5, 1.5, 300, -1.5, 1.5 }, "F2_x1", "F2_y1" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_qx_qy_f3", ";Q_{x}; Q_{y}", 300, -1.5, 1.5, 300, -1.5, 1.5 }, "F3_x1", "F3_y1" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_ini_qx_qy_f1", ";Q_{x}; Q_{y}", 300, -1.5, 1.5, 300, -1.5, 1.5 }, "ini_F1_x1", "ini_F1_y1" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_ini_qx_qy_f2", ";Q_{x}; Q_{y}", 300, -1.5, 1.5, 300, -1.5, 1.5 }, "ini_F2_x1", "ini_F2_y1" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_ini_qx_qy_f3", ";Q_{x}; Q_{y}", 300, -1.5, 1.5, 300, -1.5, 1.5 }, "ini_F3_x1", "ini_F3_y1" ) );

  histo1d.push_back( sampled_d.Histo1D( {"h1_u1x_ini_p", ";x_{1}", 300, -1.5, 1.5 }, "ini_proton_x1", "trProtonWeight" ) );
  histo1d.push_back( sampled_d.Histo1D( {"h1_u1y_ini_p", ";y_{1}", 300, -1.5, 1.5 }, "ini_proton_y1", "trProtonWeight" ) );
  histo1d.push_back( sampled_d.Histo1D( {"h1_phi_ini_p", ";#phi", 350, -3.5, 3.5 }, "ini_proton_phi", "trProtonWeight" ) );

  histo1d.push_back( sampled_d.Histo1D( {"h1_u1x_pca_p", ";x_{1}", 300, -1.5, 1.5 }, "pca_proton_x1", "trProtonWeight" ) );
  histo1d.push_back( sampled_d.Histo1D( {"h1_u1y_pca_p", ";y_{1}", 300, -1.5, 1.5 }, "pca_proton_y1", "trProtonWeight" ) );
  histo1d.push_back( sampled_d.Histo1D( {"h1_phi_pca_p", ";#phi", 350, -3.5, 3.5 }, "pca_proton_phi", "trProtonWeight" ) );
  
  histo2d.push_back( sampled_d.Histo2D( {"h2_centrality_uF1_pca_p", ";centrality;uFi", 6, 0., 60, 100000, -5., 5. }, "centrality", "pca_proton_F1_y1y1", "trProtonWeight_y0_pT04" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_centrality_uF2_pca_p", ";centrality;uFi", 6, 0., 60, 100000, -5., 5. }, "centrality", "pca_proton_F2_y1y1", "trProtonWeight_y0_pT04" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_centrality_uF3_pca_p", ";centrality;uFi", 6, 0., 60, 100000, -5., 5. }, "centrality", "pca_proton_F3_y1y1", "trProtonWeight_y0_pT04" ) );

  histo2d.push_back( sampled_d.Histo2D( {"h2_centrality_uPsi_pca_p", ";centrality;uFi", 6, 0., 60, 100000, -5., 5. }, "centrality", "pca_proton_psi_rp_y1y1", "trProtonWeight_y0_pT04" ) );

  histo2d.push_back( sampled_d.Histo2D( {"h2_fhcal_x_y_f1", ";x (cm); y (cm)", 200, -100., 100., 200, -100., 100. }, "fhcalModX", "fhcalModY", "F1w" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_fhcal_x_y_f2", ";x (cm); y (cm)", 200, -100., 100., 200, -100., 100. }, "fhcalModX", "fhcalModY", "F2w" ) );
  histo2d.push_back( sampled_d.Histo2D( {"h2_fhcal_x_y_f3", ";x (cm); y (cm)", 200, -100., 100., 200, -100., 100. }, "fhcalModX", "fhcalModY", "F3w" ) );

  auto file_out = std::unique_ptr<TFile, std::function<void(TFile*)> >{ TFile::Open( "corr.root", "RECREATE"), [](auto f){ f->Close(); } };
  handler.DumpCorrelations( file_out.get() );
  file_out->cd();
  file_out->mkdir("qa");
  file_out->cd("qa");
  std::for_each( histo1d.begin(), histo1d.end(), []( auto h1 ){ h1->Write(); } );
  std::for_each( histo2d.begin(), histo2d.end(), []( auto h1 ){ h1->Write(); } );

  auto n_events_filtered = static_cast<double>(*(sampled_d.Count())) / 1E+3;
  auto end = std::chrono::steady_clock::now();
  auto elapsed_s = std::chrono::duration_cast<std::chrono::seconds>(end - begin).count();
  auto speed = n_events_filtered / elapsed_s * 3600;
  std::cout << "Elapsed time: " << elapsed_s << " sec" << std::endl;
  std::cout << "Processing speed: " << std::setprecision(3) << speed << " kev/h" << std::endl;
}
