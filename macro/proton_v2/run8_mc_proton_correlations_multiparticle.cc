//
// Created by Misha on 3/7/2023.
//

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <exception>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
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

class ScalarDecorator {
public:
  using First_t = qvector_t;
  explicit ScalarDecorator( std::string name ) : name_( std::move( name ) ) {}
  template<typename DF>
  auto operator()( DF& ) const -> std::vector<std::string> {
    return { name_ };
  }
private:
  std::string name_;
};

ROOT::VecOps::RVec<double> multiproton_sums(
    const uvector_t& protons, const std::vector<double>& weights ){
  std::complex<double> S[3][3]{};
  double W[3][3]{};
  S[0][0] = 1.;
  W[0][0] = 1.;

  const auto n = std::min( protons.size(), weights.size() );
  for( size_t i=0; i<n; ++i ){
    const auto w = weights[i];
    if( !( w > 0. ) )
      continue;
    const auto it = protons[i].find( 1 );
    if( it == protons[i].end() )
      continue;
    const std::complex<double> u( it->second.x, it->second.y );
    const std::complex<double> uc( it->second.x, -it->second.y );

    std::complex<double> newS[3][3];
    double newW[3][3];
    for( int p=0; p<=2; ++p )
      for( int q=0; q<=2; ++q ){
        newS[p][q] = S[p][q];
        newW[p][q] = W[p][q];
      }

    for( int p=0; p<=2; ++p ){
      for( int q=0; q<=2; ++q ){
        if( p + q == 0 )
          continue;
        if( p > 0 ){
          newS[p][q] += S[p-1][q] * ( w * u );
          newW[p][q] += W[p-1][q] * w;
        }
        if( q > 0 ){
          newS[p][q] += S[p][q-1] * ( w * uc );
          newW[p][q] += W[p][q-1] * w;
        }
      }
    }

    for( int p=0; p<=2; ++p )
      for( int q=0; q<=2; ++q ){
        S[p][q] = newS[p][q];
        W[p][q] = newW[p][q];
      }
  }

  ROOT::VecOps::RVec<double> result( 15, 0. );
  result[0]  = S[1][0].real(); result[1]  = S[1][0].imag(); result[2]  = W[1][0];
  result[3]  = S[1][1].real(); result[4]  = S[1][1].imag(); result[5]  = W[1][1];
  result[6]  = S[2][0].real(); result[7]  = S[2][0].imag(); result[8]  = W[2][0];
  result[9]  = S[2][1].real(); result[10] = S[2][1].imag(); result[11] = W[2][1];
  result[12] = S[2][2].real(); result[13] = S[2][2].imag(); result[14] = W[2][2];
  return result;
}

}  // namespace

void run8_mc_proton_correlations_multiparticle( std::string list, std::string str_effieciency_file, std::string str_calib_file,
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

  DefineVector( sampled_d, "ini_F1", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"F1phi", "F1w"} );
  DefineVector( sampled_d, "ini_F2", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"F2phi", "F2w"} );
  DefineVector( sampled_d, "ini_F3", q_vector< std::vector<float>, std::vector<double> >(harmonics_q), std::vector<std::string>{"F3phi", "F3w"} );
  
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

  // Proton weight for the multiparticle correlations: 0 < y < 1.0,
  // pT > 0.4 GeV/c.
  sampled_d = sampled_d.Define( "trProtonWeight_y0to1_pT04",
    []( const std::vector<double>& vec_w,
        const ROOT::VecOps::RVec<float>& vec_pT,
        const ROOT::VecOps::RVec<float>& vec_y ){
      auto result = vec_w;
      const auto n = std::min( { vec_w.size(), vec_pT.size(), vec_y.size() } );
      for( size_t i=0; i<n; ++i ){
        if( !( vec_pT[i] > 0.4 && vec_y[i] > 0.0 && vec_y[i] < 1.0 ) )
          result[i] = 0.;
      }
      return result;
    }, { "trProtonWeight", "trPt", "trProtonY" } );

  sampled_d = sampled_d.Define(
    "multiproton_sums", multiproton_sums,
    { "pca_proton", "trProtonWeight_y0to1_pT04" } );

  auto define_mp_index = [&]( const std::string& name, int index ){
    sampled_d = sampled_d.Define(
      name,
      [index]( const ROOT::VecOps::RVec<double>& values ){
        return values[index];
      },
      { "multiproton_sums" } );
  };
  define_mp_index( "mp_p1_re",  0 );
  define_mp_index( "mp_p1_im",  1 );
  define_mp_index( "mp_w1",     2 );
  define_mp_index( "mp_p11_re", 3 );
  define_mp_index( "mp_p11_im", 4 );
  define_mp_index( "mp_w11",    5 );
  define_mp_index( "mp_p20_re", 6 );
  define_mp_index( "mp_p20_im", 7 );
  define_mp_index( "mp_w20",    8 );
  define_mp_index( "mp_p21_re", 9 );
  define_mp_index( "mp_p21_im", 10 );
  define_mp_index( "mp_w21",    11 );
  define_mp_index( "mp_p22_re", 12 );
  define_mp_index( "mp_p22_im", 13 );
  define_mp_index( "mp_w22",    14 );

  auto define_mp_product = [&]( const std::string& name, int re_index,
                                const std::string& vector_name, size_t harmonic,
                                bool imaginary ){
    sampled_d = sampled_d.Define(
      name,
      [re_index, harmonic, imaginary]( const ROOT::VecOps::RVec<double>& values,
                                       const qvector_t& vec ){
        const auto it = vec.find( harmonic );
        if( it == vec.end() )
          return 0.0;
        const std::complex<double> sum( values[re_index], values[re_index+1] );
        const std::complex<double> q( it->second.x, it->second.y );
        const auto product = sum * std::conj( q );
        return imaginary ? product.imag() : product.real();
      },
      { "multiproton_sums", vector_name } );
  };

  for( const auto& qa : { "F1", "F2", "F3" } ){
    define_mp_product( "mp_p1_" + std::string( qa ) + "_re", 0,
                       qa, 1, false );
    define_mp_product( "mp_p1_" + std::string( qa ) + "_im", 0,
                       qa, 1, true );
    define_mp_product( "mp_p21_" + std::string( qa ) + "_re", 9,
                       qa, 1, false );
    define_mp_product( "mp_p21_" + std::string( qa ) + "_im", 9,
                       qa, 1, true );
  }
  define_mp_product( "mp_p20_psi2_re", 6, "psi_rp", 2, false );
  define_mp_product( "mp_p20_psi2_im", 6, "psi_rp", 2, true );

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

    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1", "psi_rp"}, {1, 1, 1}, {2, 1,  1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F2", "psi_rp"}, {1, 1, 1}, {2, 1,  1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3", "psi_rp"}, {1, 1, 1}, {2, 1,  1} }, proton_weight, proton_axes)

    // Lower moments needed to form the joint cumulants
    // kappa(u_x^2, F1_x, F3_x) and kappa(u_y^2, F1_y, F3_y).
    // All of these use the same proton weight as the <u^2 F1 F3> moments,
    // so the cumulant is a consistent per-proton average.
    .AddCorrelation( CorrelationPowerDecorator<uvector_t>{ std::vector<std::string>{"pca_proton"}, {1}, 2 }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {2, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {2, 1} }, proton_weight, proton_axes)
    // Proton-weighted F1/F3 means and <F1 F3>; do not use the
    // qvector-weighted F1_F3_x1x1 columns for the cumulant.
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1"}, {1, 1}, {0, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F3"}, {1, 1}, {0, 1} }, proton_weight, proton_axes)
    .AddCorrelation( CorrelationMixedPowerDecorator<uvector_t, qvector_t, qvector_t>{ std::vector<std::string>{"pca_proton", "F1", "F3"}, {1, 1, 1}, {0, 1, 1} }, proton_weight, proton_axes)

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

  const std::vector<std::string> multiparticle_scalars{
    "mp_p1_re", "mp_p1_im", "mp_w1",
    "mp_p11_re", "mp_p11_im", "mp_w11",
    "mp_p20_re", "mp_p20_im", "mp_w20",
    "mp_p21_re", "mp_p21_im", "mp_w21",
    "mp_p22_re", "mp_p22_im", "mp_w22",
    "mp_p1_F1_re", "mp_p1_F1_im",
    "mp_p1_F2_re", "mp_p1_F2_im",
    "mp_p1_F3_re", "mp_p1_F3_im",
    "mp_p21_F1_re", "mp_p21_F1_im",
    "mp_p21_F2_re", "mp_p21_F2_im",
    "mp_p21_F3_re", "mp_p21_F3_im",
    "mp_p20_psi2_re", "mp_p20_psi2_im",
  };
  for( const auto& name : multiparticle_scalars ){
    handler.AddCorrelation( ScalarDecorator{ name }, qvector_weight, qvector_axes );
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

  auto file_out = std::unique_ptr<TFile, std::function<void(TFile*)> >{ TFile::Open( "corr_multiparticle.root", "RECREATE"), [](auto f){ f->Close(); } };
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
