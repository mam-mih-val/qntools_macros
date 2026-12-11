//
// Created by Misha on 3/7/2023.
//

#include <algorithm>
#include <cassert>
#include <cmath>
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

}  // namespace

void run8_mc_proton_fill( std::string list, std::string str_effieciency_file,
                          std::string str_geometry_file = "/home/mikhail/qntools_macros/geometry/full_geometry.root" ){

  std::cout << "starting execution" << std::endl;

  auto f1_mod = std::vector<int>(10);
  std::iota( f1_mod.begin(), f1_mod.end(), 45 );
  auto f2_mod = std::vector<int>(34);
  std::iota( f2_mod.begin(), f2_mod.end(), 1 );
  auto f3_mod = std::vector<int>(10);
  std::iota( f3_mod.begin(), f3_mod.end(), 35 );

  auto harmonics = std::vector<size_t>( 16 );
  std::iota( harmonics.begin(), harmonics.end(), 1 );

  auto qvector_harmonics = std::vector<size_t>( 2 );
  std::iota( qvector_harmonics.begin(), qvector_harmonics.end(), 1 );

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

  TStopwatch timer;
  timer.Start();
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

  sampled_d = sampled_d.Define( "trProtonPtW",
    []( const ROOT::VecOps::RVec<float>& vec_pT, const std::vector<int>& vec_is_proton ){
      std::vector<double> vec_w;
      const auto n = std::min( vec_pT.size(), vec_is_proton.size() );
      vec_w.reserve( n );
      for( size_t i=0; i<n; ++i )
        vec_w.push_back( vec_pT[i] * vec_is_proton[i] );
      return vec_w;
    }, { "trPt", "trIsProton" } );

  DefineVector( sampled_d, "F1", q_vector< std::vector<float>, std::vector<double> >(qvector_harmonics), std::vector<std::string>{"F1phi", "F1w"} );
  DefineVector( sampled_d, "F2", q_vector< std::vector<float>, std::vector<double> >(qvector_harmonics), std::vector<std::string>{"F2phi", "F2w"} );
  DefineVector( sampled_d, "F3", q_vector< std::vector<float>, std::vector<double> >(qvector_harmonics), std::vector<std::string>{"F3phi", "F3w"} );

  DefineVector( sampled_d, "Tpos", q_vector< std::vector<float>, std::vector<double> >(qvector_harmonics), std::vector<std::string>{"trPhi", "trTposW"} );
  DefineVector( sampled_d, "Tneg", q_vector< std::vector<float>, std::vector<double> >(qvector_harmonics), std::vector<std::string>{"trPhi", "trTnegW"} );

  DefineVector(sampled_d, "proton", u_vector< std::vector<float> >( harmonics ), std::vector<std::string>{"trPhi"s} );

  auto proton_axes = CorrelationAxes<float, ROOT::VecOps::RVec<float>, ROOT::VecOps::RVec<float>>{
    .axes_columns={ "centrality", "trProtonY", "trPt" },
    .axes=std::vector<Qn::AxisD>{
      Qn::AxisD{ "centrality", 6, 0, 60 },
      Qn::AxisD{ "y", std::vector<double>{ 0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1 } },
      // Qn::AxisD{ "y", std::vector<double>{ 0, 0.4, 0.6, 0.8, 1, 1.2 } },
      Qn::AxisD{ "pT", std::vector<double>{ 0, 0.2, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5 } },
      // Qn::AxisD{ "pT", std::vector<double>{ 0, 0.4, 0.6, 1.0, 1.5, 2.0 } },
    }
  };

  auto qvector_axes = CorrelationAxes<float>{
    .axes_columns={ "centrality" },
    .axes=std::vector<Qn::AxisD>{
      Qn::AxisD{ "centrality", 6, 0, 60 },
    }
  };

  auto proton_weight = Weight<std::vector<double>>{ "trProtonWeight" };
  auto f1_weight = Weight< std::vector<double> >{ "F1w" };
  auto f2_weight = Weight< std::vector<double> >{ "F2w" };
  auto f3_weight = Weight< std::vector<double> >{ "F3w" };
  auto qvector_weight = Weight<double>{ "One" };

  auto start = std::chrono::steady_clock::now();
  auto handler = CorrelationHandler{ sampled_d, 100 };
  handler
    .AddCorrelation( MeansDecorator<uvector_t>{ "proton", harmonics }, proton_weight, proton_axes )
    .AddCorrelation( CovarianceDecorator<uvector_t>{ "proton", harmonics }, proton_weight, proton_axes )

    .AddCorrelation( MeansDecorator<qvector_t>{ "F1", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "F1", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )

    .AddCorrelation( MeansDecorator<qvector_t>{ "F2", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "F2", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )

    .AddCorrelation( MeansDecorator<qvector_t>{ "F3", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "F3", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )

    .AddCorrelation( MeansDecorator<qvector_t>{ "Tpos", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "Tpos", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )

    .AddCorrelation( MeansDecorator<qvector_t>{ "Tneg", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )
    .AddCorrelation( CovarianceDecorator<qvector_t>{ "Tneg", qvector_harmonics }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE )
  ;

  auto file_out = std::unique_ptr<TFile, std::function<void(TFile*)> >{ TFile::Open( "corr.root", "RECREATE"), [](auto f){ f->Close(); } };
  handler.DumpCorrelations( file_out.get() );
  
  auto n_events_filtered = static_cast<double>(*(sampled_d.Count())) / 1E+3;
  auto finish = std::chrono::steady_clock::now();
  auto elapsed_s = std::chrono::duration_cast<std::chrono::seconds>(finish - start).count();
  auto speed = n_events_filtered / elapsed_s * 3600;
  std::cout << "Elapsed time: " << elapsed_s << " sec" << std::endl;
  std::cout << "Processing speed: " << std::setprecision(3) << speed << " kev/h" << std::endl;
}