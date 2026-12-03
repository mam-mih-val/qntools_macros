//
// Truth proton correlations with the FHCAL subevents.
//
// F1, F2 and F3 are built from the simulation q-vectors and corrected with
// the twist/rescaling procedure, using the calibration file.
//
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <memory>
#include <numeric>
#include <vector>
#include <functional>

#include <TFileCollection.h>
#include <THashList.h>

#include <DataContainer.hpp>
#include <QnDataFrame.hpp>
#include "correlation_helper.h"
#include "bmn_env.h"
#include "vector_generators.h"
#include "corrections.h"

void run8_sim_correlations( std::string list,
                            std::string str_effieciency_file,
                            std::string str_calib_file ){

  std::cout << "starting execution" << std::endl;

  constexpr size_t NHARM = 2;
  constexpr size_t Q_NHARM = 1;

  auto f1_mod = std::vector<int>( 10 );
  std::iota( f1_mod.begin(), f1_mod.end(), 45 );
  auto f2_mod = std::vector<int>( 34 );
  std::iota( f2_mod.begin(), f2_mod.end(), 1 );
  auto f3_mod = std::vector<int>( 10 );
  std::iota( f3_mod.begin(), f3_mod.end(), 35 );

  auto harmonics = std::vector<size_t>( NHARM );
  auto harmonics_q = std::vector<size_t>( Q_NHARM );
  std::iota( harmonics.begin(), harmonics.end(), 1 );
  std::iota( harmonics_q.begin(), harmonics_q.end(), 1 );

  std::unique_ptr<TFile> effieciency_file{ TFile::Open( str_effieciency_file.c_str(), "READ" ) };
  TH2* efficiency_histo{nullptr};

  effieciency_file->GetObject( "h2_efficiency_2212_good", efficiency_histo );
  if( !efficiency_histo )
    std::cerr << "Warning: No efficiency was found in " << str_effieciency_file << "\n";

  std::string treename = "t";
  TFileCollection collection( "collection", "", list.c_str() );
  auto* chain = new TChain( treename.c_str() );
  chain->AddFileInfoList( collection.GetList() );
  ROOT::RDataFrame d( *chain );
  std::cout << "Preparing the RDF" << std::endl;

  auto dd = GenerateBmnExtendedTreeMC( d, efficiency_histo );

  auto sampled_d = Qn::Correlation::Resample( dd, 100 );

  sampled_d = sampled_d.Define( "F1w", fhcal_weight_generator( f1_mod ), { "fhcalModId", "fhcalModE" } );
  sampled_d = sampled_d.Define( "F2w", fhcal_weight_generator( f2_mod ), { "fhcalModId", "fhcalModE" } );
  sampled_d = sampled_d.Define( "F3w", fhcal_weight_generator( f3_mod ), { "fhcalModId", "fhcalModE" } );

  sampled_d = sampled_d.Define( "F1phi", subevent_centered_phi( f1_mod ), { "fhcalModId", "fhcalModX", "fhcalModY" } );
  sampled_d = sampled_d.Define( "F2phi", subevent_centered_phi( f2_mod ), { "fhcalModId", "fhcalModX", "fhcalModY" } );
  sampled_d = sampled_d.Define( "F3phi", subevent_centered_phi( f3_mod ), { "fhcalModId", "fhcalModX", "fhcalModY" } );

  DefineVector( sampled_d, "ini_F1",
    q_vector< std::vector<float>, std::vector<double> >( harmonics_q ),
    std::vector<std::string>{ "F1phi", "F1w" } );
  DefineVector( sampled_d, "ini_F2",
    q_vector< std::vector<float>, std::vector<double> >( harmonics_q ),
    std::vector<std::string>{ "F2phi", "F2w" } );
  DefineVector( sampled_d, "ini_F3",
    q_vector< std::vector<float>, std::vector<double> >( harmonics_q ),
    std::vector<std::string>{ "F3phi", "F3w" } );

  DefineVector( sampled_d, "tru_proton",
    u_vector< std::vector<float> >( harmonics ),
    std::vector<std::string>{ "simPhi" } );
  DefineVector( sampled_d, "psi_rp",
    psi_rp_vector< double >( harmonics ),
    std::vector<std::string>{ "psiRP" } );

  // Corrected FHCAL subevents: twist and rescaling.
  auto calib_file = std::unique_ptr<TFile, std::function<void(TFile*)> >{
    TFile::Open( str_calib_file.c_str(), "READ" ),
    []( auto f ){ f->Close(); } };

  auto [vec_f1_mean, vec_f1_cov] = ReadMeanCov<2*Q_NHARM>( "F1", calib_file.get() );
  auto f1_correction_container = MakeCorrectionContainer<Q_NHARM>(
    vec_f1_mean, vec_f1_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto f1_corr_builder = CorrectorBuilder<Q_NHARM>( f1_correction_container );
  sampled_d = sampled_d.Define( "F1",
    f1_corr_builder.IssueQVectorCorrector<qvector_t, float>(),
    { "ini_F1", "centrality" } );

  auto [vec_f2_mean, vec_f2_cov] = ReadMeanCov<2*Q_NHARM>( "F2", calib_file.get() );
  auto f2_correction_container = MakeCorrectionContainer<Q_NHARM>(
    vec_f2_mean, vec_f2_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto f2_corr_builder = CorrectorBuilder<Q_NHARM>( f2_correction_container );
  sampled_d = sampled_d.Define( "F2",
    f2_corr_builder.IssueQVectorCorrector<qvector_t, float>(),
    { "ini_F2", "centrality" } );

  auto [vec_f3_mean, vec_f3_cov] = ReadMeanCov<2*Q_NHARM>( "F3", calib_file.get() );
  auto f3_correction_container = MakeCorrectionContainer<Q_NHARM>(
    vec_f3_mean, vec_f3_cov, TwistRescale<Q_NHARM>{}, 0.005 );
  auto f3_corr_builder = CorrectorBuilder<Q_NHARM>( f3_correction_container );
  sampled_d = sampled_d.Define( "F3",
    f3_corr_builder.IssueQVectorCorrector<qvector_t, float>(),
    { "ini_F3", "centrality" } );

  auto tru_proton_axes = CorrelationAxes<float, ROOT::VecOps::RVec<float>, ROOT::VecOps::RVec<float>>{
    .axes_columns={ "centrality", "simProtonY", "simPt" },
    .axes=std::vector<Qn::AxisD>{
      Qn::AxisD{ "centrality", 6, 0, 60 },
      Qn::AxisD{ "y", std::vector<double>{ 0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2 } },
      Qn::AxisD{ "pT", std::vector<double>{ 0, 0.2, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0 } },
    }
  };

  auto qvector_axes = CorrelationAxes<float>{
    .axes_columns={ "centrality" },
    .axes=std::vector<Qn::AxisD>{
      Qn::AxisD{ "centrality", 6, 0, 60 },
    }
  };

  auto tru_proton_weight = Weight<std::vector<double>>{ "simIsPrimProton" };
  auto qvector_weight = Weight<double>{ "One" };

  auto begin = std::chrono::steady_clock::now();

  auto handler = CorrelationHandler{ sampled_d, 100 };
  handler
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"tru_proton", "psi_rp"}, {1, 1} }, tru_proton_weight, tru_proton_axes)

    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"tru_proton", "F1"}, {1, 1} }, tru_proton_weight, tru_proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"tru_proton", "F2"}, {1, 1} }, tru_proton_weight, tru_proton_axes)
    .AddCorrelation( CorrelationDecorator<uvector_t, qvector_t>{ std::vector<std::string>{"tru_proton", "F3"}, {1, 1} }, tru_proton_weight, tru_proton_axes)

    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F1", "psi_rp"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F2", "psi_rp"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
    .AddCorrelation( CorrelationDecorator<qvector_t, qvector_t>{ std::vector<std::string>{"F3", "psi_rp"}, {1, 1} }, qvector_weight, qvector_axes, Qn::Stat::WeightType::REFERENCE)
  ;

  auto file_out = std::unique_ptr<TFile, std::function<void(TFile*)> >{
    TFile::Open( "corr.root", "RECREATE" ),
    []( auto f ){ f->Close(); } };
  handler.DumpCorrelations( file_out.get() );

  auto n_events_filtered = static_cast<double>(*( sampled_d.Count() )) / 1E+3;
  auto end = std::chrono::steady_clock::now();
  auto elapsed_s = std::chrono::duration_cast<std::chrono::seconds>( end - begin ).count();
  auto speed = n_events_filtered / elapsed_s * 3600;
  std::cout << "Elapsed time: " << elapsed_s << " sec" << std::endl;
  std::cout << "Processing speed: " << std::setprecision(3) << speed << " kev/h" << std::endl;
}
