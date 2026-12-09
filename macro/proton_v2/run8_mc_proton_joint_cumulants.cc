// Calculate the joint cumulants
//
//   kappa(u_x^2, F1_x, F3_x)
//   kappa(u_y^2, F1_y, F3_y)
//
// from the Qn correlation output.
//
// The cumulant is defined as
//
//   <qAB> - <q><AB> - <A><qB> - <B><qA> + 2<q><A><B>
//
// with q = u_x^2 (or u_y^2), A = F1_x (or F1_y), B = F3_x (or F3_y).
// All moments must be proton-weighted, which is why the correlation
// macro books the p0_p1 and p0_p1_p1 moments explicitly.
//
// Usage:
//   build_qvectors macro/proton_v2/run8_mc_proton_joint_cumulants.cc corr.root joint_cumulants.root
//
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <TFile.h>
#include <TTree.h>
#include <DataContainer.hpp>
#include <StatCollect.hpp>

namespace {

Qn::DataContainerStatCollect* GetContainer( TFile* file, const std::string& name ){
  auto* container = dynamic_cast<Qn::DataContainerStatCollect*>( file->Get( name.c_str() ) );
  if( !container ){
    std::cerr << "run8_mc_proton_joint_cumulants: missing object '" << name << "'\n";
    std::exit( 1 );
  }
  return container;
}

double Mean( const Qn::DataContainerStatCollect& container, size_t bin ){
  return container.At( bin ).GetStatistics().Mean();
}

double Error( const Qn::DataContainerStatCollect& container, size_t bin ){
  return container.At( bin ).GetStatistics().StandardErrorOfMean();
}

double SumWeights( const Qn::DataContainerStatCollect& container, size_t bin ){
  return container.At( bin ).GetStatistics().SumWeights();
}

struct CumulantInputs {
  const Qn::DataContainerStatCollect* q{nullptr};
  const Qn::DataContainerStatCollect* qa{nullptr};
  const Qn::DataContainerStatCollect* qb{nullptr};
  const Qn::DataContainerStatCollect* qab{nullptr};
  const Qn::DataContainerStatCollect* a{nullptr};
  const Qn::DataContainerStatCollect* b{nullptr};
  const Qn::DataContainerStatCollect* ab{nullptr};
};

// First-order error propagation.  The moments are correlated, so this is
// an approximation; it is useful as a first estimate, not as a final
// statistical error.
double CumulantError( const CumulantInputs& in, size_t bin, double mq, double ma, double mb,
                      double mqa, double mqb, double mab ){
  const double vq   = std::pow( Error( *in.q,   bin ), 2 );
  const double vqa  = std::pow( Error( *in.qa,  bin ), 2 );
  const double vqb  = std::pow( Error( *in.qb,  bin ), 2 );
  const double vqab = std::pow( Error( *in.qab, bin ), 2 );
  const double va   = std::pow( Error( *in.a,   bin ), 2 );
  const double vb   = std::pow( Error( *in.b,   bin ), 2 );
  const double vab  = std::pow( Error( *in.ab,  bin ), 2 );

  const double dq   = -mab + 2.0*ma*mb;
  const double dqa  = -mb;
  const double dqb  = -ma;
  const double dab  = -mq;
  const double da   = -mqb + 2.0*mq*mb;
  const double db   = -mqa + 2.0*mq*ma;

  const double variance = vqab + dq*dq*vq + dqa*dqa*vqa + dqb*dqb*vqb
                        + dab*dab*vab + da*da*va + db*db*vb;
  return std::sqrt( std::max( 0.0, variance ) );
}

}  // namespace

void run8_mc_proton_joint_cumulants( std::string input = "corr.root",
                                     std::string output = "joint_cumulants.root" ){

  std::unique_ptr<TFile> file{ TFile::Open( input.c_str(), "READ" ) };
  if( !file || file->IsZombie() ){
    std::cerr << "run8_mc_proton_joint_cumulants: cannot open " << input << "\n";
    return;
  }

  const auto* qx   = GetContainer( file.get(), "pca_proton_x1_p2" );
  const auto* qy   = GetContainer( file.get(), "pca_proton_y1_p2" );
  const auto* qax  = GetContainer( file.get(), "pca_proton_F1_x1x1_p2_p1" );
  const auto* qay  = GetContainer( file.get(), "pca_proton_F1_y1y1_p2_p1" );
  const auto* qbx  = GetContainer( file.get(), "pca_proton_F3_x1x1_p2_p1" );
  const auto* qby  = GetContainer( file.get(), "pca_proton_F3_y1y1_p2_p1" );
  const auto* qabx = GetContainer( file.get(), "pca_proton_F1_F3_x1x1x1_p2_p1_p1" );
  const auto* qaby = GetContainer( file.get(), "pca_proton_F1_F3_y1y1y1_p2_p1_p1" );

  const auto* ax   = GetContainer( file.get(), "pca_proton_F1_x1x1_p0_p1" );
  const auto* ay   = GetContainer( file.get(), "pca_proton_F1_y1y1_p0_p1" );
  const auto* bx   = GetContainer( file.get(), "pca_proton_F3_x1x1_p0_p1" );
  const auto* by   = GetContainer( file.get(), "pca_proton_F3_y1y1_p0_p1" );
  const auto* abx  = GetContainer( file.get(), "pca_proton_F1_F3_x1x1x1_p0_p1_p1" );
  const auto* aby  = GetContainer( file.get(), "pca_proton_F1_F3_y1y1y1_p0_p1_p1" );

  const auto n_bins = qx->size();
  const std::vector< const Qn::DataContainerStatCollect* > all{
    qx, qy, qax, qay, qbx, qby, qabx, qaby, ax, ay, bx, by, abx, aby
  };
  for( const auto* container : all ){
    if( container->size() != n_bins ){
      std::cerr << "run8_mc_proton_joint_cumulants: inconsistent bin counts\n";
      return;
    }
  }

  const auto& axes = qx->GetAxes();
  if( axes.size() != 3 ){
    std::cerr << "run8_mc_proton_joint_cumulants: expected 3 axes (centrality, y, pT)\n";
    return;
  }

  const auto x_inputs = CumulantInputs{ qx, qax, qbx, qabx, ax, bx, abx };
  const auto y_inputs = CumulantInputs{ qy, qay, qby, qaby, ay, by, aby };

  std::unique_ptr<TFile> out{ TFile::Open( output.c_str(), "RECREATE" ) };
  if( !out || out->IsZombie() ){
    std::cerr << "run8_mc_proton_joint_cumulants: cannot create " << output << "\n";
    return;
  }
  out->cd();

  auto* tree = new TTree( "joint_cumulants", "joint cumulants of u^2 with F1 and F3" );
  double centrality{};
  double y{};
  double pT{};
  double kx{};
  double ky{};
  double kx_err{};
  double ky_err{};
  double qx_mean{};
  double qy_mean{};
  double f1x_mean{};
  double f1y_mean{};
  double f3x_mean{};
  double f3y_mean{};
  double f1f3x_mean{};
  double f1f3y_mean{};

  tree->Branch( "centrality", &centrality );
  tree->Branch( "y", &y );
  tree->Branch( "pT", &pT );
  tree->Branch( "kx", &kx );
  tree->Branch( "ky", &ky );
  tree->Branch( "kx_err", &kx_err );
  tree->Branch( "ky_err", &ky_err );
  tree->Branch( "qx_mean", &qx_mean );
  tree->Branch( "qy_mean", &qy_mean );
  tree->Branch( "f1x_mean", &f1x_mean );
  tree->Branch( "f1y_mean", &f1y_mean );
  tree->Branch( "f3x_mean", &f3x_mean );
  tree->Branch( "f3y_mean", &f3y_mean );
  tree->Branch( "f1f3x_mean", &f1f3x_mean );
  tree->Branch( "f1f3y_mean", &f1f3y_mean );

  for( size_t i = 0; i < n_bins; ++i ){
    if( SumWeights( *qx, i ) <= 0.0 || SumWeights( *qy, i ) <= 0.0 )
      continue;

    const auto indices = qx->GetIndex( i );
    centrality = 0.5 * ( axes[0].GetLowerBinEdge( indices[0] ) + axes[0].GetUpperBinEdge( indices[0] ) );
    y          = 0.5 * ( axes[1].GetLowerBinEdge( indices[1] ) + axes[1].GetUpperBinEdge( indices[1] ) );
    pT         = 0.5 * ( axes[2].GetLowerBinEdge( indices[2] ) + axes[2].GetUpperBinEdge( indices[2] ) );

    qx_mean   = Mean( *qx,   i );
    qy_mean   = Mean( *qy,   i );
    f1x_mean  = Mean( *ax,   i );
    f1y_mean  = Mean( *ay,   i );
    f3x_mean  = Mean( *bx,   i );
    f3y_mean  = Mean( *by,   i );
    f1f3x_mean = Mean( *abx, i );
    f1f3y_mean = Mean( *aby, i );

    const double qax_mean  = Mean( *qax,  i );
    const double qay_mean  = Mean( *qay,  i );
    const double qbx_mean  = Mean( *qbx,  i );
    const double qby_mean  = Mean( *qby,  i );
    const double qabx_mean = Mean( *qabx, i );
    const double qaby_mean = Mean( *qaby, i );

    kx = qabx_mean
       - qx_mean * f1f3x_mean
       - f1x_mean * qbx_mean
       - f3x_mean * qax_mean
       + 2.0 * qx_mean * f1x_mean * f3x_mean;

    ky = qaby_mean
       - qy_mean * f1f3y_mean
       - f1y_mean * qby_mean
       - f3y_mean * qay_mean
       + 2.0 * qy_mean * f1y_mean * f3y_mean;

    kx_err = CumulantError( x_inputs, i, qx_mean, f1x_mean, f3x_mean,
                            qax_mean, qbx_mean, f1f3x_mean );
    ky_err = CumulantError( y_inputs, i, qy_mean, f1y_mean, f3y_mean,
                            qay_mean, qby_mean, f1f3y_mean );

    tree->Fill();
  }

  tree->Write();
  out->Close();
}
