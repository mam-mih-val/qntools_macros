#ifndef VECTOR_GENERATORS_H
#define VECTOR_GENERATORS_H

#include <algorithm>
#include <exception>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>
#include <functional>
#include <map>
#include <cmath>

#include <QVector.hpp>

struct qvec_t{ 
  float x{0.f};
  float y{0.f};
  int n_entries{0};
};

using qvector_t = std::map< size_t, qvec_t >;
using uvector_t = std::vector<std::map< size_t, qvec_t >>;

const auto u_generator( size_t harmonic, std::function< double(double) > component ){
  return [harmonic, component]( std::vector<float> vec_phi ){
    auto vec_results = std::vector<double>{};
    vec_results.reserve(vec_phi.size());
    for( auto phi : vec_phi ){
      vec_results.push_back( component( phi*harmonic ) );
    }
    return vec_results;
  };
}

const auto cov_generator( size_t h_a, std::function< double(double) > c_a, size_t h_b, std::function< double(double) > c_b ){
  return [h_a, h_b, c_a, c_b]( std::vector<float> vec_phi ){
    auto vec_results = std::vector<double>{};
    vec_results.reserve(vec_phi.size());
    for( auto phi : vec_phi ){
      vec_results.push_back( c_a( h_a*phi ) * c_b( h_b*phi )  );
    }
    return vec_results;
  };
}

template<typename T>
inline const auto u_vector( const std::vector<size_t>& harmonics ){
  return [&harmonics]( T vec_phi ){
    auto vec_results = uvector_t{};
    vec_results.reserve(vec_phi.size());
    for( auto phi : vec_phi ){
      vec_results.emplace_back();
      for( auto n : harmonics ){
        vec_results.back()[n] = qvec_t{ .x=cosf(n*phi), .y=sinf(n*phi), .n_entries=1 };
      }
    }
    return vec_results;
  };
}

template<typename phi_vec_t, typename w_vec_t>
inline const auto q_vector( const std::vector<size_t>& harmonics ){
  return [&harmonics]( phi_vec_t vec_phi, w_vec_t vec_weights ){
    auto qvec = qvector_t{};
    auto sum_w = double{};
    for( auto i=size_t{0}; i<vec_phi.size(); ++i ){
      auto phi = vec_phi[i];
      auto w = vec_weights[i];
      sum_w += w;
      for( auto n : harmonics ){
        qvec[n].x += w * cos( n * phi );
        qvec[n].y += w * sin( n * phi );
        qvec[n].n_entries += fabs(w) > std::numeric_limits<double>::epsilon() ? 1 : 0; 
      }
    }
    if( fabs(sum_w) < std::numeric_limits<double>::epsilon() )
      return qvec;
    for( auto harm : harmonics ){
      qvec[harm].x /= sum_w;
      qvec[harm].y /= sum_w;
    }    
    return qvec;
  };
}

// For each row of weights builds a q-vector from module positions (x, y),
// normalized by the sum of weights in that row.  The result has one entry per
// row and can be consumed as a uvector_t.
template<typename x_vec_t, typename y_vec_t, typename weights_vec_t>
inline const auto u_vector_from_positions( const std::vector<size_t>& harmonics ){
  return [harmonics]( x_vec_t vec_x, y_vec_t vec_y, weights_vec_t vec_weights_rows ){
    auto result = uvector_t{};
    result.reserve( vec_weights_rows.size() );
    for( const auto& row : vec_weights_rows ){
      auto qvec = qvector_t{};
      auto sum_w = double{};
      const auto n = std::min( { row.size(), vec_x.size(), vec_y.size() } );
      for( auto i=size_t{0}; i<n; ++i ){
        const auto w = row[i];
        sum_w += w;
        const auto phi = std::atan2(
            static_cast<double>( vec_y[i] ),
            static_cast<double>( vec_x[i] ) );
        for( auto harm : harmonics ){
          qvec[harm].x += w * std::cos( harm * phi );
          qvec[harm].y += w * std::sin( harm * phi );
          qvec[harm].n_entries += std::fabs( w ) > std::numeric_limits<double>::epsilon() ? 1 : 0;
        }
      }
      if( std::fabs( sum_w ) >= std::numeric_limits<double>::epsilon() ){
        for( auto& [harm, component] : qvec ){
          component.x /= sum_w;
          component.y /= sum_w;
        }
      }
      result.push_back( std::move( qvec ) );
    }
    return result;
  };
}

// Builds a q-vector from module positions (x, y) and weights, normalized by
// the sum of weights.
template<typename x_vec_t, typename y_vec_t, typename w_vec_t>
inline const auto q_vector_from_positions( const std::vector<size_t>& harmonics ){
  return [harmonics]( x_vec_t vec_x, y_vec_t vec_y, w_vec_t vec_weights ){
    auto qvec = qvector_t{};
    auto sum_w = double{};
    const auto n = std::min( { vec_weights.size(), vec_x.size(), vec_y.size() } );
    for( auto i=size_t{0}; i<n; ++i ){
      const auto w = vec_weights[i];
      sum_w += w;
      const auto phi = std::atan2(
          static_cast<double>( vec_y[i] ),
          static_cast<double>( vec_x[i] ) );
      for( auto harm : harmonics ){
        qvec[harm].x += w * std::cos( harm * phi );
        qvec[harm].y += w * std::sin( harm * phi );
        qvec[harm].n_entries += std::fabs( w ) > std::numeric_limits<double>::epsilon() ? 1 : 0;
      }
    }
    if( std::fabs( sum_w ) < std::numeric_limits<double>::epsilon() )
      return qvec;
    for( auto& [harm, component] : qvec ){
      component.x /= sum_w;
      component.y /= sum_w;
    }
    return qvec;
  };
}

// Builds a q-vector from Cartesian x/y components and weights:
//
//   Q_x = sum_i w_i * x_i / sum_i w_i
//   Q_y = sum_i w_i * y_i / sum_i w_i
//
// The x/y inputs can either be plain per-entry component vectors (for a
// single harmonic) or vectors of components with one component per harmonic
// in `harmonics` (as produced by ux_generator/uy_generator).
template<typename x_vec_t, typename y_vec_t, typename w_vec_t>
inline qvector_t xy_qvector(
    const x_vec_t& vec_x,
    const y_vec_t& vec_y,
    const w_vec_t& vec_weights,
    const std::vector<size_t>& harmonics ){
  auto qvec = qvector_t{};
  if( harmonics.empty() )
    return qvec;
  const auto n = std::min( { vec_x.size(), vec_y.size(), vec_weights.size() } );
  auto sum_w = double{};
  for( auto i=size_t{0}; i<n; ++i ){
    const auto w = vec_weights[i];
    sum_w += w;
    if constexpr( std::is_arithmetic_v< std::decay_t< decltype( vec_x[i] ) > > ){
      const auto harm = harmonics.front();
      qvec[harm].x += w * vec_x[i];
      qvec[harm].y += w * vec_y[i];
      qvec[harm].n_entries += fabs(w) > std::numeric_limits<double>::epsilon() ? 1 : 0;
    } else {
      for( auto j=size_t{0}; j<harmonics.size(); ++j ){
        if( j >= vec_x[i].size() || j >= vec_y[i].size() )
          continue;
        const auto harm = harmonics[j];
        qvec[harm].x += w * vec_x[i][j];
        qvec[harm].y += w * vec_y[i][j];
        qvec[harm].n_entries += fabs(w) > std::numeric_limits<double>::epsilon() ? 1 : 0;
      }
    }
  }
  if( fabs(sum_w) < std::numeric_limits<double>::epsilon() )
    return qvec;
  for( auto& [harm, component] : qvec ){
    component.x /= sum_w;
    component.y /= sum_w;
  }
  return qvec;
}

inline const auto xy_qvector_generator = []( std::vector<size_t> harmonics ){
  return [harmonics]( const auto& vec_x, const auto& vec_y, const auto& vec_weights ){
    return xy_qvector( vec_x, vec_y, vec_weights, harmonics );
  };
};


// Q-vector whose x/y components are the weighted averages of the unique-pair
// products u_i,x u_j,x and u_i,y u_j,y:
//
//   XX = [ (sum_i w_i u_i,x)^2 - sum_i w_i^2 u_i,x^2 ] / [ (sum_i w_i)^2 - sum_i w_i^2 ]
//   YY = [ (sum_i w_i u_i,y)^2 - sum_i w_i^2 u_i,y^2 ] / [ (sum_i w_i)^2 - sum_i w_i^2 ]
//
// The average is over distinct pairs.  For unordered pairs the 1/2 cancels.
inline qvector_t unique_pairs_qvector(
    const uvector_t& protons,
    const std::vector<double>& weights,
    const std::vector<size_t>& harm_array ) try {
  const auto n = std::min( protons.size(), weights.size() );
  qvector_t result;
  for( auto harm : harm_array ){
    auto sum_wx = double{0};
    auto sum_wy = double{0};
    auto sum_w2x2 = double{0};
    auto sum_w2y2 = double{0};
    auto sum_w = double{0};
    auto sum_w2 = double{0};
    auto n_entries = int{0};
    for( size_t i=0; i<n; ++i ){
      const auto w = weights[i];
      if( w <= 0. || std::isnan( w ) )
        continue;
      const auto it = protons[i].find( harm );
      if( it == protons[i].end() )
        continue;
      const auto& u = it->second;
      if( u.n_entries <= 0 )
        continue;
      n_entries++;

      sum_w += w;
      sum_w2 += w*w;

      sum_wx += w*u.x;
      sum_wy += w*u.y;

      sum_w2x2 += w*w * u.x*u.x;
      sum_w2y2 += w*w * u.y*u.y;
    }
    const auto den = sum_w * sum_w - sum_w2;
    if( fabs(den) < std::numeric_limits<double>::epsilon() )
      continue;
    const auto x = sum_wx*sum_wx - sum_w2x2;
    const auto y = sum_wy*sum_wy - sum_w2y2;
    result[harm].x = x / den;
    result[harm].y = y / den;
    result[harm].n_entries = n_entries;
  }
  return result;
} catch(std::exception& e) {
  std::cerr << __func__ << std::endl;
  throw e;
}

inline const auto unique_pairs_qvector_generator = []( std::vector<size_t> harmonics ){
  return [harmonics]( const uvector_t& protons, const std::vector<double>& weights ){
    return unique_pairs_qvector( protons, weights, harmonics );
  };
};

template<typename T>
inline const auto psi_rp_vector( const std::vector<size_t>& harmonics ){
  return [&harmonics]( T psi_rp ){
    auto result = qvector_t{};
    for( auto n : harmonics ){
      result[n] = qvec_t{ .x=cosf(n*psi_rp), .y=sinf(n*psi_rp), .n_entries=1 };
    }
    return result;
  };
}

template<typename DataFrame, typename Func>
void DefineVector( DataFrame& df, const std::string& vec_name, Func defining_function, std::vector<std::string> vec_fields ){
  df = df.Define( vec_name, defining_function, vec_fields );
}

template<typename... Args>
class QnToolsLikeWeightsFunc{
public:
  QnToolsLikeWeightsFunc(std::vector<Qn::AxisD> track_axes) : track_axes_(std::move(track_axes)) {}
  std::vector<double> operator()( Args... args ){
    weights_in_bins_ = Qn::DataContainerStatCollect{ track_axes_ };
    return Execute(args...);
  }
private:
  template<typename T, typename V, typename... LastArgs>
  std::vector<double> Execute(T vec_weights, V samples, LastArgs... args){
    for( auto i=0; i<vec_weights.size(); ++i ){
      auto coord = FormCoordinates( i, args... );
      auto w = vec_weights[i];
      auto bin = weights_in_bins_.FindBin( coord );
      if( bin > weights_in_bins_.size() )
        continue;
      if( bin < 0 )
        continue;
      weights_in_bins_[bin].Fill( 1, w, samples );
    }
    auto result_weights = std::vector<double>( vec_weights.size(), 0. );
    for( auto i=0; i<vec_weights.size(); ++i ){
      auto coord = FormCoordinates( i, args... );
      auto w = vec_weights[i];
      auto bin = weights_in_bins_.FindBin( coord );
      if( bin > weights_in_bins_.size() )
        continue;
      if( bin < 0 )
        continue;
      auto bin_weights = weights_in_bins_[bin].GetStatistics().SumWeights();
      if( fabs(bin_weights) < 1e-3 )
        continue;
      result_weights[i] = w / bin_weights;
    }
    return result_weights;
  }
  template<typename T, typename... ColumnTypes>
  std::vector<double> FormCoordinates( size_t i, T first, ColumnTypes... rest ){
    auto vec_coordinates = std::vector<double>{};
    if constexpr ( std::is_floating_point_v<T> ){
      vec_coordinates.push_back(static_cast<double>( first ) );
    } else {
      vec_coordinates.push_back(static_cast<double>( first.at(i) ) );
    }
    auto vec_rest_coord = FormCoordinates( i, rest... );
    vec_coordinates.insert( vec_coordinates.end(), vec_rest_coord.begin(), vec_rest_coord.end() );
    return vec_coordinates;
  }
  template<typename T, typename... ColumnTypes>
  std::vector<double> FormCoordinates( size_t i, T coordinate ){
    if constexpr ( std::is_floating_point_v<T> ){
      return std::vector<double>{ static_cast<double>( coordinate ) };
    }
    else{
      return std::vector<double>{ static_cast<double>( coordinate.at(i) ) };
    }
  }
  Qn::DataContainerStatCollect weights_in_bins_{};
  std::vector<Qn::AxisD> track_axes_{};
};

template<typename DataFrame, typename Func>
void DefineQnToolsLikeWeights( DataFrame& df, std::string name, Func function, std::vector<std::string> fields ){
  df = df.Define( name, function, fields );
}

inline const auto ux_generator( const std::vector<size_t>& harmonics ){
  return [&harmonics]( std::vector<float> vec_phi ){
    auto vec_results = std::vector< std::vector<double> >{};
    vec_results.reserve(vec_phi.size());
    for( auto phi : vec_phi ){
      vec_results.emplace_back();
      vec_results.back().reserve( harmonics.size() );
      for( auto h : harmonics ){
        vec_results.back().push_back( cos( h *phi ) );
      }
    }
    return vec_results;
  };
}

inline const auto uy_generator( const std::vector<size_t>& harmonics ){
  return [&harmonics]( std::vector<float> vec_phi ){
    auto vec_results = std::vector< std::vector<double> >{};
    vec_results.reserve(vec_phi.size());
    for( auto phi : vec_phi ){
      vec_results.emplace_back();
      vec_results.back().reserve( harmonics.size() );
      for( auto h : harmonics ){
        vec_results.back().push_back( sin( h *phi ) );
      }
    }
    return vec_results;
  };
}

template<typename DataFrame>
auto AddUVectorComponents( DataFrame& df, const std::string& vector_name, const std::vector<size_t>& harmonics, const std::string& phi_variable_name ) -> std::vector<std::string> {
  auto vec_defined = std::vector<std::string>{};
  vec_defined.reserve( harmonics.size() *2 );
  for( const auto& harm : harmonics ){
    auto x_name = std::string{vector_name}.append("_x").append(std::to_string(harm));
    auto y_name = std::string{vector_name}.append("_y").append(std::to_string(harm));
    df = df.Define( x_name, u_generator(harm, []( double phi ) { return std::cos(phi); } ), std::vector<std::string>{ phi_variable_name } );
    df = df.Define( y_name, u_generator(harm, []( double phi ) { return std::sin(phi); } ), std::vector<std::string>{ phi_variable_name } );
    vec_defined.push_back(x_name);
    vec_defined.push_back(y_name);
  }
  return vec_defined;
}

template<typename DataFrame>
auto AddUVectorCovariance( DataFrame& df, const std::string& vector_name, const std::vector<size_t>& harmonics, const std::string& phi_variable_name ) -> std::vector<std::string> {
  auto vec_defined = std::vector<std::string>{};
  vec_defined.reserve( harmonics.size() * harmonics.size() );
  for( auto i=size_t{0}; i < harmonics.size(); ++i ){
    auto h_a = harmonics[i];
    for( auto j=size_t{i}; j < harmonics.size(); ++j  ){
      auto h_b = harmonics[j];
      
      auto xx_name = std::string{vector_name}.append("_x").append(std::to_string(h_a)).append("x").append(std::to_string(h_b));
      auto yx_name = std::string{vector_name}.append("_y").append(std::to_string(h_a)).append("x").append(std::to_string(h_b));
      auto xy_name = std::string{vector_name}.append("_x").append(std::to_string(h_a)).append("y").append(std::to_string(h_b));
      auto yy_name = std::string{vector_name}.append("_y").append(std::to_string(h_a)).append("y").append(std::to_string(h_b));
      
      df = df.Define( xx_name, cov_generator(h_a, []( double phi ) { return std::cos(phi); }, h_b, []( double phi ) { return std::cos(phi); } ), std::vector<std::string>{ phi_variable_name } );
      df = df.Define( yx_name, cov_generator(h_a, []( double phi ) { return std::sin(phi); }, h_b, []( double phi ) { return std::cos(phi); } ), std::vector<std::string>{ phi_variable_name } );
      df = df.Define( xy_name, cov_generator(h_a, []( double phi ) { return std::cos(phi); }, h_b, []( double phi ) { return std::sin(phi); } ), std::vector<std::string>{ phi_variable_name } );
      df = df.Define( yy_name, cov_generator(h_a, []( double phi ) { return std::sin(phi); }, h_b, []( double phi ) { return std::sin(phi); } ), std::vector<std::string>{ phi_variable_name } );

      vec_defined.push_back( xx_name );
      vec_defined.push_back( yx_name );
      vec_defined.push_back( xy_name );
      vec_defined.push_back( yy_name );
    }
  }
  return vec_defined;
}




#endif // VECTOR_GENERATORS_H