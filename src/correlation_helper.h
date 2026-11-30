#ifndef CORRELATION_HELPER_H
#define CORRELATION_HELPER_H

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <iterator>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include <cmath>
#include <type_traits>
#include <functional>
#include <DataContainer.hpp>
#include <StatCalculate.hpp>
#include <Axis.hpp>

#include <ROOT/RDataFrame.hxx>
#include "vector_generators.h"


class CorrelationHelper :  public ROOT::Detail::RDF::RActionImpl<CorrelationHelper>{
public:
   /// This type is a requirement for every helper.
  using Result_t = Qn::DataContainerStatCollect;

  CorrelationHelper( std::vector< Qn::AxisD > vec_axes, size_t n_samples=100, Qn::Stat::WeightType weight_type = Qn::Stat::WeightType::OBSERVABLE ) : 
  final_result_{ new Qn::DataContainerStatCollect(vec_axes) },
  thread_results_{ std::vector<Qn::DataContainerStatCollect>{} }{
    for( auto i=size_t{0}; i<final_result_->size(); ++i ){
      final_result_->operator[](i).SetNumberOfSamples(n_samples);
      final_result_->operator[](i).SetWeightType( weight_type );
    }
    const auto n_slots = ROOT::IsImplicitMTEnabled() ? ROOT::GetThreadPoolSize() : 1;
    thread_results_.reserve( n_slots );
    for( auto i=size_t{}; i<n_slots; ++i ){
      thread_results_.emplace_back( *final_result_ );
      for( auto& bin : thread_results_.back()  ){
        bin.SetNumberOfSamples(n_samples);
        bin.SetWeightType( weight_type );
      }
    }
  }
  ~CorrelationHelper() = default;

  CorrelationHelper( CorrelationHelper&& ) = default;
  CorrelationHelper( const CorrelationHelper& ) = delete;
  CorrelationHelper& operator=( CorrelationHelper&& ) = default;
  CorrelationHelper& operator=( const CorrelationHelper& ) = delete;

  std::shared_ptr<Qn::DataContainerStatCollect> GetResultPtr() const { return final_result_; }
  void Initialize() {}
  void InitTask(TTreeReader *, unsigned int) {}

  template <typename... ColumnTypes>
  void Exec(unsigned int slot, ColumnTypes... values){ 
    Execute(slot, values...); 
  }

  void Finalize(){
    auto list = TList();
    for( const auto& obj : thread_results_ ){
      auto obj_ptr = new Qn::DataContainerStatCollect( obj );
      list.Add( obj_ptr );
    }
    final_result_->Merge( dynamic_cast<TCollection*>( &list ) );
  }
 
  std::string GetActionName(){
    return std::string{"CorrelationHelper"};
  }

private:
  template <typename T, typename V, typename... ColumnTypes>
  void Execute(unsigned int slot, T vec_val, V vec_weights, ROOT::RVec<ULong64_t> vec_samples, ColumnTypes... coordinates){
    if constexpr ( std::is_floating_point_v<T> ){
      auto coord = FormCoordinates( 0, coordinates... );
      auto bin = thread_results_[slot].FindBin( coord );
      auto weight = static_cast<double>(vec_weights);
      if( bin < 0 )
        return;
      if( bin > thread_results_[slot].size() )
        return;
      if( std::isnan( vec_val ) )
        return;
      thread_results_[slot][ bin ].Fill( vec_val, weight, vec_samples );
    } 
    else {
      for( auto i=size_t{}; i<vec_val.size(); ++i ){
        auto val = vec_val.at(i);
        auto weight = static_cast<double>(vec_weights.at(i));
        auto coord = FormCoordinates( i, coordinates... );
        auto bin = thread_results_[slot].FindBin( coord );
        if( bin > thread_results_[slot].size() )
          continue;
        if( bin < 0 )
          continue;
        if( std::isnan(val) )
          continue;
        thread_results_[slot][ bin ].Fill( val, weight, vec_samples );
      }
    }
  }
  template<typename T, typename... ColumnTypes>
  std::vector<double> FormCoordinates( size_t i, T first, ColumnTypes... rest ){
    auto vec_coordinates = std::vector<double>{};
    if constexpr ( std::is_floating_point_v<T> || std::is_integral_v<T> ){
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
    if constexpr ( std::is_floating_point_v<T> || std::is_integral_v<T> ){
      return std::vector<double>{ static_cast<double>( coordinate ) };
    }
    else{
      return std::vector<double>{ static_cast<double>( coordinate.at(i) ) };
    }
  }


  std::shared_ptr<Qn::DataContainerStatCollect> final_result_;
  std::vector< Qn::DataContainerStatCollect > thread_results_;
};

template<typename DataFrame, typename Func>
auto Define2PartCorrelation( DataFrame& df, Func corr_func, const std::string& first_name, const std::string& second_name, const std::vector< std::pair<size_t, size_t> >& harmonics  ) -> std::vector<std::string> {
  auto vec_res_names = std::vector<std::string>{};
  vec_res_names.reserve( 4*harmonics.size() );
  for( const auto& h_pair : harmonics ){
    auto h1 = h_pair.first;
    auto h2 = h_pair.second;
    auto correlation_name = std::string{first_name}.append("_").append(second_name);
    auto component_names = std::vector<std::string>(4);
    component_names[0] = std::string{correlation_name}.append("_x").append(std::to_string(h1)).append("x").append(std::to_string(h2));
    component_names[1] = std::string{correlation_name}.append("_y").append(std::to_string(h1)).append("x").append(std::to_string(h2));
    component_names[2] = std::string{correlation_name}.append("_x").append(std::to_string(h1)).append("y").append(std::to_string(h2));
    component_names[3] = std::string{correlation_name}.append("_y").append(std::to_string(h1)).append("y").append(std::to_string(h2));

    if constexpr ( std::is_same_v<qvector_t, typename Func::First_t> ){
      df = df.Define( component_names[0], [h1, h2]( qvector_t first, qvector_t second ){ return static_cast<double>(first[h1].x*second[h2].x); }, std::vector{first_name, second_name} );
      df = df.Define( component_names[1], [h1, h2]( qvector_t first, qvector_t second ){ return static_cast<double>(first[h1].y*second[h2].x); }, std::vector{first_name, second_name} );
      df = df.Define( component_names[2], [h1, h2]( qvector_t first, qvector_t second ){ return static_cast<double>(first[h1].x*second[h2].y); }, std::vector{first_name, second_name} );
      df = df.Define( component_names[3], [h1, h2]( qvector_t first, qvector_t second ){ return static_cast<double>(first[h1].y*second[h2].y); }, std::vector{first_name, second_name} );
    } 
    if constexpr ( std::is_same_v<uvector_t, typename Func::First_t> ) {
      df = df.Define( component_names[0], [h1, h2]( uvector_t first, qvector_t second ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].x * second[h2].x ); } return res; }, std::vector{first_name, second_name} );
      df = df.Define( component_names[1], [h1, h2]( uvector_t first, qvector_t second ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].y * second[h2].x ); } return res; }, std::vector{first_name, second_name} );
      df = df.Define( component_names[2], [h1, h2]( uvector_t first, qvector_t second ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].x * second[h2].y ); } return res; }, std::vector{first_name, second_name} );
      df = df.Define( component_names[3], [h1, h2]( uvector_t first, qvector_t second ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].y * second[h2].y ); } return res; }, std::vector{first_name, second_name} );
    }
    vec_res_names.insert( vec_res_names.end(), component_names.begin(), component_names.end() );
  }
  return vec_res_names;
}

template<typename U, typename V>
struct CorrFunc2Part{
  using First_t = U;
  using Second_t = U;
};

template<typename DataFrame, typename Func>
auto DefineVectorCovariance( DataFrame& df, Func corr_func, const std::string& first_name, const std::vector<size_t>& harmonics  ) -> std::vector<std::string> {
  auto vec_res_names = std::vector<std::string>{};
  vec_res_names.reserve( 4*harmonics.size() );
  for( auto i=size_t{0}; i<harmonics.size(); ++i ){
    auto h1 = harmonics.at(i);
    for( auto j=i; j<harmonics.size(); ++j ){
      auto h2 = harmonics.at(j);
      auto component_names = std::vector<std::string>(4);
      component_names[0] = std::string{first_name}.append("_x").append(std::to_string(h1)).append("x").append(std::to_string(h2));
      component_names[1] = std::string{first_name}.append("_y").append(std::to_string(h1)).append("x").append(std::to_string(h2));
      component_names[2] = std::string{first_name}.append("_x").append(std::to_string(h1)).append("y").append(std::to_string(h2));
      component_names[3] = std::string{first_name}.append("_y").append(std::to_string(h1)).append("y").append(std::to_string(h2));

      if constexpr ( std::is_same_v<qvector_t, typename Func::First_t> ){
        df = df.Define( component_names[0], [h1, h2]( qvector_t first ){ return static_cast<double>(first[h1].x*first[h2].x); }, std::vector{first_name} );
        df = df.Define( component_names[1], [h1, h2]( qvector_t first ){ return static_cast<double>(first[h1].y*first[h2].x); }, std::vector{first_name} );
        df = df.Define( component_names[2], [h1, h2]( qvector_t first ){ return static_cast<double>(first[h1].x*first[h2].y); }, std::vector{first_name} );
        df = df.Define( component_names[3], [h1, h2]( qvector_t first ){ return static_cast<double>(first[h1].y*first[h2].y); }, std::vector{first_name} );
      } 
      if constexpr ( std::is_same_v<uvector_t, typename Func::First_t> ) {
        df = df.Define( component_names[0], [h1, h2]( uvector_t first ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].x * f[h2].x ); } return res; }, std::vector{first_name} );
        df = df.Define( component_names[1], [h1, h2]( uvector_t first ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].y * f[h2].x ); } return res; }, std::vector{first_name} );
        df = df.Define( component_names[2], [h1, h2]( uvector_t first ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].x * f[h2].y ); } return res; }, std::vector{first_name} );
        df = df.Define( component_names[3], [h1, h2]( uvector_t first ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].y * f[h2].y ); } return res; }, std::vector{first_name} );
      }
  
      vec_res_names.insert( vec_res_names.end(), component_names.begin(), component_names.end() );
    }
  }
  
  return vec_res_names;
}

template<typename DataFrame, typename Func>
auto DefineVectorMeans( DataFrame& df, Func corr_func, const std::string& first_name, const std::vector<size_t>& harmonics  ) -> std::vector<std::string> {
  auto vec_res_names = std::vector<std::string>{};
  vec_res_names.reserve( 2*harmonics.size() );
  for( auto i=size_t{0}; i<harmonics.size(); ++i ){
    auto h1 = harmonics.at(i);
    
    auto component_names = std::vector<std::string>(2);
    component_names[0] = std::string{first_name}.append("_x").append(std::to_string(h1));
    component_names[1] = std::string{first_name}.append("_y").append(std::to_string(h1));

    if constexpr ( std::is_same_v<qvector_t, typename Func::First_t> ){
      df = df.Define( component_names[0], [h1]( qvector_t first ){ return static_cast<double>(first[h1].x); }, std::vector{first_name} );
      df = df.Define( component_names[1], [h1]( qvector_t first ){ return static_cast<double>(first[h1].y); }, std::vector{first_name} );
    } 
    if constexpr ( std::is_same_v<uvector_t, typename Func::First_t> ) {
      df = df.Define( component_names[0], [h1]( uvector_t first ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].x ); } return res; }, std::vector{first_name} );
      df = df.Define( component_names[1], [h1]( uvector_t first ){ std::vector<double> res{}; res.reserve( first.size() ); for( auto f : first ){ res.push_back( f[h1].y ); } return res; }, std::vector{first_name} );
    }

    vec_res_names.insert( vec_res_names.end(), component_names.begin(), component_names.end() );
    
  }
  
  return vec_res_names;
}

template<typename U>
struct CorrFunc1Part{
  using First_t = U;
};

struct x{
  float operator()(qvec_t vec) const {
    return vec.x;
  }
  const std::string name={"x"};
};

struct y{
  float operator()(qvec_t vec) const {
    return vec.y;
  }
  const std::string name={"y"};
};

struct x_pow{
  explicit x_pow( size_t power ) : power_( power ), name( "xpow" + std::to_string( power ) ) {}
  float operator()(qvec_t vec) const {
    return static_cast<float>( std::pow( vec.x, power_ ) );
  }
  size_t power_{1};
  std::string name;
};

struct y_pow{
  explicit y_pow( size_t power ) : power_( power ), name( "ypow" + std::to_string( power ) ) {}
  float operator()(qvec_t vec) const {
    return static_cast<float>( std::pow( vec.y, power_ ) );
  }
  size_t power_{1};
  std::string name;
};

template<typename T>
auto MakeComponent( T component ){
  return [component](qvec_t vec){ return component(vec); };
}

class Component{
public:
  virtual ~Component() = default;
  virtual auto operator()(qvec_t vec) const -> float = 0;
  virtual auto Name() const -> std::string = 0;
  virtual auto Clone() const -> std::unique_ptr<Component> = 0;
};

template<typename T>
class ComponentImpl : public Component {
public:
  ComponentImpl( T comp ) : comp_( std::move(comp) ) {}
  ~ComponentImpl() override = default;

  auto operator()(qvec_t vec) const -> float override {
    return comp_.operator()( vec );
  }
  auto Name() const -> std::string override {
    return comp_.name;
  }
  auto Clone() const -> std::unique_ptr<Component> override {
    return std::make_unique<ComponentImpl>(*this);
  }
private:
  T comp_{};
};

class AnyComponent{
public:
  template<typename T>
  AnyComponent( T obj, size_t harm ) : comp_impl_( new ComponentImpl<T>(obj) ), harmonic_(harm) {}

  AnyComponent( const AnyComponent& obj ) : comp_impl_{ obj.comp_impl_->Clone() }, harmonic_(obj.harmonic_) {}  
  AnyComponent& operator=( const AnyComponent& obj ) {
    comp_impl_.reset( obj.comp_impl_->Clone().release() );
    harmonic_ = obj.harmonic_;
    return *this;
  }
  AnyComponent( AnyComponent&& obj ) noexcept : comp_impl_{ std::move( obj.comp_impl_ ) }, harmonic_(obj.harmonic_) {}
  AnyComponent& operator=( AnyComponent&& obj ) noexcept {
    comp_impl_ = std::move(obj.comp_impl_);
    harmonic_ = obj.harmonic_;
    return *this;
  }

  auto operator()( std::map<size_t, qvec_t> vec ) const -> float { 
    if( vec[harmonic_].n_entries == 0 )
      return std::nanf("");
    return comp_impl_->operator()( vec[harmonic_] );
  }

  auto Name() const -> std::string {
    return std::string{comp_impl_->Name()}.append( std::to_string(harmonic_) );
  }

private:
  std::unique_ptr<Component> comp_impl_{};
  size_t harmonic_;
};

template<typename RetType, typename... Args>
class Correlator{
public:
  Correlator( std::vector<AnyComponent> components ) : components_( std::move(components) ) {}
  auto operator()( Args... args ) -> RetType {
    counter_=0;
    auto result = RetType{};
    InitResult(result, args...);
    Exec(result, args...);
    return result;
  }
private:
  std::vector< AnyComponent > components_{};
  size_t counter_{0};
  template<typename First, typename... Rest>
  auto InitResult( RetType& result, First first, Rest... rest ){
    InitResult(result, first);
  }
  template<typename First>
  auto InitResult( RetType& result, First first  ){
    if constexpr( std::is_floating_point_v<RetType> ){
      result = static_cast<RetType>(1);
    } else {
      result = RetType( first.size(), 1 );
    }
  }
  

  template<typename... Last>
  auto Exec( RetType& result, uvector_t first, Last... last ) -> void {
    Exec(result, first);
    Exec( result, last... );
  }
  auto Exec( RetType& result, uvector_t first) -> void {
    for( auto i=0; i<first.size(); ++i ){
      result[i] *= components_[counter_]( first[i] );
    }
    counter_++;
  }

  template<typename... Last>
  auto Exec( RetType& result, qvector_t first, Last... last ) -> void {
    Exec( result, first );
    Exec( result, last... );
  }
  auto Exec( RetType& result, qvector_t first ) -> void {
    if constexpr( std::is_floating_point_v<RetType> ){
      result *= components_[counter_]( first );
    } else{
      for( auto i= 0; i < result.size(); ++i ){
        result[i] *= components_[counter_]( first );
      }
    }
    counter_++;
  }
};

template<typename First, typename... Args>
class CorrelationDecorator{
public:
  using First_t = First;
  CorrelationDecorator( std::vector<std::string> vector_names, std::vector<size_t> harmonics ) : 
    vector_names_(std::move(vector_names)), 
    harmonics_(std::move(harmonics)) {
      assert(std::size(vector_names_) == std::size(harmonics_));
    }
  template<typename DF>
  auto operator()( DF& df ) const -> std::vector<std::string> {
    auto general_correlation_name = std::string{};
    std::for_each( vector_names_.begin(), vector_names_.end(), [&general_correlation_name]( const auto& name ) mutable { general_correlation_name.append(name).append("_"); } );
    auto vec_components = std::vector< std::vector< AnyComponent > >{ std::vector< AnyComponent >{} };
    auto vec_corr_names = std::vector< std::string >{ general_correlation_name };
    for( size_t i=0; i<vector_names_.size(); ++i ){
      auto upd_vec_corr_names = std::vector<std::string>{};
      auto upd_vec_components = std::vector< std::vector< AnyComponent > >{};
      for( auto j=0; j < vec_corr_names.size(); ++j ){
        upd_vec_corr_names.push_back( vec_corr_names[j]+"x"+std::to_string(harmonics_[i]) );
        upd_vec_corr_names.push_back( vec_corr_names[j]+"y"+std::to_string(harmonics_[i]) );

        auto curr_component_layout = vec_components.at(j);
        curr_component_layout.push_back( AnyComponent(x{}, harmonics_[i]) );
        upd_vec_components.emplace_back( curr_component_layout );
        curr_component_layout = vec_components.at(j);
        curr_component_layout.push_back( AnyComponent(y{}, harmonics_[i]) );
        upd_vec_components.emplace_back( curr_component_layout );
      }
      vec_corr_names = std::move(upd_vec_corr_names);
      vec_components = std::move(upd_vec_components);
    }

    if constexpr( std::is_same_v<qvector_t, First> ){
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator<double, First, Args...>{ vec_components[i] }, vector_names_ );
        std::cout << "Q-vector correlation added: " << vec_corr_names[i] << "\n";
        std::for_each( vec_components[i].begin(), vec_components[i].end(), []( const auto& comp ){ std::cout <<  comp.Name() << "()"; } );
        std::cout << "\n";
      }
    } else {
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator< std::vector<double>, First, Args...>{ vec_components[i] }, vector_names_ );
        std::cout << "u- and Q-vector correlation added: " << vec_corr_names[i] << "\n";
        std::for_each( vec_components[i].begin(), vec_components[i].end(), []( const auto& comp ){ std::cout <<  comp.Name() << "()"; } );
        std::cout << "\n";
      }
    }
    return vec_corr_names;
  }
private:
  std::vector<std::string> vector_names_{};
  std::vector<size_t> harmonics_{};
};

template<typename First, typename... Args>
class CorrelationPowerDecorator{
public:
  using First_t = First;
  CorrelationPowerDecorator( std::vector<std::string> vector_names,
                             std::vector<size_t> harmonics,
                             size_t power ) :
    vector_names_(std::move(vector_names)),
    harmonics_(std::move(harmonics)),
    power_(power) {
      assert(std::size(vector_names_) == std::size(harmonics_));
    }
  template<typename DF>
  auto operator()( DF& df ) const -> std::vector<std::string> {
    auto general_correlation_name = std::string{};
    std::for_each( vector_names_.begin(), vector_names_.end(), [&general_correlation_name]( const auto& name ) mutable { general_correlation_name.append(name).append("_"); } );
    auto vec_components = std::vector< std::vector< AnyComponent > >{ std::vector< AnyComponent >{} };
    auto vec_corr_names = std::vector< std::string >{ general_correlation_name };
    for( size_t i=0; i<vector_names_.size(); ++i ){
      auto upd_vec_corr_names = std::vector<std::string>{};
      auto upd_vec_components = std::vector< std::vector< AnyComponent > >{};
      for( auto j=0; j < vec_corr_names.size(); ++j ){
        upd_vec_corr_names.push_back( vec_corr_names[j]+"x"+std::to_string(harmonics_[i]) );
        upd_vec_corr_names.push_back( vec_corr_names[j]+"y"+std::to_string(harmonics_[i]) );

        auto curr_component_layout = vec_components.at(j);
        curr_component_layout.push_back( AnyComponent(x_pow{power_}, harmonics_[i]) );
        upd_vec_components.emplace_back( curr_component_layout );
        curr_component_layout = vec_components.at(j);
        curr_component_layout.push_back( AnyComponent(y_pow{power_}, harmonics_[i]) );
        upd_vec_components.emplace_back( curr_component_layout );
      }
      vec_corr_names = std::move(upd_vec_corr_names);
      vec_components = std::move(upd_vec_components);
    }

    for( auto& name : vec_corr_names )
      name.append( "_p" ).append( std::to_string( power_ ) );

    if constexpr( std::is_same_v<qvector_t, First> ){
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator<double, First, Args...>{ vec_components[i] }, vector_names_ );
        std::cout << "Q-vector power correlation added: " << vec_corr_names[i] << "\n";
      }
    } else {
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator< std::vector<double>, First, Args...>{ vec_components[i] }, vector_names_ );
        std::cout << "u- and Q-vector power correlation added: " << vec_corr_names[i] << "\n";
      }
    }
    return vec_corr_names;
  }
private:
  std::vector<std::string> vector_names_{};
  std::vector<size_t> harmonics_{};
  size_t power_{1};
};

// Correlation with a different power for each vector.
// Example: { "pca_proton_c", "F1" } with powers {1, 3} gives
// u_y * F1_y^3, which is needed for Cov(u_y F1_y, F1_y^2).
template<typename First, typename... Args>
class CorrelationMixedPowerDecorator{
public:
  using First_t = First;
  CorrelationMixedPowerDecorator( std::vector<std::string> vector_names,
                                  std::vector<size_t> harmonics,
                                  std::vector<size_t> powers ) :
    vector_names_(std::move(vector_names)),
    harmonics_(std::move(harmonics)),
    powers_(std::move(powers)) {
      assert(std::size(vector_names_) == std::size(harmonics_));
      assert(std::size(vector_names_) == std::size(powers_));
    }
  template<typename DF>
  auto operator()( DF& df ) const -> std::vector<std::string> {
    auto general_correlation_name = std::string{};
    std::for_each( vector_names_.begin(), vector_names_.end(), [&general_correlation_name]( const auto& name ) mutable { general_correlation_name.append(name).append("_"); } );
    auto vec_components = std::vector< std::vector< AnyComponent > >{ std::vector< AnyComponent >{} };
    auto vec_corr_names = std::vector< std::string >{ general_correlation_name };
    for( size_t i=0; i<vector_names_.size(); ++i ){
      auto upd_vec_corr_names = std::vector<std::string>{};
      auto upd_vec_components = std::vector< std::vector< AnyComponent > >{};
      for( auto j=0; j < vec_corr_names.size(); ++j ){
        upd_vec_corr_names.push_back( vec_corr_names[j]+"x"+std::to_string(harmonics_[i]) );
        upd_vec_corr_names.push_back( vec_corr_names[j]+"y"+std::to_string(harmonics_[i]) );

        auto curr_component_layout = vec_components.at(j);
        curr_component_layout.push_back( AnyComponent(x_pow{powers_[i]}, harmonics_[i]) );
        upd_vec_components.emplace_back( curr_component_layout );
        curr_component_layout = vec_components.at(j);
        curr_component_layout.push_back( AnyComponent(y_pow{powers_[i]}, harmonics_[i]) );
        upd_vec_components.emplace_back( curr_component_layout );
      }
      vec_corr_names = std::move(upd_vec_corr_names);
      vec_components = std::move(upd_vec_components);
    }

    for( auto& name : vec_corr_names ){
      for( auto power : powers_ )
        name.append( "_p" ).append( std::to_string( power ) );
    }

    if constexpr( std::is_same_v<qvector_t, First> ){
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator<double, First, Args...>{ vec_components[i] }, vector_names_ );
        std::cout << "Q-vector mixed power correlation added: " << vec_corr_names[i] << "\n";
      }
    } else {
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator< std::vector<double>, First, Args...>{ vec_components[i] }, vector_names_ );
        std::cout << "u- and Q-vector mixed power correlation added: " << vec_corr_names[i] << "\n";
      }
    }
    return vec_corr_names;
  }
private:
  std::vector<std::string> vector_names_{};
  std::vector<size_t> harmonics_{};
  std::vector<size_t> powers_{};
};

template<typename First>
class MeansDecorator{
public:
  using First_t = First;
  MeansDecorator( std::string vector_name, std::vector<size_t> harmonics ) : 
    vector_name_(std::move(vector_name)), 
    harmonics_(std::move(harmonics)) {}
  template<typename DF>
  auto operator()( DF& df ) const -> std::vector<std::string> {
    auto general_correlation_name = std::string{ vector_name_ }.append("_");
    auto vec_components = std::vector< std::vector< AnyComponent > >{};
    auto vec_corr_names = std::vector< std::string >{};
    for( size_t i=0; i<harmonics_.size(); ++i ){
      vec_corr_names.push_back( general_correlation_name + "x" + std::to_string(harmonics_[i]) );
      vec_corr_names.push_back( general_correlation_name + "y" + std::to_string(harmonics_[i]) );
      vec_components.push_back( std::vector<AnyComponent>{ AnyComponent(x{}, harmonics_[i]) } );
      vec_components.push_back( std::vector<AnyComponent>{ AnyComponent(y{}, harmonics_[i]) } );
    }

    if constexpr( std::is_same_v<qvector_t, First> ){
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator<double, First>{ vec_components[i] }, std::vector<std::string>{vector_name_} );
        std::cout << "Q-vector correlation added: " << vec_corr_names[i] << "\n";
        std::for_each( vec_components[i].begin(), vec_components[i].end(), []( const auto& comp ){ std::cout <<  comp.Name() << "()"; } );
        std::cout << "\n";
      }
    } else {
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator< std::vector<double>, First>{ vec_components[i] }, std::vector<std::string>{vector_name_} );
        std::cout << "u- and Q-vector correlation added: " << vec_corr_names[i] << "\n";
        std::for_each( vec_components[i].begin(), vec_components[i].end(), []( const auto& comp ){ std::cout <<  comp.Name() << "()"; } );
        std::cout << "\n";
      }
    }
    return vec_corr_names;
  }
private:
  std::string vector_name_{};
  std::vector<size_t> harmonics_{};
};

template<typename First>
class CovarianceDecorator{
public:
  using First_t = First;
  CovarianceDecorator( std::string vector_name, std::vector<size_t> harmonics ) : 
    vector_name_(std::move(vector_name)), 
    harmonics_(std::move(harmonics)) {}
  template<typename DF>
  auto operator()( DF& df ) const -> std::vector<std::string> {
    auto general_correlation_name = std::string{ vector_name_ }.append("_");
    auto vec_components = std::vector< std::vector< AnyComponent > >{};
    auto vec_corr_names = std::vector< std::string >{};
    for( size_t i=0; i<harmonics_.size(); ++i ){
      for( auto j=i; j<harmonics_.size(); ++j ){
        vec_corr_names.push_back( general_correlation_name + "x" + std::to_string(harmonics_[i])+ "x" + std::to_string(harmonics_[j]) );
        vec_corr_names.push_back( general_correlation_name + "y" + std::to_string(harmonics_[i])+ "x" + std::to_string(harmonics_[j]) );
        vec_corr_names.push_back( general_correlation_name + "x" + std::to_string(harmonics_[i])+ "y" + std::to_string(harmonics_[j]) );
        vec_corr_names.push_back( general_correlation_name + "y" + std::to_string(harmonics_[i])+ "y" + std::to_string(harmonics_[j]) );

        vec_components.push_back( std::vector<AnyComponent>{ AnyComponent(x{}, harmonics_[i]), AnyComponent(x{}, harmonics_[j]) } );
        vec_components.push_back( std::vector<AnyComponent>{ AnyComponent(y{}, harmonics_[i]), AnyComponent(x{}, harmonics_[j]) } );
        vec_components.push_back( std::vector<AnyComponent>{ AnyComponent(x{}, harmonics_[i]), AnyComponent(y{}, harmonics_[j]) } );
        vec_components.push_back( std::vector<AnyComponent>{ AnyComponent(y{}, harmonics_[i]), AnyComponent(y{}, harmonics_[j]) } );
      }
    }

    if constexpr( std::is_same_v<qvector_t, First> ){
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator<double, First, First>{ vec_components[i] }, std::vector<std::string>( 2, vector_name_ ) );
        std::cout << "Q-vector correlation added: " << vec_corr_names[i] << "\n";
        std::for_each( vec_components[i].begin(), vec_components[i].end(), []( const auto& comp ){ std::cout <<  comp.Name() << "()"; } );
        std::cout << "\n";
      }
    } else {
      for( auto i=size_t{0}; i<vec_corr_names.size(); ++i ){
        df = df.Define( vec_corr_names[i], Correlator< std::vector<double>, First, First>{ vec_components[i] }, std::vector<std::string>( 2, vector_name_ ) );
        std::cout << "u- and Q-vector correlation added: " << vec_corr_names[i] << "\n";
        std::for_each( vec_components[i].begin(), vec_components[i].end(), []( const auto& comp ){ std::cout <<  comp.Name() << "()"; } );
        std::cout << "\n";
      }
    }
    return vec_corr_names;
  }
private:
  std::string vector_name_{};
  std::vector<size_t> harmonics_{};
};

template<typename... Column_t>
struct CorrelationAxes{
  std::vector<std::string> axes_columns{};
  std::vector<Qn::AxisD> axes{};
};

template<typename Column_t>
struct Weight{
  std::string weight_column{};
};

template<typename Column_t>
struct Vector{
  std::string vector_column{};
};



template<typename DF>
class CorrelationHandler{
public:
  CorrelationHandler(DF& df, size_t n_samples=100) : dataframe_(df), n_samples_(n_samples) {}
  
  template<typename Decorator_t, typename Weight_t, typename... Axes_t>
  auto AddCorrelation( const Decorator_t& decorator, const Weight<Weight_t>& weight, const CorrelationAxes<Axes_t...>& axes, Qn::Stat::WeightType correlation_weight_type = Qn::Stat::WeightType::OBSERVABLE ) -> CorrelationHandler& {
    auto vec_corr_names = decorator( dataframe_ );
    for( const auto& name : vec_corr_names ){
      auto vec_columns = std::vector< std::string > { name, weight.weight_column, "samples" };
      vec_columns.insert( vec_columns.end(), axes.axes_columns.begin(), axes.axes_columns.end() );
      if constexpr ( std::is_same_v<qvector_t, typename Decorator_t::First_t>  ) {
        result_ptrs_.emplace_back(
          dataframe_.template Book< double, Weight_t, ROOT::RVec<ULong64_t>, Axes_t...>( CorrelationHelper( axes.axes, n_samples_, correlation_weight_type ), vec_columns )
        );
      } else {
        result_ptrs_.emplace_back(
          dataframe_.template Book< std::vector<double>, Weight_t, ROOT::RVec<ULong64_t>, Axes_t...>( CorrelationHelper( axes.axes, n_samples_, correlation_weight_type ), vec_columns )
        );
      }
    }
    result_names_.insert( result_names_.end(), vec_corr_names.begin(), vec_corr_names.end() );
    return *this;
  }

  // Book a single vector-valued correlation column. The column must contain
  // std::vector<double> values (one entry per particle), and the weight column
  // is applied per particle, just like the u-vector correlations.
  template<typename Weight_t, typename... Axes_t>
  auto AddVectorCorrelation( const std::string& vector_column,
                             const Weight<Weight_t>& weight,
                             const CorrelationAxes<Axes_t...>& axes,
                             Qn::Stat::WeightType correlation_weight_type = Qn::Stat::WeightType::OBSERVABLE ) -> CorrelationHandler& {
    auto vec_columns = std::vector<std::string>{ vector_column, weight.weight_column, "samples" };
    vec_columns.insert( vec_columns.end(), axes.axes_columns.begin(), axes.axes_columns.end() );
    result_ptrs_.emplace_back(
      dataframe_.template Book<std::vector<double>, Weight_t, ROOT::RVec<ULong64_t>, Axes_t...>(
        CorrelationHelper( axes.axes, n_samples_, correlation_weight_type ), vec_columns )
    );
    result_names_.push_back( vector_column );
    return *this;
  }

  template<typename Vector_t, typename Weight_t, typename... Axes_t>
  auto AddComponentMeans( const Vector<Vector_t>& vector, const std::vector<size_t>& harmonics, const Weight<Weight_t>& weight, const CorrelationAxes<Axes_t...>& axes, Qn::Stat::WeightType correlation_weight_type = Qn::Stat::WeightType::OBSERVABLE ) -> CorrelationHandler& {
    auto vec_corr_names = DefineVectorMeans(dataframe_, CorrFunc1Part<Vector_t>{}, vector.vector_column, harmonics );
    for( const auto& name : vec_corr_names ){
      auto vec_columns = std::vector< std::string > { name, weight.weight_column, "samples" };
      vec_columns.insert( vec_columns.end(), axes.axes_columns.begin(), axes.axes_columns.end() );
      if constexpr ( std::is_same_v<qvector_t, Vector_t>  ) {
        result_ptrs_.emplace_back(
          dataframe_.template Book< double, Weight_t, ROOT::RVec<ULong64_t>, Axes_t...>( CorrelationHelper( axes.axes, n_samples_, correlation_weight_type ), vec_columns )
        );
      } else {
        result_ptrs_.emplace_back(
          dataframe_.template Book< std::vector<double>, Weight_t, ROOT::RVec<ULong64_t>, Axes_t...>( CorrelationHelper( axes.axes, n_samples_, correlation_weight_type ), vec_columns )
        );
      }
    }
    result_names_.insert( result_names_.end(), vec_corr_names.begin(), vec_corr_names.end() );
    return *this;
  }

  template<typename Vector_t, typename Weight_t, typename... Axes_t>
  auto AddComponentCovariance( const Vector<Vector_t>& vector, const std::vector<size_t>& harmonics, const Weight<Weight_t>& weight, const CorrelationAxes<Axes_t...>& axes, Qn::Stat::WeightType correlation_weight_type = Qn::Stat::WeightType::OBSERVABLE ) -> CorrelationHandler& {
    auto vec_corr_names = DefineVectorCovariance(dataframe_, CorrFunc1Part<Vector_t>{}, vector.vector_column, harmonics );
    for( const auto& name : vec_corr_names ){
      auto vec_columns = std::vector< std::string > { name, weight.weight_column, "samples" };
      vec_columns.insert( vec_columns.end(), axes.axes_columns.begin(), axes.axes_columns.end() );
      if constexpr ( std::is_same_v<qvector_t, Vector_t>  ) {
        result_ptrs_.emplace_back(
          dataframe_.template Book< double, Weight_t, ROOT::RVec<ULong64_t>, Axes_t...>( CorrelationHelper( axes.axes, n_samples_, correlation_weight_type ), vec_columns )
        );
      } else {
        result_ptrs_.emplace_back(
          dataframe_.template Book< std::vector<double>, Weight_t, ROOT::RVec<ULong64_t>, Axes_t...>( CorrelationHelper( axes.axes, n_samples_, correlation_weight_type ), vec_columns )
        );
      }
    }
    result_names_.insert( result_names_.end(), vec_corr_names.begin(), vec_corr_names.end() );
    return *this;
  }

  auto DumpCorrelations( TFile* file_out ){
    file_out->cd();
    std::for_each( result_ptrs_.begin(), result_ptrs_.end(), [this, i=0]( auto& p ) mutable { p->Write( result_names_[i].c_str() ); ++i; } );
  }

private:
  DF& dataframe_;
  size_t n_samples_{};
  std::vector< ROOT::RDF::RResultPtr< Qn::DataContainerStatCollect > > result_ptrs_{};
  std::vector< std::string > result_names_{};

};

#endif // CORRELATION_HELPER_H  