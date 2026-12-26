/*--------------------------------------------------------------------------*/
/*-------------------- File IntermittentUnitBlock.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the IntermittentUnitBlock class.
 *
 * \author Rafael Durbano Lobato \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Ali Ghezelsoflu \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Rafael Durbano Lobato, Antonio Frangioni,
 *                      Ali Ghezelsoflu, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <iostream>

#include <random>

#include <map>

#include "IntermittentUnitBlock.h"

#include "LinearFunction.h"

#include "FRealObjective.h"

#include "UnitBlock.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

namespace
{

// kappa times a bound of the power, an infinite bound staying infinite
// whatever kappa is (also 0, where the product would be NaN), as in
// BatteryUnitBlock
double kappa_bound( double kappa , double bound )
{
 return( std::isinf( bound ) ? bound : kappa * bound );
 }

}  // end( unnamed namespace )

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register IntermittentUnitBlock to the Block factory
SMSpp_insert_in_factory_cpp_1( IntermittentUnitBlock );

// register IntermittentUnitBlockSolution to the Solution factory
SMSpp_insert_in_factory_cpp_0( IntermittentUnitBlockSolution );

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS OF IntermittentUnitBlock -------------------*/
/*--------------------------------------------------------------------------*/

IntermittentUnitBlock::~IntermittentUnitBlock()
{
 Constraint::clear( min_power_Const );
 Constraint::clear( max_power_Const );
 Constraint::clear( active_power_bounds_design_Const );
 Constraint::clear( active_power_bounds_Const );

 design_bound_Const.clear();

 objective.clear();
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::deserialize( const netCDF::NcGroup & group )
{
 // Deserialize data from the base class
 UnitBlock::deserialize( group );

 // Mandatory variables

 ::deserialize( group , "MaxPower" , f_time_horizon , v_MaxPower ,
                false , true , v_change_intervals );

 // Optional variables

 if( ::deserialize( group , f_InvestmentCost , "InvestmentCost" ) ) {
  ::deserialize( group , f_MinCapacityDesign , "MinCapacityDesign" );
  ::deserialize( group , f_MaxCapacityDesign , "MaxCapacityDesign" );
  }

 if( ! ::deserialize( group , "MinPower" , f_time_horizon , v_MinPower ,
                      true , true , v_change_intervals ) )
  v_MinPower.resize( f_time_horizon );

 if( ! ::deserialize( group , "InertiaPower" , f_time_horizon ,
		      v_InertiaPower , true , true , v_change_intervals ) )
  v_InertiaPower.resize( f_time_horizon );

 if( ! ::deserialize( group , "ActivePowerCost" , f_time_horizon ,
                      v_ActivePowerCost , true , true , v_change_intervals ) )
  v_ActivePowerCost.resize( f_time_horizon );

 if ( ! ::deserialize( group , f_MaxGeneration, "MaxGeneration" ))
  f_MaxGeneration = Inf< double >();

 if ( ! ::deserialize( group , f_MinGeneration , "MinGeneration" ))
  f_MinGeneration = -Inf< double >();

 ::deserialize( group , f_gamma , "Gamma" );

 ::deserialize( group , f_kappa , "Kappa" );

 // variables for AC elements
 if( ::deserialize( group , "MaxReactivePower" , f_time_horizon ,
		    v_MaxReactivePower , true , true , v_change_intervals ) )
  if( std::all_of( v_MaxReactivePower.begin() , v_MaxReactivePower.end() ,
		   []( double i ) { return( i == 0 ); } ) )
   v_MaxReactivePower.clear();

 if( ::deserialize( group , "MinReactivePower" , f_time_horizon ,
		    v_MinReactivePower , true , true , v_change_intervals ) )
  if( std::all_of( v_MinReactivePower.begin() , v_MinReactivePower.end() ,
		   []( double i ) { return( i == 0 ); } ) )
   v_MinReactivePower.clear();

 if( f_max_power_epsilon > 0 )
  for( Index t = 0 ; t < f_time_horizon ; ++t )
   if( v_MaxPower[ t ] == 0.0 )
    v_MaxPower[ t ] = f_max_power_epsilon;

 check_data_consistency();

 }  // end( IntermittentUnitBlock::deserialize )

/*--------------------------------------------------------------------------*/

/*
std::vector< std::string > IntermittentUnitBlock::expected_dims( void )
 const {
 static const std::vector< std::string > ed = { };

 auto ret = UnitBlock::expected_dims();
 ret.insert( ret.end() , ed.begin() , ed.end() );

 return( ret );
 }

----------------------------------------------------------------------------*/

std::vector< std::string > IntermittentUnitBlock::expected_vars( void )
 const {
 static const std::vector< std::string > ev =
 { "InvestmentCost" , "MinCapacityDesign" , "MaxCapacityDesign" ,
   "MaxCapacity" , "MinPower" , "MaxPower" , "InertiaPower" ,
   "ActivePowerCost", "Gamma" , "Kappa", "MinReactivePower",
   "MaxReactivePower", "MaxGeneration", "MinGeneration"
   };

 auto ret = UnitBlock::expected_vars();
 ret.insert( ret.end() , ev.begin() , ev.end() );

 return( ret );
 }

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::check_data_consistency( void ) const
{
 // Min/Max capacity design

 if( f_MinCapacityDesign < 0 )
  throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                           "MinCapacityDesign must be nonnegative." ) );

 // Continue case (MaxCapacityDesign > 0): MinCapacityDesign <=
 // MaxCapacityDesign
 if( ( f_MaxCapacityDesign > 0 ) &&
     ( f_MinCapacityDesign > f_MaxCapacityDesign ) )
  throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                           "MinCapacityDesign > MaxCapacityDesign." ) );

 // Unitary case (|MaxCapacityDesign| == 1): MinCapacityDesign <= 1
 if( ( std::abs( f_MaxCapacityDesign ) == 1 ) &&
     ( f_MinCapacityDesign > 1.0 ) )
  throw( std::logic_error(
    "IntermittentUnitBlock::check_data_consistency: "
    "MinCapacityDesign must be <= 1 when |MaxCapacityDesign| == 1." ) );

 // Integer case (max < 0): MinCapacityDesign <= |MaxCapacityDesign|
 if( ( f_MaxCapacityDesign < 0 ) &&
     ( f_MinCapacityDesign > -f_MaxCapacityDesign ) )
  throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                           "MinCapacityDesign > |MaxCapacityDesign| for "
                           "integer design." ) );

 // Scale and design granularity are two equivalent ways to model multiple
 // identical modules; combining them with both > 1 over-counts the fleet.
 if( ( get_scale() != 1 ) && ( std::abs( f_MaxCapacityDesign ) > 1 ) )
  throw( std::logic_error(
    "IntermittentUnitBlock::check_data_consistency: "
    "cannot combine Scale != 1 with "
    "|MaxCapacityDesign| > 1; they represent the "
    "same multi-module fleet and would double-count." ) );

 // Minimum and maximum power

 assert( v_MinPower.size() == f_time_horizon );
 assert( v_MaxPower.size() == f_time_horizon );

 for( Index t = 0 ; t < f_time_horizon ; ++t ) {
  if( v_MinPower[ t ] > v_MaxPower[ t ] )
   throw( std::logic_error(
     "IntermittentUnitBlock::check_data_consistency: "
     "minimum power at time " + std::to_string( t ) +
     " is " + std::to_string( v_MinPower[ t ] ) +
     ", which is greater than the maximum power, which "
     "is " + std::to_string( v_MaxPower[ t ] ) + "." ) );
  // a design multiplies the powers in its rows, where an infinite one would
  // be an infinite coefficient
  if( ( f_InvestmentCost != 0 ) &&
      ( std::isinf( v_MinPower[ t ] ) || std::isinf( v_MaxPower[ t ] ) ) )
   throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                            "the power at time " + std::to_string( t ) +
                            " is infinite, which a unit with a design "
                            "(InvestmentCost != 0) does not support." ) );

 }
 
 // Maximum generation no lower than Minimum Generation
 if( ( f_MaxGeneration < f_MinGeneration ) )
  throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                           "MaxGeneration must be >= MinGeneration." ) );

 // Gamma

 if( ( f_gamma < 0 ) || ( f_gamma > 1 ) )
  throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                            "gamma must be between 0 and 1, but it is " +
                            std::to_string( f_gamma ) + "." ) );

 // Kappa

 if( f_kappa < 0 )
  throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                            "kappa must be nonnegative, but it is" +
                            std::to_string( f_kappa ) + "." ) );

 if( ! v_InertiaPower.empty() ) {
  assert( v_InertiaPower.size() == f_time_horizon );
  for( Index t = 0 ; t < f_time_horizon ; ++t )
   if( v_InertiaPower[ t ] < 0 )
    throw( std::logic_error( "IntermittentUnitBlock::check_data_consistency: "
                              "inertia power for time " + std::to_string( t ) +
                              " must be nonnegative, but it is" +
                              std::to_string( v_InertiaPower[ t ] ) + "." ) );
 }

}  // end( IntermittentUnitBlock::check_data_consistency )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::generate_abstract_variables( Configuration * stvv )
{
 if( variables_generated() )  // variables have already been generated
  return;                     // nothing to do

 UnitBlock::generate_abstract_variables( stvv );

 // Design Variable
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( f_InvestmentCost != 0 ) {
  if( f_MaxCapacityDesign < 0 ) {
   // integer design in {0, ..., |MaxCapacityDesign|}; reduces to binary
   // {0,1} when |MaxCapacityDesign| == 1.
   if( std::abs( f_MaxCapacityDesign ) == 1.0 )
    design.set_type( ColVariable::kBinary );
   else
    design.set_type( ColVariable::kInteger );
  }
  else
   design.set_type( ColVariable::kNonNegative );
  add_static_variable( design , "x_intermittent" );
  }
 else
  design.set_value( std::numeric_limits< double >::quiet_NaN() );

 // Active Power Variable - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 v_active_power.resize( f_time_horizon );
 for( auto & var : v_active_power )
  var.set_type( ColVariable::kContinuous );
 add_static_variable( v_active_power , "p_intermittent" );

 // Reactive Power Variable, if any - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( f_reactive_power ) {
  v_reactive_power.resize( f_time_horizon );
  for( auto & var : v_reactive_power )
   var.set_type( ColVariable::kNonNegative );
  add_static_variable( v_reactive_power , "q_intermittent" );
  }

 // Primary Spinning Reserve Variable - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( reserve_vars & 1u )  // if UCBlock has primary demand variables
  if( f_gamma != 0 ) {  // if unit produces any reserve
   v_primary_spinning_reserve.resize( f_time_horizon );
   for( auto & var : v_primary_spinning_reserve )
    var.set_type( ColVariable::kNonNegative );
   add_static_variable( v_primary_spinning_reserve , "pr_intermittent" );
  }

 // Secondary Spinning Reserve Variable - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( reserve_vars & 2u )  // if UCBlock has secondary demand variables
  if( f_gamma != 0 ) {  // if unit produces any reserve
   v_secondary_spinning_reserve.resize( f_time_horizon );
   for( auto & var : v_secondary_spinning_reserve )
    var.set_type( ColVariable::kNonNegative );
   add_static_variable( v_secondary_spinning_reserve , "sr_intermittent" );
  }

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 set_variables_generated();

 }  // end( IntermittentUnitBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::generate_abstract_constraints(
						     Configuration * stcc )
{
 if( constraints_generated() )  // constraints have already been generated
  return;                       // nothing to do

 LinearFunction::v_coeff_pair vars;

 if( f_InvestmentCost == 0 ) {

  // the reserve Variable are the only terms these two rows carry beyond the
  // active power: without them the rows reduce to the two sides of the
  // active power bound below, which reaches the solver as a bound
  const bool has_reserve = ( f_gamma != 0 ) && ( reserve_vars & 3u );

  // Minimum power constraints

  if( has_reserve ) {

   min_power_Const.resize( f_time_horizon );

   for( Index t = 0 ; t < f_time_horizon ; ++t ) {

    vars.push_back( std::make_pair( &v_active_power[ t ] , 1.0 ) );

    if( reserve_vars & 1u )  // if UCBlock has primary demand variables
     vars.push_back( std::make_pair( &v_primary_spinning_reserve[ t ] ,
                                     -1.0 ) );
    if( reserve_vars & 2u )  // if UCBlock has secondary demand variables
     vars.push_back( std::make_pair( &v_secondary_spinning_reserve[ t ] ,
                                     -1.0 ) );

    min_power_Const[ t ].set_lhs( kappa_bound( f_kappa , v_MinPower[ t ] ) );
    min_power_Const[ t ].set_rhs( Inf< double >() );
    min_power_Const[ t ].set_function(
     new LinearFunction( std::move( vars ) ) );
   }

   add_static_constraint( min_power_Const , "MinPower_Intermittent" );
  }

  // Maximum power constraints

  if( has_reserve ) {

   max_power_Const.resize( f_time_horizon );

   for( Index t = 0 ; t < f_time_horizon ; ++t ) {

    vars.push_back( std::make_pair( &v_active_power[ t ] , f_gamma ) );

    if( reserve_vars & 1u )  // if UCBlock has primary demand variables
     vars.push_back( std::make_pair( &v_primary_spinning_reserve[ t ] ,
                                     1.0 ) );
    if( reserve_vars & 2u )  // if UCBlock has secondary demand variables
     vars.push_back( std::make_pair( &v_secondary_spinning_reserve[ t ] ,
                                     1.0 ) );

    max_power_Const[ t ].set_lhs( -Inf< double >() );
    max_power_Const[ t ].set_rhs(
      kappa_bound( f_gamma * f_kappa , v_MaxPower[ t ] ) );
    max_power_Const[ t ].set_function(
     new LinearFunction( std::move( vars ) ) );
   }

   add_static_constraint( max_power_Const , "MaxPower_Intermittent" );
  }

  // Active power bounds constraints

  active_power_bounds_Const.resize( f_time_horizon );

  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   active_power_bounds_Const[ t ].set_lhs(
     kappa_bound( f_kappa , v_MinPower[ t ] ) );
   active_power_bounds_Const[ t ].set_rhs(
     kappa_bound( f_kappa , v_MaxPower[ t ] ) );
   active_power_bounds_Const[ t ].set_variable( &v_active_power[ t ] );
  }

  add_static_constraint( active_power_bounds_Const ,
                         "ActivePower_Intermittent" );

 } else {

  // Active power bounds design constraints

  // the lower fence carries the design Variable with coefficient
  // - f_kappa * v_MinPower[ t ]: with no minimum power the design drops out
  // of it and what is left is the sign of the active power, which reaches
  // the solver as a bound rather than as a row
  const bool has_min_power = std::any_of( v_MinPower.begin() ,
                                          v_MinPower.end() ,
                                          []( double p ) {
                                           return( p != 0 );
                                           } );

  active_power_bounds_design_Const.resize(
   boost::multi_array< FRowConstraint , 2 >::extent_gen()
   [ has_min_power ? 2 : 1 ][ f_time_horizon ] );

  const Index max_row = has_min_power ? 1 : 0;

  for( Index t = 0 ; t < f_time_horizon ; ++t ) {

   // Lower bound of the active power design constraints:
   //
   //      v_MinPower x <= v_active_power
   // => 0 <= v_active_power - v_MinPower x

   if( has_min_power ) {
    vars.push_back( std::make_pair( &v_active_power[ t ] , 1.0 ) );
    vars.push_back( std::make_pair( &design , -f_kappa * v_MinPower[ t ] ) );

    active_power_bounds_design_Const[ 0 ][ t ].set_lhs( 0.0 );
    active_power_bounds_design_Const[ 0 ][ t ].set_rhs( Inf< double >() );
    active_power_bounds_design_Const[ 0 ][ t ].set_function(
     new LinearFunction( std::move( vars ) ) );
    }

   // Upper bound of the active power design constraints:
   //
   //      v_active_power <= v_MaxPower x
   // => v_active_power - v_MaxPower x <= 0

   vars.push_back( std::make_pair( &v_active_power[ t ] , 1.0 ) );
   vars.push_back( std::make_pair( &design , -f_kappa * v_MaxPower[ t ] ) );

   active_power_bounds_design_Const[ max_row ][ t ].set_lhs(
     -Inf< double >() );
   active_power_bounds_design_Const[ max_row ][ t ].set_rhs( 0.0 );
   active_power_bounds_design_Const[ max_row ][ t ].set_function(
    new LinearFunction( std::move( vars ) ) );
  }

  add_static_constraint( active_power_bounds_design_Const ,
                         "ActivePower_Design_Intermittent" );

  // the reserve fences (1)-(2), with the installed capacity x in front of
  // the minimum and maximum power: kappa MinP x and kappa MaxP x are
  // coefficients of the design Variable rather than right-hand sides

  if( ( f_gamma != 0 ) && ( reserve_vars & 3u ) ) {
   min_power_Const.resize( f_time_horizon );
   max_power_Const.resize( f_time_horizon );

   for( Index t = 0 ; t < f_time_horizon ; ++t ) {
    // p - pr - sr - kappa MinP x >= 0
    vars.push_back( std::make_pair( &v_active_power[ t ] , 1.0 ) );
    if( reserve_vars & 1u )
     vars.push_back( std::make_pair( &v_primary_spinning_reserve[ t ] ,
                                     -1.0 ) );
    if( reserve_vars & 2u )
     vars.push_back( std::make_pair( &v_secondary_spinning_reserve[ t ] ,
                                     -1.0 ) );
    vars.push_back( std::make_pair( &design , -f_kappa * v_MinPower[ t ] ) );

    min_power_Const[ t ].set_lhs( 0.0 );
    min_power_Const[ t ].set_rhs( Inf< double >() );
    min_power_Const[ t ].set_function(
     new LinearFunction( std::move( vars ) ) );

    // gamma p + pr + sr - gamma kappa MaxP x <= 0
    vars.push_back( std::make_pair( &v_active_power[ t ] , f_gamma ) );
    if( reserve_vars & 1u )
     vars.push_back( std::make_pair( &v_primary_spinning_reserve[ t ] ,
                                     1.0 ) );
    if( reserve_vars & 2u )
     vars.push_back( std::make_pair( &v_secondary_spinning_reserve[ t ] ,
                                     1.0 ) );
    vars.push_back( std::make_pair( &design ,
                                    -f_gamma * f_kappa * v_MaxPower[ t ] ) );

    max_power_Const[ t ].set_lhs( -Inf< double >() );
    max_power_Const[ t ].set_rhs( 0.0 );
    max_power_Const[ t ].set_function(
     new LinearFunction( std::move( vars ) ) );
    }

   add_static_constraint( min_power_Const , "MinPower_Intermittent" );
   add_static_constraint( max_power_Const , "MaxPower_Intermittent" );
   }

  // the lower fence of a unit with no minimum power, as a bound

  if( ! has_min_power ) {
   active_power_bounds_Const.resize( f_time_horizon );

   for( Index t = 0 ; t < f_time_horizon ; ++t ) {
    active_power_bounds_Const[ t ].set_lhs( 0.0 );
    active_power_bounds_Const[ t ].set_rhs( Inf< double >() );
    active_power_bounds_Const[ t ].set_variable( &v_active_power[ t ] );
    }

   add_static_constraint( active_power_bounds_Const ,
                          "ActivePower_Intermittent" );
   }

  // Design bounds. f_MaxCapacityDesign < 0 selects integer design with
  // bound |f_MaxCapacityDesign|; f_MaxCapacityDesign >= 0 selects
  // continuous design with bound f_MaxCapacityDesign.
  const bool is_integer_design = ( f_MaxCapacityDesign < 0.0 );
  const double lb = std::max( 0.0 , f_MinCapacityDesign );
  const double ub = std::abs( f_MaxCapacityDesign );

  // always a row, also when both bounds are 1 (the asset is then built)
  design_bound_Const.set_lhs( lb );
  design_bound_Const.set_rhs( ub );
  design_bound_Const.set_variable( &design );

  add_static_constraint( design_bound_Const , "DesignBound_Intermittent" );

  if( is_integer_design )
   design.is_integer( true , eNoMod );
 }

 // reactive power bounds constraints (if any) - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( f_reactive_power && 
     ( ( ! v_MinReactivePower.empty() ) || ( ! v_MaxReactivePower.empty() ) )
     ) {
  if( ReactivePower_Bound_Const.empty() )
   ReactivePower_Bound_Const.resize( f_time_horizon );

  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   ReactivePower_Bound_Const[ t ].set_rhs( get_max_reactive_power( t ) );
   ReactivePower_Bound_Const[ t ].set_lhs( get_min_reactive_power( t ) );
   ReactivePower_Bound_Const[ t ].set_variable( & v_reactive_power[ t ] );
   }

  add_static_constraint( ReactivePower_Bound_Const ,
			 "ReactivePowerBound_intermittent" );

  /*!! Link between active and reactive power
  Reactive_2_Active_Const.resize( f_time_horizon );

  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   // Q(t) - P(t) <= 0
   auto lfunc = new LinearFunction();
   lfunc->add_variable( &v_active_power[ t ], -1.0 );
   lfunc->add_variable( &v_reactive_power[ t ], 1.0 );

   Reactive_2_Active_Const[ t ].set_lhs( -Inf< double >() );
   Reactive_2_Active_Const[ t ].set_rhs( 0.0 );
   Reactive_2_Active_Const[ t ].set_function( lfunc );
   }

  add_static_constraint( Reactive_2_Active_Const, "QandP_inter" );
  !!*/
  }

 // Maximum and Minimum generation constraints (if any)
 if( ( f_MaxGeneration < Inf< double >() ) ||
     ( f_MinGeneration > -Inf< double >() ) ) {

  LinearFunction::v_coeff_pair vpair( f_time_horizon ,
    std::make_pair( nullptr , 1 ) );
  for( Index t = 0 ; t < f_time_horizon ; ++t )
   vpair[ t ].first = &v_active_power[ t ];
  
  MaxMinGeneration_Const.set_lhs( f_MinGeneration );
  MaxMinGeneration_Const.set_rhs( f_MaxGeneration );
  MaxMinGeneration_Const.set_function(
    new LinearFunction( std::move( vpair ) ) );
  
  add_static_constraint( MaxMinGeneration_Const ,
			 "MaxMinGeneration_intermittent" );
 }

 set_constraints_generated();

 }  // end( IntermittentUnitBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::generate_objective( Configuration * objc )
{
 if( objective_generated() )  // Objective has already been generated
  return;                     // nothing to do

 auto lf = new LinearFunction();

 if( f_InvestmentCost != 0 )
  lf->add_variable( &design , f_InvestmentCost );

 if( ! v_ActivePowerCost.empty() )
  for( Index t = 0 ; t < f_time_horizon ; ++t )
   lf->add_variable( &v_active_power[ t ] ,
		     v_ActivePowerCost[ t ] );

 objective.set_function( lf );
 objective.set_sense( Objective::eMin );

 // Set Block objective
 this->set_objective( &objective , eNoMod );

 set_objective_generated();

}  // end( IntermittentUnitBlock::generate_objective )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_BlockConfig( BlockConfig * newBC ,
                                             bool deleteold )
{
 UnitBlock::set_BlockConfig( newBC , deleteold );

 if( ! f_BlockConfig )
  return;

 if( auto config = dynamic_cast< SimpleConfiguration< double > * >
     ( f_BlockConfig->f_extra_Configuration ) )
  f_max_power_epsilon = config->f_value;

 }  // end( IntermittentUnitBlock::set_BlockConfig )

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR CHECKING THE IntermittentUnitBlock -------------*/
/*--------------------------------------------------------------------------*/

bool IntermittentUnitBlock::is_feasible( bool useabstract ,
                                         Configuration * fsbc )
{
 // Retrieve the tolerance and the type of violation.
 double tol = DefaultFeasTol;
 bool rel_viol = true;

 // Try to extract, from "c", the parameters that determine feasibility.
 // If it succeeds, it sets the values of the parameters and returns
 // true. Otherwise, it returns false.
 auto extract_parameters = [ & tol , & rel_viol ]( Configuration * c )
  -> bool {
  if( auto tc = dynamic_cast< SimpleConfiguration< double > * >( c ) ) {
   tol = tc->f_value;
   return( true );
  }
  if( auto tc = dynamic_cast<
		 SimpleConfiguration< std::pair< double , int > > * >( c ) ) {
   tol = tc->f_value.first;
   rel_viol = tc->f_value.second;
   return( true );
  }
  return( false );
 };

 if( ( ! extract_parameters( fsbc ) ) && f_BlockConfig )
  // if the given Configuration is not valid, try the one from the BlockConfig
  extract_parameters( f_BlockConfig->f_is_feasible_Configuration );

 return(
  UnitBlock::is_feasible( useabstract )
  // Variables
  && ColVariable::is_feasible( v_active_power , tol )
  && ColVariable::is_feasible( v_reactive_power , tol )
  && ColVariable::is_feasible( v_primary_spinning_reserve , tol )
  && ColVariable::is_feasible( v_secondary_spinning_reserve , tol )
  // Constraints
  && RowConstraint::is_feasible( min_power_Const , tol , rel_viol )
  && RowConstraint::is_feasible( design_bound_Const , tol , rel_viol )
  && RowConstraint::is_feasible( max_power_Const , tol , rel_viol )
  && RowConstraint::is_feasible( active_power_bounds_design_Const , tol ,
				 rel_viol )
  && RowConstraint::is_feasible( active_power_bounds_Const , tol , rel_viol )
  && RowConstraint::is_feasible( ReactivePower_Bound_Const , tol ,
				 rel_viol ) );

}  // end( IntermittentUnitBlock::is_feasible )

/*--------------------------------------------------------------------------*/
/*--- METHODS FOR LOADING, PRINTING & SAVING THE IntermittentUnitBlock -----*/
/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::serialize( netCDF::NcGroup & group ) const
{
 UnitBlock::serialize( group );

 // Serialize scalar variables

 if( f_InvestmentCost != 0 ) {
  ::serialize( group , "InvestmentCost" , netCDF::NcDouble() ,
               f_InvestmentCost );
  if( f_MinCapacityDesign != 0 )
   ::serialize( group , "MinCapacityDesign" , netCDF::NcDouble() ,
                f_MinCapacityDesign );
  if( f_MaxCapacityDesign != 1 )
   ::serialize( group , "MaxCapacityDesign" , netCDF::NcDouble() ,
                f_MaxCapacityDesign );
 }


 ::serialize( group , "Gamma" , netCDF::NcDouble() , f_gamma );
 ::serialize( group , "Kappa" , netCDF::NcDouble() , f_kappa );

 ::serialize( group , "MaxGeneration" , netCDF::NcDouble() , f_MaxGeneration );
 ::serialize( group , "MinGeneration" , netCDF::NcDouble() , f_MinGeneration );

 // Serialize one-dimensional variables

 auto TimeHorizon = group.getDim( "TimeHorizon" );
 auto NumberIntervals = group.getDim( "NumberIntervals" );

 /* This lambda identifies the appropriate dimension for the given variable
  * (whose name is "var_name") and serializes the variable. The variable may
  * have any of the following dimensions: TimeHorizon, NumberIntervals,
  * 1. "allow_scalar_var" indicates whether the variable can be serialized as
  * a scalar variable (in which case the variable must have dimension 1). */
 auto serialize = [ &group , &TimeHorizon , &NumberIntervals ](
    const std::string & var_name , const std::vector< double > & data ,
    const netCDF::NcType & ncType = netCDF::NcDouble() ,
    bool allow_scalar_var = true ) {
  if( data.empty() )
   return;
  netCDF::NcDim dimension;
  if( data.size() == TimeHorizon.getSize() )
   dimension = TimeHorizon;
  else if( data.size() == NumberIntervals.getSize() )
   dimension = NumberIntervals;
  else if( data.size() != 1 )
   throw( std::logic_error(
    "IntermittentUnitBlock::serialize: invalid dimension for variable " +
    var_name + ": " + std::to_string( data.size() ) +
    ". Its dimension must be one of the following: TimeHorizon, "
    "NumberIntervals, 1" ) );

  ::serialize( group , var_name , ncType , dimension , data ,
               allow_scalar_var );
 };

 serialize( "MinPower" , v_MinPower );
 serialize( "MaxPower" , v_MaxPower );
 serialize( "InertiaPower" , v_InertiaPower );
 serialize( "ActivePowerCost" , v_ActivePowerCost );
 serialize( "MaxReactivePower" , v_MaxReactivePower );
 serialize( "MinReactivePower" , v_MinReactivePower );

 }  // end( IntermittentUnitBlock::serialize )

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

Solution * IntermittentUnitBlock::get_Solution( Configuration * csolc ,
						bool emptys )
{
 Index wsol = 15;
 if( ( ! csolc ) && f_BlockConfig )
  csolc = f_BlockConfig->f_solution_Configuration;

 if( auto config = dynamic_cast< SimpleConfiguration< int > * >( csolc ) )
  wsol = config->f_value;

 // call the method of the base class
 auto * sol = dynamic_cast< IntermittentUnitBlockSolution * >(
		                  UnitBlock::get_Solution( csolc , emptys ) );
 assert( sol );

 if( ! emptys )
  sol->read( this );

 return( sol );
 }

/*--------------------------------------------------------------------------*/

UnitBlockSolution * IntermittentUnitBlock::new_Solution( void ) const {
 return( new IntermittentUnitBlockSolution() );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ METHODS FOR CHANGING DATA -----------------------*/
/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::update_reserve_row( Index t , bool max_side ,
                                                c_ModParam issueAMod )
{
 auto & row = max_side ? max_power_Const[ t ] : min_power_Const[ t ];
 const double value = max_side
			? kappa_bound( f_gamma * f_kappa , v_MaxPower[ t ] )
			: kappa_bound( f_kappa , v_MinPower[ t ] );

 if( f_InvestmentCost == 0 ) {  // the value is a side of the row
  if( max_side )
   row.set_rhs( value , issueAMod );
  else
   row.set_lhs( value , issueAMod );
  return;
  }

 // with a design the value multiplies the design Variable in the row
 auto f = static_cast< LinearFunction * >( row.get_function() );
 const auto design_idx = f->is_active( &design );
 if( design_idx == Inf< Index >() )
  throw( std::logic_error( "IntermittentUnitBlock::update_reserve_row: "
                           "expected Variable not found in the reserve "
                           "Constraints." ) );

 f->modify_coefficient( design_idx , -value , issueAMod );

 }  // end( IntermittentUnitBlock::update_reserve_row )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::update_max_power_in_cnstrs( const Subset & time ,
                                                        c_ModParam issueAMod )
{
 // the whole cascade is one group, so that a Solver can change every side
 // with one call and every coefficient with another, instead of paying a
 // call per period; if the caller has a channel of its own the group goes
 // inside it, since what it groups is logically one thing with this
 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 if( ! max_power_Const.empty() )
  for( auto t : time )
   update_reserve_row( t , true , nAM );

 // with a design the bound is only the lower fence, its right-hand side
 // stays infinite and the maximum power is a coefficient of the row below
 if( ( ! active_power_bounds_Const.empty() ) && ( f_InvestmentCost == 0 ) )
  for( auto t : time )
   active_power_bounds_Const[ t ].set_rhs(
     kappa_bound( f_kappa , v_MaxPower[ t ] ) , nAM );

 // when InvestmentCost != 0 the upper bound on the active power is
 // v_active_power - f_kappa * v_MaxPower * design <= 0, so v_MaxPower is a
 // coefficient of the design Variable rather than a right-hand side
 if( ! active_power_bounds_design_Const.empty() )
  for( auto t : time ) {
   auto f = static_cast< LinearFunction * >(
    active_power_bounds_design_Const[ design_max_row() ][ t ].get_function() );

   const auto design_idx = f->is_active( &design );
   if( design_idx == Inf< Index >() )
    throw( std::logic_error(
     "IntermittentUnitBlock::update_max_power_in_cnstrs: expected Variable "
     "not found in active_power_bounds_design_Const." ) );

   f->modify_coefficient( design_idx , -f_kappa * v_MaxPower[ t ] , nAM );
  }

 close_channel( par2chnl( nAM ) );

 }  // end( IntermittentUnitBlock::update_max_power_in_cnstrs ( subset ) )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::update_max_power_in_cnstrs( const Range & time ,
                                                        c_ModParam issueAMod )
{
 // the whole cascade is one group, so that a Solver can change every side
 // with one call and every coefficient with another, instead of paying a
 // call per period; if the caller has a channel of its own the group goes
 // inside it, since what it groups is logically one thing with this
 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 if( ! max_power_Const.empty() )
  for( auto t = time.first ; t < time.second ; ++t )
   update_reserve_row( t , true , nAM );
 // with a design the bound is only the lower fence, its right-hand side
 // stays infinite and the maximum power is a coefficient of the row below
 if( ( ! active_power_bounds_Const.empty() ) && ( f_InvestmentCost == 0 ) )
  for( auto t = time.first ; t < time.second ; ++t )
   active_power_bounds_Const[ t ].set_rhs(
     kappa_bound( f_kappa , v_MaxPower[ t ] ) , nAM );

 // when InvestmentCost != 0 the upper bound on the active power is
 // v_active_power - f_kappa * v_MaxPower * design <= 0, so v_MaxPower is a
 // coefficient of the design Variable rather than a right-hand side
 if( ! active_power_bounds_design_Const.empty() )
  for( auto t = time.first ; t < time.second ; ++t ) {
   auto f = static_cast< LinearFunction * >(
    active_power_bounds_design_Const[ design_max_row() ][ t ].get_function() );

   const auto design_idx = f->is_active( &design );
   if( design_idx == Inf< Index >() )
    throw( std::logic_error(
     "IntermittentUnitBlock::update_max_power_in_cnstrs: expected Variable "
     "not found in active_power_bounds_design_Const." ) );

   f->modify_coefficient( design_idx , -f_kappa * v_MaxPower[ t ] , nAM );
  }

 close_channel( par2chnl( nAM ) );

 }  // end( IntermittentUnitBlock::update_max_power_in_cnstrs ( range ) )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_maximum_power( MF_dbl_sp values ,
                                               Subset && subset ,
                                               bool ordered ,
                                               c_ModParam issuePMod ,
                                               c_ModParam issueAMod )
{
 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( "IntermittentUnitBlock::set_maximum_power: "
                                "the span is shorter than the Subset" ) );

 if( v_MaxPower.empty() ) {
  if( std::all_of( values.begin() ,
                   values.begin() + subset.size() ,
                   []( double cst ) { return( cst == 0 ); } ) )
   return;

  v_MaxPower.assign( f_time_horizon , 0.0 );
 }

 for( auto t : subset )
  if( t >= v_MaxPower.size() )
   throw( std::invalid_argument(
    "IntermittentUnitBlock::set_maximum_power: invalid value in subset." ) );

 // a design multiplies the maximum power in its rows [see
 // check_data_consistency()]
 if( f_InvestmentCost != 0 )
  for( Index i = 0 ; i < subset.size() ; ++i )
   if( std::isinf( values[ i ] ) )
    throw( std::invalid_argument( "IntermittentUnitBlock::set_maximum_power: "
				  "an infinite maximum power is not "
				  "supported with a design." ) );

 auto values_it = values.begin();

 bool identical = true;
 for( auto t : subset ) {
  double max_power = *( values_it++ );
  if( ( f_max_power_epsilon > 0 ) && ( max_power == 0.0 ) )
   max_power = f_max_power_epsilon;

  if( v_MaxPower[ t ] != max_power ) {
   identical = false;
   break;
  }
 }

 if( identical )
  return;

 if( not_dry_run( issuePMod ) ) {
  values_it = values.begin();
  for( auto t : subset ) {
   double max_power = *( values_it++ );
   if( ( f_max_power_epsilon > 0 ) && ( max_power == 0.0 ) )
    max_power = f_max_power_epsilon;

   v_MaxPower[ t ] = max_power;
  }

  if( not_dry_run( issueAMod ) && constraints_generated() )
   update_max_power_in_cnstrs( subset , issueAMod );
 }

 if( ! ordered )
  std::sort( subset.begin() , subset.end() );

 // issue a Physical Modification, which the father sees anyway
 issue_unit_mod( std::make_shared< IntermittentUnitBlockSbstMod >(
                  this , IntermittentUnitBlockMod::eSetMaxP ,
                  std::move( subset ) ) , issuePMod );

}  // end( IntermittentUnitBlock::set_maximum_power( subset ) )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_maximum_power( MF_dbl_sp values ,
                                               Range rng ,
                                               c_ModParam issuePMod ,
                                               c_ModParam issueAMod )
{
 rng.second = std::min( rng.second , f_time_horizon );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( "IntermittentUnitBlock::set_maximum_power: "
                                "the span is shorter than the Range" ) );

 c_Index sz = rng.second - rng.first;

 // a design multiplies the maximum power in its rows [see
 // check_data_consistency()]
 if( ( f_InvestmentCost != 0 ) &&
     std::any_of( values.begin() , values.begin() + sz ,
		  []( double p ) { return( std::isinf( p ) ); } ) )
  throw( std::invalid_argument( "IntermittentUnitBlock::set_maximum_power: "
				"an infinite maximum power is not supported "
				"with a design." ) );

 if( v_MaxPower.empty() ) {
  if( std::all_of( values.begin() ,
                   values.begin() + sz ,
                   []( double cst ) { return( cst == 0 ); } ) )
   return;

  v_MaxPower.assign( f_time_horizon , 0.0 );
 }

 bool identical = true;
 auto values_it = values.begin();
 for( Index t = rng.first ; t < rng.second ; ++t ) {
  double max_power = *( values_it++ );
  if( ( f_max_power_epsilon > 0 ) && ( max_power == 0.0 ) )
   max_power = f_max_power_epsilon;

  if( v_MaxPower[ t ] != max_power ) {
   identical = false;
   break;
  }
 }

 if( identical )
  return;

 if( not_dry_run( issuePMod ) ) {
  values_it = values.begin();
  for( Index t = rng.first ; t < rng.second ; ++t ) {
   double max_power = *( values_it++ );
   if( ( f_max_power_epsilon > 0 ) && ( max_power == 0.0 ) )
    max_power = f_max_power_epsilon;

   v_MaxPower[ t ] = max_power;
  }

  if( not_dry_run( issueAMod ) && constraints_generated() )
   update_max_power_in_cnstrs( rng , issueAMod );
 }

 // issue a Physical Modification, which the father sees anyway
 issue_unit_mod( std::make_shared< IntermittentUnitBlockRngdMod >(
                  this , IntermittentUnitBlockMod::eSetMaxP , rng ) ,
                 issuePMod );

}  // end( IntermittentUnitBlock::set_maximum_power( range ) )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_active_power_cost( MF_dbl_sp values ,
                                                   Subset && subset ,
                                                   bool ordered ,
                                                   c_ModParam issuePMod ,
                                                   c_ModParam issueAMod )
{
 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( "IntermittentUnitBlock::"
                                "set_active_power_cost: the span is "
                                "shorter than the Subset" ) );

 if( v_ActivePowerCost.empty() ) {
  if( std::all_of( values.begin() ,
                   values.begin() + subset.size() ,
                   []( double cst ) { return( cst == 0 ); } ) )
   return;

  v_ActivePowerCost.assign( f_time_horizon , 0.0 );
 }

 for( auto t : subset )
  if( t >= v_ActivePowerCost.size() )
   throw( std::invalid_argument(
  "IntermittentUnitBlock::set_active_power_cost: invalid index in subset." ) );

 auto values_it = values.begin();

 bool identical = true;
 for( auto t : subset ) {
  if( v_ActivePowerCost[ t ] != *( values_it++ ) ) {
   identical = false;
   break;
  }
 }

 if( identical )
  return;

 if( not_dry_run( issuePMod ) ) {
  values_it = values.begin();
  for( auto t : subset )
   v_ActivePowerCost[ t ] = *( values_it++ );

  if( not_dry_run( issueAMod ) && objective_generated() ) {
   auto * lf = static_cast< LinearFunction * >( objective.get_function() );

   for( auto t : subset ) {
    const auto idx = lf->is_active( &v_active_power[ t ] );

    // one abstract Modification per element: they all go into a single
    // GroupModification, so that a Solver able to write a whole set of
    // them in one operation does that instead of one call per element
    // [see MILPSolver::process_group_modification()]
    auto nAM =
      un_ModBlock( make_par( par2mod( issueAMod ) ,
                             open_channel( par2chnl( issueAMod ) ) ) );

    if( idx == Inf< Index >() )
     throw( std::logic_error(
      "IntermittentUnitBlock::set_active_power_cost: expected Variable not "
      "found in objective." ) );

    lf->modify_coefficient( idx , v_ActivePowerCost[ t ] , nAM );

    close_channel( par2chnl( nAM ) );
   }
  }
 }

 if( issue_pmod( issuePMod , IntermittentUnitBlockMod::changes_of(
                 IntermittentUnitBlockMod::eSetActPCost ) ) ) {
  if( ! ordered )
   std::sort( subset.begin() , subset.end() );

  Block::add_Modification(
   std::make_shared< IntermittentUnitBlockSbstMod >(
    this , IntermittentUnitBlockMod::eSetActPCost , std::move( subset ) ) ,
   Observer::par2chnl( issuePMod ) );
 }
}  // end( IntermittentUnitBlock::set_active_power_cost( subset ) )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_active_power_cost( MF_dbl_sp values ,
                                                   Range rng ,
                                                   c_ModParam issuePMod ,
                                                   c_ModParam issueAMod )
{
 rng.second = std::min( rng.second , f_time_horizon );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( "IntermittentUnitBlock::"
                                "set_active_power_cost: the span is "
                                "shorter than the Range" ) );

 c_Index sz = rng.second - rng.first;

 if( v_ActivePowerCost.empty() ) {
  if( std::all_of( values.begin() ,
                   values.begin() + sz ,
                   []( double cst ) { return( cst == 0 ); } ) )
   return;

  v_ActivePowerCost.assign( f_time_horizon , 0.0 );
 }

 if( std::equal( values.begin() ,
                 values.begin() + sz ,
                 v_ActivePowerCost.begin() + rng.first ) )
  return;

 if( not_dry_run( issuePMod ) ) {
  std::copy( values.begin() ,
             values.begin() + sz ,
             v_ActivePowerCost.begin() + rng.first );

  if( not_dry_run( issueAMod ) && objective_generated() ) {
   auto * lf = static_cast< LinearFunction * >( objective.get_function() );

   for( Index t = rng.first ; t < rng.second ; ++t ) {
    const auto idx = lf->is_active( &v_active_power[ t ] );

    // one abstract Modification per element: they all go into a single
    // GroupModification, so that a Solver able to write a whole set of
    // them in one operation does that instead of one call per element
    // [see MILPSolver::process_group_modification()]
    auto nAM =
      un_ModBlock( make_par( par2mod( issueAMod ) ,
                             open_channel( par2chnl( issueAMod ) ) ) );

    if( idx == Inf< Index >() )
     throw( std::logic_error(
      "IntermittentUnitBlock::set_active_power_cost: expected Variable not "
      "found in objective." ) );

    lf->modify_coefficient( idx , v_ActivePowerCost[ t ] , nAM );

    close_channel( par2chnl( nAM ) );
   }
  }
 }

 if( issue_pmod( issuePMod , IntermittentUnitBlockMod::changes_of(
                 IntermittentUnitBlockMod::eSetActPCost ) ) )
  Block::add_Modification(
   std::make_shared< IntermittentUnitBlockRngdMod >(
    this , IntermittentUnitBlockMod::eSetActPCost , rng ) ,
   Observer::par2chnl( issuePMod ) );

}  // end( IntermittentUnitBlock::set_active_power_cost( range ) )

/*--------------------------------------------------------------------------*/

bool IntermittentUnitBlock::map_forward_physical_Modification(
                                                  UnitBlock * R3B ,
                                                  c_p_Mod mod ,
                                                  ModParam issuePMod ,
                                                  ModParam issueAMod )
{
 const auto tmod = dynamic_cast< const IntermittentUnitBlockMod * >( mod );
 if( ! tmod )
  return( UnitBlock::map_forward_physical_Modification( R3B , mod ,
                                                        issuePMod ,
                                                        issueAMod ) );

 const auto copy = static_cast< IntermittentUnitBlock * >( R3B );

 switch( tmod->type() ) {
  case( IntermittentUnitBlockMod::eSetMaxP ):
   return( copy_R3_data< IntermittentUnitBlockRngdMod ,
                         IntermittentUnitBlockSbstMod >(
            mod , v_MaxPower , f_time_horizon , 0 ,
            [ & ]( MF_dbl_sp v , Range r ) {
             copy->set_maximum_power( v , r , issuePMod , issueAMod );
             } ,
            [ & ]( MF_dbl_sp v , Subset && s ) {
             copy->set_maximum_power( v , std::move( s ) , false , issuePMod ,
                                      issueAMod );
             } ) );
  case( IntermittentUnitBlockMod::eSetActPCost ):
   return( copy_R3_data< IntermittentUnitBlockRngdMod ,
                         IntermittentUnitBlockSbstMod >(
            mod , v_ActivePowerCost , f_time_horizon , 0 ,
            [ & ]( MF_dbl_sp v , Range r ) {
             copy->set_active_power_cost( v , r , issuePMod , issueAMod );
             } ,
            [ & ]( MF_dbl_sp v , Subset && s ) {
             copy->set_active_power_cost( v , std::move( s ) , false ,
                                          issuePMod , issueAMod );
             } ) );
  case( IntermittentUnitBlockMod::eSetKappa ):
   copy->set_kappa( f_kappa , issuePMod , issueAMod );
   return( true );
  default:
   return( UnitBlock::map_forward_physical_Modification( R3B , mod ,
                                                         issuePMod ,
                                                         issueAMod ) );
  }
 }

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_weight( double k , c_ModParam issueMod )
{
 // the copies and a design of more than one module are the same fleet, as
 // deserialize() says [see check_data_consistency()]
 if( ( k != 1 ) && ( std::abs( f_MaxCapacityDesign ) > 1 ) )
  throw( std::logic_error( "IntermittentUnitBlock::set_weight: cannot "
                           "combine Scale != 1 with |MaxCapacityDesign| > 1; "
                           "they represent the same multi-module fleet and "
                           "would double-count." ) );

 UnitBlock::set_weight( k , issueMod );

 }  // end( IntermittentUnitBlock::set_weight )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_kappa( MF_dbl_sp values ,
                                       Subset && subset , bool ordered ,
                                       c_ModParam issuePMod ,
                                       c_ModParam issueAMod )
{
 if( subset.empty() )
  return;  // Since the given Subset is empty, no operation is performed

 if( values.empty() )
  throw( std::invalid_argument( "IntermittentUnitBlock::set_kappa: no value "
                                "in the span" ) );

 if( f_kappa == values.front() )
  return;  // The kappa constant does not change: nothing to do

 if( not_dry_run( issuePMod ) ) {
  f_kappa = values.front();  // Update the kappa constant

  if( not_dry_run( issueAMod ) ) {
   // Update the abstract representation
   if( constraints_generated() ) {
    // Update the constraints

    // the whole cascade is one group, so that a Solver can change every side
    // with one call and every coefficient with another, instead of paying a
    // call per period
    auto nAM =
      un_ModBlock( make_par( par2mod( issueAMod ) ,
                             open_channel( par2chnl( issueAMod ) ) ) );

    // with a design the bound is only the lower fence, its right-hand side
    // stays infinite and the maximum power is a coefficient of the rows below
    if( ! active_power_bounds_Const.empty() )

     for( Index t = 0 ; t < f_time_horizon ; ++t ) {
      active_power_bounds_Const[ t ].set_lhs(
	kappa_bound( f_kappa , v_MinPower[ t ] ) , nAM );
      if( f_InvestmentCost == 0 )
       active_power_bounds_Const[ t ].set_rhs(
	 kappa_bound( f_kappa , v_MaxPower[ t ] ) , nAM );
     }

    if( ! active_power_bounds_design_Const.empty() )

     for( Index t = 0 ; t < f_time_horizon ; ++t ) {
      if( has_design_min_rows() ) {
       auto f0 = static_cast< LinearFunction * >(
        active_power_bounds_design_Const[ 0 ][ t ].get_function() );

       const auto design_idx0 = f0->is_active( &design );

       if( design_idx0 == Inf< Index >() )
        throw( std::logic_error( "IntermittentUnitBlock::set_kappa: expected "
                                 "Variable not found in "
                                 "active_power_bounds_design_Const." ) );

       f0->modify_coefficient( design_idx0 ,
                               -f_kappa * v_MinPower[ t ] , nAM );
       }

      auto f1 = static_cast< LinearFunction * >(
       active_power_bounds_design_Const[ design_max_row() ][ t ].get_function()
       );

      const auto design_idx1 = f1->is_active( &design );

      if( design_idx1 == Inf< Index >() )
       throw( std::logic_error( "IntermittentUnitBlock::set_kappa: expected "
                                "Variable not found in "
                                "active_power_bounds_design_Const." ) );

      f1->modify_coefficient( design_idx1 ,
                              -f_kappa * v_MaxPower[ t ] , nAM );
     }

    if( ! min_power_Const.empty() )
     for( Index t = 0 ; t < f_time_horizon ; ++t )
      update_reserve_row( t , false , nAM );

    if( ! max_power_Const.empty() )
     for( Index t = 0 ; t < f_time_horizon ; ++t )
      update_reserve_row( t , true , nAM );
    close_channel( par2chnl( nAM ) );

   }  // end( constraints_generated )
  }  // end( if( not_dry_run( issueAMod ) )
 }  // end( if( not_dry_run( issuePMod ) )

 // Issue a Physical Modification, which the father sees anyway
 issue_unit_mod( std::make_shared< IntermittentUnitBlockMod >(
                  this , IntermittentUnitBlockMod::eSetKappa ) , issuePMod );

 }  // end( IntermittentUnitBlock::set_kappa( subset ) )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlock::set_kappa( MF_dbl_sp values , Range rng ,
                                       c_ModParam issuePMod ,
                                       c_ModParam issueAMod )
{
 if( rng.first >= rng.second )
  return;  // An empty Range was given: no operation is performed

 Subset subset( 1 , rng.first );

 set_kappa( values , std::move( subset ) , true , issuePMod , issueAMod );

}  // end( IntermittentUnitBlock::set_kappa( range ) )

/*--------------------------------------------------------------------------*/

double IntermittentUnitBlock::get_kappa_linearization( void ) const {

 /* The kappa constant of an IntermittentUnitBlock appears in the following
  * Constraints for each time instant t:
  *
  * - The lower and upper bound constraints on the active power:
  *
  *   kappa * P^{mn}_{t} <= p^{ac}_{t} <= kappa * P^{mx}_{t}
  *
  * - The minimum total amount of power produced by the unit:
  *
  *   kappa * P^{mn}_{t} <= p^{ac}_{t} - p^{pr}_{t} - p^{sc}_{t}
  *
  * - The maximum total amount of power produced by the unit:
  *
  *   gamma * p^{ac}_{t} + p^{pr}_{t} + p^{sc}_{t} <= gamma * kappa *
  *   P^{mx}_{t}
  *
  * By letting lambda_min and lambda_max be the dual variables associated with
  * the lower and upper bound constraints on the active power, respectively,
  * and alpha_min and alpha_max be the dual variables associated with the
  * minimum and maximum total amount of power produced by the unit,
  * respectively, the linearization coefficient is
  *
  *   P^{mn} ' (lambda_min + alpha_min) -
  *   P^{mx} ' (lambda_max + gamma * alpha_max).
  *
  * With a design Variable the bounds are coefficients of it instead, which
  * this formula does not cover: the two investment mechanisms are not meant
  * to be combined, and the method throws.
  */

 if( f_InvestmentCost != 0 )
  throw( std::logic_error( "IntermittentUnitBlock::get_kappa_linearization: "
                           "kappa of a unit with a design Variable is not "
                           "supported" ) );

 double linearization = 0;

 const auto gamma = get_gamma();

 const auto & min_power_constraints = get_min_power_constraints();

 const auto & max_power_constraints = get_max_power_constraints();

 const auto & active_power_bound_constraints =
  get_active_power_bound_constraints();

 /* The dual value of the bound constraint on the active power is associated
  * with either the lower bound or the upper bound constraint. This will help
  * determine to which bound the dual is associated with. */
 const auto obj_sign =
  ( get_objective_sense() == Objective::eMin ) ? - 1 : 1;

 // a multiplier times a bound: an infinite bound, as that of a power with
 // no limit, gives no term whatever its multiplier, as does a zero one
 const auto term = []( double dual , double bound ) {
  return( ( dual == 0 ) || std::isinf( bound ) ? 0.0 : dual * bound );
  };

 const auto time_horizon = get_time_horizon();

 for( Index t = 0 ; t < time_horizon ; ++t ) {

  const auto min_power = get_min_power( t );
  const auto max_power = get_max_power( t );

  // Bound constraints on the active power

  if( ! active_power_bound_constraints.empty() ) {
   const auto dual = active_power_bound_constraints[ t ].get_dual();

   // Now determine which bound is associated with the dual value

   double bound = 0;
   if( obj_sign * dual > 0 )
    // The dual is associated with the lower bound constraint
    bound = min_power;
   else
    // The dual is associated with the upper bound constraint
    bound = max_power;

   linearization += term( -dual , bound );
  } // end( ! active_power_bound_constraints.empty() )

  // Minimum and maximum total power constraints

  double alpha_min = 0;
  if( ! min_power_constraints.empty() )
   alpha_min = std::abs( min_power_constraints[ t ].get_dual() );

  double alpha_max = 0;
  if( ! max_power_constraints.empty() )
   alpha_max = std::abs( max_power_constraints[ t ].get_dual() );

  // Update the linearization coefficient

  linearization +=
    term( alpha_min , min_power ) - term( gamma * alpha_max , max_power );
 }

 return( linearization );
 }  // end( IntermittentUnitBlock::get_kappa_linearization )

/*--------------------------------------------------------------------------*/
/*--------------- METHODS OF IntermittentUnitBlockSolution -----------------*/
/*--------------------------------------------------------------------------*/

void IntermittentUnitBlockSolution::deserialize(
					      const netCDF::NcGroup & group )
{
 // call the method of the base class
 UnitBlockSolution::deserialize( group );

 if( f_number_generators != 1 )
  throw( std::logic_error( "IntermittentUnitBlockSolution::deserialize: "
			   "intermittents have only one generator" ) );

 // deserialize the design - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! ::deserialize< double >( group , f_design , "IntermittentDesign" ) )
  f_design = dNaN;

 }  // end( IntermittentUnitBlockSolution::deserialize )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlockSolution::read( const Block * block )
{
 auto IUB = dynamic_cast< const IntermittentUnitBlock * >( block );
 if( ! IUB )
  throw( std::invalid_argument( "IntermittentUnitBlockSolution::read: block "
				"is not a IntermittentUnitBlock" ) );

 UnitBlockSolution::read( IUB );  // call the method of the base class

 // read the design- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 f_design = IUB->get_const_design().get_value();

 }  // end( IntermittentUnitBlockSolution::read )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlockSolution::write( Block * block )
{
 UnitBlockSolution::write( block );  // call the method of the base class

 auto IUB = dynamic_cast< IntermittentUnitBlock * >( block );
 if( ! IUB )
  throw( std::invalid_argument( "IntermittentUnitBlockSolution::write: block "
				"is not a IntermittentUnitBlock" ) );

 // write the design - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 IUB->get_design().set_value( f_design );

 }  // end( IntermittentUnitBlockSolution::write )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlockSolution::serialize( netCDF::NcGroup & group ) const
{
 UnitBlockSolution::serialize( group );  // call the method of the base class

 // serialize the design- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! std::isnan( f_design ) )
   ::serialize< double >( group , "IntermittentDesign" , netCDF::NcDouble() ,
			  f_design );

 }  // end( IntermittentUnitBlockSolution::serialize )

/*--------------------------------------------------------------------------*/

IntermittentUnitBlockSolution * IntermittentUnitBlockSolution::scale(
						        double factor ) const
{
 auto sol = clone();

 if( factor == 1 )
  return( sol );

 guts_of_scale( sol , factor );

 if( ! std::isnan( f_design ) )
  sol->f_design *= factor;

 return( sol );

 }  // end( IntermittentUnitBlockSolution::scale )

/*--------------------------------------------------------------------------*/

void IntermittentUnitBlockSolution::sum( const Solution * solution ,
					 double multiplier )
{
 // call the method of the base class
 UnitBlockSolution::sum( solution , multiplier );

 auto IUBS = dynamic_cast< const IntermittentUnitBlockSolution * >(
								 solution );
 if( ! IUBS )
  throw( std::invalid_argument( "IntermittentUnitBlockSolution::sum: "
				"solution not a "
				"IntermittentUnitBlockSolution" ) );

 if( ! std::isnan( f_design ) )
  f_design += IUBS->f_design * multiplier;

 }  // end( IntermittentUnitBlockSolution::sum )

/*--------------------------------------------------------------------------*/

IntermittentUnitBlockSolution * IntermittentUnitBlockSolution::clone(
							   bool empty ) const
{
 auto * sol = new IntermittentUnitBlockSolution();

 if( ! empty ) {
  guts_of_clone( sol );
  sol->f_design = f_design;
  }

 return( sol );

 }  // end( IntermittentUnitBlockSolution::clone )

/*--------------------------------------------------------------------------*/
/*------------------- End File IntermittentUnitBlock.cpp -------------------*/
/*--------------------------------------------------------------------------*/
