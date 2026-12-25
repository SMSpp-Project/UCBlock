/*--------------------------------------------------------------------------*/
/*------------------------ File SlackUnitBlock.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the SlackUnitBlock class, which derives from UnitBlock
 * [see UnitBlock.h] and implements a "slack" unit; a (typically, fictitious)
 * unit capable of producing (typically, a large amount of) active power
 * and/or primary/secondary reserve and/or inertia at any time period
 * completely independently from each other and from all other time periods,
 * albeit at a (typically, huge) cost.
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
 * \copyright &copy; by Rafael Durbano, Antonio Frangioni, Ali Ghezelsoflu
 * Lobato,
 *                      Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "SlackUnitBlock.h"

#include "LinearFunction.h"

#include "FRealObjective.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register SlackUnitBlock to the Block factory

SMSpp_insert_in_factory_cpp_1( SlackUnitBlock );

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF SlackUnitBlock ------------------------*/
/*--------------------------------------------------------------------------*/

SlackUnitBlock::~SlackUnitBlock()
{
 Constraint::clear( Secondary_Spinning_Reserve_Bound_Const );
 Constraint::clear( Primary_Spinning_Reserve_Bound_Const );
 Constraint::clear( ActivePower_Bound_Const );

 Constraint::clear( Inertia_Bound_Const );

 objective.clear();
}

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void SlackUnitBlock::deserialize( const netCDF::NcGroup & group )
{
 // Deserialize data from the base class
 UnitBlock::deserialize( group );

 // Optional variables
 ::deserialize( group , "MaxPower" , f_time_horizon , v_MaxPower ,
                true , true , v_change_intervals );

 ::deserialize( group , "MaxPrimaryPower" , f_time_horizon ,
		v_MaxPrimaryPower , true , true , v_change_intervals );

 ::deserialize( group , "MaxSecondaryPower" , f_time_horizon ,
		v_MaxSecondaryPower , true , true , v_change_intervals );

 ::deserialize( group , "ActivePowerCost" , f_time_horizon ,
		v_ActivePowerCost , true , true , v_change_intervals );

 ::deserialize( group , "PrimaryCost" , f_time_horizon , v_PrimaryCost ,
                true , true , v_change_intervals );

 ::deserialize( group , "SecondaryCost" , f_time_horizon , v_SecondaryCost ,
                true , true , v_change_intervals );

 ::deserialize( group , "InertiaCost" , f_time_horizon , v_InertiaCost ,
                true , true , v_change_intervals );

 ::deserialize( group , "MaxInertia" , f_time_horizon , v_MaxInertia ,
                true , true , v_change_intervals );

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

 }  // end( SlackUnitBlock::deserialize )

/*--------------------------------------------------------------------------*/

/*
std::vector< std::string > SlackUnitBlock::expected_dims( void )
 const {
 static const std::vector< std::string > ed = { };

 auto ret = UnitBlock::expected_dims();
 ret.insert( ret.end() , ed.begin() , ed.end() );

 return( ret );
 }

----------------------------------------------------------------------------*/

std::vector< std::string > SlackUnitBlock::expected_vars( void )
 const {
 static const std::vector< std::string > ev =
 { "MaxPower" , "MaxPrimaryPower" , "MaxSecondaryPower" , "ActivePowerCost" ,
   "PrimaryCost" , "SecondaryCost" , "InertiaCost" , "MaxInertia" ,
   "MinReactivePower" , "MaxReactivePower"
   };

 auto ret = UnitBlock::expected_vars();
 ret.insert( ret.end() , ev.begin() , ev.end() );

 return( ret );
 }

/*--------------------------------------------------------------------------*/

void SlackUnitBlock::generate_abstract_variables( Configuration * stvv )
{
 if( variables_generated() )  // variables have already been generated
  return;                     // nothing to do

 // call the parent class - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 UnitBlock::generate_abstract_variables( stvv );

 // Commitment Variable - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( reserve_vars & 4u ) {  // if UCBlock has inertia demand variables
  if( ! v_MaxInertia.empty() ) {  // if unit produces any inertia reserve
   v_commitment.resize( f_time_horizon );
   for( auto & i : v_commitment )
    i.set_type( ColVariable::kPosUnitary );
   add_static_variable( v_commitment , "u_slack" );
   }
  }

 // Active Power Variable - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 v_active_power.resize( f_time_horizon );
 for( auto & var : v_active_power )
  var.set_type( ColVariable::kContinuous );
 add_static_variable( v_active_power , "p_slack" );

 // Reactive Power Variable, if any - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  if( f_reactive_power ) {
    v_reactive_power.resize( f_time_horizon );
    v_abs_reactive_power.resize( f_time_horizon );
    for( auto & var : v_reactive_power )
      var.set_type( ColVariable::kContinuous );
    add_static_variable( v_reactive_power , "q_slack" );
    for( auto & var : v_abs_reactive_power )
      var.set_type( ColVariable::kNonNegative );
    add_static_variable( v_abs_reactive_power , "q_a_slack" );
  }

 // Primary Spinning Reserve Variable - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( reserve_vars & 1u ) {  // if UCBlock has primary demand variables
  if( ! v_MaxPrimaryPower.empty() ) {  // if unit produces any primary reserve
   v_primary_spinning_reserve.resize( f_time_horizon );
   for( auto & var : v_primary_spinning_reserve )
    var.set_type( ColVariable::kNonNegative );
   add_static_variable( v_primary_spinning_reserve , "pr_slack" );
   }
  }

 // Secondary Spinning Reserve Variable - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( reserve_vars & 2u ) {  // if UCBlock has secondary demand variables
  if( ! v_MaxSecondaryPower.empty() ) {  // if unit produces any secondary
   v_secondary_spinning_reserve.resize( f_time_horizon );  // reserve
   for( auto & var : v_secondary_spinning_reserve )
    var.set_type( ColVariable::kNonNegative );
   add_static_variable( v_secondary_spinning_reserve , "sr_slack" );
   }
  }

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 set_variables_generated();

 }  // end( SlackUnitBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void SlackUnitBlock::generate_abstract_constraints( Configuration * stcc )
{
 if( constraints_generated() )  // constraints have already been generated
  return;                       // nothing to do

 bool generate_ZOConstraints = false;
 if( ( ! stcc ) && f_BlockConfig )
  stcc = f_BlockConfig->f_static_constraints_Configuration;
 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( stcc ) )
  generate_ZOConstraints = sci->f_value;

 // active power bounds constraints - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ActivePower_Bound_Const.empty() )
  ActivePower_Bound_Const.resize( f_time_horizon );

 for( Index t = 0 ; t < f_time_horizon ; ++t ) {
  ActivePower_Bound_Const[ t ].set_rhs( get_max_power( t ) );
  ActivePower_Bound_Const[ t ].set_lhs( get_min_power( t ) );
  ActivePower_Bound_Const[ t ].set_variable( & v_active_power[ t ] );
  }

 add_static_constraint( ActivePower_Bound_Const ,
                        "ActivePowerBound_Slack" );

 // primary spinning reserve bounds constraints - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( reserve_vars & 1u )            // if UCBlock has primary demand variables
  if( ! v_MaxPrimaryPower.empty() ) {  // if unit produces any primary reserve
   if( Primary_Spinning_Reserve_Bound_Const.empty() )
    Primary_Spinning_Reserve_Bound_Const.resize( f_time_horizon );

   for( Index t = 0 ; t < f_time_horizon ; ++t ) {
    Primary_Spinning_Reserve_Bound_Const[ t ].set_rhs(
						   v_MaxPrimaryPower[ t ] );
    Primary_Spinning_Reserve_Bound_Const[ t ].set_variable(
					& v_primary_spinning_reserve[ t ] );
    }

   add_static_constraint( Primary_Spinning_Reserve_Bound_Const ,
                          "PrimarySpinningReserveBound_Slack" );
   }

 // secondary spinning reserve bounds constraints - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( reserve_vars & 2u )         // if UCBlock has secondary demand variables
  if( ! v_MaxSecondaryPower.empty() ) {
                                    // if unit produces any secondary reserve
   if( Secondary_Spinning_Reserve_Bound_Const.empty() )
    Secondary_Spinning_Reserve_Bound_Const.resize( f_time_horizon );

   for( Index t = 0 ; t < f_time_horizon ; ++t ) {
    Secondary_Spinning_Reserve_Bound_Const[ t ].set_rhs(
						 v_MaxSecondaryPower[ t ] );
    Secondary_Spinning_Reserve_Bound_Const[ t ].set_variable(
				      & v_secondary_spinning_reserve[ t ] );
    }

   add_static_constraint( Secondary_Spinning_Reserve_Bound_Const ,
                          "SecondarySpinningReserveBound_Slack" );
   }

 // ZOConstraint- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // these are useless, but some approaches do require the bounds to be
 // "physically" there, e.g., to compute dual variables

 if( generate_ZOConstraints )  // the commitment bound constraints
  if( has_commitment() ) {
   Inertia_Bound_Const.resize( f_time_horizon );

   for( Index t = 0 ; t < f_time_horizon ; ++t )
    Inertia_Bound_Const[ t ].set_variable( & v_commitment[ t ] );

   add_static_constraint( Inertia_Bound_Const , "Inertia_bound_Slack" );
   }

 // reactive power bounds constraints (if any) - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // with the reactive power the rows (3) and (4) are always there: an absent
 // bound is 0, as get_min_reactive_power() and get_max_reactive_power() say
 // and as UCBlock takes it for the bounds of the reactive node injections
 if( f_reactive_power ) {
  if( ReactivePower_Bound_Const.empty() )
   ReactivePower_Bound_Const.resize( f_time_horizon );

  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   ReactivePower_Bound_Const[ t ].set_rhs( get_max_reactive_power( t ) );
   if ( ! v_MinReactivePower.empty() ){
      ReactivePower_Bound_Const[ t ].set_lhs( get_min_reactive_power( t ) );
   }
   else{
      // assuming some possible symmetry
      ReactivePower_Bound_Const[ t ].set_lhs(
	-1.0*get_max_reactive_power( t ) );
   }
   ReactivePower_Bound_Const[ t ].set_variable( & v_reactive_power[ t ] );
   }

  add_static_constraint( ReactivePower_Bound_Const ,
                         "ReactivePowerBound_thermal" );


  /*
  *   Classic linearization of |q|, by adding a variable q_a and writing
  *   q  <= q_a
  *   -q <= q_a
  *   q_a >= 0
  */                
  Abs_of_Reactive.resize( 2 * f_time_horizon );
  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
      auto lfunc = new LinearFunction();
      lfunc->add_variable( &v_reactive_power[ t ], 1.0 );
      lfunc->add_variable( &v_abs_reactive_power[ t ] , -1.0 );  
      Abs_of_Reactive[ t ].set_lhs( -Inf< double >() );    
      Abs_of_Reactive[ t ].set_rhs( 0.0 );
      Abs_of_Reactive[ t ].set_function( lfunc );

      //
      auto lfunc2 = new LinearFunction();
      lfunc2->add_variable( &v_reactive_power[ t ], -1.0 );
      lfunc2->add_variable( &v_abs_reactive_power[ t ] , -1.0 );      
      Abs_of_Reactive[ f_time_horizon + t ].set_lhs( -Inf< double >() );
      Abs_of_Reactive[ f_time_horizon + t ].set_rhs( 0.0 );
      Abs_of_Reactive[ f_time_horizon + t ].set_function( lfunc2 );
  }
  add_static_constraint( Abs_of_Reactive , "Lin_of_Abs_Reactive" );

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

  add_static_constraint( Reactive_2_Active_Const, "QandPslack" );
  !!*/
  }

 set_constraints_generated();

 }  // end( SlackUnitBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void SlackUnitBlock::generate_objective( Configuration * objc )
{
 if( objective_generated() )  // Objective has already been generated
  return;                     // nothing to do

 if( has_commitment() )
  if( v_commitment.size() != f_time_horizon )
   throw( std::logic_error(
    "SlackUnitBlock::generate_objective: v_commitment must have "
    "size equal to the time horizon." ) );

 if( v_active_power.size() != f_time_horizon )
  throw( std::logic_error( "SlackUnitBlock::generate_objective: "
                           "v_active_power must have size equal to the time "
                           "horizon." ) );

 if( reserve_vars & 1u )  // if UCBlock has primary demand variables
  if( ! v_MaxPrimaryPower.empty() )
   if( v_primary_spinning_reserve.size() != f_time_horizon )
    throw( std::logic_error( "SlackUnitBlock::generate_objective: "
                             "v_primary_spinning_reserve must have size equal"
                             " to the time horizon." ) );

 if( reserve_vars & 2u )  // if UCBlock has secondary demand variables
  if( ! v_MaxSecondaryPower.empty() )
   if( v_secondary_spinning_reserve.size() != f_time_horizon )
    throw( std::logic_error( "SlackUnitBlock::generate_objective: "
                             "v_secondary_spinning_reserve must have size "
                             "equal to the time horizon." ) );

 auto lf = new LinearFunction();

 for( Index t = 0 ; t < f_time_horizon ; ++t ) {
  if( ! v_ActivePowerCost.empty() )
   lf->add_variable( &v_active_power[ t ] , v_ActivePowerCost[ t ] , eNoMod );
  else
   lf->add_variable( &v_active_power[ t ] , 0.0 , eNoMod );

  if( reserve_vars & 1u ) {  // if UCBlock has primary demand variables
   if( ! v_MaxPrimaryPower.empty() ) {
    if( ! v_PrimaryCost.empty() )
     lf->add_variable( &v_primary_spinning_reserve[ t ] ,
                       v_PrimaryCost[ t ] , eNoMod );
    else
     lf->add_variable( &v_primary_spinning_reserve[ t ] , 0.0 , eNoMod );
    }
   }

  if( reserve_vars & 2u ) {  // if UCBlock has secondary demand variables
   if( ! v_MaxSecondaryPower.empty() ) {
    if( ! v_SecondaryCost.empty() )
     lf->add_variable( &v_secondary_spinning_reserve[ t ] ,
                       v_SecondaryCost[ t ] , eNoMod );
    else
     lf->add_variable( &v_secondary_spinning_reserve[ t ] , 0.0 , eNoMod );
    }
   }

  if( has_commitment() ) {  // the inertia, if the unit gives any
   if( ( ! v_InertiaCost.empty() ) && ( ! v_MaxInertia.empty() ) )
    lf->add_variable( &v_commitment[ t ] ,
                      v_InertiaCost[ t ] * v_MaxInertia[ t ] , eNoMod );
   else
    lf->add_variable( &v_commitment[ t ] , 0.0 , eNoMod );
   }

  // the absolute value of the reactive power costs 0.7 times the active
  // one, nothing if the latter is not given
  if( f_reactive_power )
   lf->add_variable( &v_abs_reactive_power[ t ] ,
                     v_ActivePowerCost.empty() ? 0.0 :
                     REACTIVE_COST_FACTOR * v_ActivePowerCost[ t ] , eNoMod );
  }

 objective.set_function( lf );
 objective.set_sense( Objective::eMin );

 // Set Block objective
 this->set_objective( &objective , eNoMod );

 set_objective_generated();

}  // end( SlackUnitBlock::generate_objective )

/*--------------------------------------------------------------------------*/
/*----------------- METHODS FOR CHECKING THE SlackUnitBlock ----------------*/
/*--------------------------------------------------------------------------*/

bool SlackUnitBlock::is_feasible( bool useabstract , Configuration * fsbc )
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
  && ColVariable::is_feasible( v_commitment , tol )
  && ColVariable::is_feasible( v_active_power , tol )
  && ColVariable::is_feasible( v_reactive_power , tol )
  && ColVariable::is_feasible( v_primary_spinning_reserve , tol )
  && ColVariable::is_feasible( v_secondary_spinning_reserve , tol )
  // Constraints: notice that the ZOConstraint are not checked, since the
  // corresponding check is made on the ColVariable
  && RowConstraint::is_feasible( ActivePower_Bound_Const , tol , rel_viol )
  && RowConstraint::is_feasible( Primary_Spinning_Reserve_Bound_Const , tol ,
				 rel_viol )
  && RowConstraint::is_feasible( Secondary_Spinning_Reserve_Bound_Const , tol ,
				 rel_viol )
  && RowConstraint::is_feasible( ReactivePower_Bound_Const , tol ,
				 rel_viol ) );

} // end( SlackUnitBlock::is_feasible )

/*--------------------------------------------------------------------------*/
/*------- METHODS FOR LOADING, PRINTING & SAVING THE SlackUnitBlock --------*/
/*--------------------------------------------------------------------------*/

void SlackUnitBlock::serialize( netCDF::NcGroup & group ) const
{
 UnitBlock::serialize( group );

 // Serialize one-dimensional variables
 auto TimeHorizon = group.getDim( "TimeHorizon" );
 auto NumberIntervals = group.getDim( "NumberIntervals" );

 /* This lambda identifies the appropriate dimension for the given variable
  * (whose name is "var_name") and serializes the variable. The variable may
  * have any of the following dimensions: TimeHorizon, NumberIntervals,
  * 1. "allow_scalar_var" indicates whether the variable can be serialized as
  * a scalar variable (in which case the variable must have dimension 1). */
 auto serialize = [ &group , &TimeHorizon , &NumberIntervals ]
  ( const std::string & var_name , const std::vector< double > & data ,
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
    "SlackUnitBlock::serialize: invalid dimension for variable " + var_name +
    ": " + std::to_string( data.size() ) + ". Its dimension must be one of " +
    "the following: TimeHorizon, NumberIntervals, 1." ) );

  ::serialize( group , var_name , ncType , dimension , data ,
               allow_scalar_var );
 };

 serialize( "MaxPower" , v_MaxPower );
 serialize( "MaxPrimaryPower" , v_MaxPrimaryPower );
 serialize( "MaxSecondaryPower" , v_MaxSecondaryPower );
 serialize( "MaxInertia" , v_MaxInertia );
 serialize( "ActivePowerCost" , v_ActivePowerCost );
 serialize( "PrimaryCost" , v_PrimaryCost );
 serialize( "SecondaryCost" , v_SecondaryCost );
 serialize( "InertiaCost" , v_InertiaCost );

 serialize( "MaxReactivePower" , v_MaxReactivePower );
 serialize( "MinReactivePower" , v_MinReactivePower );

}  // end( SlackUnitBlock::serialize )

/*--------------------------------------------------------------------------*/

void SlackUnitBlock::set_active_power_cost( MF_dbl_sp values ,
                                            Subset && subset ,
                                            bool ordered ,
                                            c_ModParam issuePMod ,
                                            c_ModParam issueAMod )
{
 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( "SlackUnitBlock::set_active_power_cost: "
                                "the span is shorter than the Subset" ) );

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
    "SlackUnitBlock::set_active_power_cost: invalid index in subset." ) );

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

   // one coefficient of the Objective per instant, hence one abstract
   // Modification each: they all go into a single GroupModification, so that
   // a Solver able to write a whole set of coefficients in one operation
   // does that instead of one call per instant [see
   // MILPSolver::process_group_modification()]
   auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                     open_channel( par2chnl( issueAMod ) ) ) );

   for( auto t : subset ) {
    auto idx = lf->is_active( &v_active_power[ t ] );
    if( idx == Inf< Index >() )
     throw( std::logic_error(
      "SlackUnitBlock::set_active_power_cost: expected active_power Variable "
      "not found in objective." ) );

    lf->modify_coefficient( idx , v_ActivePowerCost[ t ] , nAM );

    if( f_reactive_power ) {
     idx = lf->is_active( &v_abs_reactive_power[ t ] );
     if( idx == Inf< Index >() )
      throw( std::logic_error(
       "SlackUnitBlock::set_active_power_cost: expected abs_reactive_power "
       "Variable not found in objective." ) );

     lf->modify_coefficient( idx ,
                             REACTIVE_COST_FACTOR * v_ActivePowerCost[ t ] ,
                             nAM );
     }
    }

   close_channel( par2chnl( nAM ) );  // at the end close the channel
   }
  }

 if( issue_pmod( issuePMod , SlackUnitBlockMod::changes_of(
                 SlackUnitBlockMod::eSetActPCost ) ) ) {
  if( ! ordered )
   std::sort( subset.begin() , subset.end() );

  Block::add_Modification(
   std::make_shared< SlackUnitBlockSbstMod >(
    this , SlackUnitBlockMod::eSetActPCost , std::move( subset ) ) ,
   Observer::par2chnl( issuePMod ) );
  }

 }  // end( SlackUnitBlock::set_active_power_cost( subset ) )

/*--------------------------------------------------------------------------*/

void SlackUnitBlock::set_active_power_cost( MF_dbl_sp values ,
                                            Range rng ,
                                            c_ModParam issuePMod ,
                                            c_ModParam issueAMod )
{
 rng.second = std::min( rng.second , f_time_horizon );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( "SlackUnitBlock::set_active_power_cost: "
                                "the span is shorter than the Range" ) );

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
  std::copy( values.begin() , values.begin() + sz ,
             v_ActivePowerCost.begin() + rng.first );

  if( not_dry_run( issueAMod ) && objective_generated() ) {
   auto * lf = static_cast< LinearFunction * >( objective.get_function() );

   // one coefficient of the Objective per instant, hence one abstract
   // Modification each: they all go into a single GroupModification, so that
   // a Solver able to write a whole set of coefficients in one operation
   // does that instead of one call per instant [see
   // MILPSolver::process_group_modification()]
   auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                     open_channel( par2chnl( issueAMod ) ) ) );

   for( Index t = rng.first ; t < rng.second ; ++t ) {
    auto idx = lf->is_active( &v_active_power[ t ] );
    if( idx == Inf< Index >() )
     throw( std::logic_error(
      "SlackUnitBlock::set_active_power_cost: expected active_power Variable "
      "not found in objective." ) );

    lf->modify_coefficient( idx , v_ActivePowerCost[ t ] , nAM );

    if( f_reactive_power ) {
     idx = lf->is_active( &v_abs_reactive_power[ t ] );
     if( idx == Inf< Index >() )
      throw( std::logic_error(
       "SlackUnitBlock::set_active_power_cost: expected abs_reactive_power "
       "Variable not found in objective." ) );

     lf->modify_coefficient( idx ,
                             REACTIVE_COST_FACTOR * v_ActivePowerCost[ t ] ,
                             nAM );
     }
    }

   close_channel( par2chnl( nAM ) );  // at the end close the channel
   }
  }

 if( issue_pmod( issuePMod , SlackUnitBlockMod::changes_of(
                 SlackUnitBlockMod::eSetActPCost ) ) )
  Block::add_Modification(
   std::make_shared< SlackUnitBlockRngdMod >(
    this , SlackUnitBlockMod::eSetActPCost , rng ) ,
   Observer::par2chnl( issuePMod ) );

 }  // end( SlackUnitBlock::set_active_power_cost( range ) )

/*--------------------------------------------------------------------------*/

bool SlackUnitBlock::map_forward_physical_Modification( UnitBlock * R3B ,
							c_p_Mod mod ,
							ModParam issuePMod ,
							ModParam issueAMod )
{
 const auto copy = static_cast< SlackUnitBlock * >( R3B );
 const auto tmod = dynamic_cast< const SlackUnitBlockMod * >( mod );
 if( ( ! tmod ) || ( tmod->type() != SlackUnitBlockMod::eSetActPCost ) )
  return( UnitBlock::map_forward_physical_Modification( R3B , mod ,
							issuePMod ,
							issueAMod ) );

 return( copy_R3_data< SlackUnitBlockRngdMod , SlackUnitBlockSbstMod >(
	  mod , v_ActivePowerCost , f_time_horizon , 0 ,
	  [ & ]( MF_dbl_sp v , Range r ) {
	   copy->set_active_power_cost( v , r , issuePMod , issueAMod );
	   } ,
	  [ & ]( MF_dbl_sp v , Subset && s ) {
	   copy->set_active_power_cost( v , std::move( s ) , false ,
					issuePMod , issueAMod );
	   } ) );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File SlackUnitBlock.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
