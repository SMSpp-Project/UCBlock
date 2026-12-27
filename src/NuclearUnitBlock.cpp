/*--------------------------------------------------------------------------*/
/*--------------------- File NuclearUnitBlock.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the NuclearUnitBlock class.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * Copyright &copy by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "LinearFunction.h"

#include "NuclearUnitBlock.h"

#include <algorithm>

#include <array>

#include <cmath>

#include <numeric>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using coeff_pair = LinearFunction::coeff_pair;

using v_coeff_pair = LinearFunction::v_coeff_pair;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register NuclearUnitBlock to the Block factory

SMSpp_insert_in_factory_cpp_1( NuclearUnitBlock );

/*--------------------------------------------------------------------------*/

// register NuclearUnitBlockSolution to the Solution factory

SMSpp_insert_in_factory_cpp_0( NuclearUnitBlockSolution );

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

static LinearFunction * LF( Function * f )
{
 return( static_cast< LinearFunction * >( f ) );
 }

/*--------------------------------------------------------------------------*/
/* Throws std::logic_error, the message beginning with fn, if a new
 * modulation ramp (up or down, as in dir) at the instants of ts, the h-th
 * of values for the h-th of ts, is negative or larger than the ramp delta
 * of its instant. */

static void check_modulation_ramps( const std::string & fn ,
                                    const char * dir ,
                                    const Block::Subset & ts ,
                                    Block::MF_dbl_sp values ,
                                    const std::vector< double > & delta )
{
 for( Block::Index h = 0 ; h < ts.size() ; ++h ) {
  const auto t = ts[ h ];
  const auto mr = values[ h ];
  if( ( mr < 0 ) || ( mr > delta[ t ] ) )
   throw( std::logic_error( fn + ": new modulation ramp " + dir +
                            " at time " + std::to_string( t ) + " is " +
                            std::to_string( mr ) + ", not between 0 and "
                            "the ramp " + dir + " " +
                            std::to_string( delta[ t ] ) ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*----------------------- METHODS OF NuclearUnitBlock ----------------------*/
/*--------------------------------------------------------------------------*/

NuclearUnitBlock::~NuclearUnitBlock()
{
 Constraint::clear( v_form_rows );
 Constraint::clear( Nuclear_cuts );
 Constraint::clear( DeepDownLink );
 Constraint::clear( DeepLinkConst );
 Constraint::clear( DeepDropConst );
 Constraint::clear( DeepLowConst );
 Constraint::clear( DeepOnceConst );
 Constraint::clear( DeepBoundConst );
 Constraint::clear( DownModStartLink );
 Constraint::clear( StartUpsPerWeekConst );
 Constraint::clear( DeepDecreasesPerDayConst );
 Constraint::clear( StartUpsPerDayConst );
 Constraint::clear( ModulationsPerDayConst );
 Constraint::clear( ModulationStartLink );
 Constraint::clear( ModulationMaxLength );
 Constraint::clear( BandMove );
 Constraint::clear( BandKeep );
 Constraint::clear( ModulationEndLink );
 Constraint::clear( BandPower );
 Constraint::clear( BandChoice );
 Constraint::clear( StartUpStability );
 Constraint::clear( StartUpStabilityBack );
 Constraint::clear( ModulationStability );
 Constraint::clear( ModulationStartsApart );
 Constraint::clear( ModulationEndStarts );
 Constraint::clear( ModulationStepStarted );
 Constraint::clear( Modulation_FullRampDown );
 Constraint::clear( Modulation_FullRampUp );
 Constraint::clear( ModulationSameDirection );
 Constraint::clear( DownModulationLink );
 Constraint::clear( ModulationConst );
 Constraint::clear( NoStartUpModulation );
 Constraint::clear( NoDownModulation );
 Constraint::clear( Modulation_RampDown_Constraints );
 Constraint::clear( Modulation_RampUp_Constraints );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::deserialize( const netCDF::NcGroup & group )
{
 // call the method of the base class
 ThermalUnitBlock::deserialize( group );

 // load optional variables ModulationTime and InitModulation or give them
 // default values

 if( ! ::deserialize( group , f_modulation_interval , "ModulationTime" ) )
  f_modulation_interval = 2;

 if( ! ::deserialize( group , f_initial_modulation , "InitModulation" ) )
  f_initial_modulation = f_modulation_interval;

 // load the optional variables ModulationDeltaRampUp and
 // ModulationDeltaRampDown, create the expanded vectors (if needed); they
 // are 0 if not provided

 if( ! ::deserialize( group , "ModulationDeltaRampUp" , f_time_horizon ,
                      v_modulation_ramp_up , true , true ,
                      v_change_intervals ) )
  v_modulation_ramp_up.assign( f_time_horizon , 0 );
 if( ! ::deserialize( group , "ModulationDeltaRampDown" , f_time_horizon ,
                      v_modulation_ramp_down , true , true ,
                      v_change_intervals ) )
  v_modulation_ramp_down.assign( f_time_horizon , 0 );

 // the operating rules: all optional, the defaults giving the original
 // model (single-instant modulations, no daily limit, no cost)

 int tmp;
 f_max_modulation_length = 1;
 if( ::deserialize( group , tmp , "MaxModulationLength" ) )
  f_max_modulation_length = Index( std::max( tmp , 0 ) );

 f_stability_after_start = 0;
 if( ::deserialize( group , tmp , "StabilityAfterStartUp" ) )
  f_stability_after_start = Index( std::max( tmp , 0 ) );

 f_modulations_per_day = -1;
 if( ::deserialize( group , tmp , "ModulationsPerDay" ) )
  f_modulations_per_day = std::max( tmp , 0 );

 f_start_ups_per_day = -1;
 if( ::deserialize( group , tmp , "StartUpsPerDay" ) )
  f_start_ups_per_day = std::max( tmp , 0 );

 f_deep_decreases_per_day = -1;
 if( ::deserialize( group , tmp , "DeepDecreasesPerDay" ) )
  f_deep_decreases_per_day = std::max( tmp , 0 );

 f_day_length = 0;
 if( ::deserialize( group , tmp , "DayLength" ) )
  f_day_length = Index( std::max( tmp , 0 ) );

 f_start_ups_per_week = -1;
 if( ::deserialize( group , tmp , "StartUpsPerWeek" ) )
  f_start_ups_per_week = std::max( tmp , 0 );

 f_week_length = 0;
 if( ::deserialize( group , tmp , "WeekLength" ) )
  f_week_length = Index( std::max( tmp , 0 ) );

 f_deep_decrease_count = 0;
 if( ::deserialize( group , tmp , "DeepDecreaseCount" ) )
  f_deep_decrease_count = tmp;

 // a vector that is not provided, or is all 0 when 0 is the default, is
 // kept empty
 auto opt_vec = [ & ]( const std::string & name , std::vector< double > & v ,
                       bool keep_zero ) {
  if( ::deserialize( group , name , f_time_horizon , v , true , true ,
                     v_change_intervals ) && ( ! keep_zero ) &&
      std::all_of( v.begin() , v.end() ,
                   []( double x ) { return( x == 0 ); } ) )
   v.clear();
  };

 // the two breakpoints of the bands of the output, if any
 v_power_bands.clear();
 if( auto nc = group.getVar( "PowerBands" ) ; ! nc.isNull() ) {
  if( ( nc.getDimCount() != 1 ) || ( nc.getDim( 0 ).getSize() != 2 ) )
   throw( std::invalid_argument( "NuclearUnitBlock::deserialize: PowerBands "
                                 "must have size 2" ) );
  v_power_bands.resize( 2 );
  nc.getVar( { 0 } , { 2 } , v_power_bands.data() );
  if( v_power_bands[ 0 ] >= v_power_bands[ 1 ] )
   throw( std::invalid_argument( "NuclearUnitBlock::deserialize: the two "
                                 "PowerBands are not increasing" ) );
  }

 opt_vec( "DownModulationCost" , v_down_modulation_cost , false );
 opt_vec( "DownModulationStartCost" , v_down_mod_start_cost , false );
 opt_vec( "DeepDecreaseThreshold" , v_deep_threshold , true );
 opt_vec( "DeepDecreaseGradient" , v_deep_gradient , true );
 opt_vec( "DeepDecreaseCost" , v_deep_cost , false );
 if( v_deep_threshold.empty() || v_deep_gradient.empty() ) {
  v_deep_threshold.clear();
  v_deep_gradient.clear();
  v_deep_cost.clear();
  }

 check_data_consistency();

 }  // end( NuclearUnitBlock::deserialize )

/*--------------------------------------------------------------------------*/

std::vector< std::string > NuclearUnitBlock::expected_dims( void )
 const {
 static const std::vector< std::string > ed = { "NumberPowerBands" };

 auto ret = ThermalUnitBlock::expected_dims();
 ret.insert( ret.end() , ed.begin() , ed.end() );

 return( ret );
 }

/*--------------------------------------------------------------------------*/

std::vector< std::string > NuclearUnitBlock::expected_vars( void )
 const {
 static const std::vector< std::string > ev =
 { "ModulationTime" , "InitModulation" , "ModulationDeltaRampUp" ,
   "ModulationDeltaRampDown" , "MaxModulationLength" ,
   "StabilityAfterStartUp" , "PowerBands" , "ModulationsPerDay" ,
   "StartUpsPerDay" , "DeepDecreasesPerDay" , "DayLength" ,
   "DownModulationCost" , "DeepDecreaseThreshold" , "DeepDecreaseGradient" ,
   "DeepDecreaseCost" , "DownModulationStartCost" , "StartUpsPerWeek" ,
   "WeekLength" , "DeepDecreaseCount"
   };

 auto ret = ThermalUnitBlock::expected_vars();
 ret.insert( ret.end() , ev.begin() , ev.end() );

 return( ret );
 }

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::check_data_consistency( void ) const
{
 static const std::string fn = "NuclearUnitBlock::check_data_consistency";

 // DeltaRampUp/Down - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // both ramp vectors inherited from ThermalUnitBlock are mandatory here
 if( v_DeltaRampUp.empty() )
  throw( std::invalid_argument( fn + ": DeltaRampUp not present" ) );

 if( v_DeltaRampDown.empty() )
  throw( std::invalid_argument( fn + ": DeltaRampDown not present" ) );

 // ModulationTime and InitModulation - - - - - - - - - - - - - - - - - - - -
 if( f_modulation_interval < 2 )
  throw( std::invalid_argument( fn + ": ModulationTime is " +
                                std::to_string( f_modulation_interval ) +
                                ", but it must be at least 2" ) );

 if( f_initial_modulation < 1 )
  throw( std::invalid_argument( fn + ": InitModulation is " +
                                std::to_string( f_initial_modulation ) +
                                ", but it must be at least 1" ) );

 // ModulationDeltaRampUp/Down - - - - - - - - - - - - - - - - - - - - - - -
 // for each t: 0 \leq v_modulation_ramp_up[t]   \leq v_DeltaRampUp[t]
 //             0 \leq v_modulation_ramp_down[t] \leq v_DeltaRampDown[t]
 assert( v_modulation_ramp_up.size() == f_time_horizon );
 assert( v_modulation_ramp_down.size() == f_time_horizon );

 for( Index t = 0 ; t < f_time_horizon ; ++t ) {
  if( v_modulation_ramp_up[ t ] < 0 )
   throw( std::logic_error( fn + ": modulation ramp up at time " +
                            std::to_string( t ) + " is " +
                            std::to_string( v_modulation_ramp_up[ t ] ) +
                            " < 0" ) );

  if( v_modulation_ramp_up[ t ] > v_DeltaRampUp[ t ] )
   throw( std::logic_error( fn + ": modulation ramp up at time " +
                            std::to_string( t ) + " is " +
                            std::to_string( v_modulation_ramp_up[ t ] ) +
                            " > ramp up = " +
                            std::to_string( v_DeltaRampUp[ t ] ) ) );

  if( v_modulation_ramp_down[ t ] < 0 )
   throw( std::logic_error( fn + ": modulation ramp down at time " +
                            std::to_string( t ) + " is " +
                            std::to_string( v_modulation_ramp_down[ t ] ) +
                            " < 0" ) );

  if( v_modulation_ramp_down[ t ] > v_DeltaRampDown[ t ] )
   throw( std::logic_error( fn + ": modulation ramp down at time " +
                            std::to_string( t ) + " is " +
                            std::to_string( v_modulation_ramp_down[ t ] ) +
                            " > ramp down = " +
                            std::to_string( v_DeltaRampDown[ t ] ) ) );

  }  // end( for t )

 // the operating rules- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( f_max_modulation_length < 1 )
  throw( std::invalid_argument( fn + ": MaxModulationLength must be >= 1" ) );

 // the costs of the rules may have any sign, as a decomposition may have
 // folded its prices in [see objective_tail_change()] before the unit was
 // saved [see check_rule_costs()]
 for( Index t = 0 ; t < v_deep_gradient.size() ; ++t )
  if( v_deep_gradient[ t ] < 0 )
   throw( std::invalid_argument( fn + ": DeepDecreaseGradient at time " +
                                 std::to_string( t ) + " is < 0" ) );

 if( ( f_deep_decrease_count != 0 ) && ( f_deep_decrease_count != 1 ) )
  throw( std::invalid_argument( fn + ": DeepDecreaseCount is " +
                                std::to_string( f_deep_decrease_count ) +
                                ", but it must be 0 or 1" ) );

 }  // end( NuclearUnitBlock::check_data_consistency )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::check_form_bits( int wf )
{
 static const std::string fn =
                       "NuclearUnitBlock::generate_abstract_variables: ";
 if( ( wf < 0 ) || ( wf & ~ ( FormBits | NuclearFormBits ) ) )
  throw( std::invalid_argument( fn + "unknown formulation " +
                                std::to_string( wf ) ) );
 const int form = wf & RulesFormMsk;
 if( form > JZForm )
  throw( std::logic_error( fn + "unknown formulation of the operating rules " +
                           std::to_string( form >> 8 ) ) );
 const bool f1 = ( form == F1Form );
 const bool compact = ( ! f1 ) && ( ! graph_form( form ) );
 // F2A is F2 with a flow added, and so it is for the bits of F2
 const bool f2 = ( form == F2Form ) || ( form == F2AForm );
 // the formulations with the starts, the ends and the turn-off row
 const bool layer = f2 || ( form == F0Form ) || ( form == F3aForm );
 const int base = wf & FormMsk;
 const bool net = ( base == ptForm ) || ( base == DPForm ) ||
                  ( base == SUForm ) || ( base == SDForm ) ||
                  ( base == SUSDForm );
 const bool pcuts = wf & PCuts;
 const bool window_cuts = wf & TightCuts;

 if( ( wf & ( TightRules | TightRamp ) ) && ( ! f1 ) )
  throw( std::logic_error( fn + "TightRules and TightRamp need F1" ) );
 // TightCuts separates the tight rows of F1, and the window rows of F2, F3a
 // and F2A
 if( window_cuts && ( f1 ? ( ! ( wf & TightRules ) )
                         : ( ! ( f2 || ( form == F3aForm ) ) ) ) )
  throw( std::logic_error( fn + "TightCuts needs F1 with TightRules, or "
                                "F2, F3a or F2A" ) );
 if( ( wf & ( StartUpStabSingle | DeepByF1Rows | ReachRows ) ) &&
     ( ! compact ) )
  throw( std::logic_error( fn + "StartUpStabSingle, DeepByF1Rows and "
                           "ReachRows need F0, F2, F3a, F4, F2A or JZ" ) );
 if( ( wf & RunReach ) && ( ! net ) )
  throw( std::logic_error( fn + "RunReach needs the pt, DP, SU, SD or SUSD "
                                "formulation of the thermal part" ) );
 if( ( wf & RunRules ) && ( ( form != F2Form ) || ( ! net ) ||
                            ( base == ptForm ) ) )
  throw( std::logic_error( fn + "RunRules needs F2 and the DP, SU, SD or "
                                "SUSD formulation of the thermal part" ) );
 if( ( wf & BandPersp ) && ( ! pcuts ) )
  throw( std::logic_error( fn + "BandPersp needs the Perspective Cuts" ) );
 if( ( wf & CasePersp ) && ( ! pcuts ) )
  throw( std::logic_error( fn + "CasePersp needs the Perspective Cuts" ) );
 if( ( wf & BandConfig ) && ( form != F2Form ) )
  throw( std::logic_error( fn + "BandConfig needs F2" ) );
 if( ( wf & CoupledStab ) && ( ! layer ) )
  throw( std::logic_error( fn + "CoupledStab needs F0, F2, F3a or F2A" ) );
 if( ( wf & F1Strong ) && ( ! f1 ) )
  throw( std::logic_error( fn + "F1Strong needs F1" ) );
 // the starts and the ends are integer at the integer points by the
 // turn-off row, which the lazy constraints only give to the integer ones
 if( ( wf & ContStartEnd ) && ( ( ! layer ) || window_cuts ) )
  throw( std::logic_error( fn + "ContStartEnd needs F0, F2, F3a or F2A, "
                                "and the rows of the stability written" ) );
 // the rows of the runs are written on the arcs of the formulation of the
 // thermal part, which in the restricted DP one join later
 if( ( wf & DPRestr ) &&
     ( wf & ( RunReach | RunRules | BandPersp | CasePersp ) ) )
  throw( std::logic_error( fn + "RunReach, RunRules, BandPersp and "
                                "CasePersp need all the arcs, which DPRestr "
                                "does not have" ) );

 }  // end( NuclearUnitBlock::check_form_bits )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::generate_abstract_variables( Configuration * stvv ) {

 if( variables_generated() )
  return; // variables have already been generated

 // the formulation of the operating rules, from the same Configuration that
 // selects that of the ThermalUnitBlock [see TightRules], each bit needing
 // a formulation that has what it is written on: checked before anything is
 // generated, so that a refused one leaves the Block as it was
 if( ( ! stvv ) && f_BlockConfig )
  stvv = f_BlockConfig->f_static_variables_Configuration;
 const auto sci = dynamic_cast< SimpleConfiguration< int > * >( stvv );
 if( sci )
  check_form_bits( sci->f_value );

 // defined here inside:
 // - init_t = first instant in which commitment is free
 // - v_commitment[ f_time_horizon ]
 // - v_active_power[ f_time_horizon ]
 // - v_start_up[ f_time_horizon - init_t ]
 // - v_shut_down[ f_time_horizon - init_t ]
 ThermalUnitBlock::generate_abstract_variables( stvv );

 if( sci ) {
  const int wf = sci->f_value;
  f_tight_rules = wf & TightRules;
  f_tight_ramp = wf & TightRamp;
  f_window_cuts = wf & TightCuts;
  f_rules_form = wf & RulesFormMsk;
  f_stab_single = wf & StartUpStabSingle;
  f_deep_f1 = wf & DeepByF1Rows;
  f_reach = wf & ReachRows;
  f_run_reach = wf & RunReach;
  f_run_rules = wf & RunRules;
  f_band_persp = wf & BandPersp;
  f_band_config = wf & BandConfig;
  f_coupled_stab = wf & CoupledStab;
  f_case_persp = wf & CasePersp;
  f_cont_se = wf & ContStartEnd;
  f_f1_strong = wf & F1Strong;
  }

 const bool f1 = ( f_rules_form == F1Form );
 const bool compact = ( ! f1 ) && ( ! graph_form( f_rules_form ) );
 // TightCuts separates the tight rows with F1, the window rows otherwise
 f_tight_cuts = f1 && f_window_cuts;
 if( f1 )
  f_window_cuts = false;
 // F0 and JZ write the deep decreases by the rows of F1 only
 if( ( f_rules_form == F0Form ) || ( f_rules_form == JZForm ) )
  f_deep_f1 = true;

 // Modulation Variable- - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // resize v_modulation to f_time_horizon, thereby creating the ColVariable
 v_modulation.resize( f_time_horizon );

 // set the type to binary
 for( auto & var : v_modulation )
  var.set_type( ColVariable::kBinary );

 // add the corresponding group to ThermalUnitBlock static Variable, the
 // first of the rules [see for_each_rule_variable()]
 v_rule_groups.clear();
 add_static_variable( v_modulation , "m_thermal" );

 // fixing the modulation variable to 0 - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // for all time instants between 0 and f_modulation_interval -
 // f_initial_modulation (right extreme excluded)

 const int lock0 = std::min( f_modulation_interval - f_initial_modulation ,
                             int( f_time_horizon ) );
 for( int t = 0 ; t < lock0 ; ) {
  v_modulation[ t ].set_value( 0.0 );
  v_modulation[ t++ ].is_fixed( true , eNoMod );
  }

 // and then, if the unit is off at time 0 (f_InitUpDownTime <= 0) then all
 // the u_t for t = 0, ..., init_t - 1 are fixed to 0 as well, which means
 // that the m_t must be fixed to 0 due to the constraint m_t leq u_y
 if( f_InitUpDownTime <= 0 )
  for( Index t = 0 ; t <  init_t ; ) {
   v_modulation[ t ].set_value( 0.0 );
   v_modulation[ t++ ].is_fixed( true , eNoMod );
   }

 // the downward modulation Variable, if the direction matters (always in
 // the compact formulations other than the default one, whose rows are
 // written by direction): fixed to 0 wherever the modulation is
 if( has_modulation_direction() || compact ) {
  v_modulation_down.resize( f_time_horizon );
  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   v_modulation_down[ t ].set_type( ColVariable::kBinary );
   if( v_modulation[ t ].is_fixed() ) {
    v_modulation_down[ t ].set_value( 0.0 );
    v_modulation_down[ t ].is_fixed( true , eNoMod );
    }
   }
  add_static_variable( v_modulation_down , "m_down_nuclear" );
  }

 // the modulation start Variable, if a modulation may last more than one
 // instant and either the modulations per day are limited or the tight rows
 // are used, which are written on it
 if( ( f_rules_form == F1Form ) &&
     ( f_max_modulation_length > 1 ) &&
     ( f_tight_rules || f_tight_cuts || ( f_modulations_per_day >= 0 ) ) ) {
  v_modulation_start.resize( f_time_horizon );
  for( auto & var : v_modulation_start )
   var.set_type( ColVariable::kPosUnitary );
  add_rule_group( v_modulation_start , "m_start_nuclear" );
  }

 // the band of the output and the end of a modulation, if the output is
 // banded: three binaries per instant, all zero when the unit is off, and
 // one [ 0 , 1 ] variable per instant that is 1 exactly at the last step of
 // a modulation
 if( has_power_bands() ) {
  v_band.resize( 3 * f_time_horizon );
  for( auto & var : v_band )
   var.set_type( ColVariable::kBinary );
  add_rule_group( v_band , "band_nuclear" );
  v_modulation_end.resize( f_time_horizon );
  for( auto & var : v_modulation_end )
   var.set_type( ColVariable::kPosUnitary );
  add_rule_group( v_modulation_end , "m_end_nuclear" );
  }

 // the deep-decrease Variable: at t = 0 there is no deep decrease unless
 // the unit is on at the beginning; the two auxiliary ones only exist if
 // the rows (29)-(31) are written
 if( has_deep_decrease() ) {
  const bool aux = ( f_rules_form == F1Form ) || f_deep_f1;
  v_deep.resize( f_time_horizon );
  if( aux ) {
   v_deep_drop.resize( f_time_horizon );
   v_deep_low.resize( f_time_horizon );
   }
  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   v_deep[ t ].set_type( ColVariable::kBinary );
   if( aux ) {
    v_deep_drop[ t ].set_type( ColVariable::kBinary );
    v_deep_low[ t ].set_type( ColVariable::kBinary );
    }
   }
  if( f_InitUpDownTime <= 0 )
   for( auto v : { & v_deep , & v_deep_drop , & v_deep_low } )
    if( ! v->empty() ) {
     ( *v )[ 0 ].set_value( 0.0 );
     ( *v )[ 0 ].is_fixed( true , eNoMod );
     }
  add_static_variable( v_deep , "deep_nuclear" );
  if( aux ) {
   add_static_variable( v_deep_drop , "deep_drop_nuclear" );
   add_static_variable( v_deep_low , "deep_low_nuclear" );
   }
  }

 // the deep decrease done in the downward modulation in progress, if it is
 // counted once per modulation and the labels of the flows do not say it:
 // no modulation is in progress at the beginning of the horizon, which a
 // row says [see build_deep_once_rows()]
 if( deep_once() && ( ! graph_form( f_rules_form ) ) ) {
  v_deep_done.resize( f_time_horizon );
  for( auto & var : v_deep_done )
   var.set_type( ColVariable::kPosUnitary );
  add_rule_group( v_deep_done , "deep_done_nuclear" );
  }

 // the starts of the downward modulations in the default formulation, if
 // these have a cost
 if( f1 && ( ! v_down_mod_start_cost.empty() ) ) {
  v_mod_start_dn.resize( f_time_horizon );
  for( auto & var : v_mod_start_dn )
   var.set_type( ColVariable::kPosUnitary );
  add_rule_group( v_mod_start_dn , "m_start_dn_nuclear" );
  }

 // the Variable of the formulations of the rules other than the default one
 if( f_rules_form != F1Form )
  generate_form_variables();

 // the copies of the rules on the runs of the thermal part
 if( f_run_rules )
  generate_copy_variables();

 } // end( NuclearUnitBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::build_rows( bool generate_ZOConstraints )
{
 // the rows of the base class - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // [see ThermalUnitBlock::build_rows()]: those below are written with the
 // same methods, so that they are generated and compared alike
 ThermalUnitBlock::build_rows( generate_ZOConstraints );

 // the formulations of the rules other than the default one have rows of
 // their own, the move of the output included
 if( f_rules_form != F1Form ) {
  build_form_rows();
  build_run_rows();
  return;
  }

 // important information from the base class:
 // - if f_InitUpDownTime > 0 then the unit was on before the initial time
 //   instant 0, i.e.,  u_{0 - 1} = 1, otherwise it was off, i.e.,
 //   u_{0 - 1} = 0
 // - if u_{0 - 1} = 1, then f_InitialPower = p_{0 - 1}
 // - v_StartUpLimit, the maximum power on startup
 // - v_ShutDownLimit, the maximum power on shutdown
 // - v_DeltaRampUp, the ramp-up delta
 // - v_DeltaRampDown, the ramp-down delta

 // construct the modulation ramp-up constraint - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // p_t - p_{t-1} - \Delta^M_{t+} u_{t-1} -
 // ( \Delta_{t+} - \Delta^M_{t+} ) m_t - \bar{l}_t v_t \leq 0

 // when the direction matters an upward step cannot decrease the output
 // nor a downward one increase it, i.e., the row gets + \Delta_{t+} d_t
 const bool dir = has_modulation_direction();

 size_rows( Modulation_RampUp_Constraints , f_time_horizon );

 for( Index t = 0 ; t < f_time_horizon ; ++t ) {
  Index np = t ? 5 : 3;
  if( t < init_t )
   --np;
  if( dir )
   ++np;
  LinearFunction::v_coeff_pair cf( np );
  double RHS = 0;
  auto cfit = cf.begin();

  *( cfit++ ) = coeff_pair( & v_active_power[ t ] , 1.0 );
  *( cfit++ ) = coeff_pair( & v_modulation[ t ] ,
        - ( v_DeltaRampUp[ t ] - v_modulation_ramp_up[ t ] )
      );
  // the two terms "- p_{t-1}" and "- \Delta^M_{t+} u_{t-1}" only exist if
  // t > 0, as otherwise p_{t-1} and u_{t-1} are undefined
  if( t ) {
   *( cfit++ ) = coeff_pair( & v_commitment[ t - 1 ] ,
       - v_modulation_ramp_up[ t ] );

   *( cfit++ ) = coeff_pair( & v_active_power[ t - 1 ] , -1.0 );
   }
  else {
   // if t == 0, the "- p_{t-1}" term is fixed and equal to - power_before(),
   // so there is no explicit term in the constraint (since the variable does
   // not exist) and the RHS becomes power_before()
   RHS = power_before();
   // similarly, the "- \Delta^M_{t+} u_{t-1}" term is fixed, and it is
   // equal to - v_modulation_ramp_up[ t ] if u_{t-1} = 1 (i.e.,
   // f_InitUpDownTime > 0) and 0 otherwise, so this has to be added to RHS
   // (changing the sign)
   if( f_InitUpDownTime > 0 )
    RHS += v_modulation_ramp_up[ 0 ];
   }

  // the term - \bar{l}_t v_t only exist if t >= init_t, as for t < init_t
  // the commitment status if fixed and start-ups are not allowed, hence
  // the corresponding start-up variables are not even defined
  if( t >= init_t )
   *( cfit++ ) = coeff_pair( & v_start_up[ t - init_t ] ,
                             - v_StartUpLimit[ t ] );

  if( dir )
   *cfit = coeff_pair( & v_modulation_down[ t ] , v_DeltaRampUp[ t ] );

  put_row( Modulation_RampUp_Constraints , t , std::move( cf ) ,
           - Inf< double >() , RHS );
  }

 add_rows( Modulation_RampUp_Constraints ,
      "Modulation_RampUp_Constraints_Nuclear" );

 // construct the modulation ramp-down constraint - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // p_{t-1} - p_t - \Delta^M_{t-} u_t -
 // ( \Delta_{t-} - \Delta^M_{t-} ) m_t - \bar{u}_t w_t \leq 0

 // when the direction matters the row is
 // p_{t-1} - p_t - \Delta^M_{t-} u_t + \Delta^M_{t-} m_t - \Delta_{t-} d_t
 // - \bar{u}_t w_t \leq 0
 size_rows( Modulation_RampDown_Constraints , f_time_horizon );

 for( Index t = 0 ; t < f_time_horizon ; ++t ) {
  Index np = t ? 5 : 4;
  if( t < init_t )
   --np;
  if( dir )
   ++np;
  LinearFunction::v_coeff_pair cf( np );
  auto cfit = cf.begin();

  *( cfit++ ) = coeff_pair( & v_active_power[ t ] , -1.0 );
  *( cfit++ ) = coeff_pair( & v_commitment[ t ] ,
      - v_modulation_ramp_down[ t ] );
  *( cfit++ ) = coeff_pair( & v_modulation[ t ] , dir ?
      v_modulation_ramp_down[ t ] :
      - ( v_DeltaRampDown[ t ] - v_modulation_ramp_down[ t ] ) );
  if( dir )
   *( cfit++ ) = coeff_pair( & v_modulation_down[ t ] ,
                             - v_DeltaRampDown[ t ] );

  // the terms "p_{t-1}" only exists if t > 0, as otherwise p_{t-1} is
  // undefined
  if( t )
   *( cfit++ ) = coeff_pair( & v_active_power[ t - 1 ] , 1.0 );

  // the term - \bar{u}_t w_t only exist if t >= init_t, as for t < init_t
  // the commitment status if fixed and shut-downs are not allowed, hence
  // the corresponding shut-down variables are not even defined
  if( t >= init_t )
   *cfit = coeff_pair( & v_shut_down[ t - init_t ] , - v_ShutDownLimit[ t ] );

  // if t == 0, the "p_{t-1}" term is fixed and equal to power_before(), so
  // there is no explicit term in the constraint (since the variable does
  // not exist) and the RHS becomes - power_before()
  put_row( Modulation_RampDown_Constraints , t , std::move( cf ) ,
           - Inf< double >() , t ? 0 : - power_before() );
  }

 add_rows( Modulation_RampDown_Constraints ,
      "Modulation_RampDown_Constraints_Nuclear" );

 // construct the logical constraints - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // m_t - u_t \leq 0  (modulation ==> unit up)
 // note: these only have to be constructed for t >= init_t, as for
 // t < init_t either u_t is fixed to 1, and the constraint is redundant, or
 // u_t is fixed to 0 and m_t has been fixed in generate_abstract_variables()

 size_rows( NoDownModulation , f_time_horizon - init_t );

 for( Index t = init_t ; t < f_time_horizon ; ++t ) {
  LinearFunction::v_coeff_pair cf( 2 );

  cf[ 0 ] = coeff_pair( & v_modulation[ t ] , 1.0 );
  cf[ 1 ] = coeff_pair( & v_commitment[ t ] , -1.0 );

  put_row( NoDownModulation , t - init_t , std::move( cf ) ,
           - Inf< double >() , 0 );
  }

 add_rows( NoDownModulation , "NoDownModulation_Nuclear" );

 // construct the logical constraints m_t + v_t \leq 1  - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the unit is not modulating while starting up
 // note: these only have to be constructed for t >= init_t, as for
 // t < init_t u_t is fixed (no matter if to 0 or 1) and therefore no
 // start-up can ever occur; in fact, the start-up variables are not even
 // defined for t < init_t. it may also be that the m_t are fixed for those
 // t: this happens if u_t is fixed to 0, but not if u_t is fixed to 1, in
 // which case modulations can occur within the first init_t periods unless
 // forbidden by the initial state (f_initial_modulation), but the latter
 // case is already taken care of in generate_abstract_variables()

 size_rows( NoStartUpModulation , f_time_horizon - init_t );

 for( Index t = init_t ; t < f_time_horizon ; ++t ) {
  LinearFunction::v_coeff_pair cf( 2 );

  cf[ 0 ] = coeff_pair( & v_modulation[ t ] , 1.0 );
  cf[ 1 ] = coeff_pair( & v_start_up[ t - init_t ] , 1.0 );

  put_row( NoStartUpModulation , t - init_t , std::move( cf ) ,
           - Inf< double >() , 1.0 );
  }

 add_rows( NoStartUpModulation ,
      "NoStartUpModulation_Nuclear" );

 // construct the modulation constraint proper- - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // sum_{h = \max\{ 0 , t - \tau^M + 1 \}}^t m_h \leq 1
 // recall that \tau^M >= 2: thus, for t = 0 one has t - \tau^M + 1 < 0 and
 // the sum would go for h = 0 to 0, i.e., it would be m[ 0 ]; but
 // m[ 0 ] <= 1, hence the first constraint is also redundant
 // more in general: for t < f_modulation_interval - f_initial_modulation
 // all m_t are fixed to 0, hence the constraint is useless until
 // t >= f_modulation_interval - f_initial_modulation + 1
 // similarly, if the unit is off at time 0 (f_InitUpDownTime <= 0) then all
 // the u_t for t = 0, ..., init_t - 1 are fixed to 0 as well, which means
 // that the m_t must be fixed to 0 due to the constraint m_t leq u_t;
 // hence the constraint is useless until t >= init_t + 1
 // (the window is the stability rule of single-instant modulations; for
 // longer ones it is replaced by the rows of generate_operating_rules())
 Index first_c = std::max( f_modulation_interval - f_initial_modulation ,
         int( 0 ) );
 if( f_InitUpDownTime <= 0 )
  first_c = std::max( first_c , init_t );
 ++first_c;
 if( ( f_max_modulation_length > 1 ) || ( first_c > f_time_horizon ) )
  first_c = f_time_horizon;

 size_rows( ModulationConst , f_time_horizon - first_c );

 for( Index t = first_c ; t < f_time_horizon ; ++t ) {
  Index h = std::max( int( 0 ) , int( t ) - f_modulation_interval + 1 );
  LinearFunction::v_coeff_pair cf( t - h + 1 );

  for( auto cfit = cf.begin() ; h <= t ; )
   *( cfit++ ) = coeff_pair( & v_modulation[ h++ ] , 1.0 );

  put_row( ModulationConst , t - first_c , std::move( cf ) ,
           - Inf< double >() , 1.0 );
  }

 add_rows( ModulationConst , "ModulationConst_Nuclear" );

 generate_operating_rules();

 // the rows on the runs of the thermal part and on the bands, in the groups
 // of the formulations of the rules [see form_group()]
 f_form_group = 0;
 build_run_rows();

 } // end( NuclearUnitBlock::build_rows )
/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::generate_operating_rules( void )
{
 const Index T = f_time_horizon;
 const bool dir = has_modulation_direction();
 const Index L = f_max_modulation_length;
 const double INF = Inf< double >();

 // append the row lhs <= sum coeff * var <= rhs [see push_row()]
 auto row = [ & ]( std::vector< FRowConstraint > & rows ,
                   LinearFunction::v_coeff_pair && cf , double lhs ,
                   double rhs ) {
  push_row( rows , std::move( cf ) , lhs , rhs );
  };

 // the days, as [ first , past-the-end ) intervals of instants
 const auto days = day_ranges();

 // d_t <= m_t - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( dir ) {
  DownModulationLink.reserve( T );
  for( Index t = 0 ; t < T ; ++t )
   row( DownModulationLink , { coeff_pair( & v_modulation_down[ t ] , 1.0 ) ,
                               coeff_pair( & v_modulation[ t ] , -1.0 ) } ,
        -INF , 0 );
  add_rows( DownModulationLink , "DownModulationLink_Nuclear" );
  }

 if( L > 1 ) {
  // same direction along a modulation- - - - - - - - - - - - - - - - - - -
  // d_{t+1} - d_t + m_t <= 1 , d_t - d_{t+1} + m_{t+1} <= 1
  ModulationSameDirection.reserve( 2 * T );
  for( Index t = 0 ; t + 1 < T ; ++t ) {
   row( ModulationSameDirection ,
        { coeff_pair( & v_modulation_down[ t + 1 ] , 1.0 ) ,
          coeff_pair( & v_modulation_down[ t ] , -1.0 ) ,
          coeff_pair( & v_modulation[ t ] , 1.0 ) } , -INF , 1 );
   row( ModulationSameDirection ,
        { coeff_pair( & v_modulation_down[ t ] , 1.0 ) ,
          coeff_pair( & v_modulation_down[ t + 1 ] , -1.0 ) ,
          coeff_pair( & v_modulation[ t + 1 ] , 1.0 ) } , -INF , 1 );
   }
  add_rows( ModulationSameDirection ,
                         "ModulationSameDirection_Nuclear" );

  // full ramp but at the last step- - - - - - - - - - - - - - - - - - - - -
  // p_t - p_{t-1} - D+_t m_{t+1} - M_t m_t + M_t d_t >= - M_t
  // p_{t-1} - p_t - D-_t m_{t+1} - M'_t d_t >= - M'_t
  // with M_t = D+_t + max{ D-_t , SD_t } and M'_t = D-_t + max{ D+_t , SU_t },
  // since the modulation ramp constraints bound the decrease of the output
  // by max{ D-_t , SD_t } and its increase by max{ D+_t , SU_t }; at t = 0
  // p_{-1} is the (fixed) initial power. With the bands, at the last instant
  // m_T is replaced by m_{T-1} - e_{T-1}: a modulation that the horizon cuts
  // is still in progress past it, hence its step there is not the last one
  // and it is a full ramp, while one ending there has the window of a last
  // step and lands in a band
  Modulation_FullRampUp.reserve( T );
  Modulation_FullRampDown.reserve( T );
  for( Index t = 0 ; t < T ; ++t ) {
   const double M = full_ramp_up_M( t );
   const double Md = full_ramp_down_M( t );
   const bool cut = ( t + 1 == T ) && ( ! v_modulation_end.empty() );
   const double Du = cut ? v_DeltaRampUp[ t ] : 0.0;
   const double Dd = cut ? v_DeltaRampDown[ t ] : 0.0;

   LinearFunction::v_coeff_pair cu , cd;
   cu.push_back( coeff_pair( & v_active_power[ t ] , 1.0 ) );
   cd.push_back( coeff_pair( & v_active_power[ t ] , -1.0 ) );
   if( t ) {
    cu.push_back( coeff_pair( & v_active_power[ t - 1 ] , -1.0 ) );
    cd.push_back( coeff_pair( & v_active_power[ t - 1 ] , 1.0 ) );
    }
   if( t + 1 < T ) {
    cu.push_back( coeff_pair( & v_modulation[ t + 1 ] ,
                              - v_DeltaRampUp[ t ] ) );
    cd.push_back( coeff_pair( & v_modulation[ t + 1 ] ,
                              - v_DeltaRampDown[ t ] ) );
    }
   else if( cut ) {
    cu.push_back( coeff_pair( & v_modulation_end[ t ] , Du ) );
    cd.push_back( coeff_pair( & v_modulation_end[ t ] , Dd ) );
    }
   if( f_tight_ramp ) {
    // the same rows with one coefficient per case rather than one for all:
    // a stable instant moves down by at most the stability ramp, a downward
    // step by the full ramp, and only a shut-down brings the output to 0
    // from as high as the shut-down limit, so that
    // A_t = D+_t + MD-_t , B_t = D+_t + D-_t ,
    // A'_t = D-_t + MD+_t , B'_t = ( D+_t - MD+_t )^+
    const double A = full_ramp_up_const( t );
    const double B = v_DeltaRampUp[ t ] + v_DeltaRampDown[ t ];
    const double Ad = full_ramp_down_const( t );
    const double Bd = std::max( v_DeltaRampUp[ t ] -
                                v_modulation_ramp_up[ t ] , 0.0 );
    cu.push_back( coeff_pair( & v_modulation[ t ] , - A - Du ) );
    cu.push_back( coeff_pair( & v_modulation_down[ t ] , B ) );
    cd.push_back( coeff_pair( & v_modulation_down[ t ] , - ( Ad + Bd ) ) );
    cd.push_back( coeff_pair( & v_modulation[ t ] , Bd - Dd ) );
    if( t >= init_t ) {
     cu.push_back( coeff_pair( & v_shut_down[ t - init_t ] ,
                               v_ShutDownLimit[ t ] ) );
     cd.push_back( coeff_pair( & v_start_up[ t - init_t ] ,
                               v_StartUpLimit[ t ] ) );
     }
    row( Modulation_FullRampUp , std::move( cu ) ,
         - A + ( t ? 0 : power_before() ) , INF );
    row( Modulation_FullRampDown , std::move( cd ) ,
         - Ad - ( t ? 0 : power_before() ) , INF );
    }
   else {
    cu.push_back( coeff_pair( & v_modulation[ t ] , - M - Du ) );
    cu.push_back( coeff_pair( & v_modulation_down[ t ] , M ) );
    cd.push_back( coeff_pair( & v_modulation_down[ t ] , - Md ) );
    if( cut )
     cd.push_back( coeff_pair( & v_modulation[ t ] , - Dd ) );
    row( Modulation_FullRampUp , std::move( cu ) ,
         - M + ( t ? 0 : power_before() ) , INF );
    row( Modulation_FullRampDown , std::move( cd ) ,
         - Md - ( t ? 0 : power_before() ) , INF );
    }
   }
  add_rows( Modulation_FullRampUp ,
                         "Modulation_FullRampUp_Nuclear" );
  add_rows( Modulation_FullRampDown ,
                         "Modulation_FullRampDown_Nuclear" );

  // s_t >= m_t - m_{t-1}, the start of a modulation, whenever it is there;
  // with F1Strong also s_t <= m_t and s_t <= 1 - m_{t-1}, a start being a
  // step that does not follow one (tau^M >= 2)
  if( ! v_modulation_start.empty() ) {
   ModulationStartLink.reserve( f_f1_strong ? 3 * T : T );
   for( Index t = 0 ; t < T ; ++t ) {
    ColVariable * st = & v_modulation_start[ t ];
    LinearFunction::v_coeff_pair cf;
    cf.push_back( coeff_pair( st , 1.0 ) );
    cf.push_back( coeff_pair( & v_modulation[ t ] , -1.0 ) );
    if( t )
     cf.push_back( coeff_pair( & v_modulation[ t - 1 ] , 1.0 ) );
    row( ModulationStartLink , std::move( cf ) , 0 , INF );
    if( f_f1_strong ) {
     row( ModulationStartLink , { coeff_pair( st , 1.0 ) ,
                                  coeff_pair( & v_modulation[ t ] , -1.0 ) } ,
          -INF , 0 );
     if( t )
      row( ModulationStartLink ,
           { coeff_pair( st , 1.0 ) ,
             coeff_pair( & v_modulation[ t - 1 ] , 1.0 ) } , -INF , 1 );
     }
    }
   add_rows( ModulationStartLink ,
                          "ModulationStartLink_Nuclear" );
   }

  // stability: with the tight rows, two modulations cannot start less than
  // tau^M instants apart, i.e., sum_{h=t}^{t+tau^M-1} s_h <= 1, which is a
  // clique of the conflict graph of the starts; otherwise a modulation
  // ending at t forbids the steps up to t + tau^M - 1, i.e.,
  // sum_{h=2}^{K} m_{t+h} + ( K - 1 ) ( m_t - m_{t+1} ) <= K - 1 with
  // K = min{ tau^M - 1 , T - 1 - t }, whose relaxation is much weaker, the
  // end of the modulation being spread over m_t - m_{t+1}
  ModulationStability.reserve( T );
  for( Index t = 0 ; t + 2 < T ; ++t ) {
   const Index K = std::min( Index( f_modulation_interval - 1 ) , T - 1 - t );
   if( K < 2 )
    continue;
   LinearFunction::v_coeff_pair cf;
   for( Index h = 2 ; h <= K ; ++h )
    cf.push_back( coeff_pair( & v_modulation[ t + h ] , 1.0 ) );
   cf.push_back( coeff_pair( & v_modulation[ t ] , double( K - 1 ) ) );
   cf.push_back( coeff_pair( & v_modulation[ t + 1 ] , - double( K - 1 ) ) );
   row( ModulationStability , std::move( cf ) , -INF , double( K - 1 ) );
   }
  if( f_tight_rules && ( ! f_tight_cuts ) ) {
   ModulationStartsApart.reserve( T );
   ModulationEndStarts.reserve( T );
   }
  if( f_tight_rules && ( ! f_tight_cuts ) )
   for( Index t = 0 ; t + 1 < T ; ++t ) {
    // at most one start in any tau^M instants, two of them being at least
    // that far apart
    const Index K = std::min( Index( f_modulation_interval ) , T - t );
    if( K >= 2 ) {
     LinearFunction::v_coeff_pair cf;
     for( Index h = 0 ; h < K ; ++h )
      cf.push_back( coeff_pair( & v_modulation_start[ t + h ] , 1.0 ) );
     row( ModulationStartsApart , std::move( cf ) , -INF , 1.0 );
     }
    // a modulation ending at t forbids the starts up to t + tau^M - 1:
    // m_t - m_{t+1} + sum_{h=t+1}^{t+tau^M-1} s_h <= 1
    const Index K1 = std::min( Index( f_modulation_interval - 1 ) ,
                               T - 1 - t );
    if( K1 >= 1 ) {
     LinearFunction::v_coeff_pair cf;
     cf.push_back( coeff_pair( & v_modulation[ t ] , 1.0 ) );
     cf.push_back( coeff_pair( & v_modulation[ t + 1 ] , -1.0 ) );
     for( Index h = 1 ; h <= K1 ; ++h )
      cf.push_back( coeff_pair( & v_modulation_start[ t + h ] , 1.0 ) );
     row( ModulationEndStarts , std::move( cf ) , -INF , 1.0 );
     }
    }
  add_rows( ModulationStability , "ModulationStability_Nuclear" );
  if( f_tight_rules && ( ! f_tight_cuts ) ) {
   add_rows( ModulationStartsApart ,
                          "ModulationStartsApart_Nuclear" );
   add_rows( ModulationEndStarts , "ModulationEndStarts_Nuclear" );
   }

  // maximum length: sum_{h=t}^{t+L} m_h <= L, and, with the tight rows, each
  // step belongs to a modulation started in the last L instants, i.e.,
  // m_t <= sum_{h=(t-L+1)^+}^{t} s_h
  ModulationMaxLength.reserve( T );
  for( Index t = 0 ; t + L < T ; ++t ) {
   LinearFunction::v_coeff_pair cf;
   for( Index h = t ; h <= t + L ; ++h )
    cf.push_back( coeff_pair( & v_modulation[ h ] , 1.0 ) );
   row( ModulationMaxLength , std::move( cf ) , -INF , double( L ) );
   }
  add_rows( ModulationMaxLength , "ModulationMaxLength_Nuclear" );
  if( f_tight_rules && ( ! f_tight_cuts ) ) {
   ModulationStepStarted.reserve( T );
   for( Index t = 0 ; t < T ; ++t ) {
    LinearFunction::v_coeff_pair cf;
    cf.push_back( coeff_pair( & v_modulation[ t ] , 1.0 ) );
    for( Index h = ( t >= L ? t - L + 1 : 0 ) ; h <= t ; ++h )
     cf.push_back( coeff_pair( & v_modulation_start[ h ] , -1.0 ) );
    row( ModulationStepStarted , std::move( cf ) , -INF , 0.0 );
    }
   add_rows( ModulationStepStarted ,
                          "ModulationStepStarted_Nuclear" );
   }
  }

 build_band_rows( true );

 // stability after a start-up - - - - - - - - - - - - - - - - - - - - - - -
 // a unit that starts up at t cannot begin a modulation before t + A, i.e.,
 // sum_{h=t}^{t+A-1} m_h <= K ( 1 - v_t ) with K the number of terms (the
 // term h = t being there only for uniformity, a start-up instant is not a
 // modulation step anyway); the tight form says the same one instant at a
 // time, m_h + v_t <= 1, which the relaxation cannot spread over the sum
 if( f_stability_after_start > 1 ) {
  // the rows of a start-up at t, which are fewer towards the end of the
  // horizon: the inner vectors are reserved to their size, so that no row
  // moves; with F1Strong the turn-on row (39) of each instant t instead,
  // m_t + sum_{h=t-min{tau^v,tau^+}+1}^t v_h <= u_t, the unit being on
  // throughout the tau^+ instants after a start-up, which with the rows
  // below describes the stability exactly
  StartUpStability.resize( T );
  const Index Kv = std::min( f_stability_after_start ,
                             std::max( f_MinUpTime , Index( 1 ) ) );
  for( Index t = init_t ; f_f1_strong && ( t < T ) ; ++t ) {
   StartUpStability[ t ].reserve( 1 );
   LinearFunction::v_coeff_pair cf;
   cf.push_back( coeff_pair( & v_modulation[ t ] , 1.0 ) );
   for( Index h = std::max( init_t , t + 1 > Kv ? t + 1 - Kv : 0 ) ;
        h <= t ; ++h )
    cf.push_back( coeff_pair( & v_start_up[ h - init_t ] , 1.0 ) );
   cf.push_back( coeff_pair( & v_commitment[ t ] , -1.0 ) );
   row( StartUpStability[ t ] , std::move( cf ) , -INF , 0 );
   }
  for( Index t = init_t ; ( ! f_f1_strong ) && ( t < T ) ; ++t ) {
   const Index h1 = std::min( t + f_stability_after_start , T );
   StartUpStability[ t ].reserve( f_tight_rules ? h1 - t - 1 : 1 );
   if( f_tight_rules )
    for( Index h = t + 1 ; h < h1 ; ++h )
     row( StartUpStability[ t ] ,
          { coeff_pair( & v_modulation[ h ] , 1.0 ) ,
            coeff_pair( & v_start_up[ t - init_t ] , 1.0 ) } , -INF , 1 );
   else {
    LinearFunction::v_coeff_pair cf;
    for( Index h = t ; h < h1 ; ++h )
     cf.push_back( coeff_pair( & v_modulation[ h ] , 1.0 ) );
    cf.push_back( coeff_pair( & v_start_up[ t - init_t ] ,
                              double( h1 - t ) ) );
    row( StartUpStability[ t ] , std::move( cf ) , -INF , double( h1 - t ) );
    }
   }
  add_rows( StartUpStability , f_f1_strong ? "StartUpTurnOn_Nuclear"
                                           : "StartUpStability_Nuclear" );

  // past the minimum up time: a step at t means the unit on throughout
  // [ t - tau^v , t ], hence on at j with no shut-down in ( j , t ], and
  // otherwise the tau^+ instants after j hold at most one shut-down, which
  // needs the unit on at j
  const int Bv = int( f_stability_after_start );
  const int tp = int( std::max( f_MinUpTime , Index( 1 ) ) );
  if( Bv > tp ) {
   const int it0 = int( init_t );
   const double u0 = ( f_InitUpDownTime > 0 ) ? 1 : 0;
   StartUpStabilityBack.reserve( T * ( Bv - tp ) );
   for( int t = it0 ; t < int( T ) ; ++t )
    for( int j = std::max( t - Bv , -1 ) ; j < t - tp ; ++j ) {
     LinearFunction::v_coeff_pair cf;
     cf.push_back( coeff_pair( & v_modulation[ t ] , 1.0 ) );
     for( int k = std::max( j + 1 , it0 ) ; k <= std::min( t , j + tp ) ;
          ++k )
      cf.push_back( coeff_pair( & v_shut_down[ k - it0 ] , 1.0 ) );
     if( j >= 0 )
      cf.push_back( coeff_pair( & v_commitment[ j ] , -1.0 ) );
     row( StartUpStabilityBack , std::move( cf ) , -INF ,
          ( j >= 0 ) ? 0.0 : u0 );
     }
   add_rows( StartUpStabilityBack , "StartUpStabilityBack_Nuclear" );
   }
  }

 // modulations per day- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( f_modulations_per_day >= 0 ) {
  ModulationsPerDayConst.reserve( days.size() );
  for( auto [ d0 , d1 ] : days ) {
   LinearFunction::v_coeff_pair cf;
   for( Index t = d0 ; t < d1 ; ++t )
    cf.push_back( coeff_pair( L > 1 ? & v_modulation_start[ t ]
                                    : & v_modulation[ t ] , 1.0 ) );
   row( ModulationsPerDayConst , std::move( cf ) , -INF ,
        double( f_modulations_per_day ) );
   }
  add_rows( ModulationsPerDayConst ,
                         "ModulationsPerDay_Nuclear" );
  }

 // start-ups per day- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( f_start_ups_per_day >= 0 ) {
  StartUpsPerDayConst.reserve( days.size() );
  for( auto [ d0 , d1 ] : days ) {
   LinearFunction::v_coeff_pair cf;
   for( Index t = std::max( d0 , init_t ) ; t < d1 ; ++t )
    cf.push_back( coeff_pair( & v_start_up[ t - init_t ] , 1.0 ) );
   if( ! cf.empty() )
    row( StartUpsPerDayConst , std::move( cf ) , -INF ,
         double( f_start_ups_per_day ) );
   }
  add_rows( StartUpsPerDayConst , "StartUpsPerDay_Nuclear" );
  }

 // start-ups per week, and the starts of the downward modulations - - - -
 build_week_rows();
 if( ! v_mod_start_dn.empty() ) {
  // a maximal sequence of downward steps is one modulation, the stability
  // forbidding a step right after the end of one: s^-_t >= d_t - d_{t-1},
  // s^-_t <= d_t and s^-_t <= 1 - m_{t-1} (a step at t - 1 in either
  // direction excludes a start at t, tau^M being at least 2, and the row
  // dominates s^-_t <= 1 - d_{t-1}), so that s^-_t is the start
  // whatever the sign of its cost; a downward step belongs to a modulation
  // started in the last L^M instants, d_t <= sum_{ h = t - L^M + 1 }^t
  // s^-_h, and a start of a downward modulation is one of a modulation,
  // s^-_t <= s^M_t. With L^M = 1 every downward step is a modulation,
  // s^-_t = d_t, which is the same at the integer points and stronger in
  // the relaxation
  const bool single = ( f_max_modulation_length <= 1 );
  const Index L = std::max( f_max_modulation_length , Index( 1 ) );
  DownModStartLink.reserve( single ? T : 5 * T );
  for( Index t = 0 ; t < T ; ++t ) {
   ColVariable * sd = & v_mod_start_dn[ t ];
   ColVariable * dt = & v_modulation_down[ t ];
   if( single ) {
    row( DownModStartLink , { coeff_pair( sd , 1.0 ) ,
                              coeff_pair( dt , -1.0 ) } , 0 , 0 );
    continue;
    }
   LinearFunction::v_coeff_pair cf;
   cf.push_back( coeff_pair( sd , 1.0 ) );
   cf.push_back( coeff_pair( dt , -1.0 ) );
   if( t )
    cf.push_back( coeff_pair( & v_modulation_down[ t - 1 ] , 1.0 ) );
   row( DownModStartLink , std::move( cf ) , 0 , INF );
   row( DownModStartLink , { coeff_pair( sd , 1.0 ) ,
                             coeff_pair( dt , -1.0 ) } , -INF , 0 );
   if( t )
    row( DownModStartLink ,
         { coeff_pair( sd , 1.0 ) ,
           coeff_pair( & v_modulation[ t - 1 ] , 1.0 ) } , -INF , 1 );
   if( t ) {   // at 0 the row is s^-_0 >= d_0, the first one
    LinearFunction::v_coeff_pair cl;
    cl.push_back( coeff_pair( dt , 1.0 ) );
    for( Index h = ( t + 1 > L ) ? t + 1 - L : 0 ; h <= t ; ++h )
     cl.push_back( coeff_pair( & v_mod_start_dn[ h ] , -1.0 ) );
    row( DownModStartLink , std::move( cl ) , -INF , 0 );
    }
   if( ! v_modulation_start.empty() )
    row( DownModStartLink , { coeff_pair( sd , 1.0 ) ,
                              coeff_pair( & v_modulation_start[ t ] ,
                                          -1.0 ) } , -INF , 0 );
   }
  add_rows( DownModStartLink , "DownModulationStart_Nuclear" );
  }

 build_deep_rows_f1( days );
 // the rows that are separated are those written on the start Variable,
 // which only exists if a modulation may last more than one instant
 if( generating_rows() ) {
  if( f_tight_cuts && ( ! v_modulation_start.empty() ) ) {
   v_cut_done.assign( 3 * T , 0 );
   add_dynamic_constraint( Nuclear_cuts , "Nuclear_cuts" );
   }
  else
   f_tight_cuts = false;
  }

 }  // end( NuclearUnitBlock::generate_operating_rules )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::build_band_rows( bool end_link , bool keep_move )
{
 if( ! has_power_bands() )
  return;

 const Index T = f_time_horizon;
 const Index L = f_max_modulation_length;
 const double INF = Inf< double >();

 // append the row lhs <= sum coeff * var <= rhs [see push_row()]
 auto row = [ & ]( std::vector< FRowConstraint > & rows ,
                   LinearFunction::v_coeff_pair && cf , double lhs ,
                   double rhs ) {
  push_row( rows , std::move( cf ) , lhs , rhs );
  };

 // the bands of the output - - - - - - - - - - - - - - - - - - - - - - - -
 // b^1_t + b^2_t + b^3_t = u_t : one band per on instant, none when off;
 // the output is always in its band:
 //   p_t >= Pmin b^1 + B_1 b^2 + B_2 b^3 , p_t <= B_1 b^1 + B_2 b^2 + Pmax b^3
 // with e_t = m_t ( 1 - m_{t+1} ) the last step of a modulation; the band
 // only changes there, hence the steps of a modulation that precede the
 // last one keep the output in the band of origin, and the last one lands
 // in an adjacent band:
 //   b^k_t - b^k_{t-1} <= e_t + ( 1 - u_{t-1} ) , and the other way round
 //   b^k_t + b^k_{t-1} <= 2 - e_t , b^1_t + b^3_{t-1} <= 1 , and vice versa
 // and it moves in the direction of the modulation, a step that does not
 // decrease the output leaving the unit no lower than it found it:
 //   b^k_t + b^{k+1}_{t-1} <= 1 + d_t , b^{k+1}_t + b^k_{t-1} <= 2 - d_t
 // which matters where the landing power is a breakpoint of the bands and
 // both of them would hold it
 const double B1 = v_power_bands[ 0 ] , B2 = v_power_bands[ 1 ];
 auto band = [ & ]( Index k , Index t ) { return( & v_band[ k * T + t ] ); };

 BandChoice.reserve( T );
 BandPower.reserve( 2 * T );

 // the rows of instant t, whose number depends on t: the inner vectors
 // are reserved to their largest size, so that no row moves
 if( end_link )
  ModulationEndLink.resize( T );
 if( keep_move ) {
  BandKeep.resize( T );
  BandMove.resize( T );
  }
 for( Index t = 0 ; t < T ; ++t ) {
  if( end_link )
   ModulationEndLink[ t ].reserve( 3 );
  if( keep_move ) {
   BandKeep[ t ].reserve( 6 );
   BandMove[ t ].reserve( 11 );
   }
  }

 for( Index t = 0 ; t < T ; ++t ) {
  // the operational bounds, as in the rows of ThermalUnitBlock
  const double pmin = get_operational_min_power( t );
  const double pmax = get_operational_max_power( t );

  row( BandChoice , { coeff_pair( band( 0 , t ) , 1.0 ) ,
                      coeff_pair( band( 1 , t ) , 1.0 ) ,
                      coeff_pair( band( 2 , t ) , 1.0 ) ,
                      coeff_pair( & v_commitment[ t ] , -1.0 ) } , 0 , 0 );

  row( BandPower , { coeff_pair( & v_active_power[ t ] , 1.0 ) ,
                     coeff_pair( band( 0 , t ) , - pmin ) ,
                     coeff_pair( band( 1 , t ) , - B1 ) ,
                     coeff_pair( band( 2 , t ) , - B2 ) } , 0 , INF );
  row( BandPower , { coeff_pair( & v_active_power[ t ] , 1.0 ) ,
                     coeff_pair( band( 0 , t ) , - B1 ) ,
                     coeff_pair( band( 1 , t ) , - B2 ) ,
                     coeff_pair( band( 2 , t ) , - pmax ) } , -INF , 0 );

  // e_t = m_t ( 1 - m_{t+1} ), the last step of a modulation, in the
  // default formulation (in the other ones e_t is defined by the ends of
  // the modulations, see build_compact_rows())
  if( end_link ) {
   row( ModulationEndLink[ t ] ,
        { coeff_pair( & v_modulation_end[ t ] , 1.0 ) ,
          coeff_pair( & v_modulation[ t ] , -1.0 ) } , -INF , 0 );
   if( t + 1 < T ) {
    row( ModulationEndLink[ t ] ,
         { coeff_pair( & v_modulation_end[ t ] , 1.0 ) ,
           coeff_pair( & v_modulation[ t + 1 ] , 1.0 ) } , -INF , 1 );
    row( ModulationEndLink[ t ] ,
         { coeff_pair( & v_modulation_end[ t ] , 1.0 ) ,
           coeff_pair( & v_modulation[ t ] , -1.0 ) ,
           coeff_pair( & v_modulation[ t + 1 ] , 1.0 ) } , 0 , INF );
    }
   // at the last instant of the horizon a modulation may be still in
   // progress, exactly as it may in the DP: e_{T-1} is then free below
   // m_{T-1}, and the band changes there or does not. A modulation that
   // the horizon cuts, however, still owes its last step, hence it may
   // only have L^M - 1 of them:
   // sum_{h=T-L^M}^{T-1} m_h - e_{T-1} <= L^M - 1
   // which for L^M = 1 says that a single-step modulation always ends
   else {
    LinearFunction::v_coeff_pair cf;
    for( Index h = ( T >= L ? T - L : 0 ) ; h < T ; ++h )
     cf.push_back( coeff_pair( & v_modulation[ h ] , 1.0 ) );
    cf.push_back( coeff_pair( & v_modulation_end[ T - 1 ] , -1.0 ) );
    row( ModulationEndLink[ t ] , std::move( cf ) , -INF ,
         double( L - 1 ) );
    }
   }

  // the configurations of F3b keep and move the band
  if( ! keep_move )
   continue;

  if( ! t ) {
   // the instant 0 has the (constant) band of the initial power, if the
   // unit is on at the beginning; if it is off, the band it restarts in
   // is free
   if( f_InitUpDownTime <= 0 )
    continue;
   const Index b0 = initial_band();
   // ... and if it shuts down at 0 it has no band at all, which is what
   // the term in the commitment leaves room for
   for( Index k = 0 ; k < 3 ; ++k ) {
    const double d0 = ( k == b0 ) ? 1.0 : 0.0;
    row( BandKeep[ t ] , { coeff_pair( band( k , 0 ) , 1.0 ) ,
                      coeff_pair( & v_modulation_end[ 0 ] , -1.0 ) } ,
         -INF , d0 );
    // d0 - b^k_0 <= e_0 + ( 1 - u_0 ): the band is the initial one unless
    // a modulation ends at 0, and the unit that shuts down there has none
    row( BandKeep[ t ] , { coeff_pair( band( k , 0 ) , -1.0 ) ,
                      coeff_pair( & v_modulation_end[ 0 ] , -1.0 ) ,
                      coeff_pair( & v_commitment[ 0 ] , 1.0 ) } ,
         -INF , 1 - d0 );
    row( BandMove[ t ] , { coeff_pair( band( k , 0 ) , 1.0 ) ,
                      coeff_pair( & v_modulation_end[ 0 ] , 1.0 ) } ,
         -INF , 2 - d0 );
    }
   if( b0 == 2 )
    row( BandMove[ t ] , { coeff_pair( band( 0 , 0 ) , 1.0 ) } , -INF , 0 );
   if( b0 == 0 )
    row( BandMove[ t ] , { coeff_pair( band( 2 , 0 ) , 1.0 ) } , -INF , 0 );
   // the band it may move to is the one the direction points at
   if( b0 > 0 )
    row( BandMove[ t ] , { coeff_pair( band( b0 - 1 , 0 ) , 1.0 ) ,
                      coeff_pair( & v_modulation_down[ 0 ] , -1.0 ) } ,
         -INF , 0 );
   if( b0 < 2 )
    row( BandMove[ t ] , { coeff_pair( band( b0 + 1 , 0 ) , 1.0 ) ,
                      coeff_pair( & v_modulation_down[ 0 ] , 1.0 ) } ,
         -INF , 1 );
   // no step up from the top band, no step down from the bottom one [see
   // the rows of t >= 1 below]
   if( b0 == 2 )
    row( BandMove[ t ] , { coeff_pair( & v_modulation[ 0 ] , 1.0 ) ,
                      coeff_pair( & v_modulation_down[ 0 ] , -1.0 ) } ,
         -INF , 0 );
   if( b0 == 0 )
    row( BandMove[ t ] , { coeff_pair( & v_modulation_down[ 0 ] , 1.0 ) } ,
         -INF , 0 );
   continue;
   }

  for( Index k = 0 ; k < 3 ; ++k ) {
   // the band does not change, unless a modulation ends or the unit was
   // off (in which case the band it restarts in is free)
   row( BandKeep[ t ] , { coeff_pair( band( k , t ) , 1.0 ) ,
                     coeff_pair( band( k , t - 1 ) , -1.0 ) ,
                     coeff_pair( & v_modulation_end[ t ] , -1.0 ) ,
                     coeff_pair( & v_commitment[ t - 1 ] , 1.0 ) } ,
        -INF , 1 );
   row( BandKeep[ t ] , { coeff_pair( band( k , t - 1 ) , 1.0 ) ,
                     coeff_pair( band( k , t ) , -1.0 ) ,
                     coeff_pair( & v_modulation_end[ t ] , -1.0 ) ,
                     coeff_pair( & v_commitment[ t ] , 1.0 ) } , -INF , 1 );
   // when a modulation ends the band does change
   row( BandMove[ t ] , { coeff_pair( band( k , t ) , 1.0 ) ,
                     coeff_pair( band( k , t - 1 ) , 1.0 ) ,
                     coeff_pair( & v_modulation_end[ t ] , 1.0 ) } ,
        -INF , 2 );
   }
  // and it moves to an adjacent band, never across the whole range
  row( BandMove[ t ] , { coeff_pair( band( 0 , t ) , 1.0 ) ,
                    coeff_pair( band( 2 , t - 1 ) , 1.0 ) } , -INF , 1 );
  row( BandMove[ t ] , { coeff_pair( band( 2 , t ) , 1.0 ) ,
                    coeff_pair( band( 0 , t - 1 ) , 1.0 ) } , -INF , 1 );
  // ... in the direction the modulation has: the unit ends a step that
  // does not decrease its output no lower than it began it, and a step
  // that does not increase it no higher (with the ends, the stronger rows
  // of the formulations by the direction of the last step)
  for( Index k = 0 ; end_link && ( k + 1 < 3 ) ; ++k ) {
   row( BandMove[ t ] , { coeff_pair( band( k , t ) , 1.0 ) ,
                     coeff_pair( band( k + 1 , t - 1 ) , 1.0 ) ,
                     coeff_pair( & v_modulation_down[ t ] , -1.0 ) } ,
        -INF , 1 );
   row( BandMove[ t ] , { coeff_pair( band( k + 1 , t ) , 1.0 ) ,
                     coeff_pair( band( k , t - 1 ) , 1.0 ) ,
                     coeff_pair( & v_modulation_down[ t ] , 1.0 ) } ,
        -INF , 2 );
   }
  // a step leaves the band the unit is in towards an adjacent one, hence
  // none goes up from the top band or down from the bottom one: within the
  // horizon this follows from the rows above, but a modulation that the
  // horizon cuts does not land, and it would escape them
  //   m_t - d_t + b^3_{t-1} <= 1 , d_t + b^1_{t-1} <= 1
  row( BandMove[ t ] , { coeff_pair( & v_modulation[ t ] , 1.0 ) ,
                    coeff_pair( & v_modulation_down[ t ] , -1.0 ) ,
                    coeff_pair( band( 2 , t - 1 ) , 1.0 ) } , -INF , 1 );
  row( BandMove[ t ] , { coeff_pair( & v_modulation_down[ t ] , 1.0 ) ,
                    coeff_pair( band( 0 , t - 1 ) , 1.0 ) } , -INF , 1 );
  }

 add_rows( BandChoice , "BandChoice_Nuclear" );
 add_rows( BandPower , "BandPower_Nuclear" );
 if( end_link )
  add_rows( ModulationEndLink , "ModulationEnd_Nuclear" );
 if( keep_move ) {
  add_rows( BandKeep , "BandKeep_Nuclear" );
  add_rows( BandMove , "BandMove_Nuclear" );
  }

 }  // end( NuclearUnitBlock::build_band_rows )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::build_deep_rows_f1(
                 const std::vector< std::pair< Index , Index > > & days )
{
 if( ! has_deep_decrease() )
  return;

 const Index T = f_time_horizon;
 const bool dir = ! v_modulation_down.empty();
 const double INF = Inf< double >();

 // append the row lhs <= sum coeff * var <= rhs [see push_row()]
 auto row = [ & ]( std::vector< FRowConstraint > & rows ,
                   LinearFunction::v_coeff_pair && cf , double lhs ,
                   double rhs ) {
  push_row( rows , std::move( cf ) , lhs , rhs );
  };

 // deep decreases - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // p_t + pd_t dd''_t >= pd_t ,
 // p_{t-1} - p_t - G_t dd'_t <= Dd_t with G_t = ( max{ D-_t , SD_t } -
 // Dd_t )^+ ,
 // dd_t - dd'_t - dd''_t - u_t >= -2
 // for the instants with an on predecessor (t = 0 only if on at the start)
 const Index t0 = first_deep_instant();
 DeepLowConst.reserve( T );
 DeepDropConst.reserve( T );
 DeepLinkConst.reserve( T );
 for( Index t = t0 ; t < T ; ++t ) {
  const double pd = v_deep_threshold[ t ];
  const double Dd = v_deep_gradient[ t ];
  // the decrease is at most max{ D-_t , SD_t } [see above]
  const double Pm = std::max( v_DeltaRampDown[ t ] , v_ShutDownLimit[ t ] );
  // the output of an on unit is at least its minimum power, hence the tight
  // form p_t + ( pd - Pmin )^+ dd''_t - pd u_t >= 0, which the off unit
  // (p_t = 0) satisfies with any dd''_t; without the commitment the
  // coefficient of dd''_t has to be the whole pd, which is weaker
  if( f_tight_rules )
   row( DeepLowConst ,
        { coeff_pair( & v_active_power[ t ] , 1.0 ) ,
          coeff_pair( & v_deep_low[ t ] ,
                      std::max( pd - get_operational_min_power( t ) ,
                                0.0 ) ) ,
          coeff_pair( & v_commitment[ t ] , - pd ) } , 0 , INF );
  else
   row( DeepLowConst , { coeff_pair( & v_active_power[ t ] , 1.0 ) ,
                         coeff_pair( & v_deep_low[ t ] , pd ) } , pd , INF );
  LinearFunction::v_coeff_pair cf;
  if( t )
   cf.push_back( coeff_pair( & v_active_power[ t - 1 ] , 1.0 ) );
  cf.push_back( coeff_pair( & v_active_power[ t ] , -1.0 ) );
  cf.push_back( coeff_pair( & v_deep_drop[ t ] ,
                            - std::max( Pm - Dd , 0.0 ) ) );
  row( DeepDropConst , std::move( cf ) , -INF ,
       Dd - ( t ? 0 : f_InitialPower ) );
  // counted once per downward modulation, the deep decrease is not counted
  // again where the modulation has had it already
  LinearFunction::v_coeff_pair cl = { coeff_pair( & v_deep[ t ] , 1.0 ) ,
                                      coeff_pair( & v_deep_drop[ t ] , -1.0 ) ,
                                      coeff_pair( & v_deep_low[ t ] , -1.0 ) ,
                                      coeff_pair( & v_commitment[ t ] , -1.0 ) };
  if( ! v_deep_done.empty() )
   cl.push_back( coeff_pair( & v_deep_done[ t ] , 1.0 ) );
  row( DeepLinkConst , std::move( cl ) , -2 , INF );
  }
 add_rows( DeepLowConst , "DeepLow_Nuclear" );
 add_rows( DeepDropConst , "DeepDrop_Nuclear" );
 add_rows( DeepLinkConst , "DeepLink_Nuclear" );

 // a decrease by more than the deep gradient is larger than what a stable
 // instant allows, hence a deep decrease is a downward modulation step:
 // dd_t <= d_t (<= m_t when the direction does not matter)
 if( f_tight_rules ) {
  DeepDownLink.reserve( T );
  for( Index t = t0 ; t < T ; ++t )
   if( ! NuclearRules::may_be_deep( v_modulation_ramp_down[ t ] ,
                                    v_deep_gradient[ t ] ) )
    row( DeepDownLink ,
         { coeff_pair( & v_deep[ t ] , 1.0 ) ,
           coeff_pair( dir ? & v_modulation_down[ t ] : & v_modulation[ t ] ,
                       -1.0 ) } , -INF , 0 );
  if( ! DeepDownLink.empty() )
   add_rows( DeepDownLink , "DeepDownLink_Nuclear" );
  }

 if( f_deep_decreases_per_day >= 0 ) {
  DeepDecreasesPerDayConst.reserve( days.size() );
  for( auto [ d0 , d1 ] : days ) {
   LinearFunction::v_coeff_pair cf;
   for( Index t = d0 ; t < d1 ; ++t )
    cf.push_back( coeff_pair( & v_deep[ t ] , 1.0 ) );
   row( DeepDecreasesPerDayConst , std::move( cf ) , -INF ,
        double( f_deep_decreases_per_day ) );
   }
  add_rows( DeepDecreasesPerDayConst ,
                         "DeepDecreasesPerDay_Nuclear" );
  }

 build_deep_bound_rows();
 build_deep_once_rows();

 }  // end( NuclearUnitBlock::build_deep_rows_f1 )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::build_deep_once_rows( void )
{
 if( v_deep_done.empty() )
  return;

 const Index T = f_time_horizon;
 const double INF = Inf< double >();

 auto row = [ & ]( LinearFunction::v_coeff_pair && cf , double lhs ,
                   double rhs ) {
  push_row( DeepOnceConst , std::move( cf ) , lhs , rhs );
  };

 // the modulation in progress at t is downward and was at t - 1, which then
 // was a step of the same one (the stability forbids a step right after
 // the end of a modulation), and it has had its deep decrease if it had it
 // before t - 1 or at t - 1: h_t <= d_t , h_t <= d_{t-1} ,
 // h_t <= h_{t-1} + dd_{t-1}, and h_0 <= 0. Where the starts s^-_t of the
 // downward modulations exist, the first two are the single
 // h_t <= d_t - s^-_t (= d_{t-1} - f^-_t in the flow formulations), a
 // modulation that has had its deep decrease not starting at t. A
 // modulation has at most L^M steps and contains t, hence the deep decrease
 // it has had is in the last L^M - 1 instants,
 // h_t <= sum_{ k = t - L^M + 1 }^{ t - 1 } dd_k , written for t >= L^M
 // (for t < L^M the recursion above gives it); with L^M = 2 it is
 // h_t <= dd_{t-1}, which makes the recursion redundant
 const Index L = std::max( f_max_modulation_length , Index( 2 ) );
 const bool has_s = ! v_mod_start_dn.empty();
 DeepOnceConst.reserve( 7 * T + 1 );
 row( { coeff_pair( & v_deep_done[ 0 ] , 1.0 ) } , -INF , 0 );
 for( Index t = 1 ; t < T ; ++t ) {
  ColVariable * h = & v_deep_done[ t ];
  if( has_s )
   row( { coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_modulation_down[ t ] , -1.0 ) ,
          coeff_pair( & v_mod_start_dn[ t ] , 1.0 ) } , -INF , 0 );
  else {
   row( { coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_modulation_down[ t ] , -1.0 ) } , -INF , 0 );
   row( { coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_modulation_down[ t - 1 ] , -1.0 ) } , -INF , 0 );
   }
  if( ( L > 2 ) || ( t < L ) )
   row( { coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_deep_done[ t - 1 ] , -1.0 ) ,
          coeff_pair( & v_deep[ t - 1 ] , -1.0 ) } , -INF , 0 );
  if( t >= L ) {
   LinearFunction::v_coeff_pair cf;
   cf.reserve( L );
   cf.push_back( coeff_pair( h , 1.0 ) );
   for( Index k = t - L + 1 ; k < t ; ++k )
    cf.push_back( coeff_pair( & v_deep[ k ] , -1.0 ) );
   row( std::move( cf ) , -INF , 0 );
   }
  }

 // and from below: t continues a downward modulation where d_{t-1} =
 // d_t = 1, and it has had its deep decrease if h_{t-1} = 1 or
 // delta_{t-1} = 1, whence h_t >= h_{t-1} + d_t - 1 and
 // h_t >= delta_{t-1} + d_{t-1} + d_t - 2; there the deep decrease is not
 // counted again, delta_t + h_t <= 1, so that delta_t is the one of the
 // move whatever the sign of its cost. Where the ends of the downward
 // modulations are f^-_t = d_{t-1} - d_t + s^-_t by the flow (34) (in F3a
 // by the projection of f^-_t, in F4 by the runs), with f^-_t + d_t <= 1
 // by (36) in the LP (in F4 by the occupation of t), and a deep decrease is
 // a downward step by the split, delta <= d (F2, F3a, F4 and F2A, the rows
 // of the stability written), the first two rows are the single
 // h_t >= h_{t-1} + delta_{t-1} - f^-_t, which implies both, and the last
 // one is delta_t + h_t <= d_t; elsewhere delta <= d depends on the data,
 // which change the rows in place only [see update_rows()]
 const int form = f_rules_form;
 const bool ends = has_s && ( ! f_window_cuts ) && ( ! f_deep_f1 ) &&
                   ( ( form == F2Form ) || ( form == F2AForm ) ||
                     ( form == F3aForm ) || ( form == F4Form ) );
 for( Index t = 1 ; t < T ; ++t ) {
  ColVariable * h = & v_deep_done[ t ];
  if( ends )
   row( { coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_deep_done[ t - 1 ] , -1.0 ) ,
          coeff_pair( & v_deep[ t - 1 ] , -1.0 ) ,
          coeff_pair( & v_modulation_down[ t - 1 ] , 1.0 ) ,
          coeff_pair( & v_modulation_down[ t ] , -1.0 ) ,
          coeff_pair( & v_mod_start_dn[ t ] , 1.0 ) } , 0 , INF );
  else {
   row( { coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_deep_done[ t - 1 ] , -1.0 ) ,
          coeff_pair( & v_modulation_down[ t ] , -1.0 ) } , -1 , INF );
   row( { coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_deep[ t - 1 ] , -1.0 ) ,
          coeff_pair( & v_modulation_down[ t - 1 ] , -1.0 ) ,
          coeff_pair( & v_modulation_down[ t ] , -1.0 ) } , -2 , INF );
   }
  if( ends )
   row( { coeff_pair( & v_deep[ t ] , 1.0 ) , coeff_pair( h , 1.0 ) ,
          coeff_pair( & v_modulation_down[ t ] , -1.0 ) } , -INF , 0 );
  else
   row( { coeff_pair( & v_deep[ t ] , 1.0 ) , coeff_pair( h , 1.0 ) } ,
        -INF , 1 );
  }

 add_rows( DeepOnceConst , "DeepOnce_Nuclear" );

 }  // end( NuclearUnitBlock::build_deep_once_rows )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::build_deep_bound_rows( void )
{
 if( v_deep_drop.empty() )
  return;

 const Index T = f_time_horizon;
 const double INF = Inf< double >();

 auto row = [ & ]( LinearFunction::v_coeff_pair && cf , double lhs ,
                   double rhs ) {
  push_row( DeepBoundConst , std::move( cf ) , lhs , rhs );
  };

 // with the indicators of (29)-(31), a deep decrease only where both of
 // its conditions hold, at least at their boundary: dd_t <= dd'_t ,
 // dd_t <= dd''_t , p_t <= pd_t dd''_t + P^mx_t ( 1 - dd''_t ) and
 // p_{t-1} - p_t >= Dd_t dd'_t - M_t ( 1 - dd'_t ), the increase of the
 // output being at most M_t = min{ P^mx_t , max{ D+_t , P^su_t } } by the
 // rows (3) and (1); and only at an instant that stays on and is not an
 // upward step, dd_t + m_t - d_t + v_t <= u_t, since a start-up and an
 // upward step may leave the output unchanged, which a gradient of 0
 // would take as a deep decrease. So delta_t is the deep decrease of the
 // move, whether it is counted at every instant or once per modulation
 const Index t0 = first_deep_instant();
 DeepBoundConst.reserve( 6 * T );
 for( Index t = t0 ; t < T ; ++t ) {
  const double pd = v_deep_threshold[ t ];
  const double Dd = v_deep_gradient[ t ];
  const double up = get_operational_max_power( t );
  const double M = std::min( up , std::max( v_DeltaRampUp[ t ] ,
                                            v_StartUpLimit[ t ] ) );
  // where the ramp down does not exceed the gradient, no step of an on
  // unit decreases the output by more than it, and the closure of the
  // deep decreases is empty: dd_t <= 0 there, as in the split of F2 and
  // as in the dynamic programs [see deep_once()], with their margin [see
  // NuclearRules::on_moves()]; the rows depend on the data only by their
  // coefficients and right-hand sides [see update_rows()]
  row( { coeff_pair( & v_deep[ t ] , 1.0 ) ,
         coeff_pair( & v_deep_drop[ t ] ,
                     NuclearRules::may_be_deep( v_DeltaRampDown[ t ] , Dd )
                     ? -1.0 : 0.0 ) } , -INF , 0 );
  row( { coeff_pair( & v_deep[ t ] , 1.0 ) ,
         coeff_pair( & v_deep_low[ t ] , -1.0 ) } , -INF , 0 );
  LinearFunction::v_coeff_pair cu = {
   coeff_pair( & v_deep[ t ] , 1.0 ) ,
   coeff_pair( & v_modulation[ t ] , 1.0 ) ,
   coeff_pair( & v_modulation_down[ t ] , -1.0 ) };
  if( t >= init_t )
   cu.push_back( coeff_pair( & v_start_up[ t - init_t ] , 1.0 ) );
  cu.push_back( coeff_pair( & v_commitment[ t ] , -1.0 ) );
  row( std::move( cu ) , -INF , 0 );
  // a stable instant whose window does not decrease the output by more
  // than the gradient (with the margin of the dynamic programs) has no
  // deep decrease, dd_t <= d_t, where (32) is not written (dd_t <= d_t + 1
  // elsewhere)
  const double Dm = v_modulation_ramp_down[ t ];
  const bool no_stable = ( ! NuclearRules::may_be_deep(
                             std::min( v_DeltaRampDown[ t ] , Dm ) , Dd ) ) &&
                         ! ( f_tight_rules &&
                             ( ! NuclearRules::may_be_deep( Dm , Dd ) ) );
  row( { coeff_pair( & v_deep[ t ] , 1.0 ) ,
         coeff_pair( & v_modulation_down[ t ] , -1.0 ) } , -INF ,
       no_stable ? 0 : 1 );
  row( { coeff_pair( & v_active_power[ t ] , 1.0 ) ,
         coeff_pair( & v_deep_low[ t ] , std::max( up - pd , 0.0 ) ) } ,
       -INF , up );
  LinearFunction::v_coeff_pair cf;
  if( t )
   cf.push_back( coeff_pair( & v_active_power[ t - 1 ] , 1.0 ) );
  cf.push_back( coeff_pair( & v_active_power[ t ] , -1.0 ) );
  cf.push_back( coeff_pair( & v_deep_drop[ t ] , - ( Dd + M ) ) );
  row( std::move( cf ) , - M - ( t ? 0 : f_InitialPower ) , INF );
  }

 add_rows( DeepBoundConst , "DeepBound_Nuclear" );

 }  // end( NuclearUnitBlock::build_deep_bound_rows )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::build_week_rows( void )
{
 if( f_start_ups_per_week < 0 )
  return;

 // sum_{ t in W , t >= t_0 } v_t <= N^sw for each week W, the row being
 // absent in a week that ends before t_0
 const auto weeks = week_ranges();
 StartUpsPerWeekConst.reserve( weeks.size() );
 for( auto [ w0 , w1 ] : weeks ) {
  LinearFunction::v_coeff_pair cf;
  for( Index t = std::max( w0 , init_t ) ; t < w1 ; ++t )
   cf.push_back( coeff_pair( & v_start_up[ t - init_t ] , 1.0 ) );
  if( ! cf.empty() )
   push_row( StartUpsPerWeekConst , std::move( cf ) , - Inf< double >() ,
             double( f_start_ups_per_week ) );
  }
 add_rows( StartUpsPerWeekConst , "StartUpsPerWeek_Nuclear" );

 }  // end( NuclearUnitBlock::build_week_rows )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::generate_dynamic_constraints( Configuration * dycc )
{
 // the Perspective Cuts of the thermal part
 ThermalUnitBlock::generate_dynamic_constraints( dycc );

 if( ! ( f_tight_cuts || f_window_cuts ) )
  return;

 const Index T = f_time_horizon;
 const Index L = f_max_modulation_length;
 const double tol = 1e-6;

 auto val = [ & ]( const ColVariable & v ) { return( v.get_value() ); };

 // add the row lhs <= sum coeff * var <= rhs to the separated ones
 auto cut = [ & ]( LinearFunction::v_coeff_pair && cf , double rhs ) {
  std::list< FRowConstraint > one( 1 );
  one.front().set_lhs( - Inf< double >() );
  one.front().set_rhs( rhs );
  one.front().set_function( new LinearFunction( std::move( cf ) ) , eNoMod );
  add_dynamic_constraints( Nuclear_cuts , one , eNoBlck );
  };

 // the rows of F2 on the stability and on the longest modulation
 if( f_window_cuts ) {
  for( Index k = 0 ; k < v_window_rows.size() ; ++k ) {
   if( v_window_done[ k ] )
    continue;
   const auto & [ cf , rhs ] = v_window_rows[ k ];
   double lhs = 0;
   for( const auto & [ x , a ] : cf )
    lhs += a * x->get_value();
   if( lhs > rhs + tol * std::max( 1.0 , std::abs( rhs ) ) ) {
    auto c = cf;
    cut( std::move( c ) , rhs );
    v_window_done[ k ] = 1;
    }
   }
  return;
  }

 for( Index t = 0 ; t < T ; ++t ) {
  // at most one start in any tau^M instants
  if( ( ! v_cut_done[ t ] ) && ( t + 1 < T ) ) {
   const Index K = std::min( Index( f_modulation_interval ) , T - t );
   if( K >= 2 ) {
    double lhs = 0;
    for( Index h = 0 ; h < K ; ++h )
     lhs += val( v_modulation_start[ t + h ] );
    if( lhs > 1 + tol ) {
     LinearFunction::v_coeff_pair cf;
     for( Index h = 0 ; h < K ; ++h )
      cf.push_back( coeff_pair( & v_modulation_start[ t + h ] , 1.0 ) );
     cut( std::move( cf ) , 1.0 );
     v_cut_done[ t ] = 1;
     }
    }
   }

  // a modulation ending at t forbids the starts up to t + tau^M - 1
  if( ( ! v_cut_done[ T + t ] ) && ( t + 1 < T ) ) {
   const Index K = std::min( Index( f_modulation_interval - 1 ) , T - 1 - t );
   if( K >= 1 ) {
    double lhs = val( v_modulation[ t ] ) - val( v_modulation[ t + 1 ] );
    for( Index h = 1 ; h <= K ; ++h )
     lhs += val( v_modulation_start[ t + h ] );
    if( lhs > 1 + tol ) {
     LinearFunction::v_coeff_pair cf;
     cf.push_back( coeff_pair( & v_modulation[ t ] , 1.0 ) );
     cf.push_back( coeff_pair( & v_modulation[ t + 1 ] , -1.0 ) );
     for( Index h = 1 ; h <= K ; ++h )
      cf.push_back( coeff_pair( & v_modulation_start[ t + h ] , 1.0 ) );
     cut( std::move( cf ) , 1.0 );
     v_cut_done[ T + t ] = 1;
     }
    }
   }

  // each step belongs to a modulation started in the last L instants
  if( ! v_cut_done[ 2 * T + t ] ) {
   const Index h0 = ( t >= L ? t - L + 1 : 0 );
   double lhs = val( v_modulation[ t ] );
   for( Index h = h0 ; h <= t ; ++h )
    lhs -= val( v_modulation_start[ h ] );
   if( lhs > tol ) {
    LinearFunction::v_coeff_pair cf;
    cf.push_back( coeff_pair( & v_modulation[ t ] , 1.0 ) );
    for( Index h = h0 ; h <= t ; ++h )
     cf.push_back( coeff_pair( & v_modulation_start[ h ] , -1.0 ) );
    cut( std::move( cf ) , 0.0 );
    v_cut_done[ 2 * T + t ] = 1;
    }
   }
  }
 }  // end( NuclearUnitBlock::generate_dynamic_constraints )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_solution( void )
{
 // the thermal part: the start-up, the shut-down and the perspective-cut
 // auxiliaries out of ( p , u )
 ThermalUnitBlock::set_solution();

 auto Pi = get_const_active_power( 0 );
 auto Ci = get_const_commitment( 0 );
 if( ( ! Pi ) || ( ! Ci ) )
  return;             // no canonical variables: nothing to derive from

 // the start of a modulation: s_t = ( m_t - m_{t-1} )^+, the unit not being
 // in the middle of one at the beginning of the horizon
 if( ( ! v_modulation_start.empty() ) && ( ! v_modulation.empty() ) )
  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   const double m = v_modulation[ t ].get_value();
   const double mp = t ? v_modulation[ t - 1 ].get_value() : 0.0;
   v_modulation_start[ t ].set_value( std::max( m - mp , 0.0 ) );
   }

 // the deep decrease done in the downward modulation in progress:
 // h_t = d_{t-1} d_t ( h_{t-1} or \delta_{t-1} ), \delta_t being the
 // counted ones
 auto bit = []( const std::vector< ColVariable > & v , Index t ) {
  return( v[ t ].get_value() > 0.5 );
  };
 if( ! v_deep_done.empty() ) {
  v_deep_done[ 0 ].set_value( 0 );
  for( Index t = 1 ; t < f_time_horizon ; ++t )
   v_deep_done[ t ].set_value(
    ( bit( v_modulation_down , t - 1 ) && bit( v_modulation_down , t ) &&
      ( ( v_deep_done[ t - 1 ].get_value() > 0.5 ) || bit( v_deep , t - 1 ) ) )
    ? 1 : 0 );
  }

 // the two indicators of the deep decreases, \delta_t being given (by the
 // Solver that wrote the schedule, which paid for it): the rows force each
 // to 1 as soon as its condition holds (the output below the threshold, the
 // drop above the gradient), and \delta_t to 1 when both do at an on
 // instant; at a deep decrease both are 1, and otherwise each is 1 when its
 // condition holds, save that when both hold at an on instant without a
 // deep decrease (which a Solver only allows within its tolerance) the one
 // nearer to its boundary, relative to the quantity compared, is taken as
 // not holding. The instant before the first one is the initial power, and
 // an initially off unit has no predecessor to drop from
 if( ( ! v_deep.empty() ) && ( ! v_deep_drop.empty() ) ) {
  const Index t0 = first_deep_instant();
  for( Index t = 0 ; t < f_time_horizon ; ++t ) {
   if( t < t0 ) {
    v_deep_drop[ t ].set_value( 0 );
    v_deep_low[ t ].set_value( 0 );
    continue;
    }
   const double p = Pi[ t ].get_value();
   const double pp = t ? Pi[ t - 1 ].get_value() : f_InitialPower;
   // where the modulation has had its deep decrease the conditions need
   // not exclude each other
   const bool on = ( Ci[ t ].get_value() > 0.5 ) &&
                   ( v_deep_done.empty() ||
                     ( v_deep_done[ t ].get_value() < 0.5 ) );
   const bool deep = v_deep[ t ].get_value() > 0.5;
   const double under = ( v_deep_threshold[ t ] - p ) /
                        std::max( 1.0 , v_deep_threshold[ t ] );
   const double over = ( pp - p - v_deep_gradient[ t ] ) /
                       std::max( 1.0 , v_deep_gradient[ t ] );
   bool low = deep || ( under > 0 );
   bool drop = deep || ( over > 0 );
   if( on && low && drop && ( ! deep ) ) {
    if( over <= under )
     drop = false;
    else
     low = false;
    }
   v_deep_low[ t ].set_value( low ? 1 : 0 );
   v_deep_drop[ t ].set_value( drop ? 1 : 0 );
   }
  }

 // the last step of a modulation and the band of the output, if the output
 // is banded: e_t = m_t ( 1 - m_{t+1} ), save at the last instant of the
 // horizon, where a modulation that the horizon cuts may be still in
 // progress; it has ended there if the whole window is modulating, or if
 // its step is not a full ramp in its direction, which only a last step is
 // allowed to be, or if its output is out of the band of origin, which
 // only a last step may leave
 if( has_power_bands() && ( ! v_modulation.empty() ) ) {
  const Index T = f_time_horizon;
  const double B1 = v_power_bands[ 0 ] , B2 = v_power_bands[ 1 ];

  for( Index t = 0 ; t + 1 < T ; ++t )
   v_modulation_end[ t ].set_value(
    ( ( v_modulation[ t ].get_value() > 0.5 ) &&
      ( v_modulation[ t + 1 ].get_value() < 0.5 ) ) ? 1 : 0 );

  // whether e_{T-1} is only guessed from the size of the step: a last step
  // may also be a full ramp, and a step of a MILP solver may miss the full
  // ramp by its tolerance, hence the band sweep below decides then
  bool guessed = false;
  if( T ) {
   const Index t = T - 1;
   bool ended = v_modulation[ t ].get_value() > 0.5;
   if( ended ) {
    // the window of the last L^M instants has to be all inside the horizon,
    // since the unit is never in the middle of a modulation at its start: a
    // modulation that covers a horizon shorter than L^M may be cut by it
    bool forced = ( T >= f_max_modulation_length );
    for( Index h = ( T >= f_max_modulation_length ?
                     T - f_max_modulation_length : 0 ) ;
         forced && ( h < T ) ; ++h )
     if( v_modulation[ h ].get_value() < 0.5 )
      forced = false;
    const double pp = t ? Pi[ t - 1 ].get_value() : power_before();
    const bool down = ( ! v_modulation_down.empty() ) &&
                      ( v_modulation_down[ t ].get_value() > 0.5 );
    const double mv = down ? pp - Pi[ t ].get_value()
                           : Pi[ t ].get_value() - pp;
    const double D = down ? v_DeltaRampDown[ t ] : v_DeltaRampUp[ t ];
    ended = forced || ( mv < D - 1e-5 * std::max( 1.0 , D ) );
    guessed = ! forced;
    }
   v_modulation_end[ t ].set_value( ended ? 1 : 0 );
   }

  // the band is not a pointwise choice: it has to contain p_t, but it only
  // changes where a modulation ends, it has to change there, and it moves
  // to an adjacent one, so a band that fits p_t at one instant may leave
  // none that fits at the next. It is therefore picked by a sweep over the
  // three of them, the fourth state standing for the instants in which the
  // unit is off and has no band; a solution whose bands cannot be made
  // consistent is left with the one that fits each instant, so that the
  // rows it breaks are the ones that say why
  // a band fits p_t up to the default integrality tolerance of a MILP
  // solver, 1e-5 relative to its bounds: an on instant of its schedule may
  // have u_t = 1 - 1e-5, and p_t below the minimum power by as much
  auto fits = [ & ]( Index k , Index t ) -> bool {
   const double lo = k ? ( ( k > 1 ) ? B2 : B1 ) :
                         get_operational_min_power( t );
   const double hi = ( k > 1 ) ? get_operational_max_power( t ) :
                                 ( k ? B2 : B1 );
   const double p = Pi[ t ].get_value();
   const double tol = 1e-5 * std::max( 1.0 , std::max( std::abs( lo ) ,
                                                       std::abs( hi ) ) );
   return( ( p >= lo - tol ) && ( p <= hi + tol ) );
   };

  const Index none = 3;      // the state of an instant with no band
  std::vector< std::array< bool , 4 > > seen( T , { false , false , false ,
                                                    false } );
  std::vector< std::array< unsigned char , 4 > > back( T , { 0 , 0 , 0 , 0 } );
  const Index b_init = ( f_InitUpDownTime <= 0 ) ? none :
                       ( initial_band() );

  auto step = [ & ]( Index t , Index j , Index k ) -> bool {
   if( k == none )
    return( Ci[ t ].get_value() <= 0.5 );
   if( Ci[ t ].get_value() <= 0.5 )
    return( false );
   if( ! fits( k , t ) )
    return( false );
   if( j == none )                    // a start-up picks its band freely
    return( true );
   // the direction of the step, which the bands always have (25), (26)
   const bool mod = v_modulation[ t ].get_value() > 0.5;
   const bool down = v_modulation_down[ t ].get_value() > 0.5;
   if( mod && ( down ? ( j == 0 ) : ( j == 2 ) ) )
    return( false );                  // outwards from an extreme band (26)
   if( v_modulation_end[ t ].get_value() > 0.5 )  // the adjacent band in
    return( down ? ( j > 0 ) && ( k == j - 1 )    // the direction of the
                 : ( k == j + 1 ) );              // modulation (24), (25)
   return( k == j );
   };

  auto sweep = [ & ]( void ) -> Index {
   for( Index t = 0 ; t < T ; ++t )
    seen[ t ] = { false , false , false , false };
   for( Index k = 0 ; k < 4 ; ++k )
    if( step( 0 , b_init , k ) ) {
     seen[ 0 ][ k ] = true;
     back[ 0 ][ k ] = b_init;
     }
   for( Index t = 1 ; t < T ; ++t )
    for( Index j = 0 ; j < 4 ; ++j ) {
     if( ! seen[ t - 1 ][ j ] )
      continue;
     for( Index k = 0 ; k < 4 ; ++k )
      if( ( ! seen[ t ][ k ] ) && step( t , j , k ) ) {
       seen[ t ][ k ] = true;
       back[ t ][ k ] = j;
       }
     }
   Index lst = 4;
   for( Index k = 0 ; ( k < 4 ) && ( lst > 3 ) ; ++k )
    if( T && seen[ T - 1 ][ k ] )
     lst = k;
   return( lst );
   };

  std::vector< Index > b( T , none );
  Index last = sweep();
  // a full-ramp step at T - 1 that leaves the band of origin can only be
  // the last step of a modulation, landing in the adjacent band, and one
  // that keeps it a step of a modulation that the horizon cuts
  if( ( last > 3 ) && guessed ) {
   const double e = v_modulation_end[ T - 1 ].get_value();
   v_modulation_end[ T - 1 ].set_value( 1 - e );
   if( ( last = sweep() ) > 3 )
    v_modulation_end[ T - 1 ].set_value( e );
   }
  if( last < 4 )
   for( Index t = T ; t-- ; ) {
    b[ t ] = last;
    last = back[ t ][ last ];
    }
  else
   for( Index t = 0 ; t < T ; ++t ) {
    b[ t ] = none;
    if( Ci[ t ].get_value() > 0.5 )
     for( Index k = 0 ; k < 3 ; ++k )
      if( fits( k , t ) ) { b[ t ] = k; break; }
    }

  for( Index t = 0 ; t < T ; ++t )
   for( Index k = 0 ; k < 3 ; ++k )
    v_band[ k * T + t ].set_value( ( b[ t ] == k ) ? 1 : 0 );
  }

 // the Variable of the formulation of the rules, if it is not the default
 // one, from all of the above
 set_form_solution();

 // the starts of the downward modulations, s^-_t = d_t ( 1 - d_{t-1} ),
 // the stability forbidding a step right after the end of one
 if( ( ! v_mod_start_dn.empty() ) && ( ! v_modulation_down.empty() ) )
  for( Index t = 0 ; t < f_time_horizon ; ++t )
   v_mod_start_dn[ t ].set_value( ( bit( v_modulation_down , t ) &&
                                    ( ( t == 0 ) ||
                                      ! bit( v_modulation_down , t - 1 ) ) )
                                  ? 1 : 0 );

 }  // end( NuclearUnitBlock::set_solution )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::generate_objective( Configuration * objc )
{
 if( objective_generated() )
  return;

 // a term whose Variable exist enters the Objective if the unit has its
 // cost or the Configuration of the Objective asks for it (bit 2 the
 // downward steps, bit 3 the deep decreases, bit 4 the starts of the
 // downward modulations [see ThermalUnitBlock::objective_bits()]), with
 // coefficient 0 where the cost is absent, which stays so in the data, as
 // for the reserves, so that a decomposition finds its coefficient there
 const int objr = objective_bits( objc );
 auto in_obj = [ & ]( int bit , const std::vector< ColVariable > & vars ,
                      const std::vector< double > & cost ) {
  return( ( ! vars.empty() ) &&
          ( ( ! cost.empty() ) || ( objr & ( 1 << bit ) ) ) );
  };
 f_mod_cost_in_obj = in_obj( 2 , v_modulation_down , v_down_modulation_cost );
 f_deep_cost_in_obj = in_obj( 3 , v_deep , v_deep_cost );
 f_start_cost_in_obj = in_obj( 4 , v_mod_start_dn , v_down_mod_start_cost );

 ThermalUnitBlock::generate_objective( objc );

 auto vars = objective_tail_terms();
 f_obj_ntail = vars.size();
 if( ! vars.empty() )
  static_cast< DQuadFunction * >( objective.get_function() )->add_variables(
                                                std::move( vars ) , eNoMod );

 }  // end( NuclearUnitBlock::generate_objective )

/*--------------------------------------------------------------------------*/

DQuadFunction::v_coeff_triple NuclearUnitBlock::objective_tail_terms( void )
{
 // the costs of the downward modulation steps, of the deep decreases and of
 // the downward modulations, after all the Variable of the
 // ThermalUnitBlock [see objective_tail()], in this order
 DQuadFunction::v_coeff_triple vars;
 auto section = [ & ]( bool in , std::vector< ColVariable > & x ,
                       const std::vector< double > & cost ) {
  if( in )
   for( Index t = 0 ; t < f_time_horizon ; ++t )
    vars.push_back( std::make_tuple( & x[ t ] ,
                                     cost.empty() ? 0.0 : cost[ t ] ,
                                     0.0 ) );
  };
 section( f_mod_cost_in_obj , v_modulation_down , v_down_modulation_cost );
 section( f_deep_cost_in_obj , v_deep , v_deep_cost );
 section( f_start_cost_in_obj , v_mod_start_dn , v_down_mod_start_cost );
 return( vars );

 }  // end( NuclearUnitBlock::objective_tail_terms )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_down_modulation_costs( MF_dbl_sp values ,
                                                  Subset && subset ,
                                                  const bool ordered ,
                                                  ModParam issuePMod ,
                                                  ModParam issueAMod )
{
 guts_of_set_rule_costs( values , std::move( subset ) , ordered ,
                         v_down_modulation_cost , mod_cost_pos() ,
                         NuclearUnitBlockMod::eSetModCost ,
                         issuePMod , issueAMod ,
                         "NuclearUnitBlock::set_down_modulation_costs" );

 }  // end( NuclearUnitBlock::set_down_modulation_costs( subset ) )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_down_modulation_costs( MF_dbl_sp values ,
                                                  Range rng ,
                                                  ModParam issuePMod ,
                                                  ModParam issueAMod )
{
 guts_of_set_rule_costs( values , rng , v_down_modulation_cost ,
                         mod_cost_pos() ,
                         NuclearUnitBlockMod::eSetModCost ,
                         issuePMod , issueAMod ,
                         "NuclearUnitBlock::set_down_modulation_costs" );

 }  // end( NuclearUnitBlock::set_down_modulation_costs )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_deep_decrease_costs( MF_dbl_sp values ,
                                                Subset && subset ,
                                                const bool ordered ,
                                                ModParam issuePMod ,
                                                ModParam issueAMod )
{
 guts_of_set_rule_costs( values , std::move( subset ) , ordered , v_deep_cost ,
                         deep_cost_pos() ,
                         NuclearUnitBlockMod::eSetDeepCost ,
                         issuePMod , issueAMod ,
                         "NuclearUnitBlock::set_deep_decrease_costs" );

 }  // end( NuclearUnitBlock::set_deep_decrease_costs( subset ) )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_deep_decrease_costs( MF_dbl_sp values , Range rng ,
                                                ModParam issuePMod ,
                                                ModParam issueAMod )
{
 guts_of_set_rule_costs( values , rng , v_deep_cost , deep_cost_pos() ,
                         NuclearUnitBlockMod::eSetDeepCost ,
                         issuePMod , issueAMod ,
                         "NuclearUnitBlock::set_deep_decrease_costs" );

 }  // end( NuclearUnitBlock::set_deep_decrease_costs )

/*--------------------------------------------------------------------------*/

// the three sections of the tail of the Objective, in this order, each of
// them present only if generate_objective() has put it there

NuclearUnitBlock::Index NuclearUnitBlock::mod_cost_pos( void ) const
{
 return( f_mod_cost_in_obj ? 0 : f_obj_ntail );
 }

NuclearUnitBlock::Index NuclearUnitBlock::deep_cost_pos( void ) const
{
 if( ! f_deep_cost_in_obj )
  return( f_obj_ntail );
 return( f_mod_cost_in_obj ? f_time_horizon : 0 );
 }

NuclearUnitBlock::Index NuclearUnitBlock::start_cost_pos( void ) const
{
 if( ! f_start_cost_in_obj )
  return( f_obj_ntail );
 return( ( f_mod_cost_in_obj ? f_time_horizon : 0 ) +
         ( f_deep_cost_in_obj ? f_time_horizon : 0 ) );
 }

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_down_modulation_start_costs( MF_dbl_sp values ,
                                                        Subset && subset ,
                                                        const bool ordered ,
                                                        ModParam issuePMod ,
                                                        ModParam issueAMod )
{
 guts_of_set_rule_costs( values , std::move( subset ) , ordered ,
                         v_down_mod_start_cost , start_cost_pos() ,
                         NuclearUnitBlockMod::eSetModStartCost ,
                         issuePMod , issueAMod ,
                         "NuclearUnitBlock::set_down_modulation_start_costs" );

 }  // end( NuclearUnitBlock::set_down_modulation_start_costs( subset ) )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_down_modulation_start_costs( MF_dbl_sp values ,
                                                        Range rng ,
                                                        ModParam issuePMod ,
                                                        ModParam issueAMod )
{
 guts_of_set_rule_costs( values , rng , v_down_mod_start_cost ,
                         start_cost_pos() ,
                         NuclearUnitBlockMod::eSetModStartCost ,
                         issuePMod , issueAMod ,
                         "NuclearUnitBlock::set_down_modulation_start_costs" );

 }  // end( NuclearUnitBlock::set_down_modulation_start_costs )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::check_rule_costs( MF_dbl_sp values , Index n ,
                                         const std::string & who )
{
 // the costs of the data are nonnegative, as check_data_consistency()
 // requires at load
 auto vit = values.begin();
 for( Index i = 0 ; i < n ; ++i , ++vit )
  if( *vit < 0 )
   throw( std::invalid_argument( who + ": the cost " + std::to_string( i ) +
                                 " of the span is " + std::to_string( *vit ) +
                                 " < 0" ) );

 }  // end( NuclearUnitBlock::check_rule_costs )

/*--------------------------------------------------------------------------*/

bool NuclearUnitBlock::absent_rule_cost( MF_dbl_sp values , Index n ,
                                         Index pos , int type ,
                                         const std::string & who ) const
{
 if( std::none_of( values.begin() , values.begin() + n ,
                   []( double c ) { return( c != 0 ); } ) )
  return( true );
 // before generate_objective() the term enters with the cost, provided
 // that its Variable exist once generated [see generate_objective()]
 const auto & x = ( type == NuclearUnitBlockMod::eSetModCost ) ?
                  v_modulation_down :
                  ( type == NuclearUnitBlockMod::eSetDeepCost ) ? v_deep :
                  v_mod_start_dn;
 if( objective_generated() ? ( pos >= f_obj_ntail ) :
                             ( variables_generated() && x.empty() ) )
  throw( std::logic_error( who + ": the unit has no such cost, which can "
                           "only stay 0" ) );
 return( false );

 }  // end( NuclearUnitBlock::absent_rule_cost )

/*--------------------------------------------------------------------------*/

bool NuclearUnitBlock::guts_of_rule_costs( MF_dbl_sp values ,
                                           const Subset & ts ,
                                           const Range * rng ,
                                           std::vector< double > & cost ,
                                           Index pos , int type ,
                                           ModParam issuePMod ,
                                           ModParam issueAMod ,
                                           const std::string & who ,
                                           bool from_objective )
{
 c_Index sz = ts.size();
 const bool fill = cost.empty();
 if( fill && absent_rule_cost( values , sz , pos , type , who ) )
  return( false );
 // a value of the data is nonnegative, while one folded in from the
 // Objective [see objective_tail_change()] is taken as it is
 if( ! from_objective )
  check_rule_costs( values , sz , who );
 if( ( ! fill ) && identical( cost , ts , values ) )
  return( false );                              // if nothing changes, return

 if( not_dry_run( issuePMod ) ) {
  // change the physical representation
  if( fill )
   cost.assign( f_time_horizon , 0.0 );
  assign( cost , ts , values );
  }

 if( not_dry_run( issueAMod ) && objective_generated() &&
     ( pos < f_obj_ntail ) ) {
  // change the abstract representation, in the form of the caller
  auto * qf = static_cast< DQuadFunction * >( objective.get_function() );
  const Index base = objective_tail_start() + pos;
  DQuadFunction::Vec_FunctionValue tmpv( values.begin() ,
                                         values.begin() + sz );
  if( rng )
   qf->modify_linear_coefficients( std::move( tmpv ) ,
                                   Range( base + rng->first ,
                                          base + rng->second ) ,
                                   un_ModBlock( issueAMod ) );
  else {
   Subset tmps( ts );
   for( auto & t : tmps )
    t += base;
   qf->modify_linear_coefficients( std::move( tmpv ) , std::move( tmps ) ,
                                   true , un_ModBlock( issueAMod ) );
   }
  }

 return( issue_pmod( issuePMod , NuclearUnitBlockMod::changes_of( type ) ) );

 }  // end( NuclearUnitBlock::guts_of_rule_costs )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::guts_of_set_rule_costs( MF_dbl_sp values , Range rng ,
                                               std::vector< double > & cost ,
                                               Index pos , int type ,
                                               ModParam issuePMod ,
                                               ModParam issueAMod ,
                                               const std::string & who ,
                                               bool from_objective )
{
 rng.second = std::min( rng.second , f_time_horizon );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( who + ": the span is shorter than the "
                                "Range" ) );

 Subset ts( rng.second - rng.first );
 std::iota( ts.begin() , ts.end() , rng.first );

 if( guts_of_rule_costs( values , ts , & rng , cost , pos , type , issuePMod ,
                         issueAMod , who , from_objective ) )
  Block::add_Modification( std::make_shared< NuclearUnitBlockRngdMod >(
                            this , type , rng ) ,
                           Observer::par2chnl( issuePMod ) );

 }  // end( NuclearUnitBlock::guts_of_set_rule_costs( range ) )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::guts_of_set_rule_costs( MF_dbl_sp values ,
                                               Subset && subset ,
                                               bool ordered ,
                                               std::vector< double > & cost ,
                                               Index pos , int type ,
                                               ModParam issuePMod ,
                                               ModParam issueAMod ,
                                               const std::string & who ,
                                               bool from_objective )
{
 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( who + ": the span is shorter than the "
                                "Subset" ) );

 std::vector< double > sorted;  // the values in the order of the subset
 if( ! ordered )
  sort_by_index( subset , values , sorted );

 if( subset.back() >= f_time_horizon )
  throw( std::invalid_argument( who + ": invalid index in subset" ) );

 if( guts_of_rule_costs( values , subset , nullptr , cost , pos , type ,
                         issuePMod , issueAMod , who , from_objective ) )
  Block::add_Modification( std::make_shared< NuclearUnitBlockSbstMod >(
                            this , type , std::move( subset ) ) ,
                           Observer::par2chnl( issuePMod ) );

 }  // end( NuclearUnitBlock::guts_of_set_rule_costs( subset ) )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::objective_tail_change( const DQuadFunction * qf ,
                                             Index first , Index last ,
                                             ModParam par )
{
 // the appended coefficients are the costs of the downward modulation
 // steps, of the deep decreases and of the downward modulations, in this
 // order [see generate_objective()]: a
 // change of them is folded into those costs, so that the physical
 // representation follows the abstract one and the Solver that reads the
 // former, i.e., the DP one, hears of it
 const Index base = objective_tail_start();

 // a quadratic coefficient has been refused before anything changed [see
 // ThermalUnitBlock::handle_objective_change()]

 // a negative coefficient is folded in as it is: the Objective of a unit
 // inside a decomposition gets the prices of the linking rows, and the
 // dynamic programs pay it at the moves [see check_rule_costs()]

 auto section = [ & ]( Index pos , std::vector< double > & cost , int type ,
                       const char * who ) {
  const Index l = std::max( first , pos );
  const Index r = std::min( last , pos + f_time_horizon );
  if( l >= r )
   return;

  std::vector< double > nv( r - l );
  for( Index i = l ; i < r ; ++i )
   nv[ i - l ] = qf->get_linear_coefficient( base + i );

  // the abstract representation has been changed already, the physical one
  // has not
  guts_of_set_rule_costs( MF_dbl_sp( nv ) , Range( l - pos , r - pos ) ,
                          cost , pos , type , par , eDryRun , who , true );
  };

 // the three sections [see start_cost_pos()]
 if( mod_cost_pos() < f_obj_ntail )
  section( mod_cost_pos() , v_down_modulation_cost ,
           NuclearUnitBlockMod::eSetModCost ,
           "NuclearUnitBlock::set_down_modulation_costs" );
 if( deep_cost_pos() < f_obj_ntail )
  section( deep_cost_pos() , v_deep_cost , NuclearUnitBlockMod::eSetDeepCost ,
           "NuclearUnitBlock::set_deep_decrease_costs" );
 if( start_cost_pos() < f_obj_ntail )
  section( start_cost_pos() , v_down_mod_start_cost ,
           NuclearUnitBlockMod::eSetModStartCost ,
           "NuclearUnitBlock::set_down_modulation_start_costs" );

 }  // end( NuclearUnitBlock::objective_tail_change )

/*--------------------------------------------------------------------------*/
/*--------------------- Methods for handling Solution ----------------------*/
/*--------------------------------------------------------------------------*/

Solution * NuclearUnitBlock::get_Solution( Configuration * csolc ,
					  bool emptys )
{
 Index wsol = 15;
 if( ( ! csolc ) && f_BlockConfig )
  csolc = f_BlockConfig->f_solution_Configuration;

 if( auto config = dynamic_cast< SimpleConfiguration< int > * >( csolc ) )
  wsol = config->f_value;

 // call the method of the base class
 auto sol = static_cast< NuclearUnitBlockSolution * >(
			      ThermalUnitBlock::get_Solution( csolc , true ) );

 // the modulation goes with the commitment: it is the same kind of
 // information, and there is no point in saving one without the other
 if( ( wsol & 2 ) && get_modulation() )
  sol->v_modulation.resize( get_time_horizon() );
 if( ( wsol & 2 ) && get_modulation_down() )
  sol->v_modulation_down.resize( get_time_horizon() );

 // the deep decreases are not implied by ( p , u , m , m^- ): the rows only
 // force them where the output really falls, so a Solver may leave one at 1
 // where it is not needed, and a Solution has to say which
 if( ( wsol & 2 ) && get_deep_decrease() ) {
  sol->v_deep.resize( get_time_horizon() );
  if( get_deep_drop() ) {
   sol->v_deep_drop.resize( get_time_horizon() );
   sol->v_deep_low.resize( get_time_horizon() );
   }
  }

 // and so are the other Variable of the rules, which are derived from the
 // indicators only for one schedule [see NuclearUnitBlockSolution::read()]
 if( wsol & 2 ) {
  Index n = 0;
  for_each_rule_variable( [ & ]( const ColVariable & ) { ++n; } );
  sol->v_rules.resize( n );
  }

 if( ! emptys )
  sol->read( this );

 return( sol );

 }  // end( NuclearUnitBlock::get_Solution )

/*--------------------------------------------------------------------------*/

UnitBlockSolution * NuclearUnitBlock::new_Solution( void ) const {
 return( new NuclearUnitBlockSolution() );
 }

/*--------------------------------------------------------------------------*/
/*-------- METHODS FOR LOADING, PRINTING & SAVING THE NuclearUnitBlock -----*/
/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::serialize( netCDF::NcGroup & group ) const
{
 ThermalUnitBlock::serialize( group );

 // serialize scalar variables.
 ::serialize( group , "ModulationTime" , netCDF::NcUint() ,
        f_modulation_interval );
 ::serialize( group , "InitModulation" , netCDF::NcUint() ,
        f_initial_modulation );

 // serialize one-dimensional variables.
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
  else
   if( data.size() == NumberIntervals.getSize() )
    dimension = NumberIntervals;
   else
    if( data.size() != 1 ) {
     throw( std::logic_error(
    "NuclearUnitBlock::serialize: invalid dimension for variable " +
          var_name ) );
  }

  ::serialize( group , var_name , ncType , dimension , data ,
               allow_scalar_var );
  };

 serialize( "ModulationDeltaRampUp" , v_modulation_ramp_up );
 serialize( "ModulationDeltaRampDown" , v_modulation_ramp_down );

 // the operating rules, only when they are not the defaults
 if( f_max_modulation_length != 1 )
  ::serialize( group , "MaxModulationLength" , netCDF::NcUint() ,
               int( f_max_modulation_length ) );
 if( f_stability_after_start )
  ::serialize( group , "StabilityAfterStartUp" , netCDF::NcUint() ,
               int( f_stability_after_start ) );
 if( ! v_power_bands.empty() ) {
  auto dim = group.addDim( "NumberPowerBands" , 2 );
  group.addVar( "PowerBands" , netCDF::NcDouble() , dim ).putVar(
                                        { 0 } , { 2 } , v_power_bands.data() );
  }

 if( f_modulations_per_day >= 0 )
  ::serialize( group , "ModulationsPerDay" , netCDF::NcUint() ,
               f_modulations_per_day );
 if( f_start_ups_per_day >= 0 )
  ::serialize( group , "StartUpsPerDay" , netCDF::NcUint() ,
               f_start_ups_per_day );
 if( f_deep_decreases_per_day >= 0 )
  ::serialize( group , "DeepDecreasesPerDay" , netCDF::NcUint() ,
               f_deep_decreases_per_day );
 if( f_day_length )
  ::serialize( group , "DayLength" , netCDF::NcUint() ,
               int( f_day_length ) );
 if( f_start_ups_per_week >= 0 )
  ::serialize( group , "StartUpsPerWeek" , netCDF::NcUint() ,
               f_start_ups_per_week );
 if( f_week_length )
  ::serialize( group , "WeekLength" , netCDF::NcUint() ,
               int( f_week_length ) );
 serialize( "DownModulationCost" , v_down_modulation_cost );
 serialize( "DownModulationStartCost" , v_down_mod_start_cost );
 serialize( "DeepDecreaseThreshold" , v_deep_threshold );
 serialize( "DeepDecreaseGradient" , v_deep_gradient );
 serialize( "DeepDecreaseCost" , v_deep_cost );
 if( f_deep_decrease_count && has_deep_decrease() )
  ::serialize( group , "DeepDecreaseCount" , netCDF::NcUint() ,
               f_deep_decrease_count );

 }  // end( NuclearUnitBlock::serialize )

/*--------------------------------------------------------------------------*/
/*------------------------ METHODS FOR CHANGING DATA -----------------------*/
/*--------------------------------------------------------------------------*/

bool NuclearUnitBlock::guts_of_set_modulation_ramp( MF_dbl_sp values ,
                                                  const Subset & ts ,
                                                  bool up ,
                                                  const std::string & fn ,
                                                  ModParam issuePMod ,
                                                  ModParam issueAMod )
{
 auto & ramp = up ? v_modulation_ramp_up : v_modulation_ramp_down;

 if( identical( ramp , ts , values ) )  // no changes
  return( false );

 // the new data are checked before anything changes
 check_modulation_ramps( fn , up ? "up" : "down" , ts , values ,
                         up ? v_DeltaRampUp : v_DeltaRampDown );

 if( ! not_dry_run( issuePMod ) )
  return( false );

 // change the physical representation, and then the abstract one: every
 // row is written anew and those that differ change [see update_rows()];
 // if it cannot be, the data are restored, so that the two do not disagree
 const auto old = ramp;
 assign( ramp , ts , values );
 if( not_dry_run( issueAMod ) && constraints_generated() )
  try {
   update_rows( un_ModBlock( issueAMod ) );
   }
  catch( ... ) {
   ramp = old;
   throw;
   }

 return( issue_pmod( issuePMod , NuclearUnitBlockMod::changes_of(
                     up ? NuclearUnitBlockMod::eSetModDP
                        : NuclearUnitBlockMod::eSetModDM ) ) );

 }  // end( NuclearUnitBlock::guts_of_set_modulation_ramp )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_modulation_ramp( MF_dbl_sp values ,
                                            Subset && subset , bool ordered ,
                                            bool up , ModParam issuePMod ,
                                            ModParam issueAMod )
{
 const std::string fn = std::string( "NuclearUnitBlock::set_modulation_ramp_"
                                   ) + ( up ? "up" : "down" );

 if( subset.empty() )
  return;

 if( values.size() < subset.size() )
  throw( std::invalid_argument( fn + ": the span is shorter than the "
                                "Subset" ) );

 std::vector< double > sorted;  // the values in the order of the subset
 if( ! ordered )
  sort_by_index( subset , values , sorted );

 if( subset.back() >= f_time_horizon )
  throw( std::invalid_argument( fn + ": invalid index in subset" ) );

 if( guts_of_set_modulation_ramp( values , subset , up , fn , issuePMod ,
                                  issueAMod ) )
  Block::add_Modification( std::make_shared< NuclearUnitBlockSbstMod >( this ,
                            up ? NuclearUnitBlockMod::eSetModDP
                               : NuclearUnitBlockMod::eSetModDM ,
                            std::move( subset ) ) ,
                           Observer::par2chnl( issuePMod ) );

 }  // end( NuclearUnitBlock::set_modulation_ramp( subset ) )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::set_modulation_ramp( MF_dbl_sp values , Range rng ,
                                            bool up , ModParam issuePMod ,
                                            ModParam issueAMod )
{
 const std::string fn = std::string( "NuclearUnitBlock::set_modulation_ramp_"
                                   ) + ( up ? "up" : "down" );

 rng.second = std::min( rng.second , f_time_horizon );
 if( rng.second <= rng.first )
  return;

 if( values.size() < rng.second - rng.first )
  throw( std::invalid_argument( fn + ": the span is shorter than the "
                                "Range" ) );

 Subset ts( rng.second - rng.first );
 std::iota( ts.begin() , ts.end() , rng.first );

 if( guts_of_set_modulation_ramp( values , ts , up , fn , issuePMod ,
                                  issueAMod ) )
  Block::add_Modification( std::make_shared< NuclearUnitBlockRngdMod >( this ,
                            up ? NuclearUnitBlockMod::eSetModDP
                               : NuclearUnitBlockMod::eSetModDM , rng ) ,
                           Observer::par2chnl( issuePMod ) );

 }  // end( NuclearUnitBlock::set_modulation_ramp( range ) )

/*--------------------------------------------------------------------------*/

bool NuclearUnitBlock::map_forward_physical_Modification( UnitBlock * R3B ,
                                                          c_p_Mod mod ,
                                                          ModParam issuePMod ,
                                                          ModParam issueAMod )
{
 const auto tmod = dynamic_cast< const NuclearUnitBlockMod * >( mod );
 if( ( ! tmod ) || ( tmod->type() < NuclearUnitBlockMod::eTUBModLastParam ) )
  return( ThermalUnitBlock::map_forward_physical_Modification( R3B , mod ,
                                                               issuePMod ,
                                                               issueAMod ) );

 const auto copy = static_cast< NuclearUnitBlock * >( R3B );

 using SetR = void ( NuclearUnitBlock::* )( MF_dbl_sp , Range , ModParam ,
                                            ModParam );
 using SetS = void ( NuclearUnitBlock::* )( MF_dbl_sp , Subset && , bool ,
                                            ModParam , ModParam );

 // the vector of data, one per instant, that the setters set_r and set_s
 // change
 const auto data = [ & ]( const std::vector< double > & v , SetR set_r ,
                          SetS set_s ) {
  return( copy_R3_data< NuclearUnitBlockRngdMod , NuclearUnitBlockSbstMod >(
           mod , v , f_time_horizon , 0 ,
           [ & ]( MF_dbl_sp values , Range rng ) {
            ( copy->*set_r )( values , rng , issuePMod , issueAMod );
            } ,
           [ & ]( MF_dbl_sp values , Subset && subset ) {
            ( copy->*set_s )( values , std::move( subset ) , false ,
                              issuePMod , issueAMod );
            } ) );
  };

 switch( tmod->type() ) {
  case( NuclearUnitBlockMod::eSetModDP ):
   return( data( v_modulation_ramp_up ,
                 & NuclearUnitBlock::set_modulation_ramp_up ,
                 & NuclearUnitBlock::set_modulation_ramp_up ) );
  case( NuclearUnitBlockMod::eSetModDM ):
   return( data( v_modulation_ramp_down ,
                 & NuclearUnitBlock::set_modulation_ramp_down ,
                 & NuclearUnitBlock::set_modulation_ramp_down ) );
  case( NuclearUnitBlockMod::eSetModCost ):
   return( data( v_down_modulation_cost ,
                 & NuclearUnitBlock::set_down_modulation_costs ,
                 & NuclearUnitBlock::set_down_modulation_costs ) );
  case( NuclearUnitBlockMod::eSetDeepCost ):
   return( data( v_deep_cost , & NuclearUnitBlock::set_deep_decrease_costs ,
                 & NuclearUnitBlock::set_deep_decrease_costs ) );
  case( NuclearUnitBlockMod::eSetModStartCost ):
   return( data( v_down_mod_start_cost ,
                 & NuclearUnitBlock::set_down_modulation_start_costs ,
                 & NuclearUnitBlock::set_down_modulation_start_costs ) );
  default:
   return( ThermalUnitBlock::map_forward_physical_Modification( R3B , mod ,
                                                                issuePMod ,
                                                                issueAMod ) );
  }
 }  // end( NuclearUnitBlock::map_forward_physical_Modification )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlock::update_initial_power_in_cnstrs( ModParam issueAMod )
{
 // the rows of the band at 0 are built for the band of the initial power,
 // the row of BandKeep[ 0 ] of that band having RHS 1: a move to another
 // band changes which rows exist, hence it cannot be done here (this is
 // checked first, so that nothing is changed if it throws)
 if( has_power_bands() && ( ! BandKeep.empty() ) &&
     ( ! BandKeep[ 0 ].empty() ) ) {
  const Index b0 = initial_band();
  if( BandKeep[ 0 ][ 2 * b0 ].get_rhs() != 1 )
   throw( std::logic_error( "NuclearUnitBlock::update_initial_power_in_cnstrs:"
                            " the initial power cannot move to another band "
                            "after the Constraint are generated" ) );
  }

 // the method of the base class writes all the rows anew, those of the
 // NuclearUnitBlock included [see build_rows()]: the rows that contain
 // p_{-1} (the modulation ramps, the full ramps and the deep drop at 0)
 // follow the new value
 ThermalUnitBlock::update_initial_power_in_cnstrs( issueAMod );

 }  // end( NuclearUnitBlock::update_initial_power_in_constraints )

/*--------------------------------------------------------------------------*/
/*------------------ METHODS OF NuclearUnitBlockSolution -------------------*/
/*--------------------------------------------------------------------------*/

void NuclearUnitBlockSolution::deserialize( const netCDF::NcGroup & group )
{
 // call the method of the base class
 ThermalUnitBlockSolution::deserialize( group );

 // deserialize the modulation - - - - - - - - - - - - - - - - - - - - - - -
 auto ncVar = group.getVar( "Modulation" );
 if( ncVar.isNull() )
  v_modulation.clear();
 else {
  v_modulation.resize( f_time_horizon );
  ncVar.getVar( { 0 } , { f_time_horizon } , v_modulation.data() );
  }

 ncVar = group.getVar( "ModulationDown" );
 if( ncVar.isNull() )
  v_modulation_down.clear();
 else {
  v_modulation_down.resize( f_time_horizon );
  ncVar.getVar( { 0 } , { f_time_horizon } , v_modulation_down.data() );
  }

 auto ds = [ & ]( const std::string & nm , std::vector< double > & v ) {
  auto nv = group.getVar( nm );
  if( nv.isNull() )
   v.clear();
  else {
   v.resize( f_time_horizon );
   nv.getVar( { 0 } , { f_time_horizon } , v.data() );
   }
  };
 ds( "DeepDecrease" , v_deep );
 ds( "DeepDrop" , v_deep_drop );
 ds( "DeepLow" , v_deep_low );

 }  // end( NuclearUnitBlockSolution::deserialize )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlockSolution::read( const Block * block )
{
 auto NUB = dynamic_cast< const NuclearUnitBlock * >( block );
 if( ! NUB )
  throw( std::invalid_argument( "NuclearUnitBlockSolution::read: block "
				"is not a NuclearUnitBlock" ) );

 // call the method of the base class
 ThermalUnitBlockSolution::read( NUB );

 // read the modulation- - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_modulation.empty() )
  if( auto mi = NUB->get_const_modulation() )
   for( Index t = 0 ; t < f_time_horizon ; ++t )
    v_modulation[ t ] = mi[ t ].get_value();

 if( ! v_modulation_down.empty() )
  if( auto mi = NUB->get_const_modulation_down() )
   for( Index t = 0 ; t < f_time_horizon ; ++t )
    v_modulation_down[ t ] = mi[ t ].get_value();

 // the deep decreases
 auto rd = [ & ]( std::vector< double > & v , const ColVariable * x ) {
  if( v.empty() || ( ! x ) )
   return;
  for( Index t = 0 ; t < f_time_horizon ; ++t )
   v[ t ] = x[ t ].get_value();
  };
 rd( v_deep , NUB->get_const_deep_decrease() );
 rd( v_deep_drop , NUB->get_const_deep_drop() );
 rd( v_deep_low , NUB->get_const_deep_low() );

 // the other Variable of the rules
 if( ! v_rules.empty() ) {
  Index i = 0;
  NUB->for_each_rule_variable( [ & ]( const ColVariable & x ) {
   if( i < v_rules.size() )
    v_rules[ i++ ] = x.get_value();
   } );
  if( i != v_rules.size() )
   v_rules.clear();
  }

 }  // end( NuclearUnitBlockSolution::read )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlockSolution::write( Block * block )
{
 auto NUB = dynamic_cast< NuclearUnitBlock * >( block );
 if( ! NUB )
  throw( std::invalid_argument( "NuclearUnitBlockSolution::write: block "
				"is not a NuclearUnitBlock" ) );

 // call the method of the base class
 ThermalUnitBlockSolution::write( NUB );

 // write the modulation and the deep decreases- - - - - - - - - - - - - - -
 if( ! v_modulation.empty() )
  if( auto mi = NUB->get_modulation() )
   for( Index t = 0 ; t < f_time_horizon ; ++t )
    ( mi++ )->set_value( v_modulation[ t ] );

 if( ! v_modulation_down.empty() )
  if( auto mi = NUB->get_modulation_down() )
   for( Index t = 0 ; t < f_time_horizon ; ++t )
    ( mi++ )->set_value( v_modulation_down[ t ] );

 auto wr = [ & ]( const std::vector< double > & v , ColVariable * x ) {
  if( v.empty() || ( ! x ) )
   return;
  for( Index t = 0 ; t < f_time_horizon ; ++t )
   ( x++ )->set_value( v[ t ] );
  };
 wr( v_deep , NUB->get_deep_decrease() );

 // the Variable that follow from what has just been written, which the
 // base class could not know when it derived the thermal auxiliaries, and
 // then again the indicators of the base class, which this derives anew
 NUB->set_solution();
 write_indicators( NUB );

 // the two indicators of the deep decreases, if saved, are the ones to use:
 // the rows only force them where their condition holds, hence a Solver may
 // have left one at 1 where deriving it gives 0
 wr( v_deep_drop , NUB->get_deep_drop() );
 wr( v_deep_low , NUB->get_deep_low() );

 // and so are the other Variable of the rules, if saved for this Block
 if( ! v_rules.empty() ) {
  Index n = 0;
  NUB->for_each_rule_variable( [ & ]( const ColVariable & ) { ++n; } );
  if( n == v_rules.size() ) {
   Index i = 0;
   NUB->for_each_rule_variable( [ & ]( ColVariable & x ) {
    x.set_value( v_rules[ i++ ] );
    } );
   }
  }

 }  // end( NuclearUnitBlockSolution::write )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlockSolution::serialize( netCDF::NcGroup & group ) const
{
 // call the method of the base class
 ThermalUnitBlockSolution::serialize( group );

 // serialize the modulation - - - - - - - - - - - - - - - - - - - - - - - -
 if( ! v_modulation.empty() )
  group.addVar( "Modulation" , netCDF::NcDouble() ,
		group.getDim( "TimeHorizon" ) ).putVar(
		     { 0 } , { f_time_horizon } , v_modulation.data() );

 if( ! v_modulation_down.empty() )
  group.addVar( "ModulationDown" , netCDF::NcDouble() ,
		group.getDim( "TimeHorizon" ) ).putVar(
		     { 0 } , { f_time_horizon } , v_modulation_down.data() );

 auto sv = [ & ]( const std::string & nm , const std::vector< double > & v ) {
  if( ! v.empty() )
   group.addVar( nm , netCDF::NcDouble() , group.getDim( "TimeHorizon" )
                 ).putVar( { 0 } , { f_time_horizon } , v.data() );
  };
 sv( "DeepDecrease" , v_deep );
 sv( "DeepDrop" , v_deep_drop );
 sv( "DeepLow" , v_deep_low );

 }  // end( NuclearUnitBlockSolution::serialize )

/*--------------------------------------------------------------------------*/

NuclearUnitBlockSolution * NuclearUnitBlockSolution::scale( double factor )
 const
{
 auto sol = clone();

 if( factor == 1 )
  return( sol );

 guts_of_scale( sol , factor );
 sol->guts_of_thermal_scale( factor );

 // every indicator scales like the rest of the Solution: the Objective pays
 // the downward steps and the deep decreases through their own Variable, so
 // that, as with the start-up ones of the base class, a convex combination
 // has to carry the average of the indicators and not those of one of its
 // constituents [see ThermalUnitBlockSolution::get_start_up()]
 for( auto * v : { & sol->v_modulation , & sol->v_modulation_down ,
                   & sol->v_deep , & sol->v_deep_drop , & sol->v_deep_low ,
                   & sol->v_rules } )
  for( auto & x : *v )
   x *= factor;

 return( sol );

 }  // end( NuclearUnitBlockSolution::scale )

/*--------------------------------------------------------------------------*/

void NuclearUnitBlockSolution::sum( const Solution * solution ,
				    double multiplier )
{
 // call the method of the base class
 ThermalUnitBlockSolution::sum( solution , multiplier );

 auto NUBS = dynamic_cast< const NuclearUnitBlockSolution * >( solution );
 if( ! NUBS )
  throw( std::invalid_argument( "NuclearUnitBlockSolution::sum: solution "
                                "not a NuclearUnitBlockSolution" ) );

 // the indicators of the rules are summed as those of the base class [see
 // scale()]: a Solution that does not carry one of them is summed with one
 // that does only if the two agree on which it has
 auto add = [ & ]( std::vector< double > & v ,
                   const std::vector< double > & w , const char * what ) {
  if( v.size() != w.size() )
   throw( std::invalid_argument( std::string(
    "NuclearUnitBlockSolution::sum: inconsistent " ) + what + ", " +
    std::to_string( v.size() ) + " against " + std::to_string( w.size() ) ) );
  for( Index i = 0 ; i < v.size() ; ++i )
   v[ i ] += w[ i ] * multiplier;
  };
 add( v_modulation , NUBS->v_modulation , "modulation indicators" );
 add( v_modulation_down , NUBS->v_modulation_down ,
      "downward modulation indicators" );
 add( v_deep , NUBS->v_deep , "deep-decrease indicators" );
 add( v_deep_drop , NUBS->v_deep_drop , "deep-decrease drop indicators" );
 add( v_deep_low , NUBS->v_deep_low , "deep-decrease low indicators" );

 // the other Variable of the rules of a Solution that has none are derived
 // when it is written back, and so are those of the sum
 if( v_rules.size() != NUBS->v_rules.size() )
  v_rules.clear();
 for( Index i = 0 ; i < v_rules.size() ; ++i )
  v_rules[ i ] += NUBS->v_rules[ i ] * multiplier;

 }  // end( NuclearUnitBlockSolution::sum )

/*--------------------------------------------------------------------------*/

NuclearUnitBlockSolution * NuclearUnitBlockSolution::clone( bool empty ) const
{
 auto sol = new NuclearUnitBlockSolution();

 if( ! empty ) {
  guts_of_clone( sol );
  // what the base class has on top of UnitBlockSolution, which its own
  // clone() copies and guts_of_clone() does not: without it a scale(),
  // which is a clone(), would return a Solution of a different shape, and
  // the convex combinations of a Lagrangian approach would refuse to sum it
  guts_of_thermal_clone( sol );
  sol->v_modulation = v_modulation;
  sol->v_modulation_down = v_modulation_down;
  sol->v_deep = v_deep;
  sol->v_deep_drop = v_deep_drop;
  sol->v_deep_low = v_deep_low;
  sol->v_rules = v_rules;
  }

 return( sol );

 }  // end( NuclearUnitBlockSolution::clone )

/*--------------------------------------------------------------------------*/
/*------------------- End File NuclearUnitBlock.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
