/*--------------------------------------------------------------------------*/
/*----------------------- File NuclearUnitRules.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the NuclearUnitRules class template, and its explicit
 * instantiations for the two dynamic programming Solvers of a thermal unit,
 * ThermalUnitDPSolver and ThermalUnitExtDPSolver. See the header for the
 * model and the labels.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "NuclearUnitRules.h"

#include <algorithm>

#include <cmath>

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------ DERIVED METHODS OF BASE -------------------------*/
/*--------------------------------------------------------------------------*/

template< class Algo >
void NuclearUnitRules< Algo >::load_extra_parameters( void )
{
 auto b = static_cast< NuclearUnitBlock * >( f_Block );

 // the data of the operating rules, those the formulations on the label
 // graph read too [see NuclearUnitBlock::rules_of()]; the fixings of the
 // rules are kept, being read by load_extra_fixings()
 NuclearRules r = b->rules_of();
 r.fix_mod.swap( f_rules.fix_mod );
 r.fix_down.swap( f_rules.fix_down );
 r.fix_deep.swap( f_rules.fix_deep );
 f_rules = std::move( r );
 f_rules.inf = TUEDPINF;

 // whether L^M can bind, and hence the sizes of the labels, have been
 // computed by rules_of() on the operational bounds and the ramps of the
 // unit, which are those of the dynamic program

 }  // end( NuclearUnitRules::load_extra_parameters )

/*--------------------------------------------------------------------------*/

template< class Algo >
bool NuclearUnitRules< Algo >::guts_of_process_modifications( const p_Mod mod )
{
 // the minimum up and down times space the start-ups, which canon() uses
 // to tell when the counters of the start-ups can no longer bind; the
 // initial output, which the initial state says whether there is (which
 // only changes if the formulation is not generated [see
 // ThermalUnitBlock::set_init_updown_time()]), decides whether L^M may bind
 // [see NuclearRules::len_binds()], hence the moves and the size of the
 // labels: if this changes everything is reloaded; the base processes the
 // rest of the change
 if( auto tmod = memo_cast< ThermalUnitBlockMod * >( mod ) )
  if( ( tmod->type() == ThermalUnitBlockMod::eSetInitUD ) ||
      ( tmod->type() == ThermalUnitBlockMod::eSetInitP ) ) {
   auto b = static_cast< NuclearUnitBlock * >( f_Block );
   f_rules.min_up = b->get_min_up_time();
   f_rules.min_down = b->get_min_down_time();
   // the bounds of rules_of(), read in place: L^M binds or not with the
   // initial output, which only changes f_max_mod_length with it
   struct Op {
    const NuclearUnitBlock * b;
    bool mx;
    double operator[]( Index t ) const {
     return( mx ? b->get_operational_max_power( t )
                : b->get_operational_min_power( t ) );
     }
    };
   const double p0 = ( b->get_init_up_down_time() > 0 ) ?
                     b->get_initial_power() : -1;
   if( f_rules.len_binds_for( p0 , Op{ b , false } , Op{ b , true } ,
                              b->get_delta_ramp_up() ,
                              b->get_delta_ramp_down() ) !=
       f_rules.len_binds() )
    return( true );
   f_rules.init_output = p0;
   }

 if( auto tmod = memo_cast< NuclearUnitBlockMod * >( mod ) ) {
  // the modulation ramps only change the windows of the stable moves and
  // whether one may be a deep decrease, hence the canonical form of the
  // labels [see NuclearRules::set_mod_ramps()], not their dominations: both
  // solvers run again from scratch, the schedule of the previous run being
  // no incumbent any more
  auto b = static_cast< NuclearUnitBlock * >( f_Block );
  if( ( tmod->type() == NuclearUnitBlockMod::eSetModDP ) ||
      ( tmod->type() == NuclearUnitBlockMod::eSetModDM ) ) {
   f_rules.set_mod_ramps( b->get_modulation_ramp_up() ,
                          b->get_modulation_ramp_down() );
   this->invalidate( Algo::eHistory );
   return( false );
   }
  // the costs of the downward steps, of the deep decreases and of the
  // downward modulations are costs of the moves, as those of the power are
  // costs of the instants; one of the downward steps or of the downward
  // modulations that the unit did not have, given through the Objective
  // [see NuclearUnitBlock::generate_objective()], makes the direction of
  // the modulations matter [see NuclearUnitBlock::has_modulation_direction()]
  // and, the latter, changes how the labels dominate each other [see
  // NuclearRules::label_dominance()]: everything is reloaded
  if( tmod->type() == NuclearUnitBlockMod::eSetModCost ) {
   const bool was = f_rules.down_cost.empty();
   f_rules.down_cost = b->get_down_modulation_cost();
   if( was != f_rules.down_cost.empty() )
    return( true );
   this->invalidate( Algo::eCosts );
   return( false );
   }
  if( tmod->type() == NuclearUnitBlockMod::eSetDeepCost ) {
   f_rules.deep_cost = b->get_deep_decrease_cost();
   // a cost of a deep decrease that becomes negative (or the last negative
   // one that does not stay so) changes how the labels dominate each other
   // [see NuclearRules::label_dominance()], whose answers the solvers keep:
   // everything is reloaded
   if( f_rules.update_deep_cost_sign() )
    return( true );
   this->invalidate( Algo::eCosts );
   return( false );
   }
  if( tmod->type() == NuclearUnitBlockMod::eSetModStartCost ) {
   const bool was = f_rules.down_start_cost.empty();
   f_rules.down_start_cost = b->get_down_modulation_start_cost();
   if( was != f_rules.down_start_cost.empty() )
    return( true );
   this->invalidate( Algo::eCosts );
   return( false );
   }
  }

 return( Algo::guts_of_process_modifications( mod ) );

 }  // end( NuclearUnitRules::guts_of_process_modifications )

/*--------------------------------------------------------------------------*/

template< class Algo >
void NuclearUnitRules< Algo >::load_extra_fixings( void )
{
 auto b = static_cast< NuclearUnitBlock * >( f_Block );

 // the fixed Variable of the rules: -1 where free, the fixed value where
 // fixed. The structural fixings to 0 of the initial conditions (the
 // instants in which the unit is still locked out, and those before the
 // first free commitment of a unit initially off) are read like any other,
 // the label forbidding those moves anyway
 auto scan = [ & ]( const ColVariable * v , std::vector< signed char > & f ) {
  f.clear();
  if( ! v )
   return;
  for( Index t = 0 ; t < time_horizon ; ++t )
   if( v[ t ].is_fixed() ) {
    const double val = v[ t ].get_value();
    const double eps = Algo::FixEps;
    if( ( val < - eps ) || ( val > 1 + eps ) ||
        ( ( val > eps ) && ( val < 1 - eps ) ) )
     throw( std::logic_error( this->classname() + "::load_extra_fixings: the "
      "fixed value of a Variable of the operating rules is not 0 or 1" ) );
    if( f.empty() )
     f.assign( time_horizon , -1 );
    f[ t ] = ( val > 0.5 ) ? 1 : 0;
    }
  };
 scan( b->get_const_modulation() , f_rules.fix_mod );
 scan( b->get_const_modulation_down() , f_rules.fix_down );
 scan( b->get_const_deep_decrease() , f_rules.fix_deep );

 // the other Variable of the rules the labels do not read, hence their
 // fixings cannot be honored, save the structural ones at 0 of the first
 // instant of a unit initially off [see generate_abstract_variables()]
 auto refuse = [ & ]( const ColVariable * v , Index n , const char * name ) {
  this->refuse_fixed( v , n , "load_extra_fixings" , name ,
                      [ & ]( Index t , double val ) {
                       return( ( t == 0 ) && ( init_up_down_time <= 0 ) &&
                               ( std::abs( val ) <= Algo::FixEps ) ); } );
  };
 refuse( b->get_const_deep_drop() , time_horizon , "deep drop" );
 refuse( b->get_const_deep_low() , time_horizon , "deep low" );
 refuse( b->get_const_modulation_start() , time_horizon ,
 	 "modulation start" );
 refuse( b->get_const_modulation_end() , time_horizon , "modulation end" );
 refuse( b->get_const_band() , 3 * time_horizon , "band" );

 // a modulation, a downward step or a deep decrease fixed to 1 needs the
 // unit on at that instant, since m_t <= u_t, d_t <= m_t and (70) or (43):
 // it is a fixing ON of the commitment [see forced_on(), and start_label()
 // for the start-up, which cannot happen at that instant either]
 f_last_forced = -1;
 for( Index t = 0 ; t < time_horizon ; ++t )
  if( f_rules.on_forced( t ) )
   f_last_forced = int( t );

 }  // end( NuclearUnitRules::load_extra_fixings )

/*--------------------------------------------------------------------------*/

template< class Algo >
bool NuclearUnitRules< Algo >::reads_group( const std::string & name ) const
{
 static const std::vector< std::string > read = {
  "m_thermal" , "m_down_nuclear" , "m_start_nuclear" , "band_nuclear" ,
  "m_end_nuclear" , "deep_nuclear" , "deep_drop_nuclear" ,
  "deep_low_nuclear" };

 return( Algo::reads_group( name ) ||
         ( std::find( read.begin() , read.end() , name ) != read.end() ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ THE LABELS OF THE STATES ------------------------*/
/*--------------------------------------------------------------------------*/

// A stable unit can keep its output by the stable move, whose window
// contains 0 and whose range is the band of the label, unless a modulation
// is imposed later by a fixed Variable of the rules.

template< class Algo >
bool NuclearUnitRules< Algo >::can_hold( Index t , Index lab ) const
{
 if( f_last_forced > int( t ) )
  return( false );
 return( f_rules.on_label( lab ).mode == 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- WRITING THE SOLUTION --------------------------*/
/*--------------------------------------------------------------------------*/

// m_t = 1 exactly at the on instants reached by a modulation step, the move
// whose tag has the bit NuclearRules::TagStep [see NuclearRules::on_moves()],
// and so for d_t and delta_t with TagDown and TagDeep

template< class Algo >
double NuclearUnitRules< Algo >::rule_bit( Index i , int bit ) const
{
 const bool built = ( ! has_design ) || design_on;
 return( ( built && U[ i ] && NuclearRules::has_tag( U_move[ i ] , bit ) )
         ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
Solution * NuclearUnitRules< Algo >::get_Solution( Configuration * solc )
{
 // the Variable of the rules that the Block derives from the schedule are
 // those of the Block's own Solution [see NuclearUnitBlock::get_Solution()]
 return( Solver::get_Solution( solc ) );

 }  // end( NuclearUnitRules::get_Solution )

/*--------------------------------------------------------------------------*/

template< class Algo >
void NuclearUnitRules< Algo >::get_var_solution( Configuration * solc )
{
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error(
   this->classname() + "::get_var_solution: unable to lock the Block." ) );

 // the lock is released however the method ends, a throw included
 typename Algo::WriteUnlock unlock{ owned ? nullptr : f_Block , f_id };

 auto b = static_cast< NuclearUnitBlock * >( f_Block );

 const auto write = [ & ]( ColVariable * v , int bit ) {
  for( Index i = 0 ; v && ( i < time_horizon ) ; ++i )
   ( v++ )->set_value( rule_bit( i , bit ) );
  };
 write( b->get_modulation() , NuclearRules::TagStep );
 write( b->get_modulation_down() , NuclearRules::TagDown );
 // the deep decreases; the Variable that follow from the schedule are
 // derived by NuclearUnitBlock::set_solution(), which
 // Algo::get_var_solution() calls
 write( b->get_deep_decrease() , NuclearRules::TagDeep );

 // all the rest, the Block being already locked by this Solver
 Algo::get_var_solution( solc );

 }  // end( NuclearUnitRules::get_var_solution )

/*--------------------------------------------------------------------------*/
/*------------------------ EXPLICIT INSTANTIATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

template class SMSpp_di_unipi_it::NuclearUnitRules< ThermalUnitDPSolver >;
template class SMSpp_di_unipi_it::NuclearUnitRules< ThermalUnitExtDPSolver >;

/*--------------------------------------------------------------------------*/
/*--------------------- End File NuclearUnitRules.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
