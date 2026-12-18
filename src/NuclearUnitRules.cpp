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
void NuclearUnitRules< Algo >::load_parameters( void )
{
 // load all the base (thermal + reserve + reactive + design) parameters
 // first; this also resets the pipeline state (stage = start, P/U cleared)
 Algo::load_parameters();

 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) )
  throw( std::runtime_error(
   this->classname() + "::load_parameters: unable to lock the Block." ) );
 // the read lock is released however the method ends, a throw included
 typename Algo::ReadUnlock unlock{ owned ? nullptr : f_Block };

 auto b = static_cast< NuclearUnitBlock * >( f_Block );

 // the data of the operating rules, those the formulations on the label
 // graph read too [see NuclearUnitBlock::rules_of()]; the fixings of the
 // rules are kept, being read by load_fixings()
 NuclearRules r = b->rules_of();
 r.fix_mod.swap( f_rules.fix_mod );
 r.fix_down.swap( f_rules.fix_down );
 r.fix_deep.swap( f_rules.fix_deep );
 f_rules = std::move( r );
 f_rules.inf = TUEDPINF;

 f_can_stay = std::none_of( f_rules.mod_ramp_up.begin() ,
                            f_rules.mod_ramp_up.end() ,
                            []( double x ) { return( x < 0 ); } ) &&
              std::none_of( f_rules.mod_ramp_down.begin() ,
                            f_rules.mod_ramp_down.end() ,
                            []( double x ) { return( x < 0 ); } );

 // whether L^M can bind, and hence the sizes of the labels, have been
 // computed by rules_of() on the operational bounds and the ramps of the
 // unit, which are those of the dynamic program

 }  // end( NuclearUnitRules::load_parameters )

/*--------------------------------------------------------------------------*/

template< class Algo >
bool NuclearUnitRules< Algo >::guts_of_process_modifications( const p_Mod mod )
{
 // the minimum up and down times space the start-ups, which canon() uses
 // to tell when the counters of the start-ups can no longer bind; the base
 // processes the rest of the change
 if( auto tmod = memo_cast< ThermalUnitBlockMod * >( mod ) )
  if( tmod->type() == ThermalUnitBlockMod::eSetInitUD ) {
   auto b = static_cast< NuclearUnitBlock * >( f_Block );
   f_rules.min_up = b->get_min_up_time();
   f_rules.min_down = b->get_min_down_time();
   }

 if( auto tmod = memo_cast< NuclearUnitBlockMod * >( mod ) ) {
  // a change in the modulation ramps changes the windows, and which labels
  // can bind: reload everything
  if( ( tmod->type() == NuclearUnitBlockMod::eSetModDP ) ||
      ( tmod->type() == NuclearUnitBlockMod::eSetModDM ) )
   return( true );
  // the costs of the downward steps, of the deep decreases and of the
  // downward modulations are costs of the moves, as those of the power are
  // costs of the instants
  auto b = static_cast< NuclearUnitBlock * >( f_Block );
  if( tmod->type() == NuclearUnitBlockMod::eSetModCost ) {
   f_rules.down_cost = b->get_down_modulation_cost();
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
   f_rules.down_start_cost = b->get_down_modulation_start_cost();
   this->invalidate( Algo::eCosts );
   return( false );
   }
  }

 return( Algo::guts_of_process_modifications( mod ) );

 }  // end( NuclearUnitRules::guts_of_process_modifications )

/*--------------------------------------------------------------------------*/

template< class Algo >
void NuclearUnitRules< Algo >::load_fixings( void )
{
 {  // the fixings of the rules, read first: those of the commitment need
    // them [see forced_on()]
  bool owned = f_Block->is_owned_by( f_id );
  if( ( ! owned ) && ( ! f_Block->read_lock() ) )
   throw( std::runtime_error(
    this->classname() + "::load_fixings: unable to lock the Block." ) );

  // the read lock is released however the scope ends, a throw included
  typename Algo::ReadUnlock unlock{ owned ? nullptr : f_Block };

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
     if( ( val < -1e-9 ) || ( val > 1 + 1e-9 ) ||
         ( ( val > 1e-9 ) && ( val < 1 - 1e-9 ) ) )
      throw( std::logic_error( this->classname() + "::load_fixings: the "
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
   for( Index t = 0 ; v && ( t < n ) ; ++t )
    if( v[ t ].is_fixed() &&
        ( ! ( ( t == 0 ) && ( init_up_down_time <= 0 ) &&
 	     ( std::abs( v[ t ].get_value() ) <= 1e-9 ) ) ) )
     throw( std::logic_error( this->classname() + "::load_fixings: fixed " +
 			     name + " Variable not supported (yet)" ) );
   };
  refuse( b->get_const_deep_drop() , time_horizon , "deep drop" );
  refuse( b->get_const_deep_low() , time_horizon , "deep low" );
  refuse( b->get_const_modulation_start() , time_horizon ,
 	 "modulation start" );
  refuse( b->get_const_modulation_end() , time_horizon , "modulation end" );
  refuse( b->get_const_band() , 3 * time_horizon , "band" );

  // a deep decrease fixed to 1 is, in the rows of NuclearUnitBlock, the cost
  // and the count of one at that instant, whatever the unit does there (no
  // row bounds it from above, save (32) of the tight rules): it is not a
  // move of the DP, which only has the decreases that are deep, hence it is
  // refused rather than solved as a stricter problem
  if( std::any_of( f_rules.fix_deep.begin() , f_rules.fix_deep.end() ,
                   []( signed char f ) { return( f > 0 ); } ) )
   throw( std::logic_error( this->classname() + "::load_fixings: a deep "
                            "decrease Variable fixed to 1 is not "
                            "supported" ) );

  // a modulation (or a deep decrease) fixed to 1 needs the unit on at that
  // instant, since m_t <= u_t (and d_t <= m_t): it is a fixing ON of the
  // commitment [see forced_on(), and start_label() for the start-up, which
  // cannot happen at that instant either]
  f_last_forced = -1;
  for( Index t = 0 ; t < time_horizon ; ++t )
   if( f_rules.on_forced( t ) )
    f_last_forced = int( t );
 }

 // the commitment and the rest
 Algo::load_fixings();

 }  // end( NuclearUnitRules::load_fixings )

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
 if( ! f_can_stay )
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
 // the base packs everything but the modulation, and it does so into a
 // NuclearUnitBlockSolution because the shape is asked to the Block
 auto sol = static_cast< NuclearUnitBlockSolution * >(
                            Algo::get_Solution( solc ) );

 const auto bits = [ & ]( int bit ) {
  std::vector< double > v( time_horizon );
  for( Index i = 0 ; i < time_horizon ; ++i )
   v[ i ] = rule_bit( i , bit );
  return( v );
  };

 sol->set_modulation( bits( NuclearRules::TagStep ) );
 if( f_rules.direction )
  sol->set_modulation_down( bits( NuclearRules::TagDown ) );
 if( ! f_rules.deep_thr.empty() )
  sol->set_deep_decrease( bits( NuclearRules::TagDeep ) );

 return( sol );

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
