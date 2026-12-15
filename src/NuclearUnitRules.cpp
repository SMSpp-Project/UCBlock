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

 // whether L^M can bind, and hence the sizes of the labels, on the bounds
 // and the ramps of the dynamic program
 f_rules.set_len_binds( min_power , max_power , delta_ramp_up ,
                        delta_ramp_down );
 f_rules.set_sizes();

 }  // end( NuclearUnitRules::load_parameters )

/*--------------------------------------------------------------------------*/

template< class Algo >
bool NuclearUnitRules< Algo >::guts_of_process_modifications( const p_Mod mod )
{
 if( auto tmod = memo_cast< NuclearUnitBlockMod * >( mod ) ) {
  // a change in the modulation ramps changes the windows, and which labels
  // can bind: reload everything
  if( ( tmod->type() == NuclearUnitBlockMod::eSetModDP ) ||
      ( tmod->type() == NuclearUnitBlockMod::eSetModDM ) )
   return( true );
  // the costs of the downward steps and of the deep decreases are costs of
  // the moves, as those of the power are costs of the instants
  auto b = static_cast< NuclearUnitBlock * >( f_Block );
  if( tmod->type() == NuclearUnitBlockMod::eSetModCost ) {
   f_rules.down_cost = b->get_down_modulation_cost();
   this->invalidate( Algo::eCosts );
   return( false );
   }
  if( tmod->type() == NuclearUnitBlockMod::eSetDeepCost ) {
   f_rules.deep_cost = b->get_deep_decrease_cost();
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
 	     ( v[ t ].get_value() == 0 ) ) ) )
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

// m_t = 1 exactly at the on instants reached by the move with modulation,
// which is the second one of on_moves()

template< class Algo >
Solution * NuclearUnitRules< Algo >::get_Solution( Configuration * solc )
{
 // the base packs everything but the modulation, and it does so into a
 // NuclearUnitBlockSolution because the shape is asked to the Block
 auto sol = static_cast< NuclearUnitBlockSolution * >(
                            Algo::get_Solution( solc ) );

 const bool built = ( ! has_design ) || design_on;

 std::vector< double > m( time_horizon );
 for( Index i = 0 ; i < time_horizon ; ++i )
  m[ i ] = ( built && U[ i ] && ( U_move[ i ] >= 0 ) && ( U_move[ i ] & 1 ) )
           ? 1 : 0;
 sol->set_modulation( std::move( m ) );

 if( f_rules.direction ) {
  std::vector< double > d( time_horizon );
  for( Index i = 0 ; i < time_horizon ; ++i )
   d[ i ] = ( built && U[ i ] && ( U_move[ i ] >= 0 ) && ( U_move[ i ] & 2 ) )
            ? 1 : 0;
  sol->set_modulation_down( std::move( d ) );
  }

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
 struct Unlock {
  Block * b;
  void * id;
  ~Unlock() { if( b ) b->unlock( id ); }
  } unlock_block{ owned ? nullptr : f_Block , f_id };

 auto b = static_cast< NuclearUnitBlock * >( f_Block );
 const bool built = ( ! has_design ) || design_on;

 auto tag = [ & ]( Index i , int bit ) -> double {
  return( ( built && U[ i ] && ( U_move[ i ] >= 0 ) && ( U_move[ i ] & bit ) )
          ? 1 : 0 );
  };

 if( auto mod_it = b->get_modulation() )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( mod_it++ )->set_value( tag( i , 1 ) );

 if( auto mod_it = b->get_modulation_down() )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( mod_it++ )->set_value( tag( i , 2 ) );

 // the start of the modulations
 if( auto s_it = b->get_modulation_start() )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( s_it++ )->set_value( std::max( tag( i , 1 ) -
                                    ( i ? tag( i - 1 , 1 ) : 0.0 ) , 0.0 ) );

 // the deep decrease and its two auxiliaries (a decrease by more than the
 // gradient, an output below the threshold) out of the recovered schedule,
 // at the instants that have their rows, i.e., all but the first one of an
 // initially off unit (the auxiliaries exist in some formulations of the
 // rules only). The rows ask each auxiliary to be 1 when its
 // condition holds, and the deep decrease to be 1 when both do at an on
 // instant: hence both are 1 at a deep decrease, and otherwise each is 1 as
 // soon as its condition holds, except that when both hold at an on instant
 // (which the dynamic program only allows up to its precision, the move
 // being at the threshold or at the gradient) the nearer to its boundary is
 // taken as not holding
 if( auto dd = b->get_deep_decrease() ) {
  auto ddrop = b->get_deep_drop();
  auto dlow = b->get_deep_low();
  for( Index i = 0 ; i < time_horizon ; ++i ) {
   const bool rows = i || ( init_up_down_time > 0 );
   const bool on = built && U[ i ];
   const double p = on ? P[ i ] : 0.0;
   const double prev = i ? ( ( built && U[ i - 1 ] ) ? P[ i - 1 ] : 0.0 )
                         : initial_power;
   const double deep = tag( i , 4 );
   const double over = ( prev - p - f_rules.deep_grad[ i ] ) /
                       std::max( 1.0 , f_rules.deep_grad[ i ] );
   const double under = ( f_rules.deep_thr[ i ] - p ) /
                        std::max( 1.0 , f_rules.deep_thr[ i ] );
   bool drop = rows && ( deep || ( over > 0 ) );
   bool low = rows && ( deep || ( under > 0 ) );
   if( on && drop && low && ( ! deep ) ) {
    if( over <= under )
     drop = false;
    else
     low = false;
    }
   dd[ i ].set_value( deep );
   if( ddrop && dlow ) {
    ddrop[ i ].set_value( drop ? 1 : 0 );
    dlow[ i ].set_value( low ? 1 : 0 );
    }
   }
  }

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
