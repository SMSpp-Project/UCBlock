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

 f_mod_interval = b->get_modulation_interval();
 f_init_modulation = int( b->get_initial_modulation() );
 mod_ramp_up = b->get_modulation_ramp_up();
 mod_ramp_down = b->get_modulation_ramp_down();
 f_can_stay = std::none_of( mod_ramp_up.begin() , mod_ramp_up.end() ,
                            []( double r ) { return( r < 0 ); } ) &&
              std::none_of( mod_ramp_down.begin() , mod_ramp_down.end() ,
                            []( double r ) { return( r < 0 ); } );

 f_max_mod_length = std::max( b->get_max_modulation_length() , Index( 1 ) );
 // the steps of a modulation before the last one move the output by the
 // full ramp within a band (within the range of the output without bands),
 // hence a modulation has at most floor( W / r ) + 1 steps, W being the
 // widest band and r the smallest ramp: a longer L^M cannot bind, and the
 // labels need not count the steps (which then stay at 1)
 f_len_binds = true;
 if( f_max_mod_length > 1 ) {
  double W = 0 , r = TUEDPINF;
  const auto bands = b->get_power_bands();
  // without bands a monotone sequence of full ramps may go from the highest
  // maximum power to the lowest minimum power, whatever instants they are of
  double hmax = 0 , lmin = TUEDPINF;
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   hmax = std::max( hmax , double( max_power[ t ] ) );
   lmin = std::min( lmin , double( min_power[ t ] ) );
   }
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   const double lo = min_power[ t ] , hi = max_power[ t ];
   if( bands.size() < 2 )
    W = std::max( W , hmax - lmin );
   else
    W = std::max( { W , bands[ 0 ] - lo , bands[ 1 ] - bands[ 0 ] ,
                    hi - bands[ 1 ] } );
   r = std::min( { r , delta_ramp_up[ t ] , delta_ramp_down[ t ] } );
   }
  if( ( r > 0 ) && ( r < TUEDPINF ) &&
      ( double( f_max_mod_length ) >=
        std::floor( W / r * ( 1 + 1e-9 ) ) + 1 ) ) {
   f_len_binds = false;
   f_max_mod_length = 2;
   }
  }
 f_stab_start = b->get_stability_after_start_up();
 f_bands = b->get_power_bands();
 f_mod_per_day = b->get_modulations_per_day();
 f_deep_per_day = b->get_deep_decreases_per_day();
 f_starts_per_day = b->get_start_ups_per_day();
 f_day_length = b->get_day_length();
 f_direction = b->has_modulation_direction();
 f_down_cost = b->get_down_modulation_cost();
 f_deep_thr = b->get_deep_decrease_threshold();
 f_deep_grad = b->get_deep_decrease_gradient();
 f_deep_cost = b->get_deep_decrease_cost();

 // the sizes of the parts of the labels: the (mode, lockout or steps)
 // pairs, and the ranges of the counters that are limited
 f_ncore = lockout_max() + 1 + 2 * ( f_max_mod_length - 1 );
 f_nc = ( f_mod_per_day >= 0 ) ? Index( f_mod_per_day ) + 1 : 1;
 f_na = ( ( ! f_deep_thr.empty() ) && ( f_deep_per_day >= 0 ) )
        ? Index( f_deep_per_day ) + 1 : 1;
 f_nv = ( f_starts_per_day >= 0 ) ? Index( f_starts_per_day ) + 1 : 1;
 f_nband = f_bands.empty() ? 1 : 3;
 f_ncount = f_nband * f_nc * f_na * f_nv;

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
   f_down_cost = b->get_down_modulation_cost();
   this->invalidate( Algo::eCosts );
   return( false );
   }
  if( tmod->type() == NuclearUnitBlockMod::eSetDeepCost ) {
   f_deep_cost = b->get_deep_decrease_cost();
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
  scan( b->get_const_modulation() , f_fix_mod );
  scan( b->get_const_modulation_down() , f_fix_down );
  scan( b->get_const_deep_decrease() , f_fix_deep );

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
  if( std::any_of( f_fix_deep.begin() , f_fix_deep.end() ,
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
   if( on_forced( t ) )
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

// The lockout entering t = 0: the unit last modulated InitModulation
// instants before 0, hence it is locked out for tau^M - InitModulation more
// instants (none if that is not positive).

template< class Algo >
typename NuclearUnitRules< Algo >::Index
NuclearUnitRules< Algo >::init_label( void ) const
{
 // the stable state with the initial lockout, no count yet and the band of
 // the initial output, as an on-code; where it is needed as an off-state
 // it is read through shut_label(), which drops the band and encodes it as
 // an off-code [see ThermalUnitExtDPSolver::run_DP()]. The lockout the unit
 // enters the horizon with comes
 // from the last modulation, hence from tau^M, and not from the largest
 // lockout a label may carry, which the stability after a start-up may
 // have made larger
 const Index L = mod_lockout() + 1;
 const Index im = ( f_init_modulation > 0 ) ? Index( f_init_modulation )
                                            : Index( 0 );
 Label l;
 l.mode = 0;
 l.lk = ( im < L ) ? L - im : Index( 0 );
 l.c = l.a = l.s = 0;
 l.b = band_of( initial_power );
 canon( l , 0 );
 return( on_code( l ) );
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
typename NuclearUnitRules< Algo >::Label
NuclearUnitRules< Algo >::on_label( Index lab )
 const
{
 Label l;
 Index core = lab % f_ncore;
 Index cnt = lab / f_ncore;
 const Index B = lockout_max();
 if( core <= B ) {
  l.mode = 0;
  l.lk = core;
  }
 else {
  core -= B;                                // 1 .. 2 ( L^M - 1 )
  l.mode = ( core < f_max_mod_length ) ? 1 : 2;
  l.lk = ( l.mode == 1 ) ? core : core - ( f_max_mod_length - 1 );
  }
 l.b = cnt % f_nband;
 cnt /= f_nband;
 l.c = cnt % f_nc;
 cnt /= f_nc;
 l.a = cnt % f_na;
 l.s = cnt / f_na;
 return( l );
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
typename NuclearUnitRules< Algo >::Label
NuclearUnitRules< Algo >::off_label( Index e )
 const
{
 Label l;
 const Index L = lockout_max() + 1;
 l.mode = 0;
 l.lk = e % L;
 Index cnt = e / L;
 l.b = 0;
 l.c = cnt % f_nc;
 cnt /= f_nc;
 l.a = cnt % f_na;
 l.s = cnt / f_na;
 return( l );
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
typename NuclearUnitRules< Algo >::Index
NuclearUnitRules< Algo >::shut_label(
                                               Index t , Index lab ) const
{
 Label l = on_label( lab );
 if( l.mode != 0 )                    // no shut-down during a modulation
  return( NO_LABEL );
 l.b = 0;              // an off unit has no output, hence no band
 canon( l , t + 1 );
 return( off_code( l ) );
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
typename NuclearUnitRules< Algo >::Index
NuclearUnitRules< Algo >::idle_label(
                                        Index t , Index e , Index k ) const
{
 Label l = off_label( e );
 l.lk = ( l.lk > k ) ? l.lk - k : 0;
 if( day( t + k ) != day( t ) )
  l.c = l.a = l.s = 0;
 canon( l , t + k );
 return( off_code( l ) );
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
void NuclearUnitRules< Algo >::start_labels( Index t , Index e ,
    std::vector< std::pair< Index , std::pair< double , double > > > & ls )
 const
{
 ls.clear();
 const Index lab = start_label( t , e );
 if( lab == NO_LABEL )
  return;
 if( f_bands.empty() ) {          // one label over the whole range
  ls.push_back( { lab , { - TUEDPINF , TUEDPINF } } );
  return;
  }
 // one label per band, each over the range of its own band: which band a
 // unit restarts in is decided by the power it restarts at
 Label l = on_label( lab );
 for( Index b = 0 ; b < f_nband ; ++b ) {
  l.b = b;
  ls.push_back( { on_code( l ) ,
                  { b ? f_bands[ b - 1 ] : - TUEDPINF ,
                    ( b + 1 < f_nband ) ? f_bands[ b ] : TUEDPINF } } );
  }
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
typename NuclearUnitRules< Algo >::Index
NuclearUnitRules< Algo >::start_label(
                                                   Index t , Index e ) const
{
 if( on_forced( t ) )                 // a modulation fixed at t: m_t <= 1 -
				      // v_t
  return( NO_LABEL );
 Label l = off_label( e );
 if( ( f_starts_per_day >= 0 ) && ( l.s >= Index( f_starts_per_day ) ) )
  return( NO_LABEL );                 // the start-ups of the day are over
 if( f_nv > 1 )
  ++l.s;
 // no modulation at a start-up, and none for the A - 1 instants that
 // follow it either, which is the lockout the restart is born with
 l.lk = std::max( l.lk ? l.lk - 1 : Index( 0 ) ,
                  f_stab_start ? f_stab_start - 1 : Index( 0 ) );
 if( day( t + 1 ) != day( t ) )
  l.c = l.a = l.s = 0;
 canon( l , t + 1 );
 return( on_code( l ) );
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
void NuclearUnitRules< Algo >::canon( Label & l , Index t1 ) const
{
 if( ( f_nc <= 1 ) || ( t1 >= time_horizon ) )
  return;
 const Index C = Index( f_mod_per_day );
 const Index end = f_day_length ?
  std::min( time_horizon , ( day( t1 ) + 1 ) * f_day_length ) : time_horizon;
 const Index r = end - t1;           // the instants left in the day of t1
 // no modulation can start any more in the day: a lockout that expires
 // within it changes nothing
 if( ( l.mode == 0 ) && ( l.c >= C ) && ( l.lk <= r ) )
  l.lk = 0;
 // two starts are at least tau^M instants apart, hence at most
 // ceil( ( r - lockout ) / tau^M ) can still happen in the day; if the
 // counter leaves room for them all, it cannot bind
 const Index wait = ( l.mode == 0 ) ? l.lk : 0;
 const Index tm = mod_lockout() + 1;
 const Index ms = ( r > wait ) ? ( r - wait + tm - 1 ) / tm : 0;
 if( C - std::min( l.c , C ) >= ms )
  l.c = 0;
 }

/*--------------------------------------------------------------------------*/

template< class Algo >
bool NuclearUnitRules< Algo >::label_dominates( Index a , Index b ) const
{
 const Label la = on_label( a );
 const Label lb = on_label( b );
 // two labels of different bands are not comparable: the band says where
 // the output is, not how much history the unit carries
 if( ( la.b != lb.b ) || ( la.a > lb.a ) || ( la.s > lb.s ) )
  return( false );
 if( la.mode == lb.mode )
  return( ( la.lk <= lb.lk ) && ( la.c <= lb.c ) );
 // a stable label that may start a modulation (which it counts) does what a
 // label in the middle of a modulation does: the step of a continuation by
 // the same move, which lands in a label with fewer steps and no larger
 // counter, and the last step by the move of a modulation of one step, with
 // the same window, cost and range; and it may also stay or shut down
 return( ( la.mode == 0 ) && ( la.lk == 0 ) &&
         ( ( f_nc <= 1 ) || ( la.c + 1 <= lb.c ) ) );
 }

/*--------------------------------------------------------------------------*/

// The moves that cost something are the downward steps, possibly deep
// decreases.

template< class Algo >
double NuclearUnitRules< Algo >::min_move_cost( Index t ) const
{
 const double cdn = f_down_cost.empty() ? 0.0 : f_down_cost[ t ];
 const double cdd = f_deep_cost.empty() ? 0.0 : f_deep_cost[ t ];
 return( std::min( { 0.0 , cdn , cdd , cdn + cdd } ) );
 }

/*--------------------------------------------------------------------------*/

// The cost of a move is that of a downward step (bit 1 of the tag) plus that
// of a deep decrease (bit 2).

template< class Algo >
double NuclearUnitRules< Algo >::tag_cost( Index t , int tag ) const
{
 if( tag < 0 )
  return( 0 );
 double c = 0;
 if( ( tag & 2 ) && ( ! f_down_cost.empty() ) )
  c += f_down_cost[ t ];
 if( ( tag & 4 ) && ( ! f_deep_cost.empty() ) )
  c += f_deep_cost[ t ];
 return( c );
 }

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
 return( on_label( lab ).mode == 0 );
 }

/*--------------------------------------------------------------------------*/

// The moves out of an on-state with label lab at t - 1 [see the table in the
// header]. The ramps of the ThermalUnitBlock and those of the modulation for
// the step t-1 -> t are indexed by t (the step from the initial state into
// t = 0 by 0); the window of a stable instant is the intersection of the
// two, and a step of a modulation moves by the ramp of the ThermalUnitBlock.
// The tag of a move has bit 0 for a modulation step, bit 1 for a downward
// one and bit 2 for a deep decrease.

template< class Algo >
void NuclearUnitRules< Algo >::on_moves( Index t , Index lab ,
                                      std::vector< OnMove > & mv ) const
{
 const double ru = delta_ramp_up[ t ];     // the full ramps of the step,
 const double rd = delta_ramp_down[ t ];   // which are the window of a
 const double fu = ru;                     // modulation step (wu, wd) and
 const double fd = rd;                     // the move of a step that is not
 const double wu = ru;                     // the last one (fu, fd)
 const double wd = rd;
 const double cdn = f_down_cost.empty() ? 0.0 : f_down_cost[ t ];
 const bool deep = ! f_deep_thr.empty();
 const Index B = mod_lockout();      // what a modulation leaves behind
 const bool newday = ( t + 1 < time_horizon ) && ( day( t + 1 ) != day( t ) );

 const Label from = on_label( lab );

 // a fixed Variable of the operating rules [see load_fixings()] admits only
 // the moves that agree with it: bit 0 of the tag of a move says that it is
 // a modulation step, bit 1 that it goes downwards and bit 2 that it is a
 // deep decrease
 auto agree = [ & ]( const std::vector< signed char > & f , bool what ) {
  return( f.empty() || ( f[ t ] < 0 ) || ( ( f[ t ] > 0 ) == what ) );
  };
 const bool no_deep = agree( f_fix_deep , false );
 const bool yes_deep = agree( f_fix_deep , true );

 // the range of the output in each band: the bands only exist if the two
 // breakpoints are there, otherwise there is the one range of everything
 auto band_lo = [ & ]( Index b ) {
  return( f_bands.empty() || ( b == 0 ) ? - TUEDPINF : f_bands[ b - 1 ] );
  };
 auto band_hi = [ & ]( Index b ) {
  return( f_bands.empty() || ( b + 1 >= f_nband ) ? TUEDPINF : f_bands[ b ] );
  };

 // append the move landing in label to, whose landing power is restricted
 // to [ lo , hi ], splitting it for the deep decrease if its window reaches
 // a decrease of the deep-decrease gradient
 auto emit = [ & ]( Label to , double w_up , double w_dn , double cost ,
                    int tag , double lo = - TUEDPINF ,
                    double hi = TUEDPINF ) {
  if( newday )
   to.c = to.a = to.s = 0;
  canon( to , t + 1 );
  if( ( ! agree( f_fix_mod , tag & 1 ) ) ||
      ( ! agree( f_fix_down , tag & 2 ) ) )
   return;
  if( ( ! deep ) || ( w_dn < f_deep_grad[ t ] - 1e-9 ) ) {
   if( no_deep )
    mv.push_back( { on_code( to ) , w_up , w_dn , cost , lo , hi , tag } );
   return;
   }
  const double dg = f_deep_grad[ t ];
  const double th = f_deep_thr[ t ];
  const double wu_deep = std::min( w_up , - dg );
  // a decrease of at least the gradient to at most the threshold: deep
  if( yes_deep && ( ( f_deep_per_day < 0 ) ||
                    ( from.a < Index( f_deep_per_day ) ) ) ) {
   Label td = to;
   if( ( f_na > 1 ) && ( ! newday ) )
    ++td.a;
   canon( td , t + 1 );
   mv.push_back( { on_code( td ) , wu_deep , w_dn ,
                   cost + ( f_deep_cost.empty() ? 0.0 : f_deep_cost[ t ] ) ,
                   lo , std::min( hi , th ) , tag | 4 } );
   }
  if( ! no_deep )      // the deep decrease is imposed: nothing else is left
   return;
  // the same decrease to at least the threshold
  mv.push_back( { on_code( to ) , wu_deep , w_dn , cost ,
                  std::max( lo , th ) , hi , tag } );
  // a decrease of at most the gradient (or an increase)
  if( w_up >= - dg - 1e-9 )
   mv.push_back( { on_code( to ) , w_up , std::min( w_dn , dg ) , cost ,
                   lo , hi , tag } );
  };

 const bool can_count = ( f_mod_per_day < 0 ) ||
                        ( from.c < Index( f_mod_per_day ) );
 Label counted = from;
 if( f_nc > 1 )
  ++counted.c;

 // with the bands a modulation moves to an adjacent one, hence the two
 // directions never share a move, and the landing power of a stable
 // instant and of the last step of a modulation is that of a band
 const bool banded = ! f_bands.empty();
 const bool split = f_direction || banded;

 if( from.mode == 0 ) {                          // stable
  Label st = from;
  st.lk = from.lk ? from.lk - 1 : 0;
  emit( st , std::min( ru , mod_ramp_up[ t ] ) ,
        std::min( rd , mod_ramp_down[ t ] ) , 0.0 , 0 ,
        band_lo( from.b ) , band_hi( from.b ) );
  if( ( from.lk == 0 ) && can_count ) {          // start a modulation
   Label end = counted;
   end.mode = 0;
   end.lk = B;
   const bool can_up = ( ! banded ) || ( from.b + 1 < f_nband );
   const bool can_dn = ( ! banded ) || ( from.b > 0 );
   Label eu = end , ed = end;
   if( banded ) {
    eu.b = from.b + 1;
    ed.b = from.b ? from.b - 1 : 0;
    }
   if( ! split )                                 // the two merged
    emit( end , wu , wd , 0.0 , 1 );
   else {
    if( can_up )                                         // up, ends
     emit( eu , wu , 0.0 , 0.0 , 1 , band_lo( eu.b ) , band_hi( eu.b ) );
    if( can_dn )                                         // down, ends
     emit( ed , 0.0 , wd , cdn , 3 , band_lo( ed.b ) , band_hi( ed.b ) );
    }
   if( f_max_mod_length > 1 ) {                  // up / down, continues
    // a step that is not the last one keeps the output in the band the
    // modulation starts from, which the label carries until it lands
    Label go = counted;
    go.lk = 1;
    if( can_up ) {
     go.mode = 1;
     emit( go , fu , - fu , 0.0 , 1 , band_lo( from.b ) , band_hi( from.b ) );
     }
    if( can_dn ) {
     go.mode = 2;
     emit( go , - fd , fd , cdn , 3 , band_lo( from.b ) , band_hi( from.b ) );
     }
    }
   }
  return;
  }

 // in the middle of a modulation: continue it, the output staying in the
 // band the modulation left (which the label carries), or end it, landing
 // in the band next to that one
 Label end = from;
 end.mode = 0;
 end.lk = B;
 if( banded )
  end.b = ( from.mode == 1 ) ? from.b + 1 : ( from.b ? from.b - 1 : 0 );
 Label go = from;
 if( f_len_binds )
  ++go.lk;
 if( from.mode == 1 ) {                          // upward
  if( go.lk < f_max_mod_length )
   emit( go , fu , - fu , 0.0 , 1 , band_lo( from.b ) , band_hi( from.b ) );
  emit( end , wu , 0.0 , 0.0 , 1 , band_lo( end.b ) , band_hi( end.b ) );
  }
 else {                                          // downward
  if( go.lk < f_max_mod_length )
   emit( go , - fd , fd , cdn , 3 , band_lo( from.b ) , band_hi( from.b ) );
  emit( end , 0.0 , wd , cdn , 3 , band_lo( end.b ) , band_hi( end.b ) );
  }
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

 if( f_direction ) {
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
 // initially off unit. The rows ask each auxiliary to be 1 when its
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
   const double over = ( prev - p - f_deep_grad[ i ] ) /
                       std::max( 1.0 , f_deep_grad[ i ] );
   const double under = ( f_deep_thr[ i ] - p ) /
                        std::max( 1.0 , f_deep_thr[ i ] );
   bool drop = rows && ( deep || ( over > 0 ) );
   bool low = rows && ( deep || ( under > 0 ) );
   if( on && drop && low && ( ! deep ) ) {
    if( over <= under )
     drop = false;
    else
     low = false;
    }
   dd[ i ].set_value( deep );
   ddrop[ i ].set_value( drop ? 1 : 0 );
   dlow[ i ].set_value( low ? 1 : 0 );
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
