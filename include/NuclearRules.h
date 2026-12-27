/*--------------------------------------------------------------------------*/
/*------------------------- File NuclearRules.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class NuclearRules, which holds the operating rules
 * of a NuclearUnitBlock [see NuclearUnitBlock.h] in the form that the
 * dynamic programming Solvers of the unit [see NuclearUnitRules.h]
 * and the formulations of the unit written on its label graph [see
 * NuclearUnitBlock::generate_abstract_constraints()] share: the data of
 * the rules, the labels of the states and the moves out of them.
 *
 * The rules are those of NuclearUnitBlock, in its notation: after the end
 * of a modulation no step happens for \f$ \tau^M - 1 \f$ instants, i.e.,
 * the stability is \f$ B = \tau^M - 1 \f$ instants (a description by
 * states, in which a modulation state is a stable instant followed by the
 * steps, has \f$ \tau^M = B + 2 \f$, see NuclearUnitBlock); a modulation
 * has at most \f$ L^M \f$ steps; no step happens in the \f$ \tau^v \f$
 * instants that begin with a start-up; the days limit the modulations, the
 * start-ups and the deep decreases; a deep decrease is a decrease by more
 * than \f$ \tilde\Delta_t \f$ to an output below \f$ \tilde p_t \f$, counted
 * at every instant or once per downward modulation; the weeks limit the
 * start-ups; and, with the bands, a modulation crosses exactly one boundary
 * of its band, the steps before the last one keeping the output in the band
 * of origin.
 * The labels and the moves are described in NuclearUnitRules.h
 * (table (1) there), which they implement.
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
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __NuclearRules
 #define __NuclearRules
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cmath>

#include <limits>

#include <utility>

#include <vector>

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS NuclearRules ----------------------------*/
/*--------------------------------------------------------------------------*/
/// the operating rules of a nuclear unit: data, labels, moves
/** The NuclearRules class gathers what the dynamic programming Solver of a
 * NuclearUnitBlock and the formulations of its operating rules on the label
 * graph have in common. Its public fields are the data of the rules, which
 * whoever uses it fills from the unit and then completes by finalize(),
 * which computes the sizes of the labels; its methods give the labels of
 * the states and the moves out of them, as in table (1) of
 * NuclearUnitRules.h. The ramps of the steps and the initial power are
 * given to the methods that need them; finalize() reads the ramps and the
 * operational bounds too, to decide whether \f$ L^M \f$ may bind, and is
 * called again when they change. The modulation ramps only enter the
 * window of the stable move, and set_mod_ramps() changes them in place. */

class NuclearRules
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*------------------------------- TYPES ------------------------------------*/

 using Index = unsigned int;  ///< the index type, that of Block::Index

/*----------------------------- CONSTANTS ----------------------------------*/

 /// the label that forbids a shut-down or a restart
 static constexpr Index NO_LABEL = Index( -1 );

 /// the absolute tolerance with which the rules, and the formulations that
 /// follow them, compare powers (MW)
 static constexpr double Eps = 1e-9;

 /// true if a downward step of at most \p rd may be a deep decrease of
 /// gradient \p grad, i.e., if \p rd exceeds \p grad by more than Eps
 static bool may_be_deep( double rd , double grad ) {
  return( grad + Eps < rd );
  }

 /// the bits of the tag of a move [see on_moves()]: a modulation step
 static constexpr int TagStep = 1;
 static constexpr int TagDown = 2;   ///< a downward step
 static constexpr int TagDeep = 4;   ///< a deep decrease, counted and paid
 static constexpr int TagFirst = 8;  ///< the first step of a modulation

 /// true if the tag \p tag of a move [see on_moves()] has the bit \p bit,
 /// false for the tag -1 of no move
 static bool has_tag( int tag , int bit ) {
  return( ( tag >= 0 ) && ( tag & bit ) );
  }

/*-------------------------------- TYPES -----------------------------------*/

 /// a label, decoded: the mode \f$ \varpi \f$ (0 stable, 1 up, 2 down),
 /// the lockout or the steps \f$ n^{lk} \f$, the counters of the day
 /// \f$ n^M \f$, \f$ n^{dd} \f$, \f$ n^{su} \f$, the counter of the
 /// week \f$ n^{sw} \f$, the band \f$ k \f$ and, in the mode 2, whether
 /// the modulation has had its deep decrease already
 struct Label {
  int mode;
  Index lk;
  Index c , a , s;
  Index b{};   ///< the band of the output, or the one a modulation left
  Index w{};   ///< the start-ups of the week
  bool g{};    ///< the deep decrease of the downward modulation counted
  };

/*------------------------------- METHODS ----------------------------------*/
/** @name The sizes and the encoding of the labels
 *  @{ */

 /// computes the sizes of the labels out of the data of the rules
 /** To be called once the data are filled, and again whenever they change.
  * \p pmin and \p pmax are the operational bounds of the output and \p ru
  * and \p rd the ramps of the steps, out of which it decides whether
  * \f$ L^M \f$ may bind [see len_binds()]; with no ramps (\p ru or \p rd
  * empty) \f$ L^M \f$ is taken as binding. */

 template< class V1 , class V2 , class V3 , class V4 >
 void finalize( const V1 & pmin , const V2 & pmax , const V3 & ru ,
                const V4 & rd ) {
  set_len_binds( pmin , pmax , ru , rd );
  set_sizes();
  }

 /// computes the sizes of the labels with \f$ L^M \f$ binding
 void finalize( void ) {
  const std::vector< double > none;
  finalize( none , none , none , none );
  }

 /// changes the modulation ramps to \p up and \p down, which the labels,
 /// their sizes and their dominations do not depend on: the windows of the
 /// stable moves change, and whether one may be a deep decrease, hence the
 /// canonical form of a label [see canon()], which reads the latter
 void set_mod_ramps( const std::vector< double > & up ,
                     const std::vector< double > & down ) {
  mod_ramp_up = up;
  mod_ramp_down = down;
  set_stable_deep();
  }

 /// whether \f$ L^M \f$ may bind
 /** The steps of a modulation before the last one move the output by the
  * full ramp within a band (within the range of the output without
  * bands), hence a modulation has at most \f$ \lfloor W / r \rfloor + 1
  * \f$ steps, \f$ W \f$ being the widest band and \f$ r \f$ the
  * smallest ramp: a longer \f$ L^M \f$ cannot bind, and the labels need
  * not count the steps, which then stay at 1. The bands and the range of
  * the output include the initial output [see init_output], which may
  * be outside \f$ [ P^{mn}_t , P^{mx}_t ] \f$. */
 bool len_binds( void ) const { return( f_len_binds ); }

 /// whether \f$ L^M \f$ may bind with the initial output \p p0 (negative
 /// if the unit is off before the horizon), out of the bounds \p pmin,
 /// \p pmax (indexed by the instant) and the ramps \p ru, \p rd, the other
 /// data being these [see len_binds()]
 template< class V1 , class V2 , class V3 , class V4 >
 bool len_binds_for( double p0 , const V1 & pmin , const V2 & pmax ,
                     const V3 & ru , const V4 & rd ) const {
  if( ( std::max( mod_length , Index( 1 ) ) <= 1 ) || ru.empty() ||
      rd.empty() )
   return( true );
  double W = 0 , r = inf;
  // without bands a monotone sequence of full ramps may go from the highest
  // maximum power to the lowest minimum power, whatever instants they are of
  double hmax = 0 , lmin = inf;
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   hmax = std::max( hmax , double( pmax[ t ] ) );
   lmin = std::min( lmin , double( pmin[ t ] ) );
   }
  // the first modulation may start from the initial output, which may lie
  // outside the bounds of every instant (and the band it is in widens)
  if( p0 >= 0 ) {
   hmax = std::max( hmax , p0 );
   lmin = std::min( lmin , p0 );
   if( bands.size() >= 2 ) {
    const Index b = band_of( p0 );
    W = ( b == 0 ) ? bands[ 0 ] - p0 :
        ( ( b == 2 ) ? p0 - bands[ 1 ] : 0.0 );
    }
   }
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   const double lo = pmin[ t ] , hi = pmax[ t ];
   if( bands.size() < 2 )
    W = std::max( W , hmax - lmin );
   else
    W = std::max( { W , bands[ 0 ] - lo , bands[ 1 ] - bands[ 0 ] ,
                    hi - bands[ 1 ] } );
   r = std::min( { r , double( ru[ t ] ) , double( rd[ t ] ) } );
   }
  return( ! ( ( r > 0 ) && ( r < inf ) &&
              ( double( std::max( mod_length , Index( 1 ) ) ) >=
                std::floor( W / r * ( 1 + Eps ) ) + 1 ) ) );
  }

 /// the \f$ L^M \f$ of the labels: mod_length, or 2 if it cannot bind
 Index max_mod_length( void ) const { return( f_max_mod_length ); }

 /// number of distinct labels of the on-states
 Index on_labels( void ) const { return( ncore * ncount ); }

 /// number of distinct labels of the off-states
 Index off_labels( void ) const {
  return( off_lockouts() * nc * na * nv * nw );
  }

 /// the lockouts of an off-label that a restart tells apart
 /** A restart turns the lockout \f$ n^{lk} \f$ of an off-label into
  * \f$ \max\{ n^{lk} - 1 , \tau^v - 1 \} \f$ [see start_label()], and the
  * idle instants decrease it: all the lockouts up to
  * \f$ \max\{ \tau^v , 1 \} \f$ have the same continuations, and the
  * off-labels keep them as 0, those above as themselves. */

 Index off_lockouts( void ) const {
  const Index m = off_merged();
  return( lockout_max() > m ? lockout_max() - m + 1 : 1 );
  }

 /// the lockout a modulation leaves behind, \f$ \tau^M - 1 \f$
 Index mod_lockout( void ) const {
  return( std::max( mod_interval , Index( 2 ) ) - 1 );
  }

 /// the largest lockout a label may carry,
 /// \f$ \max\{ \tau^M , \tau^v \} - 1 \f$
 /** The largest value the lockout of a label can take: \f$ \tau^M - 1 \f$
  * after the end of a modulation [see mod_lockout()] and \f$ \tau^v - 1 \f$
  * after a start-up, \f$ \tau^v \f$ being the stability that follows one.
  * It is the range of the lockout in the encoding of the labels, and
  * nothing else. */

 Index lockout_max( void ) const {
  return( std::max( mod_lockout() + 1 , stab_start ) - 1 );
  }

 /// the band the output p belongs to, the lowest one at a breakpoint, 0 if
 /// the output is not banded (the bands are numbered 0, 1, 2 here and
 /// 1, 2, 3 in NuclearUnitBlock)
 Index band_of( double p ) const { return( band_of( bands , p ) ); }

 /// the band the output p belongs to with the breakpoints \p b [see the
 /// method above]
 static Index band_of( const std::vector< double > & b , double p ) {
  if( b.size() < 2 )
   return( 0 );
  return( ( p <= b[ 0 ] ) ? 0 : ( ( p <= b[ 1 ] ) ? 1 : 2 ) );
  }

 /// the day of the time instant t
 Index day( Index t ) const { return( day_length ? t / day_length : 0 ); }

 /// the week of the time instant t
 Index week( Index t ) const { return( week_length ? t / week_length : 0 ); }

 /// true if the deep decreases of a downward modulation are counted once,
 /// which the labels then say [see Label]: with \f$ L^M = 1 \f$ every
 /// modulation is a single step, and the two ways of counting agree
 bool deep_once_labels( void ) const {
  return( deep_once && ( ! deep_thr.empty() ) && ( f_max_mod_length > 1 ) );
  }

 /// encode an on-label
 Index on_code( const Label & l ) const {
  const Index L1 = f_max_mod_length - 1;
  const Index core = ( l.mode == 0 ) ? l.lk :
   lockout_max() + l.lk +
   ( l.mode == 2 ? ( l.g && deep_once_labels() ? 2 * L1 : L1 ) : 0 );
  return( core + ncore * count_code( l ) );
  }

 /// encode an off-label (always stable, and with no band, an off unit
 /// having no output), the lockouts that a restart does not tell apart
 /// merged [see off_lockouts()]
 Index off_code( const Label & l ) const {
  const Index m = off_merged();
  return( ( l.lk > m ? l.lk - m : 0 ) + off_lockouts() *
          ( l.c + nc * ( l.a + na * ( l.s + nv * l.w ) ) ) );
  }

 /// the counters part of a label
 Index count_code( const Label & l ) const {
  return( l.b + nband * ( l.c + nc * ( l.a + na * ( l.s + nv * l.w ) ) ) );
  }

 /// decode an on-label, from the table of finalize() if there is one
 Label on_label( Index lab ) const {
  if( lab < f_on_dec.size() )
   return( f_on_dec[ lab ] );
  return( decode_on( lab ) );
  }

 /// decode an on-label by its code
 Label decode_on( Index lab ) const {
  Label l;
  Index core = lab % ncore;
  Index cnt = lab / ncore;
  const Index B = lockout_max();
  if( core <= B ) {
   l.mode = 0;
   l.lk = core;
   }
  else {
   const Index L1 = f_max_mod_length - 1;
   core -= B;                        // 1 .. 2 ( L^M - 1 ), or 3 ( L^M - 1 )
   l.mode = ( core <= L1 ) ? 1 : 2;
   l.g = core > 2 * L1;
   l.lk = core - ( l.mode == 1 ? 0 : ( l.g ? 2 * L1 : L1 ) );
   }
  l.b = cnt % nband;
  cnt /= nband;
  l.c = cnt % nc;
  cnt /= nc;
  l.a = cnt % na;
  cnt /= na;
  l.s = cnt % nv;
  l.w = cnt / nv;
  return( l );
  }

 /// decode an off-label, the merged lockouts as 0
 Label off_label( Index e ) const {
  Label l;
  const Index L = off_lockouts();
  l.mode = 0;
  l.lk = e % L;
  if( l.lk )
   l.lk += off_merged();
  Index cnt = e / L;
  l.b = 0;
  l.c = cnt % nc;
  cnt /= nc;
  l.a = cnt % na;
  cnt /= na;
  l.s = cnt % nv;
  l.w = cnt / nv;
  return( l );
  }


 /// the canonical form of a label entering t1, of an off-state if \p off
 /** The counter of the deep decreases is set to 0 when its limit can no
  * longer bind in the day of \p t1: when it leaves room for one deep
  * decrease at each instant left (but the first one, for an off-state,
  * which has to restart first), or when no deep decrease can happen any
  * more in the day, i.e., a stable instant cannot have one (its window
  * does not reach the gradient anywhere), the label is not in a downward
  * modulation that may still have one, and no modulation can start in the
  * rest of the day (its counter is exhausted or the lockout lasts till the
  * end of the day). The counter of the modulations is set to 0 when its
  * limit can no longer bind in the day, and to the smaller of itself and 1
  * in the middle of a modulation, which is just as unbinding and keeps the
  * domination of such a label by a stable one [see label_dominance()]; the
  * lockout is set to 0 when it expires within the day and no further
  * modulation can start in it. An off-state starts its first modulation
  * after \f$ \max\{ n^{lk} , \tau^v , 1 \} \f$ instants, a restart taking
  * one and its stability following it. The counters of the start-ups of
  * the day and of the week are set to 0 when their limits can no longer
  * bind in the rest of the day and of the week, two start-ups being at
  * least \f$ \tau^+ + \tau^- \f$ instants apart and the first one of an
  * on-state coming after \f$ \tau^- \f$ instants off (the minimum up and
  * down times taken at least 1). The forms have the same continuations. */
 void canon( Label & l , Index t1 , bool off = false ) const {
  if( t1 >= time_horizon )
   return;
  const Index dend = day_length ?
   std::min( time_horizon , ( day( t1 ) + 1 ) * day_length ) : time_horizon;
  const Index r = dend - t1;         // the instants left in the day of t1
  // at most ceil( n / step ) events at least step instants apart fit in n
  // instants: a counter that leaves room for them all cannot bind
  auto fits = []( Index n , Index step ) {
   return( ( n + step - 1 ) / step );
   };
  // the wait before the first modulation of a stable label
  auto wait = [ & ]( void ) {
   return( off ? std::max( l.lk , off_merged() ) : l.lk );
   };
  if( ( na > 1 ) && l.a ) {
   // at most one deep decrease per instant (none at the restart of an
   // off-state); otherwise none in the rest of the day if only the steps
   // of a downward modulation have them, the label is not in one that may
   // still have one, and no modulation can start: the first start comes
   // after the wait of a stable label, after the end and the lockout of a
   // modulation in progress
   const Index A = Index( deep_per_day );
   bool none = ( A - std::min( l.a , A ) >= ( off && r ? r - 1 : r ) );
   if( ( ! none ) && ( ! f_stable_deep ) &&
       ( ( l.mode != 2 ) || ( l.g && deep_once_labels() ) ) ) {
    const Index first = ( l.mode == 0 ) ? wait() : mod_lockout() + 1;
    none = ( first >= r ) ||
           ( ( nc > 1 ) && ( l.c >= Index( mod_per_day ) ) );
    }
   if( none )
    l.a = 0;
   }
  if( nc > 1 ) {
   const Index C = Index( mod_per_day );
   // no modulation can start any more in the day: a lockout that expires
   // within it changes nothing
   if( ( l.mode == 0 ) && ( l.c >= C ) && ( l.lk <= r ) )
    l.lk = 0;
   // two starts are at least tau^M instants apart, and the first comes
   // after the wait of a stable label, after the end and the lockout of a
   // modulation in progress; in the middle of a modulation the counter
   // that cannot bind is kept at 1 if it counts it, which a stable label
   // that starts one matches [see label_dominance()]
   const Index w = ( l.mode == 0 ) ? wait() : mod_lockout() + 1;
   const Index ms = ( r > w ) ? fits( r - w , mod_lockout() + 1 ) : 0;
   if( C - std::min( l.c , C ) >= ms )
    l.c = ( l.mode == 0 ) ? 0 : std::min( l.c , Index( 1 ) );
   }
  const Index gap = std::max( min_up , Index( 1 ) ) +
                    std::max( min_down , Index( 1 ) );
  // the start-ups that fit in n instants, the first one after the minimum
  // down time for an on-state
  const Index fs = off ? 0 : std::max( min_down , Index( 1 ) );
  auto starts = [ & ]( Index n ) { return( n > fs ? fits( n - fs , gap )
                                                  : Index( 0 ) ); };
  if( nv > 1 ) {
   const Index S = Index( starts_per_day );
   if( S - std::min( l.s , S ) >= starts( r ) )
    l.s = 0;
   }
  if( nw > 1 ) {
   const Index wend = week_length ?
    std::min( time_horizon , ( week( t1 ) + 1 ) * week_length )
    : time_horizon;
   const Index W = Index( starts_per_week );
   if( W - std::min( l.w , W ) >= starts( wend - t1 ) )
    l.w = 0;
   }
  }

/** @} ---------------------------------------------------------------------*/
/** @name The labels of the states and the moves out of them
 *  The rules of table (1) of NuclearUnitRules.h. The label of an
 *  on-state at \f$ t \f$ is the one after the decision taken at \f$ t \f$,
 *  i.e., the one entering \f$ t + 1 \f$, and so is that of an off-state.
 *  @{ */

 /// the label of the state entering the time instant 0
 /** The stable state with the initial lockout, no count yet and the band
  * of the initial output \p p_init, as an on-code; where it is needed as
  * an off-state it is read through shut_label(), which drops the band and
  * encodes it as an off-code. The lockout the unit enters the horizon with
  * comes from the last modulation, hence from \f$ \tau^M \f$, and not from
  * the largest lockout a label may carry, which the stability after a
  * start-up may have made larger. */

 Index init_label( double p_init ) const {
  const Index L = mod_lockout() + 1;
  const Index im = ( init_modulation > 0 ) ? Index( init_modulation )
                                           : Index( 0 );
  Label l;
  l.mode = 0;
  l.lk = ( im < L ) ? L - im : Index( 0 );
  l.c = l.a = l.s = l.w = 0;
  l.g = false;
  l.b = band_of( p_init );
  canon( l , 0 );
  return( on_code( l ) );
  }

 /// the label of the off-state of a unit shutting down after being on at
 /// \p t with label \p lab, NO_LABEL during a modulation
 Index shut_label( Index t , Index lab ) const {
  Label l = on_label( lab );
  if( l.mode != 0 )                    // no shut-down during a modulation
   return( NO_LABEL );
  l.b = 0;              // an off unit has no output, hence no band
  canon( l , t + 1 , true );
  return( off_code( l ) );
  }

 /// the label of an off-state after \p k idle instants from \p t on
 Index idle_label( Index t , Index e , Index k ) const {
  Label l = off_label( e );
  l.lk = ( l.lk > k ) ? l.lk - k : 0;
  if( day( t + k ) != day( t ) )
   l.c = l.a = l.s = 0;
  if( week( t + k ) != week( t ) )
   l.w = 0;
  canon( l , t + k , true );
  return( off_code( l ) );
  }

 /// the label of the on-state of a unit restarting at \p t out of the
 /// off-state \p e, NO_LABEL if the restart is forbidden
 Index start_label( Index t , Index e ) const {
  if( on_forced( t ) )     // a modulation fixed at t: m_t <= 1 - v_t
   return( NO_LABEL );
  Label l = off_label( e );
  if( ( starts_per_day >= 0 ) && ( l.s >= Index( starts_per_day ) ) )
   return( NO_LABEL );                // the start-ups of the day are over
  if( ( starts_per_week >= 0 ) && ( l.w >= Index( starts_per_week ) ) )
   return( NO_LABEL );               // the start-ups of the week are over
  if( nv > 1 )
   ++l.s;
  if( nw > 1 )
   ++l.w;
  // no modulation at a start-up, and none for the A - 1 instants that
  // follow it either, which is the lockout the restart is born with
  l.lk = std::max( l.lk ? l.lk - 1 : Index( 0 ) ,
                   stab_start ? stab_start - 1 : Index( 0 ) );
  if( day( t + 1 ) != day( t ) )
   l.c = l.a = l.s = 0;
  if( week( t + 1 ) != week( t ) )
   l.w = 0;
  canon( l , t + 1 );
  return( on_code( l ) );
  }

 /// the labels of the on-states of a unit restarting at \p t, each with
 /// the range of its landing power: one per band if the output is banded
 void start_labels( Index t , Index e ,
                    std::vector< std::pair< Index ,
                                 std::pair< double , double > > > & ls )
  const {
  ls.clear();
  const Index lab = start_label( t , e );
  if( lab == NO_LABEL )
   return;
  if( bands.empty() ) {          // one label over the whole range
   ls.push_back( { lab , { - inf , inf } } );
   return;
   }
  // one label per band, each over the range of its own band: which band a
  // unit restarts in is decided by the power it restarts at
  Label l = on_label( lab );
  for( Index b = 0 ; b < nband ; ++b ) {
   l.b = b;
   ls.push_back( { on_code( l ) ,
                   { b ? bands[ b - 1 ] : - inf ,
                     ( b + 1 < nband ) ? bands[ b ] : inf } } );
   }
  }

 /// true if label \p a is at least as good as label \p b for the future,
 /// i.e., if label_dominance( \p a , \p b ) is 1
 bool label_dominates( Index a , Index b ) const {
  return( label_dominance( a , b ) == 1 );
  }

 /// how label \p a dominates label \p b for the future: 0 not, 1 with no
 /// offset, 2 with the offset label_offset() of the instant
 /** 1 if a state with label \p a can do all that one with label \p b can,
  * landing in labels that are again at least as good, at no larger cost;
  * 2 if it can at a cost larger by label_offset( t ) for the states of the
  * instant t, which only happens when \p b is in the middle of a downward
  * modulation and the downward modulations have a cost of their own [see
  * down_start_cost]: \p a then starts a downward modulation where \p b
  * continues its own, paying \f$ c^{s-}_{t+1} \f$ more (less, if this
  * cost is negative). The answer holds for costs of any sign: a label of
  * mode dn that has had its deep decrease dominates one that has not only
  * if \f$ c^{dd}_t \geq 0 \f$ at every \f$ t \f$ [see
  * deep_cost_nonneg()], the latter being able to collect a negative
  * \f$ c^{dd}_t \f$ that the former cannot; every other comparison
  * matches moves of the same cost, or of costs that differ by the offset
  * alone. */
 int label_dominance( Index a , Index b ) const {
  const Label la = on_label( a );
  const Label lb = on_label( b );
  // two labels of different bands are not comparable: the band says where
  // the output is, not how much history the unit carries
  if( ( la.b != lb.b ) || ( la.a > lb.a ) || ( la.s > lb.s ) ||
      ( la.w > lb.w ) )
   return( 0 );
  // a downward modulation that has had its deep decrease has the next ones
  // for free, which is at least as good only if they cost nothing less, i.e.,
  // if no cost of a deep decrease is negative (one folded in from the
  // Objective may be): otherwise the bit g has to be the same
  if( la.mode == lb.mode )
   return( ( ( la.lk <= lb.lk ) && ( la.c <= lb.c ) &&
             ( f_deep_cost_nonneg ? ( la.g >= lb.g ) : ( la.g == lb.g ) ) )
           ? 1 : 0 );
  // a stable label that may start a modulation (which it counts) does what
  // a label in the middle of a modulation does: the step of a continuation
  // by the same move, which lands in a label with fewer steps and no larger
  // counter, and the last step by the move of a modulation of one step,
  // with the same window, cost and range; and it may also stay or shut down.
  // Starting a downward modulation costs c^{s-}_{t+1} more than continuing
  // one, which is the offset, and its deep decrease is counted again, hence
  // a downward modulation that has had it is not dominated
  if( ( la.mode != 0 ) || ( la.lk != 0 ) ||
      ( ( nc > 1 ) && ( la.c + 1 > lb.c ) ) )
   return( 0 );
  if( lb.mode == 1 )
   return( 1 );
  if( lb.g )
   return( 0 );
  return( down_start_cost.empty() ? 1 : 2 );
  }

 /// true if no cost of a deep decrease is negative [see label_dominance()]
 bool deep_cost_nonneg( void ) const { return( f_deep_cost_nonneg ); }

 /// computes again whether no cost of a deep decrease is negative, after a
 /// change of deep_cost, and tells whether this has changed, in which case
 /// the dominations of the labels [see label_dominance()] have changed too
 bool update_deep_cost_sign( void ) {
  const bool nn = std::none_of( deep_cost.begin() , deep_cost.end() ,
                                []( double c ) { return( c < 0 ); } );
  const bool changed = ( nn != f_deep_cost_nonneg );
  f_deep_cost_nonneg = nn;
  return( changed );
  }

 /// the offset of the domination 2 of label_dominance() for the states of
 /// the instant \p t, i.e., \f$ c^{s-}_{t+1} \f$ (0 at the last instant,
 /// out of which no move is taken)
 double label_offset( Index t ) const {
  return( ( down_start_cost.empty() || ( t + 1 >= time_horizon ) ) ? 0.0
          : down_start_cost[ t + 1 ] );
  }

 /// the least cost of a move at \p t: the downward steps, possibly deep
 /// decreases or the first steps of a modulation, are the moves that cost
 /// something
 double min_move_cost( Index t ) const {
  const double cdn = down_cost.empty() ? 0.0 : down_cost[ t ];
  const double cdd = deep_cost.empty() ? 0.0 : deep_cost[ t ];
  const double csm = down_start_cost.empty() ? 0.0 : down_start_cost[ t ];
  return( std::min( { 0.0 , cdn , cdn + cdd , cdn + csm , cdn + csm + cdd ,
                      cdd } ) );
  }

 /// the cost at \p t of a move with tag \p tag [see on_moves()]: that of
 /// a downward step (TagDown), plus that of a deep decrease (TagDeep), plus
 /// that of a downward modulation if the step is its first one (TagDown and
 /// TagFirst)
 double tag_cost( Index t , int tag ) const {
  return( cost_of_tag( tag , down_cost.empty() ? 0.0 : down_cost[ t ] ,
                       deep_cost.empty() ? 0.0 : deep_cost[ t ] ,
                       down_start_cost.empty() ? 0.0
                                               : down_start_cost[ t ] ) );
  }

 /// the cost of a move with tag \p tag out of the costs \p cdn of a
 /// downward step, \p cdd of a deep decrease and \p csm of the first step
 /// of a downward modulation, the one formula of tag_cost() and on_moves()
 static double cost_of_tag( int tag , double cdn , double cdd , double csm ) {
  if( tag < 0 )
   return( 0 );
  return( ( ( tag & TagDown ) ? cdn + ( ( tag & TagFirst ) ? csm : 0.0 )
                             : 0.0 ) +
          ( ( tag & TagDeep ) ? cdd : 0.0 ) );
  }

/*--------------------------------------------------------------------------*/
 /// the moves out of an on-state with label \p lab at \p t - 1
 /** Appends to \p mv the moves out of an on-state with label \p lab at
  * \p t - 1 (for \p t == 0, out of the initial state), as in table (1) of
  * NuclearUnitRules.h. Each move is appended as the aggregate
  * { landing label , largest increase , largest decrease , cost ,
  * lowest landing power , highest landing power , tag } of the type MV;
  * the tag has the bit TagStep for a modulation step, TagDown for a
  * downward one, TagDeep for a deep decrease (one that is counted and paid)
  * and TagFirst for the first step of a modulation. \p ru and \p rd are
  * the ramps of the step
  * \f$ t - 1 \to t \f$, the full ramps of a modulation step and the ones
  * the window of a stable instant is intersected with. The fixed Variable
  * of the rules [see fix_mod] admit only the moves that agree with them,
  * a deep decrease fixed to 1 only the deep part of a split move. */

 template< class MV >
 void on_moves( Index t , Index lab , double ru , double rd ,
                std::vector< MV > & mv ) const {
  // ru and rd are the full ramps of the step, which are both the window of
  // a modulation step and the move of a step that is not the last one; the
  // cost of a move is that of its tag [see tag_cost()]
  const double cdn = down_cost.empty() ? 0.0 : down_cost[ t ];
  const double cdd = deep_cost.empty() ? 0.0 : deep_cost[ t ];
  const double csm = down_start_cost.empty() ? 0.0 : down_start_cost[ t ];
  const auto tcost = [ & ]( int tag ) {
   return( cost_of_tag( tag , cdn , cdd , csm ) );
   };
  const bool deep = ! deep_thr.empty();
  const Index B = mod_lockout();      // what a modulation leaves behind
  const bool newday = ( t + 1 < time_horizon ) && ( day( t + 1 ) != day( t ) );
  const bool newweek = ( t + 1 < time_horizon ) &&
                       ( week( t + 1 ) != week( t ) );

  const Label from = on_label( lab );
  // a downward modulation that has had its deep decrease has no other one
  const bool deep_had = deep_once_labels() && ( from.mode == 2 ) && from.g;

  // a fixed Variable of the operating rules admits only the moves that agree
  // with it: the bit TagStep of the tag of a move says that it is a
  // modulation step, TagDown that it goes downwards and TagDeep that it is a
  // deep decrease
  auto agree = [ & ]( const std::vector< signed char > & f , bool what ) {
   return( f.empty() || ( f[ t ] < 0 ) || ( ( f[ t ] > 0 ) == what ) );
   };
  const bool yes_deep = agree( fix_deep , true );
  const bool no_deep = agree( fix_deep , false );

  // the range of the output in each band: the bands only exist if the two
  // breakpoints are there, otherwise there is the one range of everything
  auto band_lo = [ & ]( Index b ) {
   return( bands.empty() || ( b == 0 ) ? - inf : bands[ b - 1 ] );
   };
  auto band_hi = [ & ]( Index b ) {
   return( bands.empty() || ( b + 1 >= nband ) ? inf : bands[ b ] );
   };

  // append the move landing in label to, whose landing power is restricted
  // to [ lo , hi ], splitting it for the deep decrease if its window reaches
  // a decrease of the deep-decrease gradient; a window whose decrease does
  // not exceed the gradient is not split, its deep part being a decrease
  // exactly equal to the gradient, which is not a deep decrease. The deep
  // part is otherwise the closure of the deep decreases, a decrease of at
  // least the gradient to at most the threshold, as in the rows (29)-(31)
  // and (70) of NuclearUnitBlock: a move on its boundary (a range reduced
  // to the threshold, a decrease equal to the gradient) is counted or not,
  // whichever is cheaper. The other two parts of the split are the whole
  // window landing at least at the threshold and a decrease of at most the
  // gradient landing at most at it, whose union is that of the decreases
  // to at least the threshold and of those of at most the gradient, and
  // which overlap at the threshold only
  auto emit = [ & ]( Label to , double w_up , double w_dn , int tag ,
                     double lo , double hi ) {
   if( newday )
    to.c = to.a = to.s = 0;
   if( newweek )
    to.w = 0;
   // the deep move counts one more deep decrease than the label before
   // canon(), which may zero the counter of the other moves; the rest of
   // the canonical form of the latter only keeps more labels apart
   const Index a0 = to.a;
   canon( to , t + 1 );
   if( ( ! agree( fix_mod , tag & TagStep ) ) ||
       ( ! agree( fix_down , tag & TagDown ) ) )
    return;
   if( ( ! deep ) || deep_had || ( ! may_be_deep( w_dn , deep_grad[ t ] ) ) ) {
    if( no_deep )
     mv.push_back( { on_code( to ) , w_up , w_dn , tcost( tag ) , lo , hi ,
                     tag } );
    return;
    }
   const double cost = tcost( tag );
   const double dg = deep_grad[ t ];
   const double th = deep_thr[ t ];
   const double wu_deep = std::min( w_up , - dg );
   // a decrease of at least the gradient to at most the threshold: deep
   if( yes_deep && ( ( deep_per_day < 0 ) ||
                     ( from.a < Index( deep_per_day ) ) ) ) {
    Label td = to;
    if( ( na > 1 ) && ( ! newday ) )
     td.a = a0 + 1;
    if( deep_once_labels() && ( td.mode == 2 ) )
     td.g = true;
    canon( td , t + 1 );
    mv.push_back( { on_code( td ) , wu_deep , w_dn , tcost( tag | TagDeep ) ,
                    lo , std::min( hi , th ) , tag | TagDeep } );
    }
   if( ! no_deep )
    return;
   // the whole window to at least the threshold
   mv.push_back( { on_code( to ) , w_up , w_dn , cost , std::max( lo , th ) ,
                   hi , tag } );
   // a decrease of at most the gradient (or an increase) to at most it
   if( w_up >= - dg - Eps )
    mv.push_back( { on_code( to ) , w_up , std::min( w_dn , dg ) , cost ,
                    lo , std::min( hi , th ) , tag } );
   };

  const bool can_count = ( mod_per_day < 0 ) ||
                         ( from.c < Index( mod_per_day ) );
  Label counted = from;
  if( nc > 1 )
   ++counted.c;

  // with the bands a modulation moves to an adjacent one, hence the two
  // directions never share a move, and the landing power of a stable
  // instant and of the last step of a modulation is that of a band
  const bool banded = ! bands.empty();
  const bool split = direction || banded;

  if( from.mode == 0 ) {                          // stable
   Label st = from;
   st.lk = from.lk ? from.lk - 1 : 0;
   emit( st , std::min( ru , mod_ramp_up[ t ] ) ,
         std::min( rd , mod_ramp_down[ t ] ) , 0 ,
         band_lo( from.b ) , band_hi( from.b ) );
   if( ( from.lk == 0 ) && can_count ) {          // start a modulation
    Label end = counted;
    end.mode = 0;
    end.lk = B;
    const bool can_up = ( ! banded ) || ( from.b + 1 < nband );
    const bool can_dn = ( ! banded ) || ( from.b > 0 );
    Label eu = end , ed = end;
    if( banded ) {
     eu.b = from.b + 1;
     ed.b = from.b ? from.b - 1 : 0;
     }
    const int up1 = TagStep | TagFirst , dn1 = up1 | TagDown;
    if( ! split )                                 // the two merged
     emit( end , ru , rd , up1 , - inf , inf );
    else {
     if( can_up )                                         // up, ends
      emit( eu , ru , 0.0 , up1 , band_lo( eu.b ) , band_hi( eu.b ) );
     if( can_dn )                                         // down, ends
      emit( ed , 0.0 , rd , dn1 , band_lo( ed.b ) , band_hi( ed.b ) );
     }
    if( f_max_mod_length > 1 ) {                  // up / down, continues
     // a step that is not the last one keeps the output in the band the
     // modulation starts from, which the label carries until it lands
     Label go = counted;
     go.lk = 1;
     if( can_up ) {
      go.mode = 1;
      emit( go , ru , - ru , up1 , band_lo( from.b ) , band_hi( from.b ) );
      }
     if( can_dn ) {
      go.mode = 2;
      emit( go , - rd , rd , dn1 , band_lo( from.b ) , band_hi( from.b ) );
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
  end.g = false;
  if( banded )
   end.b = ( from.mode == 1 ) ? from.b + 1 : ( from.b ? from.b - 1 : 0 );
  Label go = from;
  if( f_len_binds )
   ++go.lk;
  if( from.mode == 1 ) {                          // upward
   if( go.lk < f_max_mod_length )
    emit( go , ru , - ru , TagStep , band_lo( from.b ) , band_hi( from.b ) );
   emit( end , ru , 0.0 , TagStep , band_lo( end.b ) , band_hi( end.b ) );
   }
  else {                                          // downward
   const int dn = TagStep | TagDown;
   if( go.lk < f_max_mod_length )
    emit( go , - rd , rd , dn , band_lo( from.b ) , band_hi( from.b ) );
   emit( end , 0.0 , rd , dn , band_lo( end.b ) , band_hi( end.b ) );
   }
  }

/*--------------------------------------------------------------------------*/
 /// true if a Variable of the operating rules is fixed to 1 at t, which
 /// needs the unit on at t and not starting up at t
 bool on_forced( Index t ) const {
  auto one = [ t ]( const std::vector< signed char > & f ) {
   return( ( ! f.empty() ) && ( f[ t ] == 1 ) );
   };
  return( one( fix_mod ) || one( fix_down ) || one( fix_deep ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------------------- FIELDS -----------------------------------*/
/** @name The data of the rules
 *  Filled by whoever uses the rules from the NuclearUnitBlock [see its
 *  methods of the same name], after which finalize() is called.
 *  @{ */

 Index time_horizon{};                 ///< the time horizon
 Index mod_interval{ 2 };              ///< \f$ \tau^M \f$ (ModulationTime)
 int init_modulation{ 2 };             ///< \f$ \tau^M_0 \f$ (InitModulation)
 std::vector< double > mod_ramp_up;    ///< \f$ \Delta^{M+}_t \f$
 std::vector< double > mod_ramp_down;  ///< \f$ \Delta^{M-}_t \f$

 Index mod_length{ 1 };                ///< \f$ L^M \f$
 int mod_per_day{ -1 };                ///< \f$ N^M \f$, -1 if unlimited
 int deep_per_day{ -1 };               ///< \f$ N^{dd} \f$, -1 if unlimited
 int starts_per_day{ -1 };             ///< \f$ N^{su} \f$, -1 if unlimited
 Index day_length{ 0 };                ///< \f$ T^{day} \f$, 0 = horizon
 int starts_per_week{ -1 };            ///< \f$ N^{sw} \f$, -1 if unlimited
 Index week_length{ 0 };               ///< \f$ T^{wk} \f$, 0 = horizon
 Index min_up{ 0 };                    ///< \f$ \tau^+ \f$ (MinUpTime)
 Index min_down{ 0 };                  ///< \f$ \tau^- \f$ (MinDownTime)
 bool direction{ false };              ///< true if the direction matters
 std::vector< double > down_cost;      ///< \f$ c^-_t \f$ (empty = 0)
 std::vector< double > deep_thr;       ///< \f$ \tilde p_t \f$ (empty = none)
 std::vector< double > deep_grad;      ///< \f$ \tilde\Delta_t \f$
 std::vector< double > deep_cost;      ///< \f$ c^{dd}_t \f$ (empty = 0)
 /// \f$ c^{s-}_t \f$, the cost of a downward modulation (empty = 0)
 std::vector< double > down_start_cost;
 /// true if the deep decreases of a downward modulation are counted once
 bool deep_once{ false };

 /// \f$ \tau^v \f$, the instants of stability that begin with a start-up
 Index stab_start{};

 /// the two breakpoints that split the output into bands, empty if there
 /// are no bands [see NuclearUnitBlock::get_power_bands()]
 std::vector< double > bands;

 /// the value of an infinite power, that of the user of the rules
 double inf = std::numeric_limits< double >::infinity();

 /// the output at instant -1 of a unit on before the horizon, from which
 /// its first modulation may start [see len_binds()]; negative if the unit
 /// is off before the horizon
 double init_output{ -1 };

 /// the fixed Variable \f$ m_t \f$, \f$ d_t \f$ and \f$ \delta_t \f$ of the
 /// operating rules: -1 where free, 0 or 1 where fixed, empty if none of
 /// them is fixed
 std::vector< signed char > fix_mod;
 std::vector< signed char > fix_down;  ///< as fix_mod, for \f$ d_t \f$
 /// the same, for \f$ \delta_t \f$
 std::vector< signed char > fix_deep;

/** @} ---------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*-------------------------- PRIVATE METHODS -------------------------------*/

 /// the largest lockout of an off-label that a restart does not tell apart
 /// from 0, \f$ \max\{ \tau^v , 1 \} \f$ [see off_lockouts()]
 Index off_merged( void ) const {
  return( std::max( stab_start , Index( 1 ) ) );
  }

 /// the sizes of the parts of the labels from the data, after
 /// set_len_binds(): the (mode, lockout or steps) pairs, and the ranges of
 /// the counters that are limited

 void set_sizes( void ) {
  ncore = lockout_max() + 1 +
          ( deep_once_labels() ? 3 : 2 ) * ( f_max_mod_length - 1 );
  nc = ( mod_per_day >= 0 ) ? Index( mod_per_day ) + 1 : 1;
  na = ( ( ! deep_thr.empty() ) && ( deep_per_day >= 0 ) )
       ? Index( deep_per_day ) + 1 : 1;
  nv = ( starts_per_day >= 0 ) ? Index( starts_per_day ) + 1 : 1;
  nw = ( starts_per_week >= 0 ) ? Index( starts_per_week ) + 1 : 1;
  nband = bands.empty() ? 1 : 3;
  ncount = nband * nc * na * nv * nw;
  update_deep_cost_sign();
  // the on-labels decoded once, if they are not too many, so that the
  // methods that read them (the moves, the domination) only look them up
  f_on_dec.clear();
  if( on_labels() <= MAX_DECODED )
   for( Index lab = 0 ; lab < on_labels() ; ++lab )
    f_on_dec.push_back( decode_on( lab ) );
  set_stable_deep();
  }

 /// whether the window of a stable instant reaches a deep decrease
 /// somewhere: its decrease is at most the modulation ramp down, and one
 /// exactly equal to the gradient is not split [see on_moves()]; a fixing
 /// cannot add a deep decrease
 void set_stable_deep( void ) {
  f_stable_deep = false;
  if( ! deep_thr.empty() )
   for( Index t = 0 ; t < time_horizon ; ++t )
    if( may_be_deep( mod_ramp_down[ t ] , deep_grad[ t ] ) ) {
     f_stable_deep = true;
     break;
     }
  }

 /// whether \f$ L^M \f$ may bind [see len_binds()], out of the bounds
 /// \p pmin, \p pmax and the ramps \p ru, \p rd, hence f_max_mod_length:
 /// mod_length, or 2 if it cannot bind
 template< class V1 , class V2 , class V3 , class V4 >
 void set_len_binds( const V1 & pmin , const V2 & pmax , const V3 & ru ,
                     const V4 & rd ) {
  f_len_binds = len_binds_for( init_output , pmin , pmax , ru , rd );
  f_max_mod_length = f_len_binds ? std::max( mod_length , Index( 1 ) ) : 2;
  }

/*-------------------------- PRIVATE FIELDS --------------------------------*/
/** @name The sizes of the labels [see finalize()]
 *  @{ */

 Index ncore{ 2 };   ///< number of (mode, lockout or steps) pairs
 Index nc{ 1 };      ///< range of the counter of the modulations
 Index na{ 1 };      ///< range of the counter of the deep decreases
 Index nv{ 1 };      ///< range of the counter of the start-ups
 Index nw{ 1 };      ///< range of the counter of the start-ups of the week
 /// the \f$ L^M \f$ of the labels: mod_length, or 2 if it cannot bind
 Index f_max_mod_length{ 1 };
 bool f_len_binds{ true };  ///< whether \f$ L^M \f$ may bind
 Index nband{ 1 };   ///< the number of bands: 3 with the breakpoints, 1 not
 Index ncount{ 1 };  ///< nband * nc * na * nv * nw
 /// whether a stable instant may have a deep decrease [see canon()]
 bool f_stable_deep{ true };
 /// true if no cost of a deep decrease is negative [see label_dominance()]
 bool f_deep_cost_nonneg{ true };
 /// the most on-labels that finalize() decodes in f_on_dec
 static constexpr Index MAX_DECODED = 1 << 18;
 /// the on-labels decoded [see on_label()], empty if they are too many
 std::vector< Label > f_on_dec;

/** @} ---------------------------------------------------------------------*/

 };  // end( class( NuclearRules ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* NuclearRules.h included */

/*--------------------------------------------------------------------------*/
/*------------------------- End File NuclearRules.h ------------------------*/
/*--------------------------------------------------------------------------*/
