/*--------------------------------------------------------------------------*/
/*--------------------- File ThermalUnitExtDPSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of ThermalUnitExtDPSolver: a hybrid DP solver for the
 * single Unit Commitment problem in which the on-side of the graph keeps
 * the multi-layer \f$ \tau \f$-counter of Wuijts et al. (2021) while the
 * off-side is collapsed to a single layer and the min-down-time
 * constraint is enforced by a "long" arc that jumps \f$ M_{down} \f$
 * instants ahead.
 *
 * The ON layer stores convex piecewise quadratic functions
 * \f$ F^\tau_t \f$: the sliding minimum and domain clamping follow the
 * standard Frangioni-Gentile three-case analysis. The OFF layer stores
 * two scalars per time step (c_off_ready[t], c_off_any[t]) plus the
 * auxiliary sequence v_shutdown[t] (cost of a schedule on through t plus
 * the shutdown cost, ready to feed the long shutdown arc).
 *
 * Every state carries a label, a small integer recording the extra history
 * a unit derived from ThermalUnitBlock needs for its own temporal
 * constraints (none for a thermal unit, whose states all have label 0; the
 * modulation lockout for a nuclear unit, see NuclearUnitExtDPSolver). The
 * DP only asks the label methods which moves leave an on-state and how the
 * label evolves, so the same recurrences serve every unit.
 *
 * Data loading, the piecewise-quadratic machinery and the reserve model are
 * shared with ThermalUnitDPSolver through the base class
 * ThermalUnitDPSolverBase.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

// If TUEDPS_PROFILE > 0, compute() accumulates per-phase wall time
// (run_DP / build_solution) into static counters and prints a cumulative
// summary to cerr at each call. Temporary instrumentation: keep at 0.
// Defined BEFORE the header include so the profiling counters at the end
// of ThermalUnitDPSolverBase.h (under #if TUEDPS_PROFILE) get a single
// shared definition across the two translation units.
#define TUEDPS_PROFILE 0

#include "ThermalUnitExtDPSolver.h"

#include "ThermalUnitBlock.h"

#include <mutex>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>

#if TUEDPS_PROFILE
 #include <chrono>
 #include <iostream>
#endif

// diagnostic environment switches are read only when profiling is compiled
// in; in production every switch is off and the default path is taken
#if TUEDPS_PROFILE
 #include <cstdlib>
 #define TUEDPS_ENV( n ) std::getenv( n )
#else
 #define TUEDPS_ENV( n ) ( static_cast< const char * >( nullptr ) )
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( ThermalUnitExtDPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------------- Solver INTERFACE -----------------------------*/
/*--------------------------------------------------------------------------*/

// Main entry point of the Solver interface. The computation is organised
// in two stages (forward DP, backtracking) so that repeated calls with no
// intervening Modifications short-circuit on the cached state. Before
// touching the state we drain the Modification queue: any Modification
// that invalidates the cached DP resets stage back to start, forcing the
// relevant stages to re-run. Returns kOK when a feasible solution was
// found, kInfeasible when even the "unit off for the whole horizon"
// schedule is infeasible (should not happen under standard inputs).

int ThermalUnitExtDPSolver::compute( bool changedvars )
{
 // the mutex is released however compute() ends, a throw included
 std::lock_guard< Solver > guard( *this );

 process_modifications();

#if TUEDPS_PROFILE
 static double t_dp = 0 , t_bs = 0;
 static unsigned long n_dp = 0 , n_bs = 0 , n_call = 0;
 using clk = std::chrono::steady_clock;
 auto tic = clk::now();
 if( stage < dp_OK ) {
  static const long REP = TUEDPS_ENV( "TUEDPS_REPEAT" )
                          ? std::atol( TUEDPS_ENV( "TUEDPS_REPEAT" ) ) : 1;
  for( long r = 1 ; r < REP ; ++r ) {  // extra reps for profiling
   run_DP();
   stage = start;
   }
  run_DP();
  t_dp += std::chrono::duration< double >( clk::now() - tic ).count() / REP;
  ++n_dp;
  tic = clk::now();
  }
 if( stage < sol_OK ) {
  build_solution();
  t_bs += std::chrono::duration< double >( clk::now() - tic ).count(); ++n_bs;
  }
 ++n_call;
 std::cerr << "TUEDPS_PROF n=" << time_horizon << " calls=" << n_call
           << " run_DP=" << t_dp << "s/" << n_dp
           << " build_solution=" << t_bs << "s/" << n_bs
           << " | smc=" << g_smc << " gmin=" << g_gmin << " node=" << g_node
           << " Favg=" << ( g_smc ? double( g_Fsum ) / g_smc : 0 )
           << " Fmax=" << g_Fmax
           << " gmin/smc=" << ( g_smc ? double( g_gmin ) / g_smc : 0 )
           << " node/smc=" << ( g_smc ? double( g_node ) / g_smc : 0 )
           << " pcs/smc=" << ( g_smc ? double( g_pieces ) / g_smc : 0 )
           << " | BITE smc_bite%="
           << ( g_smc ? 100.0 * g_smc_bite / g_smc : 0 )
           << " gmin_bite%=" << ( g_gmin ? 100.0 * g_gmin_bite / g_gmin : 0 )
           << " fast/node%=" << ( g_node ? 100.0 * g_fast / g_node : 0 )
           << " | PARAM calls=" << g_param_calls << " bad=" << g_param_bad
           << " maxdev(vsTrue)=" << g_param_maxdev
           << " oracle_maxdev(vsTrue)=" << g_param_ormaxdev
           << " gmin_maxdev(vsTrue)=" << g_gmin_maxdev
           << " pcs/call="
           << ( g_param_calls ? double( g_param_pcs ) / g_param_calls : 0 )
           << std::endl;
#else
 if( stage < dp_OK )
  run_DP();

 if( stage < sol_OK )
  build_solution();
#endif

 assert( stage == sol_OK );
 return( f_best_cost >= TUEDPINF ? int( kInfeasible ) : int( kOK ) );
 }

// NOTE: the reserve model (reserve_alloc / build_reserve_discount /
// add_pwq / ...) and the piecewise-quadratic machinery are implemented
// in the base class ThermalUnitDPSolverBase
// (see ThermalUnitDPSolverBase.cpp).

/*--------------------------------------------------------------------------*/
/*---------------------- PARAMETER LOADING ---------------------------------*/
/*--------------------------------------------------------------------------*/

// Copy every parameter of the ThermalUnitBlock that the DP will need into
// local fields of this Solver. Everything is fetched in one batch under a
// read-lock of the Block so as to get a consistent snapshot. Vectors that
// the Block exposes as "possibly empty" (meaning the default value should
// be used) or "possibly of size 1" (meaning the scalar should be
// broadcast across the whole horizon) go through retrieve_term() for the
// broadcast. A unit with a ReferenceSchedule, whose Objective has a term
// the DP does not represent, aborts loading rather than being solved
// without it [see ThermalUnitDPSolverBase::load_common_parameters()].

void ThermalUnitExtDPSolver::load_parameters( void )
{
 m_ldom_g.clear();     // the labels may change
 load_common_parameters();

 // reset output buffers and pipeline state
 P.assign( time_horizon , 0 );
 U.assign( time_horizon , false );
 U_lab.assign( time_horizon , 0 );
 U_move.assign( time_horizon , -1 );
 stage = start;
 f_solved = false;
 f_best_cost = TUEDPINF;
 f_prev_ok = false;    // the data have changed: the last schedule is stale

 }  // end( ThermalUnitExtDPSolver::load_parameters )

/*--------------------------------------------------------------------------*/

void ThermalUnitExtDPSolver::invalidate( change_kind what )
{
 // the DP is run again from scratch; the schedule of the previous run, for
 // its bounding, survives a change of the costs only [see run_DP()]
 stage = start;
 if( what == eHistory )
  f_prev_ok = false;

 }  // end( ThermalUnitExtDPSolver::invalidate )

/*--------------------------------------------------------------------------*/

// NOTE: retrieve_term(), the piecewise-quadratic helpers (eval /
// argmin_piece / min_over / shift_by / add_quadratic / clamp_domain /
// add_pwq / is_dominated_by / sliding_min) and the reserve model
// (reserve_alloc / reserve_alloc_band / reserve_reward /
// build_reserve_discount / sliding_min_corr / reserve_corr_argmin) are
// implemented in the base class ThermalUnitDPSolverBase
// (ThermalUnitDPSolverBase.cpp).

/*--------------------------------------------------------------------------*/

double ThermalUnitExtDPSolver::eval_allon_cost(
                                    const std::vector< double > & P ) const
{
 double c = 0;
 const Index N = P.size();
 for( Index t = 0 ; t < N ; ++t ) {
  c += ( quad_term[ t ] * P[ t ] + linear_term[ t ] ) * P[ t ] +
       const_term[ t ];
  const double A = std::min( P[ t ] - min_power[ t ] ,
                             max_power[ t ] - P[ t ] );
  double H = ( A > 0 ) ? A : 0;   // t=0: capacity band (no in-horizon ramp)
  if( t > 0 ) {
   const double d = P[ t ] - P[ t - 1 ];
   double B = std::min( delta_ramp_up[ t ] - d ,
                        delta_ramp_down[ t ] + d );
   if( B < 0 )
    B = 0;
   H = ( A > 0 ) ? std::min( A , B ) : 0;
   }
  c += reserve_reward( t , P[ t ] , H );
  }
 return( c );
 }

/*--------------------------------------------------------------------------*/

std::vector< double > ThermalUnitExtDPSolver::ff_at_traj(
                                    const std::vector< double > & P ) const
{
 std::vector< double > tr( P.size() , TUEDPINF );
 for( Index t = 0 ; ( t < P.size() ) && ( t < f_F.size() ) ; ++t ) {
  double best = TUEDPINF;
  for( const auto & F : f_F[ t ] )
   for( const auto & pc : F )
    if( ( P[ t ] >= pc.left - 1e-9 ) && ( P[ t ] <= pc.right + 1e-9 ) ) {
     const double v = eval_piece( pc , P[ t ] );
     if( v < best )
      best = v;
     break;
     }
  tr[ t ] = best;
  }
 return( tr );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitExtDPSolver::dump_states_at( Index t , double p ) const
{
 std::cerr.precision( 10 );
 std::cerr << "STATES t=" << t << " p=" << p << " (#states="
           << f_F[ t ].size() << "):";
 for( std::size_t i = 0 ; i < f_F[ t ].size() ; ++i ) {
  const PQFun & F = f_F[ t ][ i ];
  double v = TUEDPINF;
  for( const auto & pc : F )
   if( ( p >= pc.left - 1e-9 ) && ( p <= pc.right + 1e-9 ) ) {
    v = eval_piece( pc , p );
    break;
    }
  std::cerr << "\n  tau=" << f_tau[ t ][ i ] << " dom=["
            << F.front().left << "," << F.back().right << "] npc="
            << F.size() << " v(p)="
            << ( v >= TUEDPINF ? std::string( "INF/uncovered" )
                               : std::to_string( v ) );
  }
 std::cerr << "\n";
 }

/*--------------------------------------------------------------------------*/
/*----------------------- THE BOUND OF THE COMPLETION ----------------------*/
/*--------------------------------------------------------------------------*/

// The cost-to-go of the relaxation of the file comment, which keeps the
// commitment with its minimum up and down times, its start-up and shut-down
// costs and its fixings, an instant on costing the least cost of being on
// there (the reward of the reserves on the whole band included) and an
// instant off 0. R[ k ] is the least cost of the instants after k of a
// schedule on at k that may shut down after k, O[ k ] that of a schedule off
// at k that may start up at k + 1; both are computed backwards, R[ k ] and
// O[ k ] needing only the values at the instants after k.

void ThermalUnitExtDPSolver::prepare_completion_bound(
 const std::vector< PQFun > & disc , const std::vector< double > & qd )
{
 const Index n = time_horizon;
 const Index mut = std::max( min_up_time   , Index( 1 ) );
 const Index mdt = std::max( min_down_time , Index( 1 ) );
 const auto fixed_on = [ & ]( Index s ) {
  return( f_has_fixings && ( nxt_on[ s ] == s ) );
  };
 // no instant of [ a , b ] is fixed on
 const auto free_off = [ & ]( Index a , Index b ) {
  return( ( ! f_has_fixings ) || ( nxt_on[ a ] > b ) );
  };

 // the least cost of being on at each instant, + INF if it cannot be on
 std::vector< double > on( n , TUEDPINF );
 std::vector< double > onmag( n , 0.0 );   // the terms of on[ s ]
 double mag = 0;   // the sum of the absolute values of all the terms
 for( Index s = 0 ; s < n ; ++s ) {
  if( f_has_fixings && ( nxt_off[ s ] == s ) )
   continue;
  PQFun G{ { quad_term[ s ] , linear_term[ s ] , const_term[ s ] + qd[ s ] ,
             min_power[ s ] , max_power[ s ] } };
  add_pwq( G , disc[ s ] );
  const double m = min_over( G , min_power[ s ] , max_power[ s ] ).first;
  if( m < TUEDPINF ) {
   const double mc = std::min( 0.0 , min_move_cost( s ) );
   on[ s ] = m + mc;
   // the minimum is rounded by a few machine epsilons times the terms of
   // G, which may be much larger than the minimum [see coef_mag()]
   onmag[ s ] = coef_mag( G ) + std::abs( mc );
   }
  }
 f_ctg_ps.assign( n + 1 , 0.0 );
 f_ctg_blk.assign( n + 1 , n );
 for( Index s = 0 ; s < n ; ++s ) {
  const bool can = on[ s ] < TUEDPINF;
  f_ctg_ps[ s + 1 ] = f_ctg_ps[ s ] + ( can ? on[ s ] : 0.0 );
  mag += ( can ? onmag[ s ] : 0.0 ) +
         ( startup_costs.empty() ? 0.0 : std::abs( startup_costs[ s ] ) ) +
         ( shutdown_costs.empty() ? 0.0 : std::abs( shutdown_costs[ s ] ) );
  }
 for( Index s = n ; s-- > 0 ; )
  f_ctg_blk[ s ] = ( on[ s ] < TUEDPINF ) ? f_ctg_blk[ s + 1 ] : s;

 // each value is a sum of at most 2 n + 2 terms out of those counted in
 // mag, each rounded by at most a few machine epsilons times its term
 f_ctg_eps = 4.0 * ( n + 1 ) * std::numeric_limits< double >::epsilon() *
             mag;

 // the sum of the costs of being on at a + 1 , ... , b, + INF if one of
 // these instants cannot be on
 const auto run = [ & ]( Index a , Index b ) {
  if( f_ctg_blk[ a + 1 ] <= b )
   return( TUEDPINF );
  return( f_ctg_ps[ b + 1 ] - f_ctg_ps[ a + 1 ] );
  };

 f_ctg_R.assign( n , 0.0 );
 std::vector< double > O( n , 0.0 );
 for( Index k = n - 1 ; k-- > 0 ; ) {
  // on at k: stay on at k + 1, or shut down, off at k + 1 , ... , k + mdt
  const Index ko = std::min( k + mdt , n - 1 );
  double sd = TUEDPINF;
  if( free_off( k + 1 , ko ) )
   sd = ( shutdown_costs.empty() ? 0.0 : shutdown_costs[ k + 1 ] ) +
        ( k + mdt <= n - 1 ? O[ k + mdt ] : 0.0 );
  f_ctg_R[ k ] = std::min( on[ k + 1 ] + f_ctg_R[ k + 1 ] , sd );
  // off at k: stay off at k + 1, or start up at k + 1 and stay on until
  // e = k + mut, the end of the minimum up time (or of the horizon)
  const Index e = std::min( k + mut , n - 1 );
  const double su = on[ k + 1 ] + run( k + 1 , e ) + f_ctg_R[ e ] +
                    ( startup_costs.empty() ? 0.0 : startup_costs[ k + 1 ] );
  O[ k ] = std::min( fixed_on( k + 1 ) ? TUEDPINF : O[ k + 1 ] , su );
  }
 }

/*--------------------------------------------------------------------------*/

bool ThermalUnitExtDPSolver::completion_bound( Index t , Index tau ,
                                               Index , const PQFun & ,
                                               const OnSlot & m ,
                                               double lev ) const
{
 const Index n = time_horizon;
 if( ( f_ctg_R.size() != n ) || ( t >= n ) )
  return( true );
 // the run stays on until it reaches the minimum up time
 const Index mut = std::max( min_up_time , Index( 1 ) );
 const Index k = std::min( t + ( tau < mut ? mut - tau : 0 ) , n - 1 );
 if( f_ctg_blk[ t + 1 ] <= k )
  return( false );
 const double L = f_ctg_ps[ k + 1 ] - f_ctg_ps[ t + 1 ] + f_ctg_R[ k ];
 return( m.min_val + L - f_ctg_eps <= lev );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- CORE DP ----------------------------------------*/
/*--------------------------------------------------------------------------*/

// Forward dynamic programming on the hybrid "multi-layer ON / single-layer
// OFF" state space, each state carrying a label (see on_moves() and the
// other label methods; a thermal unit has the single label 0). At each time
// t we maintain:
//
//  - a *sparse* list of surviving F^{tau,lab}_t value functions (parallel
//    vectors f_F[t], f_tau[t], f_on[t], f_link[t]); these are the ON-side
//    states not yet proven irrelevant by the domination pruning;
//  - the OFF-side values c_off_ready[t * E + e] (ready to restart, label e)
//    and c_off_any[t] (regardless of duration and label), plus their
//    back-pointers;
//  - v_shutdown[t * E + e] and its witness: the cost of arriving at the
//    "long shutdown arc" at the end of t with label e.
//
// At t = 0 the relevant states are seeded from the initial condition of the
// unit (init_up_down_time): the on-states reached from the initial power by
// the moves out of init_label() if the unit was already on, or a restart
// plus the initial off-trail contribution to the OFF-side values if it was
// off long enough.
//
// For t >= 1 the recurrence is:
//  - c_off_any[t] = min( c_off_any[t-1] , min_e v_shutdown[t-1][e] );
//  - c_off_ready[t][e] = min over the ways of being ready at t with label e:
//    stay ready from t-1 (label idle_label( t , e' , 1 ) == e), the long
//    shutdown arc from t - mdt (label idle_label( t - mdt + 1 , e' , mdt )
//    == e), and the initial off trail (label
//    idle_label( 0 , shut_label( 0 , init_label() ) , t + 1 ) == e);
//  - new F^{1,lab}_t built from c_off_ready[t-1][e] with
//    start_label( t , e ) == lab (restart arc);
//  - new F^{tau+1,lab}_t built from each surviving F^{tau,lab'}_{t-1} and
//    each move out of lab' via sliding_min_corr + add_quadratic;
//  - prune the new list (pairwise domination check);
//  - finally v_shutdown[t][e] is the min over surviving tau >= mut of
//    F^{tau,lab}_t(p) restricted to [P, SD_{t+1}], with
//    shut_label( t , lab ) == e.
//
// The pruning is the key to speed: without it the number of F entries grows
// ~ n per time step, making the DP O(n^2) overall; with it the surviving set
// stays O(1) in practice (Wuijts reports k <= 5 on the benchmark instances),
// bringing the DP down to O(n).

void ThermalUnitExtDPSolver::run_DP( void )
{
 f_stats = DPStats();
 if( time_horizon == 0 ) {
  f_best_cost = 0;
  stage = dp_OK;
  return;
  }

 // read the current fixed status of the Variable: the commitment fixings
 // kill the incompatible DP states below, any other fixing makes
 // load_fixings() throw
 load_fixings();
 const auto fixed_on = [ & ]( Index t ) {
  return( f_has_fixings && ( nxt_on[ t ] == t ) );
  };
 const auto fixed_off = [ & ]( Index t ) {
  return( f_has_fixings && ( nxt_off[ t ] == t ) );
  };

 const Index n = time_horizon;
 const Index E = std::max( off_labels() , Index( 1 ) );  // off labels
 const Index NL = std::max( on_labels() , Index( 1 ) );  // on labels
 const Index l0 = init_label();
 // the label of the initial state read as an off-state: the on-state of a
 // unit that was on shuts down with shut_label(), while the one of a unit
 // that was off is the off-state it would have after a shut-down, the two
 // codes being different in general
 const Index e0 = shut_label( 0 , l0 );

 // initialise all the per-time-step state vectors to empty / +INF.
 // recycle the previous solve's PQFun buffers into the pool first, then
 // empty the per-step lists keeping their outer-vector capacity
 for( auto & ft : f_F )
  for( auto & f : ft )
   pool_give( f );
 f_F   .resize( n );
 f_tau .resize( n );
 f_on  .resize( n );
 f_link.resize( n );
 for( auto & v : f_F    ) v.clear();
 for( auto & v : f_tau  ) v.clear();
 for( auto & v : f_on   ) v.clear();
 for( auto & v : f_link ) v.clear();
 c_off_ready    .assign( n * E , TUEDPINF );
 c_off_any      .assign( n , TUEDPINF );
 v_shutdown     .assign( n * E , TUEDPINF );
 v_shutdown_tau .assign( n * E , 0 );
 v_shutdown_p   .assign( n * E , 0.0 );
 v_shutdown_link.assign( n * E , OnLink{ 0 , BAD , 0 , -1 , 0.0 , 0.0 } );
 f_ready_pred   .assign( n * E , -1 );
 f_ready_lab    .assign( n * E , 0 );
 f_any_pred     .assign( n , -1 );
 f_any_lab      .assign( n , 0 );

 // mut / mdt: at least 1, since shut-down and re-start cannot happen in
 // the same instant regardless of the values coming from the Block
 const Index mut = std::max( min_up_time   , Index( 1 ) );
 const Index mdt = std::max( min_down_time , Index( 1 ) );

 // whether the unit (if on at the initial state) is still inside a start-up
 // or shut-down trajectory at t = 0 and so cannot have been shut down for
 // free at the end of t = -1: it must stay on for at least t = 0. This
 // forbids both the off-at-0 seeding *and* the "free pre-horizon shutdown"
 // init-ready term of the off-side recurrence. See the t = 0 seeding below.
 const bool startup_in_progress =
  has_ramp_up && ( initial_power < min_power[ 0 ] - 1e-9 );
 const bool shutdown_in_progress =
  ( n > 0 ) && ( initial_power > bound_down[ 0 ] + 1e-9 );

 // precompute the per-period reserve discount g_t(p): the effective cost
 // the DP minimises is f_t + g_t, so g_t is added wherever f_t is. Empty
 // (no-op) unless some reserve price is negative, so the energy-only
 // path is unchanged. The interior discount (cap = max_power) is used at
 // every on->on step, and the start-up discount (cap = bound_on) at the
 // off->on step: the reserve band at a start-up period must fit under
 // the start-up cap bound_on, not the full max_power (the boundary
 // correction). The shut-down variant (cap = bound_down) is built on the
 // fly in compute_v_shutdown, where the actual shut-down cap is known [see
 // build_reserve_discounts()]
 build_reserve_discounts();

 // at instant 0 of a unit on before the horizon the reserve is also bounded
 // by the ramps of the move from InitialPower, as the deliverability rows
 // of ThermalUnitBlock at 0 say: its discount replaces eff_disc[ 0 ] for
 // the on-run that continues from before the horizon
 const PQFun disc0 = ( ( n > 0 ) && ( init_up_down_time > 0 ) &&
                       ( ! eff_disc[ 0 ].empty() ) ) ?
                     initial_reserve_discount( max_power[ 0 ] ) : PQFun();

 // the reactive on-increment reactive_delta [see fill_reactive_delta()] is
 // a constant folded into const_term at each on-period site below

 // bounding: a state that no completion can take below a feasible schedule
 // is useless. f_lbsuf[ t ] is a lower bound on the cost of the instants
 // t + 1 , ... , n - 1 of any schedule: each instant costs at least the
 // smaller of 0 (off) and the least cost of being on there, the reward of
 // the reserves on the whole band, a negative start-up, shut-down or move
 // cost included. The feasible schedules are those that leave a state at t
 // and stay off (cost c^{any}_t, if no instant after t is fixed on) or stay
 // on at the same output to the end (if can_hold(), no instant after t is
 // fixed off and the output is within the bounds of all of them): the cost
 // of the latter is F( p ) plus the quadratic h_t( p ) whose coefficients
 // are the sums of those of the instants after t, the reward of the reserves
 // left out (it is not positive), and the best of these is f_ub
 f_lbsuf.assign( n , 0.0 );
 f_hold.assign( n , { 0.0 , 0.0 , 0.0 , - TUEDPINF , TUEDPINF } );
 for( Index t = n - 1 ; t-- > 0 ; ) {
  const Index s = t + 1;
  PQFun G{ { quad_term[ s ] , linear_term[ s ] ,
             const_term[ s ] + reactive_delta[ s ] ,
             min_power[ s ] , max_power[ s ] } };
  add_pwq( G , eff_disc[ s ] );
  double m = ( min_power[ s ] <= max_power[ s ] + 1e-12 ) ?
             min_over( G , min_power[ s ] , max_power[ s ] ).first : TUEDPINF;
  if( m < TUEDPINF )
   m += std::min( 0.0 , startup_costs.empty() ? 0.0 : startup_costs[ s ] ) +
        std::min( 0.0 , min_move_cost( s ) );
  double lb = std::min( 0.0 , m ) +
              std::min( 0.0 , shutdown_costs.empty() ? 0.0
                                                     : shutdown_costs[ s ] );
  f_lbsuf[ t ] = f_lbsuf[ s ] + lb;
  const auto & h = f_hold[ s ];
  const bool last = ( s == n - 1 );
  f_hold[ t ] = { ( last ? 0.0 : h.alfa ) + quad_term[ s ] ,
                  ( last ? 0.0 : h.beta ) + linear_term[ s ] ,
                  ( last ? 0.0 : h.gamma ) + const_term[ s ] +
                  reactive_delta[ s ] ,
                  std::max( last ? - TUEDPINF : h.left , min_power[ s ] ) ,
                  std::min( last ? TUEDPINF : h.right , max_power[ s ] ) };
  }
 bool cb_ready = false;
 double f_ub = TUEDPINF;
 // the cost-to-go of build_ramp_ctg(), computed at the first instant with
 // more than 4 on-states to bound (none of the intervals for the tent of the
 // reserve band, which would cost more than the states they remove)
 f_wctg.clear();
 f_lwctg.clear();
 bool w_ready = false;
 // the schedule of the last run is still feasible if only the costs have
 // changed since [see guts_of_process_modifications()]: its cost at the
 // current costs, the reward of the reserves left out (it is not
 // positive), bounds the optimal value from above; a shut-down at 0 is
 // charged no less than 0, which only weakens the bound
 if( f_prev_ok && ( f_prev_U.size() == n ) ) {
  double v = 0;
  bool on = init_up_down_time > 0;
  for( Index t = 0 ; t < n ; ++t ) {
   if( f_prev_U[ t ] ) {
    const double p = f_prev_P[ t ];
    v += ( quad_term[ t ] * p + linear_term[ t ] ) * p + const_term[ t ] +
         reactive_delta[ t ] + tag_cost( t , f_prev_move[ t ] );
    if( ( ! on ) && ( ! startup_costs.empty() ) )
     v += startup_costs[ t ];
    }
   else
    if( on && ( ! shutdown_costs.empty() ) )
     v += t ? shutdown_costs[ t ] : std::max( 0.0 , shutdown_costs[ t ] );
   on = f_prev_U[ t ];
   }
  f_ub = v;
  }
 // the off-trail of t can be completed by staying off
 const auto off_ub = [ & ]( Index t ) {
  if( ( t + 1 < n ) && f_has_fixings && ( nxt_on[ t + 1 ] < n ) )
   return;
  f_ub = std::min( f_ub , c_off_any[ t ] );
  };
 // the states at t can be completed by holding their output
 const auto hold_ub = [ & ]( Index t , const std::vector< PQFun > & v_F ,
                             const std::vector< OnLink > & v_link ) {
  if( t + 1 >= n ) return;
  if( f_has_fixings && ( nxt_off[ t + 1 ] < n ) ) return;
  const auto & h = f_hold[ t ];
  if( h.left > h.right + 1e-12 ) return;
  for( std::size_t i = 0 ; i < v_F.size() ; ++i ) {
   if( ! can_hold( t , v_link[ i ].lab ) ) continue;
   for( const auto & pc : v_F[ i ] ) {
    const double l = std::max( pc.left , h.left );
    const double r = std::min( pc.right , h.right );
    if( l > r + 1e-12 ) continue;
    const PieceQuad q{ pc.alfa + h.alfa , pc.beta + h.beta ,
                       pc.gamma + h.gamma , l , std::max( l , r ) };
    f_ub = std::min( f_ub , eval_piece( q , argmin_piece( q ) ) );
    }
   }
  };
 // remove the states whose minimum plus f_lbsuf[ t ], or plus the bound of
 // completion_bound() that depends on the run-length, exceeds f_ub, up to a
 // relative tolerance, and those for which F + W^on_t does; the domain of
 // the others is cut to the sublevel set of F + W^on_t, an interval
 const auto bound = [ & ]( Index t , std::vector< PQFun > & v_F ,
                           std::vector< Index > & v_tau ,
                           std::vector< OnSlot > & v_on ,
                           std::vector< OnLink > & v_link ) {
  if( f_ub >= TUEDPINF ) return;
  const double lev = f_ub + 1e-9 * std::max( 1.0 , std::abs( f_ub ) ) -
                     f_lbsuf[ t ];
  std::size_t out = 0;
  const double ulev = lev + f_lbsuf[ t ];
  if( ( ! cb_ready ) && ( v_F.size() > completion_bound_after() ) ) {
   prepare_completion_bound( eff_disc , reactive_delta );
   cb_ready = true;
   }
  if( ( ! w_ready ) && ( v_F.size() > 4 ) ) {
   build_ramp_ctg( 0 );
   if( has_labels() )   // and the one per label, which keeps the rules
    build_ramp_ctg( 0 , true );
   w_ready = true;
   }
  const bool wb = ( ! f_wctg.empty() ) && ( t + 1 < n );
  const double wlev = ulev + f_wctg_eps;
  const bool lw = has_labels() && ( ! f_lwctg.empty() ) && ( t + 1 < n );
  const double lwlev = ulev + f_lwctg_eps;
  const Index NL = std::max( on_labels() , Index( 1 ) );
  for( std::size_t i = 0 ; i < v_F.size() ; ++i ) {
   bool drop = ( v_on[ i ].min_val > lev ) ||
               ( cb_ready &&
                 ( ! completion_bound( t , v_tau[ i ] , v_link[ i ].lab ,
                                       v_F[ i ] , v_on[ i ] , ulev ) ) );
   if( ( ! drop ) && wb ) {
    double a , b;
    const double m = min_sum( v_F[ i ] , f_wctg[ t ] , wlev , a , b );
    if( m > wlev )
     drop = true;
    else
     if( ( b - a > 1e-9 ) &&
         ( ( a > v_F[ i ].front().left + 1e-9 ) ||
           ( b < v_F[ i ].back().right - 1e-9 ) ) ) {
      clamp_domain( v_F[ i ] , a , b );
      const auto vp = min_over( v_F[ i ] , a , b );
      v_on[ i ] = { vp.first , vp.second };
      ++f_stats.trimmed;
      }
    }
   if( ( ! drop ) && lw ) {   // the same with W^on_t of the label
    const PQFun & Wl = f_lwctg[ std::size_t( t ) * NL + v_link[ i ].lab ];
    double a , b;
    const double m = Wl.empty() ? TUEDPINF
                                : min_sum( v_F[ i ] , Wl , lwlev , a , b );
    if( m > lwlev )
     drop = true;
    else
     if( ( b - a > 1e-9 ) &&
         ( ( a > v_F[ i ].front().left + 1e-9 ) ||
           ( b < v_F[ i ].back().right - 1e-9 ) ) ) {
      clamp_domain( v_F[ i ] , a , b );
      const auto vp = min_over( v_F[ i ] , a , b );
      v_on[ i ] = { vp.first , vp.second };
      ++f_stats.trimmed;
      }
    }
   if( drop ) {
    ++f_stats.bounded;
    pool_give( v_F[ i ] );
    continue;
    }
   if( out != i ) {
    v_F   [ out ] = std::move( v_F  [ i ] );
    v_tau [ out ] = v_tau [ i ];
    v_on  [ out ] = v_on  [ i ];
    v_link[ out ] = v_link[ i ];
    }
   ++out;
   }
  v_F   .resize( out );
  v_tau .resize( out );
  v_on  .resize( out );
  v_link.resize( out );
  };

 // domination pruning (RRF+ of Wuijts et al. 2021, Prop. 6.1, extended to
 // the labels and to the run-lengths): an on-state is "irrelevant" if it is
 // pointwise dominated by another one whose label is at least as good
 // (label_dominates()) and which reaches the minimum up time no later, i.e.,
 // either both are past it (tau >= mut) or the other one has a run-length
 // not smaller, the run-length only gating the shut-down; if so its
 // downstream states are dominated too, and it cannot appear in any optimal
 // schedule.
 //
 // Moreover, the argument is pointwise in the power p, and hence, if
 // trim_domination(), a state i whose domain only partly overlaps that of a
 // dominating candidate j, which is not larger on the overlap, loses the
 // overlap [see prune_states()]. This keeps the states few when the domains
 // are narrow and shifted with respect to each other, as with moves at the
 // full ramp and a stable output that does not change.
 // the run-wide cache of label_dominates(), which only depends on the two
 // labels, kept from a run to the next one unless the labels change
 if( NL <= 4096 ) {
  if( m_ldom_g.size() != std::size_t( NL ) * NL )
   m_ldom_g.assign( std::size_t( NL ) * NL , -1 );
  }
 else
  m_ldom_g.clear();
 const auto count_kept = [ & ]( const std::vector< PQFun > & v_F ) {
  f_stats.kept += v_F.size();
  f_stats.peak = std::max( f_stats.peak ,
                           static_cast< unsigned long long >( v_F.size() ) );
  for( const auto & F : v_F )
   f_stats.pieces += F.size();
  };
 auto prune = [ & ]( std::vector< PQFun > & v_F ,
                     std::vector< Index > & v_tau ,
                     std::vector< OnSlot > & v_on ,
                     std::vector< OnLink > & v_link ) {
  if( v_F.size() <= 1 )
   return;
#if TUEDPS_PROFILE
  // diagnostic: keep ALL states (no pruning)
  if( TUEDPS_ENV( "TUEDPS_NOPRUNE" ) )
   return;
#endif
  double domeps = 0.0;
#if TUEDPS_PROFILE
  if( TUEDPS_ENV( "TUEDPS_DOMEPS" ) )
   domeps = std::atof( TUEDPS_ENV( "TUEDPS_DOMEPS" ) );
#endif
  // j can do what i can if it reaches the minimum up time no later, the
  // run-length only gating the shut-down
  PruneCount cnt;
  prune_states( v_F ,
		[ & ]( std::size_t i ) { return( v_link[ i ].lab ); } ,
		[ & ]( std::size_t j , std::size_t i ) {
		 return( ! ( ( v_tau[ j ] < v_tau[ i ] ) &&
			     ( v_tau[ j ] < mut ) ) ); } ,
		[ & ]( std::size_t i , std::pair< double , double > m ) {
		 v_tau.push_back( v_tau[ i ] );
		 v_on.push_back( { m.first , m.second } );
		 v_link.push_back( v_link[ i ] ); } ,
		[ & ]( std::size_t i , std::pair< double , double > m ) {
		 v_on[ i ] = { m.first , m.second }; } ,
		m_prune , m_ldom_g.empty() ? nullptr : & m_ldom_g , NL ,
		domeps , cnt );
  f_stats.pairs += cnt.pairs;
  f_stats.dominated += cnt.dominated;
  f_stats.trimmed += cnt.trimmed;
  f_stats.split += cnt.split;
  const auto & keep = m_prune.keep;
  // compact in-place, preserving order
  std::size_t out = 0;
  for( std::size_t i = 0 ; i < v_F.size() ; ++i )
   if( keep[ i ] ) {
    if( out != i ) {
     v_F   [ out ] = std::move( v_F  [ i ] );
     v_tau [ out ] = v_tau [ i ];
     v_on  [ out ] = v_on  [ i ];
     v_link[ out ] = v_link[ i ];
     }
    ++out;
    }
  v_F   .resize( out );
  v_tau .resize( out );
  v_on  .resize( out );
  v_link.resize( out );
  };

 // helper to compute v_shutdown[t][.]: the min cost of a run that CLOSES at
 // t (unit off at t+1), for each label the unit is off with at t+1. The
 // closing period's reserve must fit under the shut-down cap sd_hi, NOT the
 // interior max_power. The g0 (per-period band) AND the corr (ramp-residual
 // band) both depend on that cap, and corr is already baked into f_F[t] with
 // cap=max_power, so a scalar delta cannot fix it. When the cap actually
 // bites the closing transition t-1 -> t is re-run from the predecessor
 // f_F[t-1], move by move, with acap=sd_hi (exact); otherwise the plain
 // readout of f_F[t] holds.
 auto compute_v_shutdown = [ & ]( Index t ) {
  // the run closes at t, i.e., the unit is off at t + 1 and pays the
  // shut-down cost of that instant; a run that reaches the end of the
  // horizon never shuts down
  const double sdc = ( shutdown_costs.empty() ||
                       ( t + 1 >= time_horizon ) ) ? 0.0
                                                   : shutdown_costs[ t + 1 ];
  const auto upd = [ & ]( Index e , double v0 , Index tau , double p ,
                          const OnLink & lk ) {
   if( e == NO_LABEL )                   // the shut-down is forbidden
    return;
   const double v = v0 + sdc;
   const Index k = t * E + e;
   if( v < v_shutdown[ k ] ) {
    v_shutdown     [ k ] = v;
    v_shutdown_tau [ k ] = tau;
    v_shutdown_p   [ k ] = p;
    v_shutdown_link[ k ] = lk;
    }
   };
  if( fixed_off( t ) )                   // no on-state at t: nothing closes
   return;
  // the readouts of ThermalUnitDPSolverBase under the shut-down cap [see
  // shut_cap()]
  ShutCap sc;
  shut_cap( t , sc );
  const auto read_tau1 = [ & ]( std::size_t i ) {
   return( shut_read_start( sc , f_F[ t ][ i ] ) );
   };
#if TUEDPS_PROFILE
  // diagnostic: skip the shut-down re-run
  if( TUEDPS_ENV( "TUEDPS_NOSDFIX" ) ) {
   for( std::size_t i = 0 ; i < f_F[ t ].size() ; ++i ) {
    if( f_tau[ t ][ i ] < mut ) continue;
    auto [ v , p ] = min_over( f_F[ t ][ i ] , sc.lo , sc.hi );
    upd( shut_label( t , f_link[ t ][ i ].lab ) , v , f_tau[ t ][ i ] , p ,
         f_link[ t ][ i ] ); }
   return;
   }
#endif
  const bool correct = sc.cap_bites && ( t >= 1 );
  if( ! correct ) {                      // plain readout
   // at t == 0 the states that are not a start-up are those of the on-run
   // that continues from before the horizon [see shut_read_first()]
   for( std::size_t i = 0 ; i < f_F[ t ].size() ; ++i ) {
    if( f_tau[ t ][ i ] < mut ) continue;
    std::pair< double , double > vp;
    if( f_tau[ t ][ i ] == 1 )            // tau == 1 carries g_su
     vp = read_tau1( i );
    else
     vp = shut_read_first( sc , f_F[ t ][ i ] );
    upd( shut_label( t , f_link[ t ][ i ].lab ) , vp.first ,
         f_tau[ t ][ i ] , vp.second , f_link[ t ][ i ] );
    }
   }
  else {                               // re-run the closing transition capped
   // the successor of a move in f_F[ t ] is known, if the bounds have kept
   // it, by its label, tag and window when no other move out of the state
   // has the same ones, and the readout may then be taken from it [see
   // shut_read_moved()]. The successors of each state of f_F[ t - 1 ] are
   // contiguous in f_F[ t ], after the runs of one instant, in the order of
   // the states
   PQFun Fsd;
   const auto & Ft = f_F[ t ];
   const auto & lkt = f_link[ t ];
   std::size_t j = 0;
   for( std::size_t i = 0 ; i < f_F[ t - 1 ].size() ; ++i ) {
    while( ( j < Ft.size() ) &&
           ( ( f_tau[ t ][ j ] == 1 ) || ( lkt[ j ].back < i ) ) )
     ++j;
    std::size_t je = j;
    while( ( je < Ft.size() ) && ( f_tau[ t ][ je ] > 1 ) &&
           ( lkt[ je ].back == i ) )
     ++je;
    const Index tau = f_tau[ t - 1 ][ i ] + 1;   // this closing period is on
    if( tau < mut ) continue;                    // run too short to shut down
    m_moves.clear();
    on_moves( t , f_link[ t - 1 ][ i ].lab , m_moves );
    for( std::size_t k = 0 ; k < m_moves.size() ; ++k ) {
     const OnMove & mv = m_moves[ k ];
     const OnLink lk{ mv.lab , i , 0 , mv.tag , mv.win_up , mv.win_down };
     const auto same = [ & ]( const OnLink & a ) {
      return( ( a.lab == lk.lab ) && ( a.move == lk.move ) &&
              ( a.win_up == lk.win_up ) && ( a.win_down == lk.win_down ) );
      };
     std::size_t h = je , nh = 0;
     for( std::size_t g = j ; g < je ; ++g )
      if( same( lkt[ g ] ) ) {
       h = g;
       ++nh;
       }
     for( std::size_t k2 = 0 ; k2 < m_moves.size() ; ++k2 )
      if( ( k2 != k ) && same( OnLink{ m_moves[ k2 ].lab , i , 0 ,
                                       m_moves[ k2 ].tag ,
                                       m_moves[ k2 ].win_up ,
                                       m_moves[ k2 ].win_down } ) )
       ++nh;
     const auto vp = shut_read_moved( sc , t ,
                                      ( ( h < je ) && ( nh == 1 ) ) ? & Ft[ h ]
                                                                    : nullptr ,
                                      f_F[ t - 1 ][ i ] , mv , Fsd );
     if( vp.first < TUEDPINF )
      upd( shut_label( t , mv.lab ) , vp.first , tau , vp.second , lk );
     }
    }
   // tau == 1 (mut == 1: start-up and shut-down in the same period) is not
   // produced by the t-1 -> t transition; read it off f_F[t]
   if( mut <= 1 )
    for( std::size_t i = 0 ; i < f_F[ t ].size() ; ++i ) {
     if( f_tau[ t ][ i ] != 1 ) continue;
     auto [ v , p ] = read_tau1( i );
     upd( shut_label( t , f_link[ t ][ i ].lab ) , v , 1 , p ,
          f_link[ t ][ i ] );
     }
   }
  };

 // -------------------------------------------------------------- t = 0 --
 // Seed the DP state from the initial condition of the unit.

 if( init_up_down_time > 0 ) {
  // the unit was on for init_up_down_time instants strictly before t = 0
  // and is still on at t = 0; the current on-run therefore has length
  // tau0 = init_up_down_time + 1 at t = 0. The power p_0 is constrained
  // by the window of each move around initial_power, giving a restricted
  // domain [lo, hi] for F^tau0_0(p_0) = f_0(p_0) on that domain.
  const Index tau0 = Index( init_up_down_time + 1 );
  if( ! fixed_off( 0 ) ) {
   m_moves.clear();
   on_moves( 0 , l0 , m_moves );
   for( std::size_t k = 0 ; k < m_moves.size() ; ++k ) {
    const OnMove & mv = m_moves[ k ];
    const double lo = std::max( { min_power[ 0 ] ,
                                  initial_power - mv.win_down , mv.lo } );
    const double hi = std::min( { max_power[ 0 ] ,
                                  initial_power + mv.win_up , mv.hi } );
    if( lo < hi + 1e-12 ) {
     PQFun F = pool_take();
     F.push_back( { quad_term[ 0 ] , linear_term[ 0 ] ,
                    const_term[ 0 ] + reactive_delta[ 0 ] + mv.cost ,
                    lo , hi } );
     add_pwq( F , disc0 );
     auto [ v , p ] = min_over( F , lo , hi );
     f_F   [ 0 ].push_back( std::move( F ) );
     f_tau [ 0 ].push_back( tau0 );
     f_on  [ 0 ].push_back( { v , p } );
     f_link[ 0 ].push_back( { mv.lab , BAD , 0 , mv.tag ,
                              mv.win_up , mv.win_down } );
     }
    }
   }
  // when init_up_down_time >= min_up_time the min-up-time is already
  // satisfied at t = 0, and the unit could equivalently have been shut
  // down at the end of t = -1 (a pre-horizon decision, hence "free"
  // within the horizon) and be off at t = 0. We must seed the OFF-side
  // values accordingly, otherwise the DP misses any schedule that
  // starts off and pays no cost: with high linear costs this is
  // typically the cheapest option, and overlooking it makes f_best_cost
  // too large (the on-only schedules are forced to pay f_t at t = 0).
  //
  // This "free pre-horizon shutdown" is forbidden, however, when the unit
  // could not actually have shut down at the end of t = -1, i.e. when it is
  // still inside a start-up or a shut-down trajectory at t = 0:
  //  - START-UP: initial_power < min_power[0] (the unit is below minimum
  //    power, ramping up) *and* an actual ramp-up limit is in force
  //    (delta_ramp_up[0] < max_power[0]); ThermalUnitBlock then requires
  //    initial_power + delta_ramp_up[0] >= min_power[0] (RampUpConstraints)
  //    and the MILP keeps the unit on until it reaches min power.
  //  - SHUT-DOWN: initial_power > shut_down_limit[0] (the last on-power was
  //    above the shut-down cap, whether or not a ramp-down limit is in
  //    force), so the unit must stay on and reach the cap before it can be
  //    switched off (at once at t = 0 without a ramp-down limit).
  // In both cases the MILP keeps the unit on for at least t = 0; the off-at-0
  // seeding is then infeasible and must be skipped (the in-horizon shut-down
  // path through v_shutdown handles the trajectory, possibly multi-period).
  if( ( Index( init_up_down_time ) >= min_up_time ) &&
      ( ! startup_in_progress ) && ( ! shutdown_in_progress ) &&
      ( e0 != NO_LABEL ) && ( ! fixed_on( 0 ) ) ) {
   // the unit is on before the horizon and off at t = 0, i.e., it shuts
   // down at t = 0 and pays the shut-down cost of that instant
   const double sdc0 = shutdown_costs.empty() ? 0.0 : shutdown_costs[ 0 ];
   c_off_any[ 0 ] = sdc0;
   f_any_pred[ 0 ] = -1;
   // ready at t = 0 means the off run ending at t = 0 (just the single
   // instant t = 0, since the shutdown happened at end of t = -1) is at
   // least mdt long; this only happens when mdt <= 1
   if( Index( 1 ) >= min_down_time ) {
    const Index e = idle_label( 0 , e0 , 1 );
    c_off_ready[ e ] = sdc0;
    f_ready_pred[ e ] = -1;
    }
   }
  }
 else {
  // init_up_down_time <= 0: the unit has been off for |init| instants
  // strictly before t = 0. We can immediately *restart* at t = 0 if the
  // off period satisfies mdt, i.e. iff |init| >= mdt.
  bool can_restart_t0 = ( Index( - init_up_down_time ) >= mdt ) &&
                        ( e0 != NO_LABEL );
  if( can_restart_t0 && ( ! fixed_off( 0 ) ) ) {
   // F^1_0(p) = f_0(p) + SUC[0] on [P, min(Pbar, SU)]: the restart arc
   // pays the start-up cost and constrains p by the start-up ramp limit
   double lo = min_power[ 0 ];
   double hi = std::min( max_power[ 0 ] , bound_on[ 0 ] );
   start_labels( 0 , e0 , m_start_labs );
   for( const auto & [ lab0 , rng ] : m_start_labs ) {
    const double lo0 = std::max( lo , rng.first );
    const double hi0 = std::min( hi , rng.second );
    if( lo0 > hi0 + 1e-12 )
     continue;
    double suc = startup_costs.empty() ? 0.0 : startup_costs[ 0 ];
    PQFun F = pool_take();
    F.push_back( { quad_term[ 0 ] , linear_term[ 0 ] ,
                   const_term[ 0 ] + suc + reactive_delta[ 0 ] , lo0 , hi0 } );
    add_pwq( F , eff_disc_su[ 0 ] );  // start-up: reserve band under bound_on
    auto [ v , p ] = min_over( F , lo0 , hi0 );
    f_F   [ 0 ].push_back( std::move( F ) );
    f_tau [ 0 ].push_back( 1 );
    f_on  [ 0 ].push_back( { v , p } );
    f_link[ 0 ].push_back( { lab0 , BAD , e0 , -1 , 0.0 , 0.0 } );
    }
   }
  // "unit off at t = 0, any duration": cost 0 from the initial off state;
  // f_any_pred[0] = -1 signals that no in-horizon shutdown happened
  if( ! fixed_on( 0 ) ) {
   c_off_any[ 0 ] = 0;
   f_any_pred[ 0 ] = -1;
   // "unit off at t = 0 AND ready": the off trail before t = 0 counts
   // |init| instants and t = 0 itself adds one more, so the condition is
   // |init| + 1 >= mdt (equivalently, the unit is ready right at t = 0)
   if( ( Index( - init_up_down_time ) + 1 >= mdt ) && ( e0 != NO_LABEL ) ) {
    const Index e = idle_label( 0 , e0 , 1 );
    c_off_ready[ e ] = 0;
    f_ready_pred[ e ] = -1;
    }
   }
  }

 // prune at t = 0 (with a single seeded entry this is a no-op, but for
 // completeness we apply it to every time step)
 f_stats.built += f_F[ 0 ].size();
 off_ub( 0 );
 bound( 0 , f_F[ 0 ] , f_tau[ 0 ] , f_on[ 0 ] , f_link[ 0 ] );

 // v_shutdown[0]: only meaningful if there is at least one more instant
 // in the horizon after t = 0 (so that being off at t = 1 is possible);
 // it is read before the domination, as at every t [see below]
 if( n > 1 )
  compute_v_shutdown( 0 );

 prune( f_F[ 0 ] , f_tau[ 0 ] , f_on[ 0 ] , f_link[ 0 ] );
 count_kept( f_F[ 0 ] );
 hold_ub( 0 , f_F[ 0 ] , f_link[ 0 ] );

#if TUEDPS_PROFILE
 // CLEAN-REFERENCE on-run (TUEDPS_CLEANREF): propagate a pure all-on run
 // two ways from the SAME clean input each step: (1) the solver's
 // sliding_min_corr, (2) a dense-grid BRUTE of the
 // identical formula min_q[F(q)+reserve_reward(min(A,B))]. Reveals the
 // true per-transition drift (breaks the out=Gmin self-consistency).
 if( TUEDPS_ENV( "TUEDPS_CLEANREF" ) ) {
  double glo = 1e300 , ghi = -1e300;
  for( Index t = 0 ; t < n ; ++t ) { glo = std::min( glo , min_power[ t ] );
                                     ghi = std::max( ghi , max_power[ t ] ); }
  const int N = TUEDPS_ENV( "TUEDPS_CRN" )
                ? std::atoi( TUEDPS_ENV( "TUEDPS_CRN" ) ) : 2000;
  const int NQ = TUEDPS_ENV( "TUEDPS_CRNQ" )
                 ? std::atoi( TUEDPS_ENV( "TUEDPS_CRNQ" ) ) : 1500;
  std::vector< double > cf( N + 1 );
  auto gp = [ & ]( int i ){ return( glo + ( ghi - glo ) * i / N ); };
  for( int i = 0 ; i <= N ; ++i ) { double p = gp( i );
   cf[ i ] = ( p >= min_power[ 0 ] - 1e-9 && p <= max_power[ 0 ] + 1e-9 )
           ? ( quad_term[ 0 ] * p + linear_term[ 0 ] ) * p + const_term[ 0 ]
           : TUEDPINF; }
  auto cfEval = [ & ]( double q )->double {
   if( q < glo - 1e-9 || q > ghi + 1e-9 ) return( TUEDPINF );
   double x = ( q - glo ) / ( ghi - glo ) * N; int i = ( int )x;
   if( i < 0 ) i = 0;
   if( i >= N ) i = N - 1;
   double a = cf[ i ] , b = cf[ i + 1 ];
   if( a>=TUEDPINF || b>=TUEDPINF ) return( std::min( a , b ) );
   return( a + ( b - a ) * ( x - i ) ); };
  auto cfToPQ = [ & ]()->PQFun { PQFun G;
   for( int i = 0 ; i < N ; ++i ) {
    if( cf[ i ]>=TUEDPINF || cf[ i + 1 ]>=TUEDPINF ) continue;
    double pa = gp( i ) , pb = gp( i + 1 ) ,
           sl = ( cf[ i + 1 ] - cf[ i ] ) / ( pb - pa );
    G.push_back( { 0.0 , sl , cf[ i ] - sl * pa , pa , pb } ); }
   return( G ); };
  const double crstop = TUEDPS_ENV( "TUEDPS_CRSTOP" )
                        ? std::atof( TUEDPS_ENV( "TUEDPS_CRSTOP" ) ) : 1e30;
  for( Index t = 1 ; t < n ; ++t ) {
   PQFun Fprev = cfToPQ(); if( Fprev.empty() ) break;
   const double dru = delta_ramp_up[ t ] , drd = delta_ramp_down[ t ];
   PQFun outM;
   sliding_min_corr( Fprev , dru , drd , min_power[ t ] ,
                     max_power[ t ] , t , outM );
   if( ! outM.empty() )
    add_quadratic( outM , quad_term[ t ] , linear_term[ t ] ,
                   const_term[ t ] );
   std::vector< double > nf( N + 1 , TUEDPINF );
   double maxdev = 0 , mx = 0;
   const double fl = Fprev.front().left , fr = Fprev.back().right;
   for( int i = 0 ; i <= N ; ++i ) { double p = gp( i );
    if( p < min_power[ t ] - 1e-9 || p > max_power[ t ] + 1e-9 ) continue;
    const double A = std::min( p - min_power[ t ] , max_power[ t ] - p );
    const double qlo = std::max( p - dru , fl ) ,
                 qhi = std::min( p + drd , fr );
    if( qlo > qhi + 1e-12 ) continue;
    double best = TUEDPINF;
    for( int j = 0 ; j <= NQ ; ++j ) {
     double q = qlo + ( qhi - qlo ) * j / NQ;
     const double fq = cfEval( q ); if( fq >= TUEDPINF ) continue;
     const double d = p - q;
     double B = std::min( dru - d , drd + d ); if( B<0 )B = 0;
     const double H = ( A<=0 ) ? 0 : std::min( A , B );
     const double v = fq + reserve_reward( t , p , H );
     if( v < best ) best = v; }
    if( best < TUEDPINF ) {
     nf[ i ] = best + ( quad_term[ t ] * p + linear_term[ t ] ) * p +
               const_term[ t ];
     const double vm = eval( outM , p );
     if( vm < TUEDPINF ) { const double dd = std::abs( vm - nf[ i ] );
      if( dd > maxdev ) { maxdev = dd; mx = p; } } } }
   std::cerr.precision( 10 );
   std::cerr << "CLEANREF t=" << t << " maxdev(corr-brute)=" << maxdev
             << " at p=" << mx << " |Fprev|=" << Fprev.size()
             << " |outM|=" << outM.size() << "\n";
   cf = nf;   // propagate the CLEAN (brute) F
   if( maxdev > crstop ) {
    std::cerr << "CLEANREF STOP: corr diverges from brute at t=" << t
              << " by " << maxdev << " at p=" << mx << "\n";
    break; }
   }
  std::exit( 0 );
  }
#endif
 // cheapest ready off-state of each on label a restart can land in, and the
 // off label it comes from
 std::vector< double > rs_best( NL );
 std::vector< Index > rs_off( NL );
 // the range of the landing power that goes with each of those labels
 std::vector< std::pair< double , double > > rs_rng( NL );

 // ----------------------------------------------------- main loop: t >=1 -
 for( Index t = 1 ; t < n ; ++t ) {

  // -- OFF-side updates ------------------------------------------------ //
  // c_off_any[t] : min of (stay off from t-1) and (just shut down at end
  // of t-1, whatever the label). The freshly-shutdown path uses
  // v_shutdown[t-1][.], while the stay path carries over whatever last
  // shutdown contributed to c_off_any[t-1] (through f_any_pred[t-1]).
  {
   const double stay_any = c_off_any[ t - 1 ];
   double fresh_any = TUEDPINF;
   Index fresh_e = 0;
   for( Index e = 0 ; e < E ; ++e )
    if( v_shutdown[ ( t - 1 ) * E + e ] < fresh_any ) {
     fresh_any = v_shutdown[ ( t - 1 ) * E + e ];
     fresh_e = e;
     }
   if( fresh_any < stay_any ) {
    c_off_any [ t ] = fresh_any;
    f_any_pred[ t ] = int( t - 1 );
    f_any_lab [ t ] = fresh_e;
    }
   else {
    c_off_any [ t ] = stay_any;
    f_any_pred[ t ] = f_any_pred[ t - 1 ];
    f_any_lab [ t ] = f_any_lab [ t - 1 ];
    }
   }

  // c_off_ready[t][.] : min of three contributions, relaxed in this order so
  // that on ties the initial trail wins over a fresh shutdown, which wins
  // over staying ready:
  //  - initial-off trail: when init_up_down_time <= 0 and
  //    |init_up_down_time| + t + 1 >= mdt the unit has been off for at
  //    least mdt consecutive instants ending at t even without any
  //    in-horizon shutdown, with zero accumulated cost;
  //  - "long shutdown arc": a shutdown decided at the end of time
  //    (t - mdt) reaches c_off_ready[t] through the long arc spanning
  //    mdt instants (the min-down-time window);
  //  - stay ready from t-1.
  const auto relax_ready = [ & ]( Index e , double v , int h , Index eh ) {
   const Index k = t * E + e;
   if( v < c_off_ready[ k ] ) {
    c_off_ready [ k ] = v;
    f_ready_pred[ k ] = h;
    f_ready_lab [ k ] = eh;
    }
   };
  // the initial-off trail covers t when the off run by end of t reaches mdt:
  //  - if init_up_down_time <= 0, the off run includes the |init| pre-
  //    horizon instants plus the in-horizon ones up to and including t,
  //    i.e. -init_ud + t + 1 instants;
  //  - if init_up_down_time > 0 but >= mut, the unit could have shut
  //    down at end of t = -1 (a free pre-horizon decision since mut is
  //    already satisfied), so the in-horizon off run is t + 1 instants.
  // It spans the off instants [ 0 , t ] directly, so it must be checked
  // against the fixed-ON instants (which the per-instant kill below cannot
  // intercept)
  if( ( ! f_has_fixings ) || ( nxt_on[ 0 ] > t ) ) {
   bool init_ready = false;
   if( ( init_up_down_time <= 0 ) &&
       ( Index( - init_up_down_time ) + t + 1 >= mdt ) )
    init_ready = true;
   else if( ( init_up_down_time > 0 ) &&
	    ( Index( init_up_down_time ) >= min_up_time ) &&
	    ( t + 1 >= mdt ) &&
	    ( ! startup_in_progress ) && ( ! shutdown_in_progress ) )
    // the "free pre-horizon shutdown" is unavailable while the unit is still
    // inside its initial start-up / shut-down trajectory (see t = 0 seeding)
    init_ready = true;
   if( init_ready && ( e0 != NO_LABEL ) ) {
    // as in the t = 0 seeding, an off run that starts at t = 0 with the
    // unit on before the horizon pays the shut-down cost of t = 0
    const double sdc0 = ( shutdown_costs.empty() ||
                          ( init_up_down_time <= 0 ) ) ? 0.0
                                                       : shutdown_costs[ 0 ];
    relax_ready( idle_label( 0 , e0 , t + 1 ) , sdc0 , -1 , 0 );
    }
   }
  // the "long shutdown arc" spans the off instants [ t - mdt + 1 , t ]
  // directly, so it must be checked against the fixed-ON instants too
  if( ( t >= mdt ) &&
      ( ( ! f_has_fixings ) || ( nxt_on[ t - mdt + 1 ] > t ) ) ) {
   const Index h = t - mdt;
   for( Index e = 0 ; e < E ; ++e )
    if( v_shutdown[ h * E + e ] < TUEDPINF )
     relax_ready( idle_label( h + 1 , e , mdt ) , v_shutdown[ h * E + e ] ,
                  int( h ) , e );
   }
  for( Index e = 0 ; e < E ; ++e ) {
   const Index k = ( t - 1 ) * E + e;
   if( c_off_ready[ k ] < TUEDPINF )
    relax_ready( idle_label( t , e , 1 ) , c_off_ready[ k ] ,
		 f_ready_pred[ k ] , f_ready_lab[ k ] );
   }

  if( fixed_on( t ) ) {   // the unit cannot be off at t: kill all the OFF
   c_off_any [ t ] = TUEDPINF;   // states (the "stay off" paths through t
   f_any_pred[ t ] = -1;         // die here, the arcs jumping over t have
   for( Index e = 0 ; e < E ; ++e ) {  // been checked above)
    c_off_ready [ t * E + e ] = TUEDPINF;
    f_ready_pred[ t * E + e ] = -1;
    }
   }

  // -- ON-side updates ------------------------------------------------- //
  // build a fresh sparse list for time t from (a) the possible restarts
  // tau=1 and (b) the moves out of each surviving entry at t-1
  double Plo = min_power[ t ];
  double Phi = max_power[ t ];

  // per-step build buffers: reused member scratch (cleared, capacity kept)
  m_new_F   .clear();
  m_new_tau .clear();
  m_new_on  .clear();
  m_new_link.clear();
  m_new_F   .reserve( f_F[ t - 1 ].size() + NL );
  m_new_tau .reserve( f_F[ t - 1 ].size() + NL );
  m_new_on  .reserve( f_F[ t - 1 ].size() + NL );
  m_new_link.reserve( f_F[ t - 1 ].size() + NL );

  // (a) tau = 1 entries (restart arcs): F^{1,lab}_t(p) = f_t(p) + SUC[t]
  //     + c_off_ready[t-1][e], with lab = start_label( t , e ), defined for
  //     p in [P, min(Pbar, SU)]; for each lab only the cheapest e is kept.
  //     Only built if some c_off_ready[t-1][.] is finite (otherwise the unit
  //     cannot legally restart at t).
  if( ! fixed_off( t ) ) {
   std::fill( rs_best.begin() , rs_best.end() , TUEDPINF );
   for( Index e = 0 ; e < E ; ++e ) {
    const double c = c_off_ready[ ( t - 1 ) * E + e ];
    if( c >= TUEDPINF )
     continue;
    start_labels( t , e , m_start_labs );
    for( const auto & [ lab , rng ] : m_start_labs )
     if( c < rs_best[ lab ] ) {
      rs_best[ lab ] = c;
      rs_off [ lab ] = e;
      rs_rng [ lab ] = rng;
      }
    }
   double lo = Plo;
   double hi = std::min( Phi , bound_on[ t ] );
   for( Index lab = 0 ; ( lab < NL ) && ( lo < hi + 1e-12 ) ; ++lab ) {
    if( rs_best[ lab ] >= TUEDPINF )
     continue;
    const double lol = std::max( lo , rs_rng[ lab ].first );
    const double hil = std::min( hi , rs_rng[ lab ].second );
    if( lol > hil + 1e-12 )
     continue;
    double suc = startup_costs.empty() ? 0.0 : startup_costs[ t ];
    PQFun F = pool_take();
    F.push_back( { quad_term[ t ] , linear_term[ t ] ,
                   const_term[ t ] + suc + rs_best[ lab ] +
                   reactive_delta[ t ] ,
                   lol , hil } );
    add_pwq( F , eff_disc_su[ t ] );  // start-up: reserve band under bound_on
    auto [ v , p ] = min_over( F , lol , hil );
    m_new_F   .push_back( std::move( F ) );
    m_new_tau .push_back( 1 );
    m_new_on  .push_back( { v , p } );
    m_new_link.push_back( { lab , BAD , rs_off[ lab ] , -1 , 0.0 , 0.0 } );
    }
   }

  // (b) tau > 1 entries: from each surviving entry of f_F[t-1] and each move
  //     out of its label, apply sliding_min_corr (the window of the move
  //     from t-1 to t) to get the value function restricted to [Plo, Phi]
  //     and to the range of the move, then add f_t(p). The output tau is the
  //     previous tau + 1 (continuing the on-run). No ON state exists at t if
  //     the commitment there is fixed OFF.
  for( std::size_t i = 0 ;
       ( ! fixed_off( t ) ) && ( i < f_F[ t - 1 ].size() ) ; ++i ) {
   m_moves.clear();
   on_moves( t , f_link[ t - 1 ][ i ].lab , m_moves );
   // the moves out of its label [see move_steps()], each continuing the
   // on-run with the residual-ramp reserve penalty folded into the
   // minimisation over its window, the tent of the reserve being the ramp
   // of the step (the plain sliding minimum when no reserve is rewarded at
   // t, keeping energy-only bit-identical)
   move_steps( f_F[ t - 1 ][ i ] , t , m_moves , Plo , Phi , -1.0 ,
               m_stepF );
   for( std::size_t k = 0 ; k < m_moves.size() ; ++k ) {
    const OnMove & mv = m_moves[ k ];
    PQFun F = std::move( m_stepF[ k ] );
    if( F.empty() ) {           // intersection with [Plo, Phi] empty
     pool_give( F );            // hand the unused buffer back to the pool
     continue;
     }
    // g^0 for period t is folded into corr (=g(p,min(A,B))) inside
    // sliding_min_corr, so no separate eff_disc add here (keeps F
    // exactly convex).
#if TUEDPS_PROFILE
   // DIAGNOSTIC (env TUEDPS_SIMP=eps): lossy compressor of the convex
   // F. Greedily fuses a maximal run of adjacent pieces into one
   // quadratic interpolating the run endpoints+midpoint, accepted only
   // if within eps*(1+|f|) at 11 samples and still convex. Measures the
   // accuracy/speed tradeoff of bounding |F|.
   { static const char * senv = TUEDPS_ENV( "TUEDPS_SIMP" );
     if( senv && ( F.size() > 2 ) ) {
      const double eps = std::atof( senv );
      auto ev = []( const PieceQuad & pc , double x )
       { return( ( pc.alfa * x + pc.beta ) * x + pc.gamma ); };
      auto evF = [ & ]( std::size_t lo , std::size_t hi , double x ) {
       for( std::size_t k = lo ; k <= hi ; ++k )
        if( ( x >= F[ k ].left - 1e-12 ) && ( x <= F[ k ].right + 1e-12 ) )
         return( ev( F[ k ] , x ) );
       return( ev( F[ hi ] , x ) ); };
      PQFun sout; sout.reserve( F.size() );
      std::size_t si = 0;
      while( si < F.size() ) {
       std::size_t sj = si; PieceQuad cur = F[ si ];
       while( sj + 1 < F.size() ) {
        const double L = F[ si ].left , R = F[ sj + 1 ].right ,
                     Mm = 0.5 * ( L + R );
        const double fL = evF( si , sj + 1 , L ) ,
                     fM = evF( si , sj + 1 , Mm ) ,
                     fR = evF( si , sj + 1 , R );
        const double aa = ( ( fR - fM ) / ( R - Mm ) -
                            ( fM - fL ) / ( Mm - L ) ) / ( R - L );
        const double bb = ( fM - fL ) / ( Mm - L ) - aa * ( L + Mm );
        const double cc = fL - aa * L * L - bb * L;
        if( aa < -1e-12 ) break;
        bool ok = true;
        for( int s = 0 ; s <= 10 && ok ; ++s ) {
         const double x = L + ( R - L ) * s / 10.0 ,
                      fx = evF( si , sj + 1 , x );
         if( std::abs( ( aa * x + bb ) * x + cc - fx ) >
             eps * ( 1 + std::abs( fx ) ) )
          ok = false;
         }
        if( ! ok ) break;
        cur = { aa , bb , cc , L , R }; ++sj;
        }
       sout.push_back( cur ); si = sj + 1;
       }
      F.swap( sout );
      } }
#endif
    auto [ v , p ] = min_over( F , Plo , Phi );
    m_new_F   .push_back( std::move( F ) );
    m_new_tau .push_back( f_tau[ t - 1 ][ i ] + 1 );
    m_new_on  .push_back( { v , p } );
    m_new_link.push_back( { mv.lab , i , 0 , mv.tag ,
                            mv.win_up , mv.win_down } );
    }
   }

  // pruning of the new list by the bounds
  f_stats.built += m_new_F.size();
  off_ub( t );
  bound( t , m_new_F , m_new_tau , m_new_on , m_new_link );

  // hand the per-step lists over to f_F[t] (emptied at reset); the build
  // buffers are left empty and regrow on the next step
  f_F   [ t ] = std::move( m_new_F );
  f_tau [ t ] = std::move( m_new_tau );
  f_on  [ t ] = std::move( m_new_on );
  f_link[ t ] = std::move( m_new_link );

  // v_shutdown[t] is meaningful only if there is at least one more
  // instant in the horizon after t, since an in-horizon off period
  // triggered by shutdown at end of t starts at t + 1. It is read before
  // the domination: closing the run at t caps its reserve band at
  // bound_down[ t + 1 ], which changes the value of each state by a
  // different amount, hence a state dominated at t (e.g., a run of one
  // period by a longer one with a wider band) may be the cheapest to shut
  // down. The bounds above do not have this problem, as the cap can only
  // increase the value
  if( t < n - 1 )
   compute_v_shutdown( t );

  // domination pruning of the new list
  prune( f_F[ t ] , f_tau[ t ] , f_on[ t ] , f_link[ t ] );
  count_kept( f_F[ t ] );
  hold_ub( t , f_F[ t ] , f_link[ t ] );

#if TUEDPS_PROFILE
  // GROWTH TRACE (env TUEDPS_TRACE): for the max-|F| state at selected
  // periods, report |F| and how many pieces survive a value-merge at
  // 1e-10/1e-8/1e-6, distinguishing genuine cost-to-go complexity from
  // representation bloat.
  if( TUEDPS_ENV( "TUEDPS_TRACE" ) ) {
   std::size_t bi = 0 , bm = 0;
   for( std::size_t i = 0 ; i < f_F[ t ].size() ; ++i )
    if( f_F[ t ][ i ].size() > bm ) { bm = f_F[ t ][ i ].size(); bi = i; }
   static std::size_t gmax = 0 , gmaxt = 0;
   if( bm > gmax ) { gmax = bm; gmaxt = t; }
   if( t + 1 == n )
    std::cerr << "TUEDPS_TRACE GLOBAL-MAX |F|=" << gmax << " at t=" << gmaxt
              << std::endl;
   if( ( bm > 100 ) || ( t % 200 == 0 ) || ( t + 1 == n ) ) {
    const PQFun & Fb = f_F[ t ][ bi ];
    auto ev = []( const PieceQuad & pc , double x )
     { return( ( pc.alfa * x + pc.beta ) * x + pc.gamma ); };
    auto merged = [ & ]( double eps ) -> std::size_t {
     if( Fb.size() <= 1 ) return( Fb.size() );
     std::size_t cnt = 1; PieceQuad b = Fb[ 0 ];
     for( std::size_t i = 1 ; i < Fb.size() ; ++i ) {
      const PieceQuad & c = Fb[ i ];
      const double x1 = c.right , x2 = 0.5 * ( c.left + c.right );
      const double e1 = std::abs( ev( b , x1 ) - ev( c , x1 ) ) ,
                   e2 = std::abs( ev( b , x2 ) - ev( c , x2 ) );
      const double sc = std::max( 1.0 , std::abs( ev( c , x2 ) ) );
      if( ( e1 <= eps * sc ) && ( e2 <= eps * sc ) ) b.right = c.right;
      else { ++cnt; b = c; } }
     return( cnt ); };
    std::cerr << "TUEDPS_TRACE t=" << t << " states=" << f_F[ t ].size()
              << " tau=" << f_tau[ t ][ bi ] << " |F|=" << bm
              << " merge1e-10=" << merged( 1e-10 )
              << " merge1e-8=" << merged( 1e-8 )
              << " merge1e-6=" << merged( 1e-6 ) << std::endl;
    }
   }
#endif
#if TUEDPS_PROFILE
  // per-t objective trajectory (diff mpQP vs param)
  if( TUEDPS_ENV( "TUEDPS_TTRACE" ) ) {
   double bon = TUEDPINF; std::size_t nf = 0;
   for( const auto & s : f_on[ t ] ) bon = std::min( bon , s.min_val );
   for( const auto & Fv : f_F[ t ] ) nf += Fv.size();
   std::cerr.precision( 12 );
   std::cerr << "TT t=" << t << " bon=" << bon << " coff=" << c_off_any[ t ]
             << " vsd=" << v_shutdown[ t * E ] << " states=" << f_F[ t ].size()
             << " sumF=" << nf << "\n";
   }
#endif
  }  // end( for( t ) )

 // finalise best cost at the end of the horizon. Two options:
 //  - terminate *on*: the optimal cost is the minimum of F^tau_{n-1}(p)
 //    over all surviving states and p (no SD constraint on p: the unit is
 //    free to remain on after the horizon);
 //  - terminate *off*: c_off_any[n-1] aggregates both "stayed off since
 //    before the horizon" and "shut down at some point during the
 //    horizon, then stayed off" without further constraints.
 double best_on = TUEDPINF;
 for( const auto & slot : f_on[ n - 1 ] )
  if( slot.min_val < best_on )
   best_on = slot.min_val;
 double best_off = c_off_any[ n - 1 ];

 f_best_cost = std::min( best_on , best_off );

 // reactive power contribution (AC instances): q[t] in [Qmin,Qmax] is
 // separable from the commitment/active-power DP and carries the
 // dualized linear cost reactive_linear_term[t]. The optimal q*[t] is
 // the box endpoint minimising c*q, contributing min(c*Qmin, c*Qmax);
 // being path-independent it is computed once. It is part of the
 // operational cost (the unit holds q only if it exists), hence folded
 // in BEFORE the design decision below; for a non-built unit
 // get_var_solution() reports q*[t] = 0.
 double Q_star = 0;
 if( f_best_cost < TUEDPINF && ! reactive_linear_term.empty() )
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   const double c = reactive_linear_term[ t ];
   if( c != 0 )
    Q_star += std::min( c * reactive_min[ t ] , c * reactive_max[ t ] );
   }

 // design (investment) decision: the DP above solved the operational
 // problem as if the unit exists (design == 1), so f_best_cost + Q_star
 // is the optimal operational cost p*, the active-power schedule plus
 // the reactive contribution, both available only if the unit is built.
 // Building costs design_cost on top; it is worth building iff
 // p* + design_cost <= 0, otherwise the unit is not built and
 // contributes nothing (cost 0, zero schedule, zero reactive). A unit
 // carrying an investment cost is always initially off
 // (ThermalUnitBlock forbids InitUpDownTime >= 0 with an investment
 // cost), so the design is never forced on. Generalises to an integer
 // design by the same threshold argument; the continuous case does not
 // apply (binary commitment decisions inside).
 if( has_design ) {
  // a commitment fixed ON (or the design variable fixed to 1) forces the
  // unit to be built regardless of the economics; if it cannot (no feasible
  // schedule, or the design variable is fixed to 0) the problem is
  // unfeasible, since the all-zero "not built" solution violates the fixings
  if( ( ! f_no_build ) && ( f_best_cost < TUEDPINF ) &&
      ( f_must_build || ( f_best_cost + Q_star + design_cost <= 0 ) ) ) {
   design_on = true;
   f_best_cost += Q_star + design_cost;
   }
  else if( f_must_build ) {
   design_on = false;
   f_best_cost = TUEDPINF;   // unfeasible: must be built, but cannot
   }
  else {
   design_on = false;
   f_best_cost = 0;          // not built: the unit is absent
   }
  }
 else
  f_best_cost += Q_star;    // no design: the reactive term is always incurred

 f_solved = ( f_best_cost < TUEDPINF );

 stage = dp_OK;

 }  // end( ThermalUnitExtDPSolver::run_DP )

/*--------------------------------------------------------------------------*/
/*------------------------ BUILDING THE SOLUTION ---------------------------*/
/*--------------------------------------------------------------------------*/

// Reconstruct the optimal schedule by walking the DP backward. The
// output is written to P[] (power per time step) and U[] (commitment per
// time step), plus the label and the move of each on instant in U_lab[]
// and U_move[]. The walk alternates two phases:
//
//  - ON-phase (walk_on): given a state (t, tau, p) and its link, set
//    P[t]=p, U[t]=1, then step to the predecessor state recorded in the
//    link, at power p_{t-1}. The predecessor power is given by Wuijts
//    eq. (16): p_{t-1} is the point of the window of the move closest to
//    p_star of the predecessor (the corr-aware minimiser when the reserve
//    is rewarded). Iterate until tau reaches 1 (meaning the on-run just
//    started at this t) or t reaches 0 (meaning we hit the initial on state
//    from before the horizon). Returns the time at which the on-run starts
//    and the label of the off-state it restarted from.
//
//  - OFF-phase (handled in the main loop): a just-finished on-run starting
//    at t_start >= 1 means the preceding off-period at t_start - 1 was
//    caused by some earlier shutdown h, recoverable from f_ready_pred with
//    the label of the off-state. If h >= 0, we jump to the witness of
//    v_shutdown[h][.] and continue with walk_on. If h == -1, the off period
//    came from the initial state and backtracking ends.
//
// When the horizon terminates *off* (best_off < best_on), the chain is
// bootstrapped from f_any_pred[n-1] instead of an end-of-horizon on-state.

void ThermalUnitExtDPSolver::build_solution( void )
{
 std::fill( P.begin() , P.end() , 0.0 );
 std::fill( U.begin() , U.end() , false );
 std::fill( U_lab.begin() , U_lab.end() , 0 );
 std::fill( U_move.begin() , U_move.end() , -1 );

 // fast paths: nothing to recover from
 if( ! f_solved ) {
  stage = sol_OK;
  return;
  }

 const Index n = time_horizon;
 if( n == 0 ) {
  stage = sol_OK;
  return;
  }

 const Index E = std::max( off_labels() , Index( 1 ) );

 // choose the optimal terminal state: either some on-state at t = n-1
 // (for an on-termination) or c_off_any[n-1] (for an off-termination)
 double best_on = TUEDPINF;
 std::size_t best_i = 0;
 for( std::size_t i = 0 ; i < f_on[ n - 1 ].size() ; ++i )
  if( f_on[ n - 1 ][ i ].min_val < best_on ) {
   best_on = f_on[ n - 1 ][ i ].min_val;
   best_i = i;
   }
 double best_off = c_off_any[ n - 1 ];

 // walk_on: steps one on-run back from (t, tau, p) reached through the link
 // lk, writing P[] / U[] as it goes, and returns the time at which the run
 // started and the label of the off-state it restarted from. The caller
 // then decides whether (and where) to resume with an earlier on-run via
 // f_ready_pred[].
 // acap0 is the shut-down reserve cap of the CLOSING period
 // (bound_down[t+1]) when this on-run ends in a shut-down: the
 // transition into the closing period was priced with that capped band,
 // so its predecessor must be recovered with the same cap. Only the
 // first predecessor step is the closing one; interior steps (acap = -1)
 // use max_power as usual.
 auto walk_on = [ & ]( Index t , Index tau , double p , OnLink lk ,
                       double acap0 ) -> std::pair< Index , Index > {
  double acap = acap0;
  while( true ) {
   P[ t ] = p;
   U[ t ] = true;
   U_lab[ t ] = lk.lab;
   U_move[ t ] = lk.move;
   if( tau == 1 )
    return( std::make_pair( t , lk.off ) );    // first instant of this on-run
   if( t == 0 )
    return( std::make_pair( Index( 0 ) , Index( 0 ) ) );         // hit initial
								 // on state
								 // (init > 0)
   if( lk.back == BAD )
    // defensive: by the pruning invariants this never happens (a surviving
    // state at t was built from a then-surviving state at t-1)
    return( std::make_pair( t , lk.off ) );
   // recover the predecessor power. With no reserve this is Wuijts
   // eq. (16), the projection of the argmin of the predecessor onto the
   // window of the move; with reserve rewarded the transition minimised
   // F(q)+corr_t(q,p), so the corr-aware argmin must be used instead
   // (reserve_corr_argmin subsumes both and clamps to F's own domain,
   // which already carries the tau-1==1 start-up cap).
   const std::size_t idx = lk.back;
   const double p_prev =
    reserve_corr_argmin( f_F[ t - 1 ][ idx ] , delta_ramp_up[ t ] ,
                         delta_ramp_down[ t ] , t , p , acap ,
                         lk.win_up , lk.win_down );
   acap = -1.0;             // only the closing step carries the shut-down cap
   lk = f_link[ t - 1 ][ idx ];
   t   -= 1;
   tau -= 1;
   p = p_prev;
   }
  };

 // The path backward alternates between on-runs and off-periods. Each
 // on-run either ends at n-1 (best_on case) or just before an off-period
 // (best_off or intermediate case); each off-period was introduced by a
 // shutdown event at some index h, unless it is the initial off interval
 // from before the horizon. The loop below walks these segments until
 // either time 0 is reached, or the initial off state is reached.

 Index on_t = 0;
 Index on_tau = 0;
 double on_p = 0;
 OnLink on_lk{ 0 , BAD , 0 , -1 , 0.0 , 0.0 };
 double on_acap = -1.0;   // closing period's shut-down cap (-1 if on-to-end)
 bool have_on = false;

 // jump to the witness of the shutdown at the end of h with label e
 const auto at_shutdown = [ & ]( Index h , Index e ) {
  const Index k = h * E + e;
  on_t = h;
  on_tau = v_shutdown_tau[ k ];
  on_p = v_shutdown_p[ k ];
  on_lk = v_shutdown_link[ k ];
  // the shut-down cap bites the closing transition only below max_power,
  // as in compute_v_shutdown()
  on_acap = ( ( h + 1 < n ) &&
              ( bound_down[ h + 1 ] < max_power[ h ] - 1e-12 ) )
            ? double( bound_down[ h + 1 ] ) : -1.0;
  have_on = true;
  };

 // bootstrap the alternating on/off walk
 if( best_on <= best_off ) {
  // on-termination: the last on-run ends at the best on-state at n-1 -- no
  // shut-down closes it (the unit is on at the horizon end), so acap = -1.
  on_t = n - 1;
  on_tau = f_tau[ n - 1 ][ best_i ];
  on_p = f_on[ n - 1 ][ best_i ].argmin_p;
  on_lk = f_link[ n - 1 ][ best_i ];
  on_acap = -1.0;
  have_on = true;
  }
 else {
  // off-termination: the optimum ends off at n-1. The off period covers
  // [f_any_pred[n-1] + 1, n-1] (inclusive). We have nothing to write
  // on that range because P[] and U[] are already 0/false. If
  // f_any_pred[n-1] >= 0 we continue with the last shutdown event;
  // otherwise the unit has been off throughout the horizon and we're done.
  const int h = f_any_pred[ n - 1 ];
  if( h >= 0 )
   at_shutdown( Index( h ) , f_any_lab[ n - 1 ] );
  }

 // alternate on-runs and off-gaps until we reach the beginning of the
 // horizon (t_start == 0) or an off-gap that was inherited from before
 // the horizon (f_ready_pred == -1)
 while( have_on ) {
  const auto [ t_start , e ] = walk_on( on_t , on_tau , on_p , on_lk ,
                                        on_acap );
  have_on = false;
  if( t_start == 0 )
   break;
  // the on-run started at t_start, so t_start - 1 was off and ready with
  // label e. Find the shutdown event that produced that ready state
  const Index k = ( t_start - 1 ) * E + e;
  const int h = f_ready_pred[ k ];
  if( h < 0 )
   // the ready came from the initial off trail (pre-horizon); no
   // earlier on-run exists, so backtracking is complete
   break;
  // jump to the shutdown event and continue the walk; this on-run closes with
  // a shut-down at h (off at h+1), so its closing period is capped.
  at_shutdown( Index( h ) , f_ready_lab[ k ] );
  }

 // the schedule, as the DP has it (the unit built), for the bound of the
 // next run [see run_DP()]
 f_prev_P = P;
 f_prev_U = U;
 f_prev_move = U_move;
 f_prev_ok = true;

 stage = sol_OK;

 }  // end( ThermalUnitExtDPSolver::build_solution )

/*--------------------------------------------------------------------------*/
/*-------------- End File ThermalUnitExtDPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
