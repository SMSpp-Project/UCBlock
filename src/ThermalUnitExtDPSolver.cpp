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
 * the shutdown cost, ready to feed the long shutdown arc); with start-up
 * tiers, the ready value is kept by the duration of the off run, from the
 * minimum down time to the cold delay, for the last two instants only.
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

#include "ThermalUnitExtDPSolver.h"

#include "ThermalUnitBlock.h"

#include <mutex>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <ostream>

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

 // the estimate serves this call only [see set_value_estimate()]
 const double est = take_estimate();

 process_modifications();

 // back to the optimal schedule after the others [see new_var_solution()]
 if( f_alt_sols > 1 ) {
  if( stage == sol_OK )
   stage = dp_OK;
  f_alt_sols = 1;
  }

 if( stage < dp_OK ) {
  // the run bounded by the estimate, if it is used [see intUseEstimate],
  // and again without it if it has left no schedule within it
  f_est_lvl = ( f_use_est && f_bound_prune ) ? estimate_level( est )
                                             : TUEDPINF;
  run_DP();
  long retry = 0;
  if( f_est_lvl < TUEDPINF ) {
   ++f_num_est_limits;
   if( f_est_failed ) {
    ++f_num_est_retries;
    retry = 1;
    const double lvl = f_est_lvl;
    f_est_lvl = TUEDPINF;
    run_DP();
    f_est_lvl = lvl;
    }
   }
  if( logging() ) {  // the counters of the run [see get_dp_stats()]
   const auto prec = f_log->precision( 17 );
   *f_log << classname() << ": states built " << f_stats.built
          << " , kept " << f_stats.kept << " , peak " << f_stats.peak
          << " , bounded " << f_stats.bounded << " , pairs " << f_stats.pairs
          << " , dominated " << f_stats.dominated << " , trimmed "
          << f_stats.trimmed << " , split " << f_stats.split << " , value "
          << f_best_cost;
   if( f_stats.slack )
    *f_log << " , within slack " << f_stats.slack;
   if( f_stats.cut_pieces )
    *f_log << " , pieces cut " << f_stats.cut_pieces;
   if( f_stats.slack_inst )
    *f_log << " , at " << f_stats.slack_inst << " instants , lower bound "
           << get_lb();
   // the seconds of the bounds, of the cost-to-go and of the ascent of the
   // multipliers [see intWCtgIntervals and intBoundLag]
   if( f_bound_prune ) {
    *f_log << " , bounds time " << f_bnd_time << " , bounds W time "
           << f_bnd_wtime;
    if( f_bound_lag )
     *f_log << " , bounds LAG time " << f_bnd_ltime;
    }
   if( f_use_est ) {
    *f_log << " , estimate ";
    if( f_est_lvl < TUEDPINF )
     *f_log << f_est_lvl;
    else
     *f_log << "none";
    *f_log << " , retries " << retry;
    }
   *f_log << std::endl;
   f_log->precision( prec );
   }
  }

 if( stage < sol_OK ) {
  build_solution();
  // the majorants make the value of the dynamic program that of the
  // schedule found or more: the schedule is priced again, and get_lb()
  // starts from the value of the dynamic program [see intDomPieces]
  if( f_majorized && f_solved && ( ! has_design ) ) {
   const double raw = f_raw_value;
   const double v = schedule_cost( P , U , U_move );
   if( v < TUEDPINF ) {
    f_maj_gain = raw - v;
    f_best_cost = design_value( v );
    }
   }
  }

 assert( stage == sol_OK );
 if( f_cut_off )
  return( kCutOff );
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
 f_mu.u.clear();       // and the multipliers start again [see intBoundLag]
 f_mu.d.clear();

 }  // end( ThermalUnitExtDPSolver::load_parameters )

/*--------------------------------------------------------------------------*/

void ThermalUnitExtDPSolver::invalidate( change_kind what )
{
 // the cost of building the unit only changes the value of the schedule,
 // which is that of the unit built [see design_value()]
 if( what == eDesign ) {
  if( ( stage >= dp_OK ) && time_horizon ) {
   f_best_cost = design_value( f_raw_value );
   assert( f_solved == ( f_best_cost < TUEDPINF ) );
   }
  return;
  }

 // else the DP is run again from scratch; the schedule of the previous run,
 // for its bounding, survives a change of the costs only [see run_DP()]
 stage = start;
 if( what == eHistory ) {
  f_prev_ok = false;
  f_mu.u.clear();   // the multipliers start again [see intBoundLag]
  f_mu.d.clear();
  }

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
/*----------------------- THE BOUND OF THE COMPLETION ----------------------*/
/*--------------------------------------------------------------------------*/

// The cost-to-go of the relaxation of the file comment, which keeps the
// commitment with its minimum up and down times, its start-up and shut-down
// costs and its fixings, an instant on costing the least cost of being on
// there (the reward of the reserves on the whole band included) and an
// instant off 0. R[ k ] is the least cost of the instants after k of a
// schedule on at k that may shut down after k, O[ k ] that of a schedule off
// at k that may start up at k + 1, by the duration of its off run, whose
// start-up pays the tier; both are computed backwards, R[ k ] and O[ k ]
// needing only the values at the instants after k.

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
  PQFun G;
  const double m = least_on_cost( s , const_term[ s ] + qd[ s ] , disc[ s ] ,
                                  G );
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
  mag += ( can ? onmag[ s ] : 0.0 ) + switch_cost_scale( s );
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

 // O[ k ] is kept by the off layers [see su_layer_cost], the layer l being
 // off since mdt + l instants at k, which a start-up at k + 1 pays with its
 // tier: Ol holds the layers of k + 1 and then of k, O0[ k ] the layer 0,
 // that of a schedule that has just reached mdt instants off
 const Index Lr = std::max( Index( su_layer_cost.size() ) , Index( 1 ) );
 f_ctg_R.assign( n , 0.0 );
 std::vector< double > O0( n , 0.0 );
 std::vector< double > Ol( Lr , 0.0 ) , On( Lr );
 for( Index k = n - 1 ; k-- > 0 ; ) {
  // on at k: stay on at k + 1, or shut down, off at k + 1 , ... , k + mdt
  const Index ko = std::min( k + mdt , n - 1 );
  double sd = TUEDPINF;
  if( free_off( k + 1 , ko ) )
   sd = ( shutdown_costs.empty() ? 0.0 : shutdown_costs[ k + 1 ] ) +
        ( k + mdt <= n - 1 ? O0[ k + mdt ] : 0.0 );
  f_ctg_R[ k ] = std::min( on[ k + 1 ] + f_ctg_R[ k + 1 ] , sd );
  // off at k: stay off at k + 1, or start up at k + 1 and stay on until
  // e = k + mut, the end of the minimum up time (or of the horizon)
  const Index e = std::min( k + mut , n - 1 );
  const double su = on[ k + 1 ] + run( k + 1 , e ) + f_ctg_R[ e ] +
                    ( startup_costs.empty() ? 0.0 : startup_costs[ k + 1 ] );
  for( Index l = 0 ; l < Lr ; ++l )
   On[ l ] = std::min( fixed_on( k + 1 ) ? TUEDPINF
                                         : Ol[ std::min( l + 1 , Lr - 1 ) ] ,
                       su + ( su_layer_cost.empty() ? 0.0
                                                    : su_layer_cost[ l ] ) );
  std::swap( Ol , On );
  O0[ k ] = Ol[ 0 ];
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

// The bounds B^mu_t of intBoundLag and B^0_t of intCBRoles [see the file
// comment]: the multipliers by the ascent of the Base from those of the
// last run, on the root of the relaxation, and the cost-to-go of the
// commitment with the minima by role at them and at 0, the latter only if
// the multipliers are not 0; neither on a unit whose states carry labels.
// Their tolerance is that of the stop of ThermalUnitDPSolver by the
// continuation, with the rounding of the sums of completion_bound().

void ThermalUnitExtDPSolver::prepare_lag_bound( double sigma )
{
 f_lag_ctg.A.clear();
 f_lag_ctg0.A.clear();
 const Index T = time_horizon;
 const bool lag = f_bound_prune && ( f_bound_lag & 5 ) && ( ! has_labels() );
 bool roles = f_bound_prune && f_cb_roles && ( ! has_labels() );
 if( ( ! ( lag || roles ) ) || ( T == 0 ) )
  return;

 if( lag ) {
  using steady = std::chrono::steady_clock;
  const auto tl = logging() ? steady::now() : steady::time_point();
  // the multipliers of the last run, or 0 if the horizon or the quadratic
  // term have changed since
  if( ( f_mu.u.size() != T + 1 ) || ( f_mu_quad != quad_term ) ) {
   f_mu.u.assign( T + 1 , 0 );
   f_mu.d.assign( T + 1 , 0 );
   }
  f_mu_quad = quad_term;
  LagCtg c;
  const auto oracle = [ & ]( const LagMin & m ,
                             std::vector< LagRun > & runs ) {
   lag_ctg( m , c , &runs );
   return( c.root );
   };
  LagMin best;
  lag_adagrad( f_mu , f_lag_steps , false , sigma , oracle , best );
  lag_ctg( best , f_lag_ctg );
  f_lag_lin.assign( T , 0 );
  bool zero = true;
  for( Index t = 0 ; t + 1 < T ; ++t ) {
   f_lag_lin[ t ] = f_mu.d[ t + 1 ] - f_mu.u[ t + 1 ];
   zero = zero && ( f_mu.u[ t + 1 ] == 0 ) && ( f_mu.d[ t + 1 ] == 0 );
   }
  f_lag_tol = 3 * f_lag_ctg.eta * double( T + 1 ) + f_ctg_eps;
  if( zero )     // the bound at 0 is this one
   roles = false;
  if( logging() )
   f_bnd_ltime = std::chrono::duration< double >( steady::now() -
                                                  tl ).count();
  }

 if( roles ) {
  const LagMu z0{ std::vector< double >( T + 1 , 0 ) ,
                  std::vector< double >( T + 1 , 0 ) };
  LagMin m0;
  lag_minima( z0 , false , sigma , m0 );
  lag_ctg( m0 , f_lag_ctg0 );
  f_lag_tol0 = 3 * f_lag_ctg0.eta * double( T + 1 ) + f_ctg_eps;
  }
 }

/*--------------------------------------------------------------------------*/

bool ThermalUnitExtDPSolver::lag_bound( Index t , Index tau , const PQFun & F ,
                                        const OnSlot & m , double lev ) const
{
 // the least of the run that goes on at t + 1, with the term of the row
 // t + 1 in p_t, and of the shut-down at t + 1, past the minimum up time
 const Index mut = std::max( min_up_time , Index( 1 ) );
 const auto drop = [ & ]( const LagCtg & c , double lin , double tol ) {
  double b = TUEDPINF;
  const double go = lag_continue( c , t , tau );
  if( go < TUEDPINF )
   b = ( lin != 0 ? min_lin( F , lin ) : m.min_val ) + go;
  if( ( tau >= mut ) && ( c.S[ t ] < TUEDPINF ) )
   b = std::min( b , m.min_val + c.S[ t ] );
  // with no completion in the relaxation the state is kept: the boxes of
  // the roles are those of the relaxation, which a rounding may make empty
  return( ( b < TUEDPINF ) && ( b - tol > lev ) );
  };
 if( ( ! f_lag_ctg.A.empty() ) && drop( f_lag_ctg , f_lag_lin[ t ] ,
                                        f_lag_tol ) )
  return( true );
 return( ( ! f_lag_ctg0.A.empty() ) && drop( f_lag_ctg0 , 0 , f_lag_tol0 ) );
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
//  - the OFF-side values c_off_ready[t][l][e] (ready to restart, layer l
//    of the duration, label e), kept for t - 1 and t only, and
//    c_off_any[t] (regardless of duration and label), plus their
//    back-pointers, those of a restart being copied into its link;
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
//  - c_off_ready[t][l][e] = min over the ways of being ready at t with
//    label e: stay ready from t-1 (label idle_label( t , e' , 1 ) == e,
//    layer l - 1, or l itself if it is the last one), the long shutdown arc
//    from t - mdt (label idle_label( t - mdt + 1 , e' , mdt ) == e, layer
//    0), and the initial off trail (label
//    idle_label( 0 , shut_label( 0 , init_label() ) , t + 1 ) == e, layer
//    of its duration);
//  - new F^{1,lab}_t built from c_off_ready[t-1][l][e] plus the tier of
//    the layer l with start_label( t , e ) == lab (restart arc);
//  - new F^{tau+1,lab}_t built from each surviving F^{tau,lab'}_{t-1} and
//    each move out of lab' via sliding_min_corr + add_quadratic;
//  - prune the new list (pairwise domination check);
//  - finally v_shutdown[t][e] is the min over surviving tau >= mut of
//    F^{tau,lab}_t(p) restricted to [P, SD_{t+1}], with
//    shut_label( t , lab ) == e.
//
// The pruning is the key to speed: without it the number of F entries grows
// ~ n per time step, making the DP O(n^2) overall; with it the surviving set
// stays small for a thermal unit (often one state per instant), while the
// labels of a nuclear unit, which keep apart states that the run-length
// alone would compare, may leave hundreds.

void ThermalUnitExtDPSolver::run_DP( void )
{
 f_stats = DPStats();
 f_stats.sigma = dom_slack();
 f_majorized = f_cut_off = f_est_failed = false;
 f_maj_gain = 0;
 f_bnd_time = f_bnd_wtime = f_bnd_ltime = 0;
 f_lag_ctg.A.clear();
 f_lag_ctg0.A.clear();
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
 f_stats.pieces_at.assign( n , 0 );
 f_stats.bounded_at.assign( n , 0 );
 const Index E = std::max( off_labels() , Index( 1 ) );  // off labels
 const Index NL = std::max( on_labels() , Index( 1 ) );  // on labels
 // the off layers by the duration of the off run [see su_layer_cost], and
 // the ready values of an instant, rdy( t ) + l * E + e being the entry of
 // the layer l and the label e at t: only those of t - 1 are read at t, and
 // the backward pass reads those of a restart from its link, hence two
 // slices are kept, that of t at ( t mod 2 ) Lr E
 const Index Lr = std::max( Index( su_layer_cost.size() ) , Index( 1 ) );
 const Index RE = Lr * E;
 const auto rdy = [ RE ]( Index t ) { return( ( t & 1 ) * RE ); };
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
   pool_give( f_scratch , f );
 f_F   .resize( n );
 f_tau .resize( n );
 f_on  .resize( n );
 f_link.resize( n );
 f_dom .resize( n );
 for( auto & v : f_F    ) v.clear();
 for( auto & v : f_tau  ) v.clear();
 for( auto & v : f_on   ) v.clear();
 for( auto & v : f_link ) v.clear();
 for( auto & v : f_dom  ) v.clear();
 c_off_ready    .assign( 2 * RE , TUEDPINF );
 c_off_any      .assign( n , TUEDPINF );
 v_shutdown     .assign( n * E , TUEDPINF );
 v_shutdown_tau .assign( n * E , 0 );
 v_shutdown_p   .assign( n * E , 0.0 );
 v_shutdown_link.assign( n * E , OnLink{ 0 , BAD , 0 , -1 , 0.0 , 0.0 } );
 f_ready_pred   .assign( 2 * RE , -1 );
 f_ready_lab    .assign( 2 * RE , 0 );
 f_any_pred     .assign( n , -1 );
 f_any_lab      .assign( n , 0 );

 // mut / mdt: at least 1, since shut-down and re-start cannot happen in
 // the same instant regardless of the values coming from the Block
 const Index mut = std::max( min_up_time   , Index( 1 ) );
 const Index mdt = std::max( min_down_time , Index( 1 ) );

 // whether the unit (if on at the initial state) is still inside a start-up
 // or shut-down trajectory at t = 0 and so cannot shut down at t = 0 (which
 // pays c^sd_0): it must stay on for at least t = 0. This forbids both the
 // off-at-0 seeding *and* the init-ready term of the off-side recurrence for
 // the shut-down at t = 0. See the t = 0 seeding below.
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
 // the sigma of the tolerance of the bounding, as in ThermalUnitDPSolver:
 // the sum over the instants of the absolute values of the costs (the
 // largest one the power can give, the fixed, start-up, shut-down and move
 // costs and the least cost of being on), which covers the rounding of the
 // values of the states and of the bounds
 double sigma = 0;
 for( Index s = 0 ; s < n ; ++s )
  sigma += cost_scale( s ) +
           std::abs( const_term[ s ] + reactive_delta[ s ] ) +
           std::abs( min_move_cost( s ) );
 for( Index t = n - 1 ; t-- > 0 ; ) {
  const Index s = t + 1;
  PQFun G;
  double m = least_on_cost( s , const_term[ s ] + reactive_delta[ s ] ,
                            eff_disc[ s ] , G );
  if( m < TUEDPINF )
   sigma += std::abs( m );
  if( m < TUEDPINF )
   m += std::min( 0.0 , ( startup_costs.empty() ? 0.0
                                                 : startup_costs[ s ] ) +
                        least_su_tier() ) +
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
 // the cutoff, which bounds as an incumbent with no schedule would, on a
 // unit with no design variable [see intUseCutOff]; dblUpCutOff is on the
 // value of the unit, the paths are without the reactive power; the bound
 // of the estimate likewise [see intUseEstimate]
 const double cut_c = ( f_use_cut && ( ! has_design ) &&
                        std::isfinite( f_up_cut ) ) ?
                      f_up_cut - reactive_value() : TUEDPINF;
 const double cut = std::min( cut_c , f_est_lvl );
 // where the schedule of f_ub comes from [see Incumbent]
 f_inc = Incumbent();
 const auto ub_tol = [ & ]( double u ) {
  return( 1e-9 * ( 1 + std::abs( u ) + sigma ) );
  };
 // the cost-to-go of build_ramp_ctg(), computed at the first instant with
 // more than intWCtgMinStates on-states to bound, with the intervals for
 // the tent of the reserve band of intWCtgIntervals: by default none, as
 // with K < 0, and below -1 no cost-to-go at all
 const bool wtent = ( f_wctg_intervals < 0 ) ||
                    ( ( f_wctg_intervals == 0 ) && ( n < 128 ) );
 const int wctg_K = wtent ? 0 : ( f_wctg_intervals > 0 ? f_wctg_intervals
                                                       : int( n / 8 ) );
 // the times of the bounds, of the cost-to-go and of the ascent are taken
 // only for the log
 using steady = std::chrono::steady_clock;
 const auto since = []( steady::time_point t0 ) {
  return( std::chrono::duration< double >( steady::now() - t0 ).count() );
  };
 f_wctg.clear();
 f_lwctg.clear();
 f_lwidx.clear();
 bool w_ready = false;
 // the schedule of the last run is still feasible if only the costs have
 // changed since [see guts_of_process_modifications()]: its cost at the
 // current costs [see schedule_cost()] bounds the optimal value from above
 if( f_prev_ok && ( f_prev_U.size() == n ) ) {
  f_ub = schedule_cost( f_prev_P , f_prev_U , f_prev_move );
  f_inc.kind = Incumbent::ePrevious;
  }
 // without a previous schedule, one from 0 by the cost-to-go [see
 // rollout()]
 const bool roll = ( f_inc.kind != Incumbent::ePrevious );
 const auto rollout_ub = [ & ]( void ) {
  if( ! rollout( f_roll_P , f_roll_U , f_roll_L , f_roll_M ) )
   return;
  const double v = schedule_cost( f_roll_P , f_roll_U , f_roll_M );
  if( v < f_ub ) {
   f_ub = v;
   f_inc = { Incumbent::eRollout , 0 , 0 , 0.0 };
   }
  };
 // the off-trail of t can be completed by staying off
 const auto off_ub = [ & ]( Index t ) {
  if( ( t + 1 < n ) && f_has_fixings && ( nxt_on[ t + 1 ] < n ) )
   return;
  if( c_off_any[ t ] < f_ub ) {
   f_ub = c_off_any[ t ];
   f_inc = { Incumbent::eOff , t , 0 , 0.0 };
   }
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
    const double p = argmin_piece( q );
    const double v = eval_piece( q , p );
    if( v < f_ub ) {
     f_ub = v;
     f_inc = { Incumbent::eHold , t , i , p };
     }
    }
   }
  };
 // remove the states whose minimum plus f_lbsuf[ t ], or plus the bound of
 // completion_bound() that depends on the run-length, exceeds f_ub, up to a
 // relative tolerance, and those for which F + W^on_t does; the domain of
 // the others is cut to the sublevel set of F + W^on_t, an interval
 const auto bound_states = [ & ]( Index t , std::vector< PQFun > & v_F ,
                                  std::vector< Index > & v_tau ,
                                  std::vector< OnSlot > & v_on ,
                                  std::vector< OnLink > & v_link ) {
  if( ! f_bound_prune ) return;
  // the cost-to-go, from t on only, where it is read, each start-up paying
  // the tier of its off layer, and the one per label, which keeps the rules
  // [see intWCtg]; from 0, before an incumbent exists, for the schedule of
  // rollout(), which may give the first one
  if( ( ! w_ready ) && ( f_wctg_mode > 0 ) && ( f_wctg_intervals >= -1 ) &&
      ( roll || ( f_ub < TUEDPINF ) ) &&
      ( v_F.size() > std::size_t( std::max( f_wctg_min , 0 ) ) ) ) {
   const auto tw = logging() ? steady::now() : steady::time_point();
   build_ramp_ctg( wctg_K , false , roll ? 0 : t , true );
   if( has_labels() && ( f_wctg_mode > 1 ) )
    build_ramp_ctg( wctg_K , true , roll ? 0 : t , true );
   if( logging() )
    f_bnd_wtime += since( tw );
   w_ready = true;
   if( roll )
    rollout_ub();
   }
  const double ub = std::min( f_ub , cut );
  if( ub >= TUEDPINF ) return;
  if( ( ! cb_ready ) && ( v_F.size() > completion_bound_after() ) ) {
   prepare_completion_bound( eff_disc , reactive_delta );
   prepare_lag_bound( sigma );
   cb_ready = true;
   }
  const double lev = ub + ub_tol( ub ) - f_lbsuf[ t ];
  std::size_t out = 0;
  const double ulev = lev + f_lbsuf[ t ];
  const bool wb = ( ! f_wctg.empty() ) && ( t + 1 < n );
  const double wlev = ulev + f_wctg_eps;
  const bool lw = has_labels() && ( ! f_lwidx.empty() ) && ( t + 1 < n );
  const double lwlev = ulev + f_lwctg_eps;
  const bool lb = cb_ready && ( t + 1 < n ) &&
                  ( ( ! f_lag_ctg.A.empty() ) || ( ! f_lag_ctg0.A.empty() ) );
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
    const PQFun & Wl = label_ctg( t , v_link[ i ].lab );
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
   // the Lagrangian bounds [see intBoundLag and intCBRoles]
   if( ( ! drop ) && lb &&
       lag_bound( t , v_tau[ i ] , v_F[ i ] , v_on[ i ] , ulev ) )
    drop = true;
   if( drop ) {
    ++f_stats.bounded;
    ++f_stats.bounded_at[ t ];
    pool_give( f_scratch , v_F[ i ] );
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
 const auto bound = [ & ]( Index t , std::vector< PQFun > & v_F ,
                           std::vector< Index > & v_tau ,
                           std::vector< OnSlot > & v_on ,
                           std::vector< OnLink > & v_link ) {
  if( ! logging() ) {
   bound_states( t , v_F , v_tau , v_on , v_link );
   return;
   }
  const auto tb = steady::now();
  bound_states( t , v_F , v_tau , v_on , v_link );
  f_bnd_time += since( tb );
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
 // the run-wide cache of label_dominance(), which only depends on the two
 // labels, kept from a run to the next one unless the labels change
 auto * gc = label_dom_cache( m_ldom_g , NL );
 const auto count_kept = [ & ]( Index t , const std::vector< PQFun > & v_F ) {
  f_stats.kept += v_F.size();
  f_stats.peak = std::max( f_stats.peak ,
                           static_cast< unsigned long long >( v_F.size() ) );
  for( const auto & F : v_F )
   f_stats.pieces_at[ t ] += F.size();
  f_stats.pieces += f_stats.pieces_at[ t ];
  };
 // the lists of instant t are kept until the backward pass, but they are
 // built in the buffers m_new_*, with the capacity of all the states built
 // there, most of which the pruning removes: the states kept are moved to
 // the lists that instant t had in the last run, emptied at the reset with
 // their capacity, which grow only if they are short, and the buffers go
 // back to m_new_* for the next instant; at t = 0, built in place, the
 // lists are given the size of the states kept
 const auto fit1 = []( auto & list , auto & buf , Index t ) {
  if( t == 0 ) {
   list.shrink_to_fit();
   return;
   }
  buf.assign( std::make_move_iterator( list.begin() ) ,
              std::make_move_iterator( list.end() ) );
  list.swap( buf );
  buf.clear();
  };
 const auto fit = [ & ]( Index t ) {
  fit1( f_F   [ t ] , m_new_F    , t );
  fit1( f_tau [ t ] , m_new_tau  , t );
  fit1( f_on  [ t ] , m_new_on   , t );
  fit1( f_link[ t ] , m_new_link , t );
  };
 // once the instant t + 1 is done, the value functions of t are only read
 // by the backward pass, which only needs their DomArgmin if no reserve is
 // rewarded at t + 1 [see f_dom]
 const auto release = [ & ]( Index t ) {
  auto & Ft = f_F[ t ];
  if( reserve_rewarded( t + 1 ) ||
      std::any_of( Ft.begin() , Ft.end() ,
                   []( const PQFun & F ) { return( F.empty() ); } ) )
   return;
  f_dom[ t ].resize( Ft.size() );
  for( std::size_t i = 0 ; i < Ft.size() ; ++i ) {
   f_dom[ t ][ i ] = dom_argmin( Ft[ i ] );
   pool_give( f_scratch , Ft[ i ] );
   }
  std::vector< PQFun >().swap( Ft );
  };
 // j can do what i can if it reaches the minimum up time no later, the
 // run-length only gating the shut-down; with intDomination 0 only if it is
 // past the minimum up time
 const auto young = [ & ]( Index tau_j , Index tau_i ) {
  if( ! f_dom_young )
   return( tau_j >= mut );
  return( ! ( ( tau_j < tau_i ) && ( tau_j < mut ) ) );
  };
 // whether label a dominates label b with no offset [see
 // label_dominance()], in the cache that prune_states() shares
 const auto ldom = [ & ]( Index a , Index b ) {
  if( ! gc )
   return( label_dominance( a , b ) == 1 );
  signed char & d = ( *gc )[ std::size_t( a ) * NL + b ];
  if( d < 0 )
   d = static_cast< signed char >( label_dominance( a , b ) );
  return( d == 1 );
  };
 // at an instant with no removal within the slack, the value functions
 // replaced by majorants within it with fewer pieces [see intDomPieces],
 // the instant counting as one with a removal; a state so changed does not
 // keep the order of its predecessor any more [see m_shrunk]
 const double sig = dom_slack();
 const auto majorize = [ & ]( std::vector< PQFun > & v_F ,
                              std::vector< OnSlot > & v_on ,
                              unsigned long long slack ) {
  if( ( ! f_dom_pieces ) || ( ! ( sig > 0 ) ) || slack )
   return;
  unsigned long long cut = 0;
  for( std::size_t i = 0 ; i < v_F.size() ; ++i )
   if( const auto r = chord_majorant( v_F[ i ] , sig ) ) {
    cut += r;
    const auto vp = min_over( v_F[ i ] , - TUEDPINF , TUEDPINF );
    v_on[ i ] = { vp.first , vp.second };
    m_shrunk[ i ] = 1;
    }
  if( cut ) {
   f_stats.cut_pieces += cut;
   ++f_stats.slack_inst;
   f_stats.slack_cost += sig;
   f_majorized = true;
   }
  };
 auto prune = [ & ]( Index t , std::vector< PQFun > & v_F ,
                     std::vector< Index > & v_tau ,
                     std::vector< OnSlot > & v_on ,
                     std::vector< OnLink > & v_link ) {
  m_shrunk.assign( v_F.size() , 0 );
  if( v_F.size() <= 1 ) {
   majorize( v_F , v_on , 0 );
   std::swap( m_shrunk , m_shrunk_prev );
   return;
   }
  // the incremental domination: a state reached by a move of window
  // { delta } out of a state at t - 1 whose domain it keeps, shifted by
  // delta, is the value function of the latter at p - delta plus a function
  // that only depends on p and on the tag of the move. Hence two such
  // states with the same tag and the same delta, whose predecessors
  // could be compared at t - 1 and were not trimmed there, compare as their
  // predecessors did at the end of the pruning at t - 1, i.e., neither
  // removes nor trims the other (a state is only restricted afterwards as
  // the dominating one, which changes nothing), unless the one that may be
  // dominated is trimmed in the meantime; the predecessors are those of a
  // domination with no offset, which could change from an instant to the
  // next one
  m_carried.assign( v_F.size() , 0 );
  for( std::size_t i = 0 ; t && ( i < v_F.size() ) ; ++i ) {
   const auto & lk = v_link[ i ];
   if( ( lk.back == BAD ) || ( lk.win_up != - lk.win_down ) ||
       m_shrunk_prev[ lk.back ] )
    continue;
   const PQFun & G = f_F[ t - 1 ][ lk.back ];
   m_carried[ i ] = ( v_F[ i ].front().left == G.front().left + lk.win_up ) &&
                    ( v_F[ i ].back().right == G.back().right + lk.win_up );
   }
  const std::size_t nc = m_carried.size();
  PruneCount cnt;
  prune_states( f_scratch , v_F ,
		[ & ]( std::size_t i ) { return( v_link[ i ].lab ); } ,
		[ & ]( std::size_t j , std::size_t i ) {
		 return( young( v_tau[ j ] , v_tau[ i ] ) ); } ,
		[ & ]( std::size_t i , std::pair< double , double > m ) {
		 v_tau.push_back( v_tau[ i ] );
		 v_on.push_back( { m.first , m.second } );
		 v_link.push_back( v_link[ i ] );
		 m_shrunk.push_back( 0 ); } ,
		[ & ]( std::size_t i , std::pair< double , double > m ) {
		 v_on[ i ] = { m.first , m.second };
		 m_shrunk[ i ] = 1; } ,
		m_prune , gc , NL ,
		0.0 , label_offset( t ) , dom_slack() , cnt ,
		[ & ]( std::size_t j , std::size_t i ) {
		 if( ( j >= nc ) || ( i >= nc ) || ( ! m_carried[ j ] ) ||
		     ( ! m_carried[ i ] ) || m_shrunk[ i ] ||
		     ( v_link[ j ].move != v_link[ i ].move ) ||
		     ( v_link[ j ].win_up != v_link[ i ].win_up ) )
		  return( false );
		 const std::size_t pj = v_link[ j ].back;
		 const std::size_t pi = v_link[ i ].back;
		 return( young( f_tau[ t - 1 ][ pj ] , f_tau[ t - 1 ][ pi ] ) &&
			 ldom( f_link[ t - 1 ][ pj ].lab ,
			       f_link[ t - 1 ][ pi ].lab ) ); } );
  f_stats.pairs += cnt.pairs;
  f_stats.dominated += cnt.dominated;
  f_stats.trimmed += cnt.trimmed;
  f_stats.split += cnt.split;
  f_stats.slack += cnt.slack;
  f_stats.slack_inst += ( cnt.slack > 0 );
  f_stats.slack_cost += cnt.excess;
  const auto & keep = m_prune.keep;
  // compact in-place, preserving order
  std::size_t out = 0;
  for( std::size_t i = 0 ; i < v_F.size() ; ++i )
   if( keep[ i ] ) {
    if( out != i ) {
     v_F     [ out ] = std::move( v_F  [ i ] );
     v_tau   [ out ] = v_tau   [ i ];
     v_on    [ out ] = v_on    [ i ];
     v_link  [ out ] = v_link  [ i ];
     m_shrunk[ out ] = m_shrunk[ i ];
     }
    ++out;
    }
  v_F   .resize( out );
  v_tau .resize( out );
  v_on  .resize( out );
  v_link.resize( out );
  m_shrunk.resize( out );
  majorize( v_F , v_on , cnt.slack );
  std::swap( m_shrunk , m_shrunk_prev );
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
     const OnLink lk{ mv.lab , Index( i ) , 0 , mv.tag , mv.win_up ,
                     mv.win_down };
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
      if( ( k2 != k ) && same( OnLink{ m_moves[ k2 ].lab , Index( i ) , 0 ,
                                       m_moves[ k2 ].tag ,
                                       m_moves[ k2 ].win_up ,
                                       m_moves[ k2 ].win_down } ) )
       ++nh;
     const auto vp = shut_read_moved( f_scratch , sc , t ,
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
     PQFun F = pool_take( f_scratch );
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
  // satisfied at t = 0, and the unit may shut down at t = 0, paying the
  // shut-down cost c^sd_0 of that instant, and be off at t = 0: the
  // OFF-side values are seeded accordingly, otherwise the DP misses every
  // schedule that starts off (with high linear costs typically the
  // cheapest one).
  //
  // This shut-down at t = 0 is forbidden, however, when the unit
  // could not actually have shut down at the end of t = -1, i.e. when it is
  // still inside a start-up or a shut-down trajectory at t = 0:
  //  - START-UP: initial_power < min_power[0] (the unit is below minimum
  //    power, ramping up) *and* the Block has ramp-up limits (has_ramp_up,
  //    i.e., DeltaRampUp is not empty), as in rollout(); ThermalUnitBlock
  //    then requires initial_power + delta_ramp_up[0] >= min_power[0]
  //    (RampUpConstraints), and the MILP keeps the unit on until it reaches
  //    min power.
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
   // least mdt long; this only happens when mdt <= 1, and then it is in the
   // layer 0 of mdt instants off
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
   // F^1_0(p) = f_0(p) + SUC[0] + kappa_{s(-tau_0)} on [P, min(Pbar, SU)]:
   // the restart arc pays the start-up cost and the tier of the time off,
   // and constrains p by the start-up ramp limit
   double lo = min_power[ 0 ];
   double hi = std::min( max_power[ 0 ] , bound_on[ 0 ] );
   start_labels( 0 , e0 , m_start_labs );
   for( const auto & [ lab0 , rng ] : m_start_labs ) {
    const double lo0 = std::max( lo , rng.first );
    const double hi0 = std::min( hi , rng.second );
    if( lo0 > hi0 + 1e-12 )
     continue;
    // after - init_up_down_time instants off
    double suc = startup_costs.empty() ? 0.0 : startup_costs[ 0 ];
    if( ! su_layer_cost.empty() )
     suc += su_tier( Index( - init_up_down_time ) );
    PQFun F = pool_take( f_scratch );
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
   // in the layer of the - init_up_down_time + 1 instants off
   if( ( Index( - init_up_down_time ) + 1 >= mdt ) && ( e0 != NO_LABEL ) ) {
    const Index l = std::min( Index( - init_up_down_time ) + 1 - mdt ,
                              Lr - 1 );
    const Index e = l * E + idle_label( 0 , e0 , 1 );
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

 prune( 0 , f_F[ 0 ] , f_tau[ 0 ] , f_on[ 0 ] , f_link[ 0 ] );
 count_kept( 0 , f_F[ 0 ] );
 hold_ub( 0 , f_F[ 0 ] , f_link[ 0 ] );
 fit( 0 );

 // cheapest ready off-state of each on label a restart can land in, and the
 // off label it comes from
 std::vector< double > rs_best( NL );
 std::vector< Index > rs_off( NL );
 // the range of the landing power that goes with each of those labels
 std::vector< std::pair< double , double > > rs_rng( NL );

 // ----------------------------------------------------- main loop: t >=1 -
 for( Index t = 1 ; t < n ; ++t ) {

  // the slice of t, which held that of t - 2
  std::fill( c_off_ready.begin() + rdy( t ) ,
             c_off_ready.begin() + rdy( t ) + RE , TUEDPINF );
  std::fill( f_ready_pred.begin() + rdy( t ) ,
             f_ready_pred.begin() + rdy( t ) + RE , -1 );
  std::fill( f_ready_lab.begin() + rdy( t ) ,
             f_ready_lab.begin() + rdy( t ) + RE , 0 );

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
  // the layer l of the run of mdt + l instants off ending at t, the last one
  // for the longer runs too
  const auto relax_ready = [ & ]( Index l , Index e , double v , int h ,
                                  Index eh ) {
   const Index k = rdy( t ) + l * E + e;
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
  //  - if init_up_down_time > 0 but >= mut, the unit can shut down at
  //    t = 0 (mut is already satisfied, and the shut-down pays c^sd_0), so
  //    the in-horizon off run is t + 1 instants.
  // It spans the off instants [ 0 , t ] directly, so it must be checked
  // against the fixed-ON instants (which the per-instant kill below cannot
  // intercept)
  if( ( ! f_has_fixings ) || ( nxt_on[ 0 ] > t ) ) {
   bool init_ready = false;
   // the instants of the off run by the end of t
   Index len = t + 1;
   if( ( init_up_down_time <= 0 ) &&
       ( Index( - init_up_down_time ) + t + 1 >= mdt ) ) {
    init_ready = true;
    len += Index( - init_up_down_time );
    }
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
    relax_ready( std::min( len - mdt , Lr - 1 ) ,
                 idle_label( 0 , e0 , t + 1 ) , sdc0 , -1 , 0 );
    }
   }
  // the "long shutdown arc" spans the off instants [ t - mdt + 1 , t ]
  // directly, so it must be checked against the fixed-ON instants too
  if( ( t >= mdt ) &&
      ( ( ! f_has_fixings ) || ( nxt_on[ t - mdt + 1 ] > t ) ) ) {
   const Index h = t - mdt;
   for( Index e = 0 ; e < E ; ++e )
    if( v_shutdown[ h * E + e ] < TUEDPINF )
     relax_ready( 0 , idle_label( h + 1 , e , mdt ) ,
                  v_shutdown[ h * E + e ] , int( h ) , e );
   }
  // the label after one more instant off does not depend on the layer; a
  // layer not cheaper than a younger one is dominated by it, since both
  // age alike and the tiers do not decrease with the duration
  for( Index e = 0 ; e < E ; ++e ) {
   Index ie = 0;
   bool has_ie = false;
   double young = TUEDPINF;
   for( Index l = 0 ; l < Lr ; ++l ) {
    const Index k = rdy( t - 1 ) + l * E + e;
    if( c_off_ready[ k ] >= young )
     continue;
    young = c_off_ready[ k ];
    if( ! has_ie ) {
     ie = idle_label( t , e , 1 );
     has_ie = true;
     }
    relax_ready( std::min( l + 1 , Lr - 1 ) , ie , c_off_ready[ k ] ,
                 f_ready_pred[ k ] , f_ready_lab[ k ] );
    }
   }

  if( fixed_on( t ) ) {   // the unit cannot be off at t: kill all the OFF
   c_off_any [ t ] = TUEDPINF;   // states (the "stay off" paths through t
   f_any_pred[ t ] = -1;         // die here, the arcs jumping over t have
   for( Index e = 0 ; e < RE ; ++e ) {  // been checked above)
    c_off_ready [ rdy( t ) + e ] = TUEDPINF;
    f_ready_pred[ rdy( t ) + e ] = -1;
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
  //     + c_off_ready[t-1][l][e] + the tier of the layer l, with lab =
  //     start_label( t , e ), defined for p in [P, min(Pbar, SU)]; for each
  //     lab only the cheapest l and e are kept. Only built if some
  //     c_off_ready[t-1][.][.] is finite (otherwise the unit cannot legally
  //     restart at t).
  if( ! fixed_off( t ) ) {
   std::fill( rs_best.begin() , rs_best.end() , TUEDPINF );
   for( Index e = 0 ; e < E ; ++e ) {
    // the cheapest layer of e, with the tier of its duration
    double c = TUEDPINF;
    Index lc = 0;
    for( Index l = 0 ; l < Lr ; ++l ) {
     double v = c_off_ready[ rdy( t - 1 ) + l * E + e ];
     if( v >= TUEDPINF )
      continue;
     if( ! su_layer_cost.empty() )
      v += su_layer_cost[ l ];
     if( v < c ) {
      c = v;
      lc = l;
      }
     }
    if( c >= TUEDPINF )
     continue;
    start_labels( t , e , m_start_labs );
    for( const auto & [ lab , rng ] : m_start_labs )
     if( c < rs_best[ lab ] ) {
      rs_best[ lab ] = c;
      rs_off [ lab ] = lc * E + e;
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
    PQFun F = pool_take( f_scratch );
    F.push_back( { quad_term[ t ] , linear_term[ t ] ,
                   const_term[ t ] + suc + rs_best[ lab ] +
                   reactive_delta[ t ] ,
                   lol , hil } );
    add_pwq( F , eff_disc_su[ t ] );  // start-up: reserve band under bound_on
    auto [ v , p ] = min_over( F , lol , hil );
    m_new_F   .push_back( std::move( F ) );
    m_new_tau .push_back( 1 );
    m_new_on  .push_back( { v , p } );
    // the link keeps the shut-down that the off-state comes from, and its
    // label, for the backward pass
    const Index k = rdy( t - 1 ) + rs_off[ lab ];
    m_new_link.push_back( { lab , BAD , f_ready_lab[ k ] , -1 , 0.0 , 0.0 ,
                            f_ready_pred[ k ] } );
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
   move_steps( f_scratch , f_F[ t - 1 ][ i ] , t , m_moves , Plo , Phi ,
               -1.0 , m_stepF );
   for( std::size_t k = 0 ; k < m_moves.size() ; ++k ) {
    const OnMove & mv = m_moves[ k ];
    PQFun F = std::move( m_stepF[ k ] );
    if( F.empty() ) {           // intersection with [Plo, Phi] empty
     pool_give( f_scratch , F );  // the unused buffer back to the pool
     continue;
     }
    // g^0 for period t is folded into corr (=g(p,min(A,B))) inside
    // sliding_min_corr, so no separate eff_disc add here (keeps F
    // exactly convex).
    auto [ v , p ] = min_over( F , Plo , Phi );
    m_new_F   .push_back( std::move( F ) );
    m_new_tau .push_back( f_tau[ t - 1 ][ i ] + 1 );
    m_new_on  .push_back( { v , p } );
    m_new_link.push_back( { mv.lab , Index( i ) , 0 , mv.tag ,
                            mv.win_up , mv.win_down } );
    }
   }

  // pruning of the new list by the bounds
  f_stats.built += m_new_F.size();
  off_ub( t );
  bound( t , m_new_F , m_new_tau , m_new_on , m_new_link );

  // hand the build buffers over to f_F[t] (emptied at reset), whose lists
  // take their place until fit()
  f_F   [ t ].swap( m_new_F );
  f_tau [ t ].swap( m_new_tau );
  f_on  [ t ].swap( m_new_on );
  f_link[ t ].swap( m_new_link );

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
  prune( t , f_F[ t ] , f_tau[ t ] , f_on[ t ] , f_link[ t ] );
  count_kept( t , f_F[ t ] );
  hold_ub( t , f_F[ t ] , f_link[ t ] );
  fit( t );
  release( t - 1 );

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

 // the bounding has cut every schedule as good as the incumbent, which only
 // the rounding and the domination within dblDomEps can do: the incumbent is
 // the solution [see Incumbent]
 f_inc.used = ( f_inc.kind != Incumbent::eNone ) &&
              ( ( f_best_cost >= TUEDPINF ) ||
                ( f_best_cost > f_ub + ub_tol( f_ub ) ) );
 if( f_inc.used )
  f_best_cost = f_ub;
 // the cutoff has cut every schedule as good as it, and the optimum is not
 // below it: the best schedule found, if any, is the solution; if the bound
 // was that of the estimate, the estimate was wrong, and the run is to be
 // made again without it [see compute()]
 const bool held = ( cut < TUEDPINF ) &&
                   ( ( f_best_cost >= TUEDPINF ) ||
                     ( f_best_cost > cut + ub_tol( cut ) ) );
 f_est_failed = held && ( f_est_lvl < cut_c );
 f_cut_off = held && ( ! f_est_failed );

 // the reactive power and the design decision [see design_value()]
 f_best_cost = design_value( f_best_cost );

 f_solved = ( f_best_cost < TUEDPINF );

 stage = dp_OK;

 }  // end( ThermalUnitExtDPSolver::run_DP )

/*--------------------------------------------------------------------------*/

bool ThermalUnitExtDPSolver::rollout( std::vector< double > & rP ,
                                      std::vector< bool > & rU ,
                                      std::vector< Index > & rL ,
                                      std::vector< int > & rM ) const
{
 const Index n = time_horizon;
 if( ( n == 0 ) || f_wctg.empty() || ( f_wctg_off.size() != n ) )
  return( false );
 const Index mut = std::max( min_up_time , Index( 1 ) );
 const Index mdt = std::max( min_down_time , Index( 1 ) );
 const Index E = std::max( off_labels() , Index( 1 ) );
 const bool lw = has_labels() && ( ! f_lwidx.empty() );
 const auto can_on = [ & ]( Index t ) {
  return( ( ! ( f_has_fixings && ( nxt_off[ t ] == t ) ) ) &&
          ( min_power[ t ] <= max_power[ t ] + 1e-12 ) );
  };
 const auto can_off = [ & ]( Index t ) {
  return( ! ( f_has_fixings && ( nxt_on[ t ] == t ) ) );
  };
 // the cost-to-go of the label of the on-state at t, or W^on_t
 const auto won = [ & ]( Index t , Index lab ) -> const PQFun & {
  if( lw ) {
   const PQFun & Wl = label_ctg( t , lab );
   if( ! Wl.empty() )
    return( Wl );
   }
  return( f_wctg[ t ] );
  };
 rP.assign( n , 0.0 );
 rU.assign( n , false );
 rL.assign( n , 0 );
 rM.assign( n , -1 );
 bool on = ( init_up_down_time > 0 );
 Index run = Index( std::abs( init_up_down_time ) );  // instants on, or off
 double p = initial_power;
 Index lab = init_label();                  // the on-label at t - 1
 Index e = shut_label( 0 , lab );           // the off-label entering t
 std::vector< OnMove > mv;
 std::vector< std::pair< Index , std::pair< double , double > > > ls;
 PQFun F;
 // the least cost of the instant t on [ lo , hi ], plus c and W
 const auto best = [ & ]( Index t , double lo , double hi , double c ,
                          const PQFun & W , double & q ) {
  if( W.empty() )
   return( TUEDPINF );
  lo = std::max( { lo , double( min_power[ t ] ) , W.front().left } );
  hi = std::min( { hi , double( max_power[ t ] ) , W.back().right } );
  if( lo > hi + 1e-12 )
   return( TUEDPINF );
  hi = std::max( lo , hi );
  F.assign( 1 , { quad_term[ t ] , linear_term[ t ] , const_term[ t ] +
                  reactive_delta[ t ] + c , lo , hi } );
  add_pwq( F , W );
  const auto vp = min_over( F , lo , hi );
  q = std::min( hi , std::max( lo , vp.second ) );
  return( vp.first );
  };
 for( Index t = 0 ; t < n ; ++t ) {
  // on at t: the best move out of the on-state, or the best restart,
  // the cost of the instant plus the cost-to-go of the label it lands in
  double von = TUEDPINF , q = 0;
  Index nlab = 0;
  int tag = -1;
  if( can_on( t ) && ( on || ( run >= mdt ) ) ) {
   if( on ) {
    mv.clear();
    on_moves( t , lab , mv );
    for( const auto & m : mv ) {
     double qq;
     const double v = best( t , std::max( p - m.win_down , m.lo ) ,
                            std::min( p + m.win_up , m.hi ) , m.cost ,
                            won( t , m.lab ) , qq );
     if( v < von ) {
      von = v;
      q = qq;
      nlab = m.lab;
      tag = m.tag;
      }
     }
    }
   else
    if( e != NO_LABEL ) {
     double su = startup_costs.empty() ? 0.0 : startup_costs[ t ];
     if( ! su_layer_cost.empty() )
      su += su_tier( run );
     start_labels( t , e , ls );
     for( const auto & [ l0 , rng ] : ls ) {
      double qq;
      const double v = best( t , rng.first ,
                             std::min( rng.second , double( bound_on[ t ] ) ) ,
                             su , won( t , l0 ) , qq );
      if( v < von ) {
       von = v;
       q = qq;
       nlab = l0;
       tag = -1;
       }
      }
     }
   }
  // off at t: a shut-down if the run is long enough, the output low
  // enough and the label allows it, then off at least up to the end of the
  // minimum down time
  double voff = TUEDPINF;
  Index ne = e;
  if( on )
   ne = ( t == 0 ) ? shut_label( 0 , lab ) : shut_label( t - 1 , lab );
  // off at 0 after being on, also not if a start-up is in progress there
  // [see run_DP()]
  const bool sup = ( t == 0 ) && on && has_ramp_up &&
                   ( initial_power < min_power[ 0 ] - 1e-9 );
  if( can_off( t ) && ( ne != NO_LABEL ) && ( ! sup ) &&
      ( ( ! on ) || ( ( run >= mut ) && ( p <= bound_down[ t ] + 1e-9 ) ) ) ) {
   const Index len = on ? 1 : run + 1;
   const Index k = std::min( t + ( len < mdt ? mdt - len : 0 ) , n - 1 );
   // off up to k, which no instant fixed on may be in
   voff = ( f_has_fixings && ( nxt_on[ t ] <= k ) ) ? TUEDPINF
                                                   : f_wctg_off[ k ];
   if( lw && ( k == t ) && ( f_lwctg_off.size() == std::size_t( n ) * E ) )
    voff = std::max( voff , f_lwctg_off[ std::size_t( t ) * E + ne ] );
   if( ( t == n - 1 ) && ( voff < TUEDPINF ) )
    voff = 0;                       // the end of the horizon closes it
   if( on && ( ! shutdown_costs.empty() ) )
    voff += shutdown_costs[ t ];
   }
  // a run that cannot end yet stays on, and the same for an off run
  if( on && ( run < mut ) )
   voff = TUEDPINF;
  if( ( von >= TUEDPINF ) && ( voff >= TUEDPINF ) )
   return( false );
  if( von <= voff ) {
   run = on ? run + 1 : 1;
   on = true;
   p = q;
   lab = nlab;
   rU[ t ] = true;
   rP[ t ] = q;
   rL[ t ] = nlab;
   rM[ t ] = tag;
   }
  else {
   run = on ? 1 : run + 1;
   on = false;
   p = 0;
   e = idle_label( t , ne , 1 );
   }
  }
 return( true );

 }  // end( ThermalUnitExtDPSolver::rollout )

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

void ThermalUnitExtDPSolver::build_solution( std::size_t term )
{
 const bool alt = term != std::size_t( -1 );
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

 // the incumbent of the last schedule is that schedule, which is kept
 if( ( ! alt ) && f_inc.used && ( f_inc.kind == Incumbent::ePrevious ) ) {
  P = f_prev_P;
  U = f_prev_U;
  U_move = f_prev_move;
  stage = sol_OK;
  return;
  }
 if( ( ! alt ) && f_inc.used && ( f_inc.kind == Incumbent::eRollout ) ) {
  P = f_roll_P;
  U = f_roll_U;
  for( Index t = 0 ; t < n ; ++t ) {
   U_lab[ t ] = f_roll_L[ t ];
   U_move[ t ] = f_roll_M[ t ];
   }
  stage = sol_OK;
  return;
  }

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
 if( alt ) {
  best_i = term;
  if( term == off_term() )
   best_on = TUEDPINF;
  else
   best_off = TUEDPINF;
  }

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
                       double acap0 ) -> std::pair< Index , OnLink > {
  double acap = acap0;
  while( true ) {
   P[ t ] = p;
   U[ t ] = true;
   U_lab[ t ] = lk.lab;
   U_move[ t ] = lk.move;
   if( tau == 1 )
    return( std::make_pair( t , lk ) );        // first instant of this on-run
   if( t == 0 )
    return( std::make_pair( Index( 0 ) , lk ) );  // hit initial on state
                                                  // (init > 0)
   if( lk.back == BAD )
    // defensive: by the pruning invariants this never happens (a surviving
    // state at t was built from a then-surviving state at t-1)
    return( std::make_pair( t , lk ) );
   // recover the predecessor power. With no reserve this is Wuijts
   // eq. (16), the projection of the argmin of the predecessor onto the
   // window of the move; with reserve rewarded the transition minimised
   // F(q)+corr_t(q,p), so the corr-aware argmin must be used instead
   // (reserve_corr_argmin subsumes both and clamps to F's own domain,
   // which already carries the tau-1==1 start-up cap).
   const std::size_t idx = lk.back;
   const double p_prev = f_dom[ t - 1 ].empty()
    ? reserve_corr_argmin( f_F[ t - 1 ][ idx ] , delta_ramp_up[ t ] ,
                           delta_ramp_down[ t ] , t , p , acap ,
                           lk.win_up , lk.win_down )
    : reserve_corr_argmin( f_dom[ t - 1 ][ idx ] , delta_ramp_up[ t ] ,
                           delta_ramp_down[ t ] , p , lk.win_up ,
                           lk.win_down );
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
 if( ( ! alt ) && f_inc.used && ( f_inc.kind == Incumbent::eHold ) ) {
  // the incumbent holds the output p of the state i of t to the end, by
  // the move that keeps it [see can_hold()]
  const Index t = f_inc.t;
  const std::size_t i = f_inc.i;
  for( Index s = t + 1 ; s < n ; ++s ) {
   P[ s ] = f_inc.p;
   U[ s ] = true;
   U_lab[ s ] = f_link[ t ][ i ].lab;
   U_move[ s ] = 0;
   }
  on_t = t;
  on_tau = f_tau[ t ][ i ];
  on_p = f_inc.p;
  on_lk = f_link[ t ][ i ];
  on_acap = -1.0;
  have_on = true;
  }
 else if( ( ! alt ) && f_inc.used && ( f_inc.kind == Incumbent::eOff ) ) {
  // the incumbent is off from the instant t of the off-trail on
  const int h = f_any_pred[ f_inc.t ];
  if( h >= 0 )
   at_shutdown( Index( h ) , f_any_lab[ f_inc.t ] );
  }
 else if( best_on <= best_off ) {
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
  const auto [ t_start , lk ] = walk_on( on_t , on_tau , on_p , on_lk ,
                                         on_acap );
  have_on = false;
  if( t_start == 0 )
   break;
  // the on-run started at t_start, so t_start - 1 was off and ready: its
  // link has the shutdown event that produced that ready state
  const int h = lk.pred;
  if( h < 0 )
   // the ready came from the initial off trail (pre-horizon); no
   // earlier on-run exists, so backtracking is complete
   break;
  // jump to the shutdown event and continue the walk; this on-run closes with
  // a shut-down at h (off at h+1), so its closing period is capped.
  at_shutdown( Index( h ) , lk.off );
  }

 // the schedule, as the DP has it (the unit built), for the bound of the
 // next run [see run_DP()]
 if( ! alt ) {
  f_prev_P = P;
  f_prev_U = U;
  f_prev_move = U_move;
  f_prev_ok = true;
  }

 stage = sol_OK;

 }  // end( ThermalUnitExtDPSolver::build_solution )

/*--------------------------------------------------------------------------*/

bool ThermalUnitExtDPSolver::new_var_solution( void )
{
 std::lock_guard< Solver > guard( *this );

 const Index n = time_horizon;
 if( ( stage != sol_OK ) || ( ! f_solved ) || f_inc.used || has_design ||
     f_cut_off || ( n == 0 ) || ( f_alt_sols >= f_max_sol ) )
  return( false );

 // the other final states, by their least value, the one of the optimal
 // schedule excluded
 if( f_alt_sols == 1 ) {
  const auto & last = f_on[ n - 1 ];
  std::size_t bi = last.size();
  double bv = TUEDPINF;
  for( std::size_t i = 0 ; i < last.size() ; ++i )
   if( last[ i ].min_val < bv ) {
    bv = last[ i ].min_val;
    bi = i;
    }
  const bool off_best = c_off_any[ n - 1 ] < bv;
  v_alt.clear();
  for( std::size_t i = 0 ; i < last.size() ; ++i )
   if( ( off_best || ( i != bi ) ) && ( last[ i ].min_val < TUEDPINF ) )
    v_alt.push_back( i );
  std::sort( v_alt.begin() , v_alt.end() ,
             [ & ]( std::size_t a , std::size_t b ) {
              return( last[ a ].min_val < last[ b ].min_val ); } );
  if( ( ! off_best ) && ( c_off_any[ n - 1 ] < TUEDPINF ) )
   v_alt.insert( std::upper_bound( v_alt.begin() , v_alt.end() ,
                                   c_off_any[ n - 1 ] ,
                                   [ & ]( double v , std::size_t a ) {
                                    return( v < last[ a ].min_val ); } ) ,
                 off_term() );
  f_alt_next = 0;
  }
 if( f_alt_next >= v_alt.size() )
  return( false );

 build_solution( v_alt[ f_alt_next++ ] );
 f_alt_val = design_value( schedule_cost( P , U , U_move ) );
 ++f_alt_sols;
 return( true );

 }  // end( ThermalUnitExtDPSolver::new_var_solution )

/*--------------------------------------------------------------------------*/
/*-------------- End File ThermalUnitExtDPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
