/*--------------------------------------------------------------------------*/
/*----------------------- File ThermalUnitDPSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the ThermalUnitDPSolver class.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Claudio Gentile \n
 *         Istituto di Analisi di Sistemi e Informatica "Antonio Ruberti" \n
 *         Consiglio Nazionale delle Ricerche \n
 *
 * \author Niccolo' Iardella \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Claudio Gentile, Niccolo' Iardella,
 *                      Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------- MACROS -----------------------------------*/
/*--------------------------------------------------------------------------*/

#define COMPUTE_DUALS 0
/* If COMPUTE_DUALS > 0, the solver allocates more memory and stores more
 * information about the solution process in such a way as to make it possible
 * to reconstruct the optimal dual solution in the end. However, this is not
 * implemented yet, so that currently the setting makes no sense. */

#ifndef TUDPS_PROFILE
 #define TUDPS_PROFILE 0
#endif
/* If TUDPS_PROFILE > 0, compute() accumulates per-phase wall-clock time
 * (build_graph / compute_EDPs / min_path / compute_solutions) into static
 * counters and prints a cumulative summary to cerr at each call. Only the DP
 * phases are timed, so any other solver running in the same process (e.g. the
 * MILP comparison solver in the test harness) does not pollute the figures.
 * Temporary instrumentation: keep at 0 in committed code. */

/* TUDPS_PARALLEL and the default TUDPS_PAR_MIN_N are defined in the header.
 * Below the time horizon f_par_min_n (the run-time intParMinN parameter,
 * defaulting to TUDPS_PAR_MIN_N) compute_EDPs() stays serial, since the
 * thread-dispatch overhead is not amortised on short horizons. */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "ThermalUnitDPSolver.h"


#include "ThermalUnitBlock.h"

#include <mutex>

#include <ostream>

#include <queue>

#include <tuple>

#if TUDPS_PROFILE
 #include <chrono>
 #include <iostream>
#endif

#if TUDPS_PARALLEL
 #include <thread>
 #include <ff/parallel_for.hpp>
 // keep this include: ff/pipeline.hpp forward-declares the isa2a_get*set()
 // helpers as static and uses them in ff_pipeline members, but their
 // definitions live in ff/graph_utils.hpp, which only ff/ff.hpp pulls in.
 // GCC/Clang tolerate the undefined static (the calling members are never
 // emitted here), but MSVC rejects it with C2129. Including the definitions
 // here is harmless everywhere (the header is include-guarded and
 // self-contained), so it is kept unconditional rather than guarded on the
 // compiler/platform
 #include <ff/graph_utils.hpp>
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register ThermalUnitDPSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( ThermalUnitDPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------------- Solver INTERFACE -----------------------------*/
/*--------------------------------------------------------------------------*/

// defined here (not in the header) so that the destructor of the pimpl'd
// ff::ParallelFor, which the constructor also needs should it throw, is
// instantiated where the type is complete, and the header can be included
// by whoever does not see FastFlow

ThermalUnitDPSolver::ThermalUnitDPSolver( void ) {}

ThermalUnitDPSolver::~ThermalUnitDPSolver() = default;

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 Solver::set_Block( block );

 if( block ) {
  // note that we do not use
  //
  //    if( ! dynamic_cast< ThermalUnitBlock * >( f_Block ) )
  //
  // since we want to avoid that the check succeeds for possible derived
  // classes of ThermalUnitBlock which may have other features / constraints
  // that ThermalUnitDPSolver does not know about and therefore cannot
  // properly handle. typeid() works in this case since ThermalUnitBlock
  // is a polymorphic object, i.e., it has at least one virtual method
  if( typeid( ThermalUnitBlock ) != typeid( *f_Block ) )
   throw( std::runtime_error(
    "ThermalUnitDPSolver::set_Block: ThermalUnitBlock required." ) );
  load_parameters();
  }
 }

/*--------------------------------------------------------------------------*/

int ThermalUnitDPSolver::compute( bool changedvars )
{
 // the mutex is released however compute() ends, a throw included
 std::lock_guard< Solver > guard( *this );

 process_modifications();

#if TUDPS_PROFILE
 static double t_bg = 0 , t_ed = 0 , t_mp = 0 , t_cs = 0;
 static unsigned long n_bg = 0 , n_ed = 0 , n_mp = 0 , n_cs = 0 , n_call = 0;
 using clk = std::chrono::steady_clock;
 auto tic = clk::now();
 #define TUDPS_TIME( acc , cnt ) { auto now = clk::now(); \
   acc += std::chrono::duration< double >( now - tic ).count(); ++cnt; \
   tic = now; }
 if( stage == start ) {
  build_graph();
  TUDPS_TIME( t_bg , n_bg )
  }
 if( f_bound_prune ) {
  if( stage < path_OK ) {
   bound_search();
   TUDPS_TIME( t_ed , n_ed )
   }
  }
 else {
  if( stage == graph_OK ) {
   compute_EDPs();
   TUDPS_TIME( t_ed , n_ed )
   }
  if( stage == edps_OK ) {
   min_path();
   TUDPS_TIME( t_mp , n_mp )
   }
  }
 if( stage == path_OK ) {
  compute_solutions();
  TUDPS_TIME( t_cs , n_cs )
  }
 #undef TUDPS_TIME
 ++n_call;
 std::cerr << "TUDPS_PROF n=" << time_horizon << " calls=" << n_call
           << " build_graph=" << t_bg << "s/" << n_bg
           << " compute_EDPs=" << t_ed << "s/" << n_ed
           << " min_path=" << t_mp << "s/" << n_mp
           << " compute_solutions=" << t_cs << "s/" << n_cs << std::endl;
#else
 // the stages that are not done yet, in their order: with intBoundPrune
 // the economic dispatches and the path are done at once
 const bool solved = ( stage < path_OK );
 if( stage == start )
  build_graph();
 if( f_bound_prune ) {
  if( stage < path_OK )
   bound_search();
  }
 else {
  if( stage == graph_OK )
   compute_EDPs();
  if( stage == edps_OK )
   min_path();
  }
 if( stage == path_OK )
  compute_solutions();

 if( f_log && solved ) {
  if( ! f_bound_prune ) {
   // every node with arcs has been scanned, and every on one solved
   f_on_exp = f_off_exp = f_ed_steps = f_bounded = f_reopen = 0;
   if( f_start.DPS && ( ! f_start.v_arcs.empty() ) ) {
    ++f_on_exp;
    f_ed_steps += f_start.DPS->steps();
    }
   for( const auto & nd : v_on_nodes )
    if( ! nd.v_arcs.empty() ) {
     ++f_on_exp;
     f_ed_steps += nd.DPS->steps();
     }
   for( const auto & nd : v_off_nodes )
    if( ! nd.v_arcs.empty() )
     ++f_off_exp;
   if( ( ! f_start.DPS ) && ( ! f_start.v_arcs.empty() ) )
    ++f_off_exp;
   }
  const auto prec = f_log->precision( 17 );
  *f_log << "ThermalUnitDPSolver: on nodes expanded " << f_on_exp
	 << " , off nodes expanded " << f_off_exp << " , bounded " << f_bounded
	 << " , expanded again " << f_reopen << " , ED instants " << f_ed_steps
	 << " , value " << f_end.lab;
  if( f_bound_prune )
   *f_log << " , root bound " << f_hs;
  *f_log << std::endl;
  f_log->precision( prec );
  }
#endif

 assert( stage == sol_OK );
 return( f_end.lab == TUDPINF ? int( kInfeasible ) : int( kOK ) );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::recover_schedule( std::vector< double > & p ,
                                            std::vector< double > & u ,
                                            std::vector< double > & pr ,
                                            std::vector< double > & sr ,
                                            std::vector< double > & q ,
                                            bool & built ) const
{
 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 // design (investment): when the unit is not built the whole schedule is
 // zero, overriding the DP's (P, U) which were computed assuming the unit
 // exists. "built" is true when there is no design at all.
 built = ( ! has_design ) || design_on;

 p.resize( time_horizon );
 u.resize( time_horizon );
 pr.resize( time_horizon );
 sr.resize( time_horizon );
 q.resize( time_horizon );

 // canonical part: the schedule the DP produced, (P, U)
 for( Index i = 0 ; i < time_horizon ; ++i ) {
  p[ i ] = built ? P[ i ] : 0;
  u[ i ] = ( built && U[ i ] ) ? 1 : 0;
  }

 // spinning reserve variables (if present): the optimal pr/sr provision
 // given the active power P[i]. The reserve band must be the SAME the DP
 // priced, or the recovered solution would disagree with the reported
 // optimal value: the residual-ramp band H = min( capacity band , ramp
 // room ). The capacity band uses the cap that matches the period's role in
 // its on-interval (bound_on at a start-up, bound_down[i+1] at a shut-down,
 // max_power at an interior / on-to-end period); at an interior transition
 // (both i-1 and i on) it is intersected with the ramp tent around the
 // scheduled move, exactly as the on->on transition (sliding_min_corr) does,
 // and at i == 0 with the unit on before the horizon with the ramp left
 // after the move from InitialPower. No ramp term at a start-up
 auto res_band = [ & ]( Index i ) -> double {
  if( ! ( built && U[ i ] ) )
   return( 0.0 );                                    // off: no reserve
  const bool is_su = ( i == 0 ) ? ( init_up_down_time <= 0 )
                                : ( ! U[ i - 1 ] );
  double cap = is_su ? double( bound_on[ i ] )       // start-up
                     : max_power[ i ];               // interior / on-to-end
  if( ( i + 1 < time_horizon ) && ( ! U[ i + 1 ] ) &&
      ( bound_down[ i + 1 ] < cap ) )
   cap = bound_down[ i + 1 ];                        // shut-down (off at i+1),
                                                     // also after a start-up
  // capacity band
  double H = std::min( P[ i ] - min_power[ i ] , cap - P[ i ] );
  if( i ? bool( U[ i - 1 ] ) : ( init_up_down_time > 0 ) ) {
   // interior transition, or the move from InitialPower at 0
   const double d = P[ i ] - ( i ? P[ i - 1 ] : initial_power );
   H = std::min( H , std::min( delta_ramp_up[ i ] - d ,
                               delta_ramp_down[ i ] + d ) );
   }
  return( std::max( H , 0.0 ) );
  };

 for( Index i = 0 ; i < time_horizon ; ++i )
  reserve_alloc_band( i , p[ i ] , res_band( i ) , pr[ i ] , sr[ i ] );

 // reactive power variables (AC instances): q[t] in [ Qmin(t) , Qmax(t) ] is
 // separable from the DP; under a dualizing Solver it carries the linear
 // cost reactive_linear_term[t] and the optimal q*[t] is the box endpoint
 // minimising c*q (lower if c>0, upper if c<0, else feasible 0). This
 // matches the contribution min_path() adds to the value. See the analogous
 // comment in ThermalUnitExtDPSolver::get_var_solution().
 // the box is state-dependent: [Qmin_off,Qmax_off] when off, widened by the
 // commitment coefficients [Qmin_on,Qmax_on] when on (U[i]), the same box
 // the per-period contribution prices (Q_star on the off box, reactive_delta
 // on the on increment). Off/not built collapses to the off box
 for( Index i = 0 ; i < time_horizon ; ++i ) {
   double qi = 0;  // not built: q is forced to 0 as all operational variables
   if( built ) {
    const bool on = U[ i ];
    const double qlo = b->get_min_reactive_power( i ) +
                       ( on ? b->get_min_reactive_power_on( i ) : 0.0 );
    const double qhi = b->get_max_reactive_power( i ) +
                       ( on ? b->get_max_reactive_power_on( i ) : 0.0 );
    const double c = reactive_linear_term.empty() ? 0.0
                                                  : reactive_linear_term[ i ];
    if( c > 0 )
     qi = qlo;
    else if( c < 0 )
     qi = qhi;
    else
     qi = std::min( std::max( 0.0 , qlo ) , qhi );
    }
   q[ i ] = qi;
   }

 }  // end( ThermalUnitDPSolver::recover_schedule )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::get_var_solution( Configuration * solc )
{
 // lock the Block
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error(
   "ThermalUnitDPSolver::get_var_solution: unable to lock the Block." ) );

 std::vector< double > p , u , pr , sr , q;
 bool built;
 recover_schedule( p , u , pr , sr , q , built );

 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 if( has_design )
  b->get_design().set_value( design_on ? 1 : 0 );

 if( auto pow_it = b->get_active_power( 0 ) )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( pow_it++ )->set_value( p[ i ] );

 if( auto com_it = b->get_commitment( 0 ) )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( com_it++ )->set_value( u[ i ] );

 if( auto pr_it = b->get_primary_spinning_reserve( 0 ) )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( pr_it++ )->set_value( pr[ i ] );

 if( auto sr_it = b->get_secondary_spinning_reserve( 0 ) )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( sr_it++ )->set_value( sr[ i ] );

 if( auto q_it = b->get_reactive_power( 0 ) )
  for( Index i = 0 ; i < time_horizon ; ++i )
   ( q_it++ )->set_value( q[ i ] );

 // formulation-specific bookkeeping (start_up / shut_down indicators,
 // perspective-cut auxiliaries, ...) is delegated to the Block, which
 // knows which variables exist in the current formulation and how they
 // relate to (p, u). This way the DP stays formulation-agnostic.
 b->set_solution();

 // unlock the Block
 if( ! owned )
  f_Block->unlock( f_id );

 }  // end( ThermalUnitDPSolver::get_var_solution )

/*--------------------------------------------------------------------------*/

Solution * ThermalUnitDPSolver::get_Solution( Configuration * solc )
{
 std::vector< double > p , u , pr , sr , q;
 bool built;
 recover_schedule( p , u , pr , sr , q , built );

 // only the parts the unit actually has are saved, exactly as only the
 // Variable that exist are written by get_var_solution()
 if( primary_rho.empty() )
  pr.clear();
 if( secondary_rho.empty() )
  sr.clear();
 if( ! has_reactive_power() )
  q.clear();

 return( pack_Solution( p , u , pr , sr , q , built ? 1 : 0 ) );

 }  // end( ThermalUnitDPSolver::get_Solution )

/*--------------------------------------------------------------------------*/

// true iff some reserve price is negative (a Lagrangian reward), i.e. the
// residual-ramp reserve path is active. The reserve model itself
// (reserve_alloc / reserve_alloc_band / reserve_reward /
// build_reserve_discount / sliding_min_corr / reserve_corr_argmin) lives in
// ThermalUnitDPSolverBase

bool ThermalUnitDPSolver::reserve_rewarded( void ) const
{
 for( auto c : primary_reserve_cost )
  if( c < 0 )
   return( true );
 for( auto c : secondary_reserve_cost )
  if( c < 0 )
   return( true );
 return( false );

 }  // end( ThermalUnitDPSolver::reserve_rewarded )

/*--------------------------------------------------------------------------*/
/*------------------ BUILDING AND SOLVING THE DP PROBLEM -------------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::build_graph( void )
{
 // read the current fixed status of the Variable: the commitment fixings
 // prune the arcs below, any other fixing makes load_fixings() throw
 load_fixings();

 // first reset any existing graph; note that node labels will be set to 0,
 // which we use as a way to indicate that the node has not been proved
 // reachable from s yet

 // (re)build the ED-solver pool only when the time horizon changes; otherwise
 // the per-instant solvers and their O(n) buffers are kept alive and reused
 // across re-solves, which avoids the (dominant) allocate/free churn
 if( ed_pool_th != time_horizon ) {
  v_on_eds.clear();
  v_on_eds.resize( time_horizon );  // value-initialised to nullptr
  f_start_ed.reset();
  ed_pool_th = time_horizon;
  }

 v_on_nodes.resize( time_horizon );   // no-op unless the horizon changed
 v_off_nodes.resize( time_horizon );

 // reset the nodes in place (their arc storage and the pooled ED solvers
 // survive, so only the cheap bookkeeping is redone)
 reset_node( f_start );
 for( auto & nde : v_on_nodes )
  reset_node( nde );
 for( auto & nde : v_off_nodes )
  reset_node( nde );

 // now rebuild the graph: start from s- - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( init_up_down_time > 0 ) {
  // the unit is already on- - - - - - - - - - - - - - - - - - - - - - - - -

  // s therefore works as an ON-node: take its ED solver from the pool
  if( ! f_start_ed )
   f_start_ed = std::make_unique< DPEDSolver >( 0 , this );
  f_start.DPS = f_start_ed.get();

  // compute kMin, the first time step the unit can be turned OFF due to
  // the need to reach power bound_down[ i ] from the initial power
  // initial_power respecting the ramp-down constraints: the power before a
  // shut-down at k is at most bound_down[ k ], whatever the ramps, hence
  // the unit cannot be off at 0 if initial_power > bound_down[ 0 ]; without
  // DeltaRampDown nothing else binds, and it can be off at 1

  Index kMin = 0;
  if( has_ramp_down )
   for( auto tmp = initial_power ;
        ( kMin < time_horizon ) && ( tmp >= bound_down[ kMin ] + eps ) ; )
    tmp -= delta_ramp_down[ kMin++ ];
  else
   if( ( time_horizon > 0 ) && ( initial_power >= bound_down[ 0 ] + eps ) )
    kMin = 1;

  if( kMin < t_init )  // the ramp-down time is less than the time required
   kMin = t_init;      // by the min up-time constraints: use the latter

  if( kMin > time_horizon )  // weird case: the unit must remain on for
   kMin = time_horizon;      // more than the time horizon, i.e., for all
                             // (and only) the time horizon

  // allocate the set of arcs: these are
  //
  //       time_horizon - kMin + 1
  //
  // (note that kMin <= time_horizon, so at least one arc is there)
  // in particular they are ( s , kMin ) (meaning: the unit remains on
  // at 0, 1, 2, ..., kMin - 1 and is off at kMin, and these are kMin
  // instants), ( s , kMin + 1 ), ..., ( s , time_horizon - 1 ),
  // plus there is the final arc ( s , d ).
  //
  // for illustration, consider time_horizon == 6, kMin == 3: the nodes
  // (all OFF ones, so we don't write) are 0, 1, 2, 3, 4, 5, d. the arcs
  // are ( s , 3 ), ( s, 4 ), ( s, 5 ), ( s, d ) These are 6 - 3 + 1 = 4.
  //
  // note the weird case where kMin == 0, i.e., ( s , 0 ) exists, i.e.,
  // the unit is on, but it is immediately turned off: this "oddball"
  // arc corresponds to an empty ED and always has 0 cost

  double fc = 0;             // compute the fixed-cost component of the cost
  Index j = 0;               // this surely comprises the fixed costs
  while( j < kMin ) {        // between 0 (included) and kMin (excluded)
   fc += const_term[ j ] + reactive_delta[ j ];  // unit is on in that period
   ++j;
   }

  // the arc ( s , j ) has ON-run [ 0 , j ), which is allowed only if no
  // instant before j is fixed OFF; the ( s , d ) arc (run [ 0 , T )) is
  // allowed only if no instant at all is fixed OFF. The allowed j form a
  // prefix, so the arc list is just truncated
  const Index lim = f_has_fixings ? nxt_off[ 0 ] : time_horizon;
  const Index jend = std::min( time_horizon , lim + 1 );
  const bool darc = ( lim >= time_horizon );

  f_start.v_arcs.resize( ( jend > kMin ? jend - kMin : 0 ) +
			 ( darc ? 1 : 0 ) );
  auto ai = f_start.v_arcs.begin();

  // construct the "normal" arcs up to ( s , jend - 1 )
  for( ; j < jend ; ++j , ++ai ) {
   ai->cost1 = fc + compute_shutdown_costs( 0 , j );
   ai->cost2 = 0;
   ai->tail = & v_off_nodes[ j ];
   ai->tail->lab = 1;      // mark the tail node as reachable
   fc += const_term[ j ] + reactive_delta[ j ];  // the next fixed cost at j
   }

  // now construct the special last arc ( s , d ), if allowed; note that in
  // this case jend == time_horizon, hence the fixed cost from 0 to n - 1
  // (included) has been computed already
  if( darc ) {
   ai->cost1 = fc;
   ai->cost2 = 0;
   ai->tail = & f_end;
   }
  }
 else {  // init_up_down_time <= 0, the unit was off- - - - - - - - - - - -

  // s therefore works as an OFF-node: f_start.DPS must be nullptr
  f_start.DPS = nullptr;

  // allocate the set of arcs: these are
  //
  //       time_horizon - t_init + 1
  //
  // (note that t_init <= time_horizon, so at least one arc is there)
  // where note that t_init == 0 is now possible meaning that
  // init_up_down_time == min_down_time == 0; this implies that the first
  // arc is ( s , 0 ), i.e., "the unit was off at the beginning, but it
  // starts up immediately". Apart from this the structure of the arcs is
  // analogous as in the init_up_down_time > 0 case, except of course they
  // go to the ON nodes

  // the arc ( s , j ) has OFF-run [ 0 , j ), which is allowed only if no
  // instant before j is fixed ON; the ( s , d ) arc (run [ 0 , T )) is
  // allowed only if no instant at all is fixed ON. The allowed j form a
  // prefix, so the arc list is just truncated
  const Index lim = f_has_fixings ? nxt_on[ 0 ] : time_horizon;
  const Index jend = std::min( time_horizon , lim + 1 );
  const bool darc = ( lim >= time_horizon );

  f_start.v_arcs.resize( ( jend > t_init ? jend - t_init : 0 ) +
			 ( darc ? 1 : 0 ) );
  auto ai = f_start.v_arcs.begin();

  // construct the "normal" arcs up to ( s , jend - 1 )
  for( Index j = t_init ; j < jend ; ++j , ++ai ) {
   ai->cost1 = compute_startup_costs( 0 , j );
   ai->cost2 = 0;
   ai->tail = & v_on_nodes[ j ];
   ai->tail->lab = 1;            // mark the tail node as reachable
   }

  // now construct the special last arc ( s , d ), if allowed; note that
  // the fixed cost is 0 because no startup ever happens during the time
  // horizon
  if( darc ) {
   ai->cost1 = 0;
   ai->cost2 = 0;
   ai->tail = & f_end;
   }

  }  // end( else( the unit was off ) )

 // now build the ON and OFF nodes - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // we do this in the order i = 0, 1, ..., n - 1: since the graph is
 // acyclic, if the lab of the node is still 0 when we process it then the
 // node is unreachable from d, and we need not construct any arc

 const Index mut = std::max( min_up_time , Index( 1 ) );
 // min up-time of 0 makes no sense
 const Index mdt = std::max( min_down_time , Index( 1 ) );
 // min down-time of 0 does make sense, but OFF arcs always go forward by
 // at least one time instant, so we pretend that 1 is the minimum value

 for( Index i = 0 ; i < time_horizon ; ++i ) {
  // process ON node ( i , 1 ) - - - - - - - - - - - - - - - - - - - - - - -
  if( v_on_nodes[ i ].lab ) {  // ... but only if it is reachable

   // take the EDSolver of the node from the pool (allocated on first use)
   v_on_nodes[ i ].DPS = get_on_ed( i );

   // allocate the set of arcs, which are:
   //
   // - if i + min_up_time < time_horizon, then
   //
   //       time_horizon - ( i + min_up_time ) + 1
   //
   //   considering that min_up_time >= 1
   //
   //    in particular they are ( i , i + min_up_time ) (meaning: the unit
   //    remains on i, i + 1, ..., i + min_up_time - 1 and is off at
   //    i + min_up_time, and these are min_up_time instants),
   //    ( i , i + min_up_time + 1 ), ..., ( i , time_horizon - 1 ),
   //    plus there is the final arc ( i , d ).
   //
   //    for illustration, consider time_horizon == 6, i = 1, min_up_time = 2
   //    the nodes (all OFF ones, so we don't write) are 0, 1, 2, 3, 4, 5, d.
   //    the arcs are ( 1 , 4 ), ( 1, 5 ), ( 1, d ). These are
   //    6 - ( 1 + 3 ) + 1 = 2.
   //
   // - if, instead, i + min_up_time >= time_horizon, then there only is the
   //   single arc ( i , d ) corresponding to "the unit remains on from i to
   //   the end of the horizon, and it will have to remain on after (but this
   //   is not our concern)
   //
   // the fixed-cost component of the cost of all these arcs surely comprises
   // the fixed costs between i (included) and i + mut (excluded), since the
   // unit is on in that period, save of course if i + mut > time_horizon,
   // in which case it is only the sum up to time_horizon - 1
   double fc = 0;
   Index j = i;
   Index endi = std::min( time_horizon , i + mut );
   while( j < endi ) {
    fc += const_term[ j ] + reactive_delta[ j ];  // unit is on in that period
    ++j;
    }

   // the arc ( i , j ) has ON-run [ i , j ), which is allowed only if no
   // instant in it is fixed OFF; the ( i , d ) arc (run [ i , T )) is
   // allowed only if no instant >= i is fixed OFF. The allowed j form a
   // prefix, so the arc list is just truncated
   const Index lim = f_has_fixings ? nxt_off[ i ] : time_horizon;
   const Index jend = std::min( time_horizon , lim + 1 );
   const bool darc = ( lim >= time_horizon );

   v_on_nodes[ i ].v_arcs.resize( ( jend > endi ? jend - endi : 0 ) +
				  ( darc ? 1 : 0 ) );
   auto ai = v_on_nodes[ i ].v_arcs.begin();

   // construct the "normal" arcs up to ( i , jend - 1 )
   for( ; j < jend ; ++j , ++ai ) {
    ai->cost1 = fc + compute_shutdown_costs( i , j );
    ai->cost2 = 0;
    ai->tail = & v_off_nodes[ j ];
    ai->tail->lab = 1;      // mark the tail node as reachable
    fc += const_term[ j ] + reactive_delta[ j ];  // the next fixed cost at j
    }

   // now construct the special last arc ( i , d ), if allowed; note that in
   // this case jend == time_horizon, hence the fixed cost from i to n - 1
   // (included) has been computed already
   if( darc ) {
    ai->cost1 = fc;
    ai->cost2 = 0;
    ai->tail = & f_end;
    }

   }  // end( if( reached ) )

  // process OFF node ( i , 0 )- - - - - - - - - - - - - - - - - - - - - - -
  if( v_off_nodes[ i ].lab ) {  // ... but only if it is reachable
   // v_off_nodes[ i ].DPS is and will always remain nullptr here

   // allocate the set of arcs, which are:
   //
   // - if i + min_down_time < time_horizon, then
   //
   //       time_horizon - ( i + min_down_time ) + 1
   //
   //   considering that min_down_time >= 1; note that min_down_time == 0
   //   is in fact possible, but we know that shutting down a unit only to
   //   powering it up again immediately is never a good idea, so we force
   //   down-time periods to be at least of length one. Thus, the structure
   //   of the arcs is analogous as in the ON nodes, except of course they
   //   go to the ON nodes themselves
   //
   // - if, instead, i + min_down_time >= time_horizon, then there only is
   //   the single arc ( i , d ) corresponding to "the unit remains off
   //   from i to the end of the horizon, and it will have to remain off
   //   after (but this is not our concern)

   Index endi = std::min( time_horizon , i + mdt );

   // the arc ( i , j ) has OFF-run [ i , j ), which is allowed only if no
   // instant in it is fixed ON; the ( i , d ) arc (run [ i , T )) is
   // allowed only if no instant >= i is fixed ON. The allowed j form a
   // prefix, so the arc list is just truncated
   const Index lim = f_has_fixings ? nxt_on[ i ] : time_horizon;
   const Index jend = std::min( time_horizon , lim + 1 );
   const bool darc = ( lim >= time_horizon );

   v_off_nodes[ i ].v_arcs.resize( ( jend > endi ? jend - endi : 0 ) +
				   ( darc ? 1 : 0 ) );
   auto ai = v_off_nodes[ i ].v_arcs.begin();

   // construct the "normal" arcs up to ( i , jend - 1 )
   for( Index j = i + mdt ; j < jend ; ++j , ++ai ) {
    ai->cost1 = compute_startup_costs( i , j );
    ai->cost2 = 0;
    ai->tail = & v_on_nodes[ j ];
    ai->tail->lab = 1;            // mark the tail node as reachable
    }

   // now construct the special last arc ( i , d ), if allowed; note that
   // the fixed cost is 0 because no startup ever happens during the time
   // horizon
   if( darc ) {
    ai->cost1 = 0;
    ai->cost2 = 0;
    ai->tail = & f_end;
    }

   }  // end( if( reached ) )
  }  // end( for( i ) )

 // the graph is now constructed- - - - - - - - - - - - - - - - - - - - - - -
 // nothing needs be done for the destination d

 stage = graph_OK;  // update stage

 }  // end( ThermalUnitDPSolver::build_graph )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::compute_EDPs( void )
{
 if( stage < graph_OK )
  throw( std::logic_error(
   "ThermalUnitDPSolver::compute_EDPs: graph not ready." ) );

 build_reserve_discounts();

 std::vector< double > cost( time_horizon );

 // update variable costs in the arcs outgoing from s; note that s may have
 // no arcs at all if the fixings forbid them all (the problem is unfeasible)
 if( f_start.DPS && ( ! f_start.v_arcs.empty() ) ) {  // f_start is a ON node
  f_start.DPS->compute_costs( cost );  // solve EDPs, retrieve optimal costs
  set_arc_costs( f_start , cost );      // set the variable costs in the arcs
  }

 // update variable costs in the arcs outgoing from every ON( i ): each node
 // has its own ED solver and writes only its own arcs, so the only shared
 // state is the cost scratch, which is made private per worker below; the
 // rest of the solver state is read-only here. solving one ON node is the
 // body of the loop, factored out so the serial and parallel paths share it
 auto solve_on_node = [ this ]( Index i , std::vector< double > & cost ) {
  auto & nd = v_on_nodes[ i ];
  if( nd.v_arcs.empty() )  // unreachable node: nothing to do
   return;

  nd.DPS->compute_costs( cost );  // solve EDPs, retrieve optimal costs
  set_arc_costs( nd , cost );      // set the variable costs in the arcs
  };

#if TUDPS_PARALLEL
 // the workers are intMaxThread, at most the cores (1 = serial, 0 = all the
 // cores), and the path is parallel only if there are more than one and the
 // horizon is long enough for the thread overhead to pay off
 const long ncores = std::max< long >( 1 ,
                                      std::thread::hardware_concurrency() );
 const long nw = std::min< long >( max_thread( f_max_thread ) , ncores );
 if( ( nw > 1 ) && ( long( time_horizon ) >= long( f_par_min_n ) ) ) {
  // the ParallelFor (hence its worker threads) is created once per solver
  // instance and reused: re-creating it per call would spawn/join threads
  // every time and tank performance. blocking workers (default) sleep idle
  if( ! f_pf )
   f_pf = std::make_unique< ff::ParallelFor >( ncores );
  // one cost scratch per worker, reused across calls and iterations
  if( long( f_tcost.size() ) < nw )
   f_tcost.resize( nw );
  for( auto & c : f_tcost )
   if( c.size() < time_horizon )
    c.resize( time_horizon );
  f_pf->parallel_for_thid( 0 , long( time_horizon ) , 1 , 0 ,
   [ & ]( const long i , const int thid ) {
    solve_on_node( Index( i ) , f_tcost[ thid ] );
    } , nw );
  }
 else
#endif
  for( Index i = 0 ; i < time_horizon ; ++i )
   solve_on_node( i , cost );

 stage = edps_OK;  // update stage

 }  // end( ThermalUnitDPSolver::compute_EDPs )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::build_reserve_discounts( void )
{
 // precompute, once per solve, the per-period capacity-band reserve discount
 // g^0_t(p) as convex piecewise-linear PQFuns (shared by all ON nodes, they
 // depend only on t): eff_disc[t] is the interior variant (cap max_power[t]),
 // eff_disc_su[t] the start-up variant (cap bound_on[t]). These are added at
 // the FIRST period of an on-interval, where there is no predecessor and
 // hence no ramp coupling; at every interior on->on transition the reserve
 // reward is instead folded through sliding_min_corr()
 // (compute_costs_reserve). The shut-down cap is handled by recomputing the
 // closing transition there, so no separate shut-down table is needed. Empty
 // unless some reserve is rewarded; when empty, compute_costs() runs the
 // plain quadratic dispatch
 if( reserve_rewarded() ) {
  eff_disc.resize( time_horizon );
  eff_disc_su.resize( time_horizon );
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   eff_disc[ t ] = build_reserve_discount( t , max_power[ t ] );
   eff_disc_su[ t ] = build_reserve_discount( t , bound_on[ t ] );
   }
  }
 else {
  eff_disc.clear();
  eff_disc_su.clear();
  }

 }  // end( ThermalUnitDPSolver::build_reserve_discounts )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::set_arc_costs( node & nd ,
					 const std::vector< double > & cost )
{
 // the cost of the arc ( i , h ) is found in cost[ h - 1 ], and h > 0 but
 // in the weird case where ( s , 0 ) is present, i.e., the unit is on, but
 // it immediately shuts down. this arc has cost 0 as "nothing happens
 // there". this is how the arc cost is initialized, and it is never
 // changed, so one just need to skip it
 auto ai = nd.v_arcs.begin();
 Index h = h_of_node( ai->tail );
 if( h )
  --h;
 else
  ++ai;

 for( ; ai != nd.v_arcs.end() ; ++ai )
  ai->cost2 = cost[ h++ ];

 }  // end( ThermalUnitDPSolver::set_arc_costs )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::build_bounds( void )
{
 // the least energy and reserve term of an instant is that of the reserve
 // band of the bounds of the power alone, which the ramps and the start-up
 // and shut-down caps only narrow, as in ThermalUnitExtDPSolver; an instant
 // with no power within the bounds cannot be on (f_ninf counts them)
 const Index T = time_horizon;
 std::vector< double > lb( T );
 f_lbp.assign( T + 1 , 0 );
 f_ninf.assign( T + 1 , 0 );
 f_cf.assign( T + 1 , 0 );
 f_bscale = 0;

 for( Index t = 0 ; t < T ; ++t ) {
  const double c = const_term[ t ] + reactive_delta[ t ];
  lb[ t ] = TUDPINF;
  if( min_power[ t ] <= max_power[ t ] + 1e-12 ) {
   PQFun G{ { quad_term[ t ] , linear_term[ t ] , 0.0 ,
	      double( min_power[ t ] ) ,
	      double( max_power[ t ] ) } };
   if( ! eff_disc.empty() )
    add_pwq( G , eff_disc[ t ] );
   lb[ t ] = min_over( G , min_power[ t ] , max_power[ t ] ).first;
   }
  f_cf[ t + 1 ] = f_cf[ t ] + c;
  f_lbp[ t + 1 ] = f_lbp[ t ] + ( lb[ t ] < TUDPINF ? lb[ t ] : 0 );
  f_ninf[ t + 1 ] = f_ninf[ t ] + ( lb[ t ] < TUDPINF ? 0 : 1 );

  const double P = std::max( std::abs( double( min_power[ t ] ) ) ,
			     std::abs( double( max_power[ t ] ) ) );
  f_bscale +=
    std::abs( quad_term[ t ] ) * P * P + std::abs( linear_term[ t ] ) * P +
    std::abs( c ) +
    ( startup_costs.empty() ? 0 : std::abs( startup_costs[ t ] ) ) +
    ( shutdown_costs.empty() ? 0 : std::abs( shutdown_costs[ t ] ) ) +
    ( lb[ t ] < TUDPINF ? std::abs( lb[ t ] ) : 0 );
  }

 // the bound of the arcs: their fixed part, plus the least terms of the
 // instants of their on-run [ h , k ) if they leave an on node
 auto arc_lb = [ & ]( const node & nd , Index h , const arc & a ) {
  if( ! nd.DPS )
   return( a.cost1 );
  const Index k = h_of_node( a.tail );
  if( k <= h )  // the empty run of the arc ( s , 0 )
   return( a.cost1 );
  if( f_ninf[ k ] > f_ninf[ h ] )
   return( TUDPINF );
  return( a.cost1 + f_lbp[ k ] - f_lbp[ h ] );
  };

 // h( v ), the distance to d with the bounds of the arcs, backwards in the
 // topological order; a node with no arcs has none
 f_hon.assign( T , TUDPINF );
 f_hoff.assign( T , TUDPINF );
 auto dist = [ & ]( const node & nd , Index h ) {
  double hv = TUDPINF;
  for( const auto & a : nd.v_arcs ) {
   const double l = arc_lb( nd , h , a );
   const double ht = ( a.tail == &f_end ) ? 0
		     : a.tail->DPS ? f_hon[ a.tail - v_on_nodes.data() ]
				   : f_hoff[ a.tail - v_off_nodes.data() ];
   if( ( l < TUDPINF ) && ( ht < TUDPINF ) && ( l + ht < hv ) )
    hv = l + ht;
   }
  return( hv );
  };

 // the cost-to-go of the relaxation with the ramps, whose intervals for the
 // tent of the reserve band grow with the horizon, as the cost of the
 // economic dispatches does faster (none below 16)
 const int K = int( T / 8 );
 build_ramp_ctg( K >= 16 ? K : 0 );
 const bool wb = ! f_wctg.empty();
 for( Index i = T ; i-- > 0 ; ) {
  f_hoff[ i ] = dist( v_off_nodes[ i ] , i );
  f_hon[ i ] = dist( v_on_nodes[ i ] , i );
  if( ! wb )
   continue;
  // off at i: W^off_i; on at i by a start-up: the least cost of the
  // instant plus W^on_i
  if( ( f_hoff[ i ] < TUDPINF ) && ( f_wctg_off[ i ] < TUDPINF ) )
   f_hoff[ i ] = std::max( f_hoff[ i ] , f_wctg_off[ i ] - f_wctg_eps );
  if( ( f_hon[ i ] < TUDPINF ) && ( min_power[ i ] <= max_power[ i ] ) ) {
   const double hi = std::min( max_power[ i ] , bound_on[ i ] );
   if( hi >= min_power[ i ] ) {
    PQFun G{ { quad_term[ i ] , linear_term[ i ] , const_term[ i ] +
	       reactive_delta[ i ] , double( min_power[ i ] ) , hi } };
    if( ! eff_disc_su.empty() )
     add_pwq( G , eff_disc_su[ i ] );
    double a , b;
    const double m = min_sum( G , f_wctg[ i ] , TUDPINF , a , b );
    if( m < TUDPINF )
     f_hon[ i ] = std::max( f_hon[ i ] , m - f_wctg_eps );
    }
   }
  }
 f_hs = dist( f_start , 0 );

 // the bound of the rest of a run that is on at k: shut down at some
 // k' > k , or stay on to the end
 f_gb.assign( T , 0 );
 double R = 0;  // the instants after T - 1 cost nothing
 for( Index k = T ; k-- > 0 ; ) {
  f_gb[ k ] = f_cf[ k + 1 ] + R;
  if( k == 0 )
   break;
  // R for k - 1: the run either shuts down at k, or it is on at k
  double off = TUDPINF;
  if( f_hoff[ k ] < TUDPINF )
   off = f_hoff[ k ] + ( shutdown_costs.empty() ? 0 : shutdown_costs[ k ] );
  const double on = ( lb[ k ] < TUDPINF ) && ( R < TUDPINF )
		      ? lb[ k ] + const_term[ k ] + reactive_delta[ k ] + R
		      : TUDPINF;
  R = std::min( off , on );
  }

 }  // end( ThermalUnitDPSolver::build_bounds )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::bound_search( void )
{
 if( stage < graph_OK )
  throw( std::logic_error(
    "ThermalUnitDPSolver::bound_search: graph not ready." ) );

 build_reserve_discounts();
 build_bounds();

 // reset labels and predecessors for all nodes (except f_start, that will
 // always have lab == 0 and predecessor == nullptr), as in min_path()
 for( auto & nde : v_on_nodes )
  init_node( nde );
 for( auto & nde : v_off_nodes )
  init_node( nde );

 init_node( f_end );

 f_on_exp = f_off_exp = f_bounded = f_reopen = f_ed_steps = 0;

 const Index T = time_horizon;
 std::vector< double > cost( T );

 // the index of a node in the topological order of min_path(): s, ( 0 , 1 ),
 // ( 0 , 0 ) , ( 1 , 1 ) , ... , d
 auto topo = [ & ]( const node * n ) -> Index {
  if( n == &f_start )
   return( 0 );
  if( n == &f_end )
   return( 2 * T + 1 );
  if( ( n >= v_on_nodes.data() ) && ( n < v_on_nodes.data() + T ) )
   return( 2 * Index( n - v_on_nodes.data() ) + 1 );
  return( 2 * Index( n - v_off_nodes.data() ) + 2 );
  };

 auto node_of = [ & ]( Index k ) -> node & {
  if( ! k )
   return( f_start );
  return( k % 2 ? v_on_nodes[ ( k - 1 ) / 2 ]
		 : v_off_nodes[ ( k - 2 ) / 2 ] );
  };

 // h( v ) of the class comment
 auto heur = [ & ]( Index k ) -> double {
  if( ! k )
   return( f_hs );
  return( k % 2 ? f_hon[ ( k - 1 ) / 2 ] : f_hoff[ ( k - 2 ) / 2 ] );
  };

 // U + epsilon of the class comment
 auto level = [ & ]() -> double {
  return( f_end.lab + 1e-9 * ( 1 + std::abs( f_end.lab ) + f_bscale ) );
  };

 // solve the economic dispatches of an on node, stopped by the budget
 // [see EDSolver::set_bound()]; those of a node already solved (by the A*
 // search, before its label decreased) with a larger budget are still
 // valid, as the arcs it has stopped cost more
 std::vector< double > budget( 2 * T + 1 , -TUDPINF );
 auto solve_ed = [ & ]( node & nd , double b ) {
  const Index k = topo( &nd );
  if( budget[ k ] >= b )
   return;
  budget[ k ] = b;
  const Index h = ( &nd == &f_start ) ? 0 : Index( &nd - v_on_nodes.data() );
  nd.DPS->set_bound( b < TUDPINF ? f_gb.data() : nullptr , b + f_cf[ h ] );
  nd.DPS->compute_costs( cost );
  nd.DPS->set_bound( nullptr , 0 );
  set_arc_costs( nd , cost );
  f_ed_steps += nd.DPS->steps();
  };

 auto solve = [ & ]( node & nd ) {
  if( ! nd.DPS ) {
   ++f_off_exp;
   return;
   }
  solve_ed( nd , level() < TUDPINF ? level() - nd.lab : TUDPINF );
  ++f_on_exp;
  };

 if( f_bound_prune == 1 ) {
  // depth-first: the order of min_path(), skipping the nodes that are not
  // reached and those that the bound proves useless
  auto visit = [ & ]( node & nd ) {
   if( nd.v_arcs.empty() || ( nd.lab == TUDPINF ) )
    return;
   if( nd.lab + heur( topo( &nd ) ) > level() ) {
    ++f_bounded;
    return;
    }
   solve( nd );
   process_node( nd );
   };

  visit( f_start );
  for( Index i = 0 ; i < T ; ++i ) {
   visit( v_on_nodes[ i ] );
   visit( v_off_nodes[ i ] );
   }
  }
 else {
  // A*: the nodes by increasing label + h, each with the label it has when
  // it is put in the queue (an entry whose label is no longer that of its
  // node is stale), until the least value exceeds the level
  using entry = std::tuple< double , Index , double >;
  std::priority_queue< entry , std::vector< entry > ,
		       std::greater< entry > > Q;
  std::vector< char > expd( 2 * T + 2 , 0 );
  std::vector< double > expl( 2 * T + 2 , TUDPINF );

  if( ! f_start.v_arcs.empty() )
   Q.emplace( heur( 0 ) , 0 , 0.0 );

  while( ! Q.empty() ) {
   const auto [ f , k , l ] = Q.top();
   if( f > level() )
    break;
   Q.pop();
   auto & nd = node_of( k );
   if( ( l != nd.lab ) || ( expd[ k ] && ( expl[ k ] == l ) ) )
    continue;
   if( expd[ k ] )
    ++f_reopen;
   expd[ k ] = 1;
   expl[ k ] = l;

   solve( nd );

   // the scan of process_node(), save that a tie goes to the tail that
   // comes first in the topological order
   for( auto & a : nd.v_arcs ) {
    const auto nl = nd.lab + a.cost1 + a.cost2;
    node * w = a.tail;
    if( w->lab > nl ) {
     w->lab = nl;
     w->pred = &nd;
     if( ( w != &f_end ) && ( ! w->v_arcs.empty() ) )
      Q.emplace( nl + heur( topo( w ) ) , topo( w ) , nl );
     }
    else if( ( w->lab == nl ) && ( nl < TUDPINF ) && w->pred &&
	     ( k < topo( w->pred ) ) )
     w->pred = &nd;
    }
   }

  // the nodes reached and never expanded are those bounded
  for( Index k = 1 ; k <= 2 * T ; ++k ) {
   const auto & nd = node_of( k );
   if( ( ! expd[ k ] ) && ( nd.lab < TUDPINF ) && ( ! nd.v_arcs.empty() ) )
    ++f_bounded;
   }
  }

 close_path();

 stage = path_OK;  // all done: update stage

 }  // end( ThermalUnitDPSolver::bound_search )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::min_path( void )
{
 if( stage < edps_OK )
  throw( std::logic_error(
   "ThermalUnitDPSolver::min_path: graph and/or EDPs not ready." ) );

 // reset labels and predecessors for all nodes (except f_start, that will
 // always have lab == 0 and predecessor == nullptr)

 for( auto & nde : v_on_nodes )
  init_node( nde );
 for( auto & nde : v_off_nodes )
  init_node( nde );

 init_node( f_end );

 // now run the shortest path, exploiting the fact that the graph is
 // acyclic and therefore the order s, i = 0, 1, ..., n - 1 for both
 // ON and OFF node is correct

 process_node( f_start );

 for( Index i = 0 ; i < time_horizon ; ++i ) {
  process_node( v_on_nodes[ i ] );
  process_node( v_off_nodes[ i ] );
  }

 close_path();

 stage = path_OK;  // all done: update stage

 }  // end( ThermalUnitDPSolver::min_path )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::close_path( void )
{

 // reactive power contribution (AC instances): q[t] in [Qmin,Qmax] is
 // separable from the commitment/active-power shortest path and carries the
 // dualized linear cost reactive_linear_term[t]; the optimal q*[t] is the
 // box endpoint minimising c*q, contributing min(c*Qmin, c*Qmax).
 // Path-independent, so computed once. It is part of the operational cost
 // (the unit holds q only if it exists), hence it is folded in BEFORE the
 // design decision below, and get_var_solution() reports q*[t] = 0 for a
 // non-built unit
 double Q_star = 0;
 if( ( f_end.lab < TUDPINF ) && ! reactive_linear_term.empty() )
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   const double c = reactive_linear_term[ t ];
   if( c != 0 )
    Q_star += std::min( c * reactive_min[ t ] , c * reactive_max[ t ] );
   }

 // design (investment) decision: the shortest path above solved the
 // operational problem assuming the unit exists (design == 1), so
 // f_end.lab + Q_star is the optimal operational cost p*, the active-power
 // schedule plus the reactive contribution, both available only if the unit
 // is built. Building costs design_cost on top; it is worth building iff
 // p* + design_cost <= 0, otherwise the unit is not built and contributes
 // nothing (cost 0, zero schedule, zero reactive). A designable unit is
 // always initially off (ThermalUnitBlock forbids InitUpDownTime >= 0 with
 // an investment cost) so it can always stay off the whole horizon and the
 // design is never forced on. Generalises to an integer design by the same
 // threshold argument; the continuous case does not apply (binary
 // commitments inside)
 if( has_design ) {
  // a commitment fixed ON (or the design variable fixed to 1) forces the
  // unit to be built regardless of the economics; if it cannot (no feasible
  // path, or the design variable is fixed to 0) the problem is unfeasible,
  // since the all-zero "not built" solution violates the fixings
  if( ( ! f_no_build ) && ( f_end.lab < TUDPINF ) &&
      ( f_must_build || ( f_end.lab + Q_star + design_cost <= 0 ) ) ) {
   design_on = true;
   f_end.lab += Q_star + design_cost;
   }
  else if( f_must_build ) {
   design_on = false;
   f_end.lab = TUDPINF;    // unfeasible: must be built, but cannot
   f_end.pred = nullptr;
   }
  else {
   design_on = false;
   f_end.lab = 0;          // not built: the unit is absent
   }
  }
 else
  f_end.lab += Q_star;     // no design: the reactive term is always incurred

 }  // end( ThermalUnitDPSolver::close_path )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::compute_solutions( void )
{
 if( stage < path_OK )
  throw( std::logic_error(
   "ThermalUnitDPSolver::compute_solutions: graph and/or path not ready." ) );

 std::fill( P.begin() , P.end() , 0 );
 std::fill( U.begin() , U.end() , false );

 Index k = time_horizon;
 auto n = f_end.pred;

 if( ! n ) {        // no path to the destination: the fixings made the
  stage = sol_OK;   // problem unfeasible, there is no solution to compute
  return;
  }

 // compute the solution by visiting the optimal path backward from f_end

 do {
  Index h = h_of_node( n );  // the current arc is ( h , k )
  if( n->DPS && k ) {
   // n is ON( h ), or the source (if h == 0) that works as an ON node
   // the power and commitment variables of this arc are these with index
   // h, ..., k - 1, comprised if n == f_start (this is why h_of_node()
   // returns 0 for it); however, one has to explicitly avoid the special
   // case of the "empty" arc ( s , 0 ) that has no power and commitment
   // variables
   // get optimal values of power variables out of the EDSolver
   n->DPS->compute_power_variables( k - 1 , P );
   for( Index i = h ; i < k ; )  // set all commitment variables to true
    U[ i++ ] = true;
   }
  // else n is OFF( h ), or the source (if h == 0) that works as an OFF
  // node: P[ i ] = U[ i ] = 0 for i = h, ..., k - 1, but these already
  // have those values

  k = h;        // the previous beginning will be the end
  n = n->pred;  // back one arc

  } while( n );  // ... until we hit f_start that has pred == nullptr

 stage = sol_OK;  // all done: update stage

 }  // end( ThermalUnitDPSolver::compute_solutions )

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::load_parameters( void )
{
 // load the data shared with ThermalUnitExtDPSolver (scalars, power/ramp/cost
 // bounds, reactive box, spinning-reserve factors and prices, design cost)
 load_common_parameters();

 fill_reactive_delta();  // (re)build the per-on-period reactive increment

 v_on_nodes.resize( time_horizon );
 v_off_nodes.resize( time_horizon );
 P.resize( time_horizon );
 U.resize( time_horizon );
 stage = start;

 }  // end( ThermalUnitDPSolver::load_parameters )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::load_fixings( void )
{
 f_has_fixings = f_must_build = f_no_build = false;

 // locking the Block
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) )
  throw( std::runtime_error(
   "ThermalUnitDPSolver::load_fixings: unable to lock the Block." ) );

 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 // commitment fixings, translated into the "first instant >= t fixed
 // OFF / ON" tables that build_graph() uses to prune the arcs
 if( auto u = b->get_commitment( 0 ) ) {
  nxt_off.assign( time_horizon + 1 , time_horizon );
  nxt_on.assign( time_horizon + 1 , time_horizon );
  for( Index t = time_horizon ; t-- > 0 ; ) {
   nxt_off[ t ] = nxt_off[ t + 1 ];
   nxt_on[ t ] = nxt_on[ t + 1 ];
   if( u[ t ].is_fixed() ) {
    f_has_fixings = true;
    if( u[ t ].get_value() >= 0.5 ) {
     nxt_on[ t ] = t;
     f_must_build = true;  // an ON instant requires the unit to exist
     }
    else
     nxt_off[ t ] = t;
    }
   }
  }

 // the design variable can be fixed, too
 if( has_design ) {
  const auto & d = b->get_const_design();
  if( d.is_fixed() ) {
   if( d.get_value() >= 0.5 )
    f_must_build = true;
   else
    f_no_build = true;
   }
  }

 // fixings of any other Variable cannot be honored by the DP, save the
 // structural ones that ThermalUnitBlock itself makes when generating the
 // variables to encode the initial conditions (the pre-t_init instants and
 // the start-up / shut-down windows right after them), which the DP
 // enforces anyway
 auto refuse = [ & ]( const ColVariable * v , Index n , const char * name ,
		      auto && structural ) {
  for( Index t = 0 ; v && ( t < n ) ; ++t )
   if( v[ t ].is_fixed() && ( ! structural( t , v[ t ].get_value() ) ) ) {
    if( ! owned )
     f_Block->read_unlock();
    throw( std::logic_error(
     std::string( "ThermalUnitDPSolver: fixed " ) + name +
     " Variable not supported (yet)" ) );
    }
  };

 const bool init_on = init_up_down_time > 0;
 auto never = []( Index , double ) { return( false ); };
 auto pre_horizon_zero = [ & ]( Index t , double val ) {
  return( ( ! init_on ) && ( t < t_init ) && ( val == 0 ) );
  };

 const Index nsd = time_horizon > t_init ? time_horizon - t_init : 0;
 refuse( b->get_active_power( 0 ) , time_horizon , "active power" ,
	 pre_horizon_zero );
 refuse( b->get_reactive_power( 0 ) , time_horizon , "reactive power" ,
	 never );
 refuse( b->get_primary_spinning_reserve( 0 ) , time_horizon ,
	 "primary reserve" , pre_horizon_zero );
 refuse( b->get_secondary_spinning_reserve( 0 ) , time_horizon ,
	 "secondary reserve" , pre_horizon_zero );
 refuse( b->get_start_up() , nsd , "start-up" ,
	 [ & ]( Index k , double val ) {
	  return( init_on && ( k < min_down_time ) && ( val == 0 ) ); } );
 refuse( b->get_shut_down() , nsd , "shut-down" ,
	 [ & ]( Index k , double val ) {
	  return( ( ! init_on ) && ( k < min_up_time ) && ( val == 0 ) ); } );

 // nor can a fixing of a Variable of an extended formulation be honoured,
 // and ThermalUnitBlock makes none
 const auto ext = fixed_extended_variable();
 if( ! ext.empty() ) {
  if( ! owned )
   f_Block->read_unlock();
  throw( std::logic_error( std::string( "ThermalUnitDPSolver::load_fixings: "
					   "fixed Variable of the group " ) +
			   ext + " not supported" ) );
  }

 // unlock the Block
 if( ! owned )
  f_Block->read_unlock();

 force_on_fixed_to_maximum();

 }  // end( ThermalUnitDPSolver::load_fixings )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::process_modifications( void )
{
 bool reload = false;

 // note: since processing the Modification is fast, we don't bother with
 // being nice to other processes and do it all with v_mod under lock
  // try to acquire lock, spin on failure
 while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
  ;

 // process all the Modifications
 for( auto mod : v_mod )
  if( guts_of_process_modifications( mod.get() ) ) {
   reload = true;  // a reset must be done
   break;          // ignore all the remaining Modifications
   }

 v_mod.clear();  // all Modifications tackled, clear the list

 f_mod_lock.clear( std::memory_order_release );  // release lock

 if( reload )
  load_parameters();

 }  // end( ThermalUnitDPSolver::process_modifications )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolver::guts_of_process_modifications( const p_Mod mod )
{
 // NBModification
 if( memo_cast< NBModification * >( mod ) )
  return( true );

 // GroupModification
 if( const auto gm = memo_cast< GroupModification * >( mod ) ) {
  bool reload = false;
  for( const auto & submod : gm->sub_Modifications() )
   if( guts_of_process_modifications( submod.get() ) )
    reload = true;

  return( reload );
  }

 // ThermalUnitBlockMod
 if( const auto tubm = memo_cast< ThermalUnitBlockMod * >( mod ) ) {
   auto b = static_cast< ThermalUnitBlock * >( f_Block );

   switch( tubm->type() ) {
    case( ThermalUnitBlockMod::eSetMaxP ):
     return( true );  // the bounds and the default ramps are derived

    case( ThermalUnitBlockMod::eSetInitP ):
     if( ( ! has_ramp_up ) || ( ! has_ramp_down ) )
      return( true );  // the default ramps depend on InitialPower
     initial_power = b->get_initial_power();
     stage = start;
     return( false );

    case( ThermalUnitBlockMod::eSetInitUD ):
     init_up_down_time = b->get_init_up_down_time();
     min_up_time = b->get_min_up_time();
     min_down_time = b->get_min_down_time();
     if( init_up_down_time > 0 )
      if( min_up_time > init_up_down_time )
       t_init = std::min( time_horizon , min_up_time - init_up_down_time );
      else
       t_init = 0;
     else
      if( min_down_time > - init_up_down_time )
       t_init = std::min( time_horizon , min_down_time + init_up_down_time );
      else
       t_init = 0;
     stage = start;
     return( false );

    case( ThermalUnitBlockMod::eSetAv ):
     return( true );  // the operational bounds are reloaded

    case( ThermalUnitBlockMod::eSetSUC ):
     startup_costs = b->get_start_up_cost();
     stage = start;  // they are in the costs of the arcs [see build_graph()]
     return( false );

    case( ThermalUnitBlockMod::eSetSDC ):
     shutdown_costs = b->get_shut_down_cost();
     stage = start;  // they are in the costs of the arcs [see build_graph()]
     return( false );

    case( ThermalUnitBlockMod::eSetLinT ):
     retrieve_term( linear_term , b->get_linear_term() );
     if( stage > graph_OK )
      stage = graph_OK;
     return( false );

    case( ThermalUnitBlockMod::eSetQuadT ):
     retrieve_term( quad_term , b->get_quad_term() );
     if( stage > graph_OK )
      stage = graph_OK;
     return( false );

    case( ThermalUnitBlockMod::eSetConstT ):
     retrieve_term( const_term , b->get_const_term() );
     stage = start;
     return( false );

    case( ThermalUnitBlockMod::eSetPrSpResCost ):
     // a unit without the reserve has neither its rows nor its cost, as
     // when the data are loaded [see load_common_parameters()]
     if( b->has_primary_reserve() )
      primary_reserve_cost = b->get_primary_spinning_reserve_cost();
     if( stage > graph_OK )
      stage = graph_OK;  // reserve price feeds the per-period ED
     return( false );

    case( ThermalUnitBlockMod::eSetSecSpResCost ):
     // a unit without the reserve has neither its rows nor its cost, as
     // when the data are loaded [see load_common_parameters()]
     if( b->has_secondary_reserve() )
      secondary_reserve_cost = b->get_secondary_spinning_reserve_cost();
     if( stage > graph_OK )
      stage = graph_OK;
     return( false );

    case( ThermalUnitBlockMod::eSetReactiveLinT ):
     // the reactive price feeds the off-box constant Q_star and, when the box
     // is commitment-gated, the per-on-period increment reactive_delta that
     // enters the on-arc fixed costs; a full re-run (stage = start) rebuilds
     // both from the refreshed price; a unit without reactive power (no box,
     // see load_parameters()) keeps it empty
     if( ! reactive_min.empty() ) {
      retrieve_term( reactive_linear_term , b->get_reactive_linear_term() );
      fill_reactive_delta();
      }
     stage = start;
     return( false );

    case( ThermalUnitBlockMod::eSetInvCost ): {
     // the cost of the design (investment) variable has (possibly) changed,
     // e.g. because a dualizing Solver pushed a multiplier into its
     // Objective coefficient. Refresh the copy from get_design_cost(); only
     // invalidate the cached state when the value actually changed, since
     // this is issued whenever the Objective is touched (the design index
     // is always in range)
     auto nc = b->get_design_cost();
     if( nc != design_cost ) {
      design_cost = nc;
      stage = start;
      }
     return( false );
     }

    case( ThermalUnitBlockMod::eFixVars ):
     // the fixed status of some Variable changed: the graph has to be
     // rebuilt from scratch, as build_graph() re-reads the fixings (via
     // load_fixings()) and prunes the incompatible arcs
     stage = start;
     return( false );

    }  // end( switch )

  return( true );

  }  // end( ThermalUnitBlockMod )

 return( false );  // any other Modification: I assume it's harmless

 }  // end( ThermalUnitDPSolver::guts_of_process_modifications )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolver::DPEDSolver * ThermalUnitDPSolver::get_on_ed( Index i )
{
 if( ! v_on_eds[ i ] )
  v_on_eds[ i ] = std::make_unique< DPEDSolver >( i , this );
 return( v_on_eds[ i ].get() );
 }

/*--------------------------------------------------------------------------*/
/*----------- METHODS OF ThermalUnitDPSolver::DPEDSolver -------------------*/
/*--------------------------------------------------------------------------*/

ThermalUnitDPSolver::DPEDSolver::DPEDSolver( Index h ,
                                             ThermalUnitDPSolver * s )
 : EDSolver( h , s )
{
 auto & time_horizon = f_solver->time_horizon;

 // when the unit carries spinning-reserve data the economic dispatch adds
 // the piecewise-linear reserve discount g_t to the per-period cost,
 // splitting the value-function pieces at g_t's (at most ~5 internal)
 // breakpoints; doubling each ping-pong half is therefore more than enough.
 // f_rmul == 1 reproduces the plain quadratic dispatch exactly (g_t absent)
 f_rmul = ( ( ! f_solver->primary_rho.empty() ) ||
            ( ! f_solver->secondary_rho.empty() ) ) ? 2 : 1;

 #if( COMPUTE_DUALS )
  Index coeffsize = time_horizon * time_horizon + f_h * f_h -
                    2 * f_h * time_horizon;
 #else
  // Index coeffsize = 4 * ( time_horizon - f_h + 1 );
  // the theory says it should work, but it does not
  Index coeffsize = f_rmul * 4 * time_horizon;
 #endif
 if( coeffsize != coeffs.size() ) {
  coeffs.resize( coeffsize );
  #if( COMPUTE_DUALS )
   m.resize( coeffsize + time_horizon - f_h );
   v.resize( time_horizon );
   pos.resize( time_horizon );
  #else
   m.resize( coeffsize + 2 );
   v.resize( 2 );
   pos.resize( 2 );
  #endif
  unc_p.resize( time_horizon );
  con_p.resize( time_horizon );
  }
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::DPEDSolver::compute_costs(
 std::vector< double > & costs )
{
 // scalar values
 auto time_horizon = f_solver->time_horizon;
 auto init_up_down_time = f_solver->init_up_down_time;
 auto initial_power = f_solver->initial_power;

 // power vectors
 const auto & min_power = f_solver->min_power;
 const auto & max_power = f_solver->max_power;
 const auto & delta_ramp_up = f_solver->delta_ramp_up;
 const auto & delta_ramp_down = f_solver->delta_ramp_down;
 const auto & bound_on = f_solver->bound_on;
 const auto & bound_down = f_solver->bound_down;

 // coefficients of the objective function
 const auto & quad_term = f_solver->quad_term;
 const auto & linear_term = f_solver->linear_term;

 // reserve rewarded: take the residual-ramp reserve path, which carries a
 // convex piecewise-quadratic value function and folds the
 // (deliverability-correct) reserve reward into the ramp-window minimisation
 // (sliding_min_corr). The energy-only single-parabola sweep below covers
 // the unrewarded case
 if( ! f_solver->eff_disc.empty() ) {
  compute_costs_reserve( costs );
  return;
  }

 Index k = f_h;

 // the stop by the cost-to-go of build_ramp_ctg() [see
 // compute_costs_reserve()], with z_{h,k} given by its pieces in m[] and
 // coeffs[]
 PQFun zw;
 const auto wstop = [ & ]( Index bm , Index bt , Index np , Index kk ) {
  if( f_solver->f_wctg.empty() )
   return( false );
  zw.clear();
  for( Index i = 0 ; i < np ; ++i )
   zw.push_back( { coeffs[ bt + i ].alfa , coeffs[ bt + i ].beta ,
                   coeffs[ bt + i ].gamma , m[ bm + i ] , m[ bm + i + 1 ] } );
  const double lev = f_bnd_budget - f_solver->f_cf[ kk + 1 ] +
                     f_solver->f_wctg_eps;
  double a , b;
  return( f_solver->min_sum( zw , f_solver->f_wctg[ kk ] , lev , a , b ) >
          lev );
  };

 coeffs[ 0 ].alfa = quad_term[ k ];
 coeffs[ 0 ].beta = linear_term[ k ];
 coeffs[ 0 ].gamma = 0;

 /* Initialize the vector m containing the endpoints of the pieces.
  * At first, it contains the two endpoints of the individual piece.
  * At startup, power can't exceed the bound-on value \barl_k.
  * However, if the unit is on at the beginning of the time horizon with
  * the given initial value initial_power, then the interval is restricted
  * to take it into account. */

 if( ( f_h == 0 ) && ( init_up_down_time > 0 ) ) {
  m[ 0 ] = std::max( min_power[ k ] , initial_power - delta_ramp_down[ k ] );
  m[ 1 ] = std::min( max_power[ k ] , initial_power + delta_ramp_up[ k ] );
  }
 else {
  m[ 0 ] = min_power[ k ];
  m[ 1 ] = std::min( bound_on[ k ] , max_power[ k ] );  // \bar{l}_k
  }

 // no power at h is compatible with the ramp out of the initial power, or
 // with the start-up limit (the domain comes out inverted, say p^0 minus
 // the ramp-down above the maximum power): no run started at h is feasible
 if( m[ 0 ] > m[ 1 ] + f_solver->eps ) {
  for( Index kk = k ; kk < time_horizon ; ++kk ) {
   unc_p[ kk ] = con_p[ kk ] = min_power[ kk ];
   costs[ kk ] = TUDPINF;
   }
  return;
  }

 #if ( COMPUTE_DUALS )
  Index mcnt = 2;
  Index coeffcnt = 1;
  v[ k ] = 0;
  pos[ k ].begm = 0;
  pos[ k ].begt = 0;
 #else
  Index coeffcnt = f_rmul * 2 * ( time_horizon - f_h );
  // next free position in coeffs[]
  Index mcnt = f_rmul * 2 * ( time_horizon - f_h ) + 1;
  // next free position in m[]
  Index nextk = 1;     // next free position in v[], pos[]
  // since there are only two positions, nextk ping-pongs between 1 and 0

  v[ 0 ] = 0;
  // initialize the vector pos containing the initial indices of the pieces.
  pos[ 0 ].begm = 0;
  pos[ 0 ].begt = 0;
 #endif

 // initialize the vector of unconstrained power values, i.e., power values
 // not constrained by bound_down[ k ] (energy-only sweep; the reserve case
 // returned above)
 {
  if( std::abs( coeffs[ 0 ].alfa ) <= 1e-16 )
   unc_p[ k ] = ( coeffs[ 0 ].beta <= 0 ? m[ 1 ] : m[ 0 ] );
  else
   unc_p[ k ] = std::min( m[ 1 ] ,
			  std::max( m[ 0 ] ,
				    -coeffs[ 0 ].beta /
				    ( 2 * coeffs[ 0 ].alfa )
				    ) );

  /* Initialize the vector of constrained power values, that will be
   * computed at each iteration.
   * Constrained means that they must be <= bound_down[ k ] */

  if( ( k < time_horizon - 1 ) && ( unc_p[ k ] > bound_down[ k + 1 ] ) )
   con_p[ k ] = bound_down[ k + 1 ];
  else
   con_p[ k ] = unc_p[ k ];

  costs[ k ] = coeffs[ 0 ].alfa * con_p[ k ] * con_p[ k ] +
               coeffs[ 0 ].beta * con_p[ k ];
  // a shut-down cap below the domain: the run cannot close at k
  if( ( k < time_horizon - 1 ) &&
      ( bound_down[ k + 1 ] < m[ 0 ] - f_solver->eps ) )
   costs[ k ] = TUDPINF;

  // the bound of set_bound(), with the minimum of z_{h,h} at unc_p[ k ]
  f_steps = 1;
  if( f_bnd_g && ( k < time_horizon - 1 ) &&
      ( ( coeffs[ 0 ].alfa * unc_p[ k ] * unc_p[ k ] +
	  coeffs[ 0 ].beta * unc_p[ k ] + f_bnd_g[ k ] >
	  f_bnd_budget ) || wstop( 0 , 0 , 1 , k ) ) ) {
   for( Index kk = k + 1 ; kk < time_horizon ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }
  }

 // outermost loop - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 for( ; ++k < time_horizon ; ) {
  /* Building pieces: \bar{m}_0 is the first endpoint of the first piece of
   * the z_{hk}(\bar{p}) objective function. Such endpoint will be saved in
   * the m vector. */

  #if( COMPUTE_DUALS )
   pos[ k ].begm = mcnt;
   pos[ k ].begt = coeffcnt;

   m[ mcnt ] = std::max( min_power[ k ] ,
			 m[ pos[ k - 1 ].begm ] - delta_ramp_down[ k ] );
  #else
   pos[ nextk ].begm = mcnt;
   pos[ nextk ].begt = coeffcnt;

   m[ mcnt ] = std::max( min_power[ k ] ,
			 m[ pos[ 1 - nextk ].begm ] - delta_ramp_down[ k ]
			 );
  #endif

  double p_bar = m[ mcnt ];  // \bar{m}_0
  Index v_bar = 0;           // after the case 3 will contain v[ k ]

  // compute q, the index of the piece where p^*(\bar{p}) belongs.

  double pstar;  // p^*(\bar{p})

  if( p_bar < unc_p[ k - 1 ] )
   pstar = std::min( unc_p[ k - 1 ] , p_bar + delta_ramp_down[ k ] );
  else
   pstar = std::max( unc_p[ k - 1 ] , p_bar - delta_ramp_up[ k ] );

  #if( COMPUTE_DUALS )
   Index qm = pos[ k - 1 ].begm;

   while( ( pstar >= m[ qm + 1 ] ) && ( qm < pos[ k ].begm - 2 ) )
    ++qm;

   Index q = qm - pos[ k - 1 ].begm + pos[ k - 1 ].begt;

   // compute the last endpoint of the piece, \bar{u}
   double u_bar = std::min( max_power[ k ] ,
			    m[ mcnt - 1 ] + delta_ramp_up[ k ] );
  #else
   Index qm = pos[ 1 - nextk ].begm;
   /*!!
   Index poslim = pos[ 1 - nextk ].begm + ( v[ 1 - nextk ] + 1 ) + 1 - 2;

   while( ( pstar >= m[ qm + 1 ] ) && ( qm < poslim ) )
    ++qm;
    !!*/

   if( ( v[ 1 - nextk ] >= 0 ) ||
       ( pos[ 1 - nextk ].begm > - v[ 1 - nextk ] ) ) {
    Index poslim = pos[ 1 - nextk ].begm + v[ 1 - nextk ];

    while( ( pstar >= m[ qm + 1 ] ) && ( qm < poslim ) )
     ++qm;
    }

   Index q = qm - pos[ 1 - nextk ].begm + pos[ 1 - nextk ].begt;

   // compute the last endpoint of the piece, \bar{u}
   double u_bar = std::min( max_power[ k ] ,
			    m[ pos[ 1 - nextk ].begm + v[ 1 - nextk ] + 1 ]
			    + delta_ramp_up[ k ] );
  #endif

  // no power at k is compatible with the ramp out of k-1 (the domain comes
  // out inverted, say min_power[ k ] above what the unit can ramp up to):
  // the run started at h cannot reach k, hence nothing beyond it either
  if( p_bar > u_bar + f_solver->eps ) {
   for( Index kk = k ; kk < time_horizon ; ++kk ) {
    unc_p[ kk ] = con_p[ kk ] = min_power[ kk ];
    costs[ kk ] = TUDPINF;
    }
   f_steps = k - f_h;
   return;
   }
  const double lo_k = p_bar;  // the left end of the domain at k

  ++mcnt;

  bool firstTime = true;
  bool at_u_bar = false;  // CASE 1 has covered the domain up to u_bar

  // CASE 1- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  while( unc_p[ k - 1 ] > p_bar + delta_ramp_down[ k ] + f_solver->eps )
  {
   // set coeffs fields to compute \bar{z}^{\bar{v}}(p)

   coeffs[ coeffcnt ].alfa = quad_term[ k ] + coeffs[ q ].alfa;
   coeffs[ coeffcnt ].beta = linear_term[ k ] + coeffs[ q ].beta +
                             2 * delta_ramp_down[ k ] * coeffs[ q ].alfa;
   coeffs[ coeffcnt ].gamma = coeffs[ q ].gamma +
    coeffs[ q ].alfa * delta_ramp_down[ k ] * delta_ramp_down[ k ] +
    coeffs[ q ].beta * delta_ramp_down[ k ];

   /* Compute the maximum value for \bar{p} such that:
    * - p^*_k(\bar{p}) stays in the q-th interval;
    * - unc_p stays out of the admissible range;
    * - \bar{p} stays admissible. */

   if( m[ qm + 1 ] - delta_ramp_down[ k ] <
       unc_p[ k - 1 ] - delta_ramp_down[ k ] - f_solver->eps ) {
    p_bar = m[ qm + 1 ] - delta_ramp_down[ k ];
    ++q;
    ++qm;
    }
   else
    p_bar = unc_p[ k - 1 ] - delta_ramp_down[ k ];

   if( p_bar >= u_bar ) {  // u_bar is more than a ramp-down below unc_p[k-1]
    p_bar = u_bar;         // (say max_power[ k ] is), so the domain ends here
    at_u_bar = true;
    }

   ++v_bar;
   m[ mcnt++ ] = p_bar;

   // compute unc_p, unconstrained optimal value for z_{hk}

   if( firstTime &&
       ( 2 * coeffs[ coeffcnt ].alfa * p_bar +
         coeffs[ coeffcnt ].beta > 0 ) ) {
    if( std::abs( coeffs[ coeffcnt ].alfa ) <= 1e-16 ) {
     if( coeffs[ coeffcnt ].beta >= 0 )
      unc_p[ k ] = m[ mcnt - 2 ];
     // else do nothing, the function is still decreasing in the next interval
     }
    else
     unc_p[ k ] = std::max( m[ mcnt - 2 ] ,
	        - coeffs[ coeffcnt ].beta / ( 2 * coeffs[ coeffcnt ].alfa ) );
    firstTime = false;
    }

   ++coeffcnt;

   if( at_u_bar )
    break;
   }  // end( while( CASE 1 ) )

  // CASE 2- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  if( ( ! at_u_bar ) && ( unc_p[ k - 1 ] >= p_bar - delta_ramp_up[ k ] ) ) {

   // set coeffs fields to compute \bar{z}^{\bar{v}}(p)

   coeffs[ coeffcnt ].alfa = quad_term[ k ];
   coeffs[ coeffcnt ].beta = linear_term[ k ];
   coeffs[ coeffcnt ].gamma =
    coeffs[ q ].alfa * unc_p[ k - 1 ] * unc_p[ k - 1 ] +
    coeffs[ q ].beta * unc_p[ k - 1 ] + coeffs[ q ].gamma;

   /* compute the maximum value for \bar{p} such that:
    * - unc_p stays out of the admissible range;
    * - \bar{p} stays admissible. */

   p_bar = std::min( u_bar , unc_p[ k - 1 ] + delta_ramp_up[ k ] );

   ++v_bar;
   m[ mcnt++ ] = p_bar;

   if( firstTime &&
       ( 2 * coeffs[ coeffcnt ].alfa * p_bar +
         coeffs[ coeffcnt ].beta > 0 ) ) {
    if( std::abs( coeffs[ coeffcnt ].alfa ) <= 1e-16 ) {
     if( coeffs[ coeffcnt ].beta >= 0 )
      unc_p[ k ] = m[ mcnt - 2 ];
     // else do nothing, the function is still decreasing in the next interval
     }
    else
     unc_p[ k ] = std::max( m[ mcnt - 2 ] ,
		- coeffs[ coeffcnt ].beta / ( 2 * coeffs[ coeffcnt ].alfa ) );
    firstTime = false;
    }

   ++coeffcnt;

   }  // end( if( CASE 2 ) )

  // CASE 3- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  while( p_bar < u_bar ) {
   // set coeffs fields to compute \bar{z}^{\bar{v}}(p)

   coeffs[ coeffcnt ].alfa = quad_term[ k ] + coeffs[ q ].alfa;
   coeffs[ coeffcnt ].beta = linear_term[ k ] + coeffs[ q ].beta -
                              2 * delta_ramp_up[ k ] * coeffs[ q ].alfa;
   coeffs[ coeffcnt ].gamma = coeffs[ q ].gamma +
    coeffs[ q ].alfa * delta_ramp_up[ k ] * delta_ramp_up[ k ] -
    coeffs[ q ].beta * delta_ramp_up[ k ];

   /* Compute the maximum value for \bar{p} such that:
    * - p^*_k(\bar{p}) stays in the q-th interval;
    * - \bar{p} stays admissible. */

   p_bar = std::min( m[ qm + 1 ] + delta_ramp_up[ k ] , u_bar );

   ++v_bar;
   m[ mcnt++ ] = p_bar;
   ++q;
   ++qm;

   if( firstTime &&
       ( 2 * coeffs[ coeffcnt ].alfa * p_bar +
         coeffs[ coeffcnt ].beta > 0 ) ) {
    if( std::abs( coeffs[ coeffcnt ].alfa ) <= 1e-16 ) {
     if( coeffs[ coeffcnt ].beta >= 0 )
      unc_p[ k ] = m[ mcnt - 2 ];
     // else do nothing, the function is still decreasing in the next interval
     }
    else
     unc_p[ k ] = std::max( m[ mcnt - 2 ] ,
		- coeffs[ coeffcnt ].beta / ( 2 * coeffs[ coeffcnt ].alfa ) );
    firstTime = false;
    }

   ++coeffcnt;

   }  // end( while( CASE 3 ) )
   // end of the three cases - - - - - - - - - - - - - - - - - - - - - - - -

  #if( COMPUTE_DUALS )
   v[ k ] = v_bar - 1;
  #else
   v[ nextk ] = v_bar - 1;
  #endif

  if( firstTime )  // function is strictly decreasing
   unc_p[ k ] = u_bar;

  // (reserve rewarded is handled by compute_costs_reserve; here z_{h,k} is
  // the pure-energy value function)

  // compute con_p[ k ], constrained optimal value for the entire function.
  // important note: the case where k == time_horizon - 1 is dealt with
  // in a special way, i.e., by not requiring the power to be at the level
  // that would be required for the unit to stop. this means that a less
  // constrained problem is solved, resulting in a smaller value. this is
  // because there is no point in forcing the unit to shut down at the end
  // of the time instant, since what happens after that is irrelevant to
  // the problem we are solving

  if( ( k < time_horizon - 1 ) && ( unc_p[ k ] > bound_down[ k + 1 ] ) )
   con_p[ k ] = bound_down[ k + 1 ];
  else
   con_p[ k ] = unc_p[ k ];

  // compute the cost for the node (h,k) in costs[]

  #if( COMPUTE_DUALS )
    qm = pos[ k ].begm;
  #else
    qm = pos[ nextk ].begm;
  #endif

  //?? while( ( con_p[ k ] > m[ qm + 1 ] ) && ( m[ qm + 1 ] != 0 ) )
  while( con_p[ k ] > m[ qm + 1 ] )
   ++qm;

  // the piece of unc_p[ k ] >= con_p[ k ], for the bound of set_bound()
  Index qu = qm;
  if( f_bnd_g )
   while( unc_p[ k ] > m[ qu + 1 ] )
    ++qu;

  #if( COMPUTE_DUALS )
   const Index zbm = pos[ k ].begm , zbt = pos[ k ].begt;
   const Index znp = v[ k ] + 1;
   q = qm - pos[ k ].begm + pos[ k ].begt;
  #else
   const Index zbm = pos[ nextk ].begm , zbt = pos[ nextk ].begt;
   const Index znp = v[ nextk ] + 1;
   q = qm - pos[ nextk ].begm + pos[ nextk ].begt;
   nextk = 1 - nextk;
   coeffcnt = nextk * f_rmul * ( 2 * time_horizon - f_h );
   mcnt = nextk * ( f_rmul * ( 2 * time_horizon - f_h ) + 1 );
  #endif

  costs[ k ] = coeffs[ q ].alfa * con_p[ k ] * con_p[ k ] +
               coeffs[ q ].beta * con_p[ k ] + coeffs[ q ].gamma;
  // a shut-down cap below the domain: the run cannot close at k
  if( ( k < time_horizon - 1 ) &&
      ( bound_down[ k + 1 ] < lo_k - f_solver->eps ) )
   costs[ k ] = TUDPINF;

  // the bound of set_bound(), with the minimum of z_{h,k} at unc_p[ k ]
  f_steps = k - f_h + 1;
  if( f_bnd_g && ( k < time_horizon - 1 ) ) {
   const auto & cu = coeffs[ q + ( qu - qm ) ];
   if( ( cu.alfa * unc_p[ k ] * unc_p[ k ] + cu.beta * unc_p[ k ] +
	 cu.gamma + f_bnd_g[ k ] > f_bnd_budget ) ||
       wstop( zbm , zbt , znp , k ) ) {
    for( Index kk = k + 1 ; kk < time_horizon ; ++kk )
     costs[ kk ] = TUDPINF;
    return;
    }
   }

  }  // end( for( k ) )
 }  // end( ThermalUnitDPSolver::DPEDSolver::compute_costs )

/*--------------------------------------------------------------------------*/

// economic-dispatch sweep with the residual-ramp reserve reward folded in
// (taken instead of compute_costs() whenever some reserve is rewarded).
// Unlike the energy-only single-parabola sweep, it carries a convex
// piecewise-quadratic value function z_{h,k}(p) (a base-class PQFun) and, at
// each interior step, replaces the pure-energy ramp-window projection with
// the base class' sliding_min_corr(), the deliverability-correct
// residual-ramp transition of paper section 5.4 (the reserve reward under
// the residual band min(A_t(p), B(p-q)) is folded INTO the minimisation).
// The base case (start-up) has no predecessor, hence no ramp coupling, so
// its reward is the plain capacity band g^0 (eff_disc_su). The shut-down
// readout re-solves the closing transition with the shut-down reserve cap
// bound_down[k+1]. Fills the same costs[k] = ED(h,k), and (for the
// energy-projection backward recovery of compute_power_variables) the
// unconstrained / shut-down-constrained optima unc_p[k] / con_p[k]
void ThermalUnitDPSolver::DPEDSolver::compute_costs_reserve(
 std::vector< double > & costs )
{
 auto S = f_solver;
 const auto & min_power = S->min_power;
 const auto & max_power = S->max_power;
 const auto & bound_on = S->bound_on;
 const auto & bound_down = S->bound_down;
 const auto & dru = S->delta_ramp_up;
 const auto & drd = S->delta_ramp_down;
 const auto & quad = S->quad_term;
 const auto & lin = S->linear_term;
 const Index T = S->time_horizon;
 const Index h = f_h;

 // base case z_{h,h}- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // energy f^h on the start-up domain + the start-up capacity-band reserve
 // (no predecessor => no ramp coupling => no corr), or, for the run that
 // continues from before the horizon, the band of the move from
 // InitialPower [see initial_reserve_discount()]
 const bool init_on = ( h == 0 ) && ( S->init_up_down_time > 0 );
 double lo0 , hi0;
 if( init_on ) {                       // already on at t=0: ramp domain
  lo0 = std::max( min_power[ h ] , S->initial_power - drd[ h ] );
  hi0 = std::min( max_power[ h ] , S->initial_power + dru[ h ] );
  }
 else {                                // genuine start-up: [lp, min(bl,up)]
  lo0 = min_power[ h ];
  hi0 = std::min( bound_on[ h ] , max_power[ h ] );
  }

 // an inverted domain at h: no run started at h is feasible [see
 // compute_costs()]
 if( lo0 > hi0 + S->eps ) {
  for( Index kk = h ; kk < T ; ++kk ) {
   unc_p[ kk ] = con_p[ kk ] = min_power[ kk ];
   costs[ kk ] = TUDPINF;
   }
  return;
  }

 // the stop by the cost-to-go of build_ramp_ctg(): no completion of the
 // power p at k costs less than W^on_k( p )
 const auto wstop = [ & ]( const PQFun & zz , Index k ) {
  if( S->f_wctg.empty() )
   return( false );
  const double lev = f_bnd_budget - S->f_cf[ k + 1 ] + S->f_wctg_eps;
  double a , b;
  return( S->min_sum( zz , S->f_wctg[ k ] , lev , a , b ) > lev );
  };

 PQFun z;
 z.push_back( PieceQuad{ quad[ h ] , lin[ h ] , 0.0 , lo0 , hi0 } );  // f^h
 // start-up capacity band, or that of the move from InitialPower if already
 // on at t=0 (interior cap max_power), as the run-length solver does
 S->add_pwq( z , init_on ? S->initial_reserve_discount( max_power[ h ] )
                         : S->build_reserve_discount( h , bound_on[ h ] ) );

 // readout ED(h,h): single-period interval, read over the base domain
 // capped by bound_down[h+1]; the capacity band is the base one, capped
 // by bound_down[h+1] as well when the unit is shut down at h+1
 {
  auto uu = S->min_over( z , lo0 , hi0 );
  unc_p[ h ] = uu.second;
  const double cap0 = init_on ? max_power[ h ] : bound_on[ h ];
  if( ( h < T - 1 ) && ( bound_down[ h + 1 ] < std::max( hi0 , cap0 ) ) ) {
   const double rhi = std::min( double( bound_down[ h + 1 ] ) , hi0 );
   PQFun zsd;
   zsd.push_back( PieceQuad{ quad[ h ] , lin[ h ] , 0.0 , lo0 , hi0 } );
   const double capsd = std::min( cap0 , double( bound_down[ h + 1 ] ) );
   S->add_pwq( zsd , init_on ? S->initial_reserve_discount( capsd )
                             : S->build_reserve_discount( h , capsd ) );
   auto cc = S->min_over( zsd , lo0 , rhi );
   con_p[ h ] = ( rhi >= lo0 - 1e-12 ) ? cc.second : rhi;
   costs[ h ] = cc.first;
   }
  else {
   con_p[ h ] = uu.second;
   costs[ h ] = uu.first;
   }

  // the bound of set_bound(), with the minimum of z_{h,h}
  f_steps = 1;
  if( f_bnd_g && ( h < T - 1 ) &&
      ( ( uu.first + f_bnd_g[ h ] > f_bnd_budget ) ||
        wstop( z , h ) ) ) {
   for( Index kk = h + 1 ; kk < T ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }
  }

 // forward sweep k = h+1 .. T-1- - - - - - - - - - - - - - - - - - - - - - -
 for( Index k = h + 1 ; k < T ; ++k ) {
  const double plo = z.front().left , phi = z.back().right;
  const double lo_k = std::max( min_power[ k ] , plo - drd[ k ] );
  const double hi_k = std::min( max_power[ k ] , phi + dru[ k ] );

  // interior transition into k (capacity cap = max_power): fold the full
  // residual-ramp reward via sliding_min_corr, then add the energy f^k
  PQFun zk;
  S->sliding_min_corr( z , dru[ k ] , drd[ k ] , lo_k , hi_k , k ,
                       zk , -1.0 );
  S->add_quadratic( zk , quad[ k ] , lin[ k ] , 0.0 );

  if( zk.empty() ) {
   // no power at k is compatible with the ramp out of k-1 [the domain comes
   // out inverted, say max_power[ k ] below what the unit can ramp down to]:
   // the run started at h cannot reach k, hence it cannot reach anything
   // beyond it either
   for( Index kk = k ; kk < T ; ++kk ) {
    unc_p[ kk ] = con_p[ kk ] = min_power[ kk ];
    costs[ kk ] = TUDPINF;
    }
   f_steps = k - h;
   return;
   }

  auto uu = S->min_over( zk , lo_k , hi_k );
  unc_p[ k ] = uu.second;

  // readout ED(h,k) = shut-down at k. When bound_down[k+1] is a tighter cap
  // and k is not the horizon end, the closing transition has the shut-down
  // reserve cap over the capped domain; otherwise the interior value serves
  if( ( k < T - 1 ) && ( bound_down[ k + 1 ] < max_power[ k ] - 1e-12 ) ) {
   const double shi = std::min( double( bound_down[ k + 1 ] ) , hi_k );
   if( shi >= lo_k - 1e-12 ) {         // nonempty, possibly a single point
    // (shut_down_limit == min_power, the default, collapses it to one)
    // the band min( p - P^mn , cap - p ) is p - P^mn for both caps where
    // p <= mid, hence there the closing transition equals zk (and
    // everywhere if no reserve is rewarded at k): if the minimum of zk over
    // [ lo_k , min( shi , mid ) ] is before the right end, it is a local,
    // hence global, minimum of the closing transition, which is convex,
    // and the latter need not be computed
    const double mid = 0.5 * ( min_power[ k ] + bound_down[ k + 1 ] );
    const bool same = f_solver->eff_disc[ k ].empty() || ( shi <= mid );
    const double rr = same ? shi : mid;
    std::pair< double , double > cc{ TUDPINF , 0.0 };
    if( rr >= lo_k - 1e-12 )
     cc = S->min_over( zk , lo_k , std::max( rr , lo_k ) );
    if( ! ( ( cc.first < TUDPINF ) &&
            ( same || ( cc.second < rr - 1e-9 ) ) ) ) {
     PQFun zsd;
     S->sliding_min_corr( z , dru[ k ] , drd[ k ] , lo_k , shi , k ,
                          zsd , double( bound_down[ k + 1 ] ) );
     S->add_quadratic( zsd , quad[ k ] , lin[ k ] , 0.0 );
     cc = S->min_over( zsd , lo_k , shi );
     }
    con_p[ k ] = cc.second;
    costs[ k ] = cc.first;
    }
   else {                              // the shut-down cap is unreachable:
    con_p[ k ] = shi;                  // closing the run at k is infeasible
    costs[ k ] = TUDPINF;
    }
   }
  else {                             // no tighter shut-down cap / horizon end
   con_p[ k ] = uu.second;
   costs[ k ] = uu.first;
   }

  // the bound of set_bound(), with the minimum of z_{h,k}
  f_steps = k - h + 1;
  if( f_bnd_g && ( k < T - 1 ) &&
      ( ( uu.first + f_bnd_g[ k ] > f_bnd_budget ) ||
        wstop( zk , k ) ) ) {
   for( Index kk = k + 1 ; kk < T ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }

  z.swap( zk );
  }

 }  // end( ThermalUnitDPSolver::DPEDSolver::compute_costs_reserve )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::DPEDSolver::compute_power_variables(
 Index k , std::vector< double > & p )
{
 auto & delta_ramp_up = f_solver->delta_ramp_up;
 auto & delta_ramp_down = f_solver->delta_ramp_down;

 // reserve rewarded: corr-aware recovery. The energy-only backward
 // projection below would ignore the reserve reward, which shifts the
 // optimal predecessor power away from the pure-energy ramp projection. So
 // recompute the source-f_h value functions z_{h,t} (the same sweep as
 // compute_costs_reserve) up to k, storing them, then walk the on-run back
 // with reserve_corr_argmin(), exactly as
 // ThermalUnitExtDPSolver::build_solution does (acap = the shut-down cap on
 // the closing step, interior otherwise)
 if( ! f_solver->eff_disc.empty() ) {
  auto S = f_solver;
  const auto & min_power = S->min_power;
  const auto & max_power = S->max_power;
  const auto & bound_on = S->bound_on;
  const auto & bound_down = S->bound_down;
  const auto & dru = S->delta_ramp_up;
  const auto & drd = S->delta_ramp_down;
  const auto & quad = S->quad_term;
  const auto & lin = S->linear_term;
  const Index T = S->time_horizon;
  const Index h = f_h;

  std::vector< PQFun > Z( k + 1 );   // Z[ t ] = z_{h,t}, t in [ h , k ]

  const bool init_on = ( h == 0 ) && ( S->init_up_down_time > 0 );
  double lo0 , hi0;
  if( init_on ) {
   lo0 = std::max( min_power[ h ] , S->initial_power - drd[ h ] );
   hi0 = std::min( max_power[ h ] , S->initial_power + dru[ h ] );
   }
  else {
   lo0 = min_power[ h ];
   hi0 = std::min( bound_on[ h ] , max_power[ h ] );
   }
  PQFun z;
  z.push_back( PieceQuad{ quad[ h ] , lin[ h ] , 0.0 , lo0 , hi0 } );
  S->add_pwq( z , init_on ? S->initial_reserve_discount( max_power[ h ] )
                          : S->build_reserve_discount( h , bound_on[ h ] ) );
  Z[ h ] = z;
  for( Index t = h + 1 ; t <= k ; ++t ) {
   const double plo = z.front().left , phi = z.back().right;
   const double lo_t = std::max( min_power[ t ] , plo - drd[ t ] );
   const double hi_t = std::min( max_power[ t ] , phi + dru[ t ] );
   PQFun zt;
   S->sliding_min_corr( z , dru[ t ] , drd[ t ] , lo_t , hi_t , t ,
                        zt , -1.0 );
   S->add_quadratic( zt , quad[ t ] , lin[ t ] , 0.0 );
   z.swap( zt );
   Z[ t ] = z;
   }

  p[ k ] = con_p[ k ];   // closing (shut-down-constrained) optimum at k
  double acap = ( ( k < T - 1 ) &&
                  ( bound_down[ k + 1 ] < max_power[ k ] - 1e-12 ) )
              ? double( bound_down[ k + 1 ] ) : -1.0;
  for( Index t = k ; t > h ; --t ) {
   p[ t - 1 ] = S->reserve_corr_argmin( Z[ t - 1 ] , dru[ t ] ,
                                        drd[ t ] , t , p[ t ] , acap );
   acap = -1.0;   // only the closing step carries the shut-down cap
   }
  return;
  }

 p[ k ] = con_p[ k ];

 for( Index t = k ; t-- > f_h ; ) {
  /* Project unconstrained optimal value unc_p[ t ] on the interval:
   * [ p[ t + 1 ] - delta_ramp_up[ t + 1 ] ,
   *   p[ t + 1 ] + delta_ramp_down[ t + 1 ] ]
   *
   * If the unconstrained optimal value is on the left of the interval,
   * then the optimal power value is the left endpoint of the function.
   *
   * If the unconstrained optimal value is inside the interval,
   * then the optimal power value is exactly the unconstrained optimal value.
   *
   * If the unconstrained optimal value is on the right of the interval,
   * then the optimal power value is the right endpoint of the function.
   */

  if( unc_p[ t ] < p[ t + 1 ] - delta_ramp_up[ t + 1 ] )
   p[ t ] = p[ t + 1 ] - delta_ramp_up[ t + 1 ];
  else
   if( unc_p[ t ] <= p[ t + 1 ] + delta_ramp_down[ t + 1 ] )
    p[ t ] = unc_p[ t ];
   else
    p[ t ] = p[ t + 1 ] + delta_ramp_down[ t + 1 ];
  }
 }  // end( ThermalUnitDPSolver::DPEDSolver::compute_power_variables )

/*--------------------------------------------------------------------------*/
/*----------------- End File ThermalUnitDPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
