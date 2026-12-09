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

// Attach this Solver to a ThermalUnitBlock. The concrete type of the Block
// is checked with typeid() (as opposed to dynamic_cast<>) to intentionally
// *exclude* classes derived from ThermalUnitBlock: such derivatives might
// add constraints or variables (e.g., the modulation of a NuclearUnitBlock)
// whose semantics are not understood by this DP. When a matching Block is
// attached, all input parameters are loaded eagerly so that run_DP() can
// use them directly at the next compute().

void ThermalUnitExtDPSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 Solver::set_Block( block );

 if( block ) {
  if( typeid( ThermalUnitBlock ) != typeid( *f_Block ) )
   throw( std::runtime_error(
    "ThermalUnitExtDPSolver::set_Block: ThermalUnitBlock required." ) );
  load_parameters();
  }
 }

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

/*--------------------------------------------------------------------------*/

// Write the optimal schedule stored in P[] and U[] into the variables of
// the ThermalUnitBlock. The DP only knows the canonical (active power,
// commitment) representation; the Block is responsible for filling in the
// formulation-specific auxiliaries (start_up / shut_down indicators,
// perspective-cut variables when PCuts is on, ...) consistently from
// (P, U) -- see ThermalUnitBlock::set_solution() for the details.

void ThermalUnitExtDPSolver::recover_schedule( std::vector< double > & p ,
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

 // canonical part: active power and commitment from the DP's (P, U)
 for( Index i = 0 ; i < time_horizon ; ++i ) {
  p[ i ] = built ? P[ i ] : 0;
  u[ i ] = ( built && U[ i ] ) ? 1 : 0;
  }

 // spinning reserve variables (if present): the optimal pr/sr provision
 // given the recovered power profile P[]. The reserve band must be the
 // SAME the DP priced, else the recovered solution would disagree with
 // the reported value. It is the residual-ramp band: the capacity band
 // around P[i], with the cap bound_on at a start-up, bound_down[i+1] at
 // a shut-down (off at i+1), and max_power at an interior period /
 // on-to-end, intersected, at an interior (both i-1 and i on)
 // transition, with the ramp room left over after the scheduled move,
 // min( DRU_{i-1} - (P[i]-P[i-1]) , DRD_{i-1} + (P[i]-P[i-1]) ).
 // There is no ramp term at a start-up (no in-interval predecessor),
 // while at i == 0 with the unit on before the horizon the ramp room is
 // that of the move from InitialPower, as in the DP. A start-up is the
 // first on-instant of an on-interval.
 auto res_band = [ & ]( Index i ) -> double {
  if( ! ( built && U[ i ] ) )
   return( 0 );                                      // off: no reserve
  const bool is_su = ( i == 0 ) ? ( init_up_down_time <= 0 )
                                : ( ! U[ i - 1 ] );
  double cap = is_su ? double( bound_on[ i ] )       // start-up
                     : max_power[ i ];               // interior / on-to-end
  if( ( i + 1 < time_horizon ) && ( ! U[ i + 1 ] ) &&
      ( bound_down[ i + 1 ] < cap ) )
   cap = bound_down[ i + 1 ];                        // shut-down (off at i+1),
                                                     // also after a start-up
  double H = std::min( P[ i ] - min_power[ i ] , cap - P[ i ] );
  if( i ? bool( U[ i - 1 ] ) : ( init_up_down_time > 0 ) ) {
   // interior transition, or the move from InitialPower at 0
   const double d = P[ i ] - ( i ? P[ i - 1 ] : initial_power );
   H = std::min( H , std::min( delta_ramp_up[ i ] - d ,
                               delta_ramp_down[ i ] + d ) );
   }
  return( H );
  };

 for( Index i = 0 ; i < time_horizon ; ++i )
  reserve_alloc_band( i , p[ i ] , res_band( i ) , pr[ i ] , sr[ i ] );

 // reactive power variables (AC instances): q[t] is a box-bounded
 // variable in [ Qmin(t) , Qmax(t) ] that is separable from the DP.
 // Under a dualizing Solver it carries the linear cost
 // reactive_linear_term[t]: the optimal q*[t] is the box endpoint
 // minimising c*q (lower bound if c>0, upper if c<0; any feasible value,
 // here 0 clamped to the box, if c==0). This matches the contribution
 // run_DP() adds to the value. See ReactivePower_Bound_Const. The box is
 // state-dependent: [Qmin_off,Qmax_off] when off, widened by the
 // commitment coefficients [Qmin_on,Qmax_on] when on (U[i]), the same
 // box the per-period contribution in run_DP() prices. Off/not built
 // collapses to the off box (q forced to 0 when not built).
 for( Index i = 0 ; i < time_horizon ; ++i ) {
   double qi = 0;  // not built: q forced to 0 with all operational variables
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

 }  // end( ThermalUnitExtDPSolver::recover_schedule )

/*--------------------------------------------------------------------------*/

void ThermalUnitExtDPSolver::get_var_solution( Configuration * solc )
{
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error(
   "ThermalUnitExtDPSolver::get_var_solution: unable to lock the Block." ) );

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

 // formulation-specific bookkeeping is delegated to the Block
 b->set_solution();

 if( ! owned )
  f_Block->unlock( f_id );

 }  // end( ThermalUnitExtDPSolver::get_var_solution )

/*--------------------------------------------------------------------------*/

Solution * ThermalUnitExtDPSolver::get_Solution( Configuration * solc )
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

 }  // end( ThermalUnitExtDPSolver::get_Solution )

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

void ThermalUnitExtDPSolver::load_fixings( void )
{
 f_has_fixings = f_must_build = f_no_build = false;

 // locking the Block
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) )
  throw( std::runtime_error(
   "ThermalUnitExtDPSolver::load_fixings: unable to lock the Block." ) );

 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 // commitment fixings, translated into the "first instant >= t fixed
 // OFF / ON" tables that run_DP() uses to kill the incompatible states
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
     std::string( "ThermalUnitExtDPSolver: fixed " ) + name +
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
  throw( std::logic_error( std::string(
   "ThermalUnitExtDPSolver::load_fixings: fixed Variable of the group " ) +
			   ext + " not supported" ) );
  }

 // unlock the Block
 if( ! owned )
  f_Block->read_unlock();

 force_on_fixed_to_maximum();

 }  // end( ThermalUnitExtDPSolver::load_fixings )

/*--------------------------------------------------------------------------*/

// Drain the Modification queue produced by the Block since the last call
// to compute(). Each Modification is dispatched through
// guts_of_process_modifications(), which either patches the cached state
// locally (returning false) or signals that the cached state is beyond
// repair and must be rebuilt from scratch (returning true, triggering a
// full load_parameters()). The queue is processed under f_mod_lock so
// that the list stays consistent if the Block concurrently posts more
// Modifications.

void ThermalUnitExtDPSolver::process_modifications( void )
{
 bool reload = false;

 while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
  ;

 for( auto mod : v_mod )
  if( guts_of_process_modifications( mod.get() ) ) {
   reload = true;
   break;        // a full reload moots any subsequent Modification
   }

 v_mod.clear();

 f_mod_lock.clear( std::memory_order_release );

 if( reload )
  load_parameters();

 }  // end( ThermalUnitExtDPSolver::process_modifications )

/*--------------------------------------------------------------------------*/

// Dispatch a single Modification. Returns true iff the caller must
// discard its cached state and re-run load_parameters(); returns false
// when the Modification either has been absorbed in-place (input vector
// refreshed, stage reset) or is unrelated to our DP.
//
// The recognised Modification flavours are:
//
//  - NBModification      : the Block has been fully rebuilt; everything
//                          we had is stale;
//  - GroupModification   : bundle of sub-Modifications; recurse, collect
//                          the worst outcome (reload wins);
//  - ThermalUnitBlockMod : fine-grained, per-field notifications. Most
//                          of them simply re-read the affected field
//                          and reset the stage. eSetAv (availability
//                          profile) is currently not handled locally,
//                          so we fall back to a full reload.
//
// Any other Modification is ignored (returns false): ThermalUnitBlock
// installs handle_objective_change(), which translates abstract-level
// changes to the Objective function (C05FunctionModLin*,
// DQuadFunctionMod*) into physical ThermalUnitBlockMod events that will
// reach us through the queue on the next call.

bool ThermalUnitExtDPSolver::guts_of_process_modifications( const p_Mod mod )
{
 if( memo_cast< NBModification * >( mod ) )
  return( true );

 if( const auto gm = memo_cast< GroupModification * >( mod ) ) {
  bool reload = false;
  for( const auto & submod : gm->sub_Modifications() )
   if( guts_of_process_modifications( submod.get() ) )
    reload = true;
  return( reload );
  }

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
    f_prev_ok = false;
    return( false );

   case( ThermalUnitBlockMod::eSetInitUD ):
    init_up_down_time = b->get_init_up_down_time();
    min_up_time = b->get_min_up_time();
    min_down_time = b->get_min_down_time();
    if( init_up_down_time > 0 )
     if( min_up_time > Index( init_up_down_time ) )
      t_init = std::min( time_horizon ,
                         min_up_time - Index( init_up_down_time ) );
     else
      t_init = 0;
    else
     if( Index( - init_up_down_time ) < min_down_time )
      t_init = std::min( time_horizon ,
                         min_down_time - Index( - init_up_down_time ) );
     else
      t_init = 0;
    stage = start;
    f_prev_ok = false;
    return( false );

   case( ThermalUnitBlockMod::eSetAv ):
    return( true );

   case( ThermalUnitBlockMod::eSetSUC ):
    startup_costs = b->get_start_up_cost();
    stage = start;
    return( false );

   case( ThermalUnitBlockMod::eSetSDC ):
    shutdown_costs = b->get_shut_down_cost();
    stage = start;
    return( false );

   case( ThermalUnitBlockMod::eSetLinT ):
    retrieve_term( linear_term , b->get_linear_term() );
    stage = start;
    return( false );

   case( ThermalUnitBlockMod::eSetQuadT ):
    retrieve_term( quad_term , b->get_quad_term() );
    stage = start;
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
    stage = start;
    return( false );

   case( ThermalUnitBlockMod::eSetSecSpResCost ):
    // a unit without the reserve has neither its rows nor its cost, as
    // when the data are loaded [see load_common_parameters()]
    if( b->has_secondary_reserve() )
     secondary_reserve_cost = b->get_secondary_spinning_reserve_cost();
    stage = start;
    return( false );

   case( ThermalUnitBlockMod::eSetReactiveLinT ):
    // a unit without reactive power (no box, see load_parameters()) keeps
    // the term empty
    if( ! reactive_min.empty() )
     retrieve_term( reactive_linear_term , b->get_reactive_linear_term() );
    stage = start;
    return( false );

   case( ThermalUnitBlockMod::eSetInvCost ): {
    // the cost of the design (investment) variable has (possibly) changed,
    // e.g. because a dualizing Solver pushed a multiplier into its Objective
    // coefficient. Refresh our copy from get_design_cost(); only
    // invalidate the cached state when the value actually changed, since
    // this is issued whenever the Objective is touched (the design index
    // is always in range).
    auto nc = b->get_design_cost();
    if( nc != design_cost ) {
     design_cost = nc;
     stage = start;
     }
    return( false );
    }

   case( ThermalUnitBlockMod::eFixVars ):
    // the fixed status of some Variable changed: the DP has to be re-run
    // from scratch, as run_DP() re-reads the fixings (via load_fixings())
    // and kills the incompatible states
    stage = start;
    f_prev_ok = false;
    return( false );
   }
  return( true );
  }

 return( false );

 }  // end( ThermalUnitExtDPSolver::guts_of_process_modifications )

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
/*------------------------- THE LABELS OF THE STATES -----------------------*/
/*--------------------------------------------------------------------------*/


/*--------------------------------------------------------------------------*/

// The intervals of [ a , b ] (within the domains of both) where G <= F, up to
// a tolerance, in increasing order and merged when contiguous. On each
// segment on which both are a single quadratic piece the difference is a
// quadratic, whose sign changes at most at its two roots.

void ThermalUnitExtDPSolver::not_larger( const PQFun & F , const PQFun & G ,
                                        double a , double b ,
                                        std::vector< std::pair< double ,
                                                     double > > & out )
{
 out.clear();
 auto add = [ & ]( double l , double r ) {
  if( r - l <= 1e-12 )
   return;
  if( ( ! out.empty() ) && ( l <= out.back().second + 1e-12 ) )
   out.back().second = std::max( out.back().second , r );
  else
   out.emplace_back( l , r );
  };
 std::size_t i = 0 , j = 0;
 while( ( i < F.size() ) && ( F[ i ].right <= a + 1e-12 ) ) ++i;
 while( ( j < G.size() ) && ( G[ j ].right <= a + 1e-12 ) ) ++j;
 double p = a;
 while( ( p < b - 1e-12 ) && ( i < F.size() ) && ( j < G.size() ) ) {
  const double q = std::min( { F[ i ].right , G[ j ].right , b } );
  // D = F - G on [ p , q ]: G <= F where D >= - tol
  const double da = F[ i ].alfa - G[ j ].alfa;
  const double db = F[ i ].beta - G[ j ].beta;
  const double dc = F[ i ].gamma - G[ j ].gamma;
  auto D = [ & ]( double x ) { return( ( da * x + db ) * x + dc ); };
  // a tolerance much below the gap of any reference: F carries the cost of
  // the whole prefix, and what a state loses where it is trimmed adds up
  // along the horizon
  const double tol = 1e-12 * std::max( 1.0 , std::abs( eval_piece( F[ i ] ,
                                                                    p ) ) );
  // the candidate sign changes: the roots of D inside ( p , q )
  double cut[ 4 ] = { p , 0 , 0 , q };
  int nc = 1;
  if( std::abs( da ) > 1e-14 ) {
   const double disc = db * db - 4 * da * dc;
   if( disc > 0 ) {
    const double sq = std::sqrt( disc );
    double r1 = ( - db - sq ) / ( 2 * da ) , r2 = ( - db + sq ) / ( 2 * da );
    if( r1 > r2 ) std::swap( r1 , r2 );
    if( ( r1 > p ) && ( r1 < q ) ) cut[ nc++ ] = r1;
    if( ( r2 > p ) && ( r2 < q ) ) cut[ nc++ ] = r2;
    }
   }
  else
   if( std::abs( db ) > 1e-14 ) {
    const double r = - dc / db;
    if( ( r > p ) && ( r < q ) ) cut[ nc++ ] = r;
    }
  cut[ nc ] = q;
  // D has one sign between consecutive cuts, but it may be close to 0 only
  // at one point of a segment (e.g., at the vertex of a parabola that stays
  // below 0): the segment is not larger where the minimum of D over it, at
  // its ends or at the vertex inside it, is
  const double xv = ( da > 1e-14 ) ? - db / ( 2 * da ) : p;
  for( int k = 0 ; k < nc ; ++k ) {
   double m = std::min( D( cut[ k ] ) , D( cut[ k + 1 ] ) );
   if( ( da > 1e-14 ) && ( xv > cut[ k ] ) && ( xv < cut[ k + 1 ] ) )
    m = std::min( m , D( xv ) );
   if( m >= - tol )
    add( cut[ k ] , cut[ k + 1 ] );
   }
  p = q;
  if( F[ i ].right <= p + 1e-12 ) ++i;
  if( G[ j ].right <= p + 1e-12 ) ++j;
  }
 }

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
 double mag = 0;   // the sum of the absolute values of all the terms
 for( Index s = 0 ; s < n ; ++s ) {
  if( f_has_fixings && ( nxt_off[ s ] == s ) )
   continue;
  PQFun G{ { quad_term[ s ] , linear_term[ s ] , const_term[ s ] + qd[ s ] ,
             min_power[ s ] , max_power[ s ] } };
  add_pwq( G , disc[ s ] );
  const double m = min_over( G , min_power[ s ] , max_power[ s ] ).first;
  if( m < TUEDPINF )
   on[ s ] = m + std::min( 0.0 , min_move_cost( s ) );
  }
 f_ctg_ps.assign( n + 1 , 0.0 );
 f_ctg_blk.assign( n + 1 , n );
 for( Index s = 0 ; s < n ; ++s ) {
  const bool can = on[ s ] < TUEDPINF;
  f_ctg_ps[ s + 1 ] = f_ctg_ps[ s ] + ( can ? on[ s ] : 0.0 );
  mag += ( can ? std::abs( on[ s ] ) : 0.0 ) +
         ( startup_costs.empty() ? 0.0 : std::abs( startup_costs[ s ] ) ) +
         ( shutdown_costs.empty() ? 0.0 : std::abs( shutdown_costs[ s ] ) );
  }
 for( Index s = n ; s-- > 0 ; )
  f_ctg_blk[ s ] = ( on[ s ] < TUEDPINF ) ? f_ctg_blk[ s + 1 ] : s;

 // each value is a sum of at most 2 n + 2 terms out of those counted in mag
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
 // fly in compute_v_shutdown, where the actual shut-down cap is known.
 std::vector< PQFun > eff_disc( n ) , eff_disc_su( n );
 for( Index t = 0 ; t < n ; ++t ) {
  eff_disc   [ t ] = build_reserve_discount( t , max_power[ t ] );
  eff_disc_su[ t ] = build_reserve_discount( t , bound_on  [ t ] );
  }

 // at instant 0 of a unit on before the horizon the reserve is also bounded
 // by the ramps of the move from InitialPower, as the deliverability rows
 // of ThermalUnitBlock at 0 say: its discount replaces eff_disc[ 0 ] for
 // the on-run that continues from before the horizon
 const PQFun disc0 = ( ( n > 0 ) && ( init_up_down_time > 0 ) &&
                       ( ! eff_disc[ 0 ].empty() ) ) ?
                     initial_reserve_discount( max_power[ 0 ] ) : PQFun();

 // the reactive on-increment, a constant folded into const_term at each
 // on-period site below
 fill_reactive_delta();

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
   w_ready = true;
   }
  const bool wb = ( ! f_wctg.empty() ) && ( t + 1 < n );
  const double wlev = ulev + f_wctg_eps;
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
 // overlap: what remains of its domain is one or two intervals, i.e., one
 // or two states, each with the restriction of the (convex) function of i.
 // This keeps the states few when the domains are narrow and shifted with
 // respect to each other, as with moves at the full ramp and a stable output
 // that does not change.
 const bool trim = trim_domination();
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
  std::vector< char > keep( v_F.size() , 1 );
  // the states by label: the distinct labels of the list get the indices
  // 0 , ... , K - 1, m_members[ k ] has the states with label k in
  // increasing order, and whether a label dominates another one is asked
  // once [see m_ldom]. A state i is only compared with
  // the states j whose label dominates its own and whose domain meets its
  // own, in increasing order of j: the other ones change nothing, hence the
  // outcome is that of the comparison with all of them
  m_labs.clear();
  for( const auto & lk : v_link )
   m_labs.push_back( lk.lab );
  std::sort( m_labs.begin() , m_labs.end() );
  m_labs.erase( std::unique( m_labs.begin() , m_labs.end() ) , m_labs.end() );
  const std::size_t K = m_labs.size();
  const auto lab_id = [ & ]( Index lab ) {
   return( std::size_t( std::lower_bound( m_labs.begin() , m_labs.end() ,
                                          lab ) - m_labs.begin() ) );
   };
  // the answers are cached for the whole run, by the codes of the labels,
  // if there are not too many labels, and otherwise for the instant, by
  // their indices (if there are not too many of them either)
  const bool glob = ! m_ldom_g.empty();
  const bool cache = glob || ( K <= 2048 );
  if( ! glob )
   m_ldom.assign( cache ? K * K : 0 , -1 );
  if( m_members.size() < K )
   m_members.resize( K );
  for( std::size_t k = 0 ; k < K ; ++k )
   m_members[ k ].clear();
  m_lid.resize( v_F.size() );
  for( std::size_t i = 0 ; i < v_F.size() ; ++i ) {
   m_lid[ i ] = lab_id( v_link[ i ].lab );
   m_members[ m_lid[ i ] ].push_back( i );
   }
  const auto ldom = [ & ]( std::size_t kj , std::size_t ki ) {
   if( ! cache )
    return( label_dominates( m_labs[ kj ] , m_labs[ ki ] ) );
   signed char & d = glob ? m_ldom_g[ std::size_t( m_labs[ kj ] ) * NL +
                                      m_labs[ ki ] ]
                          : m_ldom[ kj * K + ki ];
   if( d < 0 )
    d = label_dominates( m_labs[ kj ] , m_labs[ ki ] ) ? 1 : 0;
   return( d > 0 );
   };
  for( std::size_t i = 0 ; i < v_F.size() ; ++i ) {
   if( ! keep[ i ] ) continue;
   // a domain narrower than the parts that the trimming below drops is a
   // point, at which the values of the states are totally ordered: the
   // test of is_dominated_by() piece by piece would see the rounding of
   // the pieces of two equal functions (which shift by the ramps and are
   // clamped to the bounds, and hence land as slivers of different bits at
   // the same bound), find each one smaller somewhere and keep them all
   const bool point = ( v_F[ i ].back().right - v_F[ i ].front().left
                        <= 1e-9 );
   const double xi = 0.5 * ( v_F[ i ].front().left + v_F[ i ].back().right );
   const double fi = point ? eval( v_F[ i ] , xi ) : 0.0;
   // the candidates: the states there are now whose label dominates that
   // of i and whose domain meets that of i (which can only shrink in the
   // loop), then those that the trimming of i adds at the end of the list
   const double ci = v_F[ i ].front().left , di = v_F[ i ].back().right;
   m_cand.clear();
   for( std::size_t k = 0 ; k < K ; ++k ) {
    if( ! ldom( k , m_lid[ i ] ) )
     continue;
    for( const auto j : m_members[ k ] )
     if( keep[ j ] && ( j != i ) &&
         ( v_F[ j ].back().right >= ci - 1e-9 ) &&
         ( v_F[ j ].front().left <= di + 1e-9 ) )
      m_cand.push_back( j );
    }
   std::sort( m_cand.begin() , m_cand.end() );
   const std::size_t n_old = v_F.size();
   for( std::size_t c = 0 ; ; ++c ) {
    std::size_t j;
    if( c < m_cand.size() )
     j = m_cand[ c ];
    else {
     j = n_old + ( c - m_cand.size() );
     if( j >= v_F.size() )
      break;
     if( ! ldom( m_lid[ j ] , m_lid[ i ] ) )
      continue;
     }
    if( j == i ) continue;
    if( ! keep[ j ] ) continue;
    // j can do what i can if it reaches the minimum up time no later, the
    // run-length only gating the shut-down
    if( ( v_tau[ j ] < v_tau[ i ] ) && ( v_tau[ j ] < mut ) )
     continue;
    ++f_stats.pairs;
    double domeps = 0.0;
#if TUEDPS_PROFILE
    if( TUEDPS_ENV( "TUEDPS_DOMEPS" ) )
     domeps = std::atof( TUEDPS_ENV( "TUEDPS_DOMEPS" ) );
#endif
    if( is_dominated_by( v_F[ i ] , v_F[ j ] , domeps ) ||
        ( point && ( eval( v_F[ j ] , xi ) <= fi ) ) ) {
     keep[ i ] = 0;
     ++f_stats.dominated;
     break;
     }
    if( point )
     continue;
    if( ! trim )
     continue;
    // the part of the domain of i where j is not larger
    const double li = v_F[ i ].front().left , ri = v_F[ i ].back().right;
    const double oa = std::max( li , v_F[ j ].front().left );
    const double ob = std::min( ri , v_F[ j ].back().right );
    if( ob - oa <= 1e-9 )
     continue;
    not_larger( v_F[ i ] , v_F[ j ] , oa , ob , m_cover );
    if( m_cover.empty() )
     continue;
    // what remains of [ li , ri ]: its first part stays in i, the others
    // become new states at the end of the list (they will be checked too)
    // a part narrower than 1e-9 is dropped only where j is defined (and not
    // larger than i up to that sliver): beyond the domain of j it may be
    // the only output from which a move lands on a bound exactly, and it is
    // kept down to 1e-12, the precision of the moves
    const auto narrow = [ & ]( double l , double r ) {
     return( ( ( r <= oa + 1e-12 ) || ( l >= ob - 1e-12 ) ) ? 1e-12 : 1e-9 );
     };
    m_rest.clear();
    double from = li;
    for( const auto & iv : m_cover ) {
     if( iv.first > from + narrow( from , iv.first ) )
      m_rest.emplace_back( from , iv.first );
     from = std::max( from , iv.second );
     }
    if( ri > from + narrow( from , ri ) )
     m_rest.emplace_back( from , ri );
    if( m_rest.empty() ) {       // dominated on the whole domain
     keep[ i ] = 0;
     ++f_stats.dominated;
     break;
     }
    ++f_stats.trimmed;
    for( std::size_t k = 1 ; k < m_rest.size() ; ++k ) {
     PQFun Fr = v_F[ i ];
     clamp_domain( Fr , m_rest[ k ].first , m_rest[ k ].second );
     if( Fr.empty() )
      continue;
     const auto vp = min_over( Fr , m_rest[ k ].first , m_rest[ k ].second );
     v_F.push_back( std::move( Fr ) );
     v_tau.push_back( v_tau[ i ] );
     v_on.push_back( { vp.first , vp.second } );
     v_link.push_back( v_link[ i ] );
     keep.push_back( 1 );
     m_lid.push_back( m_lid[ i ] );
     m_members[ m_lid[ i ] ].push_back( v_F.size() - 1 );
     ++f_stats.split;
     }
    clamp_domain( v_F[ i ] , m_rest[ 0 ].first , m_rest[ 0 ].second );
    if( v_F[ i ].empty() ) {
     keep[ i ] = 0;
     break;
     }
    const auto vp = min_over( v_F[ i ] , m_rest[ 0 ].first ,
                              m_rest[ 0 ].second );
    v_on[ i ] = { vp.first , vp.second };
    }
   }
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
 auto compute_v_shutdown = [ & ]( Index t , double sd_hi ) {
  const double Plo = min_power[ t ];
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
  const bool cap_bites = ( ! eff_disc[ t ].empty() ) &&
                         ( sd_hi < max_power[ t ] - 1e-12 );
  // a run of one period (tau == 1) opens and closes at t: its band, priced
  // under bound_on[t], is also capped by sd_hi, which the scalar
  // delta1 = g_sd - g_su fixes exactly (no transition, hence no corr)
  PQFun delta1;
  const bool use_delta1 = ( ! eff_disc[ t ].empty() ) &&
                          ( sd_hi < bound_on[ t ] - 1e-12 );
  if( use_delta1 ) {
   delta1 = build_reserve_discount( t , sd_hi );
   PQFun neg = eff_disc_su[ t ];
   for( auto & pc : neg ) { pc.beta = -pc.beta; pc.gamma = -pc.gamma; }
   add_pwq( delta1 , neg );
   }
  // the readout of G + d over [Plo, sd_hi], d being defined only there: G is
  // first cut to [Plo, sd_hi] (a single point if that is all there is), or
  // a piece of G starting at sd_hi, which d leaves untouched, would reach
  // the readout with the value of the uncapped band
  const auto read_capped = [ & ]( const PQFun & G , const PQFun & d ) {
   PQFun F;
   for( const auto & pc : G ) {
    const double l = std::max( pc.left , Plo );
    const double r = std::min( pc.right , sd_hi );
    if( ( l < r - 1e-15 ) || ( F.empty() && ( l <= r + 1e-12 ) ) )
     F.push_back( { pc.alfa , pc.beta , pc.gamma , l , std::max( l , r ) } );
    }
   add_pwq( F , d );
   return( min_over( F , Plo , sd_hi ) );
   };
  const auto read_tau1 = [ & ]( std::size_t i ) {
   if( ! use_delta1 )
    return( min_over( f_F[ t ][ i ] , Plo , sd_hi ) );
   return( read_capped( f_F[ t ][ i ] , delta1 ) );
   };
#if TUEDPS_PROFILE
  // diagnostic: skip the shut-down re-run
  if( TUEDPS_ENV( "TUEDPS_NOSDFIX" ) ) {
   for( std::size_t i = 0 ; i < f_F[ t ].size() ; ++i ) {
    if( f_tau[ t ][ i ] < mut ) continue;
    auto [ v , p ] = min_over( f_F[ t ][ i ] , Plo , sd_hi );
    upd( shut_label( t , f_link[ t ][ i ].lab ) , v , f_tau[ t ][ i ] , p ,
         f_link[ t ][ i ] ); }
   return;
   }
#endif
  const bool correct = cap_bites && ( t >= 1 );
  if( ! correct ) {                      // plain readout (+ g0 delta at t==0)
   // at t==0 there is no transition within the horizon, hence no corr: the
   // reserve cap bites only the per-period term, which the function
   // delta = g_sd - g_int fixes exactly, both terms being those of the move
   // from InitialPower [see initial_reserve_discount()] for the on-run that
   // continues from before the horizon (the only one, a start-up at 0
   // being a run with tau == 1, read by read_tau1())
   PQFun delta; const bool use_delta = cap_bites && ( t == 0 );
   if( use_delta ) {
    delta = ( init_up_down_time > 0 ) ? initial_reserve_discount( sd_hi )
                                      : build_reserve_discount( t , sd_hi );
    PQFun neg = ( init_up_down_time > 0 ) ? disc0 : eff_disc[ t ];
    for( auto & pc : neg ) { pc.beta = -pc.beta; pc.gamma = -pc.gamma; }
    add_pwq( delta , neg );               // delta = g_sd - g_int
    }
   for( std::size_t i = 0 ; i < f_F[ t ].size() ; ++i ) {
    if( f_tau[ t ][ i ] < mut ) continue;
    std::pair< double , double > vp;
    if( f_tau[ t ][ i ] == 1 )            // tau == 1 carries g_su
     vp = read_tau1( i );
    else if( use_delta )
     vp = read_capped( f_F[ t ][ i ] , delta );
    else vp = min_over( f_F[ t ][ i ] , Plo , sd_hi );
    upd( shut_label( t , f_link[ t ][ i ].lab ) , vp.first ,
         f_tau[ t ][ i ] , vp.second , f_link[ t ][ i ] );
    }
   }
  else {                               // re-run the closing transition capped
   PQFun Fsd;   // g0 under sd_hi is folded into corr (acap=sd_hi)
   // the band min( p - Plo , cap - p ) is p - Plo for both caps where
   // p <= mid, hence there the closing transition equals the interior one,
   // i.e., the successor of the move in f_F[ t ] (if the bounds have kept
   // it); if the minimum of the latter over [ Plo , min( sd_hi , mid ) ] is
   // before the right end, it is a local, hence global, minimum of the
   // closing transition, which is convex, and this need not be re-run. The
   // successors of each state of f_F[ t - 1 ] are contiguous in f_F[ t ],
   // after the runs of one instant, in the order of the states
   const double mid = 0.5 * ( Plo + sd_hi );
   const double rr = std::min( sd_hi , mid );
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
     // the successor is known by its label, tag and window, if no other
     // move out of the state has the same ones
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
     if( ( h < je ) && ( nh == 1 ) && ( rr >= Plo - 1e-12 ) ) {
      const auto vp = min_over( Ft[ h ] , Plo , std::max( rr , Plo ) );
      if( ( vp.first < TUEDPINF ) &&
          ( ( sd_hi <= mid ) || ( vp.second < rr - 1e-9 ) ) ) {
       upd( shut_label( t , mv.lab ) , vp.first , tau , vp.second , lk );
       continue;
       }
      }
     // acap = sd_hi (shut-down band)
     if( ! move_step( f_F[ t - 1 ][ i ] , t , mv , Plo , sd_hi , sd_hi ,
                      Fsd ) )
      continue;
     auto [ v , p ] = min_over( Fsd , Plo , sd_hi );
     upd( shut_label( t , mv.lab ) , v , tau , p , lk );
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
     PQFun F;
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
    PQFun F;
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
  compute_v_shutdown( 0 , bound_down[ 1 ] );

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
   compute_v_shutdown( t , bound_down[ t + 1 ] );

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
