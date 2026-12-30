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

/* The default TUDPS_PAR_MIN_N is defined in the header. Below the time
 * horizon f_par_min_n (the run-time intParMinN parameter,
 * defaulting to TUDPS_PAR_MIN_N) compute_EDPs() stays serial, since the
 * thread-dispatch overhead is not amortised on short horizons. */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "ThermalUnitDPSolver.h"


#include "ThermalUnitBlock.h"

#include <algorithm>

#include <chrono>

#include <cmath>

#include <cstdint>

#include <limits>

#include <mutex>

#include <optional>

#include <ostream>


 #include <atomic>
 #include <thread>
 #include "ADS/parallel/ThreadPool.h"

#include "PBeFS/astar/AStarScheme.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

namespace pbefs = PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register ThermalUnitDPSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( ThermalUnitDPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------------- Solver INTERFACE -----------------------------*/
/*--------------------------------------------------------------------------*/

// the pool of threads of the solver, the caller included
struct ThermalUnitDPSolver::Pool : ADS::ThreadPool {
 using ADS::ThreadPool::ThreadPool;
 };

/*--------------------------------------------------------------------------*/
/*----------------------- THE BEST-FIRST SEARCHES --------------------------*/
/*--------------------------------------------------------------------------*/
// the graph as a domain of the searches of intBoundPrune = 2: a state is
// the index of a node in the topological order (s is 0, d the last one),
// its heuristic is h( v ) of the class comment, its successors are the
// heads of its arcs that have arcs themselves (or are d) and a finite h,
// and its expansion first solves its economic dispatches, if it is an on
// node, stopped by the budget L - Lambda( v ) that the search gives [see
// EDSolver::set_bound()], on the solver of the worker that expands it;
// those of a node already solved with a budget not smaller are still
// valid, as the arcs it has stopped cost more. The order of a state is its
// index, so that of two paths of the same cost into a node the one from
// the node that comes first in the topological order is kept, as in
// min_path(); the candidate dominators of an on node of a unit with labels
// are the on nodes of its instant whose label and range dominate its own
// [see dominated()], and the instant is a rank that grows along every arc
// but those out of s, which no node dominates. The costs of the domain are
// those of the graph plus M times the instants that each arc covers, and
// its heuristic is h( v ) + M ( T - t( v ) ), t( v ) being the instant of
// v (0 for s, T for d): every path from s to d covers the T instants once,
// hence its cost grows by M T, and h stays consistent, while M >= 0, the
// least that makes every finite h( v ) + M ( T - t( v ) ) nonnegative, gives
// the searches the nonnegative heuristic they require even if the costs of
// the graph are negative; the budget L - Lambda( v ) of an expansion is
// that of the graph plus M ( T - t( v ) )

struct ThermalUnitDPSolver::SearchDomain {

 using state_type = Index;
 using cost_type = double;

 ThermalUnitDPSolver * f_s = nullptr;  // the Solver
 bool f_par = false;                   // whether the workers are many
 std::vector< double > * f_cost = nullptr;    // the scratch of the
 const std::vector< double > * f_budget = nullptr;  // sequential search
                                       // and the budgets [see Search]
 std::vector< unsigned long > * f_made = nullptr;  // the arcs made by each
                                                   // worker
 double f_m = 0;                       // M, the cost of an instant
 std::vector< double > * f_lab = nullptr;  // the labels of intSweepDom

 [[nodiscard]] Index initial_state( void ) const { return( 0 ); }

 [[nodiscard]] bool is_goal( Index k ) const {
  return( std::size_t( k ) + 1 == f_s->v_topo.size() );
  }

 [[nodiscard]] double heuristic( Index k ) const {
  const node & n = *f_s->v_topo[ k ];
  if( &n == &f_s->f_end )
   return( 0 );
  const double h = k ? ( n.on ? f_s->f_hon[ n.id ] : f_s->f_hoff[ n.id ] )
                     : f_s->f_hs;
  if( ! ( h < TUDPINF ) )
   return( h );
  // not below 0 by the rounding of M ( T - t( v ) )
  return( std::max( h + f_m * double( f_s->time_horizon - n.h ) , 0.0 ) );
  }

 [[nodiscard]] std::uint64_t hash( Index k ) const {
  std::uint64_t z = std::uint64_t( k ) + 0x9e3779b97f4a7c15ULL;
  z = ( z ^ ( z >> 30 ) ) * 0xbf58476d1ce4e5b9ULL;
  z = ( z ^ ( z >> 27 ) ) * 0x94d049bb133111ebULL;
  return( z ^ ( z >> 31 ) );
  }

 [[nodiscard]] Index order( Index k ) const { return( k ); }

 void dominators( Index k , std::vector< Index > & out ) const {
  const node & nd = *f_s->v_topo[ k ];
  if( ( ! f_s->f_labelled ) || ( ! nd.on ) || ( &nd == &f_s->f_start ) )
   return;
  for( auto q : f_s->v_on_at[ nd.h ] ) {
   const node & w = f_s->v_on_nodes[ q ];
   if( ( &w == &nd ) || ( ! w.fs ) || ( w.lo > nd.lo ) ||
       ( w.hi < nd.hi ) || ( ! f_s->label_dominates( w.elab , nd.elab ) ) )
    continue;
   if( ( w.lo == nd.lo ) && ( w.hi == nd.hi ) &&
       f_s->label_dominates( nd.elab , w.elab ) && ( nd.id < w.id ) )
    continue;  // the two dominate each other, and nd comes first
   out.push_back( w.topo );
   }
  }

 // the successors of k by the arcs of its last expansion, those of a node
 // of a unit with labels being made out of the costs of its sweep in ed
 // and cost [see on_succ()]
 template< class F >
 void successors( Index k , const EDSolver & ed ,
                  const std::vector< double > & cost , F && f ,
                  unsigned long & made ) const {
  node & nd = *f_s->v_topo[ k ];
  auto put = [ & ]( const node & w , double c1 , double c2 ) {
   ++made;
   const double c = c1 + c2;
   if( ( ! ( c < TUDPINF ) ) || ( ( &w != &f_s->f_end ) && ( ! w.fs ) ) )
    return;
   const double hw = heuristic( w.topo );
   if( ! ( hw < TUDPINF ) )
    return;
   // the least cost of the paths into w generated so far, on the costs of
   // the graph [see intSweepDom]
   if( f_lab && ( ( *f_lab )[ k ] < TUDPINF ) ) {
    double & lw = ( *f_lab )[ w.topo ];
    lw = std::min( lw , ( *f_lab )[ k ] + c );
    }
   f( w.topo , c + f_m * ( double( w.h ) - double( nd.h ) ) , hw );
   };
  if( ! f_s->f_labelled )
   for( const auto & a : nd.v_arcs )
    put( *a.tail , a.cost1 , a.cost2 );
  else
   if( nd.on )
    f_s->on_succ( nd , ed , cost , put );
   else
    f_s->off_heads( nd , [ & ]( const node & w , double c1 ) {
     put( w , c1 , 0.0 ); } );
  }

 // the successors of k as of its last expansion: those of an on node of a
 // unit with labels by its sweep again, with the budget of that expansion,
 // on the solver of the sequential search
 template< class F >
 void for_each_successor( Index k , double , F && f ) const {
  node & nd = *f_s->v_topo[ k ];
  if( f_s->f_labelled && nd.on )
   f_s->sweep_node( *f_s->f_ed , nd , ( *f_budget )[ k ] , *f_cost , false );
  unsigned long made = 0;
  successors( k , *f_s->f_ed , *f_cost , std::forward< F >( f ) , made );
  }

 // the expansion of k by the worker w with the budget b; the searches
 // of strAStarScheme never expand a state in two workers at once, hence
 // the arcs and the budget of k are written by one worker at a time, and
 // the costs of the sweep of an on node of a unit with labels stay in the
 // solver and the scratch of w until its successors are given
 template< class F >
 void for_each_successor( Index k , pbefs::WorkerIndex w ,
                          pbefs::SuccessorBudget< double > b ,
                          F && f ) const {
  const double m = f_m * double( f_s->time_horizon -
                                 f_s->v_topo[ k ]->h );
  f_s->expand_node( k , w.value , b.value - m , f_par );
  const EDSolver & ed = f_par ? *f_s->f_wed[ w.value ] : *f_s->f_ed;
  const auto & cost = f_par ? f_s->f_tcost[ w.value ] : *f_cost;
  unsigned long made = 0;
  successors( k , ed , cost , std::forward< F >( f ) , made );
  ( *f_made )[ w.value ] += made;
  }

 };  // end( struct( ThermalUnitDPSolver::SearchDomain ) )

/*--------------------------------------------------------------------------*/
// the search of strAStarScheme over the SearchDomain, with the structures
// that it keeps from one solve to the next, made again only when the
// scheme, its threads or its executor change (the options of another unit
// are given to it as they are), and the counters of the expansions of each
// worker

struct ThermalUnitDPSolver::Search {

 /// the nodes that the batch A* takes at each step
 static constexpr std::size_t batch_size = 8;

 using Run = pbefs::AStarSchemeSearch< SearchDomain >;

 /// what a worker did: its on and off expansions and the instants of the
 /// economic dispatches it solved, on a cache line of its own
 struct alignas( 64 ) Count {
  unsigned long on = 0 , off = 0 , steps = 0;
  };

 SearchDomain dom;
 std::optional< Run > run;         // the search
 pbefs::AStarScheme scheme{};      // its scheme
 double gap = -1;                  // its tie_gap_abs
 double ub = Inf< double >();      // its upper_bound
 unsigned threads = 0;             // its threads
 const void * ex = nullptr;        // its executor
 std::vector< double > budget;     // the budget of each node, if solved
 std::vector< double > cost;       // the scratch of the serial one
 /// the labels of the nodes on the costs of the graph, and those of their
 /// last sweeps, with the domination of intSweepDom [see SearchDomain]
 std::vector< double > lab , lamd;
 std::vector< Count > count;       // those of each worker
 std::vector< unsigned long > made;  // the arcs made by each worker

 };  // end( struct( ThermalUnitDPSolver::Search ) )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::expand_node( Index k , std::size_t w , double b ,
				       bool par )
{
 node & nd = *v_topo[ k ];
 if( w >= f_search->count.size() )
  throw( std::logic_error( "ThermalUnitDPSolver::expand_node: worker " +
			   std::to_string( w ) + " beyond the workers" ) );
 auto & c = f_search->count[ w ];
 if( ! nd.on ) {
  ++c.off;
  return;
  }
 ++c.on;
 double & bk = f_search->budget[ k ];
 EDSolver & ed = par ? *f_wed[ w ] : *f_ed;
 auto & cost = par ? f_tcost[ w ] : f_search->cost;
 if( bk >= b ) {
  // the arcs of the last expansion: those of a unit with labels, which are
  // not stored, by the same sweep again
  if( f_labelled )
   sweep_node( ed , nd , bk , cost , false );
  // with the domination of intSweepDom, a sweep that it has stopped is
  // made again if the label has decreased since
  if( ! ( f_dom_on && ( f_search->lab[ k ] < f_search->lamd[ k ] ) ) )
   return;
  }
 if( f_dom_on ) {
  // lamd[ k ], the label of a sweep that the domination has stopped, -INF
  // for one that it has not; the sweep made again keeps the greater budget
  const bool again = ( bk > - TUDPINF );
  const double lam = f_search->lab[ k ];
  bk = std::max( bk , b );
  c.steps += dom_sweep( ed , nd , bk , lam , again , cost );
  f_search->lamd[ k ] = ed.dom_stop() < time_horizon ? lam : - TUDPINF;
  return;
  }
 bk = b;
 c.steps += sweep_node( ed , nd , b , cost );

 }  // end( ThermalUnitDPSolver::expand_node )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::set_par( idx_type par , std::string && value )
{
 if( par != strAStarScheme ) {
  Solver::set_par( par , std::move( value ) );
  return;
  }
 // a search of the Solver: one whose exhaustive termination returns the
 // canonical path, lowers U at each d generated and gives the budget of
 // the economic dispatches
 const auto s = pbefs::astar_scheme( value );
 for( auto f : { pbefs::AStarFeature::ordered ,
		 pbefs::AStarFeature::exhaustive ,
		 pbefs::AStarFeature::generation ,
		 pbefs::AStarFeature::budget } )
  if( ! pbefs::astar_scheme_supports( s , f ) )
   throw( std::invalid_argument( "ThermalUnitDPSolver::set_par: "
				 "strAStarScheme " + value +
				 " is not a search of the Solver" ) );
 f_astar_scheme = std::move( value );

 }  // end( ThermalUnitDPSolver::set_par )

/*--------------------------------------------------------------------------*/

// defined here (not in the header) so that the destructor of the pimpl'd
// pool, which the constructor also needs should it throw, is instantiated
// where the type is complete, and the header needs no header of the pool

ThermalUnitDPSolver::ThermalUnitDPSolver( void ) {}

ThermalUnitDPSolver::~ThermalUnitDPSolver() = default;

/*--------------------------------------------------------------------------*/

int ThermalUnitDPSolver::compute( bool changedvars )
{
 // the mutex is released however compute() ends, a throw included
 std::lock_guard< Solver > guard( *this );

 ++f_ncalls;
 f_path_ok = false;
 // the estimate serves this call only [see set_value_estimate()], and it
 // bounds a search by bounds only [see intUseEstimate]
 const double est = take_estimate();
 process_modifications();

 // back to the optimal schedule if the pool has moved away from it, with a
 // new pool [see new_var_solution()]; a graph that is built again has new
 // nodes, whose predecessors are set by the shortest path
 if( stage >= path_OK )
  pool_restore();
 else
  v_pool_pred.clear();
 if( ( f_pool_sols > 1 ) && ( stage == sol_OK ) )
  stage = path_OK;
 f_pool_sols = 1;
 f_pool_built = false;

 // the stages that are not done yet, in their order: with intBoundPrune, or
 // with labels, the economic dispatches and the path are done at once
 const bool solved = ( stage < path_OK );
 if( solved ) {
  f_cut_off = false;
  f_inc_redo = 0;
  f_inc_first = TUDPINF;
  f_inc_from = eNoInc;
  f_run_bounded = f_bound_prune;
  }
 f_est_lvl = ( f_use_est && f_bound_prune ) ? estimate_level( est )
                                            : TUDPINF;
 if( stage == start )
  build_graph();
 else
  if( f_reprice )
   price_arcs();
 const bool bounded = f_bound_prune;
 f_lazy = ( ! bounded ) && f_labelled;
 // the economic dispatches are all solved again by this run, with the
 // error of dblDomEps of now, that of the states with labels or of the
 // domination of intSweepDom [see get_lb()]
 if( solved ) {
  if( f_ed )
   f_ed->clear_slack();
  for( auto & e : f_wed )
   e->clear_slack();
  }
 if( bounded || f_lazy ) {
  if( stage < path_OK ) {
   if( f_lazy )
    lazy_path();
   else
    bound_search();
   }
  }
 else {
  if( stage == graph_OK )
   compute_EDPs();
  if( stage == edps_OK )
   min_path();
  }
 if( stage == path_OK ) {
  compute_solutions();
  // the schedule found, for the bound of the next run [see intIncumbent]
  if( solved && ( f_incumbent & 1 ) && f_end.pred && ( ! f_labelled ) &&
      ( ! has_design ) ) {
   f_prev_P = P;
   f_prev_U = U;
   f_prev_M = U_move;
   f_prev_ok = true;
   }
  }

 if( logging() && solved ) {
  if( ! ( bounded || f_lazy ) ) {
   // every node with arcs has been scanned, and every on one solved
   // (f_ed_steps is counted by compute_EDPs())
   f_on_exp = f_off_exp = f_bounded = f_reopen = 0;
   if( f_start.on && f_start.fs )
    ++f_on_exp;
   for( Index i = 0 ; i < f_non ; ++i )
    if( v_on_nodes[ i ].fs )
     ++f_on_exp;
   for( const auto & nd : v_off_nodes )
    if( nd.fs )
     ++f_off_exp;
   if( ( ! f_start.on ) && f_start.fs )
    ++f_off_exp;
   }
  const auto prec = f_log->precision( 17 );
  *f_log << "ThermalUnitDPSolver: on nodes expanded " << f_on_exp
	 << " , off nodes expanded " << f_off_exp << " , bounded " << f_bounded
	 << " , expanded again " << f_reopen << " , ED instants " << f_ed_steps
	 << " , value " << f_end.lab << " , call " << f_ncalls;
  if( f_labelled ) {
   unsigned long noff = 0;
   for( const auto & nd : v_off_nodes )
    noff += ( nd.lab != 0 ) || nd.fs;
   *f_log << " , on nodes " << f_non << " , off nodes " << noff
	  << " , arcs made " << f_narcs << " , states built " << f_st_built
	  << " , kept " << f_st_kept << " , peak " << f_st_peak
	  << " , dominated nodes " << f_ndom;
   }
  if( bounded )
   *f_log << " , root bound " << f_hs << " , selected " << f_selected
	  << " , bounds time " << f_bnd_time << " , bounds W time "
	  << f_bnd_wtime;
  // the ascent of the multipliers [see intBoundLag], only if asked for
  if( bounded && f_bound_lag )
   *f_log << " , bounds LAG time " << f_bnd_ltime;
  // the bound of the search [see the class comment], only if asked for
  if( bounded && ( f_use_cut || f_use_est || f_incumbent ) ) {
   static const char * from[] = { "cutoff" , "estimate" , "previous" ,
                                  "stitched" };
   *f_log << " , estimate ";
   if( f_est_lvl < TUDPINF )
    *f_log << f_est_lvl;
   else
    *f_log << "none";
   *f_log << " , incumbent " << f_inc_first << " , from "
	  << ( f_inc_from < eNumInc ? from[ f_inc_from ] : "none" )
	  << " , searches again " << f_inc_redo;
   }
  // the runs kept [see intReuse], only if asked for
  if( bounded && ( f_reuse > 0 ) ) {
   *f_log << " , drift ";
   if( f_drift.empty() )
    *f_log << "none";
   else
    *f_log << f_drift.front().D;
   *f_log << " , kept exact " << f_arch_exact << " , archive time "
	  << f_arch_time;
   }
  // the sweeps stopped by the domination [see intSweepDom], only if asked
  // for
  if( bounded && f_sweep_dom )
   *f_log << " , sweeps dominated " << f_sdom;
  *f_log << std::endl;
  f_log->precision( prec );
  }

 assert( stage == sol_OK );
 f_path_ok = true;
 if( f_cut_off )
  return( kCutOff );
 return( f_end.lab == TUDPINF ? int( kInfeasible ) : int( kOK ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------ BUILDING AND SOLVING THE DP PROBLEM -------------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::build_graph( void )
{
 f_reprice = false;  // the arcs are priced as they are made
 f_prev_ok = false;  // the schedule of the last run may not be in it
 f_arch.clear();     // nor the arcs of the runs kept [see intReuse]
 f_aoff.clear();
 f_mu.u.clear();     // and the multipliers start again [see intBoundLag]
 f_mu.d.clear();

 // read the current fixed status of the Variable: the commitment fixings
 // prune the arcs below, any other fixing makes load_fixings() throw
 load_fixings();

 // the labels of the states [see ThermalUnitDPSolverBase]: a thermal unit
 // has none, i.e., one on node per instant and one off node per instant;
 // otherwise the off nodes are one per instant and off label, the on nodes
 // one per instant, label and range of the start-up power [see
 // start_labels()], those that are reached only
 const Index T = time_horizon;
 f_labelled = has_labels();
 f_E = f_labelled ? std::max( off_labels() , Index( 1 ) ) : Index( 1 );
 const Index E = f_E;
 const Index l0 = f_labelled ? init_label() : Index( 0 );
 // the label of the initial state read as an off-state, i.e., that of the
 // off-state entering 0 [see ThermalUnitExtDPSolver::run_DP()]
 const Index e0 = f_labelled ? shut_label( 0 , l0 ) : Index( 0 );

 // first reset any existing graph; note that node labels will be set to 0,
 // which we use as a way to indicate that the node has not been proved
 // reachable from s yet

 v_off_nodes.resize( T * E );         // no-op unless the horizon changed

 // reset the nodes in place (their arc storage survives, so only the cheap
 // bookkeeping is redone)
 reset_node( f_start );
 f_start.h = 0;
 f_start.elab = l0;
 f_start.lo = - TUDPINF;
 f_start.hi = TUDPINF;
 f_end.h = T;
 f_end.on = false;
 for( Index k = 0 ; k < T * E ; ++k ) {
  auto & nde = v_off_nodes[ k ];
  reset_node( nde );
  nde.on = false;
  nde.h = k / E;
  nde.elab = k % E;
  nde.id = k;
  }
 v_on_at.resize( T );
 for( auto & v : v_on_at )
  v.clear();
 f_non = 0;
 f_start_at.assign( f_labelled ? T * E : 0 , { NO_LABEL , 0 } );
 f_start_ids.clear();

 // with labels the arcs are not stored [see the class comment]: the source
 // marks the heads of its arcs reached, and has arcs if it has one, and the
 // other nodes are made by reach_by_labels()
 auto reach_on = [ & ]( node & nd ) {
  nd.fs = false;
  on_heads( nd , [ & ]( node & w , double ) {
   w.lab = 1;      // mark the tail node as reachable
   nd.fs = true;
   } );
  };
 auto reach_off = [ & ]( node & nd ) {
  nd.fs = false;
  off_heads( nd , [ & ]( node & , double ) { nd.fs = true; } );
  };

 // now rebuild the graph: start from s- - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( init_up_down_time > 0 ) {
  // the unit is already on- - - - - - - - - - - - - - - - - - - - - - - - -

  // s therefore works as an ON-node, whose runs start with the initial
  // label
  f_start.on = true;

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
  f_kmin = kMin;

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

  if( f_labelled )  // the arcs into the off labels the runs may close into
   reach_on( f_start );
  else {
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
  }
 else {  // init_up_down_time <= 0, the unit was off- - - - - - - - - - - -

  // s therefore works as an OFF-node, whose label is that of the off-state
  // entering 0
  f_start.on = false;
  f_start.elab = e0;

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

  if( f_labelled )  // the arcs into the on nodes of the start-ups
   reach_off( f_start );
  else {
   f_start.v_arcs.resize( ( jend > t_init ? jend - t_init : 0 ) +
			  ( darc ? 1 : 0 ) );
   auto ai = f_start.v_arcs.begin();

   // construct the "normal" arcs up to ( s , jend - 1 ); the on node is
   // created when it is first reached [see on_node()]
   for( Index j = t_init ; j < jend ; ++j , ++ai ) {
    ai->cost1 = compute_startup_costs( f_start , j );
    ai->cost2 = 0;
    ai->tail = & on_node( j , 0 , - TUDPINF , TUDPINF );
    }

   // now construct the special last arc ( s , d ), if allowed; note that
   // the fixed cost is 0 because no startup ever happens during the time
   // horizon
   if( darc ) {
    ai->cost1 = 0;
    ai->cost2 = 0;
    ai->tail = & f_end;
    }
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

 if( f_labelled )  // the nodes of the labels [see reach_by_labels()]
  reach_by_labels();

 for( Index i = 0 ; ( ! f_labelled ) && ( i < time_horizon ) ; ++i ) {
  // process the ON nodes at i- - - - - - - - - - - - - - - - - - - - - - - -
  // (they exist only if they are reachable, and those of the later instants
  // that their arcs reach are created at the end of v_on_at[ j > i ])
  for( std::size_t q = 0 ; q < v_on_at[ i ].size() ; ++q ) {
   node & nd = v_on_nodes[ v_on_at[ i ][ q ] ];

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

   nd.v_arcs.resize( ( jend > endi ? jend - endi : 0 ) + ( darc ? 1 : 0 ) );
   auto ai = nd.v_arcs.begin();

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

   }  // end( for( the ON nodes at i ) )

  // process the OFF nodes at i - - - - - - - - - - - - - - - - - - - - - - -
  for( Index e = 0 ; e < E ; ++e ) {
   node & nd = v_off_nodes[ i * E + e ];
   if( ! nd.lab )  // ... but only if it is reachable
    continue;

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

   nd.v_arcs.resize( ( jend > endi ? jend - endi : 0 ) + ( darc ? 1 : 0 ) );
   auto ai = nd.v_arcs.begin();

   // construct the "normal" arcs up to ( i , jend - 1 )
   for( Index j = i + mdt ; j < jend ; ++j , ++ai ) {
    ai->cost1 = compute_startup_costs( nd , j );
    ai->cost2 = 0;
    ai->tail = & on_node( j , 0 , - TUDPINF , TUDPINF );
    }

   // now construct the special last arc ( i , d ), if allowed; note that
   // the fixed cost is 0 because no startup ever happens during the time
   // horizon
   if( darc ) {
    ai->cost1 = 0;
    ai->cost2 = 0;
    ai->tail = & f_end;
    }

   }  // end( for( the OFF nodes at i ) )
  }  // end( for( i ) )

 // the graph is now constructed- - - - - - - - - - - - - - - - - - - - - - -
 // nothing needs be done for the destination d, save the topological order
 // s , the on nodes at 0 , the off nodes at 0 , the on nodes at 1 , ... , d
 v_topo.clear();
 v_topo.push_back( & f_start );
 for( Index i = 0 ; i < time_horizon ; ++i ) {
  for( auto q : v_on_at[ i ] )
   v_topo.push_back( & v_on_nodes[ q ] );
  for( Index e = 0 ; e < E ; ++e )
   v_topo.push_back( & v_off_nodes[ i * E + e ] );
  }
 v_topo.push_back( & f_end );
 for( std::size_t k = 0 ; k < v_topo.size() ; ++k )
  v_topo[ k ]->topo = Index( k );
 if( ! f_labelled )
  for( auto n : v_topo )
   n->fs = ! n->v_arcs.empty();

 stage = graph_OK;  // update stage

 }  // end( ThermalUnitDPSolver::build_graph )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::price_arcs( void )
{
 // cost1 of each arc as build_graph() gives it, out of the instants of its
 // head and of its tail (only a unit without labels stores its arcs)
 for( auto ndp : v_topo ) {
  node & nd = *ndp;
  const Index h = nd.h;
  if( ! nd.on ) {  // the start-up at the tail, none into d
   for( auto & a : nd.v_arcs )
    a.cost1 = ( a.tail == &f_end ) ? 0
                                   : compute_startup_costs( nd ,
                                                            a.tail->h );
   continue;
   }
  // the shut-down and the fixed costs of the on-run [ h , k ), summed in
  // the order of build_graph(), the arcs being by increasing k
  double fc = 0;
  Index j = h;
  for( auto & a : nd.v_arcs ) {
   const bool end = ( a.tail == &f_end );
   const Index k = end ? time_horizon : a.tail->h;
   for( ; j < k ; ++j )
    fc += const_term[ j ] + reactive_delta[ j ];
   a.cost1 = end ? fc : fc + compute_shutdown_costs( h , k );
   }
  }

 f_reprice = false;

 }  // end( ThermalUnitDPSolver::price_arcs )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolver::node & ThermalUnitDPSolver::on_node( Index h ,
							   Index lab ,
							   double lo ,
							   double hi )
{
 for( auto q : v_on_at[ h ] ) {
  auto & nd = v_on_nodes[ q ];
  if( ( nd.elab == lab ) && ( nd.lo == lo ) && ( nd.hi == hi ) )
   return( nd );
  }

 // a new node, reached: its storage is that of a node of a previous graph,
 // if there is one left
 if( f_non == v_on_nodes.size() )
  v_on_nodes.emplace_back();
 auto & nd = v_on_nodes[ f_non ];
 reset_node( nd );
 nd.lab = 1;
 nd.on = true;
 nd.h = h;
 nd.elab = lab;
 nd.lo = lo;
 nd.hi = hi;
 nd.id = f_non;
 v_on_at[ h ].push_back( f_non++ );
 return( nd );

 }  // end( ThermalUnitDPSolver::on_node )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolver::dominated( const node & nd ) const
{
 // an on node w of the same instant whose label is at least as good, whose
 // range of the start-up power contains that of nd and whose label is not
 // larger: the start-up state of nd is that of w restricted to the range of
 // nd, as both start at h after an off-state, and hence it is dominated by
 // it as an on-state of the same run-length in the domination of the states
 // [see prune_states()]; of two nodes that dominate each other with the
 // same label, the first one is kept. The source has no such w
 if( ( ! f_labelled ) || ( ! nd.on ) || ( &nd == &f_start ) ||
     ( nd.lab == TUDPINF ) )
  return( false );
 for( auto q : v_on_at[ nd.h ] ) {
  const node & w = v_on_nodes[ q ];
  if( ( &w == &nd ) || ( ! w.fs ) || ( w.lab > nd.lab ) ||
      ( w.lo > nd.lo ) || ( w.hi < nd.hi ) ||
      ( ! label_dominates( w.elab , nd.elab ) ) )
   continue;
  if( ( w.lab == nd.lab ) && ( w.lo == nd.lo ) && ( w.hi == nd.hi ) &&
      label_dominates( nd.elab , w.elab ) && ( nd.id < w.id ) )
   continue;  // the two dominate each other, and nd comes first
  return( true );
  }
 return( false );

 }  // end( ThermalUnitDPSolver::dominated )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::label_exits( Index h , Index lab , bool src ,
				       Index last , ExitScratch & x )
{
 const Index T = time_horizon;
 x.lmark.assign( std::max( on_labels() , Index( 1 ) ) , 0 );
 x.emark.assign( f_E , 0 );
 x.exit.clear();
 x.beg.assign( last - h + 2 , 0 );
 x.end = false;

 auto & mv = x.mv;
 mv.clear();

 // the labels of the on-states at h: that of the start-up, or those of the
 // moves out of the initial state
 x.cur.clear();
 if( src ) {
  on_moves( 0 , init_label() , mv );
  for( const auto & m : mv )
   if( ! x.lmark[ m.lab ] ) {
    x.lmark[ m.lab ] = 1;
    x.cur.push_back( m.lab );
    }
  for( auto l : x.cur )
   x.lmark[ l ] = 0;
  }
 else
  x.cur.push_back( lab );

 Index k = h;
 for( ; ; ++k ) {
  x.beg[ k - h ] = x.exit.size();
  // the off labels of the shut-downs after k, by increasing label
  if( k + 1 < T ) {
   const auto b = x.exit.size();
   for( auto l : x.cur ) {
    const Index e = shut_label( k , l );
    if( ( e != NO_LABEL ) && ( ! x.emark[ e ] ) ) {
     x.emark[ e ] = 1;
     x.exit.push_back( e );
     }
    }
   for( auto i = b ; i < x.exit.size() ; ++i )
    x.emark[ x.exit[ i ] ] = 0;
   std::sort( x.exit.begin() + b , x.exit.end() );
   }
  if( ( k >= last ) || x.cur.empty() )
   break;

  // the labels at k + 1
  x.next.clear();
  for( auto l : x.cur ) {
   mv.clear();
   on_moves( k + 1 , l , mv );
   for( const auto & m : mv )
    if( ! x.lmark[ m.lab ] ) {
     x.lmark[ m.lab ] = 1;
     x.next.push_back( m.lab );
     }
   }
  for( auto l : x.next )
   x.lmark[ l ] = 0;
  x.cur.swap( x.next );
  }

 // no exit after k, where the loop has stopped
 for( Index kk = k + 1 ; kk <= last + 1 ; ++kk )
  x.beg[ kk - h ] = x.exit.size();
 x.end = ( k == last ) && ( last + 1 == T ) && ( ! x.cur.empty() );

 }  // end( ThermalUnitDPSolver::label_exits )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::arc_range( const node & nd , Index & jbeg ,
				     Index & jend , bool & darc ) const
{
 // the runs do not reach an instant fixed to the opposite state, and last
 // at least the minimum up or down time (1 if it is 0, the off-runs going
 // forward by at least one instant), save those of the source, which start
 // where build_graph() says
 const Index T = time_horizon;
 const Index lim = f_has_fixings ? ( nd.on ? nxt_off[ nd.h ] : nxt_on[ nd.h ] )
                                 : T;
 jend = std::min( T , lim + 1 );
 darc = ( lim >= T );
 if( &nd == &f_start )
  jbeg = nd.on ? f_kmin : t_init;
 else
  if( nd.on )
   jbeg = std::min( T , nd.h + std::max( min_up_time , Index( 1 ) ) );
  else
   jbeg = nd.h + std::max( min_down_time , Index( 1 ) );

 }  // end( ThermalUnitDPSolver::arc_range )

/*--------------------------------------------------------------------------*/

template< class F >
void ThermalUnitDPSolver::on_heads( node & nd , F && f )
{
 const Index T = time_horizon;
 const Index E = f_E;
 const Index h = nd.h;
 Index jbeg , jend;
 bool darc;
 arc_range( nd , jbeg , jend , darc );

 // the empty run of the source: the unit shuts down at 0, the off-state
 // entering 0 having the initial label read as an off-state
 Index j = jbeg;
 if( j == 0 ) {
  const Index e0 = shut_label( 0 , nd.elab );
  if( ( e0 != NO_LABEL ) && ( jend > 0 ) )
   f( v_off_nodes[ e0 ] , compute_shutdown_costs( 0 , 0 ) );
  j = 1;
  }

 // the runs closing at k = j - 1 for j in [ jbeg , jend ), and that to the
 // end of the horizon
 if( ( j >= jend ) && ( ! darc ) )
  return;
 const Index last = darc ? T - 1 : jend - 2;
 if( last + 1 < h + 1 )
  return;
 auto & x = f_xs;
 label_exits( h , nd.elab , ( &nd == &f_start ) , last , x );
 for( ; j < jend ; ++j )
  for( auto i = x.beg[ j - 1 - h ] ; i < x.beg[ j - h ] ; ++i )
   f( v_off_nodes[ j * E + x.exit[ i ] ] , compute_shutdown_costs( h , j ) );
 if( darc && x.end )
  f( f_end , 0.0 );

 }  // end( ThermalUnitDPSolver::on_heads )

/*--------------------------------------------------------------------------*/

template< class G , class F >
void ThermalUnitDPSolver::on_succ( const node & nd , std::size_t n , G && get ,
				   F && f )
{
 const Index T = time_horizon;
 const Index E = f_E;
 const Index h = nd.h;
 Index jbeg , jend;
 bool darc;
 arc_range( nd , jbeg , jend , darc );

 // the empty run of the source, which has no economic dispatch
 Index j = jbeg;
 if( j == 0 ) {
  const Index e0 = shut_label( 0 , nd.elab );
  if( ( e0 != NO_LABEL ) && ( jend > 0 ) )
   f( v_off_nodes[ e0 ] , compute_shutdown_costs( 0 , 0 ) , 0.0 );
  j = 1;
  }

 // the cost of the run that closes at k into e, in [ ( j - 1 ) E ,
 // ( jend - 1 ) E ), is that of the arc into ( k + 1 , e ); that of the
 // run to the end of the horizon, ( T - 1 ) E , of the arc into d
 const std::size_t lo = std::size_t( j - 1 ) * E;
 const std::size_t hi = std::size_t( jend - 1 ) * E;
 const std::size_t dix = std::size_t( T - 1 ) * E;
 for( std::size_t p = 0 ; p < n ; ++p ) {
  const auto [ ix , c ] = get( p );
  if( std::size_t( ix ) < lo )
   continue;
  if( std::size_t( ix ) < hi )
   f( v_off_nodes[ ix + E ] , compute_shutdown_costs( h , ix / E + 1 ) , c );
  else
   if( darc && ( std::size_t( ix ) == dix ) )
    f( f_end , 0.0 , c );
  }

 }  // end( ThermalUnitDPSolver::on_succ )

/*--------------------------------------------------------------------------*/

template< class F >
void ThermalUnitDPSolver::on_succ( const node & nd , const EDSolver & ed ,
				   const std::vector< double > & cost , F && f )
{
 const auto & fin = ed.finite();
 on_succ( nd , fin.size() , [ & ]( std::size_t p ) {
  return( std::pair< Index , double >( fin[ p ] , cost[ fin[ p ] ] ) ); } ,
          std::forward< F >( f ) );

 }  // end( ThermalUnitDPSolver::on_succ )

/*--------------------------------------------------------------------------*/

std::pair< ThermalUnitDPSolver::Index , ThermalUnitDPSolver::Index >
ThermalUnitDPSolver::start_at( Index j , Index e )
{
 if( e >= f_E )
  throw( std::logic_error( "ThermalUnitDPSolver::start_at: off label " +
			   std::to_string( e ) + " beyond off_labels()" ) );
 auto & s = f_start_at[ std::size_t( j ) * f_E + e ];
 if( s.first == NO_LABEL ) {
  start_labels( j , e , f_ls );
  s.first = Index( f_start_ids.size() );
  for( const auto & [ lab , rng ] : f_ls )
   f_start_ids.push_back( on_node( j , lab , rng.first , rng.second ).id );
  s.second = Index( f_ls.size() );
  }
 return( s );

 }  // end( ThermalUnitDPSolver::start_at )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::reach_by_labels( void )
{
 const Index T = time_horizon;
 const Index E = f_E;
 const Index L = std::max( on_labels() , Index( 1 ) );
 const Index mut = std::max( min_up_time , Index( 1 ) );
 auto fixed_off = [ & ]( Index t ) {
  return( f_has_fixings && ( nxt_off[ t ] == t ) );
  };
 auto & hc = f_rl_h;    // h_t( l ), NO_LABEL if l is not reached at t
 auto & hp = f_rl_hp;   // h_{t-1}( l )
 auto & R = f_rl_lab;
 auto & Rb = f_rl_beg;
 hc.assign( L , NO_LABEL );
 hp.assign( L , NO_LABEL );
 R.clear();
 Rb.assign( T + 1 , 0 );
 auto & mv = f_xs.mv;

 // forward: the on-states of each instant, by the moves out of those of
 // the previous one and by the start-ups of the on nodes of the instant,
 // the off nodes of the next instant that they shut down into, and the on
 // nodes that the off nodes of the instant start up
 for( Index t = 0 ; t < T ; ++t ) {
  const std::size_t b = R.size();
  Rb[ t ] = Index( b );
  auto add = [ & ]( Index l , Index h ) {
   if( hc[ l ] == NO_LABEL ) {
    hc[ l ] = h;
    R.push_back( l );
    }
   else
    hc[ l ] = std::min( hc[ l ] , h );
   };
  if( ! fixed_off( t ) ) {
   for( std::size_t i = ( t ? Rb[ t - 1 ] : 0 ) ; i < b ; ++i ) {
    const Index l = R[ i ];
    mv.clear();
    on_moves( t , l , mv );
    for( const auto & m : mv )
     add( m.lab , hp[ l ] );
    }
   for( auto q : v_on_at[ t ] )
    add( v_on_nodes[ q ].elab , t );
   }
  if( t + 1 < T )
   for( std::size_t i = b ; i < R.size() ; ++i )
    if( hc[ R[ i ] ] + mut <= t + 1 ) {
     const Index e = shut_label( t , R[ i ] );
     if( e != NO_LABEL )
      v_off_nodes[ ( t + 1 ) * E + e ].lab = 1;
     }
  for( std::size_t i = ( t ? Rb[ t - 1 ] : 0 ) ; i < b ; ++i )
   hp[ R[ i ] ] = NO_LABEL;
  hp.swap( hc );

  for( Index e = 0 ; e < E ; ++e ) {
   node & nd = v_off_nodes[ t * E + e ];
   if( ! nd.lab )
    continue;
   // all the start-ups made in their order, whether the node has arcs
   Index jbeg , jend;
   bool darc;
   arc_range( nd , jbeg , jend , darc );
   bool any = darc;
   if( nd.elab != NO_LABEL )
    for( Index j = jbeg ; j < jend ; ++j )
     if( start_at( j , ( j > t ) ? idle_label( t , nd.elab , j - t )
                                 : nd.elab ).second )
      any = true;
   nd.fs = any;
   }
  }
 Rb[ T ] = Index( R.size() );

 // backward: the last instant X_t( l ) at which a run through ( t , l )
 // may shut down, the largest long if it may reach T - 1 (the arc into d
 // having no minimum up time), and whether the on nodes have arcs
 auto & xc = f_rl_x;
 auto & xn = f_rl_xn;
 xc.assign( L , -1 );
 xn.assign( L , -1 );
 for( Index t = T ; t-- > 0 ; ) {
  for( std::size_t i = Rb[ t ] ; i < Rb[ t + 1 ] ; ++i ) {
   const Index l = R[ i ];
   long x = -1;
   if( t + 1 == T )
    x = std::numeric_limits< long >::max();
   else {
    if( shut_label( t , l ) != NO_LABEL )
     x = long( t );
    if( ! fixed_off( t + 1 ) ) {
     mv.clear();
     on_moves( t + 1 , l , mv );
     for( const auto & m : mv )
      x = std::max( x , xn[ m.lab ] );
     }
    }
   xc[ l ] = x;
   }
  for( auto q : v_on_at[ t ] ) {
   node & nd = v_on_nodes[ q ];
   nd.fs = ( ! fixed_off( t ) ) && ( xc[ nd.elab ] >= long( t + mut ) - 1 );
   }
  xn.swap( xc );
  }

 }  // end( ThermalUnitDPSolver::reach_by_labels )

/*--------------------------------------------------------------------------*/

template< class F >
void ThermalUnitDPSolver::off_heads( const node & nd , F && f )
{
 const Index h = nd.h;
 const Index e = nd.elab;
 Index jbeg , jend;
 bool darc;
 arc_range( nd , jbeg , jend , darc );

 // the off label entering j after the instants h , ... , j - 1 off, and the
 // on nodes of the start-ups at j out of it; the source of a unit off
 // before the horizon is a forbidden restart if its label is NO_LABEL
 if( e != NO_LABEL )
  for( Index j = jbeg ; j < jend ; ++j ) {
   const auto s = start_at( j , ( j > h ) ? idle_label( h , e , j - h ) : e );
   const double c = compute_startup_costs( nd , j );
   for( Index i = s.first ; i < s.first + s.second ; ++i )
    f( v_on_nodes[ f_start_ids[ i ] ] , c );
   }

 if( darc )
  f( f_end , 0.0 );

 }  // end( ThermalUnitDPSolver::off_heads )

/*--------------------------------------------------------------------------*/

template< class G >
void ThermalUnitDPSolver::relax_on( node & nd , std::size_t n , G && get )
{
 // as process_node(), the cost of an arc being its fixed part plus that of
 // its economic dispatch
 on_succ( nd , n , std::forward< G >( get ) ,
          [ & ]( node & w , double c1 , double c2 ) {
           ++f_narcs;
           const auto nl = nd.lab + c1 + c2;
           if( w.lab > nl ) {
            w.lab = nl;
            w.pred = &nd;
            }
           } );

 }  // end( ThermalUnitDPSolver::relax_on )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::relax_off( node & nd )
{
 off_heads( nd , [ & ]( node & w , double c1 ) {
  ++f_narcs;
  const auto nl = nd.lab + c1 + 0.0;
  if( w.lab > nl ) {
   w.lab = nl;
   w.pred = &nd;
   }
  } );

 }  // end( ThermalUnitDPSolver::relax_off )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::compute_EDPs( void )
{
 if( stage < graph_OK )
  throw( std::logic_error(
   "ThermalUnitDPSolver::compute_EDPs: graph not ready." ) );

 build_reserve_discounts();

 std::vector< double > cost( time_horizon * f_E );
 f_ed_steps = f_st_built = f_st_kept = f_st_peak = f_ndom = 0;

 // update variable costs in the arcs outgoing from s; note that s may have
 // no arcs at all if the fixings forbid them all (the problem is unfeasible)
 size_eds();
 if( f_start.on && f_start.fs )  // f_start is a ON node
  f_ed_steps += solve_node( *f_ed , f_start , cost );

 // update variable costs in the arcs outgoing from every ON( i ): each node
 // writes only its own arcs, and each worker has its own ED solver and cost
 // scratch, so that the rest of the solver state is read-only here

 const long nw = workers();
 if( nw > 1 ) {
  make_workers( nw );
  parallel_eds( f_non , nw , [ this ]( std::size_t i ) -> node * {
   auto & nd = v_on_nodes[ i ];   // if no arcs, unreachable: nothing to do
   return( nd.fs ? & nd : nullptr );
   } , []( std::size_t , std::size_t ) {} );
  for( auto s : f_tsteps )
   f_ed_steps += s;
  }
 else
  for( Index i = 0 ; i < f_non ; ++i ) {
   auto & nd = v_on_nodes[ i ];
   if( nd.fs )   // else unreachable: nothing to do
    f_ed_steps += solve_node( *f_ed , nd , cost );
   }

 stage = edps_OK;  // update stage

 }  // end( ThermalUnitDPSolver::compute_EDPs )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::set_arc_costs( node & nd ,
					 const std::vector< double > & cost ,
					 bool keep )
{
 // the cost of the arc into the off node ( h , e ) is found in cost[ ( h -
 // 1 ) E + e ], and h > 0 but in the weird case where ( s , 0 ) is present,
 // i.e., the unit is on, but it immediately shuts down. this arc has cost 0
 // as "nothing happens there". this is how the arc cost is initialized, and
 // it is never changed, so one just need to skip it; that of the arc into d
 // is found in cost[ ( T - 1 ) E ]
 // with keep, a sweep made again that the domination has stopped earlier
 // leaves the costs found by the earlier one [see intSweepDom]
 const Index E = f_E;
 for( auto & a : nd.v_arcs ) {
  const node * w = a.tail;
  double c;
  if( w == &f_end )
   c = cost[ ( time_horizon - 1 ) * E ];
  else
   if( w->h )
    c = cost[ ( w->h - 1 ) * E + w->elab ];
   else
    continue;
  if( ( ! keep ) || ( c < TUDPINF ) )
   a.cost2 = c;
  }

 }  // end( ThermalUnitDPSolver::set_arc_costs )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::size_eds( long nw )
{
 // a unit with labels takes the labelled economic dispatch, and the
 // solvers are made again if the kind changes
 if( f_ed && ( f_ed_labelled != f_labelled ) ) {
  f_ed.reset();
  f_wed.clear();
  }

 if( ed_pool_th != time_horizon ) {  // the buffers are sized again
  if( f_ed )
   f_ed->resize();
  for( auto & e : f_wed )
   e->resize();
  ed_pool_th = time_horizon;
  }

 auto make = [ this ]() {
  std::unique_ptr< EDSolver > e;
  if( f_labelled )
   e = std::make_unique< LabelledEDSolver >( this );
  else
   e = std::make_unique< DPEDSolver >( this );
  e->resize();
  return( e );
  };
 f_ed_labelled = f_labelled;

 if( ! f_ed )
  f_ed = make();
 if( nw > 1 )
  while( long( f_wed.size() ) < nw )
   f_wed.push_back( make() );

 }  // end( ThermalUnitDPSolver::size_eds )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolver::Index ThermalUnitDPSolver::solve_node(
 EDSolver & ed , node & nd , std::vector< double > & cost , bool count ,
 bool keep )
{
 ed.set_start( h_of_node( &nd ) , nd.elab , nd.lo , nd.hi );
 ed.compute_costs( cost );  // solve EDPs, retrieve optimal costs
 if( ! f_labelled )
  set_arc_costs( nd , cost , keep );  // set the variable costs in the arcs
 if( logging() && count ) {   // the states of the labelled economic dispatch
  unsigned long b , k , p;
  ed.states( b , k , p );
  std::lock_guard< std::mutex > lg( f_st_mutex );
  f_st_built += b;
  f_st_kept += k;
  f_st_peak = std::max( f_st_peak , p );
  }
 return( ed.steps() );

 }  // end( ThermalUnitDPSolver::solve_node )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolver::Index ThermalUnitDPSolver::sweep_node(
 EDSolver & ed , node & nd , double b , std::vector< double > & cost ,
 bool count , bool keep )
{
 ed.set_bound( b < TUDPINF ? f_gb.data() : nullptr ,
               b + f_cf[ h_of_node( &nd ) ] );
 const Index steps = solve_node( ed , nd , cost , count , keep );
 ed.set_bound( nullptr , 0 );
 return( steps );

 }  // end( ThermalUnitDPSolver::sweep_node )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolver::Index ThermalUnitDPSolver::dom_sweep(
 EDSolver & ed , node & nd , double b , double lam , bool keep ,
 std::vector< double > & cost )
{
 // the states of the run are those before the first instant fixed off
 // after h, where the run stops; the first shut-down is h + tau^+, or the
 // first off instant of the source of a unit on before the horizon [see
 // intSweepDom]
 const Index T = time_horizon;
 const Index h = h_of_node( &nd );
 const Index end = f_has_fixings ? std::min( nxt_off[ h ] , T ) : T;
 const Index first = ( &nd == &f_start ) ? f_kmin
                     : h + std::max( min_up_time , Index( 1 ) );
 ed.set_bound( b < TUDPINF ? f_gb.data() : nullptr , b + f_cf[ h ] );
 if( lam < TUDPINF )  // a node with a label only
  ed.set_dom( &f_darch , lam - f_cf[ h ] , first , nd.topo );
 ed.set_start( h , nd.elab , nd.lo , nd.hi );
 if( end < T )
  ed.set_last( std::max( end , h + 1 ) - 1 , false );
 ed.compute_costs( cost );
 set_arc_costs( nd , cost , keep );
 ed.set_dom( nullptr );
 ed.set_bound( nullptr , 0 );
 // the arcs that a sweep with no budget finds infinite up to its stop are
 // not feasible, those beyond it are not known [see make_archive()]
 if( ! ( b < TUDPINF ) ) {
  long & r = f_rdom[ nd.topo ];
  r = std::max( r , long( ed.dom_stop() ) );
  }
 if( ed.dom_stop() < T )
  ++f_sdom;
 return( ed.steps() );

 }  // end( ThermalUnitDPSolver::dom_sweep )

/*--------------------------------------------------------------------------*/

long ThermalUnitDPSolver::workers( void ) const
{
 // the workers are intMaxThread, at most the cores (1 = serial, 0 = all the
 // cores), and the path is parallel only if there are more than one and the
 // horizon is long enough for the thread overhead to pay off
 const long ncores = std::max< long >( 1 ,
                                      std::thread::hardware_concurrency() );
 const long nw = std::min< long >( max_thread( f_max_thread ) , ncores );
 if( ( nw > 1 ) && ( long( time_horizon ) >= long( f_par_min_n ) ) )
  return( nw );
 return( 1 );

 }  // end( ThermalUnitDPSolver::workers )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::make_workers( long nw )
{
 // the pool (hence its threads) is made once per solver and reused by
 // every solve, its idle threads going to sleep after a while; it
 // has the threads that are asked for, the caller included, not one per
 // core, which on a machine with many cores would cost more than the sweeps
 // of a short horizon, and it is made again only if intMaxThread changes
 if( ( ! f_pool ) || ( long( f_pool->concurrency() ) != nw ) ) {
  f_pool.reset();
  f_pool = std::make_unique< Pool >( std::size_t( nw ) );
  }
 // one ED solver and one cost scratch per worker, reused across calls and
 // iterations
 size_eds( nw );
 if( long( f_tcost.size() ) < nw )
  f_tcost.resize( nw );
 for( auto & c : f_tcost )
  if( c.size() < time_horizon * f_E )
   c.resize( time_horizon * f_E );
 f_tsteps.assign( nw , 0 );

 }  // end( ThermalUnitDPSolver::make_workers )

/*--------------------------------------------------------------------------*/

template< class F , class A >
void ThermalUnitDPSolver::parallel_eds( std::size_t n , long nw , F && nd ,
					A && after )
{
 // the calls of bulk() are tasks, which a thread may run one after the
 // other: the call w is the worker w, whose solver and scratch no other
 // call touches, and the nodes go to whichever worker asks first
 std::atomic< std::size_t > next{ 0 };
 f_pool->bulk( std::size_t( nw ) , [ & ]( std::size_t w ) {
  for( std::size_t i ;
       ( i = next.fetch_add( 1 , std::memory_order_relaxed ) ) < n ; )
   if( node * v = nd( i ) ) {
    f_tsteps[ w ] += solve_node( *f_wed[ w ] , *v , f_tcost[ w ] );
    after( i , w );
    }
  } );

 }  // end( ThermalUnitDPSolver::parallel_eds )

/*--------------------------------------------------------------------------*/

template< class F >
void ThermalUnitDPSolver::dist_on( const node & nd , Index klo , Index khi ,
                                   double tau , F && f ) const
{
 // the arcs into the off nodes at j0 , ... , j1 , by increasing instant,
 // then that into d, if any [see build_graph()]
 const auto & as = nd.v_arcs;
 const bool darc = ( ! as.empty() ) && ( as.back().tail == &f_end );
 const Index n1 = Index( as.size() ) - ( darc ? 1 : 0 );
 if( n1 ) {
  const Index j0 = as.front().tail->h;
  const Index j1 = j0 + n1 - 1;
  for( Index k = j0 ; ( k <= j1 ) && ( k < klo ) ; ++k )
   f( as[ k - j0 ] );
  const Index a = std::max( j0 , klo );
  const Index b = std::min( j1 , khi );
  if( a <= b ) {
   const double m = f_ton.min( a , b ).first;
   if( m < TUDPINF )
    f_ton.below( a , b , m + tau , [ & ]( Index k ) { f( as[ k - j0 ] ); } );
   }
  }
 if( darc )
  f( as.back() );

 }  // end( ThermalUnitDPSolver::dist_on )

/*--------------------------------------------------------------------------*/

template< class F , class G >
void ThermalUnitDPSolver::dist_off( const node & nd , F && f , G && g ) const
{
 // the arcs into the on nodes at j0 , ... , j1 , by increasing instant,
 // then that into d, if any [see build_graph()]; the start-up at
 // j >= nd.h + mdt + L - 1 has the last tier, hence the cost of its arc
 // is that of f_toff [see su_tier()]
 const auto & as = nd.v_arcs;
 const bool darc = ( ! as.empty() ) && ( as.back().tail == &f_end );
 const Index n1 = Index( as.size() ) - ( darc ? 1 : 0 );
 if( n1 ) {
  const Index j0 = as.front().tail->h;
  const Index j1 = j0 + n1 - 1;
  const Index L = su_layer_cost.empty() ? Index( 1 )
                                        : Index( su_layer_cost.size() );
  const Index ks = nd.h + std::max( min_down_time , Index( 1 ) ) + L - 1;
  for( Index j = j0 ; ( j <= j1 ) && ( j < ks ) ; ++j )
   f( as[ j - j0 ] );
  if( ks <= j1 ) {
   const auto m = f_toff.min( std::max( j0 , ks ) , j1 );
   if( m.first < TUDPINF )
    g( m.first , m.second );
   }
  }
 if( darc )
  f( as.back() );

 }  // end( ThermalUnitDPSolver::dist_off )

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

 // the drift from the prices of each run kept to the current ones, the
 // runs kept from one whose quadratic term differs on being dropped
 const bool reuse = reusing() && ( ! f_arch.empty() );
 if( reuse ) {
  f_drift.resize( f_arch.size() );
  for( std::size_t i = 0 ; i < f_arch.size() ; ++i )
   if( ! drift_build( f_arch[ i ].th , f_drift[ i ] ) ) {
    f_arch.resize( i );
    break;
    }
  f_drift.resize( f_arch.size() );
  }
 else
  f_drift.clear();

 // and, for the error of the distances of dist_on(), the sum of the
 // absolute values of the terms of the bounds of the arcs
 const PQFun nodisc;
 PQFun G;
 double dsig = 0;
 for( Index t = 0 ; t < T ; ++t ) {
  const double c = const_term[ t ] + reactive_delta[ t ];
  lb[ t ] = least_on_cost( t , 0.0 , f_rewarded ? eff_disc[ t ] : nodisc ,
                           G );
  // with labels, also the least cost of a move into t [see
  // min_move_cost()], which the labelled economic dispatch comprises
  if( f_labelled && ( lb[ t ] < TUDPINF ) )
   lb[ t ] += std::min( 0.0 , min_move_cost( t ) );
  f_cf[ t + 1 ] = f_cf[ t ] + c;
  f_lbp[ t + 1 ] = f_lbp[ t ] + ( lb[ t ] < TUDPINF ? lb[ t ] : 0 );
  f_ninf[ t + 1 ] = f_ninf[ t ] + ( lb[ t ] < TUDPINF ? 0 : 1 );

  f_bscale += cost_scale( t ) + std::abs( c ) +
              ( lb[ t ] < TUDPINF ? std::abs( lb[ t ] ) : 0 );
  dsig += std::abs( c ) + ( lb[ t ] < TUDPINF ? std::abs( lb[ t ] ) : 0 ) +
          ( shutdown_costs.empty() ? 0 : std::abs( shutdown_costs[ t ] ) );
  }
 f_kinf.resize( T + 1 );
 f_kinf[ T ] = T;
 for( Index t = T ; t-- > 0 ; )
  f_kinf[ t ] = f_ninf[ t + 1 ] == f_ninf[ t ] ? f_kinf[ t + 1 ] : t;

 // the times of the ascent and of W are taken only for the log, apart
 // from that of all the bounds [see bound_search()]
 using steady = std::chrono::steady_clock;
 const auto since = []( steady::time_point t ) {
  return( std::chrono::duration< double >( steady::now() - t ).count() );
  };
 f_bnd_wtime = f_bnd_ltime = 0;

 // the multipliers of intBoundLag, by their ascent from those of the last
 // run, and the minima by instant at them
 const int lag = lagging();
 f_lag_stop = false;
 f_wmu.clear();
 if( lag ) {
  const auto tl = logging() ? steady::now() : steady::time_point();
  lag_ascent();
  if( logging() )
   f_bnd_ltime = since( tl );
  }
 const bool lag_h = lag & 1;

 // the bound of the arcs: their fixed part, plus the least terms of the
 // instants of their on-run [ h , k ) if they leave an on node, and those
 // of the runs kept for the arc of index ai in them [see intReuse]
 constexpr auto noarc = std::size_t( -1 );
 bool use_arch = false;
 bool use_lag = false;
 auto arc_lb = [ & ]( const node & nd , Index h , const node & w ,
                     double cost1 , std::size_t ai ) {
  if( ( ! nd.on ) || ( h_of_node( &w ) <= h ) )
   return( cost1 );
  const double l = run_lb( nd , h , w , cost1 , use_lag );
  if( ( ! ( l < TUDPINF ) ) || f_labelled || ( ai == noarc ) ||
      ( ! use_arch ) )
   return( l );
  return( archive_lb( nd , w , ai , cost1 , l ) );
  };

 // h( v ), the distance to d with the bounds of the arcs, backwards in the
 // topological order; a node with no arcs has none, and the arcs of an on
 // node of a unit with labels are those of its labels [see on_heads()].
 // Without labels, and with no bound of intReuse or of bit 0 of
 // intBoundLag, the bound of an arc of an on node is a term of its head
 // and one of its tail, and the distances of the nodes go by the trees of
 // the class comment: the off node at k has in f_ton f_cf[ k ] +
 // f_lbp[ k ] + its shut-down cost + h, the on node at j in f_toff the
 // cost of its start-up with the last tier + h, exactly as the arc into it
 // [see dist_on() and dist_off()]
 const Index E = f_E;
 f_hon.assign( f_non , TUDPINF );
 f_hoff.assign( T * E , TUDPINF );
 const auto tree = [ & ]( void ) {
  return( ( ! f_labelled ) && ( ! use_arch ) && ( ! use_lag ) );
  };
 const double sutier = su_tier( std::max( min_down_time , Index( 1 ) ) +
                                ( su_layer_cost.empty() ? Index( 0 )
                                  : Index( su_layer_cost.size() - 1 ) ) );
 double hmax = 0;  // the largest absolute value of h in f_ton
 auto dist = [ & ]( node & nd , Index h ) {
  double hv = TUDPINF;
  auto arc_i = [ & ]( const node & w , double cost1 , std::size_t ai ) {
   const double l = arc_lb( nd , h , w , cost1 , ai );
   const double ht = ( &w == &f_end ) ? 0
		     : w.on ? f_hon[ w.id ] : f_hoff[ w.id ];
   if( ( l < TUDPINF ) && ( ht < TUDPINF ) && ( l + ht < hv ) )
    hv = l + ht;
   };
  auto arc = [ & ]( const node & w , double cost1 ) {
   arc_i( w , cost1 , noarc );
   };
  if( ! nd.fs )
   return( hv );
  if( tree() && ( &nd != &f_start ) ) {
   auto a = [ & ]( const ThermalUnitDPSolver::arc & x ) {
    arc_i( *x.tail , x.cost1 , noarc );
    };
   if( nd.on )
    dist_on( nd , 0 , f_kinf[ h ] , dist_tol( dsig , hmax ) , a );
   else
    dist_off( nd , a , [ & ]( double m , Index ) {
     if( m < hv )
      hv = m;
     } );
   return( hv );
   }
  if( ! f_labelled ) {
   const std::size_t o = ( reuse && nd.on && ( ! f_arch.empty() ) )
                         ? f_aoff[ nd.topo ] : noarc;
   for( std::size_t i = 0 ; i < nd.v_arcs.size() ; ++i )
    arc_i( *nd.v_arcs[ i ].tail , nd.v_arcs[ i ].cost1 ,
           o == noarc ? noarc : o + i );
   }
  else
   if( nd.on )
    on_heads( nd , arc );
   else
    off_heads( nd , arc );
  return( hv );
  };

 // the cost-to-go of the relaxation with the ramps and the off layers of
 // the tiers, with the intervals for the tent of the reserve band of
 // intWCtgIntervals; by default they grow with the horizon, as the cost of
 // the economic dispatches does faster (none below 16); below -1, none at
 // all, h being the shortest path alone
 const auto tw = logging() ? steady::now() : steady::time_point();
 const bool nowctg = f_wctg_intervals < -1;
 const bool tent = ( f_wctg_intervals < 0 ) ||
                   ( ( f_wctg_intervals == 0 ) && ( T < 128 ) );
 const int K = tent ? 0 : ( f_wctg_intervals > 0 ? f_wctg_intervals
                                                  : int( T / 8 ) );
 if( nowctg ) {  // what the last run may have left
  f_wctg.clear();
  f_wctg_off.clear();
  f_wctg_eps = 0;
  f_lwctg.clear();
  f_lwidx.clear();
  f_lwctg_off.clear();
  f_lwctg_eps = 0;
  }
 else
  build_ramp_ctg( K , false , 0 , true );
 const bool wb = ! f_wctg.empty();
 // and that with the multipliers of intBoundLag, if any is not 0, which
 // h takes as well [see intBoundLag]
 if( ( lag & 2 ) && wb && ( ! f_labelled ) &&
     ( std::any_of( f_mu.u.begin() , f_mu.u.end() ,
                    []( double x ) { return( x != 0 ); } ) ||
       std::any_of( f_mu.d.begin() , f_mu.d.end() ,
                    []( double x ) { return( x != 0 ); } ) ) )
  build_ramp_ctg( K , false , 0 , true , &f_mu );
 bool wm = false;  // whether h takes it in this pass
 // with labels, also the cost-to-go per label, which keeps the rules of
 // the labels [see ThermalUnitDPSolverBase::build_ramp_ctg()]
 if( f_labelled && ( ! nowctg ) )
  build_ramp_ctg( K , true , 0 , true );
 if( logging() )
  f_bnd_wtime = since( tw );
 const bool lw = f_labelled && ( ! f_lwctg_off.empty() );
 const Index dn = std::max( min_down_time , Index( 1 ) );
 auto pass = [ & ]( void ) {
  const bool tr = tree();
  if( tr ) {
   f_ton.reset( T );
   f_toff.reset( T );
   hmax = 0;
   }
  for( Index i = T ; i-- > 0 ; ) {
   // off since i, the unit stays off up to r = i + tau^- - 1 (no arc
   // leaves the node if it cannot), after which it is ready to start:
   // W^off_r of the layer 0
   const Index r = std::min( i + dn - 1 , T - 1 );
   for( Index e = 0 ; e < E ; ++e ) {
    const Index k = i * E + e;
    f_hoff[ k ] = dist( v_off_nodes[ k ] , i );
    if( f_hoff[ k ] >= TUDPINF )
     continue;
    if( wb && ( f_wctg_off[ r ] < TUDPINF ) )
     f_hoff[ k ] = std::max( f_hoff[ k ] , f_wctg_off[ r ] - f_wctg_eps );
    if( wm && ( f_wmu_off[ r ] < TUDPINF ) )
     f_hoff[ k ] = std::max( f_hoff[ k ] , f_wmu_off[ r ] - f_wmu_eps );
    // and W^off_r of its label at r, idle instant after idle instant
    if( lw ) {
     Index er = e;
     for( Index q = i ; ( er != NO_LABEL ) && ( q < r ) ; ++q )
      er = idle_label( q , er , 1 );
     if( ( er != NO_LABEL ) && ( f_lwctg_off[ r * E + er ] < TUDPINF ) )
      f_hoff[ k ] = std::max( f_hoff[ k ] ,
                              f_lwctg_off[ r * E + er ] - f_lwctg_eps );
     }
    }
   if( tr && ( f_hoff[ i ] < TUDPINF ) ) {  // E is 1 [see dist_on()]
    hmax = std::max( hmax , std::abs( f_hoff[ i ] ) );
    f_ton.set( i , f_cf[ i ] + f_lbp[ i ] +
                   ( shutdown_costs.empty() ? 0 : shutdown_costs[ i ] ) +
                   f_hoff[ i ] );
    }
   // on at i by a start-up: the least cost of the instant plus W^on_i,
   // which depends on i only
   const double hi = std::min( max_power[ i ] , bound_on[ i ] );
   const bool son = wb && ( min_power[ i ] <= max_power[ i ] ) &&
                    ( hi >= min_power[ i ] );
   PQFun G;
   double m = TUDPINF;
   if( son ) {
    G = { { quad_term[ i ] , linear_term[ i ] , const_term[ i ] +
            reactive_delta[ i ] , double( min_power[ i ] ) , hi } };
    if( f_rewarded )
     add_pwq( G , eff_disc_su[ i ] );
    double a , b;
    m = min_sum( G , f_wctg[ i ] , TUDPINF , a , b );
    }
   double mm = TUDPINF;
   if( son && wm && ( ! f_wmu[ i ].empty() ) ) {
    double a , b;
    mm = min_sum( G , f_wmu[ i ] , TUDPINF , a , b );
    }
   for( auto q : v_on_at[ i ] ) {
    double & hv = f_hon[ q ];
    hv = dist( v_on_nodes[ q ] , i );
    if( ( ! son ) || ( hv >= TUDPINF ) )
     continue;
    if( m < TUDPINF )
     hv = std::max( hv , m - f_wctg_eps );
    if( mm < TUDPINF )
     hv = std::max( hv , mm - f_wmu_eps );
    // and W^on_i of the label of the node, on its range
    const auto & nd = v_on_nodes[ q ];
    if( ! lw )
     continue;
    const PQFun & Wl = label_ctg( i , nd.elab );
    if( Wl.empty() )
     continue;
    const double l2 = std::max( double( min_power[ i ] ) , nd.lo );
    const double h2 = std::min( hi , nd.hi );
    if( h2 >= l2 - 1e-12 ) {
     PQFun G2 = G;
     clamp_domain( G2 , l2 , std::max( l2 , h2 ) );
     double a , b;
     const double m2 = G2.empty() ? TUDPINF
                                  : min_sum( G2 , Wl , TUDPINF , a , b );
     if( m2 < TUDPINF )
      hv = std::max( hv , m2 - f_lwctg_eps );
     }
    }
   // the one on node at i, the cost of the arc into it as in
   // compute_startup_costs() [see dist_off()]
   if( tr )
    for( auto q : v_on_at[ i ] ) {
     const double c = ( startup_costs.empty() ? 0 : startup_costs[ i ] ) +
                      sutier;
     if( ( c < TUDPINF ) && ( f_hon[ q ] < TUDPINF ) )
      f_toff.set( i , c + f_hon[ q ] );
     }
   }
  f_hs = dist( f_start , 0 );
  };

 // with the runs kept, or the bounds of intBoundLag, M of the
 // SearchDomain is that of the bounds without them, which are not larger:
 // the costs of the search, and hence which of two paths whose costs are
 // equal within the rounding it takes, are those without them [see
 // bound_run()]
 f_m0 = -1;
 const bool lag_w = ! f_wmu.empty();
 if( reuse || lag_h || lag_w ) {
  pass();
  f_m0 = 0;
  for( std::size_t k = 0 ; k + 1 < v_topo.size() ; ++k ) {
   const node & n = *v_topo[ k ];
   const double hv = k ? ( n.on ? f_hon[ n.id ] : f_hoff[ n.id ] ) : f_hs;
   if( hv < 0 )
    f_m0 = std::max( f_m0 , - hv / double( T - n.h ) );
   }
  use_arch = reuse;
  use_lag = lag_h;
  wm = lag_w;
  }
 f_run_lag = use_lag;
 pass();

 // the bound of the rest of a run that is on at k: shut down at some
 // k' > k , or stay on to the end
 f_gb.assign( T , 0 );
 double R = 0;  // the instants after T - 1 cost nothing
 for( Index k = T ; k-- > 0 ; ) {
  f_gb[ k ] = f_cf[ k + 1 ] + R;
  if( k == 0 )
   break;
  // R for k - 1: the run either shuts down at k, into any of the labels
  // of the off nodes, or it is on at k
  double off = TUDPINF;
  for( Index e = 0 ; e < E ; ++e )
   off = std::min( off , f_hoff[ k * E + e ] );
  if( off < TUDPINF )
   off += ( shutdown_costs.empty() ? 0 : shutdown_costs[ k ] );
  const double on = ( lb[ k ] < TUDPINF ) && ( R < TUDPINF )
		      ? lb[ k ] + const_term[ k ] + reactive_delta[ k ] + R
		      : TUDPINF;
  R = std::min( off , on );
  }

 // the stop of bit 2 of intBoundLag: H^in_t, the least cost by the
 // multipliers of being on at t inside a run, its row in the cost, with
 // the shut-down at any instant into any label of the off nodes, by h of
 // the off nodes as it is [see intBoundLag]
 if( lag & 4 ) {
  f_lag_lin.assign( T , 0 );
  f_lag_gb.assign( T , TUDPINF );
  double H = TUDPINF;  // H^in_{ k + 1 }
  for( Index t = T ; t-- > 1 ; ) {
   const double fc = const_term[ t ] + reactive_delta[ t ];
   const double qi = f_lag.q[ 0 ][ t ];
   double v = TUDPINF;
   if( t == T - 1 )
    v = qi;
   else {
    double off = TUDPINF;
    for( Index e = 0 ; e < E ; ++e )
     off = std::min( off , f_hoff[ ( t + 1 ) * E + e ] );
    const double qs = f_lag.q[ 2 ][ t ];
    if( ( off < TUDPINF ) && ( qs < TUDPINF ) )
     v = qs + ( shutdown_costs.empty() ? 0 : shutdown_costs[ t + 1 ] ) +
         off;
    if( ( qi < TUDPINF ) && ( H < TUDPINF ) )
     v = std::min( v , qi + H );
    }
   H = v < TUDPINF ? v + fc : TUDPINF;
   f_lag_gb[ t - 1 ] = H < TUDPINF ? f_cf[ t ] + H : TUDPINF;
   f_lag_lin[ t - 1 ] = f_mu.d[ t ] - f_mu.u[ t ];
   }
  f_lag_tol = 3 * f_lag.eta * double( T + 1 ) + f_wctg_eps +
              ( lag_w ? f_wmu_eps : 0 );
  f_lag_stop = true;
  }

 }  // end( ThermalUnitDPSolver::build_bounds )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolver::ctg_stop( const PQFun & z , Index k ,
                                    double budget ) const
{
 // no completion of the power p at k costs less than W^on_k( p ), nor
 // than W_mu^on_k( p ) [see intBoundLag], each lowered by its rounding
 const double base = budget - f_cf[ k + 1 ];
 double a , b;
 if( ! f_wctg.empty() ) {
  const double lev = base + f_wctg_eps;
  if( min_sum( z , f_wctg[ k ] , lev , a , b ) > lev )
   return( true );
  }
 if( ! f_wmu.empty() ) {
  const double lev = base + f_wmu_eps;
  if( min_sum( z , f_wmu[ k ] , lev , a , b ) > lev )
   return( true );
  }
 // nor than its continuation by the multipliers [see intBoundLag]
 return( f_lag_stop && ( f_lag_gb[ k ] < TUDPINF ) &&
         ( min_lin( z , f_lag_lin[ k ] ) + f_lag_gb[ k ] >
           budget + f_lag_tol ) );

 }  // end( ThermalUnitDPSolver::ctg_stop )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::lag_dist( const LagMin & m ,
                                    std::vector< double > & dv ,
                                    std::vector< const node * > & nx )
{
 // as dist() of build_bounds(), on the arcs of the bound of the run of
 // intBoundLag alone, backwards in the topological order
 const std::size_t NT = v_topo.size();
 dv.assign( NT , TUDPINF );
 nx.assign( NT , nullptr );
 dv[ NT - 1 ] = 0;

 // without labels, by the trees of dist() [see build_bounds()]: the bound
 // of the run [ h , k ) that shuts down at k >= h + 2 is
 // q^1_h - P_{ h + 1 } + P_{ k - 1 } + q^2_{ k - 1 } [see lag_run()],
 // finite only if the boxes of h + 1 , ... , k - 2 are not empty, i.e.,
 // for k - 1 <= kp[ h + 1 ]; the off node at k has in f_ton
 // f_cf[ k ] + its shut-down cost + P_{ k - 1 } + q^2_{ k - 1 } + its
 // distance, the on node at j in f_toff as in dist()
 const Index T = time_horizon;
 const bool tr = ! f_labelled;
 std::vector< Index > kp;
 double sig = 0 , hmax = 0;
 const double sutier = su_tier( std::max( min_down_time , Index( 1 ) ) +
                                ( su_layer_cost.empty() ? Index( 0 )
                                  : Index( su_layer_cost.size() - 1 ) ) );
 if( tr ) {
  f_ton.reset( T );
  f_toff.reset( T );
  kp.resize( T + 1 );
  kp[ T ] = T;
  for( Index t = T ; t-- > 0 ; )
   kp[ t ] = m.Pinf[ t + 1 ] == m.Pinf[ t ] ? kp[ t + 1 ] : t;
  const auto fin = []( double x ) { return( x < TUDPINF ? std::abs( x )
                                                       : 0.0 ); };
  for( Index t = 0 ; t < T ; ++t )
   sig += std::abs( const_term[ t ] + reactive_delta[ t ] ) +
          ( shutdown_costs.empty() ? 0 : std::abs( shutdown_costs[ t ] ) ) +
          fin( m.q[ 0 ][ t ] ) + fin( m.q[ 1 ][ t ] ) + fin( m.q[ 2 ][ t ] );
  }

 for( std::size_t k = NT - 1 ; k-- > 0 ; ) {
  node & nd = *v_topo[ k ];
  if( ! nd.fs )
   continue;
  const Index h = h_of_node( &nd );
  double best = TUDPINF;
  const node * bw = nullptr;
  auto arc = [ & ]( const node & w , double cost1 ) {
   double l = cost1;
   const Index kk = h_of_node( &w );
   if( nd.on && ( kk > h ) ) {
    const double r = lag_run( m , h , kk , &nd == &f_start , &w != &f_end );
    if( ! ( r < TUDPINF ) )
     return;
    l = ( f_labelled ? cost1 + f_cf[ kk ] - f_cf[ h ] : cost1 ) + r;
    }
   const double ht = ( &w == &f_end ) ? 0 : dv[ w.topo ];
   if( ( ht < TUDPINF ) && ( l + ht < best ) ) {
    best = l + ht;
    bw = &w;
    }
   };
  if( tr && ( &nd != &f_start ) ) {
   auto a = [ & ]( const ThermalUnitDPSolver::arc & x ) {
    arc( *x.tail , x.cost1 );
    };
   if( nd.on )
    dist_on( nd , h + 2 , m.q[ 1 ][ h ] < TUDPINF ? kp[ h + 1 ] + 1 : h + 1 ,
             dist_tol( sig , hmax ) , a );
   else
    dist_off( nd , a , [ & ]( double v , Index j ) {
     if( v < best ) {
      best = v;
      bw = &v_on_nodes[ v_on_at[ j ].front() ];
      }
     } );
   }
  else
   if( ! f_labelled )
    for( const auto & a : nd.v_arcs )
     arc( *a.tail , a.cost1 );
   else
    if( nd.on )
     on_heads( nd , arc );
    else
     off_heads( nd , arc );
  dv[ k ] = best;
  nx[ k ] = bw;

  // the node in its tree, if it is not the source
  if( ( ! tr ) || ( &nd == &f_start ) || ( ! ( best < TUDPINF ) ) )
   continue;
  if( nd.on ) {
   const double c = ( startup_costs.empty() ? 0 : startup_costs[ h ] ) +
                    sutier;
   if( c < TUDPINF )
    f_toff.set( h , c + best );
   }
  else
   if( ( h > 0 ) && ( m.q[ 2 ][ h - 1 ] < TUDPINF ) ) {
    hmax = std::max( hmax , std::abs( best ) );
    f_ton.set( h , f_cf[ h ] +
                   ( shutdown_costs.empty() ? 0 : shutdown_costs[ h ] ) +
                   m.P[ h - 1 ] + m.q[ 2 ][ h - 1 ] + best );
    }
  }

 }  // end( ThermalUnitDPSolver::lag_dist )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::lag_ascent( void )
{
 // the multipliers of the last run, or 0 if the horizon or the quadratic
 // term have changed since [see intBoundLag]
 const Index T = time_horizon;
 if( ( f_mu.u.size() != T + 1 ) || ( f_mu_quad != quad_term ) ) {
  f_mu.u.assign( T + 1 , 0 );
  f_mu.d.assign( T + 1 , 0 );
  }
 f_mu_quad = quad_term;

 // the ascent of the Base on the bound of s with the arcs of the bound of
 // the run alone, whose on-runs are those of its shortest path
 std::vector< double > dv;
 std::vector< const node * > nx;
 const auto oracle = [ & ]( const LagMin & cur ,
                            std::vector< LagRun > & runs ) {
  lag_dist( cur , dv , nx );
  for( const node * v = v_topo[ 0 ] ; v && ( v != &f_end ) ; ) {
   const node * w = nx[ v->topo ];
   if( ! w )
    break;
   const Index h = h_of_node( v ) , k = h_of_node( w );
   if( v->on && ( k > h ) )
    runs.push_back( { h , k , v == &f_start , w != &f_end } );
   v = w;
   }
  return( dv[ 0 ] );
  };
 lag_adagrad( f_mu , f_lag_steps , f_labelled , f_bscale , oracle , f_lag );

 }  // end( ThermalUnitDPSolver::lag_ascent )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::bound_search( void )
{
 if( stage < graph_OK )
  throw( std::logic_error(
    "ThermalUnitDPSolver::bound_search: graph not ready." ) );

 // the time of the bounds is taken only for the log
 const auto t0 = logging() ? std::chrono::steady_clock::now()
                           : std::chrono::steady_clock::time_point();
 build_reserve_discounts();
 build_bounds();
 if( logging() )
  f_bnd_time = std::chrono::duration< double >(
		std::chrono::steady_clock::now() - t0 ).count();

 f_on_exp = f_off_exp = f_bounded = f_reopen = f_ed_steps = 0;
 f_st_built = f_st_kept = f_st_peak = f_ndom = f_selected = f_narcs = 0;
 f_sdom = 0;

 // the bounds U' of the search, on the cost of the path [see the class
 // comment]: dblUpCutOff, the estimate, the schedule of the last run and
 // the best path on the costs kept
 auto & ub = f_inc_ub;
 ub[ eCutInc ] = ( f_use_cut && ( ! has_design ) &&
                   std::isfinite( f_up_cut ) ) ?
                 f_up_cut - reactive_value() : TUDPINF;
 ub[ eEstInc ] = f_est_lvl;
 ub[ ePrevInc ] = ( ( f_incumbent & 1 ) && f_prev_ok && ( ! f_labelled ) &&
                    ( ! has_design ) ) ?
                  schedule_cost( f_prev_P , f_prev_U , f_prev_M ) : TUDPINF;
 // the time of the runs kept is taken only for the log
 auto ta = logging() ? std::chrono::steady_clock::now()
                     : std::chrono::steady_clock::time_point();
 ub[ eStitchInc ] = ( ( f_incumbent & 2 ) && reusing() &&
                      ( ! f_arch.empty() ) ) ? stitched_cost() : TUDPINF;
 f_arch_time = 0;
 if( logging() )
  f_arch_time = std::chrono::duration< double >(
		 std::chrono::steady_clock::now() - ta ).count();

 // the search with the least of them, and again without it if it finds no
 // path within it, but for the cutoff, which then stops the run
 bool est = false;
 for( ; ; ) {
  inc_origin from = eNoInc;
  double u = TUDPINF;
  for( int o = 0 ; o < eNumInc ; ++o )
   if( ub[ o ] < u ) {
    u = ub[ o ];
    from = inc_origin( o );
    }
  if( ! f_inc_redo ) {
   f_inc_first = u;
   f_inc_from = from;
   }
  est = est || ( from == eEstInc );
  bound_run( u );
  if( ( from == eNoInc ) ||
      ( f_end.lab <= u + 1e-9 * ( 1 + std::abs( u ) + f_bscale ) ) )
   break;
  if( from == eCutInc ) {
   f_cut_off = true;
   break;
   }
  if( from == eEstInc )
   ++f_num_est_retries;
  ub[ from ] = TUDPINF;
  ++f_inc_redo;
  }
 if( est )
  ++f_num_est_limits;

 // what this search has found of the costs of the arcs [see intReuse]
 f_arch_exact = 0;
 if( logging() )
  ta = std::chrono::steady_clock::now();
 if( reusing() )
  make_archive();
 if( logging() )
  f_arch_time += std::chrono::duration< double >(
		  std::chrono::steady_clock::now() - ta ).count();

 close_path();

 stage = path_OK;  // all done: update stage

 }  // end( ThermalUnitDPSolver::bound_search )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::bound_run( double ub )
{
 // reset labels and predecessors for all nodes (except f_start, that will
 // always have lab == 0 and predecessor == nullptr), as in min_path()
 for( std::size_t k = 1 ; k < v_topo.size() ; ++k )
  init_node( *v_topo[ k ] );

 const Index T = time_horizon;
 std::vector< double > cost( T * f_E );

 // the index of a node in the topological order of min_path() [see
 // build_graph()]: s , the on nodes at 0 , the off nodes at 0 , ... , d
 const Index NT = Index( v_topo.size() );
 auto topo = [ & ]( const node * n ) -> Index { return( n->topo ); };

 auto node_of = [ & ]( Index k ) -> node & { return( *v_topo[ k ] ); };

 // h( v ) of the class comment
 auto heur = [ & ]( Index k ) -> double {
  if( ! k )
   return( f_hs );
  const node & n = *v_topo[ k ];
  return( n.on ? f_hon[ n.id ] : f_hoff[ n.id ] );
  };

 // U + epsilon of the class comment, U being the least of the label of
 // d and of the bound ub [see the class comment]
 auto level = [ & ]() -> double {
  const double u = std::min( f_end.lab , ub );
  return( u + 1e-9 * ( 1 + std::abs( u ) + f_bscale ) );
  };

 // solve the economic dispatches of an on node, stopped by the budget
 // [see EDSolver::set_bound()]; those of a node already solved with a
 // larger budget are still valid, as the arcs it has stopped cost more
 // (with labels, they are made again by the same sweep)
 std::vector< double > budget( NT , -TUDPINF );
 size_eds();
 auto solve_ed = [ & ]( node & nd , double b ) {
  const Index k = topo( &nd );
  if( budget[ k ] >= b ) {
   if( f_labelled )
    sweep_node( *f_ed , nd , budget[ k ] , cost , false );
   return;
   }
  const bool again = ( budget[ k ] > - TUDPINF );
  budget[ k ] = b;
  f_ed_steps += f_dom_on ? dom_sweep( *f_ed , nd , b , nd.lab , again , cost )
                         : sweep_node( *f_ed , nd , b , cost );
  };

 // the domination of the sweeps, whose states are those of this search
 // alone, with the tolerance of the comparisons of the search of M [see
 // intSweepDom], where it expands one node at a time
 f_dom_on = sweep_dominating();
 auto start_dom = [ & ]( double m ) {
  if( ! f_dom_on ) {
   f_rdom.clear();
   return;
   }
  f_darch.at.resize( T );
  f_darch.n.assign( T , 0 );
  f_darch.slack = dom_slack();
  f_darch.tol = f_darch.slack -
                2e-9 * ( 1 + f_bscale + m * double( T ) );
  f_rdom.assign( NT , -1 );
  f_ed->clear_slack();
  };

 // the scan of the arcs of a node, solved
 auto scan = [ & ]( node & nd ) {
  if( ! f_labelled )
   process_node( nd );
  else
   if( nd.on )
    relax_on( nd , f_ed->finite().size() , [ & ]( std::size_t p ) {
     const Index ix = f_ed->finite()[ p ];
     return( std::pair< Index , double >( ix , cost[ ix ] ) ); } );
   else
    relax_off( nd );
  };

 auto solve = [ & ]( node & nd ) {
  if( ! nd.on ) {
   ++f_off_exp;
   return;
   }
  solve_ed( nd , level() < TUDPINF ? level() - nd.lab : TUDPINF );
  ++f_on_exp;
  };

 if( f_bound_prune == 1 ) {
  // topological order: that of min_path(), skipping the nodes that are not
  // reached and those that the bound proves useless
  start_dom( 0 );
  auto visit = [ & ]( node & nd ) {
   if( ( ! nd.fs ) || ( nd.lab == TUDPINF ) )
    return;
   if( nd.lab + heur( topo( &nd ) ) > level() ) {
    ++f_bounded;
    return;
    }
   if( dominated( nd ) ) {
    ++f_ndom;
    return;
    }
   solve( nd );
   scan( nd );
   };

  for( Index k = 0 ; k + 1 < NT ; ++k )
   visit( node_of( k ) );
  f_rbud.swap( budget );
  }
 else {
  // the best-first search of strAStarScheme over the graph [see
  // SearchDomain], A* if there is one worker, with the termination of the
  // class comment: every node of Lambda( v ) + h( v ) <= U + epsilon is
  // expanded, U being the best label of d generated so far
  if( ! f_search )
   f_search = std::make_unique< Search >();
  Search & S = *f_search;
  S.dom.f_s = this;
  S.dom.f_cost = & S.cost;
  S.dom.f_budget = & S.budget;
  auto scheme = pbefs::astar_scheme( f_astar_scheme );
  long nw = 1;
  nw = workers();
  if( nw == 1 )
   scheme = pbefs::AStarScheme::astar;
  const bool par = ( scheme != pbefs::AStarScheme::astar );
  if( par ) {
   make_workers( nw );
   f_dom_on = false;  // the same result whatever the threads
   }
  ADS::ThreadPool * ex = par ? f_pool.get() : nullptr;
  S.dom.f_par = par;
  S.count.assign( std::size_t( nw ) , Search::Count() );
  S.made.assign( std::size_t( nw ) , 0 );
  S.dom.f_made = & S.made;
  S.budget.assign( NT , - TUDPINF );
  S.cost.resize( T * f_E );

  // M of the SearchDomain, the least that makes h( v ) + M ( T - t( v ) )
  // nonnegative at every node of a finite h( v )
  double m = std::max( f_m0 , 0.0 );
  if( f_m0 < 0 )
   for( Index k = 0 ; k + 1 < NT ; ++k ) {
    const double hv = heur( k );
    if( hv < 0 )
     m = std::max( m , - hv / double( T - node_of( k ).h ) );
    }
  S.dom.f_m = m;
  start_dom( m );
  S.dom.f_lab = f_dom_on ? & S.lab : nullptr;
  if( f_dom_on ) {
   S.lab.assign( NT , TUDPINF );
   S.lab[ 0 ] = 0;
   S.lamd.assign( NT , - TUDPINF );
   }

  // the costs compared exactly, as min_path() does, so that a tie is
  // one of costs equal to the last bit, on the scale of the costs of the
  // search, which M T enlarges
  pbefs::ParallelOptions opt;
  opt.tie_gap_abs = 1e-9 * ( 1 + f_bscale + m * double( T ) );
  opt.tie_gap_rel = 1e-9;
  opt.goal_at_generation = true;
  opt.cost_tolerance = 0;
  opt.threads = unsigned( nw );
  opt.batch = Search::batch_size;
  // the bound of the exhaustive termination, on the costs of the search,
  // above which the search finds no path [see the class comment]
  if( ub < TUDPINF )
   opt.upper_bound = ub + 1e-9 * ( 1 + std::abs( ub ) + f_bscale ) +
                     m * double( T );
  if( ( ! S.run ) || ( S.scheme != scheme ) || ( S.threads != opt.threads ) ||
      ( S.ex != ex ) ) {
   S.run.reset();
   S.run.emplace( scheme , S.dom , opt , ex );
   S.scheme = scheme;
   S.threads = opt.threads;
   S.ex = ex;
   S.gap = opt.tie_gap_abs;
   S.ub = opt.upper_bound;
   }
  else
   if( ( S.gap != opt.tie_gap_abs ) || ( S.ub != opt.upper_bound ) ) {
    // the tolerance of this unit, or another bound
    S.run->set_options( opt );
    S.gap = opt.tie_gap_abs;
    S.ub = opt.upper_bound;
    }
  const auto sol = S.run->search();
  f_rbud = S.budget;

  for( const auto & c : S.count ) {
   f_on_exp += c.on;
   f_off_exp += c.off;
   f_ed_steps += c.steps;
   }
  for( auto m : S.made )
   f_narcs += m;
  const auto & st = sol.stats;
  f_reopen += st.reexpanded;
  f_ndom += st.dominated;
  f_selected += st.expanded + st.dominated;
  const auto done = st.expanded - st.reexpanded + st.dominated;
  f_bounded += st.stored > done ? st.stored - done : 0;

  // the labels and the predecessors along the path, summed as process_node()
  // does; with labels, by the arcs of the last expansion of each node made
  // again [see SearchDomain]
  if( sol.solved() )
   for( std::size_t i = 1 ; i < sol.path.size() ; ++i ) {
    node & u = node_of( sol.path[ i - 1 ] );
    node & v = node_of( sol.path[ i ] );
    if( ! f_labelled ) {
     for( const auto & a : u.v_arcs )
      if( a.tail == &v ) {
       v.lab = u.lab + a.cost1 + a.cost2;
       v.pred = &u;
       break;
       }
     continue;
     }
    bool found = false;
    auto take = [ & ]( const node & w , double c1 , double c2 ) {
     if( found || ( &w != &v ) )
      return;
     v.lab = u.lab + c1 + c2;
     v.pred = &u;
     found = true;
     };
    if( u.on ) {
     sweep_node( *f_ed , u , S.budget[ sol.path[ i - 1 ] ] , S.cost , false );
     on_succ( u , *f_ed , S.cost , take );
     }
    else
     off_heads( u , [ & ]( const node & w , double c1 ) {
      take( w , c1 , 0.0 ); } );
    }
  }

 }  // end( ThermalUnitDPSolver::bound_run )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::make_archive( void )
{
 // the first arc of the on nodes, once per graph
 const std::size_t NT = v_topo.size();
 if( f_aoff.size() != NT + 1 ) {
  f_aoff.assign( NT + 1 , 0 );
  for( std::size_t k = 0 ; k < NT ; ++k )
   f_aoff[ k + 1 ] = f_aoff[ k ] +
                     ( v_topo[ k ]->on ? v_topo[ k ]->v_arcs.size() : 0 );
  }

 // the cost of the power of an arc of an on node expanded in the last
 // search is exact if finite; if not, it is not feasible if the node had
 // no budget, and not known if the budget has stopped it [see
 // EDSolver::set_bound()], or the domination of intSweepDom, i.e., if
 // its run ends after the last instant that a sweep with no budget of the
 // node has computed [see f_rdom]; the arc of an empty run costs 0
 Archive A;
 drift_prices( A.th );
 A.c2.assign( f_aoff[ NT ] , std::numeric_limits< double >::quiet_NaN() );
 for( std::size_t k = 0 ; k < NT ; ++k ) {
  const node & nd = *v_topo[ k ];
  if( ( ! nd.on ) || ( ! nd.fs ) )
   continue;
  const double b = k < f_rbud.size() ? f_rbud[ k ] : - TUDPINF;
  const long kd = k < f_rdom.size() ? f_rdom[ k ] : long( time_horizon );
  for( std::size_t i = 0 ; i < nd.v_arcs.size() ; ++i ) {
   const arc & a = nd.v_arcs[ i ];
   const bool empty = ( a.tail != &f_end ) && ( a.tail->h <= nd.h );
   const long last = ( a.tail == &f_end ) ? long( time_horizon ) - 1
                                          : long( a.tail->h ) - 1;
   if( ( ! empty ) && ( ( b == - TUDPINF ) ||
                        ( ( ! ( a.cost2 < TUDPINF ) ) &&
                          ( ( b < TUDPINF ) || ( last > kd ) ) ) ) )
    continue;
   A.c2[ f_aoff[ k ] + i ] = empty ? 0 : a.cost2;
   ++f_arch_exact;
   }
  }

 // h( v ) of the search, which bounds the cost of an arc from below by
 // h( v ) - h( w ) also where its economic dispatch is not known, h being
 // consistent [see archive_lb()]
 A.hk.resize( NT );
 A.hk[ 0 ] = f_hs;
 for( std::size_t k = 1 ; k + 1 < NT ; ++k ) {
  const node & nd = *v_topo[ k ];
  A.hk[ k ] = nd.on ? f_hon[ nd.id ] : f_hoff[ nd.id ];
  }
 A.hk[ NT - 1 ] = 0;

 f_arch.insert( f_arch.begin() , std::move( A ) );
 if( f_arch.size() > std::size_t( f_reuse ) )
  f_arch.resize( f_reuse );

 }  // end( ThermalUnitDPSolver::make_archive )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolver::run_lb( const node & nd , Index h ,
				    const node & w , double cost1 ,
				    bool lag ) const
{
 if( ! nd.on )
  return( cost1 );
 const Index k = h_of_node( &w );
 if( k <= h )  // the empty run of the arc ( s , 0 )
  return( cost1 );
 if( f_ninf[ k ] > f_ninf[ h ] )
  return( TUDPINF );
 // with labels the fixed costs of the run are in the economic dispatch,
 // not in cost1 [see on_heads()]
 const double c1 = f_labelled ? cost1 + f_cf[ k ] - f_cf[ h ] : cost1;
 double l = c1 + f_lbp[ k ] - f_lbp[ h ];
 // the Lagrangian bound of the run, lowered by its rounding [see
 // intBoundLag]
 if( lag ) {
  const double r = lag_run( f_lag , h , k , &nd == &f_start ,
			    &w != &f_end );
  if( ! ( r < TUDPINF ) )
   return( TUDPINF );
  l = std::max( l , c1 + r - 3 * f_lag.eta * double( k - h + 1 ) );
  }
 return( l );

 }  // end( ThermalUnitDPSolver::run_lb )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolver::archive_lb( const node & nd , const node & w ,
                                        std::size_t i , double cost1 ,
                                        double lb ) const
{
 // the cost of the power of the arc in each run kept, or where it is not
 // known its bound h( v ) - h( w ) - cost1 of the search of that run, h
 // being consistent, plus the least drift from its prices, lowered by the
 // rounding of the terms [see intReuse]
 constexpr double eps = std::numeric_limits< double >::epsilon();
 const Index k = ( &w == &f_end ) ? time_horizon : w.h;
 const bool init = ( &nd == &f_start );
 const bool stop = ( &w != &f_end ) && ( ! w.on );
 for( std::size_t j = 0 ; j < f_arch.size() ; ++j ) {
  const auto & A = f_arch[ j ];
  double c = A.c2[ i ];
  double r = 0;  // the rounding of the bound by h, if any
  if( std::isnan( c ) && ( ! A.hk.empty() ) ) {
   const double hv = A.hk[ nd.topo ];
   const double hw = A.hk[ w.topo ];
   if( hw < TUDPINF ) {
    if( ! ( hv < TUDPINF ) )
     return( TUDPINF );
    if( hv > - TUDPINF ) {
     c = hv - hw - cost1;
     r = 8 * eps * ( std::abs( hv ) + std::abs( hw ) + std::abs( cost1 ) );
     }
    }
   }
  if( std::isnan( c ) )
   continue;
  if( ! ( c < TUDPINF ) )
   return( TUDPINF );
  double mag;
  const double dl = drift_run( f_drift[ j ] , nd.h , k , init , stop ,
                               false , mag );
  if( ! ( dl < TUDPINF ) )
   return( TUDPINF );
  const double tau = 8 * eps * ( std::abs( c ) + mag ) + r;
  lb = std::max( lb , cost1 + c + dl - tau );
  }
 return( lb );

 }  // end( ThermalUnitDPSolver::archive_lb )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolver::stitched_cost( void ) const
{
 // the best path, in topological order, on the arcs whose cost of the power
 // the last run kept has found exactly, priced at the current fixed costs
 // plus that cost raised by the largest drift since then, and on those of
 // the off nodes, which have no power: the cost of a schedule or more
 const auto & A = f_arch.front();
 const auto & dr = f_drift.front();
 const std::size_t NT = v_topo.size();
 std::vector< double > lab( NT , TUDPINF );
 lab[ 0 ] = 0;
 for( std::size_t k = 0 ; k + 1 < NT ; ++k ) {
  const node & nd = *v_topo[ k ];
  if( ( ! ( lab[ k ] < TUDPINF ) ) || ( ! nd.fs ) )
   continue;
  for( std::size_t i = 0 ; i < nd.v_arcs.size() ; ++i ) {
   const arc & a = nd.v_arcs[ i ];
   const node & w = *a.tail;
   double c = a.cost1;
   if( nd.on ) {
    const double c2 = A.c2[ f_aoff[ k ] + i ];
    if( ! ( std::abs( c2 ) < TUDPINF ) )  // NaN, or not feasible
     continue;
    const Index kk = ( &w == &f_end ) ? time_horizon : w.h;
    double mag;
    const double du = drift_run( dr , nd.h , kk , &nd == &f_start ,
                                 ( &w != &f_end ) && ( ! w.on ) , true ,
                                 mag );
    if( ! ( du < TUDPINF ) )
     continue;
    c += c2 + du + 8 * std::numeric_limits< double >::epsilon() *
                   ( std::abs( c2 ) + mag );
    }
   if( lab[ k ] + c < lab[ w.topo ] )
    lab[ w.topo ] = lab[ k ] + c;
   }
  }
 return( lab[ NT - 1 ] );

 }  // end( ThermalUnitDPSolver::stitched_cost )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::min_path( void )
{
 if( stage < edps_OK )
  throw( std::logic_error(
   "ThermalUnitDPSolver::min_path: graph and/or EDPs not ready." ) );

 // reset labels and predecessors for all nodes (except f_start, that will
 // always have lab == 0 and predecessor == nullptr)

 for( std::size_t k = 1 ; k < v_topo.size() ; ++k )
  init_node( *v_topo[ k ] );

 // now run the shortest path, exploiting the fact that the graph is
 // acyclic and therefore the order s, i = 0, 1, ..., n - 1 for both
 // ON and OFF node is correct [see build_graph()]

 for( std::size_t k = 0 ; k + 1 < v_topo.size() ; ++k )
  if( dominated( *v_topo[ k ] ) )
   ++f_ndom;
  else
   process_node( *v_topo[ k ] );

 close_path();

 stage = path_OK;  // all done: update stage

 }  // end( ThermalUnitDPSolver::min_path )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::lazy_path( void )
{
 if( stage < graph_OK )
  throw( std::logic_error(
   "ThermalUnitDPSolver::lazy_path: graph not ready." ) );

 build_reserve_discounts();

 for( std::size_t k = 1 ; k < v_topo.size() ; ++k )
  init_node( *v_topo[ k ] );

 f_on_exp = f_off_exp = f_bounded = f_reopen = f_ed_steps = 0;
 f_st_built = f_st_kept = f_st_peak = f_ndom = f_narcs = 0;

 // the shortest path in the topological order, as in min_path(), where the
 // economic dispatches of an on node are solved when it is scanned, and
 // only if it is reached and not dominated: the on nodes of a unit with
 // labels are those that the labels reach, regardless of the power, and
 // many of them are not reached by a path. The labels of the on nodes of
 // an instant are final when the first of them is scanned, hence the ones
 // to be solved are known then, and they are solved by the workers, if
 // there are more than one, before they are scanned (a wavefront over the
 // instants), which gives the same path as one at a time
 const long nw = workers();
 if( nw > 1 )
  make_workers( nw );
 size_eds();
 // the arcs of an on node, which are not stored, are made out of the costs
 // of its sweep [see on_succ()] right after it, or out of the copy that a
 // worker keeps of them in the slot of the node in its instant
 std::vector< double > cost( time_horizon * f_E );
 auto scan = [ & ]( node & nd ) {
  relax_on( nd , f_ed->finite().size() , [ & ]( std::size_t p ) {
   const Index ix = f_ed->finite()[ p ];
   return( std::pair< Index , double >( ix , cost[ ix ] ) ); } );
  };
 if( f_start.fs ) {
  if( f_start.on ) {
   f_ed_steps += solve_node( *f_ed , f_start , cost );
   ++f_on_exp;
   scan( f_start );
   }
  else {
   ++f_off_exp;
   relax_off( f_start );
   }
  }

 std::vector< node * > grp;
 for( Index i = 0 ; i < time_horizon ; ++i ) {
  grp.clear();
  for( auto q : v_on_at[ i ] ) {
   node & nd = v_on_nodes[ q ];
   if( ( ! nd.fs ) || ( nd.lab == TUDPINF ) )
    continue;
   if( dominated( nd ) )
    ++f_ndom;
   else
    grp.push_back( & nd );
   }
  // the labels of the instant are final, hence solving a node and then
  // scanning it gives the labels of solving them all and then scanning
  // them, in the same order
  if( ( nw > 1 ) && ( grp.size() > 1 ) ) {
   if( f_slot.size() < grp.size() )
    f_slot.resize( grp.size() );
   parallel_eds( grp.size() , std::min< long >( nw , long( grp.size() ) ) ,
		 [ & grp ]( std::size_t g ) { return( grp[ g ] ); } ,
		 [ this ]( std::size_t g , std::size_t w ) {
		  auto & sl = f_slot[ g ];
		  const auto & c = f_tcost[ w ];
		  sl.clear();
		  for( auto ix : f_wed[ w ]->finite() )
		   sl.emplace_back( ix , c[ ix ] );
		  } );
   for( std::size_t g = 0 ; g < grp.size() ; ++g ) {
    const auto & sl = f_slot[ g ];
    relax_on( *grp[ g ] , sl.size() ,
	      [ & sl ]( std::size_t p ) { return( sl[ p ] ); } );
    }
   }
  else
   for( auto nd : grp ) {
    f_ed_steps += solve_node( *f_ed , *nd , cost );
    scan( *nd );
    }
  f_on_exp += grp.size();

  for( Index e = 0 ; e < f_E ; ++e ) {
   node & nd = v_off_nodes[ i * f_E + e ];
   if( ( ! nd.fs ) || ( nd.lab == TUDPINF ) )
    continue;
   ++f_off_exp;
   relax_off( nd );
   }
  }
 if( nw > 1 )
  for( auto st : f_tsteps )
   f_ed_steps += st;

 close_path();

 stage = path_OK;  // all done: update stage

 }  // end( ThermalUnitDPSolver::lazy_path )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::close_path( void )
{
 // the reactive power and the design decision [see design_value()]; a
 // unit that has to be built and cannot has no path
 f_end.lab = design_value( f_end.lab );
 if( has_design && f_must_build && ( ! design_on ) )
  f_end.pred = nullptr;

 }  // end( ThermalUnitDPSolver::close_path )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::pool_restore( void )
{
 for( auto it = v_pool_pred.rbegin() ; it != v_pool_pred.rend() ; ++it )
  it->first->pred = it->second;
 v_pool_pred.clear();

 }  // end( ThermalUnitDPSolver::pool_restore )

/*--------------------------------------------------------------------------*/

template< bool Succ >
void ThermalUnitDPSolver::back_costs( void )
{
 const auto n = v_topo.size();
 auto & back = f_back;
 back.assign( n , TUDPINF );
 if( Succ )
  v_pool_succ.assign( n , nullptr );
 back[ n - 1 ] = 0;
 for( std::size_t k = n - 1 ; k-- > 0 ; ) {
  const node & nd = *v_topo[ k ];
  for( const auto & a : nd.v_arcs ) {
   const auto b = back[ a.tail->topo ];
   if( b >= TUDPINF )
    continue;
   const auto c = a.cost1 + a.cost2 + b;
   if( c < back[ k ] ) {
    back[ k ] = c;
    if( Succ )
     v_pool_succ[ k ] = a.tail;
    }
   }
  }
 }  // end( ThermalUnitDPSolver::back_costs )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolver::backward_pass( void )
{
 if( ( ! f_path_ok ) || f_run_bounded || f_lazy || f_labelled ||
     has_design || v_topo.empty() )
  return( TUDPINF );

 back_costs< false >();
 return( f_back[ 0 ] );

 }  // end( ThermalUnitDPSolver::backward_pass )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::pool_build( void )
{
 // the least cost from each node to d, backward in the topological order,
 // and the successor that gives it
 const auto n = v_topo.size();
 back_costs< true >();
 const auto & back = f_back;

 // the arcs whose reduced cost is within the tolerances, f_end.lab being
 // the optimal value plus the reactive term, which is the same for all the
 // schedules [see design_value()]
 const double zs = back[ 0 ];
 const double lb = f_end.lab;
 v_pool_arcs.clear();
 v_pool_used.resize( n );
 for( std::size_t k = 0 ; k + 1 < n ; ++k ) {
  const node & nd = *v_topo[ k ];
  v_pool_used[ k ].assign( nd.v_arcs.size() , 0 );
  if( nd.lab >= TUDPINF )
   continue;
  for( Index i = 0 ; i < nd.v_arcs.size() ; ++i ) {
   const auto & a = nd.v_arcs[ i ];
   const auto b = back[ a.tail->topo ];
   if( b >= TUDPINF )
    continue;
   const double rc = std::max( nd.lab + a.cost1 + a.cost2 + b - zs ,
                               double( 0 ) );
   const double v = lb + rc;
   if( ( rc <= f_aacc_sol ) &&
       ( rc <= f_racc_sol * std::max( { std::abs( v ) , std::abs( lb ) ,
                                        double( 1 ) } ) ) )
    v_pool_arcs.emplace_back( rc , v_topo[ k ] , i );
   }
  }
 std::stable_sort( v_pool_arcs.begin() , v_pool_arcs.end() ,
                   []( const auto & a , const auto & b ) {
                    return( std::get< 0 >( a ) < std::get< 0 >( b ) );
                    } );

 // the arcs of the optimal schedule are in the pool already
 for( const node * m = &f_end ; m->pred ; m = m->pred ) {
  const auto & fs = m->pred->v_arcs;
  for( Index i = 0 ; i < fs.size() ; ++i )
   if( fs[ i ].tail == m ) {
    v_pool_used[ m->pred->topo ][ i ] = 1;
    break;
    }
  }

 f_pool_next = 0;
 f_pool_built = true;

 }  // end( ThermalUnitDPSolver::pool_build )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolver::commitment_reduced_costs(
					     std::vector< double > & rc ) const
{
 const std::size_t NT = v_topo.size();
 const Index T = time_horizon;
 if( ( ! f_path_ok ) || f_lazy || f_labelled || f_cut_off || ( NT < 2 ) ||
     ( ! ( f_end.lab < TUDPINF ) ) || ( f_fix_u.size() != T ) )
  return( false );
 const bool bnd = f_run_bounded;
 if( bnd && ( ( f_rbud.size() != NT ) || ( f_lbp.size() != T + 1 ) ||
              ( f_ninf.size() != T + 1 ) ) )
  return( false );
 // h( v ) of the search by bounds
 auto hof = [ & ]( const node & n ) -> double {
  if( &n == &f_end )
   return( 0 );
  if( &n == &f_start )
   return( f_hs );
  return( n.on ? f_hon[ n.id ] : f_hoff[ n.id ] );
  };

 // the cost of an arc: exact after a full pass; after a search by bounds,
 // exact if the economic dispatch of its on node has given it [see
 // make_archive()] and not stopped by the domination of intSweepDom,
 // otherwise the bound of its run [see run_lb()], or
 // h( v ) - h( w ) of the search, h being consistent, if larger
 constexpr double eps = std::numeric_limits< double >::epsilon();
 auto cost = [ & ]( const node & nd , const arc & a ) -> double {
  if( ( ! bnd ) || ( ! nd.on ) )
   return( a.cost1 + a.cost2 );
  if( h_of_node( a.tail ) <= nd.h )  // the empty run of the arc ( s , 0 )
   return( a.cost1 );
  const double bk = f_rbud[ nd.topo ];
  // an infinite arc of a node with no budget is infeasible, unless the
  // domination of intSweepDom has stopped its sweep before the last
  // instant of its run [see f_rdom]
  const long kd = nd.topo < f_rdom.size() ? f_rdom[ nd.topo ] : long( T );
  const long last = ( a.tail == &f_end ) ? long( T ) - 1
                                         : long( a.tail->h ) - 1;
  if( ( bk > - TUDPINF ) &&
      ( ( a.cost2 < TUDPINF ) || ( ( bk == TUDPINF ) && ( last <= kd ) ) ) )
   return( a.cost1 + a.cost2 );
  double l = run_lb( nd , nd.h , *a.tail , a.cost1 , f_run_lag );
  if( ! ( l < TUDPINF ) )
   return( l );
  const double hv = hof( nd ) , hw = hof( *a.tail );
  if( ( hv < TUDPINF ) && ( hw < TUDPINF ) && ( hv > - TUDPINF ) )
   l = std::max( l , hv - hw - 8 * eps * ( std::abs( hv ) +
                                           std::abs( hw ) ) );
  return( l );
  };

 // the least costs to d, raised to h( v ) of the search by bounds, and from
 // s, both in the topological order
 std::vector< double > bet( NT , TUDPINF );
 bet[ NT - 1 ] = 0;
 for( std::size_t k = NT - 1 ; k-- > 0 ; ) {
  const node & nd = *v_topo[ k ];
  for( const auto & a : nd.v_arcs ) {
   const double bw = bet[ a.tail->topo ];
   if( bw < TUDPINF )
    bet[ k ] = std::min( bet[ k ] , cost( nd , a ) + bw );
   }
  if( bnd ) {
   const double hv = k ? ( nd.on ? f_hon[ nd.id ] : f_hoff[ nd.id ] )
                       : f_hs;
   if( bet[ k ] < TUDPINF )
    bet[ k ] = std::max( bet[ k ] , hv );
   }
  }
 std::vector< double > lam( NT , TUDPINF );
 lam[ 0 ] = 0;
 for( std::size_t k = 0 ; k + 1 < NT ; ++k ) {
  const node & nd = *v_topo[ k ];
  if( ! ( lam[ k ] < TUDPINF ) )
   continue;
  for( const auto & a : nd.v_arcs ) {
   const double l = lam[ k ] + cost( nd , a );
   if( l < lam[ a.tail->topo ] )
    lam[ a.tail->topo ] = l;
   }
  }

 // z^*: the least cost of a schedule, f_raw_value of the search by bounds
 const double zs = bnd ? f_raw_value : bet[ 0 ];
 if( ! ( zs < TUDPINF ) )
  return( false );

 // for each tail, the least cost of a path through one of its arcs that
 // covers t, by the suffix minima over the instants of their heads, and
 // the least of them over the tails of each state
 std::vector< double > best[ 2 ] = { std::vector< double >( T , TUDPINF ) ,
                                     std::vector< double >( T , TUDPINF ) };
 std::vector< double > M( T + 1 );
 for( std::size_t k = 0 ; k + 1 < NT ; ++k ) {
  const node & nd = *v_topo[ k ];
  if( ( ! ( lam[ k ] < TUDPINF ) ) || nd.v_arcs.empty() )
   continue;
  const Index h = nd.h;
  std::fill( M.begin() + h , M.end() , TUDPINF );
  for( const auto & a : nd.v_arcs ) {
   const Index kk = h_of_node( a.tail );
   const double bw = bet[ a.tail->topo ];
   if( ( kk <= h ) || ( ! ( bw < TUDPINF ) ) )
    continue;
   const double c = lam[ k ] + cost( nd , a ) + bw;
   if( c < M[ kk ] )
    M[ kk ] = c;
   }
  auto & B = best[ nd.on ? 1 : 0 ];
  double run = TUDPINF;
  for( Index kk = T ; kk > h ; --kk ) {
   run = std::min( run , M[ kk ] );
   if( run < B[ kk - 1 ] )
    B[ kk - 1 ] = run;
   }
  }

 rc.resize( T );
 for( Index t = 0 ; t < T ; ++t ) {
  if( f_fix_u[ t ] >= 0 ) {
   rc[ t ] = std::numeric_limits< double >::quiet_NaN();
   continue;
   }
  double d0 = best[ 0 ][ t ] < TUDPINF ?
              std::max( best[ 0 ][ t ] - zs , 0.0 ) : TUDPINF;
  double d1 = best[ 1 ][ t ] < TUDPINF ?
              std::max( best[ 1 ][ t ] - zs , 0.0 ) : TUDPINF;
  unit_penalties( zs , d0 , d1 );
  // one of the two is 0, the other one may be +INF
  rc[ t ] = d0 < TUDPINF ? d1 - d0 : - TUDPINF;
  }
 return( true );

 }  // end( ThermalUnitDPSolver::commitment_reduced_costs )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::get_var_solution( Configuration * solc )
{
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error(
   classname() + "::get_var_solution: unable to lock the Block." ) );

 // the lock is released however the method ends, a throw included
 WriteUnlock unlock{ owned ? nullptr : f_Block , f_id };

 // the schedule, and 0 in the place of each reduced cost
 ThermalUnitDPSolverBase::get_var_solution( solc );

 auto u = static_cast< ThermalUnitBlock * >( f_Block )->get_commitment( 0 );
 if( ( ! u ) || ( time_horizon == 0 ) )
  return;
 // whether some u_t has a place, which already holds 0
 bool place = false;
 for( Index t = 0 ; ( ! place ) && ( t < time_horizon ) ; ++t )
  place = write_reduced_cost( u[ t ] , 0 );
 std::vector< double > rc;
 if( ( ! place ) || ( ! commitment_reduced_costs( rc ) ) )
  return;
 for( Index t = 0 ; t < time_horizon ; ++t )
  if( ! std::isnan( rc[ t ] ) )
   write_reduced_cost( u[ t ] , rc[ t ] );

 }  // end( ThermalUnitDPSolver::get_var_solution )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolver::new_var_solution( void )
{
 std::lock_guard< Solver > guard( *this );

 if( ( stage != sol_OK ) || ( ! f_end.pred ) || f_run_bounded || f_lazy ||
     f_labelled || has_design || ( f_pool_sols >= f_max_sol ) )
  return( false );

 if( ! f_pool_built )
  pool_build();

 while( f_pool_next < v_pool_arcs.size() ) {
  const auto [ rc , u , i ] = v_pool_arcs[ f_pool_next++ ];
  if( v_pool_used[ u->topo ][ i ] )
   continue;

  // the shortest path to u, the arc ( u , v ) and the least cost path from
  // v to d, written in the predecessors that compute_solutions() follows
  pool_restore();
  node * v = u->v_arcs[ i ].tail;
  v_pool_pred.emplace_back( v , v->pred );
  v->pred = u;
  for( node * w = v ; w != &f_end ; ) {
   node * s = v_pool_succ[ w->topo ];
   v_pool_pred.emplace_back( s , s->pred );
   s->pred = w;
   w = s;
   }

  // all its arcs are in the pool now
  for( const node * m = &f_end ; m->pred ; m = m->pred ) {
   const auto & fs = m->pred->v_arcs;
   for( Index j = 0 ; j < fs.size() ; ++j )
    if( fs[ j ].tail == m ) {
     v_pool_used[ m->pred->topo ][ j ] = 1;
     break;
     }
   }

  f_pool_val = f_end.lab + rc;
  ++f_pool_sols;
  stage = path_OK;
  compute_solutions();
  return( true );
  }

 return( false );

 }  // end( ThermalUnitDPSolver::new_var_solution )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::compute_solutions( void )
{
 if( stage < path_OK )
  throw( std::logic_error(
   "ThermalUnitDPSolver::compute_solutions: graph and/or path not ready." ) );

 std::fill( P.begin() , P.end() , 0 );
 std::fill( U.begin() , U.end() , false );
 std::fill( U_lab.begin() , U_lab.end() , 0 );
 std::fill( U_move.begin() , U_move.end() , -1 );

 Index k = time_horizon;
 auto n = f_end.pred;
 const node * succ = &f_end;  // the head of the current arc ( n , succ )

 if( ! n ) {        // no path to the destination: the fixings made the
  stage = sol_OK;   // problem unfeasible, there is no solution to compute
  return;
  }

 // compute the solution by visiting the optimal path backward from f_end;
 // the sweep of each on-run of the path is done again, once, by the one ED
 // solver up to the end of the run, keeping the value functions (or the
 // states) of its instants, from which it then recovers the dispatch [see
 // EDSolver::set_last()]
 size_eds();
 std::vector< double > cost( time_horizon * f_E );

 do {
  Index h = h_of_node( n );  // the current arc is ( h , k )
  if( n->on && k ) {
   // n is ON( h ), or the source (if h == 0) that works as an ON node
   // the power and commitment variables of this arc are these with index
   // h, ..., k - 1, comprised if n == f_start (this is why h_of_node()
   // returns 0 for it); however, one has to explicitly avoid the special
   // case of the "empty" arc ( s , 0 ) that has no power and commitment
   // variables
   // get optimal values of power variables out of the EDSolver
   f_ed->set_start( h , n->elab , n->lo , n->hi );
   f_ed->set_last( k - 1 );
   f_ed->compute_costs( cost );
   f_ed->compute_power_variables( k - 1 , succ->elab , P );
   for( Index i = h ; i < k ; )  // set all commitment variables to true
    U[ i++ ] = true;
   }
  // else n is OFF( h ), or the source (if h == 0) that works as an OFF
  // node: P[ i ] = U[ i ] = 0 for i = h, ..., k - 1, but these already
  // have those values

  k = h;        // the previous beginning will be the end
  succ = n;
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

 P.resize( time_horizon );
 U.resize( time_horizon );
 U_lab.assign( time_horizon , 0 );
 U_move.assign( time_horizon , -1 );
 stage = start;
 f_path_ok = false;
 if( f_ed )
  f_ed->clear_slack();
 for( auto & e : f_wed )
  e->clear_slack();

 }  // end( ThermalUnitDPSolver::load_parameters )

/*--------------------------------------------------------------------------*/

Solver::OFValue ThermalUnitDPSolver::get_lb( void )
{
 // the run stopped at the cutoff proves only that [see intUseCutOff]
 const double v = f_cut_off ? std::min( f_end.lab , f_up_cut ) : f_end.lab;
 if( ! ( v < TUDPINF ) )
  return( v );
 std::vector< double > s( time_horizon , 0.0 );
 if( f_ed )
  f_ed->add_slack( s );
 for( const auto & e : f_wed )
  e->add_slack( s );
 double err = 0;
 for( const auto x : s )
  err += x;
 return( v - err );

 }  // end( ThermalUnitDPSolver::get_lb )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::invalidate( change_kind what )
{
 // the cost of building the unit only changes the value of the path, which
 // is that of the unit built [see close_path()]
 if( what == eDesign ) {
  if( stage >= path_OK )
   f_end.lab = design_value( f_raw_value );
  return;
  }

 // the costs of the power only enter the economic dispatches, the fixed
 // costs also the fixed part of the arcs stored by a unit without labels
 // [see price_arcs()], everything else the graph [see build_graph()]
 if( ( what == eCosts ) || ( what == eFixedCosts ) ) {
  if( stage > graph_OK )
   stage = graph_OK;
  if( ( what == eFixedCosts ) && ( stage != start ) && ( ! f_labelled ) )
   f_reprice = true;
  // h( v ) of the runs kept bounds their arcs with the fixed costs they had
  if( what == eFixedCosts )
   for( auto & A : f_arch )
    A.hk.clear();
  }
 else
  stage = start;

 }  // end( ThermalUnitDPSolver::invalidate )

/*--------------------------------------------------------------------------*/

/*------------ METHODS OF ThermalUnitDPSolver::EDSolver --------------------*/
/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolver::EDSolver::dom_step( const PQFun & z , double zmin ,
                                              Index k )
{
 // a state g_{w,k} = z_w + off_w dominates g_{h,k} = z + f_dom_off if its
 // domain contains that of z, if every shut-down after k of the run from
 // h is one of the run of w and if z_w + off_w <= z + f_dom_off + tol on
 // the domain of z [see intSweepDom]; the least value and the ends of the
 // domains go first, as a necessary condition
 if( z.empty() )
  return( false );
 auto & A = *f_dom;
 auto & L = A.at[ k ];
 const std::size_t n = A.n[ k ];
 const double lo = z.front().left;
 const double hi = z.back().right;
 const double gmin = zmin + f_dom_off;
 const Index reach = std::max( k + 1 , f_dom_first );
 for( std::size_t j = 0 ; j < n ; ++j ) {
  const DomState & w = L[ j ];
  if( ( w.owner == f_dom_owner ) || ( w.first > reach ) ||
      ( w.lo > lo + 1e-12 ) || ( w.hi < hi - 1e-12 ) ||
      ( w.zmin + w.off > gmin + A.tol ) )
   continue;
  if( ! ThermalUnitDPSolverBase::is_dominated_by( z , w.z ,
                                                  A.tol + f_dom_off - w.off ) )
   continue;
  // the error within the slack of dblDomEps, if any [see get_lb()]
  if( A.slack > 0 ) {
   const double ex = ThermalUnitDPSolverBase::max_excess( z , w.z ) +
                     w.off - f_dom_off;
   if( ex > 0 ) {
    if( f_slack.size() < f_solver->time_horizon )
     f_slack.resize( f_solver->time_horizon , 0.0 );
    f_slack[ k ] = std::max( f_slack[ k ] , ex );
    }
   }
  f_dom_stop = k;
  return( true );
  }

 // not dominated: the state of the run at k
 if( n == L.size() )
  L.emplace_back();
 DomState & d = L[ n ];
 d.z.assign( z.begin() , z.end() );
 d.off = f_dom_off;
 d.lo = lo;
 d.hi = hi;
 d.zmin = zmin;
 d.first = f_dom_first;
 d.owner = f_dom_owner;
 ++A.n[ k ];
 return( false );

 }  // end( ThermalUnitDPSolver::EDSolver::dom_step )

/*--------------------------------------------------------------------------*/
/*----------- METHODS OF ThermalUnitDPSolver::DPEDSolver -------------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::DPEDSolver::resize( void )
{
 const Index time_horizon = f_solver->time_horizon;

 // the value function z_{h,k} has at most 2 ( k - h ) + 1 pieces, since
 // each step of the recursion adds at most 2 of them to those of z_{h,k-1}
 // (one in case 1, where the piece of the minimum of z_{h,k-1} is visited
 // a second time, and one in case 2), hence at most 2 ( T - h ) for all the
 // k of a run from h. The two halves of coeffs[] in which the recursion
 // ping-pongs [see compute_costs()] then take 4 ( T - h ) entries, those
 // of m[], with one endpoint more per function, 4 ( T - h ) + 2, which
 // are the most for h = 0: buffers sized so serve the runs from every
 // instant. The reserve term enters only compute_costs_reserve(), which
 // carries its value functions as PQFun, hence it does not count here
 #if( COMPUTE_DUALS )
  Index coeffsize = time_horizon * time_horizon;
 #else
  Index coeffsize = 4 * time_horizon;
 #endif
 if( coeffsize != coeffs.size() ) {
  coeffs.resize( coeffsize );
  #if( COMPUTE_DUALS )
   m.resize( coeffsize + time_horizon );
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
 if( f_solver->f_rewarded ) {
  compute_costs_reserve( costs );
  return;
  }

 Index k = f_h;

 // the stop by the cost-to-go of build_ramp_ctg() [see
 // compute_costs_reserve()], with z_{h,k} given by its pieces in m[] and
 // coeffs[]
 PQFun zw;
 const auto zfun = [ & ]( Index bm , Index bt , Index np ) -> const PQFun & {
  zw.clear();
  for( Index i = 0 ; i < np ; ++i )
   zw.push_back( { coeffs[ bt + i ].alfa , coeffs[ bt + i ].beta ,
                   coeffs[ bt + i ].gamma , m[ bm + i ] , m[ bm + i + 1 ] } );
  return( zw );
  };
 const auto wstop = [ & ]( Index bm , Index bt , Index np , Index kk ) {
  if( f_solver->f_wctg.empty() && ( ! f_solver->f_lag_stop ) )
   return( false );
  return( f_solver->ctg_stop( zfun( bm , bt , np ) , kk , f_bnd_budget ) );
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
  f_steps = 0;
  return;
  }

 #if ( COMPUTE_DUALS )
  Index mcnt = 2;
  Index coeffcnt = 1;
  v[ k ] = 0;
  pos[ k ].begm = 0;
  pos[ k ].begt = 0;
 #else
  // the two halves of coeffs[] start at 0 and at 2 ( T - h ), those of
  // m[] at 0 and at 2 ( T - h ) + 1 [see resize()]
  const Index half = 2 * ( time_horizon - f_h );
  Index coeffcnt = half;
  // next free position in coeffs[]
  Index mcnt = half + 1;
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
  if( f_bnd_g && ( k < time_horizon - 1 ) && ( k < f_last ) &&
      ( ( coeffs[ 0 ].alfa * unc_p[ k ] * unc_p[ k ] +
	  coeffs[ 0 ].beta * unc_p[ k ] + f_bnd_g[ k ] >
	  f_bnd_budget ) || wstop( 0 , 0 , 1 , k ) ) ) {
   for( Index kk = k + 1 ; kk < time_horizon ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }

  // the domination of set_dom(), with z_{h,h} given by its piece
  if( f_dom && ( k < time_horizon - 1 ) && ( k < f_last ) &&
      dom_step( zfun( 0 , 0 , 1 ) , coeffs[ 0 ].alfa * unc_p[ k ] *
                unc_p[ k ] + coeffs[ 0 ].beta * unc_p[ k ] +
                coeffs[ 0 ].gamma , k ) ) {
   for( Index kk = k + 1 ; kk < time_horizon ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }
  }

 // outermost loop - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 for( ; ++k <= f_last ; ) {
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
  if( f_bnd_g || f_dom )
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
   coeffcnt = nextk * half;
   mcnt = nextk * ( half + 1 );
  #endif

  costs[ k ] = coeffs[ q ].alfa * con_p[ k ] * con_p[ k ] +
               coeffs[ q ].beta * con_p[ k ] + coeffs[ q ].gamma;
  // a shut-down cap below the domain: the run cannot close at k
  if( ( k < time_horizon - 1 ) &&
      ( bound_down[ k + 1 ] < lo_k - f_solver->eps ) )
   costs[ k ] = TUDPINF;

  // the bound of set_bound(), with the minimum of z_{h,k} at unc_p[ k ]
  f_steps = k - f_h + 1;
  if( f_bnd_g && ( k < time_horizon - 1 ) && ( k < f_last ) ) {
   const auto & cu = coeffs[ q + ( qu - qm ) ];
   if( ( cu.alfa * unc_p[ k ] * unc_p[ k ] + cu.beta * unc_p[ k ] +
	 cu.gamma + f_bnd_g[ k ] > f_bnd_budget ) ||
       wstop( zbm , zbt , znp , k ) ) {
    for( Index kk = k + 1 ; kk < time_horizon ; ++kk )
     costs[ kk ] = TUDPINF;
    return;
    }
   }

  // the domination of set_dom(), with the minimum of z_{h,k} at unc_p[ k ]
  if( f_dom && ( k < time_horizon - 1 ) && ( k < f_last ) ) {
   const auto & cu = coeffs[ q + ( qu - qm ) ];
   if( dom_step( zfun( zbm , zbt , znp ) , cu.alfa * unc_p[ k ] * unc_p[ k ] +
                 cu.beta * unc_p[ k ] + cu.gamma , k ) ) {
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
// residual-ramp transition (the reserve reward under the residual band
// min(A_t(p), B(p-q)) is folded INTO the minimisation).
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
 f_zlast = -1;  // no value function kept yet [see set_last()]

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
  f_steps = 0;
  return;
  }

 // the stop by the cost-to-go of build_ramp_ctg(): no completion of the
 // power p at k costs less than W^on_k( p )
 const auto wstop = [ & ]( const PQFun & zz , Index k ) {
  return( S->ctg_stop( zz , k , f_bnd_budget ) );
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

  // the value functions for compute_power_variables() [see set_last()]
  if( f_keep ) {
   if( f_Z.size() < T )
    f_Z.resize( T );
   f_Z[ h ] = z;
   f_zh = h;
   f_zlast = long( h );
   }

  // the bound of set_bound(), with the minimum of z_{h,h}
  f_steps = 1;
  if( f_bnd_g && ( h < T - 1 ) && ( h < f_last ) &&
      ( ( uu.first + f_bnd_g[ h ] > f_bnd_budget ) ||
        wstop( z , h ) ) ) {
   for( Index kk = h + 1 ; kk < T ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }

  // the domination of set_dom()
  if( f_dom && ( h < T - 1 ) && ( h < f_last ) &&
      dom_step( z , uu.first , h ) ) {
   for( Index kk = h + 1 ; kk < T ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }
  }

 // forward sweep k = h+1 .. T-1- - - - - - - - - - - - - - - - - - - - - - -
 for( Index k = h + 1 ; k <= f_last ; ++k ) {
  const double plo = z.front().left , phi = z.back().right;
  const double lo_k = std::max( min_power[ k ] , plo - drd[ k ] );
  const double hi_k = std::min( max_power[ k ] , phi + dru[ k ] );

  // interior transition into k (capacity cap = max_power): fold the full
  // residual-ramp reward via sliding_min_corr, then add the energy f^k
  PQFun zk;
  S->sliding_min_corr( f_scr , z , dru[ k ] , drd[ k ] , lo_k , hi_k , k ,
                       zk , -1.0 );
  S->add_quadratic( zk , quad[ k ] , lin[ k ] , 0.0 );
  if( f_keep && ( ! zk.empty() ) ) {
   f_Z[ k ] = zk;
   f_zlast = long( k );
   }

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
     S->sliding_min_corr( f_scr , z , dru[ k ] , drd[ k ] , lo_k , shi , k ,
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
  if( f_bnd_g && ( k < T - 1 ) && ( k < f_last ) &&
      ( ( uu.first + f_bnd_g[ k ] > f_bnd_budget ) ||
        wstop( zk , k ) ) ) {
   for( Index kk = k + 1 ; kk < T ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }

  // the domination of set_dom()
  if( f_dom && ( k < T - 1 ) && ( k < f_last ) &&
      dom_step( zk , uu.first , k ) ) {
   for( Index kk = k + 1 ; kk < T ; ++kk )
    costs[ kk ] = TUDPINF;
   return;
   }

  z.swap( zk );
  }

 }  // end( ThermalUnitDPSolver::DPEDSolver::compute_costs_reserve )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::DPEDSolver::compute_power_variables(
 Index k , Index e , std::vector< double > & p )
{
 auto & delta_ramp_up = f_solver->delta_ramp_up;
 auto & delta_ramp_down = f_solver->delta_ramp_down;

 // the single label 0, and the single move, of tag 0, but at a start-up
 const bool src = ( f_h == 0 ) && ( f_solver->init_up_down_time > 0 );
 for( Index t = f_h ; t <= k ; ++t ) {
  f_solver->U_lab[ t ] = 0;
  f_solver->U_move[ t ] = ( ( t == f_h ) && ( ! src ) ) ? -1 : 0;
  }

 // reserve rewarded: corr-aware recovery. The energy-only backward
 // projection below would ignore the reserve reward, which shifts the
 // optimal predecessor power away from the pure-energy ramp projection. So
 // the source-f_h value functions z_{h,t} (those that compute_costs_reserve
 // kept up to k after set_last()) are walked back with
 // reserve_corr_argmin(), exactly as
 // ThermalUnitExtDPSolver::build_solution does (acap = the shut-down cap on
 // the closing step, interior otherwise)
 if( f_solver->f_rewarded ) {
  auto S = f_solver;
  const auto & max_power = S->max_power;
  const auto & bound_down = S->bound_down;
  const auto & dru = S->delta_ramp_up;
  const auto & drd = S->delta_ramp_down;
  const Index T = S->time_horizon;
  const Index h = f_h;
  if( ( f_zh != h ) || ( f_zlast < long( k ) ) )
   throw( std::logic_error( "ThermalUnitDPSolver::DPEDSolver::"
                            "compute_power_variables: no z up to " +
                            std::to_string( k ) + " [see set_last()]" ) );
  const auto & Z = f_Z;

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
/*---------- METHODS OF ThermalUnitDPSolver::LabelledEDSolver --------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::LabelledEDSolver::compute_costs(
 std::vector< double > & costs )
{
 const Index T = f_solver->time_horizon;
 const Index E = f_solver->f_E;
 std::fill( costs.begin() + f_h * E , costs.begin() + T * E , TUDPINF );
 f_fin.clear();
 sweep( & costs , f_keep );

 }  // end( ThermalUnitDPSolver::LabelledEDSolver::compute_costs )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::LabelledEDSolver::sweep(
 std::vector< double > * costs , bool keep )
{
 auto S = f_solver;
 const Index T = S->time_horizon;
 const Index E = S->f_E;
 const Index h = f_h;
 const bool src = ( h == 0 ) && ( S->init_up_down_time > 0 );
 const bool rew = S->f_rewarded;

 // the first instant at which a run closes by an arc of the graph [see
 // build_graph()]: the runs last at least mut instants, save that of the
 // source, whose initial state has already been on
 const Index mut = std::max( S->min_up_time , Index( 1 ) );
 const Index kfirst = src ? 0 : h + mut - 1;

 for( auto & f : f_F )
  S->pool_give( f_scr , f );
 for( auto & f : f_nF )
  S->pool_give( f_scr , f );
 f_F.clear();
 f_S.clear();
 f_nF.clear();
 f_nS.clear();
 for( auto & v : f_allF )
  for( auto & f : v )
   S->pool_give( f_scr , f );
 f_allF.clear();
 f_allS.clear();
 f_steps = 0;
 f_built = f_kept = f_peak = 0;
 f_sc_ok = false;  // the costs may have changed since the last sweep

 // the states at h- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( src ) {
  // the moves out of the initial state from InitialPower, the reserve of
  // instant 0 within the ramps of the move [see initial_reserve_discount()]
  f_mv.clear();
  S->on_moves( 0 , S->init_label() , f_mv );
  const PQFun disc0 = rew ? S->initial_reserve_discount( S->max_power[ 0 ] )
                          : PQFun();
  for( const auto & mv : f_mv ) {
   const double lo = std::max( { double( S->min_power[ 0 ] ) ,
                                 S->initial_power - mv.win_down , mv.lo } );
   const double hi = std::min( { double( S->max_power[ 0 ] ) ,
                                 S->initial_power + mv.win_up , mv.hi } );
   if( lo < hi + 1e-12 ) {
    PQFun F = S->pool_take( f_scr );
    F.push_back( { S->quad_term[ 0 ] , S->linear_term[ 0 ] ,
                   S->const_term[ 0 ] + S->reactive_delta[ 0 ] + mv.cost ,
                   lo , hi } );
    S->add_pwq( F , disc0 );
    f_F.push_back( std::move( F ) );
    f_S.push_back( { mv , BAD } );
    }
   }
  }
 else {
  // the start-up in the label of the on node, the power in its range
  const double lo = std::max( double( S->min_power[ h ] ) , f_lo );
  const double hi = std::min( { double( S->max_power[ h ] ) ,
                                double( S->bound_on[ h ] ) , f_hi } );
  if( lo <= hi + 1e-12 ) {
   PQFun F = S->pool_take( f_scr );
   F.push_back( { S->quad_term[ h ] , S->linear_term[ h ] ,
                  S->const_term[ h ] + S->reactive_delta[ h ] , lo , hi } );
   if( rew )
    S->add_pwq( F , S->eff_disc_su[ h ] );
   f_F.push_back( std::move( F ) );
   f_S.push_back( { OnMove{ f_lab , 0.0 , 0.0 , 0.0 , - TUDPINF , TUDPINF ,
                            -1 } , BAD } );
   }
  }

 // the costs of the runs that close at k, read before the domination: the
 // closing transition under the shut-down cap needs the states as they are
 // built [see closing()]
 auto readout = [ & ]( Index k ) {
  if( ! costs )
   return;
  auto & c = *costs;
  // a cost made finite for the first time is recorded [see finite()]
  auto put = [ & ]( Index ix , double v ) {
   if( ! ( v < c[ ix ] ) )
    return;
   if( ! ( c[ ix ] < TUDPINF ) )
    f_fin.push_back( ix );
   c[ ix ] = v;
   };
  if( k + 1 == T ) {             // the run to the end of the horizon
   for( const auto & F : f_nF )
    put( k * E , S->min_over( F , - TUDPINF , TUDPINF ).first );
   return;
   }
  if( k < kfirst )
   return;
  const auto b = f_fin.size();
  for( std::size_t i = 0 ; i < f_nF.size() ; ++i ) {
   const Index e = S->shut_label( k , f_nS[ i ].mv.lab );
   if( e == NO_LABEL )          // the shut-down is forbidden
    continue;
   double p;
   put( k * E + e , closing( k , i , p ) );
   }
  std::sort( f_fin.begin() + b , f_fin.end() );
  };

 // the states of an instant, read and pruned, become the current ones
 auto advance = [ & ]( Index k ) {
  readout( k );
  f_built += f_nF.size();
  // the states at the last instant of a recovery are kept as built, as
  // the closing runs are read from them
  if( ! ( keep && ( k == f_last ) ) )
   prune( k );
  f_kept += f_nF.size();
  f_peak = std::max< unsigned long >( f_peak , f_nF.size() );
  for( auto & f : f_F )
   S->pool_give( f_scr , f );
  f_F.swap( f_nF );
  f_S.swap( f_nS );
  f_nF.clear();
  f_nS.clear();
  if( keep ) {   // a copy, in buffers of the pool [see pool_take()]
   f_allF.emplace_back();
   for( const auto & F : f_F ) {
    f_allF.back().push_back( S->pool_take( f_scr ) );
    f_allF.back().back() = F;
    }
   f_allS.push_back( f_S );
   }
  f_steps = k - h + 1;
  };

 // the bound of set_bound(): the sweep stops after k if the least value of
 // the states at k plus the bound of the rest of the run exceeds the budget,
 // the values of the states having the fixed costs of h , ... , k that the
 // bound and the budget count apart [see build_bounds()]
 auto bounded = [ & ]( Index k ) {
  if( ( ! costs ) || ( ! f_bnd_g ) || ( k + 1 >= T ) || ( k >= f_last ) )
   return( false );
  double mn = TUDPINF;
  for( const auto & F : f_F )
   mn = std::min( mn , S->min_over( F , - TUDPINF , TUDPINF ).first );
  if( mn - ( S->f_cf[ k + 1 ] - S->f_cf[ h ] ) + f_bnd_g[ k ] >
      f_bnd_budget )
   return( true );
  // and by the continuation of intBoundLag, the least over the states
  if( ( ! S->f_lag_stop ) || ( ! ( S->f_lag_gb[ k ] < TUDPINF ) ) )
   return( false );
  double ml = TUDPINF;
  for( const auto & F : f_F )
   ml = std::min( ml , S->min_lin( F , S->f_lag_lin[ k ] ) );
  return( ml - ( S->f_cf[ k + 1 ] - S->f_cf[ h ] ) + S->f_lag_gb[ k ] >
          f_bnd_budget + S->f_lag_tol );
  };

 f_nF.swap( f_F );
 f_nS.swap( f_S );
 advance( h );

 // the forward sweep k = h + 1 , ... , f_last- - - - - - - - - - - - - - - -
 for( Index k = h + 1 ; ( k <= f_last ) && ( ! f_F.empty() ) &&
                        ( ! bounded( k - 1 ) ) ; ++k ) {
  for( std::size_t i = 0 ; i < f_F.size() ; ++i ) {
   f_mv.clear();
   S->on_moves( k , f_S[ i ].mv.lab , f_mv );
   if( f_mv.empty() )
    continue;
   S->move_steps( f_scr , f_F[ i ] , k , f_mv , S->min_power[ k ] ,
                  S->max_power[ k ] , -1.0 , f_out );
   for( std::size_t m = 0 ; m < f_mv.size() ; ++m )
    if( f_out[ m ].empty() )
     S->pool_give( f_scr , f_out[ m ] );
    else {
     f_nF.push_back( std::move( f_out[ m ] ) );
     f_nS.push_back( { f_mv[ m ] , i } );
     }
   }
  advance( k );
  }

 }  // end( ThermalUnitDPSolver::LabelledEDSolver::sweep )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::LabelledEDSolver::prune( Index k )
{
 // the domination of ThermalUnitExtDPSolver [see prune_states()], all the
 // states having the same run-length, with the offset of the instant
 auto S = f_solver;
 if( f_nF.size() < 2 )
  return;
 PruneCount cnt;
 // the answers of label_dominance() are kept for all the sweeps of this
 // solver until the parameters are loaded again, if there are not too many
 // labels
 const Index NL = S->on_labels();
 const double sigma = S->dom_slack();
 auto * gc = S->label_dom_cache( f_ldom , NL );
 S->prune_states( f_scr , f_nF ,
		  [ & ]( std::size_t i ) { return( f_nS[ i ].mv.lab ); } ,
		  []( std::size_t , std::size_t ) { return( true ); } ,
		  [ & ]( std::size_t i , std::pair< double , double > ) {
		   f_nS.push_back( f_nS[ i ] ); } ,
		  []( std::size_t , std::pair< double , double > ) {} ,
		  f_ws , gc , NL , 0.0 ,
		  S->label_offset( k ) , sigma , cnt );
 // the error this may have made at k [see add_slack()]
 if( cnt.slack ) {
  if( f_slack.size() < S->time_horizon )
   f_slack.resize( S->time_horizon , 0.0 );
  f_slack[ k ] = std::max( f_slack[ k ] , cnt.excess );
  }

 const auto & keep = f_ws.keep;
 std::size_t m = 0;
 for( std::size_t i = 0 ; i < f_nF.size() ; ++i )
  if( ! keep[ i ] )
   S->pool_give( f_scr , f_nF[ i ] );
  else {
   if( m != i ) {
    f_nF[ m ] = std::move( f_nF[ i ] );
    f_nS[ m ] = f_nS[ i ];
    }
   ++m;
   }
 f_nF.resize( m );
 f_nS.resize( m );

 }  // end( ThermalUnitDPSolver::LabelledEDSolver::prune )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolver::LabelledEDSolver::closing( Index k ,
                                                       std::size_t i ,
                                                       double & p )
{
 // the readouts of ThermalUnitDPSolverBase under the shut-down cap, as in
 // ThermalUnitExtDPSolver [see shut_cap()], prepared once per instant
 auto S = f_solver;
 if( ( ! f_sc_ok ) || ( f_sc_k != k ) ) {
  S->shut_cap( k , f_sc );
  f_sc_k = k;
  f_sc_ok = true;
  }
 const State & st = f_nS[ i ];
 const bool src0 = ( k == 0 ) && ( f_h == 0 ) &&
                   ( S->init_up_down_time > 0 );

 std::pair< double , double > vp;
 if( st.back == BAD )   // the start-up at k, or the run from before the
  vp = src0 ? S->shut_read_first( f_sc , f_nF[ i ] )        // horizon at 0
            : S->shut_read_start( f_sc , f_nF[ i ] );
 else
  vp = S->shut_read_moved( f_scr , f_sc , k , & f_nF[ i ] , f_F[ st.back ] ,
                           st.mv , f_tmp );
 p = vp.second;
 return( vp.first );

 }  // end( ThermalUnitDPSolver::LabelledEDSolver::closing )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolver::LabelledEDSolver::compute_power_variables(
 Index k , Index e , std::vector< double > & p )
{
 auto S = f_solver;
 const Index T = S->time_horizon;
 const Index h = f_h;

 // the states of the sweep of compute_costs() up to k, all kept, those
 // at k as built [see set_last()]
 if( ( ! f_keep ) || ( f_last != k ) )
  throw( std::logic_error( "ThermalUnitDPSolver::LabelledEDSolver::"
                           "compute_power_variables: no states up to " +
                           std::to_string( k ) + " [see set_last()]" ) );
 if( f_allF.size() != k - h + 1 )  // no state at k: nothing to recover
  return;

 // the state at k of the cost of the arc, the first one that attains it:
 // that of the run to the end, or that of the run that closes into e
 const auto & Fk = f_allF[ k - h ];
 double best = TUDPINF , pk = 0;
 std::size_t bi = BAD;
 if( k + 1 == T ) {
  for( std::size_t i = 0 ; i < Fk.size() ; ++i ) {
   const auto vp = S->min_over( Fk[ i ] , - TUDPINF , TUDPINF );
   if( vp.first < best ) {
    best = vp.first;
    pk = vp.second;
    bi = i;
    }
   }
  }
 else {
  // closing() reads the states at k as f_nF, f_nS and their predecessors
  // as f_F
  f_nF.swap( f_allF[ k - h ] );
  f_nS.swap( f_allS[ k - h ] );
  if( k > h )
   f_F.swap( f_allF[ k - h - 1 ] );
  for( std::size_t i = 0 ; i < f_nF.size() ; ++i ) {
   if( S->shut_label( k , f_nS[ i ].mv.lab ) != e )
    continue;
   double pi;
   const double v = closing( k , i , pi );
   if( v < best ) {
    best = v;
    pk = pi;
    bi = i;
    }
   }
  f_nF.swap( f_allF[ k - h ] );
  f_nS.swap( f_allS[ k - h ] );
  if( k > h )
   f_F.swap( f_allF[ k - h - 1 ] );
  }
 if( bi == BAD )
  return;

 // the walk backwards by the minimizers of the transitions [see
 // reserve_corr_argmin()], the closing one under the shut-down cap
 double acap = ( ( k + 1 < T ) &&
                 ( S->bound_down[ k + 1 ] < S->max_power[ k ] - 1e-12 ) )
               ? double( S->bound_down[ k + 1 ] ) : -1.0;
 for( Index t = k ; ; --t ) {
  const State & st = f_allS[ t - h ][ bi ];
  p[ t ] = pk;
  S->U_lab[ t ] = st.mv.lab;
  S->U_move[ t ] = st.mv.tag;
  if( st.back == BAD )
   break;
  pk = S->reserve_corr_argmin( f_allF[ t - 1 - h ][ st.back ] ,
                               S->delta_ramp_up[ t ] ,
                               S->delta_ramp_down[ t ] , t , pk , acap ,
                               st.mv.win_up , st.mv.win_down );
  acap = -1.0;   // only the closing step carries the shut-down cap
  bi = st.back;
  }

 }  // end( ThermalUnitDPSolver::LabelledEDSolver::compute_power_variables )

/*--------------------------------------------------------------------------*/
/*----------------- End File ThermalUnitDPSolver.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
