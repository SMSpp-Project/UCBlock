/*--------------------------------------------------------------------------*/
/*---------------------- File NuclearUnitDPSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the NuclearUnitDPSolver class: the sweeps from each off
 * node and the shortest path over the on- and off-intervals, with the
 * pieces of the recursion of ThermalUnitExtDPSolver. See the header for the
 * model and the algorithm.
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

#include "NuclearUnitDPSolver.h"

#include <algorithm>

#if TUDPS_PARALLEL
 #include <thread>
 #include <ff/parallel_for.hpp>
 // see ThermalUnitDPSolver.cpp: the definitions of the isa2a_get*set()
 // helpers that ff/pipeline.hpp declares, which MSVC needs
 #include <ff/graph_utils.hpp>
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FACTORY ---------------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( NuclearUnitDPSolver );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

// defined here, where ff::ParallelFor is complete [see ThermalUnitDPSolver]

NuclearUnitDPSolver::NuclearUnitDPSolver( void ) : NuclearUnitExtDPSolver() {}

NuclearUnitDPSolver::~NuclearUnitDPSolver() = default;

/*--------------------------------------------------------------------------*/
/*------------------------------- THE SWEEPS -------------------------------*/
/*--------------------------------------------------------------------------*/

// The lists of the sweep at t - 1 and at t are two local buffers that
// alternate, or f_F[ t - 1 ] and f_F[ t ] (and the like) when stored. At
// the first instant of the sweep the list at t - 1 is empty: the closing
// transition of close_states() is then that of the restarts alone, as for
// the states with run-length 1 in ThermalUnitExtDPSolver.

double NuclearUnitDPSolver::run_sweep( const Sweep & sw , DPScratch & s ,
                                       Index kend , bool store ,
                                       const SweepFn & f )
{
 const Index n = time_horizon;
 struct Lists {
  std::vector< PQFun > * F;
  std::vector< Index > * tau;
  std::vector< OnSlot > * on;
  std::vector< OnLink > * link;
  };
 std::vector< PQFun > F[ 2 ];
 std::vector< Index > tau[ 2 ];
 std::vector< OnSlot > on[ 2 ];
 std::vector< OnLink > link[ 2 ];
 const std::vector< PQFun > noF;
 const std::vector< Index > noTau;
 const std::vector< OnLink > noLink;

 const auto lists = [ & ]( Index t ) {
  const int b = t % 2;
  Lists l = store ? Lists{ & f_F[ t ] , & f_tau[ t ] , & f_on[ t ] ,
                           & f_link[ t ] }
                  : Lists{ & F[ b ] , & tau[ b ] , & on[ b ] , & link[ b ] };
  for( auto & g : *l.F )
   pool_give( g );
  l.F->clear();
  l.tau->clear();
  l.on->clear();
  l.link->clear();
  return( l );
  };
 const auto fixed_off = [ & ]( Index t ) {
  return( f_has_fixings && ( nxt_off[ t ] == t ) );
  };

 Lists cur = lists( sw.h );
 Lists prv{ nullptr , nullptr , nullptr , nullptr };
 if( sw.e == NO_LABEL )
  seed_initial( *cur.F , *cur.tau , *cur.on , *cur.link , s );
 else
  if( ! fixed_off( sw.h ) ) {
   start_labels( sw.h , sw.e , s.starts );
   for( const auto & [ lab , rng ] : s.starts )
    seed_restart( sw.h , lab , rng , 0.0 , sw.e , *cur.F , *cur.tau ,
                  *cur.on , *cur.link );
   }

 double end = TUEDPINF;
 for( Index t = sw.h ; ; ) {
  s.stats.built += cur.F->size();
  if( cur.F->empty() )
   break;
  // the shut-downs, read before the domination [see close_states()]
  if( t < n - 1 )
   close_states( t , bound_down[ t + 1 ] , *cur.F , *cur.tau , *cur.link ,
                 prv.F ? *prv.F : noF , prv.F ? *prv.tau : noTau ,
                 prv.F ? *prv.link : noLink , s ,
                 [ & ]( Index e , double v , Index tu , double p ,
                        const OnLink & lk ) {
                  f( t , e , v , tu , p , lk );
                  } );
  prune_states( *cur.F , *cur.tau , *cur.on , *cur.link , s );
  count_kept( *cur.F , s );
  if( t == n - 1 )
   for( const auto & m : *cur.on )
    end = std::min( end , m.min_val );
  if( ( t >= kend ) || ( t == n - 1 ) )
   break;
  prv = cur;
  cur = lists( ++t );
  if( ! fixed_off( t ) )
   extend_states( t , *prv.F , *prv.tau , *prv.link , *cur.F , *cur.tau ,
                  *cur.on , *cur.link , s );
  }

 return( end );

 }  // end( NuclearUnitDPSolver::run_sweep )

/*--------------------------------------------------------------------------*/

void NuclearUnitDPSolver::solve_sweep( std::size_t i , DPScratch & s )
{
 auto & out = f_out[ i ];
 out.sd.clear();
 out.end = run_sweep( f_sweeps[ i ] , s , time_horizon - 1 , false ,
                      [ & ]( Index t , Index e , double v , Index , double ,
                             const OnLink & ) {
                       out.sd.emplace_back( t , e , v );
                       } );
 out.done = true;
 }

/*--------------------------------------------------------------------------*/

std::size_t NuclearUnitDPSolver::sweep_index( Index h , Index e )
{
 int & id = ( e == NO_LABEL ) ? f_init_id :
  f_sweep_id[ h * std::max( off_labels() , Index( 1 ) ) + e ];
 if( id < 0 ) {
  id = int( f_sweeps.size() );
  f_sweeps.push_back( { h , e } );
  f_out.emplace_back();
  }
 return( std::size_t( id ) );
 }

/*--------------------------------------------------------------------------*/

// The sweeps out of the off nodes that the labels can reach: the off side
// of the shortest path is run with each shut-down value 0 where some label
// reached by the moves, the restarts and the run-lengths, the outputs left
// out, may shut down, and +INF elsewhere; the sweeps are those out of the
// off nodes that it reaches. Each sweep that the shortest path runs is among
// them, since a finite value needs a sequence of labels.

void NuclearUnitDPSolver::reachable_sweeps( Index e0 )
{
 const Index n = time_horizon;
 const Index E = std::max( off_labels() , Index( 1 ) );
 const Index NL = std::max( on_labels() , Index( 1 ) );
 const Index mut = std::max( min_up_time , Index( 1 ) );
 const Index mdt = std::max( min_down_time , Index( 1 ) );
 const auto fixed_off = [ & ]( Index t ) {
  return( f_has_fixings && ( nxt_off[ t ] == t ) );
  };

 // the labels at t by the run-length, capped at mut: cur[ lab * mut + r ]
 // for the run-length min{ tau , mut } = r + 1
 std::vector< char > cur( std::size_t( NL ) * mut , 0 ) , nxt( cur.size() );
 auto & s = m_scr;
 const auto shut = [ & ]( Index t ) {
  if( t + 1 >= n )
   return;
  for( Index lab = 0 ; lab < NL ; ++lab )
   if( cur[ std::size_t( lab ) * mut + mut - 1 ] ) {
    const Index e = shut_label( t , lab );
    if( e != NO_LABEL )
     v_shutdown[ t * E + e ] = 0;
    }
  };
 const auto restart = [ & ]( Index t , Index e ) {
  sweep_index( t , e );
  start_labels( t , e , s.starts );
  for( const auto & ls : s.starts )
   nxt[ std::size_t( ls.first ) * mut ] = 1;
  };

 std::fill( nxt.begin() , nxt.end() , 0 );
 if( init_up_down_time > 0 ) {
  if( ! fixed_off( 0 ) ) {
   sweep_index( 0 , NO_LABEL );
   const Index r = std::min( Index( init_up_down_time + 1 ) , mut ) - 1;
   s.moves.clear();
   on_moves( 0 , init_label() , s.moves );
   for( const auto & mv : s.moves )
    nxt[ std::size_t( mv.lab ) * mut + r ] = 1;
   }
  }
 else
  if( ( Index( - init_up_down_time ) >= mdt ) && ( e0 != NO_LABEL ) &&
      ( ! fixed_off( 0 ) ) )
   restart( 0 , e0 );
 cur.swap( nxt );
 off_seed( e0 );
 shut( 0 );

 for( Index t = 1 ; t < n ; ++t ) {
  off_step( t , e0 );
  std::fill( nxt.begin() , nxt.end() , 0 );
  if( ! fixed_off( t ) ) {
   for( Index lab = 0 ; lab < NL ; ++lab )
    for( Index r = 0 ; r < mut ; ++r )
     if( cur[ std::size_t( lab ) * mut + r ] ) {
      s.moves.clear();
      on_moves( t , lab , s.moves );
      for( const auto & mv : s.moves )
       nxt[ std::size_t( mv.lab ) * mut + std::min( r + 1 , mut - 1 ) ] = 1;
      }
   for( Index e = 0 ; e < E ; ++e )
    if( c_off_ready[ ( t - 1 ) * E + e ] < TUEDPINF )
     restart( t , e );
   }
  cur.swap( nxt );
  shut( t );
  }
 }  // end( NuclearUnitDPSolver::reachable_sweeps )

/*--------------------------------------------------------------------------*/
/*------------------------- THE SHORTEST PATH ------------------------------*/
/*--------------------------------------------------------------------------*/

void NuclearUnitDPSolver::run_DP( void )
{
 m_scr.stats = DPStats();
 if( time_horizon == 0 ) {
  f_best_cost = 0;
  stage = dp_OK;
  return;
  }

 load_fixings();
 const Index n = time_horizon;
 const Index E = std::max( off_labels() , Index( 1 ) );
 const Index mdt = std::max( min_down_time , Index( 1 ) );
 const Index e0 = shut_label( 0 , init_label() );
 const auto fixed_off = [ & ]( Index t ) {
  return( f_has_fixings && ( nxt_off[ t ] == t ) );
  };

 prepare_run();
 f_sweeps.clear();
 f_out.clear();
 f_sweep_id.assign( std::size_t( n ) * E , -1 );
 f_init_id = -1;
 f_sd_src.assign( std::size_t( n ) * E , -1 );
 f_end_val = TUEDPINF;
 f_end_src = -1;

#if TUDPS_PARALLEL
 // the sweeps that the labels can reach, run first over the workers when
 // it is worth more than one of them and the horizon is long enough
 const long nw = f_max_thread > 0 ? long( f_max_thread )
                : std::max< long >( 1 , std::thread::hardware_concurrency() );
 if( ( nw > 1 ) && ( long( n ) >= long( f_par_min_n ) ) ) {
  reachable_sweeps( e0 );
  prepare_run();    // the off side of reachable_sweeps() is not a value
  if( ! f_pf )
   f_pf = std::make_unique< ff::ParallelFor >(
           std::max< long >( 1 , std::thread::hardware_concurrency() ) );
  if( long( f_tscr.size() ) < nw )
   f_tscr.resize( nw );
  for( auto & sc : f_tscr ) {
   sc.glob = false;          // m_ldom_g is not shared among the threads
   sc.stats = DPStats();
   }
  f_pf->parallel_for_thid( 0 , long( f_sweeps.size() ) , 1 , 0 ,
   [ & ]( const long i , const int thid ) {
    solve_sweep( std::size_t( i ) , f_tscr[ thid ] );
    } , nw );
  for( const auto & sc : f_tscr ) {
   auto & z = m_scr.stats;
   z.built += sc.stats.built;
   z.split += sc.stats.split;
   z.kept += sc.stats.kept;
   z.pieces += sc.stats.pieces;
   z.peak = std::max( z.peak , sc.stats.peak );
   z.pairs += sc.stats.pairs;
   z.dominated += sc.stats.dominated;
   z.trimmed += sc.stats.trimmed;
   }
  }
#endif

 // the arcs out of the off node of the sweep ( h , e ), whose length is c:
 // the shut-down values and the run to the end; the sweep is run now if
 // it has not been run in parallel, and its values are then dropped
 const auto arcs = [ & ]( Index h , Index e , double c ) {
  const std::size_t i = sweep_index( h , e );
  auto & out = f_out[ i ];
  const bool now = ! out.done;
  if( now )
   solve_sweep( i , m_scr );
  for( const auto & [ k , o , v ] : out.sd ) {
   const std::size_t j = std::size_t( k ) * E + o;
   if( c + v < v_shutdown[ j ] ) {
    v_shutdown[ j ] = c + v;
    f_sd_src[ j ] = int( i );
    }
   }
  if( c + out.end < f_end_val ) {
   f_end_val = c + out.end;
   f_end_src = int( i );
   }
  if( now ) {
   out.sd.clear();
   out.sd.shrink_to_fit();
   }
  };

 // t = 0: the on-run from before the horizon, or the restart at 0 of a
 // unit that has been off for at least the minimum down time
 if( init_up_down_time > 0 ) {
  if( ! fixed_off( 0 ) )
   arcs( 0 , NO_LABEL , 0.0 );
  }
 else
  if( ( Index( - init_up_down_time ) >= mdt ) && ( e0 != NO_LABEL ) &&
      ( ! fixed_off( 0 ) ) )
   arcs( 0 , e0 , 0.0 );
 off_seed( e0 );

 // t >= 1: the off nodes at t - 1 are final, since the sweeps from the
 // instants before t have given all the shut-down values before t
 for( Index t = 1 ; t < n ; ++t ) {
  off_step( t , e0 );
  if( fixed_off( t ) )
   continue;
  for( Index e = 0 ; e < E ; ++e ) {
   const double c = c_off_ready[ ( t - 1 ) * E + e ];
   if( c < TUEDPINF )
    arcs( t , e , c );
   }
  }

 finish_value( std::min( f_end_val , c_off_any[ n - 1 ] ) );

 }  // end( NuclearUnitDPSolver::run_DP )

/*--------------------------------------------------------------------------*/
/*----------------------- BUILDING THE SOLUTION ----------------------------*/
/*--------------------------------------------------------------------------*/

// The path is walked backwards as in ThermalUnitExtDPSolver::build_solution:
// each on-run ends at k, at the end of the horizon or with a shut-down with
// off-label o', and is that of the sweep that gave the value of its arc;
// the sweep is run again up to k with its lists kept in f_F (the on-runs of
// a path do not overlap), the closing state is the one of least value with
// o' (or the least at T - 1), and walk_on() writes the run and gives the
// off node it starts from.

void NuclearUnitDPSolver::build_solution( void )
{
 std::fill( P.begin() , P.end() , 0.0 );
 std::fill( U.begin() , U.end() , false );
 std::fill( U_lab.begin() , U_lab.end() , 0 );
 std::fill( U_move.begin() , U_move.end() , -1 );

 const Index n = time_horizon;
 if( ( ! f_solved ) || ( n == 0 ) ) {
  stage = sol_OK;
  return;
  }

 const Index E = std::max( off_labels() , Index( 1 ) );

 int id = -1;
 Index k = n - 1;
 Index ex = NO_LABEL;
 if( f_end_val <= c_off_any[ n - 1 ] )
  id = f_end_src;
 else
  if( f_any_pred[ n - 1 ] >= 0 ) {
   k = Index( f_any_pred[ n - 1 ] );
   ex = f_any_lab[ n - 1 ];
   id = f_sd_src[ std::size_t( k ) * E + ex ];
   }

 while( id >= 0 ) {
  double best = TUEDPINF;
  Index tau = 0;
  double p = 0;
  OnLink lk{ 0 , BAD , 0 , -1 , 0.0 , 0.0 };
  run_sweep( f_sweeps[ id ] , m_scr , k , true ,
             [ & ]( Index t , Index e , double v , Index tu , double pp ,
                    const OnLink & l ) {
              if( ( t == k ) && ( e == ex ) && ( v < best ) ) {
               best = v;
               tau = tu;
               p = pp;
               lk = l;
               }
              } );
  double acap = -1.0;
  if( ex == NO_LABEL ) {
   for( std::size_t i = 0 ; i < f_on[ k ].size() ; ++i )
    if( f_on[ k ][ i ].min_val < best ) {
     best = f_on[ k ][ i ].min_val;
     tau = f_tau[ k ][ i ];
     p = f_on[ k ][ i ].argmin_p;
     lk = f_link[ k ][ i ];
     }
   }
  else
   acap = shutdown_cap( k );
  if( best >= TUEDPINF )
   throw( std::logic_error( "NuclearUnitDPSolver::build_solution: the "
                            "sweep of an arc of the path is lost" ) );

  const auto [ ts , e ] = walk_on( k , tau , p , lk , acap );
  if( ts == 0 )
   break;
  const std::size_t r = std::size_t( ts - 1 ) * E + e;
  const int h = f_ready_pred[ r ];
  if( h < 0 )       // the off trail from before the horizon
   break;
  k = Index( h );
  ex = f_ready_lab[ r ];
  id = f_sd_src[ std::size_t( k ) * E + ex ];
  }

 // the schedule of the run, as ThermalUnitExtDPSolver keeps it
 f_prev_P = P;
 f_prev_U = U;
 f_prev_move = U_move;
 f_prev_ok = true;

 stage = sol_OK;

 }  // end( NuclearUnitDPSolver::build_solution )

/*--------------------------------------------------------------------------*/
/*-------------------- End File NuclearUnitDPSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
