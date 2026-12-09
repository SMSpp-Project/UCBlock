/*--------------------------------------------------------------------------*/
/*-------------------- File NuclearUnitExtDPSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the NuclearUnitExtDPSolver class, i.e., of its bound of
 * the completion; the labels of its states are those of NuclearUnitRules.
 * See the header for the bound.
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

#include "NuclearUnitExtDPSolver.h"

#include <algorithm>

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FACTORY ---------------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( NuclearUnitExtDPSolver );

/*--------------------------------------------------------------------------*/
/*------------------------ THE BOUND OF THE COMPLETION ---------------------*/
/*--------------------------------------------------------------------------*/


// The bound of a relaxation of the rules, computed backwards on a grid of
// cells of the output. The relaxation keeps the stable mode with its
// lockout and the number of modulations of the day of the labels, merges the
// two directions and all the steps of a modulation into one mode whose steps
// move within the ramps and that may last any number of steps, and drops the
// bands, the other counters of the day, the
// costs of the downward steps and of the deep decreases (which are not
// negative, or are bounded by min_move_cost()), the minimum up and down
// times and the fixings. An instant on in a cell costs at least the least
// cost of being on in the cell, the reward of the reserves on the whole band
// included; a move from a cell may land in any cell that meets the window of
// the move widened by the cell. Hence H_t( k , m , c ) below is not larger
// than the cost of the instants after t of any schedule that is on at t in
// the cell c with a label whose core is k and with m modulations in the day
// of t + 1, and Z_t( l , m ) than that of any schedule that is off at t with
// lockout l and m modulations entering t + 1.

// The least cost of being on at s with the output in [ a , b ], the reward
// of the reserves on the whole band (the piecewise linear disc, 0 outside
// its domain) included.

double NuclearUnitExtDPSolver::least_on_cost( Index s , const PQFun & disc ,
                                              double qd , double a ,
                                              double b ) const
{
 const PieceQuad f{ quad_term[ s ] , linear_term[ s ] , const_term[ s ] + qd ,
                    a , b };
 auto least = [ & ]( const PieceQuad & q , double l , double r ) {
  const PieceQuad x{ q.alfa , q.beta , q.gamma , l , r };
  return( eval_piece( x , argmin_piece( x ) ) );
  };
 if( disc.empty() )
  return( least( f , a , b ) );
 double v = TUEDPINF;
 if( a < disc.front().left )
  v = least( f , a , std::min( b , disc.front().left ) );
 if( b > disc.back().right )
  v = std::min( v , least( f , std::max( a , disc.back().right ) , b ) );
 for( const auto & pc : disc ) {
  const double l = std::max( a , pc.left ) , r = std::min( b , pc.right );
  if( l > r )
   continue;
  const PieceQuad g{ f.alfa + pc.alfa , f.beta + pc.beta , f.gamma + pc.gamma ,
                     l , r };
  v = std::min( v , least( g , l , r ) );
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/

void NuclearUnitExtDPSolver::prepare_completion_bound(
 const std::vector< PQFun > & disc , const std::vector< double > & qd )
{
 f_cb_H.clear();
 const Index n = time_horizon;
 if( n < 2 )
  return;
 double lo = TUEDPINF , hi = - TUEDPINF;
 for( Index t = 0 ; t < n ; ++t ) {
  lo = std::min( lo , min_power[ t ] );
  hi = std::max( hi , max_power[ t ] );
  }
 if( ! ( hi > lo ) )
  return;
 // the cores: the stable ones with lockout 0 , ... , L - 1, then the
 // modulation (if any); each with M values of the counter
 const Index L = lockout_max() + 1;
 const Index K = ( f_max_mod_length > 1 ) ? 1 : 0;
 const Index NC = L + K;
 const Index M = f_nc;
 // about 2^18 values at most, a cell not finer than 1 / 128 of the range
 const Index G = std::clamp( Index( ( std::size_t( 1 ) << 18 ) /
                                    ( std::size_t( n ) * NC * M ) ) ,
                             Index( 16 ) , Index( 128 ) );
 f_cb_p0 = lo;
 f_cb_h = ( hi - lo ) / G;
 f_cb_g = G;
 f_cb_nc = NC * M;
 f_cb_H.assign( std::size_t( n ) * NC * M * G , 0.0 );
 const Index B = mod_lockout();
 const Index Bv = f_stab_start ? f_stab_start - 1 : 0;
 auto H = [ & ]( Index t , Index k , Index m ) {
  return( f_cb_H.data() + ( ( std::size_t( t ) * NC + k ) * M + m ) * G );
  };
 std::vector< double > Z( L * M , 0.0 ) , Zn( L * M ) , cst( G ) , A( G ) ,
                       W( G );
 std::vector< Index > dq( G );
 // W[ c ] = min of A over the cells that meet [ lo_c - a , hi_c + b ), the
 // window widened by the cell (and by a little more, which only weakens it)
 auto slide = [ & ]( double a , double b ) {
  const double h = f_cb_h;
  std::size_t head = 0 , tail = 0;
  Index next = 0;
  for( Index c = 0 ; c < G ; ++c ) {
   const double jl = std::floor( c - a / h - 1e-9 );
   const double jh = std::ceil( c + 1 + b / h + 1e-9 ) - 1;
   if( ( jh < 0 ) || ( jl > double( G - 1 ) ) || ( jl > jh ) ) {
    W[ c ] = TUEDPINF;
    continue;
    }
   const Index jlo = jl < 0 ? 0 : Index( jl );
   const Index jhi = jh >= G - 1 ? G - 1 : Index( jh );
   for( ; next <= jhi ; ++next ) {
    while( ( tail > head ) && ( A[ dq[ tail - 1 ] ] >= A[ next ] ) )
     --tail;
    dq[ tail++ ] = next;
    }
   while( ( tail > head ) && ( dq[ head ] < jlo ) )
    ++head;
   W[ c ] = ( tail > head ) ? A[ dq[ head ] ] : TUEDPINF;
   }
  };
 for( Index t = n - 1 ; t-- > 0 ; ) {
  const Index s = t + 1;
  // the least cost of being on at s in each cell; a move into s costs at
  // least min_move_cost( s ), if that is negative
  const double mmc = std::min( 0.0 , min_move_cost( s ) );
  for( Index c = 0 ; c < G ; ++c ) {
   const double a = std::max( f_cb_p0 + c * f_cb_h , min_power[ s ] );
   const double b = std::min( f_cb_p0 + ( c + 1 ) * f_cb_h , max_power[ s ] );
   if( a > b + 1e-12 ) {
    cst[ c ] = TUEDPINF;
    continue;
    }
   cst[ c ] = least_on_cost( s , disc[ s ] , qd[ s ] , a ,
                             std::max( a , b ) ) + mmc;
   }
  const double sdc = shutdown_costs.empty() ? 0.0 : shutdown_costs[ s ];
  const double suc = startup_costs.empty() ? 0.0 : startup_costs[ s ];
  const double ru = delta_ramp_up[ s ] , rd = delta_ramp_down[ s ];
  const double wu = std::min( ru , mod_ramp_up[ s ] );
  const double wd = std::min( rd , mod_ramp_down[ s ] );
  // the counter of the labels entering s + 1 is reset if a day begins there
  const bool newday = ( s + 1 < n ) && ( day( s + 1 ) != day( s ) );
  auto cnt = [ & ]( Index m ) { return( newday ? Index( 0 ) : m ); };
  auto at = [ & ]( Index k , Index m , Index c ) {
   return( cst[ c ] + H( s , k , cnt( m ) )[ c ] );
   };
  for( Index m = 0 ; m < M ; ++m ) {
   // the off side
   for( Index l = 0 ; l < L ; ++l ) {
    const Index l1 = l ? l - 1 : 0;
    double v = Z[ l1 * M + cnt( m ) ];
    const Index k = std::max( l1 , Bv );
    for( Index c = 0 ; c < G ; ++c )
     v = std::min( v , suc + at( k , m , c ) );
    Zn[ l * M + m ] = v;
    }
   // a modulation may start if the counter allows it
   const bool start = ( f_mod_per_day < 0 ) ||
                      ( m < Index( f_mod_per_day ) );
   const Index m1 = ( M > 1 ) ? std::min( m + 1 , M - 1 ) : 0;
   for( Index k = 0 ; k < NC ; ++k ) {
    double * Ht = H( t , k , m );
    if( k < L ) {                                    // stable, lockout k
     const Index k1 = k ? k - 1 : 0;
     for( Index c = 0 ; c < G ; ++c )
      A[ c ] = at( k1 , m , c );
     slide( wd , wu );
     for( Index c = 0 ; c < G ; ++c )
      Ht[ c ] = std::min( W[ c ] , sdc + Z[ k1 * M + cnt( m ) ] );
     if( ( k == 0 ) && start ) {
      for( Index c = 0 ; c < G ; ++c )
       A[ c ] = std::min( at( B , m1 , c ) ,
                          K ? at( L , m1 , c ) : TUEDPINF );
      slide( rd , ru );
      for( Index c = 0 ; c < G ; ++c )
       Ht[ c ] = std::min( Ht[ c ] , W[ c ] );
      }
     }
    else {                                           // k - L + 1 steps
     for( Index c = 0 ; c < G ; ++c )
      A[ c ] = std::min( at( B , m , c ) , at( k , m , c ) );
     slide( rd , ru );
     for( Index c = 0 ; c < G ; ++c )
      Ht[ c ] = W[ c ];
     }
    }
   }
  Z.swap( Zn );
  }
 }

/*--------------------------------------------------------------------------*/

bool NuclearUnitExtDPSolver::completion_bound( Index t , Index ,
                                               Index lab , const PQFun & F ,
                                               const OnSlot & m ,
                                               double lev ) const
{
 if( f_cb_H.empty() || F.empty() )
  return( true );
 const Label l = on_label( lab );
 const Index k = ( l.mode == 0 ) ? l.lk : lockout_max() + 1;
 const double * Ht = f_cb_H.data() +
                     ( std::size_t( t ) * f_cb_nc + k * f_nc + l.c ) * f_cb_g;
 auto cell = [ & ]( double p ) {
  const double f = std::floor( ( p - f_cb_p0 ) / f_cb_h );
  return( f < 0 ? Index( 0 ) : ( f >= f_cb_g ? f_cb_g - 1 : Index( f ) ) );
  };
 // the cell of the minimizer is often enough to keep the state
 if( m.min_val + Ht[ cell( m.argmin_p ) ] <= lev )
  return( true );
 for( const auto & pc : F ) {
  const Index c1 = cell( pc.right );
  for( Index c = cell( pc.left ) ; c <= c1 ; ++c ) {
   if( m.min_val + Ht[ c ] <= lev ) {   // else no point of c is below lev
    // the piece on the closed cell, which only makes the bound smaller
    const double a = std::max( pc.left , f_cb_p0 + c * f_cb_h );
    const double b = std::min( pc.right , f_cb_p0 + ( c + 1 ) * f_cb_h );
    const PieceQuad q{ pc.alfa , pc.beta , pc.gamma , std::min( a , b ) ,
                       std::max( a , b ) };
    if( eval_piece( q , argmin_piece( q ) ) + Ht[ c ] <= lev )
     return( true );
    }
   }
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/
/*------------------ End File NuclearUnitExtDPSolver.cpp -------------------*/
/*--------------------------------------------------------------------------*/
