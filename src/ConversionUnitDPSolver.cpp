/*--------------------------------------------------------------------------*/
/*--------------------- File ConversionUnitDPSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the ConversionUnitDPSolver and ConversionUnitExtDPSolver
 * classes.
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

#include "ConversionUnitDPSolver.h"

#include "ConversionUnitBlock.h"

#include "ThermalUnitBlock.h"

#include "ThermalUnitDPSolver.h"

#include "DQuadFunction.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "SMSnetCDF.h"

#include <netcdf.h>

#include <algorithm>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <mutex>
#include <queue>
#include <span>
#include <tuple>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

SMSpp_insert_in_factory_cpp_0( ConversionUnitDPSolver );

SMSpp_insert_in_factory_cpp_0( ConversionUnitExtDPSolver );

/*--------------------------------------------------------------------------*/
/*---------------------------- LOCAL FUNCTIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

constexpr double INF = Inf< double >();

/// the positions of an instant in an on-run: inside, start-up, last, alone
enum { pIn = 0 , pSU = 1 , pSD = 2 , pSG = 3 };

/// a vertex of the double description: its point and its active faces
struct Vtx {
 std::vector< double > x;
 std::vector< std::uint64_t > act;
 };

/// the vertices of { lb <= y <= ub , H y <= h }, H given row after row as
/// ( a_1 , ... , a_D , b ), by the double description method: the box is
/// cut by one halfspace at a time, a new vertex being made on the edge of
/// each pair of adjacent vertices on the two sides, the adjacency being the
/// combinatorial one (no third vertex is on all the faces they share);
/// false if more than maxv vertices appear
bool vertices( std::size_t D , const std::vector< double > & lb ,
               const std::vector< double > & ub ,
               const std::vector< double > & H , std::size_t maxv ,
               std::vector< Vtx > & V )
{
 const std::size_t nh = H.size() / ( D + 1 );
 const std::size_t W = ( 2 * D + nh + 63 ) / 64;
 auto setb = []( std::vector< std::uint64_t > & a , std::size_t i ) {
  a[ i / 64 ] |= std::uint64_t( 1 ) << ( i % 64 );
  };

 // the vertices of the box, a fixed coordinate giving one choice only
 V.assign( 1 , Vtx{ std::vector< double >( D ) ,
                    std::vector< std::uint64_t >( W , 0 ) } );
 for( std::size_t j = 0 ; j < D ; ++j ) {
  const std::size_t n = V.size();
  if( lb[ j ] == ub[ j ] ) {
   for( std::size_t i = 0 ; i < n ; ++i ) {
    V[ i ].x[ j ] = lb[ j ];
    setb( V[ i ].act , 2 * j );
    setb( V[ i ].act , 2 * j + 1 );
    }
   continue;
   }
  if( 2 * n > maxv * 64 + 4096 )
   return( false );
  for( std::size_t i = 0 ; i < n ; ++i ) {
   V.push_back( V[ i ] );
   V[ i ].x[ j ] = lb[ j ];
   setb( V[ i ].act , 2 * j );
   V.back().x[ j ] = ub[ j ];
   setb( V.back().act , 2 * j + 1 );
   }
  }

 std::vector< double > s;
 std::vector< std::size_t > P , Z , N;
 std::vector< std::uint64_t > common( W );
 for( std::size_t h = 0 ; h < nh ; ++h ) {
  const double * a = H.data() + h * ( D + 1 );
  const double b = a[ D ];
  double scale = 1 + std::abs( b );
  for( std::size_t j = 0 ; j < D ; ++j )
   scale += std::abs( a[ j ] ) * std::max( std::abs( lb[ j ] ) ,
                                           std::abs( ub[ j ] ) );
  const double tol = 1e-9 * scale;
  s.resize( V.size() );
  P.clear();
  Z.clear();
  N.clear();
  for( std::size_t i = 0 ; i < V.size() ; ++i ) {
   double v = - b;
   for( std::size_t j = 0 ; j < D ; ++j )
    v += a[ j ] * V[ i ].x[ j ];
   s[ i ] = v;
   if( v < - tol )
    P.push_back( i );
   else
    if( v > tol )
     N.push_back( i );
    else
     Z.push_back( i );
   }
  const std::size_t id = 2 * D + h;
  for( auto i : Z )
   setb( V[ i ].act , id );
  if( N.empty() )
   continue;

  std::vector< Vtx > NV;
  NV.reserve( P.size() + Z.size() );
  for( auto i : P )
   NV.push_back( V[ i ] );
  for( auto i : Z )
   NV.push_back( V[ i ] );

  for( auto i : P )
   for( auto k : N ) {
    std::size_t cnt = 0;
    for( std::size_t w = 0 ; w < W ; ++w ) {
     common[ w ] = V[ i ].act[ w ] & V[ k ].act[ w ];
     cnt += std::popcount( common[ w ] );
     }
    if( cnt + 1 < D )
     continue;
    bool adj = true;
    for( std::size_t l = 0 ; adj && ( l < V.size() ) ; ++l ) {
     if( ( l == i ) || ( l == k ) )
      continue;
     bool in = true;
     for( std::size_t w = 0 ; in && ( w < W ) ; ++w )
      in = ( ( common[ w ] & ~V[ l ].act[ w ] ) == 0 );
     if( in )
      adj = false;
     }
    if( ! adj )
     continue;
    const double lam = s[ i ] / ( s[ i ] - s[ k ] );
    Vtx nv{ std::vector< double >( D ) , common };
    for( std::size_t j = 0 ; j < D ; ++j )
     nv.x[ j ] = V[ i ].x[ j ] + lam * ( V[ k ].x[ j ] - V[ i ].x[ j ] );
    setb( nv.act , id );
    NV.push_back( std::move( nv ) );
    }

  V.swap( NV );
  if( V.size() > maxv * 4 + 64 )
   return( false );
  if( V.empty() )
   return( true );
  }

 return( V.size() <= maxv );
 }

/// true if the Variable is fixed
bool fixed( const ColVariable & v ) { return( v.is_fixed() ); }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

ConversionUnitDPSolver::ConversionUnitDPSolver( const std::string & inner )
 : f_inner_name( inner ) , f_up_cut( INF ) , f_lb( -INF ) , f_val( INF )
{
 for( auto & s : f_inner )
  s = Solver::new_Solver( inner );
 }

/*--------------------------------------------------------------------------*/

ConversionUnitDPSolver::~ConversionUnitDPSolver()
{
 delete_proxies();
 for( auto & s : f_inner ) {
  delete s;
  s = nullptr;
  }
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- THE PARAMETERS -------------------------------*/
/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::set_par( idx_type par , int value )
{
 if( par == f_inner[ 0 ]->get_num_int_par() ) {
  if( value != f_max_vertices ) {
   f_max_vertices = value;
   f_loaded = false;
   }
  return;
  }
 for( auto s : f_inner )
  s->set_par( par , value );
 }

void ConversionUnitDPSolver::set_par( idx_type par , double value )
{
 if( par == dblUpCutOff ) {
  f_up_cut = value;
  return;
  }
 for( auto s : f_inner )
  s->set_par( par , value );
 }

void ConversionUnitDPSolver::set_par( idx_type par , std::string && value )
{
 f_inner[ 1 ]->set_par( par , std::string( value ) );
 f_inner[ 0 ]->set_par( par , std::move( value ) );
 }

int ConversionUnitDPSolver::get_int_par( idx_type par ) const
{
 if( par == f_inner[ 0 ]->get_num_int_par() )
  return( f_max_vertices );
 return( f_inner[ 0 ]->get_int_par( par ) );
 }

double ConversionUnitDPSolver::get_dbl_par( idx_type par ) const
{
 if( par == dblUpCutOff )
  return( f_up_cut );
 return( f_inner[ 0 ]->get_dbl_par( par ) );
 }

const std::string & ConversionUnitDPSolver::get_str_par( idx_type par )
 const
{
 return( f_inner[ 0 ]->get_str_par( par ) );
 }

Solver::idx_type ConversionUnitDPSolver::get_num_int_par( void ) const
{
 return( f_inner[ 0 ]->get_num_int_par() + 1 );
 }

Solver::idx_type ConversionUnitDPSolver::get_num_dbl_par( void ) const
{
 return( f_inner[ 0 ]->get_num_dbl_par() );
 }

Solver::idx_type ConversionUnitDPSolver::get_num_str_par( void ) const
{
 return( f_inner[ 0 ]->get_num_str_par() );
 }

int ConversionUnitDPSolver::get_dflt_int_par( idx_type par ) const
{
 if( par == f_inner[ 0 ]->get_num_int_par() )
  return( 1000 );
 return( f_inner[ 0 ]->get_dflt_int_par( par ) );
 }

double ConversionUnitDPSolver::get_dflt_dbl_par( idx_type par ) const
{
 return( f_inner[ 0 ]->get_dflt_dbl_par( par ) );
 }

const std::string & ConversionUnitDPSolver::get_dflt_str_par(
                                                      idx_type par ) const
{
 return( f_inner[ 0 ]->get_dflt_str_par( par ) );
 }

Solver::idx_type ConversionUnitDPSolver::int_par_str2idx(
                                          const std::string & name ) const
{
 if( name == "intMaxVertices" )
  return( f_inner[ 0 ]->get_num_int_par() );
 return( f_inner[ 0 ]->int_par_str2idx( name ) );
 }

Solver::idx_type ConversionUnitDPSolver::dbl_par_str2idx(
                                          const std::string & name ) const
{
 return( f_inner[ 0 ]->dbl_par_str2idx( name ) );
 }

Solver::idx_type ConversionUnitDPSolver::str_par_str2idx(
                                          const std::string & name ) const
{
 return( f_inner[ 0 ]->str_par_str2idx( name ) );
 }

const std::string & ConversionUnitDPSolver::int_par_idx2str(
                                                      idx_type idx ) const
{
 static const std::string name = "intMaxVertices";
 if( idx == f_inner[ 0 ]->get_num_int_par() )
  return( name );
 return( f_inner[ 0 ]->int_par_idx2str( idx ) );
 }

const std::string & ConversionUnitDPSolver::dbl_par_idx2str(
                                                      idx_type idx ) const
{
 return( f_inner[ 0 ]->dbl_par_idx2str( idx ) );
 }

const std::string & ConversionUnitDPSolver::str_par_idx2str(
                                                      idx_type idx ) const
{
 return( f_inner[ 0 ]->str_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- Solver INTERFACE -----------------------------*/
/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 // the exact class: a derived one may have rows the Solver ignores
 if( block && ( typeid( *block ) != typeid( ConversionUnitBlock ) ) )
  throw( std::runtime_error( classname() + "::set_Block: the Block is not "
                             "a ConversionUnitBlock" ) );

 delete_proxies();
 Solver::set_Block( block );
 f_loaded = f_costs_ok = f_fix_ok = f_has_sol = false;
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::delete_proxies( void )
{
 for( Index k = 0 ; k < 2 ; ++k ) {
  if( f_proxy[ k ] ) {
   f_proxy[ k ]->unregister_Solver( f_inner[ k ] );
   delete f_proxy[ k ];
   f_proxy[ k ] = nullptr;
   }
  for( auto & v : f_pushed[ k ] )
   v.clear();
  }
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::load_unit( void )
{
 auto b = static_cast< ConversionUnitBlock * >( f_Block );
 const std::string who = classname() + "::load_unit: ";

 delete_proxies();
 f_loaded = f_costs_ok = f_fix_ok = false;

 if( ! b->get_unit_commitment() )
  throw( std::logic_error( who + "the abstract representation of the "
                           "ConversionUnitBlock is required" ) );
 if( b->design_mode() == 'c' )
  throw( std::logic_error( who + "a continuous design is not supported" ) );

 const Index T = f_T = b->get_time_horizon();
 const Index G = b->get_number_generators();
 f_N = b->get_number_modules();
 f_tau0 = b->get_init_up_down_time();
 f_minup = b->get_min_up_time();
 f_mindown = b->get_min_down_time();
 f_init_on = ( f_tau0 > 0 ) ? b->get_initial_commitment() : 0;
 f_design = b->design_mode();
 if( f_tau0 > 0 )
  f_t0 = std::min( T , Index( f_tau0 ) >= f_minup ? Index( 0 )
                                                  : f_minup - f_tau0 );
 else
  f_t0 = std::min( T , Index( - f_tau0 ) >= f_mindown ? Index( 0 )
                                                      : f_mindown + f_tau0 );

 // the roles of the Variable - - - - - - - - - - - - - - - - - - - - - - - -
 f_role.clear();
 f_loc.assign( T , {} );
 f_head.clear();
 auto u = b->get_unit_commitment();
 auto v = b->get_start_up();
 auto w = b->get_shut_down();
 for( Index t = 0 ; t < T ; ++t ) {
  f_role[ & u[ t ] ] = { 'u' , t , 0 , 0 };
  f_role[ & v[ t ] ] = { 'v' , t , 0 , 0 };
  f_role[ & w[ t ] ] = { 'w' , t , 0 , 0 };
  }
 for( Index t = 0 ; t < T ; ++t ) {
  auto & loc = f_loc[ t ];
  for( Index g = 0 ; g < G ; ++g )
   loc.push_back( & b->get_operating_power( g , t ) );
  for( Index g = 0 ; g < G ; ++g ) {
   if( auto pr = b->get_primary_spinning_reserve( g ) )
    loc.push_back( pr + t );
   if( auto sr = b->get_secondary_spinning_reserve( g ) )
    loc.push_back( sr + t );
   }
  for( Index j = 0 ; j < loc.size() ; ++j )
   f_role[ loc[ j ] ] = { 'y' , t , j , 0 };
  }
 for( Index g = 0 ; g < G ; ++g )
  if( b->get_delay( g ) && ( ! b->is_cyclic_delay( g ) ) ) {
   auto p = b->get_active_power( g );
   for( Index s = 0 ; s < std::min( b->get_delay( g ) , T ) ; ++s ) {
    f_role[ p + s ] = { 'h' , s , 0 ,
                        b->get_initial_delayed_power( s , g ) };
    f_head.push_back( p + s );
    }
   }
 f_x = nullptr;
 if( b->has_design() ) {
  f_x = & b->get_design();
  f_role[ f_x ] = { 'x' , 0 , 0 , 0 };
  }

 // the rows - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // each row of an instant t, as ( a , cu , cv , cw , lhs , rhs ) with a the
 // coefficients of y_t; each row of the transition to t (a ramp), the same
 // with b those of y_{t-1} and cw that of w_t; the boxes of y_t
 struct Row {
  std::vector< std::pair< Index , double > > a , b;
  double cu = 0 , cv = 0 , cw = 0 , lhs , rhs;
  };
 std::vector< std::vector< Row > > rows( T ) , trans( T );
 std::vector< std::vector< double > > lb( T ) , ub( T );
 for( Index t = 0 ; t < T ; ++t ) {
  lb[ t ].assign( f_loc[ t ].size() , -INF );
  ub[ t ].assign( f_loc[ t ].size() , INF );
  for( Index j = 0 ; j < f_loc[ t ].size() ; ++j )
   if( f_loc[ t ][ j ]->is_positive() )
    lb[ t ][ j ] = 0;
  }
 f_w0_forbidden = false;
 f_xlo = -INF;
 f_xhi = INF;
 double big = 1;

 b->for_each_constraint_group( [ & ]( const auto & group ) {
  group.for_each( [ & ]( Constraint & c ) {
   if( c.is_relaxed() )
    return;
   if( auto o = dynamic_cast< OneVarConstraint * >( & c ) ) {
    auto it = f_role.find( dynamic_cast< const ColVariable * >(
                                               o->get_active_var( 0 ) ) );
    if( it == f_role.end() )
     throw( std::logic_error( who + "a bound of a Variable not of the "
                              "unit" ) );
    const auto & r = it->second;
    const double lo = o->get_lhs() , hi = o->get_rhs();
    if( r.kind == 'y' ) {
     lb[ r.t ][ r.j ] = std::max( lb[ r.t ][ r.j ] , lo );
     ub[ r.t ][ r.j ] = std::min( ub[ r.t ][ r.j ] , hi );
     if( lo > -INF )
      big = std::max( big , std::abs( lo ) );
     if( hi < INF )
      big = std::max( big , std::abs( hi ) );
     }
    if( ( r.kind == 'w' ) && ( r.t == 0 ) && ( hi < 0.5 ) )
     f_w0_forbidden = true;
    if( r.kind == 'x' ) {
     f_xlo = std::max( f_xlo , lo );
     f_xhi = std::min( f_xhi , hi );
     }
    return;
    }
   auto fr = dynamic_cast< FRowConstraint * >( & c );
   auto lf = fr ? dynamic_cast< LinearFunction * >( fr->get_function() )
                : nullptr;
   if( ! lf )
    throw( std::logic_error( who + "a Constraint that is not a linear "
                             "row" ) );
   Row row;
   double cst = lf->get_constant_term();
   Index t = 0 , tmin = T;
   bool cont = false;
   std::vector< std::tuple< Index , Index , double > > ys;
   std::vector< std::pair< char , Index > > bins;
   for( const auto & [ var , coef ] : lf->get_v_var() ) {
    auto it = f_role.find( var );
    if( it == f_role.end() )
     throw( std::logic_error( who + "a row with a Variable not of the "
                              "unit" ) );
    const auto & r = it->second;
    switch( r.kind ) {
     case( 'y' ):
      cont = true;
      t = std::max( t , r.t );
      tmin = std::min( tmin , r.t );
      ys.emplace_back( r.t , r.j , coef );
      break;
     case( 'h' ):
      cst += coef * r.val;
      break;
     default:
      bins.emplace_back( r.kind , r.t );
      if( r.kind == 'u' ) row.cu = coef;
      if( r.kind == 'v' ) row.cv = coef;
      if( r.kind == 'w' ) row.cw = coef;
     }
    }
   if( ! cont )
    return;  // a commitment or design row, said by the DP
   if( t > tmin + 1 )
    throw( std::logic_error( who + "a row couples the instants " +
                             std::to_string( tmin ) + " and " +
                             std::to_string( t ) ) );
   // a row of the transition to t has y_{t-1} (a constant if t = 0) and
   // w_t, one of the instant t has y_t alone and w_{t+1}
   const bool tr = ( tmin < t ) || std::any_of( bins.begin() , bins.end() ,
                     [ t ]( const auto & k ) {
                      return( ( k.first == 'w' ) && ( k.second == t ) ); } );
   for( const auto & [ k , s ] : bins )
    if( ( k == 'x' ) || ( ( k == 'u' ) && ( s != t ) ) ||
        ( ( k == 'v' ) && ( s != t ) ) ||
        ( ( k == 'w' ) && ( s != ( tr ? t : t + 1 ) ) ) )
     throw( std::logic_error( who + "a row of the instant " +
                              std::to_string( t ) + " has a commitment "
                              "Variable of another instant or the design" ) );
   for( const auto & [ s , j , coef ] : ys ) {
    ( s == t ? row.a : row.b ).emplace_back( j , coef );
    if( ! tr )
     big = std::max( big , std::abs( coef ) );
    }
   row.lhs = fr->get_lhs() - cst;
   row.rhs = fr->get_rhs() - cst;
   if( tr ) {
    trans[ t ].push_back( std::move( row ) );
    return;
    }
   if( row.lhs > -INF )
    big = std::max( big , std::abs( row.lhs ) );
   if( row.rhs < INF )
    big = std::max( big , std::abs( row.rhs ) );
   rows[ t ].push_back( std::move( row ) );
   } );
  } );

 if( f_design == 'a' ) {
  f_xlo = std::max( f_xlo , 0.0 );
  f_xhi = std::min( f_xhi , 1.0 );
  }
 if( f_design == 'b' ) {
  f_xlo = std::max( f_xlo , 0.0 );
  f_xhi = std::min( f_xhi , double( f_N ) );
  }
 f_xlo = std::ceil( f_xlo - 1e-9 );
 f_xhi = std::floor( f_xhi + 1e-9 );

 // the polytopes - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 f_polys.clear();
 f_poly_of.clear();
 f_poly_byv.clear();
 f_pid.assign( T , {} );
 const double B = 1e4 * big;
 for( Index t = 0 ; t < T ; ++t ) {
  const Index D = f_loc[ t ].size();
  std::vector< double > l( lb[ t ] ) , h( ub[ t ] );
  std::vector< bool > art( D , false );
  for( Index j = 0 ; j < D ; ++j ) {
   if( l[ j ] == -INF ) { l[ j ] = - B; art[ j ] = true; }
   if( h[ j ] == INF ) { h[ j ] = B; art[ j ] = true; }
   }
  for( Index sg = 0 ; sg < 4 ; ++sg ) {
   const double vv = ( sg & 1 ) ? 1 : 0;
   const double ww = ( ( sg & 2 ) && ( t + 1 < T ) ) ? 1 : 0;
   std::vector< double > H;
   for( const auto & r : rows[ t ] ) {
    const double c = r.cu + r.cv * vv + r.cw * ww;
    std::vector< double > a( D , 0 );
    for( const auto & [ j , coef ] : r.a )
     a[ j ] += coef;
    if( r.rhs < INF ) {
     H.insert( H.end() , a.begin() , a.end() );
     H.push_back( r.rhs - c );
     }
    if( r.lhs > -INF ) {
     for( auto aj : a )
      H.push_back( - aj );
     H.push_back( c - r.lhs );
     }
    }
   f_pid[ t ][ sg ] = make_poly( D , l , h , H );
   const auto & P = f_polys[ f_pid[ t ][ sg ] ];
   for( Index i = 0 ; i < P.nv ; ++i )
    for( Index j = 0 ; j < D ; ++j )
     if( art[ j ] && ( std::abs( P.V[ i * D + j ] ) >= 0.5 * B ) )
      throw( std::logic_error( who + "the region of the instant " +
                               std::to_string( t ) + " is unbounded" ) );
   }
  }

 // what the reduction to the ThermalUnitBlock cannot say - - - - - - - - -
 for( Index t = 0 ; t < T ; ++t ) {
  const auto & p = f_pid[ t ];
  const bool su = ( p[ pSU ] != p[ pIn ] ) , sd = ( p[ pSD ] != p[ pIn ] );
  // with N > 1 the rows of the instant bound y by a combination of the
  // counts of the modules in each position, a set that in general strictly
  // contains the Minkowski sum of the regions of the positions, hence whose
  // minimum is not the sum of those of the modules
  if( ( f_N > 1 ) && ( su || sd || ( p[ pSG ] != p[ pIn ] ) ) )
   throw( std::logic_error( who + "several modules with start-up or "
                            "shut-down limits are not supported" ) );
  if( f_polys[ p[ pIn ] ].nv == 0 )
   continue;  // the unit is off at t
  const Index from = ( ( f_tau0 > 0 ) && ( f_N > f_init_on ) ) ? 0 : f_t0;
  if( ( t >= from ) && ( f_polys[ p[ pSU ] ].nv == 0 ) )
   throw( std::logic_error( who + "a start-up at " + std::to_string( t ) +
                            " is infeasible while the unit can be on there"
                            ", which is not supported" ) );
  if( ( t + 1 < T ) && ( t + 1 >= std::min( from , f_t0 ) ) &&
      ( f_polys[ p[ pSD ] ].nv == 0 ) )
   throw( std::logic_error( who + "a shut-down at " + std::to_string( t +
                            1 ) + " is infeasible while the unit can be on "
                            "before it, which is not supported" ) );
  }

 // the ramps that cannot bind [see (3) in the file comment]- - - - - - - -
 // the range of a y over the union of the regions pos of the instant s,
 // false if it is empty
 auto range = [ & ]( Index s , std::initializer_list< Index > pos ,
                     const std::vector< std::pair< Index , double > > & a ,
                     double & lo , double & hi ) {
  lo = INF;
  hi = -INF;
  const Index D = f_loc[ s ].size();
  for( auto p : pos ) {
   const auto & P = f_polys[ f_pid[ s ][ p ] ];
   for( Index i = 0 ; i < P.nv ; ++i ) {
    double e = 0;
    for( const auto & [ j , coef ] : a )
     e += coef * P.V[ i * D + j ];
    lo = std::min( lo , e );
    hi = std::max( hi , e );
    }
   }
  return( lo <= hi );
  };
 // whether a module can be on (off) before the horizon; the sides of a
 // row of the transition to 0 are the terms of y_{-1}, of all the modules
 // on, hence beta / u_{-1} for one of them and 0 for one off
 const bool on0 = ( f_tau0 > 0 );
 const bool off0 = ( ! on0 ) || ( f_N > f_init_on );
 for( Index t = 0 ; t < T ; ++t )
  for( const auto & r : trans[ t ] )
   // c = 0: on at t - 1 and at t, 1: start-up, 2: shut-down, 3: off
   for( Index c = 0 ; c < 4 ; ++c ) {
    const bool prev = ( c == 0 ) || ( c == 2 ) , cur = ( c < 2 );
    if( ( ! t ) && ( prev ? ( ! on0 ) || ( ( c == 2 ) && f_w0_forbidden )
                          : ( ! off0 ) ) )
     continue;
    double lo = 0 , hi = 0 , l , h;
    if( cur ) {
     if( ! range( t , c ? std::initializer_list< Index >{ pSU , pSG }
                        : std::initializer_list< Index >{ pIn , pSD } ,
                  r.a , l , h ) )
      continue;
     lo += l;
     hi += h;
     }
    if( prev && t ) {
     if( ! range( t - 1 , c ? std::initializer_list< Index >{ pSD , pSG }
                            : std::initializer_list< Index >{ pIn , pSU } ,
                  r.b , l , h ) )
      continue;
     lo += l;
     hi += h;
     }
    const double k = ( c == 0 ) ? r.cu : ( c == 1 ) ? r.cu + r.cv
                   : ( c == 2 ) ? r.cw : 0;
    const double sc = t ? 1 : prev ? 1.0 / f_init_on : 0;
    const double rl = r.lhs * sc , rh = r.rhs * sc;
    const double tol = 1e-9 * ( big + std::abs( lo ) + std::abs( hi ) +
                                std::abs( k ) );
    if( ( ( r.rhs < INF ) && ( hi + k > rh + tol ) ) ||
        ( ( r.lhs > -INF ) && ( lo + k < rl - tol ) ) )
     throw( std::logic_error( who + "a ramp row of the instant " +
                              std::to_string( t ) + " can bind, which is "
                              "not supported" ) );
    }

 f_E.assign( T , {} );
 f_arg.assign( T , {} );
 f_loaded = true;
 }

/*--------------------------------------------------------------------------*/

ConversionUnitDPSolver::Index ConversionUnitDPSolver::make_poly( Index D ,
                                            const std::vector< double > & lb ,
                                            const std::vector< double > & ub ,
                                            const std::vector< double > & H )
{
 std::vector< double > key;
 key.reserve( 1 + 2 * D + H.size() );
 key.push_back( double( D ) );
 key.insert( key.end() , lb.begin() , lb.end() );
 key.insert( key.end() , ub.begin() , ub.end() );
 key.insert( key.end() , H.begin() , H.end() );
 auto it = f_poly_of.find( key );
 if( it != f_poly_of.end() )
  return( it->second );

 std::vector< Vtx > V;
 const std::size_t maxv = std::max( f_max_vertices , 1 );
 if( ! vertices( D , lb , ub , H , maxv , V ) )
  throw( std::logic_error( classname() + "::make_poly: a region has more "
                           "than intMaxVertices = " +
                           std::to_string( f_max_vertices ) +
                           " vertices" ) );
 // the same vertices written by other halfspaces are the same polytope,
 // which tells apart the positions whose regions really differ
 std::sort( V.begin() , V.end() , []( const Vtx & a , const Vtx & b ) {
  return( a.x < b.x ); } );
 Poly P;
 P.nv = V.size();
 P.V.reserve( P.nv * D );
 for( const auto & x : V )
  P.V.insert( P.V.end() , x.x.begin() , x.x.end() );
 std::vector< double > vkey( 1 , double( D ) );
 for( auto x : P.V )
  vkey.push_back( std::round( x * 1e9 ) / 1e9 );
 Index id;
 auto iv = f_poly_byv.find( vkey );
 if( iv != f_poly_byv.end() )
  id = iv->second;
 else {
  f_polys.push_back( std::move( P ) );
  id = f_polys.size() - 1;
  f_poly_byv.emplace( std::move( vkey ) , id );
  }
 f_poly_of.emplace( std::move( key ) , id );
 return( id );
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::load_costs( void )
{
 auto b = static_cast< ConversionUnitBlock * >( f_Block );
 const std::string who = classname() + "::load_costs: ";
 const Index T = f_T;

 auto obj = dynamic_cast< FRealObjective * >( b->get_objective() );
 if( ! obj )
  throw( std::logic_error( who + "the Objective is not there" ) );
 if( obj->get_sense() != Objective::eMin )
  throw( std::logic_error( who + "the Objective is not to be minimized" ) );

 f_pi.assign( T , {} );
 for( Index t = 0 ; t < T ; ++t )
  f_pi[ t ].assign( f_loc[ t ].size() , 0 );
 f_alpha.assign( T , 0 );
 f_cu.assign( T , 0 );
 f_cv.assign( T , 0 );
 f_cw.assign( T , 0 );
 f_cx = 0;
 f_quad = false;

 auto term = [ & ]( const ColVariable * var , double lin , double quad ) {
  auto it = f_role.find( var );
  if( it == f_role.end() )
   throw( std::logic_error( who + "the Objective has a Variable not of the "
                            "unit" ) );
  const auto & r = it->second;
  if( ( quad != 0 ) && ( r.kind != 'y' ) && ( r.kind != 'h' ) )
   throw( std::logic_error( who + "a quadratic cost of a commitment or of "
                            "the design" ) );
  switch( r.kind ) {
   case( 'y' ):
    f_pi[ r.t ][ r.j ] += lin;
    if( quad != 0 ) {
     if( ( f_loc[ r.t ].size() != 1 ) || ( f_N != 1 ) )
      throw( std::logic_error( who + "a quadratic cost is supported only "
                               "with one generator, one module and no "
                               "reserve" ) );
     f_alpha[ r.t ] += quad;
     f_quad = true;
     }
    break;
   case( 'h' ): f_const += ( lin + quad * r.val ) * r.val; break;
   case( 'u' ): f_cu[ r.t ] += lin; break;
   case( 'v' ): f_cv[ r.t ] += lin; break;
   case( 'w' ): f_cw[ r.t ] += lin; break;
   case( 'x' ): f_cx += lin; break;
   }
  };

 f_const = 0;
 auto f = obj->get_function();
 if( auto q = dynamic_cast< DQuadFunction * >( f ) ) {
  for( const auto & [ var , lin , quad ] : q->get_v_var() )
   term( var , lin , quad );
  }
 else
  if( auto l = dynamic_cast< LinearFunction * >( f ) ) {
   for( const auto & [ var , lin ] : l->get_v_var() )
    term( var , lin , 0 );
   }
  else
   throw( std::logic_error( who + "the Objective is neither a "
                            "DQuadFunction nor a LinearFunction" ) );
 f_const += f->get_constant_term();
 for( Index t = 0 ; t < T ; ++t )
  if( f_alpha[ t ] < 0 )
   throw( std::logic_error( who + "a negative quadratic cost" ) );

 f_costs_ok = true;
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::load_fixings( void )
{
 auto b = static_cast< ConversionUnitBlock * >( f_Block );
 const std::string who = classname() + "::load_fixings: ";
 const Index T = f_T;

 f_fix.assign( T , -1 );
 auto u = b->get_unit_commitment();
 auto v = b->get_start_up();
 auto w = b->get_shut_down();
 for( Index t = 0 ; t < T ; ++t ) {
  if( fixed( u[ t ] ) ) {
   if( f_N > 1 )
    throw( std::logic_error( who + "a fixed commitment of several modules "
                             "is not supported" ) );
   f_fix[ t ] = ( u[ t ].get_value() >= 0.5 ) ? 1 : 0;
   }
  if( fixed( v[ t ] ) || fixed( w[ t ] ) )
   throw( std::logic_error( who + "fixed start-up or shut-down Variable "
                            "are not supported" ) );
  for( auto y : f_loc[ t ] )
   if( fixed( *y ) )
    throw( std::logic_error( who + "fixed power or reserve Variable are "
                             "not supported" ) );
  }
 f_xfix = -1;
 if( f_x && fixed( *f_x ) )
  f_xfix = int( std::round( f_x->get_value() ) );

 f_fix_ok = true;
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::price( void )
{
 const Index T = f_T;
 for( Index t = 0 ; t < T ; ++t ) {
  const auto & pi = f_pi[ t ];
  const Index D = pi.size();
  for( Index sg = 0 ; sg < 4 ; ++sg ) {
   const Index id = f_pid[ t ][ sg ];
   Index prev = 0;
   for( ; prev < sg ; ++prev )
    if( f_pid[ t ][ prev ] == id )
     break;
   if( prev < sg ) {
    f_E[ t ][ sg ] = f_E[ t ][ prev ];
    f_arg[ t ][ sg ] = f_arg[ t ][ prev ];
    continue;
    }
   const auto & P = f_polys[ id ];
   if( ! P.nv ) {
    f_E[ t ][ sg ] = INF;
    f_arg[ t ][ sg ] = 0;
    continue;
    }
   if( f_alpha[ t ] > 0 ) {  // D == 1: the projection on the interval
    double lo = P.V[ 0 ] , hi = P.V[ 0 ];
    for( Index i = 1 ; i < P.nv ; ++i ) {
     lo = std::min( lo , P.V[ i ] );
     hi = std::max( hi , P.V[ i ] );
     }
    const double p = std::clamp( - pi[ 0 ] / ( 2 * f_alpha[ t ] ) , lo ,
                                 hi );
    f_E[ t ][ sg ] = ( f_alpha[ t ] * p + pi[ 0 ] ) * p;
    f_arg[ t ][ sg ] = p;
    continue;
    }
   double best = INF;
   Index arg = 0;
   for( Index i = 0 ; i < P.nv ; ++i ) {
    const double * x = P.V.data() + i * D;
    double val = 0;
    for( Index j = 0 ; j < D ; ++j )
     val += pi[ j ] * x[ j ];
    if( val < best ) {
     best = val;
     arg = i;
     }
    }
   f_E[ t ][ sg ] = best;
   f_arg[ t ][ sg ] = arg;
   }
  }
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::build_proxies( void )
{
 const Index T = f_T;
 for( Index k = 0 ; k < 2 ; ++k ) {
  // class 0: the initial state of the unit; class 1: the modules off since
  // long enough, only for a unit on before the horizon with modules off
  if( ( k == 1 ) && ( ( f_tau0 <= 0 ) ||
                      ( double( f_init_on ) >= ( f_design == 'b' ? f_xhi
                                                 : double( f_N ) ) ) ) )
   continue;
  const int tau0 = ( k == 0 ) ? f_tau0 : - int( f_mindown );

  // the data are written in a dataset in memory of the netCDF classic
  // format, which needs no HDF5, and read back by the factory, all under
  // the NcLock of the program since netCDF is not thread safe (the factory
  // within it, as Block::deserialize() of a file does); the rest of the
  // proxy is done after the dataset is closed and the NcLock given back
  auto blk = [ & ]() -> Block * {
   NcLock lock;
   int ncid;
   if( nc_create( "ConversionUnitDPSolver" ,
                  NC_DISKLESS | NC_64BIT_DATA | NC_CLOBBER , & ncid )
       != NC_NOERR )
    throw( std::runtime_error( classname() + "::build_proxies: cannot "
                               "create a netCDF dataset in memory" ) );
   struct NcClose {
    int id;
    ~NcClose() { nc_close( id ); }
    } nc_close_guard{ ncid };
   netCDF::NcGroup g( ncid );
   g.putAtt( "type" , "ThermalUnitBlock" );
   g.addDim( "TimeHorizon" , T );
   auto NI = g.addDim( "NumberIntervals" , T );
   auto put = [ & ]( const std::string & n ,
                     const std::vector< double > & v ) {
    g.addVar( n , netCDF::NcDouble() , NI ).putVar( v.data() );
    };
   const std::vector< double > zero( T , 0 ) , one( T , 1 );
   put( "MinPower" , zero );
   put( "MaxPower" , one );
   put( "StartUpLimit" , zero );
   put( "ShutDownLimit" , zero );
   put( "LinearTerm" , zero );
   put( "ConstTerm" , zero );
   put( "StartUpCost" , zero );
   put( "ShutDownCost" , zero );
   g.addVar( "InitUpDownTime" , netCDF::NcInt() ).putVar( & tau0 );
   const unsigned int mu = f_minup , md = f_mindown;
   g.addVar( "MinUpTime" , netCDF::NcUint() ).putVar( & mu );
   g.addVar( "MinDownTime" , netCDF::NcUint() ).putVar( & md );
   if( tau0 > 0 ) {
    const double ip = f_w0_forbidden ? 1 : 0;
    g.addVar( "InitialPower" , netCDF::NcDouble() ).putVar( & ip );
    }
   return( Block::new_Block( g ) );
  }();
  f_proxy[ k ] = dynamic_cast< ThermalUnitBlock * >( blk );
  if( ! f_proxy[ k ] ) {
   delete blk;
   throw( std::logic_error( classname() + "::build_proxies: the "
                            "ThermalUnitBlock was not built" ) );
   }
  f_proxy[ k ]->generate_abstract_variables();
  f_proxy[ k ]->register_Solver( f_inner[ k ] );
  for( auto & v : f_pushed[ k ] )
   v.assign( T , 0 );
  }
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::push_costs( void )
{
 const Index T = f_T;
 // the proxy has power in [ 0 , 1 ], 0 at the start-up and at the last
 // instant of a run, and linear cost alpha_t = delta_t <= 0 [see (2)]
 std::array< std::vector< double > , 4 > c;
 for( auto & v : c )
  v.assign( T , 0 );
 f_delta.assign( T , 0 );
 auto fin = []( double x ) { return( x < INF ); };
 for( Index t = 0 ; t < T ; ++t ) {
  const auto & e = f_E[ t ];
  if( ( f_minup <= 1 ) && ( t + 1 < T ) && fin( e[ pIn ] ) &&
      fin( e[ pSU ] ) && fin( e[ pSD ] ) ) {
   const double d = fin( e[ pSG ] ) ? e[ pSG ] - e[ pSU ] - e[ pSD ] +
                                      e[ pIn ] : INF;
   const double tol = d == INF ? 0 :
                      1e-9 * ( 1 + std::abs( e[ pSG ] ) +
                               std::abs( e[ pSU ] ) + std::abs( e[ pSD ] ) +
                               std::abs( e[ pIn ] ) );
   if( d > tol )
    f_delta[ t ] = d;  // left to the branching [see solve_class()]
   else
    c[ 3 ][ t ] = std::min( d , 0.0 );
   }
  c[ 0 ][ t ] = f_cu[ t ] + ( fin( e[ pIn ] ) ? e[ pIn ] : 0 ) - c[ 3 ][ t ];
  c[ 1 ][ t ] = f_cv[ t ] + ( fin( e[ pIn ] ) && fin( e[ pSU ] )
                              ? e[ pSU ] - e[ pIn ] : 0 ) + c[ 3 ][ t ];
  c[ 2 ][ t ] += f_cw[ t ];
  if( t + 1 < T )
   c[ 2 ][ t + 1 ] = ( fin( e[ pIn ] ) && fin( e[ pSD ] )
                       ? e[ pSD ] - e[ pIn ] : 0 ) + c[ 3 ][ t ];
  }

 for( Index k = 0 ; k < 2 ; ++k ) {
  auto pb = f_proxy[ k ];
  if( ! pb )
   continue;
  for( Index i = 0 ; i < 4 ; ++i ) {
   auto & old = f_pushed[ k ][ i ];
   Block::Subset nms;
   std::vector< double > val;
   // before the first free instant of the proxy its commitment is fixed,
   // and it has no start-up and shut-down costs there
   const Index from = ( ( i == 0 ) || ( i == 3 ) || ( k == 1 ) ) ? 0
                                                                : f_t0;
   for( Index t = from ; t < T ; ++t )
    if( c[ i ][ t ] != old[ t ] ) {
     nms.push_back( t );
     val.push_back( c[ i ][ t ] );
     old[ t ] = c[ i ][ t ];
     }
   if( nms.empty() )
    continue;
   std::span< const double > sp( val );
   switch( i ) {
    case( 0 ): pb->set_const_term( sp , std::move( nms ) , true ); break;
    case( 1 ): pb->set_startup_costs( sp , std::move( nms ) , true ); break;
    case( 2 ): pb->set_shutdown_costs( sp , std::move( nms ) , true ); break;
    default: pb->set_linear_term( sp , std::move( nms ) , true );
    }
   }
  }
 }

/*--------------------------------------------------------------------------*/

bool ConversionUnitDPSolver::push_fixings( Index k ,
                                           const std::vector< int > & fix )
{
 // the commitment of the proxy is fixed to 0 where the inside region is
 // empty and, for one module, where the unit is fixed, and as the node of
 // the branching says; the fixings of the proxy itself (its initial state)
 // are left alone, and a clash with any of them makes the node infeasible
 auto u = f_proxy[ k ]->get_commitment( 0 );
 bool ok = true;
 for( Index t = 0 ; t < f_T ; ++t ) {
  int want = f_fix[ t ];
  if( fix[ t ] >= 0 ) {
   if( ( want >= 0 ) && ( want != fix[ t ] ) )
    ok = false;
   want = fix[ t ];
   }
  if( f_polys[ f_pid[ t ][ pIn ] ].nv == 0 ) {
   if( want == 1 )
    ok = false;
   want = 0;
   }
  const bool ours = f_ourfix[ k ][ t ];
  if( want < 0 ) {
   if( ours ) {
    u[ t ].is_fixed( false );
    f_ourfix[ k ][ t ] = false;
    }
   continue;
   }
  const double val = want;
  if( u[ t ].is_fixed() && ( ! ours ) ) {
   if( std::abs( u[ t ].get_value() - val ) > 0.5 )
    ok = false;
   continue;
   }
  if( ours && ( u[ t ].get_value() == val ) )
   continue;
  if( ours )
   u[ t ].is_fixed( false );
  u[ t ].set_value( val );
  u[ t ].is_fixed( true );
  f_ourfix[ k ][ t ] = true;
  }
 return( ok );
 }

/*--------------------------------------------------------------------------*/

int ConversionUnitDPSolver::guts_of_process( const Modification * mod )
{
 if( dynamic_cast< const NBModification * >( mod ) )
  return( 3 );

 if( auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
  int what = 0;
  for( const auto & sub : gm->sub_Modifications() )
   what = std::max( what , guts_of_process( sub.get() ) );
  return( what );
  }

 auto b = static_cast< ConversionUnitBlock * >( f_Block );
 auto obj = dynamic_cast< FRealObjective * >( b->get_objective() );
 const Function * of = obj ? obj->get_function() : nullptr;

 if( auto fm = dynamic_cast< const FunctionMod * >( mod ) )
  return( fm->function() == of ? 1 : 3 );
 if( auto fm = dynamic_cast< const FunctionModVars * >( mod ) )
  return( fm->function() == of ? 1 : 3 );
 if( dynamic_cast< const VariableMod * >( mod ) )
  return( 2 );
 if( dynamic_cast< const BlockWeightMod * >( mod ) )
  return( 0 );
 if( auto cm = dynamic_cast< const ConversionUnitBlockMod * >( mod ) )
  switch( cm->type() ) {
   case( ConversionUnitBlockMod::eSetLinT ):
   case( ConversionUnitBlockMod::eSetQuadT ):
   case( ConversionUnitBlockMod::eSetPrCost ):
   case( ConversionUnitBlockMod::eSetScCost ):
   case( ConversionUnitBlockMod::eSetConstT ):
   case( ConversionUnitBlockMod::eSetSUC ):
   case( ConversionUnitBlockMod::eSetSDC ):
   case( ConversionUnitBlockMod::eSetInvCost ):
    return( 1 );
   default:
    return( 3 );
   }

 return( 3 );  // any other change of the unit: load it again
 }

/*--------------------------------------------------------------------------*/

bool ConversionUnitDPSolver::process_modifications( void )
{
 int what = 0;
 {
  FlagLock lck( f_mod_lock );
  for( const auto & mod : v_mod )
   what = std::max( what , guts_of_process( mod.get() ) );
  v_mod.clear();
  }

 if( what >= 3 )
  f_loaded = false;
 if( what >= 1 )
  f_costs_ok = false;
 if( what >= 2 )
  f_fix_ok = false;
 return( what > 0 );
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::classes_of( double x , double & nA ,
                                         double & nB ) const
{
 double built = double( f_N );
 if( f_design == 'a' )
  built = x * double( f_N );
 if( f_design == 'b' )
  built = x;
 if( f_tau0 > 0 ) {
  nA = double( f_init_on );
  nB = built - nA;
  }
 else {
  nA = built;
  nB = 0;
  }
 }

/*--------------------------------------------------------------------------*/

int ConversionUnitDPSolver::compute( bool changedvars )
{
 // the mutex is released however compute() ends, a throw included
 std::lock_guard< Solver > guard( *this );

 if( ! f_Block )
  throw( std::logic_error( classname() + "::compute: no Block" ) );

 f_has_sol = false;
 f_status = kError;
 f_lb = -INF;
 f_val = INF;

 {
  Block * lb = f_Block->is_owned_by( f_id ) ? nullptr : f_Block;
  if( lb && ( ! lb->read_lock() ) )
   throw( std::runtime_error( classname() + "::compute: unable to lock the "
                              "Block" ) );
  struct Unlock {
   Block * b;
   ~Unlock() { if( b ) b->read_unlock(); }
   } unlock{ lb };

  process_modifications();
  if( ! f_loaded )
   load_unit();
  if( ! f_costs_ok )
   load_costs();
  if( ! f_fix_ok )
   load_fixings();
  }

 price();
 if( ! f_proxy[ 0 ] ) {
  build_proxies();
  for( Index k = 0 ; k < 2 ; ++k )
   f_ourfix[ k ].assign( f_T , false );
  }
 push_costs();
 // the design candidates and the classes they need
 std::vector< double > xs = { 1 };
 if( f_design ) {
  if( f_xfix >= 0 )
   xs = { double( f_xfix ) };
  else
   if( f_xlo <= f_xhi )
    xs = ( f_xlo == f_xhi ) ? std::vector< double >{ f_xlo }
                            : std::vector< double >{ f_xhi , f_xlo };
   else
    xs.clear();
  }
 std::array< bool , 2 > need{ false , false };
 for( auto x : xs ) {
  double nA , nB;
  classes_of( x , nA , nB );
  need[ 0 ] = need[ 0 ] || ( nA > 0 );
  need[ 1 ] = need[ 1 ] || ( nB > 0 );
  }

 f_pool = ( f_N == 1 ) && ( ! f_design ) &&
          std::all_of( f_delta.begin() , f_delta.end() ,
                       []( double d ) { return( d == 0 ); } );
 std::array< double , 2 > V{ INF , INF } , L{ INF , INF };
 for( Index k = 0 ; k < 2 ; ++k ) {
  if( ! need[ k ] )
   continue;
  if( ! f_inner[ k ] || ! f_proxy[ k ] )
   throw( std::logic_error( classname() + "::compute: a class of modules "
                            "with no Solver" ) );
  const int st = solve_class( k , changedvars , V[ k ] , L[ k ] );
  if( ( st != kOK ) && ( st != kInfeasible ) )
   return( f_status = st );
  }

 // the best design, the larger at a tie
 double best = INF , lbest = INF;
 for( auto x : xs ) {
  double nA , nB;
  classes_of( x , nA , nB );
  if( ( nA < 0 ) || ( nB < 0 ) )
   continue;
  auto comb = [ & ]( const std::array< double , 2 > & v ) {
   double z = f_cx * x;
   if( nA > 0 ) z += nA * v[ 0 ];
   if( nB > 0 ) z += nB * v[ 1 ];
   return( z );
   };
  const double z = comb( V );
  if( z < best - 1e-12 * std::max( 1.0 , std::abs( z ) ) ) {
   best = z;
   f_xsol = x;
   f_n = { nA , nB };
   }
  lbest = std::min( lbest , comb( L ) );
  }

 if( best == INF ) {
  f_lb = f_val = INF;
  return( f_status = kInfeasible );
  }
 f_val = best + f_const;
 f_lb = lbest + f_const;
 f_has_sol = true;
 return( f_status = kOK );
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::capture( Index k )
{
 f_inner[ k ]->get_var_solution();
 auto u = f_proxy[ k ]->get_commitment( 0 );
 f_sched[ k ].resize( f_T );
 for( Index t = 0 ; t < f_T ; ++t )
  f_sched[ k ][ t ] = u[ t ].get_value() >= 0.5;
 }

/*--------------------------------------------------------------------------*/

int ConversionUnitDPSolver::solve_class( Index k , bool changedvars ,
                                         double & val , double & lb )
{
 /* With delta_t > 0 at some t, the proxy charges a run of one instant at t
  * delta_t less than it costs, hence its optimum is a lower bound: the
  * nodes of a best-first branching fix the commitment of the proxy so that
  * a run of one instant at t is either impossible (u_t = 0, or u_t = 1
  * with u_{t-1} = 1, or with u_{t-1} = 0 and u_{t+1} = 1) or forced, and
  * then paid delta_t on top; the four children partition the schedules of
  * the node, and a node whose schedule has no run of one instant at such
  * a t that it does not force is solved exactly. */
 const Index T = f_T;
 const bool before = ( k == 0 ) && ( f_tau0 > 0 );
 struct Node {
  double lb;
  double extra;
  std::vector< int > fix;
  std::vector< char > forced;
  };
 auto cmp = []( const Node & a , const Node & b ) { return( a.lb > b.lb ); };
 std::priority_queue< Node , std::vector< Node > , decltype( cmp ) > open(
                                                                       cmp );
 open.push( Node{ -INF , 0 , std::vector< int >( T , -1 ) ,
                  std::vector< char >( T , 0 ) } );
 val = lb = INF;
 const bool pool = f_pool && ( k == 0 );
 bool first = true;
 while( ! open.empty() ) {
  Node nd = open.top();
  open.pop();
  if( nd.lb >= val - 1e-9 * std::max( 1.0 , std::abs( val ) ) )
   break;
  if( ! push_fixings( k , nd.fix ) )
   continue;
  f_inner[ k ]->set_par( dblUpCutOff , pool ? f_up_cut - f_const : INF );
  const int st = f_inner[ k ]->compute( first && changedvars );
  first = false;
  if( st == kInfeasible )
   continue;
  if( ( st != kOK ) && ( st != kStopTime ) && ( st != kStopIter ) )
   return( st );
  const double v = f_inner[ k ]->get_var_value() + nd.extra;
  if( v >= val )
   continue;
  auto u = f_proxy[ k ]->get_commitment( 0 );
  auto on = [ & ]( Index t ) { return( u[ t ].get_value() >= 0.5 ); };
  double truev = v;
  Index br = T;
  for( Index t = 0 ; t + 1 < T ; ++t )
   if( ( f_delta[ t ] > 0 ) && ( ! nd.forced[ t ] ) && on( t ) &&
       ( ! on( t + 1 ) ) && ( t ? ! on( t - 1 ) : ! before ) ) {
    truev += f_delta[ t ];
    if( br == T )
     br = t;
    }
  if( truev < val ) {
   val = truev;
   lb = f_inner[ k ]->get_lb() + nd.extra;
   capture( k );
   }
  if( br == T )
   continue;
  // the four children of the run of one instant at br
  auto child = [ & ]( std::initializer_list< std::pair< Index , int > > f ,
                      bool force ) {
   Node c{ v , nd.extra , nd.fix , nd.forced };
   for( auto [ t , x ] : f ) {
    if( ( c.fix[ t ] >= 0 ) && ( c.fix[ t ] != x ) )
     return;
    c.fix[ t ] = x;
    }
   if( force ) {
    if( f_delta[ br ] == INF )
     return;
    c.extra += f_delta[ br ];
    c.lb += f_delta[ br ];
    c.forced[ br ] = 1;
    }
   open.push( std::move( c ) );
   };
  child( { { br , 0 } } , false );
  if( br ) {
   child( { { br , 1 } , { br - 1 , 1 } } , false );
   child( { { br , 1 } , { br - 1 , 0 } , { br + 1 , 1 } } , false );
   child( { { br , 1 } , { br - 1 , 0 } , { br + 1 , 0 } } , true );
   }
  else {
   child( { { br , 1 } , { br + 1 , 1 } } , false );
   child( { { br , 1 } , { br + 1 , 0 } } , true );
   }
  }
 if( val == INF ) {
  lb = INF;
  return( kInfeasible );
  }
 // with no branching the bound is that of the inner Solver, otherwise the
 // value, the search having closed the gap
 if( ! std::all_of( f_delta.begin() , f_delta.end() ,
                    []( double d ) { return( d == 0 ); } ) )
  lb = val;
 return( kOK );
 }

/*--------------------------------------------------------------------------*/

bool ConversionUnitDPSolver::new_var_solution( void )
{
 std::lock_guard< Solver > guard( *this );

 if( ( ! f_has_sol ) || ( ! f_pool ) || ( ! f_inner[ 0 ] ) )
  return( false );
 if( ! f_inner[ 0 ]->new_var_solution() )
  return( false );
 f_val = f_inner[ 0 ]->get_var_value() + f_const;
 capture( 0 );
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool ConversionUnitDPSolver::get_fixing_penalties(
 std::vector< std::tuple< ColVariable * , double , double > > & pen ,
 bool & exact ) const
{
 std::lock_guard< Solver > guard( const_cast< ConversionUnitDPSolver & >(
								  *this ) );
 if( ( ! f_has_sol ) || ( f_status != kOK ) || ( f_N != 1 ) || f_design ||
     ( ! std::all_of( f_delta.begin() , f_delta.end() ,
                      []( double d ) { return( d == 0 ); } ) ) )
  return( false );

 // the class of the module, on or off before the horizon
 const Index k = f_n[ 0 ] > 0 ? 0 : 1;
 const auto in = dynamic_cast< const ThermalUnitDPSolver * >( f_inner[ k ] );
 if( ( ! in ) || ( ! f_proxy[ k ] ) )
  return( false );
 std::vector< std::tuple< ColVariable * , double , double > > ip;
 bool ex = false;
 if( ! in->get_fixing_penalties( ip , ex ) )
  return( false );

 const Index T = f_T;
 ColVariable * pu = f_proxy[ k ]->get_commitment( 0 );
 std::vector< std::pair< double , double > > byt( T , { -1 , -1 } );
 for( const auto & [ v , p0 , p1 ] : ip ) {
  const auto t = v - pu;
  if( ( t >= 0 ) && ( t < std::ptrdiff_t( T ) ) )
   byt[ t ] = { p0 , p1 };
  }

 auto uu = static_cast< ConversionUnitBlock * >( f_Block )->
                                                     get_unit_commitment();
 pen.clear();
 for( Index t = 0 ; t < T ; ++t ) {
  if( f_fix[ t ] >= 0 )
   continue;
  if( byt[ t ].first >= 0 )
   pen.emplace_back( uu + t , byt[ t ].first , byt[ t ].second );
  else  // fixed in the inner Block only: the value it is fixed to
   if( pu[ t ].get_value() >= 0.5 )
    pen.emplace_back( uu + t , INF , 0.0 );
   else
    pen.emplace_back( uu + t , 0.0 , INF );
  }
 exact = ex;
 return( true );
 }

/*--------------------------------------------------------------------------*/

void ConversionUnitDPSolver::get_var_solution( Configuration * solc )
{
 if( ! f_has_sol )
  return;

 const Index T = f_T;
 std::vector< double > uu( T , 0 ) , vv( T , 0 ) , ww( T , 0 );
 std::vector< std::vector< double > > yy( T );
 for( Index t = 0 ; t < T ; ++t )
  yy[ t ].assign( f_loc[ t ].size() , 0 );

 for( Index k = 0 ; k < 2 ; ++k ) {
  if( f_n[ k ] <= 0 )
   continue;
  const auto & pu = f_sched[ k ];
  const bool before = ( k == 0 ) && ( f_tau0 > 0 );
  for( Index t = 0 ; t < T ; ++t ) {
   const bool on = pu[ t ];
   const bool prev = t ? bool( pu[ t - 1 ] ) : before;
   const bool next = ( t + 1 < T ) && pu[ t + 1 ];
   if( prev && ( ! on ) )
    ww[ t ] += f_n[ k ];
   if( ! on )
    continue;
   uu[ t ] += f_n[ k ];
   if( ! prev )
    vv[ t ] += f_n[ k ];
   const Index sg = ( prev ? 0 : 1 ) + ( ( ( t + 1 < T ) && ( ! next ) ) ? 2
                                                                         : 0 );
   const Index D = yy[ t ].size();
   if( f_alpha[ t ] > 0 )
    yy[ t ][ 0 ] += f_n[ k ] * f_arg[ t ][ sg ];
   else {
    const auto & P = f_polys[ f_pid[ t ][ sg ] ];
    const double * x = P.V.data() + Index( f_arg[ t ][ sg ] ) * D;
    for( Index j = 0 ; j < D ; ++j )
     yy[ t ][ j ] += f_n[ k ] * x[ j ];
    }
   }
  }

 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error( classname() + "::get_var_solution: unable to "
                             "lock the Block" ) );
 struct Unlock {
  Block * b;
  void * id;
  ~Unlock() { if( b ) b->unlock( id ); }
  } unlock{ owned ? nullptr : f_Block , f_id };

 auto b = static_cast< ConversionUnitBlock * >( f_Block );
 auto u = b->get_unit_commitment();
 auto v = b->get_start_up();
 auto w = b->get_shut_down();
 for( Index t = 0 ; t < T ; ++t ) {
  u[ t ].set_value( uu[ t ] );
  v[ t ].set_value( vv[ t ] );
  w[ t ].set_value( ww[ t ] );
  for( Index j = 0 ; j < f_loc[ t ].size() ; ++j )
   f_loc[ t ][ j ]->set_value( yy[ t ][ j ] );
  }
 for( auto h : f_head )
  h->set_value( f_role[ h ].val );
 if( f_x )
  f_x->set_value( f_xsol );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File ConversionUnitDPSolver.cpp ------------------*/
/*--------------------------------------------------------------------------*/
