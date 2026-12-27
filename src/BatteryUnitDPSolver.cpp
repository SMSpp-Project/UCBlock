/*--------------------------------------------------------------------------*/
/*---------------------- File BatteryUnitDPSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the BatteryUnitDPSolver class, the dynamic programming
 * Solver of a BatteryUnitBlock without the binary variables of the charge.
 * See the header for the mathematics.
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

#include "BatteryUnitDPSolver.h"

#include "BatteryUnitBlock.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include <algorithm>

#include <cmath>

#include <functional>

#include <mutex>

#include <tuple>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register BatteryUnitDPSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( BatteryUnitDPSolver );

/*--------------------------------------------------------------------------*/
/*------------------------------- CONSTANTS --------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

constexpr double INF = std::numeric_limits< double >::infinity();

// the kinds of Variable of the unit, the indices of v_var
enum { kP = 0 , kV , kA , kB , kR0 , kR1 , kD , kQ };

// the tolerance with which a point is in a domain, relative to its size
inline double tol_at( double x ) { return( 1e-9 * ( 1 + std::abs( x ) ) ); }

// releases the read lock of the Block b, if not nullptr, however the scope
// ends
struct ReadUnlock {
 Block * b;
 ~ReadUnlock() { if( b ) b->read_unlock(); }
 };

// releases the lock of the Block b held by id, if b is not nullptr
struct WriteUnlock {
 Block * b;
 void * id;
 ~WriteUnlock() { if( b ) b->unlock( id ); }
 };

}  // end( unnamed namespace )

/*--------------------------------------------------------------------------*/
/*------------------- OPERATIONS ON THE FUNCTIONS (PLF) --------------------*/
/*--------------------------------------------------------------------------*/

double BatteryUnitDPSolver::dom_lo( const PLF & F )
{
 return( F.x.empty() ? INF : ( F.sl == - INF ? F.x.front() : - INF ) );
 }

double BatteryUnitDPSolver::dom_hi( const PLF & F )
{
 return( F.x.empty() ? - INF : ( F.sr == INF ? F.x.back() : INF ) );
 }

/*--------------------------------------------------------------------------*/

double BatteryUnitDPSolver::eval( const PLF & F , double x )
{
 if( F.x.empty() )
  return( INF );

 if( x < F.x.front() ) {
  if( F.sl == - INF )
   return( F.x.front() - x <= tol_at( x ) ? F.f.front() : INF );
  return( F.f.front() + F.sl * ( x - F.x.front() ) );
  }

 if( x > F.x.back() ) {
  if( F.sr == INF )
   return( x - F.x.back() <= tol_at( x ) ? F.f.back() : INF );
  return( F.f.back() + F.sr * ( x - F.x.back() ) );
  }

 const auto i = Index( std::upper_bound( F.x.begin() , F.x.end() , x ) -
                       F.x.begin() ) - 1;
 if( i + 1 >= F.x.size() )
  return( F.f.back() );
 return( F.f[ i ] + F.s[ i ] * ( x - F.x[ i ] ) );
 }

/*--------------------------------------------------------------------------*/

double BatteryUnitDPSolver::slope_at( const PLF & F , double x )
{
 if( x < F.x.front() )
  return( F.sl );
 if( x >= F.x.back() )
  return( F.sr );
 const auto i = Index( std::upper_bound( F.x.begin() , F.x.end() , x ) -
                       F.x.begin() ) - 1;
 return( F.s[ i ] );
 }

/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::push( PLF & F , double x , double v )
{
 if( ! F.x.empty() ) {
  if( x <= F.x.back() )  // a point already there
   return;
  F.s.push_back( ( v - F.f.back() ) / ( x - F.x.back() ) );
  }
 F.x.push_back( x );
 F.f.push_back( v );
 }

/*--------------------------------------------------------------------------*/
// G( u ) = F( u / rho ); with rho = 0 the minimum of F at 0

void BatteryUnitDPSolver::scale( const PLF & F , double rho , PLF & G ,
                                 bool & unb )
{
 G = PLF();
 if( F.x.empty() )
  return;

 if( rho <= 0 ) {
  double arg;
  const double m = minimum( F , arg );
  if( m == - INF )
   unb = true;
  G.x.push_back( 0 );
  G.f.push_back( m );
  return;
  }

 G.x.reserve( F.x.size() );
 for( auto x : F.x )
  G.x.push_back( rho * x );
 G.f = F.f;
 G.s.reserve( F.s.size() );
 for( auto s : F.s )
  G.s.push_back( s / rho );
 G.sl = ( F.sl == - INF ) ? - INF : F.sl / rho;
 G.sr = ( F.sr == INF ) ? INF : F.sr / rho;
 }

/*--------------------------------------------------------------------------*/
// restricts F to [ L , U ]

void BatteryUnitDPSolver::clamp( PLF & F , double L , double U )
{
 if( F.x.empty() )
  return;

 double lo = std::max( L , dom_lo( F ) );
 double hi = std::min( U , dom_hi( F ) );
 if( lo > hi ) {
  if( std::isinf( lo ) || std::isinf( hi ) ||
      ( lo - hi > tol_at( std::max( std::abs( lo ) , std::abs( hi ) ) ) ) ) {
   F = PLF();
   return;
   }
  lo = hi = ( lo + hi ) / 2;
  }
 if( ( lo <= F.x.front() ) && ( hi >= F.x.back() ) ) {
  if( std::isfinite( lo ) && ( lo < F.x.front() ) ) {  // on the left ray
   F.f.insert( F.f.begin() , F.f.front() + F.sl * ( lo - F.x.front() ) );
   F.x.insert( F.x.begin() , lo );
   F.s.insert( F.s.begin() , F.sl );
   }
  if( std::isfinite( hi ) && ( hi > F.x.back() ) ) {  // on the right ray
   F.f.push_back( F.f.back() + F.sr * ( hi - F.x.back() ) );
   F.x.push_back( hi );
   F.s.push_back( F.sr );
   }
  if( std::isfinite( lo ) )
   F.sl = - INF;
  if( std::isfinite( hi ) )
   F.sr = INF;
  return;
  }

 // the pieces strictly inside ( lo , hi ), with lo and hi at the ends
 const Index n = F.x.size();
 Index i0 = 0;
 while( ( i0 < n ) && ( F.x[ i0 ] <= lo ) )
  ++i0;
 Index i1 = i0;
 while( ( i1 < n ) && ( F.x[ i1 ] < hi ) )
  ++i1;
 // the slope of the piece that holds a point between x[ k - 1 ] and x[ k ]
 auto sl_of = [ & ]( Index k ) {
  return( k == 0 ? F.sl : ( k >= n ? F.sr : F.s[ k - 1 ] ) );
  };

 PLF G;
 G.x.reserve( i1 - i0 + 2 );
 if( std::isfinite( lo ) ) {
  G.x.push_back( lo );
  G.f.push_back( eval( F , lo ) );
  }
 for( Index i = i0 ; i < i1 ; ++i ) {
  if( ! G.x.empty() )
   G.s.push_back( sl_of( i ) );
  G.x.push_back( F.x[ i ] );
  G.f.push_back( F.f[ i ] );
  }
 if( std::isfinite( hi ) && ( G.x.empty() || ( hi > G.x.back() ) ) ) {
  if( ! G.x.empty() )
   G.s.push_back( sl_of( i1 ) );
  G.x.push_back( hi );
  G.f.push_back( eval( F , hi ) );
  }
 G.sl = std::isinf( lo ) ? F.sl : - INF;
 G.sr = std::isinf( hi ) ? F.sr : INF;
 F = std::move( G );
 }

/*--------------------------------------------------------------------------*/
// the infimal convolution H( z ) = min_u { F( u ) + G( z - u ) }: its slopes
// are those of F and G merged, restricted to those that both allow

void BatteryUnitDPSolver::infconv( const PLF & F , double rho ,
                                   const PLF & G , PLF & H , bool & unb ,
                                   Trace * tr )
{
 H = PLF();
 if( F.x.empty() || G.x.empty() )
  return;

 // F( u / rho ): breakpoints times rho, slopes over rho
 const double Fsl = ( F.sl == - INF ) ? - INF : F.sl / rho;
 const double Fsr = ( F.sr == INF ) ? INF : F.sr / rho;
 auto Fx = [ & ]( Index i ) { return( rho * F.x[ i ] ); };
 auto Fs = [ & ]( Index i ) { return( F.s[ i ] / rho ); };

 const double S_lo = std::max( Fsl , G.sl );
 const double S_hi = std::min( Fsr , G.sr );
 if( S_lo > S_hi ) {  // the conjugates have disjoint domains: - INF
  unb = true;
  return;
  }

 // the breakpoint of a function where its right slope reaches S_lo
 auto start = [ S_lo ]( const PLF & P ) -> Index {
  if( P.sl >= S_lo )
   return( 0 );
  for( Index i = 0 ; i + 1 < P.x.size() ; ++i )
   if( P.s[ i ] >= S_lo )
    return( i );
  return( P.x.size() - 1 );
  };

 Index i = 0;  // the same as start() on F( u / rho )
 if( Fsl < S_lo ) {
  while( ( i + 1 < F.x.size() ) && ( Fs( i ) < S_lo ) )
   ++i;
  }
 Index j = start( G );
 const Index nF = F.x.size() - 1;
 const Index nG = G.x.size() - 1;
 H.x.reserve( nF + nG + 1 );
 H.x.push_back( Fx( i ) + G.x[ j ] );
 H.f.push_back( F.f[ i ] + G.f[ j ] );
 H.sl = S_lo;
 H.sr = S_hi;
 if( tr ) {
  tr->ij.clear();
  tr->ij.reserve( nF + nG + 1 );
  tr->ij.emplace_back( i , j );
  tr->lP = ( Fsl == S_lo );
  tr->rP = ( Fsr == S_hi );
  }

 for( ; ; ) {
  // the segments of slope >= S_hi are beyond the tail of the other one
  const bool okF = ( i < nF ) && ( Fs( i ) < S_hi );
  const bool okG = ( j < nG ) && ( G.s[ j ] < S_hi );
  if( ! ( okF || okG ) )
   break;
  double s , len;
  if( okF && ( ( ! okG ) || ( Fs( i ) <= G.s[ j ] ) ) ) {
   s = Fs( i );
   len = Fx( i + 1 ) - Fx( i );
   ++i;
   }
  else {
   s = G.s[ j ];
   len = G.x[ j + 1 ] - G.x[ j ];
   ++j;
   }
  if( len <= 0 ) {  // an empty piece: the same point
   if( tr )
    tr->ij.back() = { i , j };
   continue;
   }
  H.s.push_back( s );
  H.x.push_back( H.x.back() + len );
  H.f.push_back( H.f.back() + s * len );
  if( tr )
   tr->ij.emplace_back( i , j );
  }
 if( tr )
  tr->x = H.x;
 }

/*--------------------------------------------------------------------------*/

double BatteryUnitDPSolver::minimum( const PLF & F , double & arg )
{
 if( F.x.empty() )
  return( INF );
 if( ( F.sl > 0 ) || ( F.sr < 0 ) )
  return( - INF );
 for( Index i = 0 ; i + 1 < F.x.size() ; ++i )
  if( F.s[ i ] >= 0 ) {
   arg = F.x[ i ];
   return( F.f[ i ] );
   }
 arg = F.x.back();
 return( F.f.back() );
 }

/*--------------------------------------------------------------------------*/
// the lower convex envelope of the points ( Delta , cost ) plus the cone of
// the rays ( dDelta , dcost ) and of ( 0 , 1 )

void BatteryUnitDPSolver::hull( std::vector< std::pair< double , double > > &
                                pts ,
                                const std::vector< std::pair< double ,
                                                         double > > & rays ,
                                PLF & H , bool & unb )
{
 H = PLF();
 double sl = - INF;
 double sr = INF;
 for( const auto & [ dx , dc ] : rays ) {
  if( std::abs( dx ) <= 1e-12 * ( 1 + std::abs( dc ) ) ) {
   if( dc < - 1e-12 )
    unb = true;  // the cost decreases along a ray that keeps Delta
   continue;
   }
  if( dx > 0 )
   sr = std::min( sr , dc / dx );
  else
   sl = std::max( sl , dc / dx );
  }
 if( sl > sr )
  unb = true;
 if( pts.empty() )
  return;
 for( const auto & p : pts )
  if( p.second == - INF )
   unb = true;
 if( unb )
  return;

 std::sort( pts.begin() , pts.end() );
 std::vector< std::pair< double , double > > h;
 h.reserve( pts.size() );
 for( const auto & p : pts ) {
  if( ( ! h.empty() ) && ( p.first - h.back().first <= 1e-12 * ( 1 +
                                               std::abs( p.first ) ) ) ) {
   if( p.second < h.back().second )
    h.back().second = p.second;
   if( h.size() < 2 )
    continue;
   }
  else
   h.push_back( p );
  // the lower hull: the last point but one has to be strictly below the
  // segment joining its neighbours
  while( h.size() >= 3 ) {
   const auto & o = h[ h.size() - 3 ];
   const auto & a = h[ h.size() - 2 ];
   const auto & b = h.back();
   const double cr = ( a.first - o.first ) * ( b.second - o.second ) -
                     ( a.second - o.second ) * ( b.first - o.first );
   if( cr > 0 )
    break;
   h.erase( h.end() - 2 );
   }
  }

 auto slope = [ & ]( Index k ) {
  return( ( h[ k + 1 ].second - h[ k ].second ) /
          ( h[ k + 1 ].first - h[ k ].first ) );
  };
 while( ( h.size() >= 2 ) && ( slope( 0 ) < sl ) )
  h.erase( h.begin() );
 while( ( h.size() >= 2 ) && ( slope( h.size() - 2 ) > sr ) )
  h.pop_back();

 for( const auto & p : h )
  push( H , p.first , p.second );
 H.sl = sl;
 H.sr = sr;
 }

/*--------------------------------------------------------------------------*/
/*------------------------- THE PROBLEM OF AN INSTANT ----------------------*/
/*--------------------------------------------------------------------------*/

double BatteryUnitDPSolver::G_val( const Inst & d , double p ) const
{
 if( ( p < d.plo - tol_at( p ) ) || ( p > d.phi + tol_at( p ) ) )
  return( INF );

 double m = INF;  // the room of the rows (1) and (2)
 if( d.hi12 < INF )
  m = d.hi12 - p;
 if( d.lo12 > - INF )
  m = std::min( m , p - d.lo12 );
 if( m < - tol_at( p ) )
  return( INF );
 m = std::max( m , 0.0 );

 double val = d.cp * p;

 // the reserves of negative price fill the room, the cheapest first
 int ord[ 2 ] = { 0 , 1 };
 if( d.cr[ 1 ] < d.cr[ 0 ] )
  std::swap( ord[ 0 ] , ord[ 1 ] );
 for( int k : ord ) {
  if( v_var[ kR0 + k ].empty() )
   continue;
  if( d.rhi[ k ] < - tol_at( 0 ) )
   return( INF );
  if( d.cr[ k ] >= 0 )
   continue;
  const double take = std::min( std::max( d.rhi[ k ] , 0.0 ) , m );
  if( take == INF )
   return( - INF );
  val += d.cr[ k ] * take;
  m -= take;
  }

 // the deviation from the reference schedule
 if( ( ! v_var[ kD ].empty() ) && ( d.cd != 0 ) ) {
  if( d.cd < 0 )
   return( - INF );
  const double dv = std::max( { d.dlo , p - d.u , d.l - p } );
  if( dv == - INF )
   return( - INF );
  val += d.cd * dv;
  }

 return( val );
 }

/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::G_kinks( const Inst & d ,
                                   std::vector< double > & k ) const
{
 k = { d.plo , d.phi , d.lo12 , d.hi12 , ( d.lo12 + d.hi12 ) / 2 };

 int ord[ 2 ] = { 0 , 1 };
 if( d.cr[ 1 ] < d.cr[ 0 ] )
  std::swap( ord[ 0 ] , ord[ 1 ] );
 double S = 0;
 for( int i : ord )
  if( ( ! v_var[ kR0 + i ].empty() ) && ( d.cr[ i ] < 0 ) ) {
   S += std::max( d.rhi[ i ] , 0.0 );
   k.push_back( d.hi12 - S );
   k.push_back( d.lo12 + S );
   }

 if( ! v_var[ kD ].empty() ) {
  k.push_back( d.u );
  k.push_back( d.l );
  k.push_back( ( d.u + d.l ) / 2 );
  k.push_back( d.u + d.dlo );
  k.push_back( d.l - d.dlo );
  }

 k.erase( std::remove_if( k.begin() , k.end() , []( double x ) {
  return( ! std::isfinite( x ) ); } ) , k.end() );
 }

/*--------------------------------------------------------------------------*/
// h_t: the vertices of the cells of the cost in ( p^+ , p^- ), or in p
// without the split, and the rays of the recession cone, projected on
// ( Delta , cost ), and their lower convex envelope

void BatteryUnitDPSolver::build_h( Index t )
{
 const Inst & d = v_inst[ t ];
 bool unb = false;

 std::vector< double > kk;
 G_kinks( d , kk );
 const double pLo = std::max( d.plo , d.lo12 );
 const double pHi = std::min( d.phi , d.hi12 );

 // the slopes of the cost in p beyond all its breakpoints
 double far = 1;
 for( auto x : kk )
  far = std::max( far , std::abs( x ) + 1 );
 const double gP = G_val( d , far + 1 ) - G_val( d , far );
 const double gM = G_val( d , - far ) - G_val( d , - far - 1 );

 std::vector< std::pair< double , double > > pts , rays;

 if( ! f_split ) {
  // Delta = - kp p
  if( pLo <= pHi + tol_at( pHi ) ) {
   for( auto x : kk )
    if( ( x >= pLo - tol_at( x ) ) && ( x <= pHi + tol_at( x ) ) ) {
     const double p = std::clamp( x , pLo , std::max( pLo , pHi ) );
     pts.emplace_back( - d.kp * p , G_val( d , p ) );
     }
   if( pts.empty() ) {
    const double p = std::clamp( 0.0 , pLo , std::max( pLo , pHi ) );
    pts.emplace_back( - d.kp * p , G_val( d , p ) );
    }
   if( pHi == INF )
    rays.emplace_back( - d.kp , gP );
   if( pLo == - INF )
    rays.emplace_back( d.kp , - gM );
   }
  }
 else {
  // the lines a x + b y = c of the arrangement in ( p^+ , p^- ) = ( a , b )
  std::vector< std::tuple< double , double , double > > ln = {
   { 1 , 0 , d.alo } , { 1 , 0 , d.ahi } , { 0 , 1 , d.blo } ,
   { 0 , 1 , d.bhi } , { 1 , 1 , d.K } };
  for( auto x : kk )
   ln.emplace_back( 1 , -1 , x );
  ln.erase( std::remove_if( ln.begin() , ln.end() , []( const auto & l ) {
   return( ! std::isfinite( std::get< 2 >( l ) ) ); } ) , ln.end() );

  auto feasible = [ & ]( double a , double b ) {
   const double ta = tol_at( a ) , tb = tol_at( b ) , tab = ta + tb;
   return( ( a >= d.alo - ta ) && ( a <= d.ahi + ta ) &&
           ( b >= d.blo - tb ) && ( b <= d.bhi + tb ) &&
           ( a + b <= d.K + tab ) && ( a - b >= pLo - tab ) &&
           ( a - b <= pHi + tab ) );
   };
  auto add = [ & ]( double a , double b ) {
   if( ! feasible( a , b ) )
    return;
   const double val = G_val( d , a - b );
   if( val == INF )
    return;
   pts.emplace_back( - ( d.ka * a + d.kb * b + d.kp * ( a - b ) ) ,
                     d.ca * a + d.cb * b + val );
   };

  for( Index i = 0 ; i < ln.size() ; ++i )
   for( Index j = i + 1 ; j < ln.size() ; ++j ) {
    const auto [ a1 , b1 , c1 ] = ln[ i ];
    const auto [ a2 , b2 , c2 ] = ln[ j ];
    const double det = a1 * b2 - a2 * b1;
    if( det == 0 )
     continue;
    add( ( c1 * b2 - c2 * b1 ) / det , ( a1 * c2 - a2 * c1 ) / det );
    }
  if( pts.empty() )
   add( std::max( d.alo , 0.0 ) , std::max( d.blo , 0.0 ) );

  // the directions that can be rays: those of the lines through 0
  static const double dir[ 8 ][ 2 ] = { { 1 , 0 } , { -1 , 0 } , { 0 , 1 } ,
                                        { 0 , -1 } , { 1 , 1 } ,
                                        { -1 , -1 } , { 1 , -1 } ,
                                        { -1 , 1 } };
  if( ! pts.empty() )
   for( const auto & e : dir ) {
    const double da = e[ 0 ] , db = e[ 1 ] , dp = da - db;
    if( ( ( da > 0 ) && ( d.ahi < INF ) ) ||
        ( ( da < 0 ) && ( d.alo > - INF ) ) ||
        ( ( db > 0 ) && ( d.bhi < INF ) ) ||
        ( ( db < 0 ) && ( d.blo > - INF ) ) ||
        ( ( da + db > 0 ) && ( d.K < INF ) ) ||
        ( ( dp > 0 ) && ( pHi < INF ) ) || ( ( dp < 0 ) && ( pLo > - INF ) ) )
     continue;
    const double dc = d.ca * da + d.cb * db +
                      ( dp > 0 ? dp * gP : ( dp < 0 ? dp * gM : 0 ) );
    rays.emplace_back( - ( d.ka * da + d.kb * db + d.kp * dp ) , dc );
    }
  }

 if( ( gP == - INF ) || ( gM == - INF ) || std::isnan( gP ) ||
     std::isnan( gM ) )
  for( auto & r : rays )
   if( std::isnan( r.second ) || ( r.second == - INF ) )
    unb = true;

 hull( pts , rays , v_h[ t ] , unb );
 v_h_unb[ t ] = unb;
 }

/*--------------------------------------------------------------------------*/
// the Variable of the instant t at the intake, outtake and active power

void BatteryUnitDPSolver::fill_at( Index t , double pa , double pb ,
                                   double pp , Sched & S ) const
{
 const Inst & d = v_inst[ t ];
 S.p[ t ] = pp;
 S.a[ t ] = pa;
 S.b[ t ] = pb;

 double m = INF;
 if( d.hi12 < INF )
  m = d.hi12 - pp;
 if( d.lo12 > - INF )
  m = std::min( m , pp - d.lo12 );
 m = std::max( m , 0.0 );
 double r[ 2 ] = { 0 , 0 };
 int ord[ 2 ] = { 0 , 1 };
 if( d.cr[ 1 ] < d.cr[ 0 ] )
  std::swap( ord[ 0 ] , ord[ 1 ] );
 for( int k : ord )
  if( ( ! v_var[ kR0 + k ].empty() ) && ( d.cr[ k ] < 0 ) ) {
   r[ k ] = std::min( std::max( d.rhi[ k ] , 0.0 ) , m );
   m -= r[ k ];
   }
 S.r0[ t ] = r[ 0 ];
 S.r1[ t ] = r[ 1 ];

 double dv = std::max( { d.dlo , pp - d.u , d.l - pp } );
 S.d[ t ] = std::isinf( dv ) ? 0 : dv;

 if( d.cq > 0 )
  S.q[ t ] = d.qlo;
 else
  if( d.cq < 0 )
   S.q[ t ] = d.qhi;
  else
   S.q[ t ] = std::clamp( 0.0 , std::min( d.qlo , d.qhi ) , d.qhi );
 }

/*--------------------------------------------------------------------------*/
// the optimal Variable of the instant t with Delta_t = D: the cost along the
// line Delta_t( x ) = D is convex piecewise linear, with its breakpoints on
// the lines of the arrangement

void BatteryUnitDPSolver::recover_inst( Index t , double D , Sched & S )
 const
{
 const Inst & d = v_inst[ t ];
 std::vector< double > kk;
 G_kinks( d , kk );
 const double pLo = std::max( d.plo , d.lo12 );
 const double pHi = std::min( d.phi , d.hi12 );

 if( ! f_split ) {
  double p;
  if( d.kp != 0 )
   p = std::clamp( - D / d.kp , pLo , std::max( pLo , pHi ) );
  else {
   p = std::clamp( 0.0 , pLo , std::max( pLo , pHi ) );
   double best = G_val( d , p );
   for( auto x : kk )
    if( ( x >= pLo ) && ( x <= pHi ) ) {
     const double v = G_val( d , x );
     if( v < best ) {
      best = v;
      p = x;
      }
     }
   }
  fill_at( t , std::max( p , 0.0 ) , std::max( - p , 0.0 ) , p , S );
  return;
  }

 std::vector< std::tuple< double , double , double > > ln = {
  { 1 , 0 , d.alo } , { 1 , 0 , d.ahi } , { 0 , 1 , d.blo } ,
  { 0 , 1 , d.bhi } , { 1 , 1 , d.K } };
 for( auto x : kk )
  ln.emplace_back( 1 , -1 , x );
 ln.erase( std::remove_if( ln.begin() , ln.end() , []( const auto & l ) {
  return( ! std::isfinite( std::get< 2 >( l ) ) ); } ) , ln.end() );

 // the line of Delta: al a + be b = D
 const double al = - ( d.ka + d.kp );
 const double be = - ( d.kb - d.kp );

 double best = INF , ba = 0 , bb = 0;
 auto try_pt = [ & ]( double a , double b ) {
  const double ta = tol_at( a ) , tb = tol_at( b ) , tab = ta + tb;
  if( ( a < d.alo - ta ) || ( a > d.ahi + ta ) || ( b < d.blo - tb ) ||
      ( b > d.bhi + tb ) || ( a + b > d.K + tab ) || ( a - b < pLo - tab ) ||
      ( a - b > pHi + tab ) )
   return;
  const double val = d.ca * a + d.cb * b + G_val( d , a - b );
  if( val < best ) {
   best = val;
   ba = a;
   bb = b;
   }
  };

 if( ( al == 0 ) && ( be == 0 ) ) {  // Delta is 0 whatever x is
  for( Index i = 0 ; i < ln.size() ; ++i )
   for( Index j = i + 1 ; j < ln.size() ; ++j ) {
    const auto [ a1 , b1 , c1 ] = ln[ i ];
    const auto [ a2 , b2 , c2 ] = ln[ j ];
    const double det = a1 * b2 - a2 * b1;
    if( det != 0 )
     try_pt( ( c1 * b2 - c2 * b1 ) / det , ( a1 * c2 - a2 * c1 ) / det );
    }
  }
 else
  for( const auto & [ a2 , b2 , c2 ] : ln ) {
   const double det = al * b2 - a2 * be;
   if( det != 0 )
    try_pt( ( D * b2 - c2 * be ) / det , ( al * c2 - a2 * D ) / det );
   }

 if( best == INF )  // the line meets no other one: a point of it
  try_pt( al != 0 ? D / al : 0 , al != 0 ? 0 : D / be );

 ba = std::clamp( ba , d.alo , std::max( d.alo , d.ahi ) );
 bb = std::clamp( bb , d.blo , std::max( d.blo , d.bhi ) );
 fill_at( t , ba , bb , ba - bb , S );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- READING THE UNIT ------------------------------*/
/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 Solver::set_Block( block );

 if( block && ( typeid( *block ) != typeid( BatteryUnitBlock ) ) )
  throw( std::invalid_argument( "BatteryUnitDPSolver::set_Block: the Block "
                                "is not a BatteryUnitBlock" ) );
 f_reload = true;
 f_solved = false;
 f_has_sol = false;
 }

/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::load( void )
{
 auto bu = static_cast< BatteryUnitBlock * >( f_Block );
 T = bu->get_time_horizon();

 if( bu->get_const_storage_level().size() != T )
  throw( std::logic_error( "BatteryUnitDPSolver::load: the Variable of "
                           "the unit are not generated" ) );
 if( bu->has_design() )
  throw( std::logic_error( "BatteryUnitDPSolver::load: a unit with a "
                           "design variable is not solved" ) );
 if( ! bu->get_intake_outtake_binary_variables().empty() )
  throw( std::logic_error( "BatteryUnitDPSolver::load: a unit with the "
                           "binary variables of the charge is not solved, "
                           "its value functions not being convex" ) );
 if( ( ! bu->get_delta_ramp_up().empty() ) ||
     ( ! bu->get_delta_ramp_down().empty() ) )
  throw( std::logic_error( "BatteryUnitDPSolver::load: a unit with ramps "
                           "is not solved, the power would join the "
                           "state" ) );

 // the Variable, by kind - - - - - - - - - - - - - - - - - - - - - - - - - -

 auto take = [ & ]( int k , ColVariable * first , Index n ) {
  v_var[ k ].clear();
  if( first )
   for( Index t = 0 ; t < n ; ++t )
    v_var[ k ].push_back( first + t );
  };
 take( kP , bu->get_active_power( 0 ) , T );
 take( kV , T ? & bu->get_storage_level().front() : nullptr , T );
 auto & ol = bu->get_outtake_level();
 take( kA , ol.empty() ? nullptr : & ol.front() , T );
 auto & il = bu->get_intake_level();
 take( kB , il.empty() ? nullptr : & il.front() , T );
 take( kR0 , bu->get_primary_spinning_reserve( 0 ) , T );
 take( kR1 , bu->get_secondary_spinning_reserve( 0 ) , T );
 auto dv = bu->get_static_variable_v< ColVariable >( "v_absb_refschd" );
 take( kD , ( dv && ( ! dv->empty() ) ) ? & dv->front() : nullptr , T );
 take( kQ , bu->get_reactive_power( 0 ) , T );
 f_split = ! v_var[ kB ].empty();

 f_index.clear();
 for( int k = 0 ; k < 8 ; ++k )
  for( Index t = 0 ; t < v_var[ k ].size() ; ++t )
   f_index[ v_var[ k ][ t ] ] = { k , t };

 for( auto groups : { & bu->get_static_variable_groups() ,
                      & bu->get_dynamic_variable_groups() } )
  for( const auto & group : *groups )
   if( group )
    group->for_each( [ & ]( Variable & v ) {
     if( f_index.find( & v ) == f_index.end() )
      throw( std::logic_error( "BatteryUnitDPSolver::load: the unit has a "
                               "Variable that the Solver does not know" ) );
     } );

 // the bounds of the Variable- - - - - - - - - - - - - - - - - - - - - - - -

 v_inst.assign( T , Inst() );
 for( auto & d : v_inst ) {
  d.plo = d.lo12 = d.alo = d.blo = d.l = d.dlo = d.qlo = d.vlo = - INF;
  d.phi = d.hi12 = d.ahi = d.bhi = d.K = d.u = d.qhi = d.vhi = INF;
  d.rhi[ 0 ] = d.rhi[ 1 ] = INF;
  d.rho = d.beta = d.kp = d.ka = d.kb = 0;
  d.cp = d.ca = d.cb = d.cr[ 0 ] = d.cr[ 1 ] = d.cd = d.cq = d.cv = 0;
  }
 std::vector< double > rlo( 2 * T , - INF ) , dhi( T , INF );

 auto box = [ & ]( int k , Index t , double lo , double hi ) {
  Inst & d = v_inst[ t ];
  double * L , * U;
  switch( k ) {
   case( kP ): L = & d.plo; U = & d.phi; break;
   case( kV ): L = & d.vlo; U = & d.vhi; break;
   case( kA ): L = & d.alo; U = & d.ahi; break;
   case( kB ): L = & d.blo; U = & d.bhi; break;
   case( kR0 ): L = & rlo[ t ]; U = & d.rhi[ 0 ]; break;
   case( kR1 ): L = & rlo[ T + t ]; U = & d.rhi[ 1 ]; break;
   case( kD ): L = & d.dlo; U = & dhi[ t ]; break;
   default: L = & d.qlo; U = & d.qhi;
   }
  *L = std::max( *L , lo );
  *U = std::min( *U , hi );
  };

 for( int k = 0 ; k < 8 ; ++k )
  for( Index t = 0 ; t < v_var[ k ].size() ; ++t ) {
   const auto v = v_var[ k ][ t ];
   if( v->is_integer() )
    throw( std::logic_error( "BatteryUnitDPSolver::load: the unit has an "
                             "integer Variable" ) );
   if( v->is_fixed() )
    box( k , t , v->get_value() , v->get_value() );
   if( v->is_positive() )
    box( k , t , 0 , INF );
   if( v->is_negative() )
    box( k , t , - INF , 0 );
   }

 // the rows- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 const bool cyc_data = bu->get_initial_storage() < 0;
 const auto & strho = bu->get_standing_battery_rho();
 bool cyclic = false;

 auto refuse = []( const std::string & why ) {
  throw( std::logic_error( "BatteryUnitDPSolver::load: " + why ) );
  };

 auto row = [ & ]( Constraint & c ) {
  if( c.is_relaxed() )
   return;

  if( auto ov = dynamic_cast< OneVarConstraint * >( & c ) ) {
   const auto it = f_index.find( ov->get_active_var( 0 ) );
   if( it == f_index.end() )
    refuse( "a bound on a Variable that the Solver does not know" );
   box( it->second.first , it->second.second , ov->get_lhs() ,
        ov->get_rhs() );
   return;
   }

  auto fr = dynamic_cast< FRowConstraint * >( & c );
  auto lf = fr ? dynamic_cast< const LinearFunction * >( fr->get_function() )
               : nullptr;
  if( ! lf )
   refuse( "a Constraint that is neither a bound nor a linear row" );

  double lhs = fr->get_lhs() , rhs = fr->get_rhs();
  double cf[ 8 ] = { 0 , 0 , 0 , 0 , 0 , 0 , 0 , 0 };
  bool in[ 8 ] = { false , false , false , false , false , false , false ,
                   false };
  Index tf = Inf< Index >();  // the instant of the Variable but the level
  std::vector< std::pair< Index , double > > lev;
  int n = 0;
  for( const auto & [ var , coef ] : lf->get_v_var() ) {
   const auto it = f_index.find( var );
   if( it == f_index.end() )
    refuse( "a row with a Variable that the Solver does not know" );
   const auto [ k , t ] = it->second;
   if( k == kV ) {
    lev.emplace_back( t , coef );
    continue;
    }
   if( ( tf != Inf< Index >() ) && ( tf != t ) )
    refuse( "a row across instants, as a ramp" );
   tf = t;
   cf[ k ] += coef;
   in[ k ] = true;
   ++n;
   }

  // the balance (6)- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  if( ! lev.empty() ) {
   if( lhs != rhs )
    refuse( "a row on the level that is not an equality" );
   Index t;
   double cv = 0 , cw = 0;
   if( lev.size() == 1 ) {
    t = lev[ 0 ].first;
    cv = lev[ 0 ].second;
    if( ( t == 0 ) && ( T == 1 ) && cyc_data ) {
     // the cyclic row of a single instant has ( 1 - rho ) v_0
     const double r0 = strho.empty() ? 1.0 : strho[ 0 ];
     cv += r0;
     cw = - r0;
     cyclic = ( r0 > 0 );
     }
    }
   else
    if( lev.size() == 2 ) {
     auto [ i , ci ] = lev[ 0 ];
     auto [ j , cj ] = lev[ 1 ];
     auto prev_of = [ & ]( Index x ) { return( x == 0 ? T - 1 : x - 1 ); };
     bool own_i , own_j;
     if( tf != Inf< Index >() ) {
      own_i = ( i == tf );
      own_j = ( j == tf );
      }
     else {
      own_i = ( prev_of( i ) == j );
      own_j = ( prev_of( j ) == i );
      }
     if( own_i == own_j )
      refuse( "a row on two levels that is not a balance" );
     if( own_j ) {
      std::swap( i , j );
      std::swap( ci , cj );
      }
     if( prev_of( i ) != j )
      refuse( "a balance on two levels that are not consecutive" );
     t = i;
     cv = ci;
     cw = cj;
     if( t == 0 )
      cyclic = ( cw != 0 );
     }
    else
     refuse( "a row on more than two levels" );

   if( ( tf != Inf< Index >() ) && ( tf != t ) )
    refuse( "a balance across instants" );
   Inst & d = v_inst[ t ];
   if( d.bal )
    refuse( "two balances at an instant" );
   if( ( cv <= 0 ) || ( cw > 0 ) )
    refuse( "a balance whose coefficients are not those of (6)" );
   d.bal = true;
   d.rho = - cw / cv;
   d.beta = rhs / cv;
   d.kp = cf[ kP ] / cv;
   d.ka = cf[ kA ] / cv;
   d.kb = cf[ kB ] / cv;
   if( in[ kR0 ] || in[ kR1 ] || in[ kD ] || in[ kQ ] )
    refuse( "a balance with a Variable other than the flows" );
   return;
   }

  if( n == 0 )
   return;  // an empty row
  Inst & d = v_inst[ tf ];

  // a bound on one Variable
  if( n == 1 ) {
   int k = 0;
   while( ! in[ k ] )
    ++k;
   const double c0 = cf[ k ];
   if( c0 > 0 )
    box( k , tf , lhs / c0 , rhs / c0 );
   else
    if( c0 < 0 )
     box( k , tf , rhs / c0 , lhs / c0 );
    else
     if( ( lhs > 0 ) || ( rhs < 0 ) )
      refuse( "an empty row that is infeasible" );
   return;
   }

  // the rows (1) and (2) with the reserves
  if( in[ kP ] && ( in[ kR0 ] || in[ kR1 ] ) && ( ! in[ kA ] ) &&
      ( ! in[ kB ] ) && ( ! in[ kD ] ) && ( ! in[ kQ ] ) ) {
   const double c0 = cf[ kP ];
   if( c0 == 0 )
    refuse( "a row of the reserves without the active power" );
   double L = lhs / c0 , U = rhs / c0;
   if( c0 < 0 )
    std::swap( L , U );
   if( ( in[ kR0 ] != ( ! v_var[ kR0 ].empty() ) ) ||
       ( in[ kR1 ] != ( ! v_var[ kR1 ].empty() ) ) )
    refuse( "a row with only some of the reserves" );
   int sgn = 0;
   for( int k : { kR0 , kR1 } )
    if( in[ k ] ) {
     const double r = cf[ k ] / c0;
     const int s = ( r == 1 ) ? 1 : ( ( r == -1 ) ? -1 : 0 );
     if( ( s == 0 ) || ( sgn && ( s != sgn ) ) )
      refuse( "a row of the reserves of another shape than (1)-(2)" );
     sgn = s;
     }
   if( sgn > 0 ) {
    if( L > - INF )
     refuse( "a lower bound on the power plus the reserves" );
    d.hi12 = std::min( d.hi12 , U );
    }
   else {
    if( U < INF )
     refuse( "an upper bound on the power minus the reserves" );
    d.lo12 = std::max( d.lo12 , L );
    }
   return;
   }

  // the row (4)
  if( in[ kP ] && in[ kA ] && in[ kB ] && ( n == 3 ) ) {
   const double c0 = cf[ kP ];
   if( ( c0 == 0 ) || ( cf[ kA ] != - c0 ) || ( cf[ kB ] != c0 ) ||
       ( lhs != 0 ) || ( rhs != 0 ) )
    refuse( "a row on the power, intake and outtake other than (4)" );
   d.def = true;
   return;
   }

  // the converter (10)
  if( in[ kA ] && in[ kB ] && ( n == 2 ) ) {
   const double c0 = cf[ kA ];
   if( ( c0 <= 0 ) || ( cf[ kB ] != c0 ) || ( lhs / c0 > 0 ) )
    refuse( "a row on the intake and outtake other than (10)" );
   d.K = std::min( d.K , rhs / c0 );
   return;
   }

  // the deviation (11): normalized to the coefficient -1 of it
  if( in[ kP ] && in[ kD ] && ( n == 2 ) ) {
   const double c0 = - cf[ kD ];
   if( c0 == 0 )
    refuse( "a row of the deviation without it" );
   double L = lhs / c0 , U = rhs / c0;
   if( c0 < 0 )
    std::swap( L , U );
   const double s = cf[ kP ] / c0;
   if( ( L > - INF ) || ( ( s != 1 ) && ( s != -1 ) ) )
    refuse( "a row of the deviation of another shape than (11)" );
   if( s > 0 )
    d.u = std::min( d.u , U );
   else
    d.l = std::max( d.l , - U );
   return;
   }

  refuse( "a row of another shape than those of BatteryUnitBlock" );
  };

 for( auto groups : { & bu->get_static_constraint_groups() ,
                      & bu->get_dynamic_constraint_groups() } )
  for( const auto & group : *groups )
   if( group )
    group->for_each( std::function< void( Constraint & ) >( row ) );

 for( Index t = 0 ; t < T ; ++t ) {
  const Inst & d = v_inst[ t ];
  if( ! d.bal )
   refuse( "an instant without its balance" );
  if( f_split && ( ! d.def ) )
   refuse( "an instant without the row (4)" );
  if( ( ! v_var[ kR0 ].empty() ) && ( rlo[ t ] > 0 ) )
   refuse( "a reserve with a positive lower bound" );
  if( ( ! v_var[ kR1 ].empty() ) && ( rlo[ T + t ] > 0 ) )
   refuse( "a reserve with a positive lower bound" );
  if( ( ! v_var[ kD ].empty() ) && ( dhi[ t ] < INF ) )
   refuse( "a deviation with an upper bound" );
  }

 f_cyclic = cyclic;
 if( f_cyclic && ( std::isinf( v_inst[ T - 1 ].vlo ) ||
                   std::isinf( v_inst[ T - 1 ].vhi ) ) )
  refuse( "a cyclic level with an infinite bound at the last instant" );

 read_costs( false );

 v_h.assign( T , PLF() );
 v_h_unb.assign( T , false );
 v_F.assign( T , PLF() );
 v_tr.assign( T , Trace() );
 for( Index t = 0 ; t < T ; ++t )
  build_h( t );

 f_sol.v.assign( T , 0 );
 f_sol.p = f_sol.a = f_sol.b = f_sol.r0 = f_sol.r1 = f_sol.d = f_sol.q =
  f_sol.v;
 f_first = 0;
 f_reload = f_reprice = false;
 f_solved = false;
 }

/*--------------------------------------------------------------------------*/
// reads the prices from the Objective; with check, the instants whose price
// changed have h_t built again, and the recursion resumes from the first

void BatteryUnitDPSolver::read_costs( bool check )
{
 auto obj = dynamic_cast< FRealObjective * >( f_Block->get_objective() );
 if( ! obj )
  throw( std::logic_error( "BatteryUnitDPSolver::read_costs: the Objective "
                           "is not an FRealObjective" ) );
 if( obj->get_sense() != Objective::eMin )
  throw( std::logic_error( "BatteryUnitDPSolver::read_costs: the Objective "
                           "is not to be minimized" ) );
 auto lf = dynamic_cast< const LinearFunction * >( obj->get_function() );
 if( ! lf )
  throw( std::logic_error( "BatteryUnitDPSolver::read_costs: the Objective "
                           "is not a LinearFunction" ) );

 std::vector< double > c( 8 * T , 0 );
 for( const auto & [ var , coef ] : lf->get_v_var() ) {
  const auto it = f_index.find( var );
  if( it == f_index.end() )
   throw( std::logic_error( "BatteryUnitDPSolver::read_costs: the Objective "
                            "has Variable that are not of the unit" ) );
  const auto [ k , t ] = it->second;
  c[ 8 * t + k ] += coef;
  }

 f_const = lf->get_constant_term();
 f_q_bad = 0;
 Index first = T;
 for( Index t = 0 ; t < T ; ++t ) {
  Inst & d = v_inst[ t ];
  const double * ct = & c[ 8 * t ];
  const bool changed = ( d.cp != ct[ kP ] ) || ( d.ca != ct[ kA ] ) ||
                       ( d.cb != ct[ kB ] ) || ( d.cr[ 0 ] != ct[ kR0 ] ) ||
                       ( d.cr[ 1 ] != ct[ kR1 ] ) || ( d.cd != ct[ kD ] ) ||
                       ( d.cv != ct[ kV ] );
  d.cv = ct[ kV ];
  d.cp = ct[ kP ];
  d.ca = ct[ kA ];
  d.cb = ct[ kB ];
  d.cr[ 0 ] = ct[ kR0 ];
  d.cr[ 1 ] = ct[ kR1 ];
  d.cd = ct[ kD ];
  d.cq = ct[ kQ ];
  if( ! v_var[ kQ ].empty() ) {  // the reactive power is separate
   if( d.qlo > d.qhi )
    f_q_bad = 1;
   const double q = ( d.cq > 0 ) ? d.qlo : ( d.cq < 0 ? d.qhi : 0 );
   if( ( d.cq != 0 ) && std::isinf( q ) )
    f_q_bad = std::max( f_q_bad , 2 );
   else
    f_const += ( d.cq != 0 ) ? d.cq * q : 0;
   }
  if( check && changed ) {
   build_h( t );
   first = std::min( first , t );
   }
  }
 if( check )
  f_first = std::min( f_first , f_cyclic ? Index( 0 ) : first );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ HANDLING THE MODIFICATIONS ----------------------*/
/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::classify( const Modification * mod )
{
 if( auto gm = dynamic_cast< const GroupModification * >( mod ) ) {
  for( const auto & sub : gm->sub_Modifications() )
   classify( sub.get() );
  return;
  }

 f_solved = false;

 Function * of = nullptr;
 if( auto obj = dynamic_cast< FRealObjective * >( f_Block->get_objective() ) )
  of = obj->get_function();

 if( auto fm = dynamic_cast< const FunctionMod * >( mod ) ) {
  if( of && ( fm->function() == of ) )
   f_reprice = true;  // the prices, read again
  else
   f_reload = true;   // the coefficients of a row
  return;
  }

 // the Objective follows a new "Cost", with a FunctionMod of its own
 if( auto bm = dynamic_cast< const BatteryUnitBlockMod * >( mod ) )
  if( bm->type() == BatteryUnitBlockMod::eSetCost )
   return;

 f_reload = true;  // anything else: the unit is read again
 }

/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::process_modifications( void )
{
 FlagLock lck( f_mod_lock );

 for( const auto & mod : v_mod )
  classify( mod.get() );
 v_mod.clear();
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- THE DP ---------------------------------*/
/*--------------------------------------------------------------------------*/
// F_t for t >= t0; F_{-1} is the indicator of 0, or - lambda w on the bounds
// of the last level with the cyclic level

int BatteryUnitDPSolver::forward( Index t0 , double lambda )
{
 bool unb = false;
 for( Index t = t0 ; t < T ; ++t ) {
  const Inst & d = v_inst[ t ];
  PLF prev;  // F_{t-1}, unscaled unless rho_t = 0
  const PLF * pp = & prev;
  double rho = d.rho;
  if( t > 0 ) {
   if( rho > 0 )
    pp = & v_F[ t - 1 ];
   else {
    scale( v_F[ t - 1 ] , 0 , prev , unb );
    rho = 1;
    }
   }
  else
   if( f_cyclic ) {
    const Inst & e = v_inst[ T - 1 ];
    push( prev , e.vlo , - lambda * e.vlo );
    push( prev , e.vhi , - lambda * e.vhi );
    if( rho <= 0 ) {
     PLF tmp;
     scale( prev , 0 , tmp , unb );
     prev = std::move( tmp );
     rho = 1;
     }
    }
   else {
    prev.x.push_back( 0 );
    prev.f.push_back( 0 );
    rho = 1;
    }

  unb = unb || v_h_unb[ t ];
  PLF & F = v_F[ t ];
  if( ! unb )
   infconv( *pp , rho , v_h[ t ] , F , unb , & v_tr[ t ] );
  if( unb )
   break;
  for( auto & x : F.x )
   x += d.beta;
  clamp( F , d.vlo , d.vhi );
  if( F.x.empty() )
   return( kInfeasible );
  if( d.cv != 0 ) {  // the price of the level
   for( Index i = 0 ; i < F.x.size() ; ++i )
    F.f[ i ] += d.cv * F.x[ i ];
   for( auto & s : F.s )
    s += d.cv;
   if( F.sl > - INF )
    F.sl += d.cv;
   if( F.sr < INF )
    F.sr += d.cv;
   }
  }

 if( ! unb )
  return( kOK );

 // - INF somewhere: unbounded if the levels can be followed to the end
 double lo = 0 , hi = 0;
 for( Index t = 0 ; t < T ; ++t ) {
  const Inst & d = v_inst[ t ];
  const PLF & h = v_h[ t ];
  if( t == 0 && f_cyclic ) {
   const Inst & e = v_inst[ T - 1 ];
   lo = d.rho * e.vlo;
   hi = d.rho * e.vhi;
   }
  else
   if( t > 0 ) {
    lo *= d.rho;
    hi *= d.rho;
    }
  if( h.x.empty() && ( ! v_h_unb[ t ] ) )
   return( kInfeasible );
  // the domain of an unbounded h_t is that of its points and rays
  const double hl = h.x.empty() ? - INF : dom_lo( h );
  const double hh = h.x.empty() ? INF : dom_hi( h );
  lo = std::max( lo + hl + d.beta , d.vlo );
  hi = std::min( hi + hh + d.beta , d.vhi );
  if( lo > hi + tol_at( hi ) )
   return( kInfeasible );
  }
 return( kUnbounded );
 }

/*--------------------------------------------------------------------------*/
// the u = rho_t w that attains F_t( v ) at y = v - beta_t, w being returned:
// the piece of the infimal convolution that holds y says it [see Trace]

double BatteryUnitDPSolver::split_prev( Index t , double y , double lambda ,
                                        double & w ) const
{
 const Inst & d = v_inst[ t ];
 PLF W;  // F_{-1} of the cyclic level
 if( t == 0 ) {
  const Inst & e = v_inst[ T - 1 ];
  push( W , e.vlo , - lambda * e.vlo );
  push( W , e.vhi , - lambda * e.vhi );
  }
 const PLF & P = ( t > 0 ) ? v_F[ t - 1 ] : W;  // F_{t-1}, unscaled

 if( d.rho <= 0 ) {
  minimum( P , w );
  return( 0 );
  }

 const Trace & tr = v_tr[ t ];
 const auto & x = tr.x;
 if( y <= x.front() ) {  // the left tail, or y at the first point
  const auto i = tr.ij.front().first;
  w = P.x[ i ] + ( tr.lP ? ( y - x.front() ) / d.rho : 0 );
  }
 else
  if( y >= x.back() ) {  // the right tail
   const auto i = tr.ij.back().first;
   w = P.x[ i ] + ( tr.rP ? ( y - x.back() ) / d.rho : 0 );
   }
  else {
   const auto k = Index( std::upper_bound( x.begin() , x.end() , y ) -
                         x.begin() ) - 1;
   const auto i = tr.ij[ k ].first;
   if( tr.ij[ k + 1 ].first > i )  // a piece of P
    w = P.x[ i ] + ( y - x[ k ] ) / d.rho;
   else
    w = P.x[ i ];
   }
 w = std::clamp( w , dom_lo( P ) , std::max( dom_lo( P ) , dom_hi( P ) ) );
 return( d.rho * w );
 }

/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::backward( double lambda , Sched & S )
{
 S.v.assign( T , 0 );
 S.p = S.a = S.b = S.r0 = S.r1 = S.d = S.q = S.v;

 PLF fin = v_F[ T - 1 ];
 if( f_cyclic ) {
  for( Index i = 0 ; i < fin.x.size() ; ++i )
   fin.f[ i ] += lambda * fin.x[ i ];
  for( auto & s : fin.s )
   s += lambda;
  if( fin.sl > - INF )
   fin.sl += lambda;
  if( fin.sr < INF )
   fin.sr += lambda;
  }
 double v = 0;
 minimum( fin , v );

 for( Index t = T ; t-- > 0 ; ) {
  S.v[ t ] = v;
  const double y = v - v_inst[ t ].beta;
  double w = 0;
  double u = 0;
  if( ( t > 0 ) || f_cyclic )
   u = split_prev( t , y , lambda , w );
  recover_inst( t , y - u , S );
  if( t > 0 )
   v = w;
  else
   S.w = w;
  }

 S.cost = f_const;
 for( Index t = 0 ; t < T ; ++t ) {
  const Inst & d = v_inst[ t ];
  S.cost += d.cp * S.p[ t ] + d.ca * S.a[ t ] + d.cb * S.b[ t ] +
            d.cr[ 0 ] * S.r0[ t ] + d.cr[ 1 ] * S.r1[ t ] + d.cd * S.d[ t ] +
            d.cv * S.v[ t ];
  }
 }

/*--------------------------------------------------------------------------*/
// the cyclic level: the maximum of the concave theta( lambda ) by the
// intersection of the tangents [see the header]

int BatteryUnitDPSolver::solve_cyclic( void )
{
 const Inst & e = v_inst[ T - 1 ];
 const double gtol = 1e-9 * std::max( { 1.0 , std::abs( e.vlo ) ,
                                        std::abs( e.vhi ) } );

 struct Pt { double lam , th , g; Sched S; };
 auto at = [ & ]( double lam , Pt & P ) {
  const int st = forward( 0 , lam );
  if( st != kOK )
   return( st );
  P.lam = lam;
  backward( lam , P.S );
  P.g = P.S.v[ T - 1 ] - P.S.w;
  // theta: the Lagrangian value of the relaxed optimum
  P.th = P.S.cost + lam * P.g;
  return( int( kOK ) );
  };
 auto mix = [ & ]( const Pt & A , const Pt & B , Sched & S ) {
  const double al = B.g / ( B.g - A.g );  // al A.g + ( 1 - al ) B.g = 0
  auto comb = [ al ]( const std::vector< double > & x ,
                      const std::vector< double > & y ,
                      std::vector< double > & z ) {
   z.resize( x.size() );
   for( Index i = 0 ; i < x.size() ; ++i )
    z[ i ] = al * x[ i ] + ( 1 - al ) * y[ i ];
   };
  comb( A.S.v , B.S.v , S.v );
  comb( A.S.p , B.S.p , S.p );
  comb( A.S.a , B.S.a , S.a );
  comb( A.S.b , B.S.b , S.b );
  comb( A.S.r0 , B.S.r0 , S.r0 );
  comb( A.S.r1 , B.S.r1 , S.r1 );
  comb( A.S.d , B.S.d , S.d );
  S.q = A.S.q;
  S.w = al * A.S.w + ( 1 - al ) * B.S.w;
  S.cost = al * A.S.cost + ( 1 - al ) * B.S.cost;
  };

 Pt P;
 int st = at( f_lambda , P );
 if( st != kOK )
  return( st );
 if( std::abs( P.g ) <= gtol ) {
  f_sol = P.S;
  f_lb = f_ub = P.th;
  return( kOK );
  }

 // the bracket: L with g > 0, R with g < 0
 double scl = 1;
 for( const auto & d : v_inst )
  scl = std::max( { scl , std::abs( d.cp ) , std::abs( d.ca ) ,
                    std::abs( d.cb ) } );
 Pt L , R;
 Pt & first = ( P.g > 0 ) ? L : R;
 Pt & other = ( P.g > 0 ) ? R : L;
 const double dir = ( P.g > 0 ) ? 1 : -1;
 first = P;
 double step = std::abs( P.lam ) + scl;
 bool found = false;
 for( int k = 0 ; k < 64 ; ++k , step *= 2 ) {
  Pt Q;
  st = at( first.lam + dir * step , Q );
  if( st != kOK )
   return( st );
  if( dir * Q.g <= 0 ) {
   other = std::move( Q );
   found = true;
   break;
   }
  first = std::move( Q );
  }
 if( ! found )  // v_{T-1} - w never changes sign: no cyclic schedule
  return( kInfeasible );

 double best = std::max( L.th , R.th );
 if( std::abs( other.g ) <= gtol ) {
  f_sol = other.S;
  f_lb = f_ub = other.th;
  f_lambda = other.lam;
  return( kOK );
  }

 const int maxit = ( f_max_iter == Inf< int >() ) ? 1000 : f_max_iter;
 for( int it = 0 ; it < maxit ; ++it ) {
  const double lam = ( R.th - L.th + L.g * L.lam - R.g * R.lam ) /
                     ( L.g - R.g );
  if( ! ( ( lam > L.lam ) && ( lam < R.lam ) ) )
   break;  // the rounding: L and R meet at the optimum
  const double ub = L.th + L.g * ( lam - L.lam );
  Pt N;
  st = at( lam , N );
  if( st != kOK )
   return( st );
  best = std::max( best , N.th );
  if( ( ub - N.th <= f_rel_acc * std::max( 1.0 , std::abs( ub ) ) ) ||
      ( std::abs( N.g ) <= gtol ) ) {
   if( std::abs( N.g ) <= gtol )
    f_sol = N.S;
   else
    mix( N , N.g > 0 ? R : L , f_sol );
   f_lb = std::min( N.th , f_sol.cost );
   f_ub = f_sol.cost;
   f_lambda = lam;
   return( kOK );
   }
  if( N.g > 0 )
   L = std::move( N );
  else
   R = std::move( N );
  }

 // the two last tangents meet at the optimum up to the rounding, or the
 // steps have ended: the combination of L and R is feasible
 mix( L , R , f_sol );
 f_lb = std::min( best , f_sol.cost );
 f_ub = f_sol.cost;
 f_lambda = ( L.lam + R.lam ) / 2;
 return( f_ub - f_lb <= 1e-9 * std::max( 1.0 , std::abs( f_ub ) )
         ? int( kOK ) : int( kStopIter ) );
 }

/*--------------------------------------------------------------------------*/
/*--------------------------- Solver INTERFACE -----------------------------*/
/*--------------------------------------------------------------------------*/

int BatteryUnitDPSolver::compute( bool changedvars )
{
 std::lock_guard< Solver > guard( *this );

 {
  Block * lb = f_Block->is_owned_by( f_id ) ? nullptr : f_Block;
  if( lb && ( ! lb->read_lock() ) )
   throw( std::runtime_error( "BatteryUnitDPSolver::compute: unable to "
                              "lock the Block" ) );
  ReadUnlock unlock{ lb };

  process_modifications();
  if( f_reload )
   load();
  else
   if( f_reprice ) {
    read_costs( true );
    f_reprice = false;
    }
  }

 f_served = false;
 if( f_solved )
  return( f_status );

 int st = kInfeasible;  // the box of the reactive power may be empty
 if( f_q_bad == 1 )
  f_first = 0;
 else
  if( T == 0 ) {
   st = kOK;
   f_lb = f_ub = f_const;
   }
  else
   if( ! f_cyclic ) {
    st = forward( f_first , 0 );
    if( st == kOK ) {
     double arg;
     const double m = minimum( v_F[ T - 1 ] , arg );
     if( m == - INF )
      st = kUnbounded;
     else {
      backward( 0 , f_sol );
      f_lb = f_ub = m + f_const;
      }
     }
    f_first = ( st == kOK ) ? T : 0;
    }
   else {
    st = solve_cyclic();
    f_first = 0;
    }

 if( ( f_q_bad == 2 ) && ( ( st == kOK ) || ( st == kStopIter ) ) )
  st = kUnbounded;
 if( st == kInfeasible )
  f_lb = f_ub = Inf< OFValue >();
 if( st == kUnbounded )
  f_lb = f_ub = - Inf< OFValue >();
 f_has_sol = ( st == kOK ) || ( st == kStopIter );
 f_status = st;
 f_solved = true;
 return( st );
 }

/*--------------------------------------------------------------------------*/

bool BatteryUnitDPSolver::get_fixing_penalties(
 std::vector< std::tuple< ColVariable * , double , double > > & pen ,
 bool & exact ) const
{
 std::lock_guard< Solver > guard( const_cast< BatteryUnitDPSolver & >(
							       *this ) );
 if( ! f_has_sol )
  return( false );
 pen.clear();
 exact = true;
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool BatteryUnitDPSolver::new_var_solution( void )
{
 if( ( ! f_has_sol ) || f_served )
  return( false );
 f_served = true;
 return( true );
 }

/*--------------------------------------------------------------------------*/

void BatteryUnitDPSolver::get_var_solution( Configuration * solc )
{
 if( ! f_has_sol )
  return;

 const bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error( "BatteryUnitDPSolver::get_var_solution: "
                             "unable to lock the Block" ) );
 WriteUnlock unlock{ owned ? nullptr : f_Block , f_id };

 const std::vector< double > * val[ 8 ] = { & f_sol.p , & f_sol.v ,
                                            & f_sol.a , & f_sol.b ,
                                            & f_sol.r0 , & f_sol.r1 ,
                                            & f_sol.d , & f_sol.q };
 for( int k = 0 ; k < 8 ; ++k )
  for( Index t = 0 ; t < v_var[ k ].size() ; ++t )
   v_var[ k ][ t ]->set_value( ( *val[ k ] )[ t ] );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File BatteryUnitDPSolver.cpp ------------------*/
/*--------------------------------------------------------------------------*/
