/*--------------------------------------------------------------------------*/
/*-------------------- File ThermalUnitDPSolverBase.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of ThermalUnitDPSolverBase: the data loading, the convex
 * piecewise-quadratic value-function machinery and the spinning-reserve
 * model shared by ThermalUnitDPSolver and ThermalUnitExtDPSolver. */
/*--------------------------------------------------------------------------*/

#include "ThermalUnitDPSolverBase.h"

#include "ThermalUnitBlock.h"

#include <algorithm>
#include <cmath>
#include <functional>

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------- STATIC THREAD-LOCAL SCRATCH -----------------------*/
/*--------------------------------------------------------------------------*/
// Per-thread reusable storage for the PQ machinery: static thread_local so
// the parallel per-source sweeps of ThermalUnitDPSolver (TUparDP) never race
// on it, while the single-threaded run-length solver is unaffected.

thread_local std::vector< ThermalUnitDPSolverBase::PQFun >
 ThermalUnitDPSolverBase::m_pqpool;
thread_local ThermalUnitDPSolverBase::PQFun
 ThermalUnitDPSolverBase::m_raw;

/*--------------------------------------------------------------------------*/
/*------------------------- SHARED DATA LOADING ----------------------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::load_common_parameters( void )
{
 // the deviation from a reference schedule is a term of the Objective of the
 // unit that this Solver does not have, i.e., it would answer for a unit
 // that pays nothing to depart from its schedule: rather than a value that
 // is not the one of the Objective, it refuses the unit
 if( ! static_cast< ThermalUnitBlock * >( f_Block
                                          )->get_reference_schedule().empty() )
  throw( std::invalid_argument(
   "ThermalUnitDPSolverBase::load_common_parameters: a unit with a reference "
   "schedule is not supported" ) );

 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) )
  throw( std::runtime_error(
  "ThermalUnitDPSolverBase::load_common_parameters: unable to lock the Block."
   ) );

 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 // scalar parameters of the unit
 time_horizon = b->get_time_horizon();
 init_up_down_time = b->get_init_up_down_time();
 min_up_time = b->get_min_up_time();
 min_down_time = b->get_min_down_time();
 initial_power = b->get_initial_power();

 // t_init: first instant at which the commitment decision is genuinely
 // free. If the unit was on before the horizon and min_up_time has not
 // been satisfied yet, the first few instants must stay on; symmetrically
 // for init_up_down_time < 0 and min_down_time. This mirrors the same
 // bookkeeping of ThermalUnitDPSolver and is used only to correctly
 // compute the start_up / shut_down indicator variables in get_var_solution.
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

 // startup and shutdown costs, power bounds and shutdown/startup ramp bounds
 startup_costs = b->get_start_up_cost();
 shutdown_costs = b->get_shut_down_cost();
 // the operational bounds, i.e., those of the rows of ThermalUnitBlock:
 // MinPower (0 if the unit is unavailable) and Availability * MaxPower
 min_power.resize( time_horizon );
 max_power.resize( time_horizon );
 double no_ramp = 0;
 for( Index t = 0 ; t < time_horizon ; ++t ) {
  min_power[ t ] = b->get_operational_min_power( t );
  max_power[ t ] = b->get_operational_max_power( t );
  no_ramp = std::max( no_ramp , b->get_max_power()[ t ] );
  }
 // the move from InitialPower, which may be above every MaxPower (e.g., a
 // unit unavailable over the whole horizon), is not limited either
 no_ramp = std::max( no_ramp , b->get_initial_power() );
 // the output at a start-up is at most the start-up limit and the
 // operational maximum power, as in the rows of ThermalUnitBlock: the
 // minimum is taken here once, so that the domain, the reserve band and its
 // recovery all use the same cap (ThermalUnitBlock refuses a start-up limit
 // above the maximum power, but it is not this Solver's business to rely
 // on that)
 bound_on = b->get_start_up_limit();
 for( Index t = 0 ; ( t < bound_on.size() ) && ( t < time_horizon ) ; ++t )
  bound_on[ t ] = std::min( double( bound_on[ t ] ) , max_power[ t ] );
 bound_down = b->get_shut_down_limit();

 // "FixToMaximum": the rows p_t >= P^mx_t make the output of an on unit
 // exactly its maximum power, and the unit on wherever that is positive
 // [see force_on_fixed_to_maximum()]; the reserve, whose head-room is then
 // 0, is not changed by taking the minimum power equal to the maximum one
 fixed_to_max = b->is_fixed_to_maximum();
 if( fixed_to_max )
  min_power = max_power;

 // without DeltaRampUp/Down ThermalUnitBlock has no ramp rows: the ramp is
 // then the largest power the unit ever has, which no move can exceed
 has_ramp_up = ! b->get_delta_ramp_up().empty();
 if( ! has_ramp_up )
  delta_ramp_up.assign( time_horizon , no_ramp );
 else
  delta_ramp_up = b->get_delta_ramp_up();

 has_ramp_down = ! b->get_delta_ramp_down().empty();
 if( ! has_ramp_down )
  delta_ramp_down.assign( time_horizon , no_ramp );
 else
  delta_ramp_down = b->get_delta_ramp_down();

 // cost coefficients
 // f_t(p) = quad_term[t] p^2 + linear_term[t] p + const_term[t]
 retrieve_term( quad_term   , b->get_quad_term() );
 retrieve_term( linear_term , b->get_linear_term() );
 retrieve_term( const_term  , b->get_const_term() );

 // spinning reserve: participation factors (caps in pr <= rho_p p and
 // sr <= rho_s p) and objective cost coefficients, the latter possibly
 // negative (a Lagrangian price); empty when the reserve is absent, and the
 // cost empty when it is zero, as ThermalUnitBlock takes it
 primary_rho = b->get_primary_rho();
 secondary_rho = b->get_secondary_rho();
 primary_reserve_cost = b->get_primary_spinning_reserve_cost();
 secondary_reserve_cost = b->get_secondary_spinning_reserve_cost();

 // the reserve exists in the rows of ThermalUnitBlock only if the unit has
 // its Variable, i.e., if the enclosing UCBlock asked for it [see
 // ThermalUnitBlock::has_primary_reserve()]: otherwise neither its rows nor
 // its cost are there, whatever the data say
 if( ! b->has_primary_reserve() ) {
  primary_rho.clear();
  primary_reserve_cost.clear();
  }
 if( ! b->has_secondary_reserve() ) {
  secondary_rho.clear();
  secondary_reserve_cost.clear();
  }

 // reactive power (AC instances): read the box [Qmin,Qmax] and the
 // (dualized) linear cost coefficient on q[t]. q[t] is separable from the
 // DP, so run_DP() adds its optimal contribution as a constant. Empty
 // reactive_linear_term -> the unit has no reactive power and the term is
 // skipped.
 if( b->get_reactive_power( 0 ) ) {
  retrieve_term( reactive_linear_term , b->get_reactive_linear_term() );
  reactive_min.resize( time_horizon );
  reactive_max.resize( time_horizon );
  reactive_min_on.resize( time_horizon );
  reactive_max_on.resize( time_horizon );
  bool any_on = false;
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   reactive_min[ t ] = b->get_min_reactive_power( t );
   reactive_max[ t ] = b->get_max_reactive_power( t );
   reactive_min_on[ t ] = b->get_min_reactive_power_on( t );
   reactive_max_on[ t ] = b->get_max_reactive_power_on( t );
   any_on = any_on || ( reactive_min_on[ t ] != 0.0 ) ||
            ( reactive_max_on[ t ] != 0.0 );
   }
  if( ! any_on ) {  // no commitment gating: keep the plain separable box
   reactive_min_on.clear();
   reactive_max_on.clear();
   }
  }
 else {
  reactive_linear_term.clear();
  reactive_min_on.clear();
  reactive_max_on.clear();
  }

 // design (investment): present iff the unit carries a nonzero investment
 // cost. The DP solves the operational problem assuming the unit exists;
 // run_DP() then decides whether to build it. See run_DP() for the
 // threshold rule.
 // NOTE: the actual building cost is the *current* coefficient of the
 // design variable in the Objective (get_design_cost()), which may differ
 // from the structural investment cost if a dualizing Solver has changed
 // it; this is kept in sync via the eSetInvCost Modification.
 has_design = ( b->get_investment_cost() != 0 );
 design_cost = b->get_design_cost();
 design_on = false;

 if( ! owned )
  f_Block->read_unlock();

}  // end( ThermalUnitDPSolverBase::load_common_parameters )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::force_on_fixed_to_maximum( void )
{
 if( ! fixed_to_max )
  return;

 // the tables of the fixings may not be there (or be those of a previous
 // call), if no commitment is fixed
 if( ( ! f_has_fixings ) || ( nxt_on.size() != time_horizon + 1 ) ) {
  nxt_on.assign( time_horizon + 1 , time_horizon );
  nxt_off.assign( time_horizon + 1 , time_horizon );
  }

 bool forced = false;
 for( Index t = time_horizon ; t-- > 0 ; )
  if( max_power[ t ] > 0 ) {
   nxt_on[ t ] = t;
   forced = true;
   }
  else
   if( nxt_on[ t ] != t )
    nxt_on[ t ] = nxt_on[ t + 1 ];

 if( forced )
  f_has_fixings = f_must_build = true;

 }  // end( ThermalUnitDPSolverBase::force_on_fixed_to_maximum )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolverBase::reads_group( const std::string & name ) const
{
 static const std::vector< std::string > read = {
  "x_thermal" , "u_thermal" , "p_thermal" , "q_thermal" , "v_thermal" ,
  "w_thermal" , "pr_thermal" , "sc_thermal" };

 return( std::find( read.begin() , read.end() , name ) != read.end() );
 }

/*--------------------------------------------------------------------------*/

std::string ThermalUnitDPSolverBase::fixed_extended_variable( void ) const
{
 for( const auto & g : f_Block->get_static_variable_groups() ) {
  if( ( ! g ) || reads_group( g->get_name() ) )
   continue;
  bool fixed = false;
  g->for_each( [ & fixed ]( Variable & v ) {
   if( v.is_fixed() )
    fixed = true;
   } );
  if( fixed )
   return( g->get_name() );
  }

 return( "" );

 }  // end( ThermalUnitDPSolverBase::fixed_extended_variable )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_alloc( Index t , double p ,
                                              double & pr , double & sr ,
                                              double cap ,
                                              double floor ) const
{
 // symmetric reserve band beta_t(p) = min( p - floor , cap - p ): the
 // reserve must fit both above (the cap constraint, p + pr + sr <= cap) and
 // below (p - pr - sr >= floor) the production p. cap is max_power at an
 // interior period and the tighter start-up/shut-down cap at a boundary
 // period, floor is min_power (NaN) but at instant 0 of a unit on before
 // the horizon, where both also bound the move from InitialPower
 if( std::isnan( floor ) )
  floor = min_power[ t ];
 return( reserve_alloc_band( t , p , std::min( p - floor , cap - p ) ,
                             pr , sr ) );

 }  // end( ThermalUnitDPSolverBase::reserve_alloc )

/*--------------------------------------------------------------------------*/

Solution * ThermalUnitDPSolverBase::pack_Solution(
                                       const std::vector< double > & p ,
                                       const std::vector< double > & u ,
                                       const std::vector< double > & pr ,
                                       const std::vector< double > & sr ,
                                       const std::vector< double > & q ,
                                       double design ) const
{
 // the shape of the Solution is a decision of the Block, not of the Solver:
 // ask it for its own one [see UnitBlock::new_Solution()], which is how a
 // NuclearUnitBlock gets a NuclearUnitBlockSolution out of this. note that
 // new_Solution() only builds the object, it reads no Variable
 auto sol = static_cast< ThermalUnitBlockSolution * >(
		     static_cast< ThermalUnitBlock * >( f_Block
						        )->new_Solution() );

 // a ThermalUnitBlock is one generator over the time horizon
 sol->set_dimensions( 1 , time_horizon );

 auto sz = boost::multi_array< double , 2 >::extent_gen()[ 1 ][ time_horizon ];

 auto pack = [ & ]( const std::vector< double > & v ) {
  boost::multi_array< double , 2 > a( sz );
  for( Index i = 0 ; i < time_horizon ; ++i )
   a[ 0 ][ i ] = v[ i ];
  return( a );
  };

 sol->set_active_power( pack( p ) );
 sol->set_commitment( pack( u ) );

 // the Objective pays the start-up through its own Variable, so the
 // indicators travel with the Solution rather than being derived from the
 // commitment when it is written back: deriving them works for one schedule
 // and not for a convex combination of several, where the start-ups of the
 // averaged commitment are fewer than the average of the start-ups
 {
  std::vector< double > su , sd;
  static_cast< ThermalUnitBlock * >( f_Block )->derive_start_up( u , su , sd );
  if( ! su.empty() ) {
   sol->set_start_up( std::move( su ) );
   sol->set_shut_down( std::move( sd ) );
   }
  }

 if( ! pr.empty() )
  sol->set_primary_spinning_reserve( pack( pr ) );

 if( ! sr.empty() )
  sol->set_secondary_spinning_reserve( pack( sr ) );

 if( ! q.empty() )
  sol->set_reactive_power( pack( q ) );

 sol->set_design( design );

 return( sol );

 }  // end( ThermalUnitDPSolverBase::pack_Solution )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolverBase::has_reactive_power( void ) const
{
 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 for( Index i = 0 ; i < time_horizon ; ++i )
  if( b->get_min_reactive_power( i ) || b->get_max_reactive_power( i ) ||
      b->get_min_reactive_power_on( i ) || b->get_max_reactive_power_on( i ) )
   return( true );

 return( false );

 }  // end( ThermalUnitDPSolverBase::has_reactive_power )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_alloc_band( Index t , double p ,
                                                   double H , double & pr ,
                                                   double & sr ) const
{
 pr = sr = 0;
 if( H <= 0 )
  return( 0 );

 const double cap_p = primary_rho.empty()   ? 0 : primary_rho[ t ]   * p;
 const double cap_s = secondary_rho.empty() ? 0 : secondary_rho[ t ] * p;
 const double cp = primary_reserve_cost.empty()   ? 0
                                                  : primary_reserve_cost[ t ];
 const double cs = secondary_reserve_cost.empty()
                   ? 0 : secondary_reserve_cost[ t ];

 double rem = H;
 if( ( cp < 0 ) && ( ( cs >= 0 ) || ( cp <= cs ) ) ) {
  pr = std::min( cap_p , rem );  rem -= pr;
  if( cs < 0 )
   sr = std::min( cap_s , rem );
  }
 else if( cs < 0 ) {
  sr = std::min( cap_s , rem );  rem -= sr;
  if( cp < 0 )
   pr = std::min( cap_p , rem );
  }

 return( cp * pr + cs * sr );

 }  // end( ThermalUnitDPSolverBase::reserve_alloc_band )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolverBase::PQFun
ThermalUnitDPSolverBase::build_reserve_discount( Index t , double cap ,
                                                 double floor ) const
{
 PQFun G;
 const double cp = primary_reserve_cost.empty()   ? 0
                                                  : primary_reserve_cost[ t ];
 const double cs = secondary_reserve_cost.empty()
                   ? 0 : secondary_reserve_cost[ t ];
 if( ( cp >= 0 ) && ( cs >= 0 ) )
  return( G );  // no negative price: g_t == 0

 // the band is min( p - lo , hi - p ), lo the lower floor (min_power
 // unless given), hi the upper power cap U_t (interior up, or
 // start-up/shut-down cap at a boundary period)
 const double lo = std::isnan( floor ) ? double( min_power[ t ] ) : floor;
 const double hi = cap;
 if( hi <= lo + 1e-12 )
  return( G );

 // participation caps of the active (negative-price) reserves, ordered
 // most-negative-price first to match reserve_alloc's greedy fill
 const double rp = primary_rho.empty()   ? 0 : primary_rho[ t ];
 const double rs = secondary_rho.empty() ? 0 : secondary_rho[ t ];
 double rho1 = 0 , rho2 = 0;
 if( ( cp < 0 ) && ( cs < 0 ) ) {
  if( cp <= cs ) { rho1 = rp; rho2 = rs; }
  else           { rho1 = rs; rho2 = rp; }
  }
 else if( cp < 0 )
  rho1 = rp;
 else
  rho1 = rs;  // cs < 0

 std::vector< double > bp = { lo , hi , 0.5 * ( lo + hi ) };
 auto add_bp = [ & ]( double d ) {
  if( ( d > lo + 1e-12 ) && ( d < hi - 1e-12 ) ) bp.push_back( d );
  };
 if( rho1 < 1 ) add_bp( lo / ( 1 - rho1 ) );
 add_bp( hi / ( 1 + rho1 ) );
 const double rsum = rho1 + rho2;
 if( rho2 > 0 ) {
  if( rsum < 1 ) add_bp( lo / ( 1 - rsum ) );
  add_bp( hi / ( 1 + rsum ) );
  }
 std::sort( bp.begin() , bp.end() );
 bp.erase( std::unique( bp.begin() , bp.end() ,
            []( double a , double b ) { return( b - a <= 1e-12 ); } ) ,
           bp.end() );

 G.reserve( bp.size() );
 for( std::size_t i = 0 ; i + 1 < bp.size() ; ++i ) {
  const double a = bp[ i ] , b = bp[ i + 1 ];
  if( b - a <= 1e-12 )
   continue;
  double pr , sr;
  const double ga = reserve_alloc( t , a , pr , sr , cap , lo );
  const double gb = reserve_alloc( t , b , pr , sr , cap , lo );
  const double slope = ( gb - ga ) / ( b - a );
  G.push_back( { 0.0 , slope , ga - slope * a , a , b } );
  }
 return( G );

 }  // end( ThermalUnitDPSolverBase::build_reserve_discount )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolverBase::PQFun
ThermalUnitDPSolverBase::initial_reserve_discount( double cap ) const
{
 // with q = InitialPower the two ramp terms of the band (3) are a floor
 // and a cap: min( p - P^mn , K - p , D^+ - ( p - q ) , D^- + ( p - q ) )
 // = min( p - max( P^mn , q - D^- ) , min( K , q + D^+ ) - p )
 return( build_reserve_discount( 0 ,
                                 std::min( cap , initial_power +
                                                 delta_ramp_up[ 0 ] ) ,
                                 std::max( double( min_power[ 0 ] ) ,
                                           initial_power -
                                           delta_ramp_down[ 0 ] ) ) );

 }  // end( ThermalUnitDPSolverBase::initial_reserve_discount )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::add_pwq( PQFun & F , const PQFun & G )
{
 if( G.empty() || F.empty() )
  return;

 const double tol = 1e-12;
 PQFun out;
 out.reserve( F.size() + G.size() );

 std::size_t gi = 0;
 for( const auto & fp : F ) {
  double p = fp.left;
  while( ( gi < G.size() ) && ( G[ gi ].right <= p + tol ) )
   ++gi;
  if( fp.right <= fp.left + tol ) {  // degenerate (zero-width) piece: keep
   double gb = 0 , gc = 0;           // it, adding G at the single point p
   if( ( gi < G.size() ) && ( G[ gi ].left <= p + tol ) ) {
    gb = G[ gi ].beta;
    gc = G[ gi ].gamma;
    }
   else  // the piece of G that ends at p, skipped above, still covers it
    if( ( gi > 0 ) && ( G[ gi - 1 ].right >= p - tol ) ) {
     gb = G[ gi - 1 ].beta;
     gc = G[ gi - 1 ].gamma;
     }
   out.push_back( { fp.alfa , fp.beta + gb , fp.gamma + gc ,
                    fp.left , fp.right } );
   continue;
   }
  while( p < fp.right - tol ) {
   double r = fp.right , gb = 0 , gc = 0;
   if( gi < G.size() ) {
    if( G[ gi ].left <= p + tol ) {       // G covers p
     r = std::min( fp.right , G[ gi ].right );
     gb = G[ gi ].beta;
     gc = G[ gi ].gamma;
     }
    else                                  // gap: G == 0 up to G[gi].left
     r = std::min( fp.right , G[ gi ].left );
    }
   out.push_back( { fp.alfa , fp.beta + gb , fp.gamma + gc , p , r } );
   p = r;
   if( ( gi < G.size() ) && ( G[ gi ].right <= p + tol ) )
    ++gi;
   }
  }

 // coalesce adjacent pieces the overlay left as the SAME quadratic: G is
 // flat or zero over long stretches, so F+G repeats its coefficients across
 // many of the breakpoints just introduced. This is exact (equal
 // coefficients => equal function), and without it the piece count grows
 // every on-step along a run, reaching a few hundred and making every
 // downstream operation (and especially the residual-ramp Gmin, which scans
 // the pieces) proportionally slower.
 if( out.size() > 1 ) {
  std::size_t w = 0;
  for( std::size_t i = 1 ; i < out.size() ; ++i ) {
   PieceQuad & b = out[ w ];
   const PieceQuad & c = out[ i ];
   if( ( std::abs( b.alfa  - c.alfa  ) <=
         1e-11 * ( 1 + std::abs( b.alfa  ) ) ) &&
       ( std::abs( b.beta  - c.beta  ) <=
         1e-11 * ( 1 + std::abs( b.beta  ) ) ) &&
       ( std::abs( b.gamma - c.gamma ) <=
         1e-9  * ( 1 + std::abs( b.gamma ) ) ) )
    b.right = c.right;             // same quadratic: absorb c into b
   else
    out[ ++w ] = c;
   }
  out.resize( w + 1 );
  }
 F = std::move( out );

 }  // end( ThermalUnitDPSolverBase::add_pwq )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::retrieve_term(
 std::vector< double > & out , const std::vector< double > & in ) const
{
 if( in.empty() ) {
  out.assign( time_horizon , 0 );
  return;
  }

 if( in.size() == 1 ) {
  out.assign( time_horizon , in[ 0 ] );
  return;
  }

 out = in;
 }

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::eval( const PQFun & F , double p )
{
 if( F.empty() )
  return( TUEDPINF );
 for( const auto & pc : F )
  if( pc.left - 1e-12 <= p && p <= pc.right + 1e-12 )
   return( eval_piece( pc , p ) );
 return( TUEDPINF );
 }

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::argmin_piece( const PieceQuad & pc )
{
 if( pc.alfa > 1e-16 ) {
  double p = - pc.beta / ( 2.0 * pc.alfa );
  if( p < pc.left ) return( pc.left );
  if( p > pc.right ) return( pc.right );
  return( p );
  }
 if( pc.beta > 0 ) return( pc.left );
 if( pc.beta < 0 ) return( pc.right );
 return( pc.left );
 }

/*--------------------------------------------------------------------------*/

std::pair< double , double > ThermalUnitDPSolverBase::min_over(
 const PQFun & F , double lo , double hi )
{
 if( F.empty() || lo > hi + 1e-12 )
  return( std::make_pair( TUEDPINF , 0.0 ) );

 double best_v = TUEDPINF;
 double best_p = 0;

 for( const auto & pc : F ) {
  double l = std::max( pc.left  , lo );
  double r = std::min( pc.right , hi );
  if( l > r + 1e-12 )
   continue;
  // clamp pc's own interval to [lo, hi] before taking its argmin
  PieceQuad cpc = { pc.alfa , pc.beta , pc.gamma , l , r };
  double p = argmin_piece( cpc );
  double v = eval_piece( cpc , p );
  if( v < best_v ) {
   best_v = v;
   best_p = p;
   }
  }

 return( std::make_pair( best_v , best_p ) );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::shift_by( PQFun & F , double c )
{
 for( auto & pc : F )
  pc.gamma += c;
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::add_quadratic( PQFun & F ,
                                            double alfa , double beta ,
                                            double gamma )
{
 for( auto & pc : F ) {
  pc.alfa  += alfa;
  pc.beta  += beta;
  pc.gamma += gamma;
  }
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::clamp_domain( PQFun & F ,
                                            double lo , double hi )
{
 PQFun out;
 out.reserve( F.size() );
 for( const auto & pc : F ) {
  double l = std::max( pc.left  , lo );
  double r = std::min( pc.right , hi );
  if( l < r - 1e-15 )
   out.push_back( { pc.alfa , pc.beta , pc.gamma , l , r } );
  }
 F = std::move( out );
 }

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolverBase::is_dominated_by( const PQFun & F1 ,
                                              const PQFun & F2 , double eps )
{
 if( F1.empty() )
  return( true );
 if( F2.empty() )
  return( false );

 const double tol = 1e-12;

 // both lists are sorted by left end: the F2 cursor j only moves forward,
 // so the whole test is linear in |F1| + |F2|
 std::size_t j = 0;
 for( std::size_t i = 0 ; i < F1.size() ; ++i ) {
  double l1 = F1[ i ].left;
  double r1 = F1[ i ].right;

  // zero-width (single-point) F1 piece, e.g. a restart whose start-up limit
  // equals the minimum power so its domain is [P, P]. The general sweep
  // below skips it (its guard p < r1 - tol is false), which would wrongly
  // report vacuous domination. Handle it explicitly: F1 is dominated here
  // iff F2 is defined at the point and lies at or below F1 there.
  if( r1 - l1 <= tol ) {
   const double p0 = l1;
   while( j < F2.size() && F2[ j ].right < p0 - tol )
    ++j;
   if( ( j >= F2.size() ) || ( F2[ j ].left > p0 + tol ) )
    return( false );    // F2 is +INF at the point: not dominated
   const auto & q = F2[ j ];
   const double d = ( F1[ i ].alfa  - q.alfa  ) * p0 * p0
                  + ( F1[ i ].beta  - q.beta  ) * p0
                  + ( F1[ i ].gamma - q.gamma );
   if( d < - eps )
    return( false );    // F1 strictly below F2 at the point
   continue;
   }

  double p = l1;
  // advance j to the first F2-piece that overlaps [p, r1] at all
  while( j < F2.size() && F2[ j ].right <= p + tol )
   ++j;
  // consume [p, r1] by stepping through the F2-pieces it touches
  while( p < r1 - tol ) {
   if( j >= F2.size() )
    return( false );     // F2 does not cover [p, r1] on the right
   double l2 = F2[ j ].left;
   double r2 = F2[ j ].right;
   if( l2 > p + tol )
    return( false );     // gap in F2 coverage inside F1's support
   double seg_l = p;
   double seg_r = std::min( r1 , r2 );
   // compute coefficients of the difference D on the common segment
   double a = F1[ i ].alfa  - F2[ j ].alfa;
   double b = F1[ i ].beta  - F2[ j ].beta;
   double c = F1[ i ].gamma - F2[ j ].gamma;
   // analytical minimum of a p^2 + b p + c on [seg_l, seg_r]
   double min_D;
   if( a > tol ) {
    // strictly convex: vertex at -b / (2a), clamped to the segment
    double p_opt = - b / ( 2.0 * a );
    if( p_opt < seg_l ) p_opt = seg_l;
    if( p_opt > seg_r ) p_opt = seg_r;
    min_D = a * p_opt * p_opt + b * p_opt + c;
    }
   else {
    // concave (a < 0) or linear/constant (a ~= 0): the minimum is at
    // one of the endpoints; evaluate both and pick the smaller
    double vl = a * seg_l * seg_l + b * seg_l + c;
    double vr = a * seg_r * seg_r + b * seg_r + c;
    min_D = std::min( vl , vr );
    }
   if( min_D < - eps )
    return( false );     // F1 strictly below F2 somewhere in the segment
   p = seg_r;
   // advance to the next F2-piece if the current one ends before r1
   if( r2 < r1 - tol )
    ++j;
   else
    break;
   }
  }
 return( true );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::sliding_min(
 const PQFun & F , double ramp_up , double ramp_down ,
 double lo , double hi , PQFun & out )
{
 out.clear();  // keeps capacity
 if( F.empty() || lo > hi + 1e-12 )
  return;

 // a window [ -ramp_down , ramp_up ] of the move p_t - q that does not
 // contain 0, i.e., a move that must be strictly upwards (ramp_down < 0) or
 // strictly downwards (ramp_up < 0), is a one-sided window translated by its
 // endpoint nearest to 0: with d that endpoint,
 //   min{ F( q ) : p_t - q in [ a , b ] } = H( p_t - d ) ,
 //   H( x ) = min{ F( q ) : x - q in [ a - d , b - d ] }
 // where [ a - d , b - d ] contains 0; the degenerate window a = b is the
 // exact shift p_t = q + a (a move at the full ramp rate). An empty window
 // ( ramp_up + ramp_down < 0 ) admits no move at all
 if( ( ramp_up < 0 ) || ( ramp_down < 0 ) ) {
  if( ramp_up + ramp_down < -1e-12 )
   return;
  const double d = ( ramp_down < 0 ) ? - ramp_down : ramp_up;
  PQFun H;
  if( ramp_down < 0 )
   sliding_min( F , ramp_up - d , 0.0 , lo - d , hi - d , H );
  else
   sliding_min( F , 0.0 , ramp_down + d , lo - d , hi - d , H );
  out.reserve( H.size() );
  for( const auto & pc : H )  // H( p_t - d ) as a function of p_t
   out.push_back( { pc.alfa , pc.beta - 2 * pc.alfa * d ,
                    pc.alfa * d * d - pc.beta * d + pc.gamma ,
                    pc.left + d , pc.right + d } );
  return;
  }

 // the null window is the identity: F itself, restricted to [ lo , hi ]
 // (the construction below would split the piece containing the minimiser);
 // a domain that is a single point stays a single point, rather than being
 // taken for the collapse of [ lo , hi ] handled at the end
 if( ( ramp_up == 0 ) && ( ramp_down == 0 ) ) {
  const double dl = std::max( F.front().left , lo );
  const double dr = std::min( F.back().right , hi );
  if( dr < dl - 1e-12 )
   return;                      // no common point: no feasible move
  if( dr - dl <= 1e-12 ) {       // a single common point
   const double v = eval( F , dl );
   if( v < TUEDPINF )
    out.push_back( { 0 , 0 , v , dl , dl } );
   return;
   }
  out.reserve( F.size() );
  for( const auto & pc : F ) {
   const double l = std::max( pc.left , lo );
   const double r = std::min( pc.right , hi );
   if( l < r - 1e-15 )
    out.push_back( { pc.alfa , pc.beta , pc.gamma , l , r } );
   }
  return;
  }

 // locate the unconstrained minimiser p_star and its value f_star by
 // scanning each piece's own argmin (all pieces are convex so the piece-wise
 // minimum on each interval is reached at its local vertex or endpoint)
 double p_star = 0;
 double f_star = TUEDPINF;
 for( const auto & pc : F ) {
  double p = argmin_piece( pc );
  double v = eval_piece( pc , p );
  if( v < f_star ) {
   f_star = v;
   p_star = p;
   }
  }

 const double tol = 1e-12;

 // build the output in an intermediate buffer, sort + clamp at the end;
 // m_raw is a reused member scratch (cleared, capacity retained)
 PQFun & raw = m_raw;
 raw.clear();
 raw.reserve( F.size() * 2 + 1 );

 // (1) left-shifted pieces: portions of F with q <= p_star.
 // The substitution q = p_t + ramp_down implies that the interval
 // [pc.left, pc.right] of the original variable q maps to
 // [pc.left - ramp_down, pc.right - ramp_down] of the new variable p_t,
 // and the coefficients transform as
 //   F(q) = alfa q^2 + beta q + gamma
 //        = alfa (p_t + rd)^2 + beta (p_t + rd) + gamma
 //        = alfa p_t^2 + (2 alfa rd + beta) p_t
 //          + (alfa rd^2 + beta rd + gamma)
 for( const auto & pc : F ) {
  double a = pc.left , b = pc.right;
  if( b <= p_star + tol ) {
   // piece entirely to the left of (or touching) p_star: shift whole piece
   double na = pc.alfa;
   double nb = 2 * pc.alfa * ramp_down + pc.beta;
   double nc = pc.alfa * ramp_down * ramp_down +
               pc.beta * ramp_down + pc.gamma;
   raw.push_back( { na , nb , nc , a - ramp_down , b - ramp_down } );
   }
  else if( a < p_star - tol ) {
   // piece straddles p_star: keep only the left portion [a, p_star]
   double na = pc.alfa;
   double nb = 2 * pc.alfa * ramp_down + pc.beta;
   double nc = pc.alfa * ramp_down * ramp_down +
               pc.beta * ramp_down + pc.gamma;
   raw.push_back( { na , nb , nc , a - ramp_down , p_star - ramp_down } );
   }
  }

 // (2) flat middle piece at value f_star covers
 // [p_star - ramp_down, p_star + ramp_up]. Skipped if both ramps are zero
 // (no-op sliding window): the left/right branches already include p_star
 // itself and no middle region remains.
 if( ramp_up > tol || ramp_down > tol )
  raw.push_back( { 0 , 0 , f_star , p_star - ramp_down , p_star + ramp_up } );

 // (3) right-shifted pieces: portions of F with q >= p_star.
 // Symmetric to (1), with substitution q = p_t - ramp_up:
 //   F(q) = alfa (p_t - ru)^2 + beta (p_t - ru) + gamma
 //        = alfa p_t^2 + (-2 alfa ru + beta) p_t
 //          + (alfa ru^2 - beta ru + gamma)
 for( const auto & pc : F ) {
  double a = pc.left , b = pc.right;
  if( a >= p_star - tol ) {
   // piece entirely to the right of (or touching) p_star
   double na = pc.alfa;
   double nb = - 2 * pc.alfa * ramp_up + pc.beta;
   double nc = pc.alfa * ramp_up * ramp_up -
               pc.beta * ramp_up + pc.gamma;
   raw.push_back( { na , nb , nc , a + ramp_up , b + ramp_up } );
   }
  else if( b > p_star + tol ) {
   // straddling piece: keep only the right portion [p_star, b]
   double na = pc.alfa;
   double nb = - 2 * pc.alfa * ramp_up + pc.beta;
   double nc = pc.alfa * ramp_up * ramp_up -
               pc.beta * ramp_up + pc.gamma;
   raw.push_back( { na , nb , nc , p_star + ramp_up , b + ramp_up } );
   }
  }

 // sort the pieces by left endpoint so that the output respects the
 // PQFun invariant (pieces in increasing order of p)
 std::sort( raw.begin() , raw.end() ,
            []( const PieceQuad & a , const PieceQuad & b ) {
             return( a.left < b.left );
             } );

 // clamp to the output domain [lo, hi] and drop degenerate pieces
 out.reserve( raw.size() );
 for( const auto & pc : raw ) {
  double l = std::max( pc.left  , lo );
  double r = std::min( pc.right , hi );
  if( l < r - 1e-15 )
   out.push_back( { pc.alfa , pc.beta , pc.gamma , l , r } );
  }

 // a domain that collapses to a single point [min_power == max_power at t,
 // say a unit that at t can only sit at one power] leaves no piece of
 // positive width, and an empty output means to the caller that there is no
 // feasible transition at all. The value function there is a point: emit it
 // as a zero-width piece, which the rest of the machinery handles [see
 // add_pwq() and min_over()]. If no piece of the transformed function
 // covers that point the transition really is infeasible, and the output
 // stays empty
 // (if [ lo , hi ] is not a single point the transformed function only
 // touches it at one of its ends, and the value is at that point alone)
 if( out.empty() && ( lo <= hi + 1e-12 ) )
  for( const double x : { lo , hi } ) {
   double v = TUEDPINF;
   for( const auto & pc : raw )
    if( ( pc.left <= x + 1e-12 ) && ( x <= pc.right + 1e-12 ) )
     v = std::min( v , eval_piece( pc , x ) );
   if( v < TUEDPINF ) {
    if( hi - lo <= 1e-12 )
     out.push_back( { 0 , 0 , v , lo , hi } );
    else
     out.push_back( { 0 , 0 , v , x , x } );
    break;
    }
   }

 }  // end( ThermalUnitDPSolverBase::sliding_min )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_reward( Index t , double p ,
                                               double H ) const
{
 if( H <= 0 )
  return( 0 );
 const double cap_p = primary_rho.empty()   ? 0 : primary_rho[ t ]   * p;
 const double cap_s = secondary_rho.empty() ? 0 : secondary_rho[ t ] * p;
 const double cp = primary_reserve_cost.empty()   ? 0
                                                  : primary_reserve_cost[ t ];
 const double cs = secondary_reserve_cost.empty()
                   ? 0 : secondary_reserve_cost[ t ];
 double pr = 0 , sr = 0 , rem = H;
 if( ( cp < 0 ) && ( ( cs >= 0 ) || ( cp <= cs ) ) ) {
  pr = std::min( cap_p , rem );  rem -= pr;
  if( cs < 0 )
   sr = std::min( cap_s , rem );
  }
 else if( cs < 0 ) {
  sr = std::min( cap_s , rem );  rem -= sr;
  if( cp < 0 )
   pr = std::min( cap_p , rem );
  }
 return( cp * pr + cs * sr );

 }  // end( ThermalUnitDPSolverBase::reserve_reward )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::sliding_min_corr(
 const PQFun & F , double ramp_up , double ramp_down ,
 double lo , double hi , Index t , PQFun & out , double acap ,
 double win_up , double win_down )
{
 out.clear();
 // window of the scheduled move q in [ p - wu , p + wd ], the tent of the
 // reserve deliverability being that of ramp_up / ramp_down
 const double wu = std::isnan( win_up ) ? ramp_up : win_up;
 const double wd = std::isnan( win_down ) ? ramp_down : win_down;
 const double cp = primary_reserve_cost.empty()   ? 0
                                                  : primary_reserve_cost[ t ];
 const double cs = secondary_reserve_cost.empty()
                   ? 0 : secondary_reserve_cost[ t ];
 // no reserve rewarded at t (no negative price) => corr == 0 => exact
 // standard sliding minimum (energy-only stays bit-identical to sliding_min)
 if( ( cp >= 0 ) && ( cs >= 0 ) ) {
  sliding_min( F , wu , wd , lo , hi , out );
  return;
  }
 if( F.empty() || ( lo > hi + 1e-12 ) )
  return;

 // pmax is the CAPACITY-band ceiling of the reserve (A=min(p-pmin,pmax-p)):
 // max_power at an interior step, the shut-down cap when the run closes here.
 const double pmin = min_power[ t ];
 const double pmax = ( acap < 0.0 ) ? max_power[ t ] : acap;
 const double domL = F.front().left , domR = F.back().right;

 // ordered participation factors (most-negative-price reserve first), used to
 // place corr's reward-regime kinks; mirrors build_reserve_discount()
 const double rp = primary_rho.empty()   ? 0 : primary_rho[ t ];
 const double rs = secondary_rho.empty() ? 0 : secondary_rho[ t ];
 double rho1 = 0 , rho2 = 0;
 if( ( cp < 0 ) && ( cs < 0 ) ) {
  if( cp <= cs ) { rho1 = rp; rho2 = rs; } else { rho1 = rs; rho2 = rp; }
  }
 else if( cp < 0 ) rho1 = rp; else rho1 = rs;
 const double rhot = rho1 + rho2;

 auto Aband = [ & ]( double p ) {
  return( std::min( p - pmin , pmax - p ) ); };
 // corr_t(q,p) >= 0 : reward under the residual-ramp band minus that under
 // the capacity band; zero where the ramp tent B(p-q) >= the capacity band
 // A(p). FULL band reward g(p,min(A,B)) folded into the sliding minimum:
 // the capacity credit g^0=g(p,A) (added per-period BEFORE) and the ramp
 // penalty g(B)-g(A) are combined here as one term. This makes the
 // transition value EXACTLY convex (no separate +g^0/-g^0 add on mismatched
 // meshes to cancel). The caller does not add eff_disc after
 // sliding_min_corr. Zero in q where A<=0 (no band).
 auto corr = [ & ]( double q , double p ) -> double {
  const double A = Aband( p );
  if( A <= 0 ) return( 0 );
  const double d = p - q;
  double B = std::min( ramp_up - d , ramp_down + d );
  if( B < 0 ) B = 0;
  return( reserve_reward( t , p , std::min( A , B ) ) );
  };

 // F is a sorted, contiguous partition => the piece containing q is found
 // in O(log|F|); a linear scan here would make every Gmin O(|F|^2) (eval
 // called O(|F|) times, each an O(|F|) scan), the single biggest cost in
 // the residual-ramp construction.
 auto findF = [ & ]( double q ) -> int {
  int a = 0 , b = int( F.size() ) - 1;
  while( a < b ) {
   const int m = ( a + b + 1 ) / 2;
   if( F[ m ].left <= q + 1e-12 ) a = m; else b = m - 1;
   }
  return( a );
  };
 auto evalF = [ & ]( double q ) -> double {
  const PieceQuad & pc = F[ findF( q ) ];
  return( ( pc.alfa * q + pc.beta ) * q + pc.gamma );
  };

 // exact ( G(p) , argmin q* ) = min over the ramp window of F(q) + corr(q,p).
 // phi(q) = F(q)+corr(q,p) is convex; the minimiser is a breakpoint or a
 // combined (F-piece x corr-segment) vertex, all enumerated in qs.
 auto Gmin = [ & ]( double p ) -> std::pair< double , double > {
  const double qL = std::max( p - wu , domL );
  const double qR = std::min( p + wd , domR );
  if( qL > qR + 1e-12 ) return( std::make_pair( TUEDPINF , 0.0 ) );
  if( qR - qL <= 1e-12 )                 // degenerate window: single point
   return( std::make_pair( evalF( qL ) + corr( qL , p ) , qL ) );
  const double A = Aband( p );
  static thread_local std::vector< double > qs;
  qs.clear();
  qs.push_back( qL ); qs.push_back( qR );
  // only the F-piece boundaries inside the ramp window matter; reach the
  // first via binary search and walk forward, instead of scanning all of F
  // (which can be hundreds of pieces) on every one of the ~280 Gmin calls
  // per corr build
  for( int k = findF( qL ) ; k < int( F.size() ) && F[ k ].left < qR - 1e-12 ;
       ++k )
   if( F[ k ].left > qL + 1e-12 )
    qs.push_back( F[ k ].left );
  auto add_v = [ & ]( double v ) {  // tent B(p-q)=v => q = p-ru+v or p+rd-v
   if( v <= 1e-12 ) return;
   const double q1 = p - ramp_up + v , q2 = p + ramp_down - v;
   if( ( q1 > qL + 1e-12 ) && ( q1 < qR - 1e-12 ) ) qs.push_back( q1 );
   if( ( q2 > qL + 1e-12 ) && ( q2 < qR - 1e-12 ) ) qs.push_back( q2 );
   };
  if( A > 0 ) { add_v( A ); add_v( rho1 * p );
                if( rho2 > 0 ) add_v( rhot * p ); }
  { const double qpk = p - 0.5 * ( ramp_up - ramp_down );  // tent peak
    if( ( qpk > qL + 1e-12 ) && ( qpk < qR - 1e-12 ) ) qs.push_back( qpk ); }
  std::sort( qs.begin() , qs.end() );
  double best = TUEDPINF , bestq = qL;
  // corr = g(p,min(A,B)) (full band reward, capacity+ramp folded). Evaluate
  // F(q)+corr at every distinct candidate ONCE (caching corr for the slope
  // test), instead of re-evaluating each shared interval endpoint twice.
  auto corrq = [ & ]( double q ) -> double {
   if( A <= 0 ) return( 0.0 );
   const double d = p - q;
   double B = std::min( ramp_up - d , ramp_down + d );
   if( B < 0 ) B = 0;
   return( reserve_reward( t , p , std::min( A , B ) ) );
   };
  auto updv = [ & ]( double q , double v ) {
   if( v < best ) { best = v; bestq = q; } };
  static thread_local std::vector< double > cq; cq.resize( qs.size() );
  static thread_local std::vector< int > kf; kf.resize( qs.size() );
  // qs is sorted and every in-window F-boundary is in qs, so no F-boundary
  // lies strictly inside (qs[i],qs[i+1]): walk a piece-cursor instead of
  // binary-searching findF at each candidate. kf[i] is the F-piece active
  // AT and just-right-of qs[i].
  int kc = findF( qs[ 0 ] );
  for( std::size_t i = 0 ; i < qs.size() ; ++i ) {
   while( ( kc + 1 < int( F.size() ) ) &&
          ( F[ kc + 1 ].left <= qs[ i ] + 1e-12 ) )
    ++kc;
   kf[ i ] = kc;
   cq[ i ] = corrq( qs[ i ] );
   if( ( i > 0 ) && ( qs[ i ] - qs[ i - 1 ] <= 1e-12 ) ) continue;  // dup
   const PieceQuad & pc = F[ kc ];
   updv( qs[ i ] ,
         ( pc.alfa * qs[ i ] + pc.beta ) * qs[ i ] + pc.gamma + cq[ i ] );
   }
  for( std::size_t i = 0 ; i + 1 < qs.size() ; ++i ) {
   const double a = qs[ i ] , b = qs[ i + 1 ];
   if( b - a <= 1e-12 ) continue;
   const PieceQuad & pcm = F[ kf[ i ] ];  // no F-boundary inside (a,b)
   const double aF = pcm.alfa , bF = pcm.beta;
   if( aF > 1e-16 ) {
    const double sc = ( cq[ i + 1 ] - cq[ i ] ) / ( b - a );  // corr slope
    const double qv = - ( bF + sc ) / ( 2.0 * aF );
    if( qv > a && qv < b )
     updv( qv , ( pcm.alfa * qv + pcm.beta ) * qv + pcm.gamma + corrq( qv ) );
    }
   }
  return( std::make_pair( best , bestq ) );
  };
 auto Geval = [ & ]( double p ) -> double { return( Gmin( p ).first ); };

 // out(p) is built over the finite-G domain [plo,phi] by the
 // multiparametric-QP sweep below
 const double plo = std::max( lo , domL - wd );
 const double phi = std::min( hi , domR + wu );
 if( plo > phi + 1e-12 )
  return;

 // the minimiser q*(p) is either pinned (q* constant, G linear) or moving
 // on a line q* = sl*p+ic (G quadratic, curvature aF*sl^2): the window
 // edges (1,-ru) and (1,+rd), the tent peak (1,-dpk), the band B = A
 // (2,ic) and B = cum_m p (1-+cum_m, rd|-ru); see TUDPS.tex 5.7 for the
 // taxonomy
 const double dpk = 0.5 * ( ramp_up - ramp_down );
 const double Bmax = 0.5 * ( ramp_up + ramp_down );
 const double midA = 0.5 * ( pmin + pmax );
 double segcum[ 2 ] , segc[ 2 ]; int K = 0;
 if( ( cp < 0 ) && ( cs < 0 ) ) {
  if( cp <= cs ) { segc[ 0 ] = cp; segcum[ 0 ] = rp;
                   segc[ 1 ] = cs; segcum[ 1 ] = rp + rs; }
  else           { segc[ 0 ] = cs; segcum[ 0 ] = rs;
                   segc[ 1 ] = cp; segcum[ 1 ] = rs + rp; }
  K = 2; }
 else if( cp < 0 ) { segc[ 0 ] = cp; segcum[ 0 ] = rp; K = 1; }
 else if( cs < 0 ) { segc[ 0 ] = cs; segcum[ 0 ] = rs; K = 1; }
 struct Reg { int form; double qbar , sl , ic; int m; };
 auto qstarR = [ & ]( const Reg & r , double p ) -> double {
  return( r.form == 0 ? r.qbar : r.sl * p + r.ic ); };
 // directional slope of corr in q at (q,p): corr'(q)=segc[seg(B)]*dB/dq,
 // 0 if B<=0 or B>=A. dB/dq=+1 on the upper tent branch (ru-d<rd+d), -1 on
 // the lower. Used by the optimality certificate (formOK).
 auto corrDer = [ & ]( double q , double pe ) -> double {
  const double d = pe - q , Bup = ramp_up - d , Blo = ramp_down + d;
  double B = std::min( Bup , Blo ); if( B < 0 ) B = 0;
  const double A = std::min( pe - pmin , pmax - pe );
  if( ( B <= 1e-12 ) || ( B >= A - 1e-12 ) ) return( 0.0 );
  double marg = 0;
  if( ( K > 0 ) && ( B < segcum[ K - 1 ] * pe - 1e-12 ) ) {
   int m = 0; for( ; m < K ; ++m ) if( B <= segcum[ m ] * pe + 1e-9 ) break;
   if( m >= K ) m = K - 1; marg = segc[ m ]; }
  return( marg * ( ( Bup < Blo ) ? 1.0 : -1.0 ) );
  };
 // EXACT closed-form (a,b,c) per regime (no 2-endpoint interpolation
 // b=(rr-rl)/(pnext-p), whose subtraction cancels on narrow over-generated
 // pieces). Within a regime corr(q*(p),p)=reward(p,B(p))-reward(p,A(p)) is
 // LINEAR in p (B,A linear; reward linear in its argument with the active
 // segment fixed), so G(p)=aF*(sl*p+ic)^2+bF*(sl*p+ic)+cF
 // + (m_corr*p + k_corr) is exactly quadratic.
 // reward decomposition: in active segment m (rhobar_{m-1}<=H<rhobar_m,
 // rhobar_j=segcum[j]*p) reward(p,H)=Rbase[m]*p+segc[m]*H; beyond the last
 // cap it is Rfull*p.
 double Rbase[ 3 ] = { 0 , 0 , 0 } , Rfull = 0;
 { double prev = 0 , acc = 0;
   for( int j = 0 ; j < K ; ++j ) {
    Rbase[ j ] = acc - segc[ j ] * prev;
    acc += segc[ j ] * ( segcum[ j ] - prev );
    prev = segcum[ j ]; }
   Rfull = acc; }
 // linear coeffs (coefP, cst) of reward(p, H(p)=Hs*p+Hi) at p_eval:
 // reward=coefP*p+cst
 auto rewardLin = [ & ]( double Hs , double Hi , double p_eval ,
                         double & coefP , double & cst ) {
  const double H = Hs * p_eval + Hi;
  if( H <= 1e-12 ) { coefP = 0; cst = 0; return; }
  if( ( K > 0 ) && ( H >= segcum[ K - 1 ] * p_eval - 1e-12 ) )
   { coefP = Rfull; cst = 0; return; }     // beyond total cap: marginal 0
  int m = 0;
  for( ; m < K ; ++m ) if( H <= segcum[ m ] * p_eval + 1e-9 ) break;
  if( m >= K ) m = K - 1;
  coefP = Rbase[ m ] + segc[ m ] * Hs; cst = segc[ m ] * Hi;
  };
 // exact (a,b,c) of the piece for a locus q*(p)=sl*p+ic (mpQP critical
 // region), evaluated at interior pm. Curvature aF*sl^2 anchored to the
 // z-piece at q*(pm); b,c include the corr = g(p,min(A,B)) linear coeffs
 // (rewardLin). Called by the mpQP sweep with sl,ic from the
 // finite-diff locus id.
 auto closedABCst = [ & ]( double sl , double ic , double pm ,
                          double & a , double & b , double & c ) {
  const double qm = sl * pm + ic;
  const PieceQuad & pc = F[ findF( qm ) ];
  const double aF = pc.alfa , bF = pc.beta , cF = pc.gamma;
  a = aF * sl * sl;
  double mcorr = 0 , kcorr = 0;
  const double A = std::min( pm - pmin , pmax - pm );
  if( A > 0 ) {                           // corr = g(p, H(p)), H = min(A,B)
   const double d = pm - qm;
   double B = std::min( ramp_up - d , ramp_down + d ); if( B < 0 ) B = 0;
   double Hs , Hi;
   if( B < A - 1e-12 ) {                  // ramp binds: H = B on its branch
    if( d > dpk ) { Hs = sl - 1; Hi = ramp_up   + ic; }   // upper: B = ru - d
    else          { Hs = 1 - sl; Hi = ramp_down - ic; }   // lower: B = rd + d
    }
   else {                                 // ramp slack: H = A on its side
    if( pm < midA ) { Hs = 1; Hi = -pmin; } else { Hs = -1; Hi = pmax; }
    }
   rewardLin( Hs , Hi , pm , mcorr , kcorr );
   }
  b = 2 * aF * sl * ic + bF * sl + mcorr;
  c = aF * ic * ic + bF * ic + cF + kcorr;
  };
 // VERIFY certificate: q*(pp) is the true min of convex phi=F+corr over
 // [qL,qR] iff it cannot be improved either way (sound by convexity; O(1),
 // no Gmin).
 // phi'(q^-/+) = F'(q^-/+) + corr'(q^-/+) (directional).
 auto formOK = [ & ]( const Reg & rr , double pp ) -> bool {
  if( rr.form < 0 ) return( false );
  const double qL = std::max( pp - wu , domL );
  const double qR = std::min( pp + wd , domR );
  const double q = qstarR( rr , pp );
  if( ( q < qL - 1e-7 ) || ( q > qR + 1e-7 ) )
   return( false );                                 // q* left the window
  const double e = 1e-7 * std::max( 1.0 , std::abs( q ) );
  // q-e and q+e are in the same F-piece, unless at a kink
  const PieceQuad & pL = F[ findF( q - e ) ];
  const PieceQuad & pR = ( q + e <= pL.right + 1e-12 ) ? pL
                                                       : F[ findF( q + e ) ];
  const double dphiL = 2 * pL.alfa * q + pL.beta +
                       corrDer( q - e , pp );                    // phi'(q^-)
  const double dphiR = 2 * pR.alfa * q + pR.beta +
                       corrDer( q + e , pp );                    // phi'(q^+)
  const double tol = 1e-7 * std::max( 1.0 ,
                                      std::abs( dphiL ) + std::abs( dphiR ) );
  const bool leftok = ( q <= qL + 1e-7 ) ||
                      ( dphiL <= tol );             // can't improve left
  const bool rightok = ( q >= qR - 1e-7 ) ||
                       ( dphiR >= -tol );           // can't improve right
  return( leftok && rightok );
  };
 // ==================================================================
 // mpQP SWEEP: principled multiparametric-QP construction validated in
 // Python (scratchpad/mpqp_*.py) to match brute-force to ~1e-13 AND be
 // exactly convex for K=1,2 and cap-variants. Locus id by finite difference
 // of q*(p) (Gmin), a COMPLETE event set (crossings of the current locus
 // with all critical-region loci, z-kinks and regime boundaries), and the
 // exact closedABCst piece.
 auto sweepMPQP = [ & ]( PQFun & dst ) {
  dst.clear();
  static thread_local std::vector< std::pair< double , double > > Lall;
  Lall.clear();
  Lall.push_back( { 1.0 , -wu } );                               // window
  Lall.push_back( { 1.0 , wd } );
  Lall.push_back( { 0.0 , domL } );                              // domain
  Lall.push_back( { 0.0 , domR } );
  Lall.push_back( { 1.0 , -dpk } );                              // tent peak
  Lall.push_back( { 2.0 , -pmin - ramp_up } );                   // B=A rise-A
  Lall.push_back( { 0.0 , ramp_down + pmin } );
  Lall.push_back( { 0.0 , pmax - ramp_up } );                    // B=A fall-A
  Lall.push_back( { 2.0 , ramp_down - pmax } );
  for( int m = 0 ; m < K ; ++m ) {                               // B=rhobar_m
   Lall.push_back( { 1.0 + segcum[ m ] , -ramp_up } );
   Lall.push_back( { 1.0 - segcum[ m ] , ramp_down } ); }
  // NOTE: the z-piece stationaries are NOT global loci, only the CURRENT
  // piece's matter for the next event (q* must cross an F-kink, already an
  // event, to reach another piece). Adding them per-iteration avoids
  // O(|F|) spurious over-generation.
  static thread_local std::vector< double > ZK; ZK.clear();
  for( const auto & pc : F ) ZK.push_back( pc.left );
  ZK.push_back( F.back().right );
  static thread_local std::vector< double > RB; RB.clear();
  RB.push_back( midA ); RB.push_back( pmin + ramp_up );
  RB.push_back( domR - ramp_down );
  if( ( wu != ramp_up ) || ( wd != ramp_down ) ) {  // a narrower window
   RB.push_back( pmin + wu ); RB.push_back( domL + wu );
   RB.push_back( domR - wd ); }
  RB.push_back( pmin + Bmax ); RB.push_back( pmax - Bmax );
  RB.push_back( pmin ); RB.push_back( pmax );
  for( int m = 0 ; m < K ; ++m ) {
   if( std::abs( 1 - segcum[ m ] ) > 1e-12 )
    RB.push_back( pmin / ( 1 - segcum[ m ] ) );
   RB.push_back( pmax / ( 1 + segcum[ m ] ) );
   if( segcum[ m ] > 1e-12 ) RB.push_back( Bmax / segcum[ m ] ); }
  std::sort( RB.begin() , RB.end() );  // p-thresholds: sorted so the sweep
                                       // can cursor them
  // FORM-CARRY fast path: carry the finite-diff locus (s,t) across F-piece
  // boundaries (z-kinks: form unchanged, only the underlying quadratic
  // differs -> closedABCst re-derives the piece with NO Gmin). A pre-emit
  // certificate checks the locus over the WHOLE piece [p,pnext] (3 probes);
  // a stale carry re-acquires (fresh finite diff), and a fresh locus that
  // still fails an unforeseen sub-event is bisected toward p (progress
  // guaranteed). Re-Gmin fires only at genuine form changes, not at every
  // z-kink.
  // configuration of q*(pp) = s pp + t: the piece of F holding it and, for
  // the reward g(pp, H), H = min(A,B), which bound gives H (the ramp on
  // either branch of the tent or at its peak, the band on either side of
  // midA or at A = B) and the segment of the reward that H falls in
  auto config = [ & ]( const Reg & rr , double pp ) -> int {
   const double q = qstarR( rr , pp );
   const double A = std::min( pp - pmin , pmax - pp );
   int rg = 0 , sg = 0;
   if( A > 0 ) {
    const double d = pp - q , tol = 1e-9 * std::max( 1.0 , std::abs( pp ) );
    double B = std::min( ramp_up - d , ramp_down + d ); if( B < 0 ) B = 0;
    double H;
    if( std::abs( B - A ) <= tol ) { rg = 1; H = A; }
    else if( B < A ) { H = B;
     rg = ( d > dpk + tol ) ? 2 : ( ( d < dpk - tol ) ? 3 : 4 ); }
    else { H = A; rg = ( pp < midA ) ? 5 : 6; }
    if( H <= 1e-12 ) sg = 0;
    else if( ( K > 0 ) && ( H >= segcum[ K - 1 ] * pp - 1e-12 ) ) sg = K + 1;
    else {
     sg = 1;
     while( ( sg < K ) && ( H > segcum[ sg - 1 ] * pp + 1e-9 ) ) ++sg; }
    }
   return( ( findF( q ) * 8 + rg ) * 4 + sg );
   };
  auto okPiece = [ & ]( const Reg & rr , double pa , double pb ) -> bool {
   // within a fixed configuration the optimality conditions are affine in
   // p, so they hold on an interval: if q* is in the same configuration at
   // both probes and the certificate holds there, it holds in between
   const double w = pb - pa , p1 = pa + 0.02 * w , p2 = pa + 0.98 * w;
   return( ( config( rr , p1 ) == config( rr , p2 ) ) &&
           formOK( rr , p1 ) && formOK( rr , p2 ) ); };
  // ROBUST TAIL FILL: cover [p0,phi] with an adaptive-linear Gmin
  // subdivision. Used when the finite-diff form-ID fails (okPiece rejects /
  // bisection collapses): a plain BREAK would TRUNCATE the value function's
  // domain and silently DROP DP states (landing powers above p0), making
  // the DP miss reachable optimal schedules; falling back to
  // exact-at-samples linear pieces keeps the full [plo,phi] domain always
  // emitted. Gmin is exact wherever the ramp window is non-empty.
  auto fillTail = [ & ]( double p0 ) {
   if( p0 >= phi - 1e-9 ) return;
   const double vmid = Gmin( 0.5 * ( p0 + phi ) ).first;
   if( vmid >= TUEDPINF ) return;   // no reachable landing: nothing to add
   const double tol = 1e-7 * std::max( 1.0 , std::abs( vmid ) );
   static thread_local std::vector< std::pair< double , double > > stk;
   stk.clear();
   stk.push_back( { p0 , phi } ); int g2 = 0;
   while( ! stk.empty() && ( g2++ < 200000 ) ) {
    const auto ab = stk.back(); stk.pop_back();
    const double a = ab.first , b = ab.second , m = 0.5 * ( a + b );
    const double va = Gmin( a ).first , vb = Gmin( b ).first ,
                 vm = Gmin( m ).first;
    // an end that no move reaches: the interval is not dropped whole, as
    // the reachable part of it would be lost, but halved until what is left
    // out is narrower than the sliver the trimming drops anyway
    if( ( va >= TUEDPINF ) || ( vb >= TUEDPINF ) ) {
     if( ( b - a > 1e-9 ) && ( ( va < TUEDPINF ) || ( vb < TUEDPINF ) ||
                               ( vm < TUEDPINF ) ) ) {
      stk.push_back( { m , b } );
      stk.push_back( { a , m } );
      }
     continue;
     }
    const double lin = va + ( vb - va ) * ( m - a ) / ( b - a );
    if( ( b - a < 1e-5 ) ||
        ( ( vm < TUEDPINF ) && ( std::abs( vm - lin ) <= tol ) ) ) {
     const double sl = ( vb - va ) / ( b - a );
     dst.push_back( { 0.0 , sl , va - sl * a , a , b } ); }
    else { stk.push_back( { m , b } );
           stk.push_back( { a , m } ); }   // left first (in order)
    }
   };
  double p = plo; int guard = 0; bool haveForm = false; double s = 0 , t = 0;
  int zkptr = 0;   // sweep-line cursor into the sorted z-kinks
                   // (q*=s*p+t is monotone, s>0)
  int rbptr = 0;   // sweep-line cursor into the sorted regime boundaries
                   // (p is monotone non-decr)
  static thread_local std::vector< double > LX;
  LX.clear(); int lxptr = 0;               // locus-crossing p's
  while( ( p < phi - 1e-9 ) && ( guard++ < 200000 ) ) {
   bool justAcq = false;
   if( ! haveForm ) {          // (re)acquire the locus by robust finite diff
    const double e1 = 1e-7 * std::max( 1.0 , std::abs( p ) );
    const auto g1 = Gmin( p + e1 );
    if( g1.first >= TUEDPINF ) {
     fillTail( p ); break; }
    const double q1 = g1.second , pe = p + e1;
    const double e2 = 2 * e1 , q2 = Gmin( p + e2 ).second;
    s = ( q2 - q1 ) / e1; t = q1 - s * pe; haveForm = true; justAcq = true;
    // SNAP the finite-diff locus to the EXACT analytic locus: the ~1e-6
    // slope noise would give a ~1e-4 intercept error that ACCUMULATES over
    // the horizon. PIN (|s|~0): the pin sits at the exact argmin q1.
    // MOVING: pick the Lall (slope,intercept) whose line best fits both
    // exact argmin probes (pe,q1),(p+e2,q2). A small measured slope is not
    // always a pin: the lower-tent line of a cumulative participation
    // rhobar_m > 1/2 (e.g., both reserves rewarded) has the slope
    // 1 - rhobar_m in ( 0 , 1/2 ), and it is taken when it fits the probes
    // better than the pin does.
    const double tolS = 1e-6 * std::max( 1.0 , std::abs( q1 ) );
    auto fit = [ & ]( const std::pair< double , double > & L ) {
     return( std::abs( L.first * pe + L.second - q1 )
             + std::abs( L.first * ( p + e2 ) + L.second - q2 ) ); };
    if( std::abs( s ) < 0.5 ) {
     double bd = 1e300 , bs = 0.0 , bt = q1;
     for( const auto & L : Lall )
      if( ( L.first > 1e-12 ) && ( L.first < 0.5 ) ) {
       const double dd = fit( L );
       if( dd < bd ) { bd = dd; bs = L.first; bt = L.second; } }
     if( ( bd <= tolS ) && ( bd < std::abs( q2 - q1 ) ) )
      { s = bs; t = bt; }
     else
      { s = 0.0; t = q1; }
     }
    else {
     double bd = 1e300 , bs = s , bt = t;
     for( const auto & L : Lall ) {
      const double dd = fit( L );
      if( dd < bd ) { bd = dd; bs = L.first; bt = L.second; } }
     if( bd <= tolS ) { s = bs; t = bt; }
     }
    }
   if( justAcq ) {   // (s,t) just (re)set: cache the sorted locus-crossing
    LX.clear();      // p-values, reset cursor
    for( const auto & L : Lall ) if( std::abs( L.first - s ) > 1e-12 ) {
     const double pp = ( L.second - t ) / ( s - L.first );
     if( pp > p + 1e-9 ) LX.push_back( pp ); }
    std::sort( LX.begin() , LX.end() ); lxptr = 0;
    }
   const double qcur = s * p + t;   // argmin at p under the carried locus
   double pnext = phi;
   while( ( lxptr < ( int ) LX.size() ) &&
          ( LX[ lxptr ] <= p + 1e-9 ) ) ++lxptr;              // drop passed
   if( ( lxptr < ( int ) LX.size() ) && ( LX[ lxptr ] < pnext ) )
    pnext = LX[ lxptr ];                                    // nearest > p
   if( std::abs( s ) > 1e-12 ) {
    // z-kink crossings: q*(p)=s*p+t rises monotonically (s>0), so z-kinks
    // are crossed in increasing order, only the NEXT z-kink above qcur
    // can end this piece. Advance a cursor instead of rescanning all of ZK
    // every step (an O(|F|)-per-step scan would dominate the sweep).
    const int nzk = ( int ) ZK.size();
    if( justAcq ) {          // form (hence q*) jumped: relocate the cursor
     int lo = 0 , hi = nzk;
     while( lo < hi ) { const int m = ( lo + hi ) / 2;
      if( ZK[ m ] <= qcur + 1e-9 ) lo = m + 1; else hi = m; }
     zkptr = lo; }
    else while( ( zkptr < nzk ) && ( ZK[ zkptr ] <= qcur + 1e-9 ) ) ++zkptr;
    if( zkptr < nzk ) {
     const double pp = ( ZK[ zkptr ] - t ) / s;
     if( ( pp > p + 1e-9 ) && ( pp < pnext ) ) pnext = pp; }
    const PieceQuad & zp = F[ findF( qcur ) ];  // current z-piece
    if( zp.alfa > 1e-15 ) {                     // stationaries only
     const double base = -zp.beta / ( 2 * zp.alfa );
     double sq = ( base - t ) / s;
     if( ( sq > p + 1e-9 ) && ( sq < pnext ) ) pnext = sq;
     for( int m = 0 ; m < K ; ++m ) {
      sq = ( base - segc[ m ] / ( 2 * zp.alfa ) - t ) / s;
      if( ( sq > p + 1e-9 ) && ( sq < pnext ) ) pnext = sq;
      sq = ( base + segc[ m ] / ( 2 * zp.alfa ) - t ) / s;
      if( ( sq > p + 1e-9 ) && ( sq < pnext ) ) pnext = sq; }
     }
    }
   while( ( rbptr < ( int ) RB.size() ) &&
          ( RB[ rbptr ] <= p + 1e-9 ) )
    ++rbptr;                                               // drop passed RBs
   if( ( rbptr < ( int ) RB.size() ) && ( RB[ rbptr ] < pnext ) )
    pnext = RB[ rbptr ];                                    // nearest RB > p
   if( pnext > phi ) pnext = phi;
   if( pnext <= p + 1e-12 ) {
    fillTail( p ); break; }
   double pm = 0.5 * ( p + pnext );
   const Reg rr = ( std::abs( s ) < 1e-12 ) ? Reg{ 0 , t , 0 , 0 , 0 }
                                          : Reg{ 1 , 0 , s , t , 0 };
   bool bisected = false;
   if( ! okPiece( rr , p , pnext ) ) {
    if( ! justAcq )
     { haveForm = false; continue; }  // stale carry: re-acquire fresh at p
    int bg = 0;              // fresh locus valid at p but not across
                             // [p,pnext]: an event the scan cannot see
                             // -> bisect toward p
    while( ( ! okPiece( rr , p , pnext ) ) && ( pnext > p + 1e-9 ) &&
           ( bg++ < 80 ) )
     pnext = 0.5 * ( p + pnext );
    if( pnext <= p + 1e-9 ) {
     fillTail( p ); break; }
    pm = 0.5 * ( p + pnext ); bisected = true;
    }
   double a , b , c; closedABCst( s , t , pm , a , b , c );
   dst.push_back( { a , b , c , p , pnext } );
   haveForm = ! bisected;    // carry the locus; a bisected boundary IS a
   p = pnext;                // form change
   }
  // the step budget is spent before the domain is covered: as at a break,
  // the rest of [plo,phi] is filled, never dropped, which would lose the
  // reachable states above p
  if( guard > 200000 )
   fillTail( p );
  // coalesce ONLY truly-identical adjacent pieces (same quadratic).
  // NB: a VALUE-based merge is UNSOUND here, two pieces that agree in
  // value+slope at their shared kink diverge only QUADRATICALLY over a
  // narrow interval, so different-curvature pieces test "value-close" and
  // merge, keeping the wrong alfa; that wrong curvature then propagates
  // through the horizon. Merge on COEFFICIENTS.
  if( dst.size() > 1 ) {
   PQFun m; m.reserve( dst.size() ); m.push_back( dst.front() );
   for( std::size_t i = 1 ; i < dst.size() ; ++i ) {
    const PieceQuad & bb = m.back() , & cc = dst[ i ];
    const bool same = ( std::abs( bb.alfa - cc.alfa ) <=
                        1e-9 * std::max( 1.0 , std::abs( cc.alfa ) ) )
                   && ( std::abs( bb.beta - cc.beta ) <=
                        1e-7 * std::max( 1.0 , std::abs( cc.beta ) ) )
                   && ( std::abs( bb.gamma - cc.gamma ) <=
                        1e-6 * std::max( 1.0 , std::abs( cc.gamma ) ) );
    if( same ) m.back().right = cc.right; else m.push_back( cc );
    }
   dst.swap( m );
   }
  };
 // the multiparametric-QP sweep builds out, whose stored value function is
 // exactly convex; on a finite-diff form-ID failure it never truncates the
 // domain (which would drop every landing power above that point, losing
 // reachable high-power DP states): fillTail covers the whole [plo,phi]
 // with robust adaptive-linear Gmin pieces
 sweepMPQP( out );
 // as at the end of sliding_min(): a domain collapsed to a single point is
 // a value, not the absence of one
 if( out.empty() && ( plo <= phi + 1e-12 ) ) {
  const double v = Geval( plo );
  if( v < TUEDPINF )
   out.push_back( { 0 , 0 , v , plo , phi } );
  }
 }  // end( ThermalUnitDPSolverBase::sliding_min_corr )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_corr_argmin(
 const PQFun & F , double ramp_up , double ramp_down , Index t , double p ,
 double acap , double win_up , double win_down ) const
{
 if( F.empty() ) return( p );
 // window of the scheduled move, the tent being that of ramp_up / ramp_down
 const double wu = std::isnan( win_up ) ? ramp_up : win_up;
 const double wd = std::isnan( win_down ) ? ramp_down : win_down;
 const double domL = F.front().left , domR = F.back().right;
 const double qL = std::max( p - wu , domL );
 const double qR = std::min( p + wd , domR );
 if( qR - qL <= 1e-12 ) return( std::min( std::max( p - wu , domL ) ,
                                          domR ) );

 const double cp = primary_reserve_cost.empty()   ? 0
                                                  : primary_reserve_cost[ t ];
 const double cs = secondary_reserve_cost.empty()
                   ? 0 : secondary_reserve_cost[ t ];

 // energy argmin (projection of argmin F onto the window) -- also the answer
 // when no reserve is rewarded
 double pstar = 0 , fstar = TUEDPINF;
 for( const auto & pc : F ) {
  const double q = argmin_piece( pc ) , v = eval_piece( pc , q );
  if( v < fstar ) { fstar = v; pstar = q; }
  }
 double qeng = pstar;
 if( p > pstar + wu )        qeng = p - wu;
 else if( p < pstar - wd ) qeng = p + wd;
 if( qeng < qL ) qeng = qL;
 if( qeng > qR ) qeng = qR;
 if( ( cp >= 0 ) && ( cs >= 0 ) )
  return( qeng );

 const double pmin = min_power[ t ];
 const double pmax = ( acap < 0.0 ) ? max_power[ t ] : acap;  // shut-down cap
 const double rp = primary_rho.empty()   ? 0 : primary_rho[ t ];
 const double rs = secondary_rho.empty() ? 0 : secondary_rho[ t ];
 double rho1 = 0 , rho2 = 0;
 if( ( cp < 0 ) && ( cs < 0 ) ) {
  if( cp <= cs ) { rho1 = rp; rho2 = rs; } else { rho1 = rs; rho2 = rp; }
  }
 else if( cp < 0 ) rho1 = rp; else rho1 = rs;
 const double rhot = rho1 + rho2;

 const double A = std::min( p - pmin , pmax - p );
 auto corr = [ & ]( double q ) -> double {
  if( A <= 0 ) return( 0 );
  const double d = p - q;
  double B = std::min( ramp_up - d , ramp_down + d );
  if( B < 0 ) B = 0;
  if( B >= A ) return( 0 );
  double pr , sr;
  return( reserve_alloc_band( t , p , B , pr , sr ) -
          reserve_alloc_band( t , p , A , pr , sr ) );
  };

 static thread_local std::vector< double > qs;
 qs.clear();
 qs.push_back( qL ); qs.push_back( qR );
 for( const auto & pc : F )
  if( ( pc.left > qL + 1e-12 ) && ( pc.left < qR - 1e-12 ) )
   qs.push_back( pc.left );
 auto add_v = [ & ]( double v ) {
  if( v <= 1e-12 ) return;
  const double q1 = p - ramp_up + v , q2 = p + ramp_down - v;
  if( ( q1 > qL + 1e-12 ) && ( q1 < qR - 1e-12 ) ) qs.push_back( q1 );
  if( ( q2 > qL + 1e-12 ) && ( q2 < qR - 1e-12 ) ) qs.push_back( q2 );
  };
 if( A > 0 ) { add_v( A ); add_v( rho1 * p );
               if( rho2 > 0 ) add_v( rhot * p ); }
 { const double qpk = p - 0.5 * ( ramp_up - ramp_down );
   if( ( qpk > qL + 1e-12 ) && ( qpk < qR - 1e-12 ) ) qs.push_back( qpk ); }
 std::sort( qs.begin() , qs.end() );
 double best = TUEDPINF , bestq = qeng;
 auto upd = [ & ]( double q ) {
  const double v = eval( F , q ) + corr( q );
  if( v < best ) { best = v; bestq = q; } };
 for( std::size_t i = 0 ; i + 1 < qs.size() ; ++i ) {
  const double a = qs[ i ] , b = qs[ i + 1 ];
  if( b - a <= 1e-12 ) continue;
  upd( a ); upd( b );
  const double mid = 0.5 * ( a + b );
  double aF = 0 , bF = 0;
  for( const auto & pc : F )
   if( ( mid >= pc.left - 1e-12 ) && ( mid <= pc.right + 1e-12 ) ) {
    aF = pc.alfa; bF = pc.beta; break;
    }
  const double sc = ( corr( b ) - corr( a ) ) / ( b - a );
  if( aF > 1e-16 ) {
   const double qv = - ( bF + sc ) / ( 2.0 * aF );
   if( qv > a && qv < b ) upd( qv );
   }
  }
 return( bestq );

 }  // end( ThermalUnitDPSolverBase::reserve_corr_argmin )

/*--------------------------------------------------------------------------*/
/*--------------- End File ThermalUnitDPSolverBase.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
