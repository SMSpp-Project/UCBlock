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
#include <cassert>
#include <cmath>
#include <limits>

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------- SHARED DATA LOADING ----------------------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::load_common_parameters( void )
{
 ++f_load_epoch;  // what depends on the data is no longer valid

 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) )
  throw( std::runtime_error(
  "ThermalUnitDPSolverBase::load_common_parameters: unable to lock the Block."
   ) );
 // the read lock is released however the method ends, a throw included
 ReadUnlock unlock{ owned ? nullptr : f_Block };

 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 // the deviation from a reference schedule is a term of the Objective of the
 // unit that this Solver does not have, i.e., it would answer for a unit
 // that pays nothing to depart from its schedule: rather than a value that
 // is not the one of the Objective, it refuses the unit
 if( ! b->get_reference_schedule().empty() )
  throw( std::invalid_argument(
   "ThermalUnitDPSolverBase::load_common_parameters: a unit with a reference "
   "schedule is not supported" ) );

 // scalar parameters of the unit
 time_horizon = b->get_time_horizon();
 init_up_down_time = b->get_init_up_down_time();
 min_up_time = b->get_min_up_time();
 min_down_time = b->get_min_down_time();
 initial_power = b->get_initial_power();

 compute_t_init();

 // startup and shutdown costs, power bounds and shutdown/startup ramp bounds
 startup_costs = b->get_start_up_cost();
 shutdown_costs = b->get_shut_down_cost();
 load_start_up_tiers();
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

 fill_reactive_delta();  // the reactive increment of being on

 load_extra_parameters();  // under the same read lock

}  // end( ThermalUnitDPSolverBase::load_common_parameters )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::load_start_up_tiers( void )
{
 auto b = static_cast< const ThermalUnitBlock * >( f_Block );
 su_layer_cost.clear();
 const auto & delay = b->get_start_up_tier_delay();
 if( delay.empty() )
  return;

 // the durations min_down_time , ... , L_S, the last one standing for all
 // the longer ones, which are in the cold tier; a start-up within the
 // horizon is at most T - 1 - tau_0 instants after the shut-down before it
 // ( T - 1 if that is in the horizon), and no longer duration is needed
 const Index mdt = std::max( min_down_time , Index( 1 ) );
 const Index dmax = time_horizon - 1 + Index( std::max( - init_up_down_time ,
                                                        0 ) );
 const Index LS = std::min( Index( delay.back() ) , dmax );
 // off since at least L_S > T instants, the run before the horizon is cold
 // at every start-up and those within it last at most T - 1 instants: the
 // durations up to T - 1, then one layer for the cold start, which no run
 // within the horizon reaches before T - 1
 if( ( init_up_down_time <= - int( delay.back() ) ) &&
     ( Index( delay.back() ) > time_horizon ) ) {
  for( Index d = mdt ; d < time_horizon ; ++d )
   su_layer_cost.push_back( b->start_up_tier_cost( d ) );
  su_layer_cost.push_back( b->start_up_tier_cost( Index( delay.back() ) ) );
  }
 else {
  const Index Lr = LS > mdt ? LS - mdt + 1 : 1;
  su_layer_cost.resize( Lr );
  for( Index l = 0 ; l < Lr ; ++l )
   su_layer_cost[ l ] = b->start_up_tier_cost( mdt + l );
  }
 // the trailing costs equal to the last one are those of the longer runs,
 // which the last layer stands for anyway
 while( ( su_layer_cost.size() > 1 ) &&
        ( su_layer_cost[ su_layer_cost.size() - 2 ] == su_layer_cost.back() ) )
  su_layer_cost.pop_back();

 }  // end( ThermalUnitDPSolverBase::load_start_up_tiers )

/*--------------------------------------------------------------------------*/
// t_init: first instant at which the commitment decision is genuinely
// free. If the unit was on before the horizon and min_up_time has not
// been satisfied yet, the first few instants must stay on; symmetrically
// for init_up_down_time < 0 and min_down_time. It is used only to compute
// the start_up / shut_down indicator variables in get_var_solution().

void ThermalUnitDPSolverBase::compute_t_init( void )
{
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

 }  // end( ThermalUnitDPSolverBase::compute_t_init )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::design_value( double v )
{
 f_raw_value = v;

 const double Q_star = v < TUEDPINF ? reactive_value() : 0;

 if( ! has_design )
  return( v + Q_star );  // the reactive term is always incurred

 // a commitment fixed ON (or the design variable fixed to 1) forces the
 // unit to be built regardless of the economics; if it cannot (no feasible
 // schedule, or the design variable fixed to 0) the problem is infeasible,
 // since the all-zero "not built" solution violates the fixings
 if( ( ! f_no_build ) && ( v < TUEDPINF ) &&
     ( f_must_build || ( v + Q_star + design_cost <= 0 ) ) ) {
  design_on = true;
  return( v + ( Q_star + design_cost ) );
  }
 design_on = false;
 return( f_must_build ? TUEDPINF : 0.0 );

 }  // end( ThermalUnitDPSolverBase::design_value )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::unit_penalties( double zs , double & d0 ,
					     double & d1 ) const
{
 if( ! has_design )
  return;
 if( f_no_build ) {  // the unit is not built, and its schedule all off
  d0 = 0;
  d1 = TUEDPINF;
  return;
  }
 if( f_must_build )  // the unit is built whatever the fixing
  return;

 // built, value W, or not, value 0 with the schedule all off
 const double W = zs + reactive_value() + design_cost;
 const double phi = std::min( 0.0 , W );
 d1 = d1 + ( W - phi );
 d0 = std::min( 0.0 , d0 + W ) - phi;

 }  // end( ThermalUnitDPSolverBase::unit_penalties )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolverBase::write_reduced_cost( ColVariable & x ,
						  double rc )
{
 for( Index i = 0 ; i < x.get_num_active() ; ++i )
  if( auto c = dynamic_cast< OneVarConstraint * >( x.get_active( i ) ) )
   if( ( c->get_lhs() <= 0 ) && ( c->get_rhs() >= 1 ) ) {
    c->set_dual( - rc );
    return( true );
    }
 return( false );

 }  // end( ThermalUnitDPSolverBase::write_reduced_cost )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reactive_value( void ) const
{
 // the reactive power, separable from the schedule: the end of the box
 // that minimises the cost of each instant
 double Q_star = 0;
 if( ! reactive_linear_term.empty() )
  for( Index t = 0 ; t < time_horizon ; ++t ) {
   const double c = reactive_linear_term[ t ];
   if( c != 0 )
    Q_star += std::min( c * reactive_min[ t ] , c * reactive_max[ t ] );
   }
 return( Q_star );

 }  // end( ThermalUnitDPSolverBase::reactive_value )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::estimate_level( double v ) const
{
 if( has_design || ( ! std::isfinite( v ) ) )
  return( TUEDPINF );

 // the margin of the accuracy, as in MILPSolver::set_objective_limit_of()
 const double scale = std::max( 1.0 , std::abs( v ) );
 double slack = 1e-6 * scale;
 if( std::isfinite( f_rel_acc ) && ( f_rel_acc > 0 ) )
  slack = std::max( slack , f_rel_acc * scale );
 if( std::isfinite( f_abs_acc ) && ( f_abs_acc > 0 ) )
  slack = std::max( slack , f_abs_acc );
 return( v + slack - reactive_value() );

 }  // end( ThermalUnitDPSolverBase::estimate_level )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::schedule_cost(
                                         const std::vector< double > & sP ,
                                         const std::vector< bool > & sU ,
                                         const std::vector< int > & sM ) const
{
 // the cost of the schedule at the current costs, with its optimal reserves
 // at the current prices [see reserve_band()], the shut-down at 0 of a unit
 // on before the horizon charged as both dynamic programs do
 const Index n = time_horizon;
 double v = 0;
 bool on = init_up_down_time > 0;
 long first = init_up_down_time;   // the first instant of the off run
 for( Index t = 0 ; t < n ; ++t ) {
  if( sU[ t ] ) {
   const double p = sP[ t ];
   v += ( quad_term[ t ] * p + linear_term[ t ] ) * p + const_term[ t ] +
        reactive_delta[ t ] + tag_cost( t , sM[ t ] );
   if( f_rewarded ) {
    double pr , sr;
    v += reserve_alloc_band( t , p , reserve_band( t , sP , sU ) , pr , sr );
    }
   if( ( ! on ) && ( ! startup_costs.empty() ) )
    v += startup_costs[ t ];
   if( ( ! on ) && ( ! su_layer_cost.empty() ) )
    v += su_tier( Index( long( t ) - first ) );
   }
  else {
   if( on && ( ! shutdown_costs.empty() ) )
    v += shutdown_costs[ t ];
   if( on )
    first = long( t );
   }
  on = sU[ t ];
  }
 return( v );

 }  // end( ThermalUnitDPSolverBase::schedule_cost )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::drift_prices( DriftPrices & th ) const
{
 const Index T = time_horizon;
 auto take = []( const std::vector< double > & v , Index n ) {
  return( v.empty() ? std::vector< double >( n , 0.0 ) : v );
  };
 th.lin = take( linear_term , T );
 th.cp = take( primary_reserve_cost , T );
 th.cs = take( secondary_reserve_cost , T );
 th.quad = quad_term;

 }  // end( ThermalUnitDPSolverBase::drift_prices )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolverBase::drift_build( const DriftPrices & th ,
                                           Drift & d ) const
{
 const Index T = time_horizon;
 if( ( th.lin.size() != T ) || ( th.quad != quad_term ) )
  return( false );

 // the least change over [ lo , hi ] of b p + g( p , min{ p - lo , hi - p
 // } ), g the reserves at the changes of their costs: it is piecewise
 // linear in p, with its kinks at the middle of the box and where a cap of
 // the reserves, or the two together, meet the band
 auto least = [ & ]( Index t , double db , double dcp , double dcs ,
                     double lo , double hi ) -> double {
  if( lo > hi + 1e-12 )
   return( TUEDPINF );
  hi = std::max( lo , hi );
  const double rp = primary_rho.empty() ? 0 : primary_rho[ t ];
  const double rs = secondary_rho.empty() ? 0 : secondary_rho[ t ];
  if( ( ( dcp >= 0 ) || ( rp == 0 ) ) && ( ( dcs >= 0 ) || ( rs == 0 ) ) )
   return( std::min( db * lo , db * hi ) );
  auto f = [ & ]( double p ) {
   double pr , sr;
   return( db * p + greedy_reserves( rp * p , rs * p , dcp , dcs ,
                                     std::min( p - lo , hi - p ) , pr ,
                                     sr ) );
   };
  double v = std::min( f( lo ) , f( hi ) );
  v = std::min( v , f( ( lo + hi ) / 2 ) );
  for( const double r : { rp , rs , rp + rs } ) {
   if( r <= 0 )
    continue;
   if( r < 1 ) {
    const double p = lo / ( 1 - r );
    if( ( p > lo ) && ( p < hi ) )
     v = std::min( v , f( p ) );
    }
   const double p = hi / ( 1 + r );
   if( ( p > lo ) && ( p < hi ) )
    v = std::min( v , f( p ) );
   }
  return( v );
  };

 for( int r = 0 ; r < 4 ; ++r ) {
  d.q[ r ].resize( T );
  d.x[ r ].resize( T );
  }
 d.P.assign( T + 1 , 0 );
 d.A.assign( T + 1 , 0 );
 d.X.assign( T + 1 , 0 );
 d.Pinf.assign( T + 1 , 0 );
 d.D = 0;

 for( Index t = 0 ; t < T ; ++t ) {
  const double db = linear_term[ t ] - th.lin[ t ];
  const double dcp = ( primary_reserve_cost.empty() ? 0.0
                       : primary_reserve_cost[ t ] ) - th.cp[ t ];
  const double dcs = ( secondary_reserve_cost.empty() ? 0.0
                       : secondary_reserve_cost[ t ] ) - th.cs[ t ];
  const double lo = min_power[ t ];
  const double mx = max_power[ t ];
  const double su = std::min( bound_on.empty() ? mx
                                               : double( bound_on[ t ] ) ,
                              mx );
  const double sd = ( ( t + 1 < T ) && ( ! bound_down.empty() ) )
                    ? double( bound_down[ t + 1 ] ) : TUEDPINF;
  const double cap[ 4 ] = { mx , su , std::min( mx , sd ) ,
                            std::min( su , sd ) };
  double m = 0;
  for( int r = 0 ; r < 4 ; ++r ) {
   d.q[ r ][ t ] = least( t , db , dcp , dcs , lo , cap[ r ] );
   const double x = least( t , - db , - dcp , - dcs , lo , cap[ r ] );
   d.x[ r ][ t ] = x < TUEDPINF ? - x : TUEDPINF;
   if( d.q[ r ][ t ] < TUEDPINF )
    m = std::max( m , - d.q[ r ][ t ] );
   }
  if( t == 0 ) {
   // the run of a unit on before the horizon, whose output at 0 is also
   // within the ramps from the initial power
   const double li = std::max( lo , initial_power - delta_ramp_down[ 0 ] );
   const double hi = std::min( mx , initial_power + delta_ramp_up[ 0 ] );
   d.qi = least( 0 , db , dcp , dcs , li , hi );
   d.qis = least( 0 , db , dcp , dcs , li , std::min( hi , sd ) );
   const double xi = least( 0 , - db , - dcp , - dcs , li , hi );
   const double xis = least( 0 , - db , - dcp , - dcs , li ,
                             std::min( hi , sd ) );
   d.xi = xi < TUEDPINF ? - xi : TUEDPINF;
   d.xis = xis < TUEDPINF ? - xis : TUEDPINF;
   for( const double q : { d.qi , d.qis } )
    if( q < TUEDPINF )
     m = std::max( m , - q );
   }
  d.D += m;
  const double q = d.q[ 0 ][ t ];
  const double x = d.x[ 0 ][ t ];
  const bool fin = ( q < TUEDPINF ) && ( x < TUEDPINF );
  d.P[ t + 1 ] = d.P[ t ] + ( fin ? q : 0 );
  d.X[ t + 1 ] = d.X[ t ] + ( fin ? x : 0 );
  d.A[ t + 1 ] = d.A[ t ] + ( fin ? std::max( std::abs( q ) ,
                                              std::abs( x ) ) : 0 );
  d.Pinf[ t + 1 ] = d.Pinf[ t ] + ( fin ? 0 : 1 );
  }
 return( true );

 }  // end( ThermalUnitDPSolverBase::drift_build )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::drift_run( const Drift & d , Index h ,
                                           Index k , bool init , bool stop ,
                                           bool upper , double & mag ) const
{
 mag = 0;
 if( k <= h )
  return( 0 );
 const Index last = k - 1;
 const bool alone = ( last == h ) && stop;
 const auto & q = upper ? d.x : d.q;
 const double first = init ? ( upper ? ( alone ? d.xis : d.xi )
                                     : ( alone ? d.qis : d.qi ) )
                           : q[ alone ? 3 : 1 ][ h ];
 if( ! ( first < TUEDPINF ) )
  return( TUEDPINF );
 double v = first;
 mag = std::abs( first );
 if( last > h ) {
  const Index l = h + 1;
  const Index r = stop ? last : last + 1;
  if( r > l ) {
   if( d.Pinf[ r ] > d.Pinf[ l ] )
    return( TUEDPINF );
   v += upper ? d.X[ r ] - d.X[ l ] : d.P[ r ] - d.P[ l ];
   mag += d.A[ r ] - d.A[ l ];
   }
  if( stop ) {
   const double e = q[ 2 ][ last ];
   if( ! ( e < TUEDPINF ) )
    return( TUEDPINF );
   v += e;
   mag += std::abs( e );
   }
  }
 return( v );

 }  // end( ThermalUnitDPSolverBase::drift_run )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::least_on_cost( Index t , double c ,
                                               const PQFun & disc ,
                                               PQFun & G , double db ,
                                               double lo , double hi ,
                                               double * arg ) const
{
 const double l = std::isnan( lo ) ? double( min_power[ t ] ) : lo;
 const double u = std::isnan( hi ) ? double( max_power[ t ] ) : hi;
 G.assign( 1 , { quad_term[ t ] , linear_term[ t ] + db , c , l , u } );
 add_pwq( G , disc );
 if( l > u + 1e-12 )
  return( TUEDPINF );
 const auto m = min_over( G , l , u );
 if( arg )
  *arg = m.second;
 return( m.first );

 }  // end( ThermalUnitDPSolverBase::least_on_cost )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::lag_minima( const LagMu & mu , bool moves ,
                                          double sigma , LagMin & out ,
                                          const LagMin * zero ) const
{
 const Index T = time_horizon;
 for( int r = 0 ; r < 4 ; ++r ) {
  out.q[ r ].resize( T );
  out.p[ r ].resize( T );
  out.r[ r ].resize( T );
  }
 out.P.assign( T + 1 , 0 );
 out.Pinf.assign( T + 1 , 0 );

 auto mu_u = [ & ]( Index t ) { return( t < mu.u.size() ? mu.u[ t ] : 0.0 ); };
 auto mu_d = [ & ]( Index t ) { return( t < mu.d.size() ? mu.d[ t ] : 0.0 ); };

 // the minimum of the instant t over the box [ lo , hi ] with the cap of
 // the band cap and its floor fl (the box is never above the cap, which
 // the reserve term (2) needs to be convex in p [see the file comment]);
 // an empty box is +INF, a box empty by less than eps a point, as in the
 // sweeps of the economic dispatches
 PQFun G;
 auto one = [ & ]( Index t , double lo , double hi , double cap , double fl ,
                   double db , double gam , double kap , double & p ,
                   double & r ) -> double {
  p = lo;
  r = 0;
  if( lo > hi + eps )
   return( TUEDPINF );
  hi = std::max( lo , hi );
  assert( hi <= cap + 1e-12 );
  const PQFun disc = ( hi > lo + 1e-12 ) && f_rewarded
                     ? build_reserve_discount( t , cap , fl , gam ) : PQFun();
  const double v = least_on_cost( t , kap , disc , G , db , lo , hi , &p );
  if( ! ( v < TUEDPINF ) )
   return( TUEDPINF );
  double pr , sr;
  if( f_rewarded )
   reserve_alloc( t , p , pr , sr , cap , fl , gam );
  else
   pr = sr = 0;
  r = pr + sr;
  return( moves ? v + std::min( 0.0 , min_move_cost( t ) ) : v );
  };

 double mag = 0;
 for( Index t = 0 ; t < T ; ++t ) {
  const double ut = t > 0 ? mu_u( t ) : 0.0 , dt = t > 0 ? mu_d( t ) : 0.0;
  const double un = t + 1 < T ? mu_u( t + 1 ) : 0.0;
  const double dn = t + 1 < T ? mu_d( t + 1 ) : 0.0;
  const double lo = min_power[ t ];
  const double mx = max_power[ t ];
  const double Pt = std::max( std::abs( lo ) , std::abs( mx ) );
  mag += ( ut + dt ) * ( delta_ramp_up[ t ] + delta_ramp_down[ t ] +
                         2 * Pt ) + ( un + dn ) * Pt;
  const bool touched = ( ut != 0 ) || ( dt != 0 ) || ( un != 0 ) ||
                       ( dn != 0 );
  if( zero && ( ! touched ) && ( t > 0 ) ) {
   for( int r = 0 ; r < 4 ; ++r ) {
    out.q[ r ][ t ] = zero->q[ r ][ t ];
    out.p[ r ][ t ] = zero->p[ r ][ t ];
    out.r[ r ][ t ] = zero->r[ r ][ t ];
    }
   }
  else {
   const double su = std::min( bound_on.empty() ? mx
                                                : double( bound_on[ t ] ) ,
                               mx );
   const double csu = bound_on.empty() ? mx : double( bound_on[ t ] );
   const double sd = ( ( t + 1 < T ) && ( ! bound_down.empty() ) )
                     ? double( bound_down[ t + 1 ] ) : TUEDPINF;
   // the terms of the row t (not at the first instant of a run), and the
   // term in p_t of the row t + 1 (not at the last)
   const double bin = ut - dt , gin = ut + dt ,
                kin = - ( ut * delta_ramp_up[ t ] +
                          dt * delta_ramp_down[ t ] );
   const double bout = dn - un;
   // inside , start , stop , both: { hi , cap , first , last }
   const double hi[ 4 ] = { mx , su , std::min( mx , sd ) ,
                            std::min( su , sd ) };
   const double cap[ 4 ] = { mx , csu , std::min( mx , sd ) ,
                             std::min( csu , sd ) };
   for( int r = 0 ; r < 4 ; ++r ) {
    const bool first = ( r == 1 ) || ( r == 3 );
    const bool last = ( r == 2 ) || ( r == 3 );
    out.q[ r ][ t ] = one( t , lo , hi[ r ] , cap[ r ] , lo ,
                           ( first ? 0.0 : bin ) + ( last ? 0.0 : bout ) ,
                           first ? 0.0 : gin , first ? 0.0 : kin ,
                           out.p[ r ][ t ] , out.r[ r ][ t ] );
    }
   }
  if( t == 0 ) {
   // the run of a unit on before the horizon: its output at 0 is within
   // the ramps from InitialPower, which bound the band as a floor and a
   // cap [see initial_reserve_discount()]
   const double li = std::max( lo , initial_power - delta_ramp_down[ 0 ] );
   const double ci = std::min( mx , initial_power + delta_ramp_up[ 0 ] );
   const double sd = ( ( T > 1 ) && ( ! bound_down.empty() ) )
                     ? double( bound_down[ 1 ] ) : TUEDPINF;
   const double cs = std::min( ci , sd );
   out.qi = one( 0 , li , ci , ci , li , dn - un , 0 , 0 , out.pi ,
                 out.ri );
   out.qis = one( 0 , li , cs , cs , li , 0 , 0 , 0 , out.pis , out.ris );
   }
  const double q = out.q[ 0 ][ t ];
  const bool fin = q < TUEDPINF;
  out.P[ t + 1 ] = out.P[ t ] + ( fin ? q : 0 );
  out.Pinf[ t + 1 ] = out.Pinf[ t ] + ( fin ? 0 : 1 );
  }
 out.eta = 16 * std::numeric_limits< double >::epsilon() *
           ( 1 + sigma + mag );

 }  // end( ThermalUnitDPSolverBase::lag_minima )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::lag_run( const LagMin & m , Index h ,
                                         Index k , bool init , bool stop )
{
 // as drift_run(): the first instant by its role, those inside by the
 // prefix sums, the last by its role if the run shuts down at k
 if( k <= h )
  return( 0 );
 const Index last = k - 1;
 const bool alone = ( last == h ) && stop;
 const double first = init ? ( alone ? m.qis : m.qi )
                           : m.q[ alone ? 3 : 1 ][ h ];
 if( ! ( first < TUEDPINF ) )
  return( TUEDPINF );
 double v = first;
 if( last > h ) {
  const Index l = h + 1;
  const Index r = stop ? last : last + 1;
  if( r > l ) {
   if( m.Pinf[ r ] > m.Pinf[ l ] )
    return( TUEDPINF );
   v += m.P[ r ] - m.P[ l ];
   }
  if( stop ) {
   const double e = m.q[ 2 ][ last ];
   if( ! ( e < TUEDPINF ) )
    return( TUEDPINF );
   v += e;
   }
  }
 return( v );

 }  // end( ThermalUnitDPSolverBase::lag_run )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::min_lin( const PQFun & F , double lin )
{
 double v = TUEDPINF;
 for( const auto & pc : F ) {
  const PieceQuad c = { pc.alfa , pc.beta + lin , pc.gamma , pc.left ,
                        pc.right };
  v = std::min( v , eval_piece( c , argmin_piece( c ) ) );
  }
 return( v );

 }  // end( ThermalUnitDPSolverBase::min_lin )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::lag_adagrad( LagMu & mu , int steps ,
                                           bool moves , double sigma ,
                                           const LagOracle & oracle ,
                                           LagMin & best_min ) const
{
 const Index T = time_horizon;
 const auto nonzero = []( const LagMu & m ) {
  for( std::size_t t = 0 ; t < m.u.size() ; ++t )
   if( ( m.u[ t ] != 0 ) || ( m.d[ t ] != 0 ) )
    return( true );
  return( false );
  };

 // the minima at 0, which those at mu copy where the rows are not touched
 LagMin zero;
 {
  const LagMu z0{ std::vector< double >( T + 1 , 0 ) ,
                  std::vector< double >( T + 1 , 0 ) };
  lag_minima( z0 , moves , sigma , zero );
  }

 // the supergradient is the vector of the rows at the minimisers by
 // instant along the on-runs of the oracle; the best multipliers are kept
 constexpr double step = 1;
 LagMu cur_mu = mu , best_mu = mu;
 double best = - TUEDPINF;
 std::vector< double > G( 2 * ( T + 1 ) , 1e-12 ) , gu , gd;
 std::vector< LagRun > runs;
 LagMin cur;
 for( int it = 0 ; ; ++it ) {
  if( nonzero( cur_mu ) )
   lag_minima( cur_mu , moves , sigma , cur , &zero );
  else
   cur = zero;
  runs.clear();
  const double val = oracle( cur , runs );
  if( val > best ) {
   best = val;
   best_mu = cur_mu;
   best_min = cur;
   }
  if( ( it >= steps ) || ( ! ( val < TUEDPINF ) ) )
   break;

  gu.assign( T + 1 , 0 );
  gd.assign( T + 1 , 0 );
  for( const auto & rn : runs ) {
   const Index h = rn.h , k = rn.k;
   if( k <= h )
    continue;
   const Index last = k - 1;
   const bool alone = ( last == h ) && rn.stop;
   double pp = 0;
   for( Index t = h ; t <= last ; ++t ) {
    double p , r;
    if( t == h ) {
     if( rn.init ) {
      p = alone ? cur.pis : cur.pi;
      r = alone ? cur.ris : cur.ri;
      }
     else {
      p = cur.p[ alone ? 3 : 1 ][ t ];
      r = cur.r[ alone ? 3 : 1 ][ t ];
      }
     }
    else {
     const int role = ( ( t == last ) && rn.stop ) ? 2 : 0;
     p = cur.p[ role ][ t ];
     r = cur.r[ role ][ t ];
     gu[ t ] += r + p - pp - delta_ramp_up[ t ];
     gd[ t ] += r - p + pp - delta_ramp_down[ t ];
     }
    pp = p;
    }
   }
  double nrm = 0;
  for( Index t = 1 ; t < T ; ++t )
   nrm += gu[ t ] * gu[ t ] + gd[ t ] * gd[ t ];
  if( nrm <= 1e-18 )
   break;
  for( Index t = 1 ; t < T ; ++t ) {
   G[ t ] += gu[ t ] * gu[ t ];
   G[ T + 1 + t ] += gd[ t ] * gd[ t ];
   cur_mu.u[ t ] = std::max( 0.0 , cur_mu.u[ t ] + step * gu[ t ] /
                                                    std::sqrt( G[ t ] ) );
   cur_mu.d[ t ] = std::max( 0.0 , cur_mu.d[ t ] + step * gd[ t ] /
                                     std::sqrt( G[ T + 1 + t ] ) );
   }
  }
 mu = std::move( best_mu );

 }  // end( ThermalUnitDPSolverBase::lag_adagrad )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::lag_ctg( const LagMin & m , LagCtg & out ,
                                       std::vector< LagRun > * runs ) const
{
 const Index T = time_horizon;
 const Index mut = std::max( min_up_time , Index( 1 ) );
 const Index mdt = std::max( min_down_time , Index( 1 ) );
 const Index Lr = std::max( Index( su_layer_cost.size() ) , Index( 1 ) );
 constexpr double INF = TUEDPINF;
 out.eta = m.eta;
 out.root = 0;
 out.A.assign( T , INF );
 out.S.assign( T , INF );
 out.ps.assign( T + 1 , 0 );
 out.pinf.assign( T + 1 , 0 );
 if( runs )
  runs->clear();
 if( T == 0 )
  return;

 const auto fixed_on = [ & ]( Index s ) {
  return( f_has_fixings && ( nxt_on[ s ] == s ) );
  };
 const auto fixed_off = [ & ]( Index s ) {
  return( f_has_fixings && ( nxt_off[ s ] == s ) );
  };
 // no instant of [ a , b ] is fixed on
 const auto free_off = [ & ]( Index a , Index b ) {
  return( ( ! f_has_fixings ) || ( a > b ) || ( nxt_on[ a ] > b ) );
  };
 // the cost of being on at s in the role r (inside, start, stop, both)
 const auto qr = [ & ]( int r , Index s ) {
  if( fixed_off( s ) || ( ! ( m.q[ r ][ s ] < INF ) ) )
   return( INF );
  return( m.q[ r ][ s ] + const_term[ s ] + reactive_delta[ s ] );
  };
 const auto sum2 = []( double a , double b ) {
  return( ( a < INF ) && ( b < INF ) ? a + b : INF );
  };
 for( Index s = 0 ; s < T ; ++s ) {
  const double q = qr( 0 , s );
  const bool fin = q < INF;
  out.ps[ s + 1 ] = out.ps[ s ] + ( fin ? q : 0 );
  out.pinf[ s + 1 ] = out.pinf[ s ] + ( fin ? 0 : 1 );
  }
 // the instants a , ... , b inside a run, 0 if a > b
 const auto inside = [ & ]( Index a , Index b ) {
  if( a > b )
   return( 0.0 );
  if( out.pinf[ b + 1 ] > out.pinf[ a ] )
   return( INF );
  return( out.ps[ b + 1 ] - out.ps[ a ] );
  };

 // O[ k Lr + l ]: off at k in the layer l, i.e., off since tau^- + l
 // instants, ready to start up at k + 1, paying the tier of the layer;
 // the choices for the schedule of the root: whether A[ s ] ends the run
 // at s, O starts up at k + 1, and a run of one instant ends at once
 std::vector< double > O( T * Lr , 0.0 );
 std::vector< char > a_stop( T , 0 ) , o_start( T * Lr , 0 ) , s_one( T , 0 );
 auto & A = out.A;
 auto & S = out.S;
 // a run that starts up at j: its instants and those after it, the
 // start-up cost and the tier left out
 const auto start = [ & ]( Index j , char * one ) {
  if( one )
   *one = 0;
  if( j == T - 1 )
   return( qr( 1 , j ) );
  if( mut == 1 ) {
   const double st = sum2( qr( 3 , j ) , S[ j ] );
   const double go = sum2( qr( 1 , j ) , A[ j + 1 ] );
   if( st < go ) {
    if( one )
     *one = 1;
    return( st );
    }
   return( go );
   }
  const Index e = std::min( j + mut - 1 , T - 1 );
  return( sum2( sum2( qr( 1 , j ) , inside( j + 1 , e - 1 ) ) , A[ e ] ) );
  };
 for( Index k = T ; k-- > 0 ; ) {
  // shut down at k + 1, off at k + 1 , ... , k + mdt
  if( ( k + 1 < T ) && free_off( k + 1 , std::min( k + mdt , T - 1 ) ) )
   S[ k ] = ( shutdown_costs.empty() ? 0.0 : shutdown_costs[ k + 1 ] ) +
            ( k + mdt <= T - 1 ? O[ ( k + mdt ) * Lr ] : 0.0 );
  // on at k, not the first instant of the run: stay on, or end at k
  if( k == T - 1 )
   A[ k ] = qr( 0 , k );
  else {
   const double go = sum2( qr( 0 , k ) , A[ k + 1 ] );
   const double st = sum2( qr( 2 , k ) , S[ k ] );
   A[ k ] = std::min( go , st );
   a_stop[ k ] = st < go;
   }
  // off at k: stay off at k + 1, or start up at k + 1
  if( k + 1 < T ) {
   const double su = sum2( start( k + 1 , &s_one[ k + 1 ] ) ,
                           startup_costs.empty() ? 0.0
                                                 : startup_costs[ k + 1 ] );
   for( Index l = 0 ; l < Lr ; ++l ) {
    const double stay = fixed_on( k + 1 ) ? INF
                        : O[ ( k + 1 ) * Lr + std::min( l + 1 , Lr - 1 ) ];
    const double go = sum2( su , su_layer_cost.empty() ? 0.0
                                                       : su_layer_cost[ l ] );
    O[ k * Lr + l ] = std::min( stay , go );
    o_start[ k * Lr + l ] = go < stay;
    }
   }
  }
 // the start-up at 0 is not read by the loop above
 char one0 = 0;
 const double start0 = start( 0 , &one0 );

 // off at k0 with an off run of len instants by then
 const auto off_from = [ & ]( Index k0 , Index len , Index & k1 ,
                              Index & l1 ) {
  if( len >= mdt ) {
   k1 = k0;
   l1 = std::min( len - mdt , Lr - 1 );
   return( O[ k1 * Lr + l1 ] );
   }
  k1 = k0 + mdt - len;
  l1 = 0;
  if( ! free_off( k0 + 1 , std::min( k1 , T - 1 ) ) )
   return( INF );
  return( k1 <= T - 1 ? O[ k1 * Lr ] : 0.0 );
  };

 // the root, from the initial state [see ThermalUnitExtDPSolver::run_DP()]:
 // a unit on before the horizon stays on at 0 until its run reaches the
 // minimum up time, or shuts down at 0; one off may start up at 0 if it has
 // been off for at least the minimum down time, or stay off
 enum { eNone , eOnInit , eOffAt0 , eStart0 , eOff0 } kind = eNone;
 double root = INF;
 Index mi = 0;        // the instant from which the initial run may end
 bool init_stop = false;
 Index ok1 = 0 , ol1 = 0;
 if( init_up_down_time > 0 ) {
  const Index tau0 = Index( init_up_down_time + 1 );
  if( ! fixed_off( 0 ) ) {
   double v = INF;
   const double fc0 = const_term[ 0 ] + reactive_delta[ 0 ];
   const double qi = m.qi < INF ? m.qi + fc0 : INF;
   const double qis = m.qis < INF ? m.qis + fc0 : INF;
   mi = tau0 >= mut ? 0 : std::min( mut - tau0 , T - 1 );
   if( T == 1 )
    v = qi;
   else
    if( mi == 0 ) {
     const double go = sum2( qi , A[ 1 ] );
     const double st = sum2( qis , S[ 0 ] );
     v = std::min( go , st );
     init_stop = st < go;
     }
    else
     v = sum2( sum2( qi , inside( 1 , mi - 1 ) ) , A[ mi ] );
   if( v < root ) {
    root = v;
    kind = eOnInit;
    }
   }
  const bool su_prog = has_ramp_up &&
                       ( initial_power < min_power[ 0 ] - 1e-9 );
  const bool sd_prog = ( ! bound_down.empty() ) &&
                       ( initial_power > bound_down[ 0 ] + 1e-9 );
  if( ( Index( init_up_down_time ) >= min_up_time ) && ( ! su_prog ) &&
      ( ! sd_prog ) && ( ! fixed_on( 0 ) ) ) {
   Index k1 , l1;
   const double v = sum2( shutdown_costs.empty() ? 0.0 : shutdown_costs[ 0 ] ,
                          off_from( 0 , 1 , k1 , l1 ) );
   if( v < root ) {
    root = v;
    kind = eOffAt0;
    ok1 = k1;
    ol1 = l1;
    }
   }
  }
 else {
  const Index d = Index( - init_up_down_time );
  if( ( d >= mdt ) && ( ! fixed_off( 0 ) ) ) {
   const double v = sum2( sum2( start0 , startup_costs.empty()
                                         ? 0.0 : startup_costs[ 0 ] ) ,
                          su_tier( d ) );
   if( v < root ) {
    root = v;
    kind = eStart0;
    }
   }
  if( ! fixed_on( 0 ) ) {
   Index k1 , l1;
   const double v = off_from( 0 , d + 1 , k1 , l1 );
   if( v < root ) {
    root = v;
    kind = eOff0;
    ok1 = k1;
    ol1 = l1;
    }
   }
  }
 out.root = root;
 if( ( ! runs ) || ( ! ( root < INF ) ) )
  return;

 // the schedule of the root, forward by the choices: a run on from s, not
 // its first instant, ends where A ends it; then off, ready at s + mdt;
 // off and ready at k, it starts up where O does
 auto & rv = *runs;
 Index k = 0 , l = 0;
 bool off = false;    // off and ready at k in the layer l
 bool done = false;
 const auto run_on = [ & ]( Index h , Index s , bool init ) {
  while( ( s < T - 1 ) && ( ! a_stop[ s ] ) )
   ++s;
  if( s == T - 1 ) {
   rv.push_back( { h , T , init , false } );
   done = true;
   return;
   }
  rv.push_back( { h , s + 1 , init , true } );
  if( s + mdt > T - 1 ) {
   done = true;
   return;
   }
  k = s + mdt;
  l = 0;
  off = true;
  };
 const auto run_start = [ & ]( Index j , char one ) {
  if( j == T - 1 ) {
   rv.push_back( { j , T , false , false } );
   done = true;
   return;
   }
  if( mut == 1 ) {
   if( one ) {
    rv.push_back( { j , j + 1 , false , true } );
    if( j + mdt > T - 1 ) {
     done = true;
     return;
     }
    k = j + mdt;
    l = 0;
    off = true;
    return;
    }
   run_on( j , j + 1 , false );
   return;
   }
  run_on( j , std::min( j + mut - 1 , T - 1 ) , false );
  };
 switch( kind ) {
  case( eOnInit ):
   if( T == 1 ) {
    rv.push_back( { 0 , 1 , true , false } );
    done = true;
    }
   else
    if( ( mi == 0 ) && init_stop ) {
     rv.push_back( { 0 , 1 , true , true } );
     if( mdt > T - 1 )
      done = true;
     else {
      k = mdt;
      l = 0;
      off = true;
      }
     }
    else
     run_on( 0 , mi == 0 ? 1 : mi , true );
   break;
  case( eStart0 ):
   run_start( 0 , one0 );
   break;
  case( eOffAt0 ):
  case( eOff0 ):
   if( ok1 > T - 1 )
    done = true;
   else {
    k = ok1;
    l = ol1;
    off = true;
    }
   break;
  default:
   done = true;
  }
 while( ( ! done ) && off ) {
  off = false;
  while( ( k < T - 1 ) && ( ! o_start[ k * Lr + l ] ) ) {
   ++k;
   l = std::min( l + 1 , Lr - 1 );
   }
  if( k >= T - 1 )
   break;
  run_start( k + 1 , s_one[ k + 1 ] );
  }

 }  // end( ThermalUnitDPSolverBase::lag_ctg )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::lag_continue( const LagCtg & c , Index t ,
                                              Index tau ) const
{
 const Index T = time_horizon;
 if( t + 1 >= T )
  return( TUEDPINF );
 const Index mut = std::max( min_up_time , Index( 1 ) );
 // the run stays on at t + 1 , ... , e - 1, where it reaches the minimum up
 // time, and may end from e on
 const Index e = tau >= mut ? t + 1 : std::min( t + mut - tau , T - 1 );
 if( c.pinf[ e ] > c.pinf[ t + 1 ] )
  return( TUEDPINF );
 const double a = c.A[ e ];
 if( ! ( a < TUEDPINF ) )
  return( TUEDPINF );
 return( c.ps[ e ] - c.ps[ t + 1 ] + a );

 }  // end( ThermalUnitDPSolverBase::lag_continue )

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
 // the dynamic groups too: the arcs of the restricted DP formulation are
 // dynamic Variable [see ThermalUnitBlock::DPRestr]
 std::string name;
 f_Block->for_each_variable_group( [ & ]( const auto & g ) {
  if( ( ! name.empty() ) || reads_group( g.get_name() ) )
   return;
  bool fixed = false;
  g.for_each( [ & fixed ]( Variable & v ) {
   if( v.is_fixed() )
    fixed = true;
   } );
  if( fixed )
   name = g.get_name();
  } );

 return( name );

 }  // end( ThermalUnitDPSolverBase::fixed_extended_variable )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_alloc( Index t , double p ,
                                              double & pr , double & sr ,
                                              double cap , double floor ,
                                              double shift ) const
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
                             pr , sr , shift ) );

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

double ThermalUnitDPSolverBase::greedy_reserves( double cap_p ,
                                                double cap_s , double cp ,
                                                double cs , double H ,
                                                double & pr , double & sr )
{
 pr = sr = 0;
 if( H <= 0 )
  return( 0 );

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

 }  // end( ThermalUnitDPSolverBase::greedy_reserves )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_alloc_band( Index t , double p ,
                                                   double H , double & pr ,
                                                   double & sr ,
                                                   double shift ) const
{
 const double cap_p = primary_rho.empty()   ? 0 : primary_rho[ t ]   * p;
 const double cap_s = secondary_rho.empty() ? 0 : secondary_rho[ t ] * p;
 const double cp = ( primary_reserve_cost.empty() ? 0
                     : primary_reserve_cost[ t ] ) + shift;
 const double cs = ( secondary_reserve_cost.empty()
                     ? 0 : secondary_reserve_cost[ t ] ) + shift;
 return( greedy_reserves( cap_p , cap_s , cp , cs , H , pr , sr ) );

 }  // end( ThermalUnitDPSolverBase::reserve_alloc_band )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolverBase::PQFun
ThermalUnitDPSolverBase::build_reserve_discount( Index t , double cap ,
                                                 double floor ,
                                                 double shift ) const
{
 PQFun G;
 const double cp = ( primary_reserve_cost.empty() ? 0
                     : primary_reserve_cost[ t ] ) + shift;
 const double cs = ( secondary_reserve_cost.empty()
                     ? 0 : secondary_reserve_cost[ t ] ) + shift;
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
  const double ga = reserve_alloc( t , a , pr , sr , cap , lo , shift );
  const double gb = reserve_alloc( t , b , pr , sr , cap , lo , shift );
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
 // downstream operation proportionally slower.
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
 // two consecutive pieces that the sum makes the same quadratic, to the
 // last bit, are one piece
 std::size_t k = 0;
 for( std::size_t i = 0 ; i < F.size() ; ++i ) {
  PieceQuad pc = F[ i ];
  pc.alfa  += alfa;
  pc.beta  += beta;
  pc.gamma += gamma;
  if( ( i > 0 ) && ( F[ k - 1 ].alfa == pc.alfa ) &&
      ( F[ k - 1 ].beta == pc.beta ) && ( F[ k - 1 ].gamma == pc.gamma ) )
   F[ k - 1 ].right = pc.right;
  else
   F[ k++ ] = pc;
  }
 F.resize( k );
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
   // analytical minimum of a p^2 + b p + c on [seg_l, seg_r]; the vertex
   // whenever a > 0, however small, so that no tolerance on the curvature
   // enters the test (with a tiny a the vertex is far and clamped to an end)
   double min_D;
   if( a > 0 ) {
    // strictly convex: vertex at -b / (2a), clamped to the segment
    double p_opt = - b / ( 2.0 * a );
    if( p_opt < seg_l ) p_opt = seg_l;
    if( p_opt > seg_r ) p_opt = seg_r;
    min_D = a * p_opt * p_opt + b * p_opt + c;
    }
   else {
    // concave (a < 0) or linear/constant (a == 0): the minimum is at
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

double ThermalUnitDPSolverBase::max_excess( const PQFun & F1 ,
                                            const PQFun & F2 )
{
 double e = - TUEDPINF;
 std::size_t j = 0;
 for( const auto & f : F1 ) {
  // the pieces of F2 that meet [ f.left , f.right ], whose union must
  // cover it
  while( ( j > 0 ) && ( F2[ j - 1 ].right >= f.left ) )
   --j;
  double p = f.left;
  for( std::size_t k = j ; ( k < F2.size() ) && ( F2[ k ].left <= f.right ) ;
       ++k ) {
   const auto & q = F2[ k ];
   if( q.right < p )
    continue;
   if( q.left > p + 1e-12 )
    return( TUEDPINF );
   const double l = std::max( p , q.left );
   const double r = std::min( f.right , q.right );
   // the largest of q - f on [ l , r ]: at an end, or at the vertex if it
   // is concave there
   const double a = q.alfa - f.alfa , b = q.beta - f.beta ,
                c = q.gamma - f.gamma;
   const auto D = [ & ]( double x ) { return( ( a * x + b ) * x + c ); };
   e = std::max( { e , D( l ) , D( r ) } );
   if( a < 0 ) {
    const double v = - b / ( 2 * a );
    if( ( v > l ) && ( v < r ) )
     e = std::max( e , D( v ) );
    }
   p = r;
   j = k;
   }
  if( p < f.right - 1e-12 )
   return( TUEDPINF );
  }
 return( e );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::sliding_min(
 Scratch & scr , const PQFun & F , double ramp_up , double ramp_down ,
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
  if( ramp_down < 0 )
   sliding_min( scr , F , ramp_up - d , 0.0 , lo - d , hi - d , out );
  else
   sliding_min( scr , F , 0.0 , ramp_down + d , lo - d , hi - d , out );
  for( auto & pc : out ) {  // H( p_t - d ) as a function of p_t, in place
   const double b = pc.beta;
   pc.beta = b - 2 * pc.alfa * d;
   pc.gamma = pc.alfa * d * d - b * d + pc.gamma;
   pc.left += d;
   pc.right += d;
   }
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

 // build the output in an intermediate buffer, clamped at the end (the
 // buffer of scr, whose capacity is kept)
 PQFun & raw = scr.raw;
 raw.clear();
 raw.reserve( F.size() * 2 + 1 );

 // (1) left-shifted pieces: the portions of F with q <= p_star, cut at
 // p_star exactly, so that no piece of F that ends within the rounding of
 // p_star, a sliver that the shifts of the previous instants may leave,
 // overlaps the flat piece (2): the pieces of the output must not overlap,
 // as the operations that walk them in order [see not_larger()] assume.
 // The substitution q = p_t + ramp_down implies that the interval
 // [pc.left, pc.right] of the original variable q maps to
 // [pc.left - ramp_down, pc.right - ramp_down] of the new variable p_t,
 // and the coefficients transform as
 //   F(q) = alfa q^2 + beta q + gamma
 //        = alfa (p_t + rd)^2 + beta (p_t + rd) + gamma
 //        = alfa p_t^2 + (2 alfa rd + beta) p_t
 //          + (alfa rd^2 + beta rd + gamma)
 for( const auto & pc : F ) {
  const double a = pc.left , b = std::min( pc.right , p_star );
  if( b > a ) {
   double na = pc.alfa;
   double nb = 2 * pc.alfa * ramp_down + pc.beta;
   double nc = pc.alfa * ramp_down * ramp_down +
               pc.beta * ramp_down + pc.gamma;
   raw.push_back( { na , nb , nc , a - ramp_down , b - ramp_down } );
   }
  }

 // (2) flat middle piece at value f_star covers
 // [p_star - ramp_down, p_star + ramp_up]. Skipped if both ramps are zero
 // (no-op sliding window): the left/right branches already include p_star
 // itself and no middle region remains.
 if( ramp_up > tol || ramp_down > tol )
  raw.push_back( { 0 , 0 , f_star , p_star - ramp_down , p_star + ramp_up } );

 // (3) right-shifted pieces: the portions of F with q >= p_star, cut at
 // p_star exactly as in (1). Symmetric to (1), with substitution
 // q = p_t - ramp_up:
 //   F(q) = alfa (p_t - ru)^2 + beta (p_t - ru) + gamma
 //        = alfa p_t^2 + (-2 alfa ru + beta) p_t
 //          + (alfa ru^2 - beta ru + gamma)
 for( const auto & pc : F ) {
  const double a = std::max( pc.left , p_star ) , b = pc.right;
  if( b > a ) {
   double na = pc.alfa;
   double nb = - 2 * pc.alfa * ramp_up + pc.beta;
   double nc = pc.alfa * ramp_up * ramp_up -
               pc.beta * ramp_up + pc.gamma;
   raw.push_back( { na , nb , nc , a + ramp_up , b + ramp_up } );
   }
  }

 // the three parts are concatenated by increasing left endpoint, as a
 // PQFun has to be; sorted only if the rounding says otherwise
 const auto by_left = []( const PieceQuad & a , const PieceQuad & b ) {
  return( a.left < b.left );
  };
 if( ! std::is_sorted( raw.begin() , raw.end() , by_left ) )
  std::sort( raw.begin() , raw.end() , by_left );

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

double ThermalUnitDPSolverBase::min_sum( const PQFun & F , const PQFun & G ,
                                         double lev , double & a ,
                                         double & b )
{
 a = TUEDPINF;
 b = - TUEDPINF;
 if( F.empty() || G.empty() )
  return( TUEDPINF );
 double best = TUEDPINF;
 // the first piece of G that reaches the domain of F
 std::size_t j = std::lower_bound( G.begin() , G.end() , F.front().left ,
                                   []( const PieceQuad & pc , double x ) {
                                    return( pc.right < x - 1e-12 );
                                    } ) - G.begin();
 std::size_t i = 0;
 while( ( i < F.size() ) && ( j < G.size() ) ) {
  const double l = std::max( F[ i ].left , G[ j ].left );
  const double r = std::min( F[ i ].right , G[ j ].right );
  if( l <= r + 1e-12 ) {
   const PieceQuad q{ F[ i ].alfa + G[ j ].alfa , F[ i ].beta + G[ j ].beta ,
                      F[ i ].gamma + G[ j ].gamma , l , std::max( l , r ) };
   const double x = argmin_piece( q );
   const double v = eval_piece( q , x );
   if( v < best )
    best = v;
   if( v <= lev ) {
    // the part of [ l , r ] where q <= lev: an interval around x, whose
    // ends are the roots of q - lev, widened by the rounding
    double sl = q.left , sr = q.right;
    const double c = q.gamma - lev;
    if( q.alfa > 1e-300 ) {
     const double d = q.beta * q.beta - 4 * q.alfa * c;
     if( d > 0 ) {
      const double e = std::sqrt( d );
      // the two roots, each by the formula without cancellation
      const double u = - 0.5 * ( q.beta + ( q.beta >= 0 ? e : - e ) );
      double r1 = u / q.alfa , r2 = ( u != 0 ) ? c / u : r1;
      if( r1 > r2 )
       std::swap( r1 , r2 );
      const double w = 1e-9 * ( 1 + std::abs( r1 ) + std::abs( r2 ) );
      sl = std::max( sl , std::min( x , r1 - w ) );
      sr = std::min( sr , std::max( x , r2 + w ) );
      }
     }
    else
     if( q.beta != 0 ) {
      const double r1 = - c / q.beta;
      const double w = 1e-9 * ( 1 + std::abs( r1 ) );
      if( q.beta > 0 )
       sr = std::min( sr , std::max( x , r1 + w ) );
      else
       sl = std::max( sl , std::min( x , r1 - w ) );
      }
    a = std::min( a , sl );
    b = std::max( b , sr );
    }
   }
  if( F[ i ].right < G[ j ].right )
   ++i;
  else
   ++j;
  }
 return( best );
 }

/*--------------------------------------------------------------------------*/

// The lower convex envelope of a convex PQFun H and of the point ( x0 , y0 ),
// in place: the lines through the point that touch the graph of H, which
// are those of least slope on the right of x0 and of largest slope on its
// left, and H beyond the points they touch. On a piece q of H, with
// u = x - x0, ( q( x ) - y0 ) / u = alfa u + beta' + c' / u, whose extrema
// are at the ends of the piece or at u = +- sqrt( c' / alfa ).

void ThermalUnitDPSolverBase::hull_with_point( PQFun & H , double x0 ,
                                               double y0 )
{
 if( H.empty() ) {
  H.assign( 1 , { 0 , 0 , y0 , x0 , x0 } );
  return;
  }
 const double l = H.front().left , r = H.back().right;
 if( ( x0 >= l - 1e-12 ) && ( x0 <= r + 1e-12 ) && ( eval( H , x0 ) <= y0 ) )
  return;                              // the point is above the graph
 // the extreme slope of the lines through the point and the graph on the
 // side sd ( +1 right , -1 left ) of x0, and the point it touches
 const auto touch = [ & ]( int sd , double & sl , double & xs ) {
  sl = sd > 0 ? TUEDPINF : - TUEDPINF;
  xs = x0;
  for( const auto & pc : H ) {
   const double pl = sd > 0 ? std::max( pc.left , x0 + 1e-9 ) : pc.left;
   const double pr = sd > 0 ? pc.right : std::min( pc.right , x0 - 1e-9 );
   if( pr < pl )
    continue;
   double x[ 3 ] = { pl , pr , pl };
   const double c = eval_piece( pc , x0 ) - y0;
   if( ( pc.alfa > 0 ) && ( c > 0 ) )
    x[ 2 ] = std::min( pr , std::max( pl , x0 + sd * std::sqrt( c /
                                                                pc.alfa ) ) );
   for( const double y : x ) {
    const double v = ( eval_piece( pc , y ) - y0 ) / ( y - x0 );
    if( sd > 0 ? ( v < sl ) : ( v > sl ) ) {
     sl = v;
     xs = y;
     }
    }
   }
  };
 PQFun out;
 double sl , xl = x0 , sr , xr = x0;
 if( x0 > l + 1e-9 ) {                  // the graph on the left of x0
  touch( -1 , sl , xl );
  for( const auto & pc : H )
   if( pc.left < xl - 1e-12 )
    out.push_back( { pc.alfa , pc.beta , pc.gamma , pc.left ,
                     std::min( pc.right , xl ) } );
  out.push_back( { 0 , sl , y0 - sl * x0 , xl , x0 } );
  }
 if( x0 < r - 1e-9 ) {                  // the graph on the right of x0
  touch( +1 , sr , xr );
  out.push_back( { 0 , sr , y0 - sr * x0 , x0 , xr } );
  for( const auto & pc : H )
   if( pc.right > xr + 1e-12 )
    out.push_back( { pc.alfa , pc.beta , pc.gamma ,
                     std::max( pc.left , xr ) , pc.right } );
  }
 if( out.empty() )                      // H is a point at x0
  out.assign( 1 , { 0 , 0 , y0 , x0 , x0 } );
 // drop the pieces of width 0 next to a wider one
 PQFun o2;
 for( const auto & pc : out )
  if( ( pc.right > pc.left + 1e-15 ) || ( out.size() == 1 ) )
   o2.push_back( pc );
 if( o2.empty() )
  o2.push_back( out.front() );
 H = std::move( o2 );
 }

/*--------------------------------------------------------------------------*/

// The chords of convex F over runs of its pieces, greedily from the left:
// the excess of the chord over F grows with the run, F being convex, so a
// run is extended until the excess on one of its pieces passes tol, which
// on a piece is the maximum of a concave quadratic. A chord of a convex
// function is not smaller than it, its slope is between the derivatives of
// F at its two ends, and so the pieces it replaces leave G convex.

std::size_t ThermalUnitDPSolverBase::chord_majorant( PQFun & F , double tol )
{
 const std::size_t k = F.size();
 if( ( k < 3 ) || ( ! ( tol > 0 ) ) )
  return( 0 );
 // the largest excess of the line s x + c over the piece pc
 const auto excess = [ & ]( const PieceQuad & pc , double s , double c ) {
  const auto d = [ & ]( double x ) {
   return( s * x + c - eval_piece( pc , x ) );
   };
  double m = std::max( d( pc.left ) , d( pc.right ) );
  if( pc.alfa > 0 ) {
   const double x = ( s - pc.beta ) / ( 2 * pc.alfa );
   if( ( x > pc.left ) && ( x < pc.right ) )
    m = std::max( m , d( x ) );
   }
  return( m );
  };
 std::size_t o = 0 , i = 0;
 while( i < k ) {
  const double x0 = F[ i ].left , y0 = eval_piece( F[ i ] , x0 );
  std::size_t end = i + 1;   // the pieces [ i , end ) of the run
  double bs = 0 , bc = 0;
  for( std::size_t j = i + 2 ; j <= k ; ++j ) {
   const double x1 = F[ j - 1 ].right;
   if( ! ( x1 > x0 + 1e-12 ) )
    break;
   const double s = ( eval_piece( F[ j - 1 ] , x1 ) - y0 ) / ( x1 - x0 );
   const double c = y0 - s * x0;
   bool ok = true;
   for( std::size_t m = i ; ok && ( m < j ) ; ++m )
    ok = ( excess( F[ m ] , s , c ) <= tol );
   if( ! ok )
    break;
   end = j;
   bs = s;
   bc = c;
   }
  if( end >= i + 2 ) {
   F[ o++ ] = { 0.0 , bs , bc , x0 , F[ end - 1 ].right };
   i = end;
   }
  else {
   if( o != i )
    F[ o ] = F[ i ];
   ++o;
   ++i;
   }
  }
 F.resize( o );
 return( k - o );

 }  // end( ThermalUnitDPSolverBase::chord_majorant )

/*--------------------------------------------------------------------------*/

// The convex piecewise linear minorant of a convex PQFun H, in place: the
// maximum of the tangents of H at WCTG_PIECES + 1 points evenly spaced on
// its domain, the slope at a breakpoint being that of the piece on its
// right (on its left at the right end), which is not larger than H since H
// is convex.

void ThermalUnitDPSolverBase::tangent_minorant( PQFun & H )
{
 const double l = H.front().left , r = H.back().right;
 if( r - l <= 1e-9 )
  return;
 const std::size_t K = WCTG_PIECES;
 // the tangents, as slope and intercept, by increasing point
 std::vector< std::pair< double , double > > tg;
 tg.reserve( K + 1 );
 std::size_t i = 0;
 for( std::size_t k = 0 ; k <= K ; ++k ) {
  const double x = ( k == K ) ? r : l + ( r - l ) * double( k ) / K;
  while( ( i + 1 < H.size() ) && ( ( H[ i ].right < x ) ||
                                   ( ( H[ i ].right <= x ) && ( k < K ) ) ) )
   ++i;
  const auto & pc = H[ i ];
  const double sl = 2 * pc.alfa * x + pc.beta;
  tg.emplace_back( sl , eval_piece( pc , x ) - sl * x );
  }
 // the upper envelope of the lines, whose slopes are nondecreasing: a line
 // is dropped if it is below the envelope of its neighbours
 std::vector< std::pair< double , double > > st;
 for( const auto & ln : tg ) {
  if( ( ! st.empty() ) && ( ln.first <= st.back().first ) ) {
   if( ln.second <= st.back().second )
    continue;
   st.pop_back();
   }
  while( st.size() >= 2 ) {
   const auto & a = st[ st.size() - 2 ];
   const auto & b = st.back();
   // b is useless if a and ln meet below it
   if( ( ln.second - a.second ) * ( b.first - a.first ) >=
       ( b.second - a.second ) * ( ln.first - a.first ) )
    st.pop_back();
   else
    break;
   }
  st.push_back( ln );
  }
 PQFun out;
 double x = l;
 for( std::size_t k = 0 ; k < st.size() ; ++k ) {
  double xr = r;
  if( k + 1 < st.size() )
   xr = std::min( r , std::max( x , ( st[ k ].second - st[ k + 1 ].second ) /
                                    ( st[ k + 1 ].first - st[ k ].first ) ) );
  if( ( xr > x + 1e-15 ) || ( ( k + 1 == st.size() ) && out.empty() ) )
   out.push_back( { 0 , st[ k ].first , st[ k ].second , x , xr } );
  x = xr;
  }
 if( ! out.empty() )
  H = std::move( out );
 }

/*--------------------------------------------------------------------------*/

// The cost-to-go of build_ramp_ctg() with the labels [see the comment in the
// header]: the recursion per instant and label, over the labels that the
// moves, the shut-downs, the idle instants and the restarts reach from the
// initial state, regardless of the power.

template< class CanOn , class CanOff , class Rew , class Cost , class Sum ,
          class Tent >
void ThermalUnitDPSolverBase::build_label_ctg( int intervals ,
                                               const CanOn & can_on ,
                                               const CanOff & can_off ,
                                               const Rew & rewarded ,
                                               const Cost & cost ,
                                               const Sum & sum ,
                                               const Tent & tent_step ,
                                               Index t0 , bool layers )
{
 const Index n = time_horizon;
 const Index NL = std::max( on_labels() , Index( 1 ) );
 const Index E = std::max( off_labels() , Index( 1 ) );

 // the labels reachable at each instant, forwards
 std::vector< char > onr( std::size_t( n ) * NL , 0 );
 std::vector< char > offr( std::size_t( n ) * E , 0 );
 std::vector< OnMove > mv;
 std::vector< std::pair< Index , std::pair< double , double > > > ls;
 const Index l0 = init_label();
 const Index e0 = shut_label( 0 , l0 );
 if( init_up_down_time > 0 ) {
  on_moves( 0 , l0 , mv );
  for( const auto & m : mv )
   onr[ m.lab ] = 1;
  if( e0 != NO_LABEL )
   offr[ e0 ] = 1;
  }
 else
  if( e0 != NO_LABEL ) {
   offr[ e0 ] = 1;
   start_labels( 0 , e0 , ls );
   for( const auto & x : ls )
    onr[ x.first ] = 1;
   }
 for( Index t = 0 ; t + 1 < n ; ++t ) {
  const std::size_t o = std::size_t( t ) * NL , on = o + NL;
  const std::size_t f = std::size_t( t ) * E , fn = f + E;
  for( Index l = 0 ; l < NL ; ++l )
   if( onr[ o + l ] ) {
    mv.clear();
    on_moves( t + 1 , l , mv );
    for( const auto & m : mv )
     onr[ on + m.lab ] = 1;
    const Index e = shut_label( t , l );
    if( e != NO_LABEL )
     offr[ fn + e ] = 1;
    }
  for( Index e = 0 ; e < E ; ++e )
   if( offr[ f + e ] ) {
    const Index e1 = idle_label( t , e , 1 );
    offr[ fn + e1 ] = 1;
    start_labels( t + 1 , e1 , ls );
    for( const auto & x : ls )
     onr[ on + x.first ] = 1;
    }
  }

 // W^on_t( l ) only for the labels reachable at each instant from t0 on,
 // in Won, widx[ t NL + l ] its position (NO_LABEL if l is not reachable
 // at t, W^on_t( l ) being then empty)
 std::vector< Index > widx( std::size_t( n ) * NL , NO_LABEL );
 Index nw = 0;
 for( std::size_t k = std::size_t( t0 ) * NL ; k < widx.size() ; ++k )
  if( onr[ k ] )
   widx[ k ] = nw++;
 std::vector< PQFun > Won( nw );
 PQFun none;
 const auto W = [ & ]( std::size_t k ) -> PQFun & {
  return( widx[ k ] == NO_LABEL ? none : Won[ widx[ k ] ] );
  };
 std::vector< double > Woff( std::size_t( n ) * E , TUEDPINF );
 // W^off_t( e , l ) of the off layers [see su_layer_cost], entry l * E + e,
 // at t and at s, Woff[ t E + e ] being that of the layer 0; without
 // layers, one paying the least tier
 const Index Lr = layers ? std::max( Index( su_layer_cost.size() ) ,
                                     Index( 1 ) ) : 1;
 std::vector< double > WoffL( std::size_t( Lr ) * E , TUEDPINF ) ,
                       WoffLs( std::size_t( Lr ) * E , TUEDPINF );
 double mag = 0;   // a bound on the absolute values of all the terms
 for( Index l = 0 ; l < NL ; ++l )
  if( onr[ std::size_t( n - 1 ) * NL + l ] && can_on( n - 1 ) )
   W( std::size_t( n - 1 ) * NL + l ).assign( 1 , { 0 , 0 , 0 ,
    min_power[ n - 1 ] , std::max( min_power[ n - 1 ] ,
                                   max_power[ n - 1 ] ) } );
 for( Index e = 0 ; e < E ; ++e )
  if( offr[ std::size_t( n - 1 ) * E + e ] && can_off( n - 1 ) ) {
   Woff[ std::size_t( n - 1 ) * E + e ] = 0;
   for( Index l = 0 ; l < Lr ; ++l )
    WoffLs[ std::size_t( l ) * E + e ] = 0;
   }

 PQFun V , A , Am , H , Hsu;
 // the cost of the instant of each constant of the moves [see on_moves()]
 std::vector< std::pair< double , PQFun > > Hm;
 // F restricted to [ lo , hi ], kept as a single point where the two meet
 // in one, which clamp_domain() would drop: a start-up whose cap is the
 // minimum power, or a move into an instant with P^mn_s = P^mx_s, is still
 // a step of the relaxation, and without it W would not be a lower bound
 const auto restrict_to = [ & ]( PQFun & F , double lo , double hi ) {
  if( F.empty() )
   return;
  const double l = std::max( F.front().left , lo );
  const double r = std::min( F.back().right , hi );
  if( r - l > 1e-12 ) {
   clamp_domain( F , lo , hi );
   return;
   }
  const double v = ( r < l - 1e-12 ) ? TUEDPINF :
   eval( F , std::min( std::max( l , F.front().left ) , F.back().right ) );
  if( v < TUEDPINF )
   F.assign( 1 , { 0 , 0 , v , l , l } );
  else
   F.clear();
  };
 std::vector< PQFun > As;
 std::vector< std::pair< double , double > > pts , hull;
 for( Index t = n - 1 ; t-- > t0 ; ) {
  const Index s = t + 1;
  // the start-up cost at s without the tier, which that of the layer adds
  const double su = startup_costs.empty() ? 0.0 : startup_costs[ s ];
  const double sd = shutdown_costs.empty() ? 0.0 : shutdown_costs[ s ];
  const std::size_t o = std::size_t( t ) * NL , os = o + NL;
  const std::size_t f = std::size_t( t ) * E , fs = f + E;

  // off at t with the label e entering t, in the layer l: stay off, in the
  // next layer, or start up at s in one of the labels and ranges of
  // start_labels(), paying the tier of l
  std::fill( WoffL.begin() , WoffL.end() , TUEDPINF );
  // the cost of the instant s, under the start-up cap and by the constant
  // of each move, the same for all the labels: made once per instant
  const double phs = std::min( double( max_power[ s ] ) ,
                               double( bound_on[ s ] ) );
  bool hsu_made = false;
  Hm.clear();
  if( can_off( t ) )
   for( Index e = 0 ; e < E ; ++e ) {
    if( ! offr[ f + e ] )
     continue;
    const Index e1 = idle_label( t , e , 1 );
    double v = TUEDPINF;
    if( can_on( s ) ) {
     start_labels( s , e1 , ls );
     for( const auto & [ lab , rng ] : ls ) {
      const PQFun & Ws = W( os + lab );
      const double lo = std::max( double( min_power[ s ] ) , rng.first );
      const double hi = std::min( phs , rng.second );
      if( Ws.empty() || ( hi < lo - 1e-12 ) )
       continue;
      // the band of the reserve under the start-up cap, the range of the
      // label only restricting the power
      if( ! hsu_made ) {
       Hsu = cost( s , phs , TUEDPINF , 0.0 , true );
       hsu_made = true;
       }
      H = Hsu;
      restrict_to( H , lo , std::max( lo , hi ) );
      if( H.empty() )
       continue;
      double a , b;
      const double c = min_sum( H , Ws , TUEDPINF , a , b );
      if( c < TUEDPINF ) {
       v = std::min( v , su + c );
       mag += std::abs( su ) + coef_mag( H ) + coef_mag( Ws );
       }
      }
     }
    for( Index l = 0 ; l < Lr ; ++l ) {
     double vl = can_off( s ) ? WoffLs[ std::size_t( std::min( l + 1 ,
                                                       Lr - 1 ) ) * E + e1 ]
                              : TUEDPINF;
     if( v < TUEDPINF ) {
      const double k = ( layers && ( ! su_layer_cost.empty() ) )
                      ? su_layer_cost[ l ] : least_su_tier();
      vl = std::min( vl , v + k );
      mag += std::abs( k );
      }
     WoffL[ std::size_t( l ) * E + e ] = vl;
     }
    Woff[ f + e ] = WoffL[ e ];
    }
  std::swap( WoffL , WoffLs );

  if( ! can_on( t ) )
   continue;
  const double lt = min_power[ t ];
  const double ht = std::max( lt , double( max_power[ t ] ) );
  for( Index l = 0 ; l < NL ; ++l ) {
   if( ! onr[ o + l ] )
    continue;
   // on at t: stay on at s by one of the moves out of l, each a sliding
   // minimum over its window (that of the ramps, which contains it, when
   // the tent of the reserve band is split in intervals)
   As.clear();
   if( can_on( s ) ) {
    mv.clear();
    on_moves( s , l , mv );
    for( const auto & m : mv ) {
     const PQFun & Ws = W( os + m.lab );
     if( Ws.empty() )
      continue;
     Am.clear();
     auto hit = std::find_if( Hm.begin() , Hm.end() , [ & ]( const auto & x ) {
      return( x.first == m.cost ); } );
     if( hit == Hm.end() ) {
      Hm.emplace_back( m.cost , cost( s , max_power[ s ] ,
                                      0.5 * ( delta_ramp_up[ s ] +
                                              delta_ramp_down[ s ] ) ,
                                      m.cost , true ) );
      hit = Hm.end() - 1;
      }
     const PQFun & H = hit->second;
     if( ( intervals > 0 ) && rewarded( s ) )
      tent_step( t , Ws , Am );
     else {
      sum( H , Ws , V );
      restrict_to( V , m.lo , m.hi );
      if( V.empty() )
       continue;
      sliding_min( f_scratch , V , m.win_down , m.win_up , lt , ht , Am );
      }
     mag += coef_mag( H ) + coef_mag( Ws ) + coef_mag( Am );
     if( ! Am.empty() )
      As.push_back( std::move( Am ) );
     Am = PQFun();
     }
    }
   // the lower convex envelope of the minimum over the moves: the minorant
   // of each by its tangents [see tangent_minorant()], whose vertices have a
   // lower convex hull that is not larger than any of them
   A.clear();
   if( As.size() == 1 )
    A = std::move( As[ 0 ] );
   else
    if( As.size() > 1 ) {
     pts.clear();
     for( auto & F : As ) {
      tangent_minorant( F );
      for( const auto & pc : F ) {
       pts.emplace_back( pc.left , eval_piece( pc , pc.left ) );
       pts.emplace_back( pc.right , eval_piece( pc , pc.right ) );
       }
      }
     std::sort( pts.begin() , pts.end() );
     hull.clear();
     for( const auto & pt : pts ) {
      // of two points at the same abscissa, up to the rounding (those of
      // different moves need not be equal to the last bit), the lower one
      if( ( ! hull.empty() ) && ( pt.first <= hull.back().first + 1e-12 ) ) {
       if( pt.second >= hull.back().second )
        continue;
       hull.pop_back();
       }
      while( hull.size() >= 2 ) {
       const auto & u = hull[ hull.size() - 2 ];
       const auto & w = hull.back();
       if( ( w.first - u.first ) * ( pt.second - u.second ) -
           ( w.second - u.second ) * ( pt.first - u.first ) <= 0 )
        hull.pop_back();
       else
        break;
       }
      hull.push_back( pt );
      }
     if( hull.size() == 1 )
      A.push_back( { 0 , 0 , hull[ 0 ].second , hull[ 0 ].first ,
                     hull[ 0 ].first } );
     for( std::size_t k = 0 ; k + 1 < hull.size() ; ++k ) {
      const double sl = ( hull[ k + 1 ].second - hull[ k ].second ) /
                        ( hull[ k + 1 ].first - hull[ k ].first );
      A.push_back( { 0 , sl , hull[ k ].second - sl * hull[ k ].first ,
                     hull[ k ].first , hull[ k + 1 ].first } );
      }
     }
   // or shut down at s into the off label of l, and stay off for the
   // minimum down time [see down_end()]
   const Index e = shut_label( t , l );
   const double psd = std::min( double( max_power[ t ] ) ,
                                double( bound_down[ s ] ) );
   const Index k = down_end( t , can_off );
   // its label at k, idle instant after idle instant, as the labels are
   // reached forwards
   Index ek = e;
   for( Index r = s ; ( ek != NO_LABEL ) && ( r < k ) && ( k < n ) ; ++r )
    ek = idle_label( r , ek , 1 );
   const std::size_t fk = std::size_t( k ) * E;
   if( ( k < n ) && ( ek != NO_LABEL ) && ( Woff[ fk + ek ] < TUEDPINF ) &&
       ( psd >= lt - 1e-12 ) ) {
    const double v = sd + Woff[ fk + ek ];
    mag += std::abs( v );
    hull_with_point( A , lt , v );
    if( psd > lt )
     hull_with_point( A , psd , v );
    }
   if( A.size() > WCTG_PIECES )
    tangent_minorant( A );
   W( o + l ) = std::move( A );
   A = PQFun();
   }
  }

 // each value is the result of at most 2 n steps of the recursion, each of
 // which rounds by at most a few machine epsilons times the terms of the
 // functions it combines, counted in mag [see coef_mag()]
 f_lwctg_eps = 8.0 * ( n + 1 ) * std::numeric_limits< double >::epsilon() *
               mag;
 f_lwctg = std::move( Won );
 f_lwidx = std::move( widx );
 f_lwnl = NL;
 f_lwctg_off = std::move( Woff );
 }

/*--------------------------------------------------------------------------*/

// The recursion of the comment in the header, backwards; Won[ t ] empty is
// W^on_t = + INF, as is Woff[ t ] = TUEDPINF.

void ThermalUnitDPSolverBase::build_ramp_ctg( int intervals , bool labels ,
                                              Index t0 , bool layers ,
                                              const LagMu * mu )
{
 const Index n = time_horizon;
 if( labels ) {
  f_lwctg.clear();
  f_lwidx.clear();
  f_lwctg_off.clear();
  f_lwctg_eps = 0;
  mu = nullptr;
  }
 else
  if( mu ) {
   f_wmu.clear();
   f_wmu_off.clear();
   f_wmu_eps = 0;
   }
  else {
   f_wctg.clear();
   f_wctg_off.clear();
   f_wctg_eps = 0;
   }
 if( n == 0 )
  return;

 // the terms of the rows of mu at the instant s of a step from on to on
 // [see LagMu], set only there: the shift of the linear term, of the
 // reserve costs, and the constant
 double lb_s = 0 , lg_s = 0 , lk_s = 0;

 const auto can_on = [ & ]( Index s ) {
  return( ( ! ( f_has_fixings && ( nxt_off[ s ] == s ) ) ) &&
          ( min_power[ s ] <= max_power[ s ] + 1e-12 ) );
  };
 const auto can_off = [ & ]( Index s ) {
  return( ! ( f_has_fixings && ( nxt_on[ s ] == s ) ) );
  };
 const auto rewarded = [ & ]( Index s ) {
  return( ( ( ! primary_reserve_cost.empty() ) &&
            ( primary_reserve_cost[ s ] + lg_s < 0 ) ) ||
          ( ( ! secondary_reserve_cost.empty() ) &&
            ( secondary_reserve_cost[ s ] + lg_s < 0 ) ) );
  };
 const auto rho = [ & ]( Index s , double & rp , double & rs ) {
  rp = primary_rho.empty() ? 0 : primary_rho[ s ];
  rs = secondary_rho.empty() ? 0 : secondary_rho[ s ];
  };

 // the piecewise linear function x -> g_s( x , band( x ) ) on [ pl , ph ],
 // given the breakpoints of the concave piecewise linear band and the
 // abscissae where the fractions of the reserves meet it: g_s is linear in
 // between, since the greedy solution of (2) is
 std::vector< double > bp;
 const auto reward = [ & ]( Index s , double pl , double ph , auto band ,
                            PQFun & G ) {
  G.clear();
  std::sort( bp.begin() , bp.end() );
  double pr , sr , xa = pl;
  double ga = reserve_alloc_band( s , xa , band( xa ) , pr , sr , lg_s );
  for( const double x : bp ) {
   if( ( x <= xa + 1e-12 ) || ( x > ph ) )
    continue;
   const double gb = reserve_alloc_band( s , x , band( x ) , pr , sr ,
                                         lg_s );
   const double sl = ( gb - ga ) / ( x - xa );
   G.push_back( { 0.0 , sl , ga - sl * xa , xa , x } );
   xa = x;
   ga = gb;
   }
  if( G.empty() )
   G.push_back( { 0.0 , 0.0 , ga , pl , pl } );
  };

 // the cost of the instant s on [ P^mn_s , cap ] with the band min{ p -
 // P^mn_s , cap - p , tent } (no reserve if ! res), the constant c of the
 // move included
 PQFun G;
 const auto cost = [ & ]( Index s , double cap , double tent , double c ,
                          bool res ) {
  const double lo = min_power[ s ] , hi = std::max( lo , cap );
  PQFun H{ { quad_term[ s ] , linear_term[ s ] + lb_s , const_term[ s ] +
             reactive_delta[ s ] + c + lk_s , lo , hi } };
  if( res && rewarded( s ) && ( hi > lo + 1e-12 ) ) {
   double rp , rs;
   rho( s , rp , rs );
   bp.assign( { lo , hi , 0.5 * ( lo + hi ) , lo + tent , hi - tent } );
   for( const double r : { rp , rs , rp + rs } )
    if( r > 0 ) {
     if( r < 1 )
      bp.push_back( lo / ( 1 - r ) );
     bp.push_back( hi / ( 1 + r ) );
     bp.push_back( tent / r );
     }
   reward( s , lo , hi , [ & ]( double x ) {
    return( std::min( { x - lo , hi - x , tent } ) ); } , G );
   add_pwq( H , G );
   }
  return( H );
  };

 // the pointwise sum of F and G on the intersection of their domains
 const auto sum = [ & ]( const PQFun & F , const PQFun & G2 , PQFun & out ) {
  out.clear();
  std::size_t i = 0 , j = 0;
  while( ( i < F.size() ) && ( j < G2.size() ) ) {
   const double l = std::max( F[ i ].left , G2[ j ].left );
   const double r = std::min( F[ i ].right , G2[ j ].right );
   if( ( r > l + 1e-15 ) || ( out.empty() && ( r >= l - 1e-12 ) ) ) {
    if( ( ! out.empty() ) && ( out.back().right <= out.back().left ) )
     out.pop_back();               // a point followed by a piece
    out.push_back( { F[ i ].alfa + G2[ j ].alfa , F[ i ].beta + G2[ j ].beta ,
                     F[ i ].gamma + G2[ j ].gamma , l , std::max( l , r ) } );
    }
   if( F[ i ].right < G2[ j ].right )
    ++i;
   else
    ++j;
   }
  };

 // A_t by the intervals [ q_i , q_i+1 ] of the comment in the header: V0 is
 // f_s + W^on_s without the reserve, and the band at p over the interval is
 // min{ p - P^mn_s , P^mx_s - p , B_i( p ) }, B_i( p ) = Bb - max{ 0 ,
 // p - q_i+1 - db , db - p + q_i } with Bb and db the half sum and the half
 // difference of the ramps
 std::vector< std::pair< double , double > > pts , hull;
 PQFun V0 , Gi;
 const auto tent_step = [ & ]( Index t , const PQFun & Ws , PQFun & out ) {
  const Index s = t + 1;
  const double dp = delta_ramp_up[ s ] , dm = delta_ramp_down[ s ];
  const double Bb = 0.5 * ( dp + dm ) , db = 0.5 * ( dp - dm );
  const double lo = min_power[ s ] , hi = std::max( lo ,
                                                    double( max_power[ s ] ) );
  double rp , rs;
  rho( s , rp , rs );
  sum( cost( s , hi , 0.0 , std::min( 0.0 , min_move_cost( s ) ) , false ) ,
       Ws , V0 );
  const double ql = min_power[ t ];
  const double qh = std::max( ql , double( max_power[ t ] ) );
  const int K = ( qh - ql > 1e-9 ) ? intervals : 1;
  pts.clear();
  for( int i = 0 ; i < K ; ++i ) {
   const double q0 = ql + ( qh - ql ) * i / K;
   const double q1 = ( i + 1 == K ) ? qh : ql + ( qh - ql ) * ( i + 1 ) / K;
   const double pl = std::max( lo , q0 - dm ) , ph = std::min( hi , q1 + dp );
   if( ph < pl - 1e-12 )
    continue;
   bp.assign( { ph , 0.5 * ( lo + hi ) , q0 + db , q1 + db , lo + Bb ,
                hi - Bb , 0.5 * ( lo + Bb + q1 + db ) ,
                0.5 * ( hi - Bb + db + q0 ) } );
   for( const double r : { rp , rs , rp + rs } )
    if( r > 0 ) {
     if( r < 1 ) {
      bp.push_back( lo / ( 1 - r ) );
      bp.push_back( ( q0 + db - Bb ) / ( 1 - r ) );
      }
     bp.push_back( hi / ( 1 + r ) );
     bp.push_back( Bb / r );
     bp.push_back( ( Bb + db + q1 ) / ( 1 + r ) );
     }
   reward( s , pl , ph , [ & ]( double x ) {
    return( std::min( { x - lo , hi - x , Bb - std::max( { 0.0 ,
                        x - q1 - db , db - x + q0 } ) } ) ); } , Gi );
   double a , b;
   const double c = min_sum( Gi , V0 , TUEDPINF , a , b );
   if( c < TUEDPINF ) {
    pts.emplace_back( q0 , c );
    pts.emplace_back( q1 , c );
    }
   }
  // the lower convex hull of the points, by increasing abscissa
  out.clear();
  if( pts.empty() )
   return;
  std::sort( pts.begin() , pts.end() );
  hull.clear();
  for( const auto & pt : pts ) {
   if( ( ! hull.empty() ) && ( pt.first <= hull.back().first + 1e-12 ) )
    continue;                      // the same abscissa: the smaller first
   while( hull.size() >= 2 ) {
    const auto & u = hull[ hull.size() - 2 ];
    const auto & v = hull.back();
    if( ( v.first - u.first ) * ( pt.second - u.second ) -
        ( v.second - u.second ) * ( pt.first - u.first ) <= 0 )
     hull.pop_back();
    else
     break;
    }
   hull.push_back( pt );
   }
  if( hull.size() == 1 ) {
   out.push_back( { 0 , 0 , hull[ 0 ].second , hull[ 0 ].first ,
                    hull[ 0 ].first } );
   return;
   }
  for( std::size_t k = 0 ; k + 1 < hull.size() ; ++k ) {
   const double sl = ( hull[ k + 1 ].second - hull[ k ].second ) /
                     ( hull[ k + 1 ].first - hull[ k ].first );
   out.push_back( { 0 , sl , hull[ k ].second - sl * hull[ k ].first ,
                    hull[ k ].first , hull[ k + 1 ].first } );
   }
  };

 if( labels ) {
  build_label_ctg( intervals , can_on , can_off , rewarded , cost , sum ,
                   tent_step , t0 , layers );
  return;
  }

 std::vector< PQFun > Won( n );
 std::vector< double > Woff( n , TUEDPINF );
 // W^off_t( l ) of the off layers [see su_layer_cost] at t and at s,
 // Woff[ t ] being that of the layer 0; without layers, one paying the
 // least tier
 const Index Lr = layers ? std::max( Index( su_layer_cost.size() ) ,
                                     Index( 1 ) ) : 1;
 std::vector< double > WoffL( Lr , TUEDPINF ) , WoffLs( Lr , TUEDPINF );
 double mag = 0;   // a bound on the absolute values of all the terms
 if( can_on( n - 1 ) )
  Won[ n - 1 ].assign( 1 , { 0 , 0 , 0 , min_power[ n - 1 ] ,
                             std::max( min_power[ n - 1 ] ,
                                       max_power[ n - 1 ] ) } );
 if( can_off( n - 1 ) ) {
  Woff[ n - 1 ] = 0;
  WoffLs.assign( Lr , 0 );
  }
 PQFun V , A , C;
 for( Index t = n - 1 ; t-- > t0 ; ) {
  const Index s = t + 1;
  // the start-up cost at s without the tier, which that of the layer adds
  const double su = startup_costs.empty() ? 0.0 : startup_costs[ s ];
  const double sd = shutdown_costs.empty() ? 0.0 : shutdown_costs[ s ];
  // off at t: stay off, or start up at s
  double vsu = TUEDPINF;
  const double phs = std::min( double( max_power[ s ] ) ,
                               double( bound_on[ s ] ) );
  if( can_on( s ) && ( ! Won[ s ].empty() ) &&
      ( phs >= min_power[ s ] - 1e-12 ) ) {
   double a , b;
   C = cost( s , phs , TUEDPINF , 0.0 , true );
   vsu = min_sum( C , Won[ s ] , TUEDPINF , a , b );
   if( vsu < TUEDPINF ) {
    vsu += su;
    mag += std::abs( su ) + coef_mag( C ) + coef_mag( Won[ s ] );
    }
   }
  // off at t in the layer l: stay off, in the next layer, or start up at s
  // paying the tier of l
  WoffL.assign( Lr , TUEDPINF );
  if( can_off( t ) ) {
   for( Index l = 0 ; l < Lr ; ++l ) {
    if( can_off( s ) )
     WoffL[ l ] = WoffLs[ std::min( l + 1 , Lr - 1 ) ];
    if( vsu < TUEDPINF ) {
     const double k = ( layers && ( ! su_layer_cost.empty() ) )
                      ? su_layer_cost[ l ] : least_su_tier();
     WoffL[ l ] = std::min( WoffL[ l ] , vsu + k );
     mag += std::abs( k );
     }
    }
   Woff[ t ] = WoffL[ 0 ];
   }
  std::swap( WoffL , WoffLs );
  if( ! can_on( t ) )
   continue;
  // on at t: stay on at s, the move within the ramps, with the rows of
  // the step if mu is given, their term in p_t added to A_t
  A.clear();
  if( can_on( s ) && ( ! Won[ s ].empty() ) ) {
   const double mv = std::min( 0.0 , min_move_cost( s ) );
   const double us = mu ? mu->u[ s ] : 0.0 , ds = mu ? mu->d[ s ] : 0.0;
   lb_s = us - ds;
   lg_s = us + ds;
   lk_s = - ( us * delta_ramp_up[ s ] + ds * delta_ramp_down[ s ] );
   C = cost( s , max_power[ s ] , 0.5 * ( delta_ramp_up[ s ] +
                                          delta_ramp_down[ s ] ) , mv ,
             true );
   sum( C , Won[ s ] , V );
   if( ! V.empty() ) {
    if( ( intervals > 0 ) && rewarded( s ) )
     tent_step( t , Won[ s ] , A );
    else
     sliding_min( f_scratch , V , delta_ramp_down[ s ] ,
                  delta_ramp_up[ s ] , min_power[ t ] ,
                  std::max( min_power[ t ] , max_power[ t ] ) , A );
    if( ( ! A.empty() ) && ( lb_s != 0 ) )
     add_quadratic( A , 0 , - lb_s , 0 );
    mag += coef_mag( C ) + coef_mag( Won[ s ] ) + coef_mag( A );
    if( mu )
     mag += std::abs( lk_s ) + ( std::abs( lb_s ) + std::abs( lg_s ) ) *
            ( std::abs( double( max_power[ s ] ) ) + 1 );
    }
   lb_s = lg_s = lk_s = 0;
   }
  // or shut down at s, and stay off for the minimum down time [see
  // down_end()]
  const double psd = std::min( double( max_power[ t ] ) ,
                               double( bound_down[ s ] ) );
  const Index k = down_end( t , can_off );
  if( ( k < n ) && ( Woff[ k ] < TUEDPINF ) &&
      ( psd >= min_power[ t ] - 1e-12 ) ) {
   const double v = sd + Woff[ k ];
   mag += std::abs( v );
   hull_with_point( A , min_power[ t ] , v );
   if( psd > min_power[ t ] )
    hull_with_point( A , psd , v );
   }
  if( A.size() > WCTG_PIECES )
   tangent_minorant( A );
  Won[ t ] = std::move( A );
  A = PQFun();
  }

 // each value is the result of at most 2 n steps of the recursion, each of
 // which rounds by at most a few machine epsilons times the terms of the
 // functions it combines, counted in mag [see coef_mag()]
 const double weps = 8.0 * ( n + 1 ) *
                     std::numeric_limits< double >::epsilon() * mag;
 if( mu ) {
  f_wmu_eps = weps;
  f_wmu = std::move( Won );
  f_wmu_off = std::move( Woff );
  }
 else {
  f_wctg_eps = weps;
  f_wctg = std::move( Won );
  f_wctg_off = std::move( Woff );
  }
 }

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

// The reserves rewarded at an instant, the band, the tent and the window of
// the transition (4), and the points zeta( s ) of F: everything the closed
// form of sliding_min_corr() needs, in its notation. The affine functions of
// the power p are carried as Aff, the value at the current p together with
// the slope and the intercept, so that a minimiser computed at one p also
// gives the affine function that it is on the cell of the mesh holding p.

struct ThermalUnitDPSolverBase::RampReward
{
 /// the affine function s p + t of the power, with its value v at some p
 struct Aff {
  double v;
  double s;
  double t;
  };

 static constexpr int MAXJ = 2;  ///< the reserves of a ThermalUnitBlock

 int J;                     ///< number of rewarded reserves
 double c[ MAXJ ];          ///< their costs, nondecreasing, all < 0
 double rho[ MAXJ ];        ///< cumulative fractions \f$ \rho^{(j)} \f$
 double w[ MAXJ ];          ///< \f$ w_j = c_j - c_{j+1} \f$, \f$ w_J = c_J \f$
 double pmin;               ///< floor of the capacity band
 double pmax;               ///< cap of the capacity band
 double ru;                 ///< \f$ \Delta^+ \f$ of the tent
 double rd;                 ///< \f$ \Delta^- \f$ of the tent
 double wu;                 ///< \f$ \omega^+ \f$ of the window
 double wd;                 ///< \f$ \omega^- \f$ of the window
 double bpk;                ///< value of the tent at its peak
 double dlt;                ///< the peak is at \f$ q = p - \f$ dlt
 double domL;               ///< left end of the domain of F
 double domR;               ///< right end of the domain of F
 /// \f$ \zeta( 0 ) \f$, then \f$ \zeta( | c_j | ) \f$ and
 /// \f$ \zeta( -| c_j | ) \f$ for each \f$ j \f$
 double zeta[ 2 * MAXJ + 1 ];

 RampReward( const ThermalUnitDPSolverBase & S , Index t , double ramp_up ,
             double ramp_down , double acap , double win_up ,
             double win_down );

 /// computes domL, domR and zeta[] for F, nonempty
 void set_F( const PQFun & F );

 /// \f$ a_j( p ) \f$, with the affine function sa p + ta it is at p
 double a( int j , double p , double & sa , double & ta ) const;

 /// the ends of \f$ I_j( p ) \f$, given \f$ a_j( p ) \f$ = sa p + ta
 void interval( double p , double av , double sa , double ta ,
                Aff & lo , Aff & hi ) const;

 /// the minimiser \f$ q^*( p ) \f$ of (4), with the line it is on
 Aff qstar( double p ) const;

 /// the reward at ( p , q ) is rs p + rt on the cell of q = x at p
 void reward( double p , const Aff & x , double & rs , double & rt ) const;

 /// the breakpoints of \f$ q^* \f$ and of the reward in ( p0 , p1 ),
 /// those of the lines that do not depend on F kept in \p scr
 void mesh( Scratch & scr , double p0 , double p1 , double eps ,
            std::vector< double > & ms ) const;

 /// the index of the piece of F holding q
 static std::size_t piece( const PQFun & F , double q );
 };

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolverBase::RampReward::RampReward(
 const ThermalUnitDPSolverBase & S , Index t , double ramp_up ,
 double ramp_down , double acap , double win_up , double win_down )
 : J( 0 ) , pmin( S.min_power[ t ] ) ,
   pmax( ( acap < 0 ) ? S.max_power[ t ] : acap ) , ru( ramp_up ) ,
   rd( ramp_down ) , wu( win_up ) , wd( win_down ) ,
   bpk( 0.5 * ( ramp_up + ramp_down ) ) ,
   dlt( 0.5 * ( ramp_up - ramp_down ) ) , domL( 0 ) , domR( 0 )
{
 const double cp = S.primary_reserve_cost.empty()
                   ? 0 : S.primary_reserve_cost[ t ];
 const double cs = S.secondary_reserve_cost.empty()
                   ? 0 : S.secondary_reserve_cost[ t ];
 const double rp = S.primary_rho.empty() ? 0 : S.primary_rho[ t ];
 const double rs = S.secondary_rho.empty() ? 0 : S.secondary_rho[ t ];

 // the order of the greedy fill of reserve_reward(): the primary first
 // when the costs are equal
 auto add = [ & ]( double cj , double rj ) {
  c[ J ] = cj;
  rho[ J ] = rj + ( J ? rho[ J - 1 ] : 0.0 );
  ++J;
  };
 if( ( cp < 0 ) && ( ( cs >= 0 ) || ( cp <= cs ) ) ) {
  add( cp , rp );
  if( cs < 0 )
   add( cs , rs );
  }
 else
  if( cs < 0 ) {
   add( cs , rs );
   if( cp < 0 )
    add( cp , rp );
   }

 for( int j = 0 ; j < J ; ++j )
  w[ j ] = ( j + 1 < J ) ? c[ j ] - c[ j + 1 ] : c[ j ];
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::RampReward::set_F( const PQFun & F )
{
 domL = F.front().left;
 domR = F.back().right;

 // zeta( s ) is the leftmost point where the right derivative of
 // F( q ) + s q is nonnegative; it does not increase with s, hence one
 // sweep of the pieces gives all of them, by decreasing s
 double sv[ 2 * MAXJ + 1 ];
 int ix[ 2 * MAXJ + 1 ];
 int n = 0;
 for( int j = 0 ; j < J ; ++j ) {
  sv[ n ] = - c[ j ];  ix[ n++ ] = 1 + 2 * j;
  }
 sv[ n ] = 0;  ix[ n++ ] = 0;
 for( int j = J ; j-- > 0 ; ) {
  sv[ n ] = c[ j ];  ix[ n++ ] = 2 + 2 * j;
  }

 std::size_t k = 0;
 for( int i = 0 ; i < n ; ++i ) {
  const double s = sv[ i ];
  while( ( k + 1 < F.size() ) &&
         ( 2 * F[ k ].alfa * F[ k ].right + F[ k ].beta + s < 0 ) )
   ++k;
  const PieceQuad & pc = F[ k ];
  const double dr = 2 * pc.alfa * pc.right + pc.beta + s;
  const double dl = 2 * pc.alfa * pc.left + pc.beta + s;
  double z;
  if( dr < 0 )
   z = domR;
  else
   if( dl >= 0 )
    z = pc.left;
   else   // dl < 0 <= dr, hence alfa > 0
    z = std::min( std::max( - ( pc.beta + s ) / ( 2 * pc.alfa ) ,
                            pc.left ) , pc.right );
  zeta[ ix[ i ] ] = z;
  }
 }

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::RampReward::a( int j , double p ,
                                               double & sa ,
                                               double & ta ) const
{
 // a_j( p ) = max{ 0 , min{ rho^(j) p , p - pmin , pmax - p } }
 double v = rho[ j ] * p;
 sa = rho[ j ];
 ta = 0;
 if( p - pmin < v ) {
  v = p - pmin;
  sa = 1;
  ta = - pmin;
  }
 if( pmax - p < v ) {
  v = pmax - p;
  sa = -1;
  ta = pmax;
  }
 if( v < 0 ) {
  v = 0;
  sa = ta = 0;
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::RampReward::interval( double p , double av ,
                                                    double sa , double ta ,
                                                    Aff & lo ,
                                                    Aff & hi ) const
{
 // I_j = [ min{ L_j , T } , max{ R_j , T } ], with L_j = p - ru + a_j,
 // R_j = p + rd - a_j and T = p - dlt, the peak of the tent
 const Aff L{ p - ru + av , 1 + sa , ta - ru };
 const Aff R{ p + rd - av , 1 - sa , rd - ta };
 const Aff T{ p - dlt , 1 , - dlt };
 lo = ( L.v <= T.v ) ? L : T;
 hi = ( R.v >= T.v ) ? R : T;
 }

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolverBase::RampReward::Aff
ThermalUnitDPSolverBase::RampReward::qstar( double p ) const
{
 // the minimiser of F( q ) + sum_j |w_j| dist( q , I_j ), from the
 // innermost interval outwards, then projected onto the window
 Aff x{ zeta[ 0 ] , 0 , zeta[ 0 ] };
 for( int j = J ; j-- > 0 ; ) {
  double sa , ta;
  const double av = a( j , p , sa , ta );
  Aff lo , hi;
  interval( p , av , sa , ta , lo , hi );
  if( x.v < lo.v )
   x = lo;
  else
   if( x.v > hi.v )
    x = hi;
  const double zl = zeta[ 1 + 2 * j ];
  const double zh = zeta[ 2 + 2 * j ];
  if( x.v < zl )
   x = Aff{ zl , 0 , zl };
  else
   if( x.v > zh )
    x = Aff{ zh , 0 , zh };
  }

 const Aff wl = ( p - wu >= domL ) ? Aff{ p - wu , 1 , - wu }
                                   : Aff{ domL , 0 , domL };
 const Aff wh = ( p + wd <= domR ) ? Aff{ p + wd , 1 , wd }
                                   : Aff{ domR , 0 , domR };
 if( x.v < wl.v )
  x = wl;
 else
  if( x.v > wh.v )
   x = wh;
 return( x );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::RampReward::reward( double p , const Aff & x ,
                                                  double & rs ,
                                                  double & rt ) const
{
 // on the window the tent B( d ) = min{ ru - d , rd + d } of the move
 // d = p - q is not negative, and the reward is sum_j w_j min{ a_j( p ) ,
 // B( p - q ) }; on the cell each minimum is one of the affine forms of
 // a_j and of the two sides of the tent at q = x, which is taken as the
 // whole term (the rewriting of (5), the sum of terms that cancel on the
 // cell, would leave the rounding of the cancellation in rs and rt, and
 // two cells with the same reward would give two copies of a piece)
 rs = rt = 0;
 const double d = p - x.v;
 const bool up = ( ru - d <= rd + d );   // the side of the tent
 const double bv = up ? ru - d : rd + d;
 for( int j = 0 ; j < J ; ++j ) {
  double sa , ta;
  const double av = a( j , p , sa , ta );
  if( av <= bv ) {
   rs += w[ j ] * sa;
   rt += w[ j ] * ta;
   }
  else
   if( up ) {                            // ru - p + x
    rs += w[ j ] * ( x.s - 1 );
    rt += w[ j ] * ( ru + x.t );
    }
   else {                                // rd + p - x
    rs += w[ j ] * ( 1 - x.s );
    rt += w[ j ] * ( rd - x.t );
    }
  }
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::RampReward::mesh( Scratch & scr , double p0 ,
                                                double p1 , double eps ,
                                                std::vector< double > & ms )
 const
{
 ms.clear();
 ms.push_back( p0 );
 ms.push_back( p1 );

 // The crossings of the lines that do not depend on F, i.e., those of the
 // affine forms of a_j, 0 and bpk (where the cell of a_j and the sign of
 // a_j - bpk change) and those of the lines that q^* may be on but the ends
 // of the domain of F and the zeta (the ends of the window, the peak of the
 // tent and the ends L_j and R_j of I_j for each affine form of a_j), are
 // computed once for the data of the transition, and kept in scr for the
 // next transitions with the same data, i.e., the other states that take
 // the same move at the same instant. The crossing of the lines ( s_i ,
 // t_i ) and ( s_k , t_k ) is ( t_k - t_i ) / ( s_i - s_k ), which does
 // not depend on their order to the last bit
 double key[ 9 + MAXJ ];
 int nk = 0;
 key[ nk++ ] = J;
 for( int j = 0 ; j < J ; ++j )
  key[ nk++ ] = rho[ j ];
 for( const double x : { pmin , pmax , bpk , wu , wd , dlt , ru , rd } )
  key[ nk++ ] = x;
 if( ( scr.mkey.size() != std::size_t( nk ) ) ||
     ( ! std::equal( key , key + nk , scr.mkey.begin() ) ) ) {
  scr.mkey.assign( key , key + nk );
  scr.mcross.clear();
  auto cross = [ & ]( const double * s , const double * t , int n ) {
   for( int i = 0 ; i < n ; ++i )
    for( int k = i + 1 ; k < n ; ++k )
     if( s[ i ] != s[ k ] )
      scr.mcross.push_back( ( t[ k ] - t[ i ] ) / ( s[ i ] - s[ k ] ) );
   };
  for( int j = 0 ; j < J ; ++j ) {
   const double as[ 5 ] = { rho[ j ] , 1 , -1 , 0 , 0 };
   const double at[ 5 ] = { 0 , - pmin , pmax , 0 , bpk };
   cross( as , at , 5 );
   }
  // the lines, each once
  scr.mls.clear();
  scr.mlt.clear();
  auto line = [ & ]( double s , double t ) {
   for( std::size_t i = 0 ; i < scr.mls.size() ; ++i )
    if( ( scr.mls[ i ] == s ) && ( scr.mlt[ i ] == t ) )
     return;
   scr.mls.push_back( s );
   scr.mlt.push_back( t );
   };
  line( 1 , - wu );
  line( 1 , wd );
  line( 1 , - dlt );
  for( int j = 0 ; j < J ; ++j ) {
   const double af[ 4 ][ 2 ] = { { rho[ j ] , 0 } , { 1 , - pmin } ,
                                 { -1 , pmax } , { 0 , 0 } };
   for( const auto & f : af ) {
    line( 1 + f[ 0 ] , f[ 1 ] - ru );
    line( 1 - f[ 0 ] , rd - f[ 1 ] );
    }
   }
  cross( scr.mls.data() , scr.mlt.data() , int( scr.mls.size() ) );
  }
 for( const double p : scr.mcross )
  if( ( p > p0 ) && ( p < p1 ) )
   ms.push_back( p );

 // the lines of F, the ends of its domain and the zeta, all horizontal:
 // their crossings with the others (a line of F that is also one of the
 // others only repeats the crossings of that one, which the merge below
 // drops)
 auto cross_F = [ & ]( double t ) {
  for( std::size_t i = 0 ; i < scr.mls.size() ; ++i )
   if( scr.mls[ i ] != 0 ) {
    const double p = ( t - scr.mlt[ i ] ) / scr.mls[ i ];
    if( ( p > p0 ) && ( p < p1 ) )
     ms.push_back( p );
    }
  };
 cross_F( domL );
 if( domR != domL )
  cross_F( domR );
 for( int i = 0 ; i < 2 * J + 1 ; ++i )
  cross_F( zeta[ i ] );

 // sorted, the points closer than eps to the previous one dropped, p1 last
 std::sort( ms.begin() , ms.end() );
 std::size_t k = 0;
 for( std::size_t i = 1 ; i < ms.size() ; ++i )
  if( ms[ i ] > ms[ k ] + eps )
   ms[ ++k ] = ms[ i ];
 ms.resize( k + 1 );
 if( k == 0 )
  ms.push_back( p1 );
 else
  ms.back() = p1;
 }

/*--------------------------------------------------------------------------*/

std::size_t ThermalUnitDPSolverBase::RampReward::piece( const PQFun & F ,
                                                        double q )
{
 std::size_t a = 0 , b = F.size() - 1;
 while( a < b ) {
  const std::size_t m = ( a + b + 1 ) / 2;
  if( F[ m ].left <= q + 1e-12 )
   a = m;
  else
   b = m - 1;
  }
 return( a );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::sliding_min_corr(
 Scratch & scr , const PQFun & F , double ramp_up , double ramp_down ,
 double lo , double hi , Index t , PQFun & out , double acap ,
 double win_up , double win_down )
{
 out.clear();
 const double wu = std::isnan( win_up ) ? ramp_up : win_up;
 const double wd = std::isnan( win_down ) ? ramp_down : win_down;
 RampReward R( *this , t , ramp_up , ramp_down , acap , wu , wd );
 if( ! R.J ) {   // g_t == 0: the plain sliding minimum
  sliding_min( scr , F , wu , wd , lo , hi , out );
  return;
  }
 if( F.empty() || ( lo > hi + 1e-12 ) || ( wu + wd < -1e-12 ) )
  return;

 R.set_F( F );
 const double p0 = std::max( lo , R.domL - wd );
 const double p1 = std::min( hi , R.domR + wu );
 if( p0 > p1 + 1e-12 )
  return;

 const double eps = 1e-12 * std::max( { 1.0 , std::abs( p0 ) ,
                                        std::abs( p1 ) } );
 if( p1 - p0 <= eps ) {  // a single point: a value, as in sliding_min()
  const auto x = R.qstar( p0 );
  double rs , rt;
  R.reward( p0 , x , rs , rt );
  out.push_back( { 0 , 0 , eval_piece( F[ RampReward::piece( F , x.v ) ] ,
                                       x.v ) + rs * p0 + rt ,
                   p0 , std::max( p0 , p1 ) } );
  return;
  }

 std::vector< double > & ms = scr.ms;
 std::vector< double > & cut = scr.cut;
 R.mesh( scr , p0 , p1 , eps , ms );

 // on [ a , b ], q^* = s p + t is in the piece pc of F and the reward is
 // rs p + rt: G( p ) = pc( s p + t ) + rs p + rt, appended to the previous
 // piece if it is the same quadratic. A piece so narrow that its chord is
 // closer to it than the rounding error of its evaluation is replaced by
 // the chord: the loci of slope 2 compress a piece of F into one of half
 // the width and 4 times the curvature, which repeated over the instants
 // would give curvatures that a quadratic in the form of PieceQuad cannot
 // evaluate (the chord, still convex, is exact up to that rounding)
 // the cells are first gathered into runs with the same piece of F, the
 // same line of q^* and the same reward, i.e., the same quadratic, which is
 // emitted once over the whole run (the chord test included)
 std::size_t r_pc = 0;
 double r_a = 0 , r_b = 0 , r_s = 0 , r_t = 0 , r_rs = 0 , r_rt = 0;
 bool r_on = false;
 auto put = [ & ]( double a , double b , double s , double t , double rs ,
                   double rt ) {
  const PieceQuad & pc = F[ r_pc ];
  double A = pc.alfa * s * s;
  double B = ( 2 * pc.alfa * t + pc.beta ) * s + rs;
  double C = ( pc.alfa * t + pc.beta ) * t + pc.gamma + rt;
  const double m = std::max( std::abs( a ) , std::abs( b ) );
  if( ( A > 0 ) && ( A * ( b - a ) * ( b - a ) <=
                      1e-14 * ( ( A * m + std::abs( B ) ) * m +
                                std::abs( C ) ) ) ) {
   B += A * ( a + b );
   C -= A * a * b;
   A = 0;
   }
  if( ( ! out.empty() ) && ( out.back().alfa == A ) &&
      ( out.back().beta == B ) && ( out.back().gamma == C ) )
   out.back().right = b;
  else
   out.push_back( { A , B , C , a , b } );
  };
 auto flush = [ & ]() {
  if( r_on )
   put( r_a , r_b , r_s , r_t , r_rs , r_rt );
  r_on = false;
  };
 auto emit = [ & ]( double a , double b , double s , double t , double rs ,
                    double rt ) {
  const std::size_t i = RampReward::piece( F , s * 0.5 * ( a + b ) + t );
  if( r_on && ( i == r_pc ) && ( s == r_s ) && ( t == r_t ) &&
      ( rs == r_rs ) && ( rt == r_rt ) ) {
   r_b = b;
   return;
   }
  flush();
  r_on = true;
  r_pc = i;
  r_a = a;
  r_b = b;
  r_s = s;
  r_t = t;
  r_rs = rs;
  r_rt = rt;
  };

 for( std::size_t k = 0 ; k + 1 < ms.size() ; ++k ) {
  const double pl = ms[ k ] , pr = ms[ k + 1 ];
  const double pm = 0.5 * ( pl + pr );
  const auto x = R.qstar( pm );
  double rs , rt;
  R.reward( pm , x , rs , rt );
  if( x.s == 0 ) {
   emit( pl , pr , 0 , x.t , rs , rt );
   continue;
   }

  // the kinks of F crossed by q^* on [ pl , pr ], by increasing p
  const double qa = x.s * pl + x.t , qb = x.s * pr + x.t;
  const double q0 = std::min( qa , qb ) , q1 = std::max( qa , qb );
  const double eq = 1e-12 * std::max( { 1.0 , std::abs( q0 ) ,
                                        std::abs( q1 ) } );
  cut.clear();
  for( std::size_t i = RampReward::piece( F , q0 ) + 1 ;
       ( i < F.size() ) && ( F[ i ].left < q1 - eq ) ; ++i )
   if( F[ i ].left > q0 + eq )
    cut.push_back( std::min( std::max( ( F[ i ].left - x.t ) / x.s , pl ) ,
                             pr ) );
  if( x.s < 0 )
   std::reverse( cut.begin() , cut.end() );
  double a = pl;
  for( const double c : cut )
   if( ( c > a + eps ) && ( c < pr - eps ) ) {
    emit( a , c , x.s , x.t , rs , rt );
    a = c;
    }
  emit( a , pr , x.s , x.t , rs , rt );
  }
 flush();


 }  // end( ThermalUnitDPSolverBase::sliding_min_corr )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_corr_argmin(
 const PQFun & F , double ramp_up , double ramp_down , Index t , double p ,
 double acap , double win_up , double win_down ) const
{
 if( F.empty() )
  return( p );
 const double wu = std::isnan( win_up ) ? ramp_up : win_up;
 const double wd = std::isnan( win_down ) ? ramp_down : win_down;
 const double domL = F.front().left , domR = F.back().right;
 const double qL = std::max( p - wu , domL );
 const double qR = std::min( p + wd , domR );
 if( qR - qL <= 1e-12 )
  return( std::min( std::max( p - wu , domL ) , domR ) );

 RampReward R( *this , t , ramp_up , ramp_down , acap , wu , wd );
 if( R.J ) {
  R.set_F( F );
  return( R.qstar( p ).v );
  }

 // g_t == 0: the projection of a minimiser of F onto the window
 return( reserve_corr_argmin( dom_argmin( F ) , ramp_up , ramp_down , p ,
                              win_up , win_down ) );

 }  // end( ThermalUnitDPSolverBase::reserve_corr_argmin )

/*--------------------------------------------------------------------------*/

ThermalUnitDPSolverBase::DomArgmin ThermalUnitDPSolverBase::dom_argmin(
 const PQFun & F )
{
 double pstar = 0 , fstar = TUEDPINF;
 for( const auto & pc : F ) {
  const double q = argmin_piece( pc ) , v = eval_piece( pc , q );
  if( v < fstar ) {
   fstar = v;
   pstar = q;
   }
  }
 return( DomArgmin{ F.front().left , F.back().right , pstar } );
 }

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_corr_argmin( const DomArgmin & d ,
                                                     double ramp_up ,
                                                     double ramp_down ,
                                                     double p ,
                                                     double win_up ,
                                                     double win_down )
{
 const double wu = std::isnan( win_up ) ? ramp_up : win_up;
 const double wd = std::isnan( win_down ) ? ramp_down : win_down;
 const double qL = std::max( p - wu , d.left );
 const double qR = std::min( p + wd , d.right );
 if( qR - qL <= 1e-12 )
  return( std::min( std::max( p - wu , d.left ) , d.right ) );
 return( std::min( std::max( d.argmin , qL ) , qR ) );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::fill_reactive_delta( void )
{
 // the commitment-gated reactive box [Qmin_off,Qmax_off] widens to
 // [Qmin_off+Qmin_on,Qmax_off+Qmax_on] when the unit is on, so being on
 // earns, over the off-state reward folded into Q_star (computed on the off
 // box), an extra Delta_t = r_on_t - r_off_t per on-period, a constant added
 // to the fixed cost of every on-period. reactive_delta is always sized to
 // the horizon (zero when the box is not gated or the unit carries no
 // reactive power), so the DP can add it unconditionally
 reactive_delta.assign( time_horizon , 0.0 );
 if( reactive_linear_term.empty() ||
     ( reactive_min_on.empty() && reactive_max_on.empty() ) )
  return;
 for( Index t = 0 ; t < time_horizon ; ++t ) {
  const double c = reactive_linear_term[ t ];
  const double lo_off = reactive_min[ t ] , hi_off = reactive_max[ t ];
  const double lo_on = lo_off +
   ( reactive_min_on.empty() ? 0.0 : reactive_min_on[ t ] );
  const double hi_on = hi_off +
   ( reactive_max_on.empty() ? 0.0 : reactive_max_on[ t ] );
  reactive_delta[ t ] = std::min( c * lo_on , c * hi_on ) -
                        std::min( c * lo_off , c * hi_off );
  }
 }


/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolverBase::move_step( Scratch & scr , const PQFun & F ,
                                         Index t , const OnMove & mv ,
                                         double lo , double hi , double acap ,
                                         PQFun & out )
{
 out.clear();
 sliding_min_corr( scr , F , delta_ramp_up[ t ] , delta_ramp_down[ t ] ,
                   std::max( lo , mv.lo ) , std::min( hi , mv.hi ) , t ,
                   out , acap , mv.win_up , mv.win_down );
 if( out.empty() )
  return( false );
 add_quadratic( out , quad_term[ t ] , linear_term[ t ] ,
                const_term[ t ] + reactive_delta[ t ] + mv.cost );
 return( true );
 }

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::move_steps( Scratch & scr , const PQFun & F ,
                                          Index t ,
                                          const std::vector< OnMove > & mv ,
                                          double lo , double hi , double acap ,
                                          std::vector< PQFun > & out )
{
 const auto same_win = [ & ]( std::size_t x , std::size_t y ) {
  return( ( mv[ x ].win_up == mv[ y ].win_up ) &&
          ( mv[ x ].win_down == mv[ y ].win_down ) );
  };

 out.resize( mv.size() );
 for( std::size_t k = 0 ; k < mv.size() ; ++k ) {
  PQFun & G = out[ k ];
  G = pool_take( scr );
  const bool grp_prev = ( k > 0 ) && same_win( k - 1 , k );
  const bool grp_next = ( k + 1 < mv.size() ) && same_win( k , k + 1 );
  if( ! ( grp_prev || grp_next ) ) {
   move_step( scr , F , t , mv[ k ] , lo , hi , acap , G );
   continue;
   }
  // the first move of a group computes the minimum over the hull of the
  // ranges of the group, which each move of it restricts to its own
  if( ! grp_prev ) {
   double hlo = mv[ k ].lo , hhi = mv[ k ].hi;
   for( std::size_t k2 = k + 1 ; ( k2 < mv.size() ) && same_win( k , k2 ) ;
        ++k2 ) {
    hlo = std::min( hlo , mv[ k2 ].lo );
    hhi = std::max( hhi , mv[ k2 ].hi );
    }
   scr.win.clear();
   sliding_min_corr( scr , F , delta_ramp_up[ t ] , delta_ramp_down[ t ] ,
                     std::max( lo , hlo ) , std::min( hi , hhi ) , t ,
                     scr.win , acap , mv[ k ].win_up , mv[ k ].win_down );
   }
  const double l = std::max( lo , mv[ k ].lo );
  const double r = std::min( hi , mv[ k ].hi );
  for( const auto & pc : scr.win ) {
   const double pl = std::max( pc.left , l );
   const double pr = std::min( pc.right , r );
   if( ( pl < pr - 1e-15 ) || ( G.empty() && ( pl <= pr + 1e-12 ) ) )
    G.push_back( { pc.alfa , pc.beta , pc.gamma , pl , std::max( pl , pr ) } );
   }
  if( ! G.empty() )
   add_quadratic( G , quad_term[ t ] , linear_term[ t ] ,
                  const_term[ t ] + reactive_delta[ t ] + mv[ k ].cost );
  }
 }

/*--------------------------------------------------------------------------*/

// The single move of a thermal unit: the window of the scheduled move is the
// ramp of the step, which for the step t-1 -> t is indexed by t (the step
// from the initial state into t = 0 by 0).

void ThermalUnitDPSolverBase::on_moves( Index t , Index lab ,
                                        std::vector< OnMove > & mv ) const
{
 mv.push_back( { 0 , delta_ramp_up[ t ] , delta_ramp_down[ t ] , 0.0 ,
                 - TUEDPINF , TUEDPINF , 0 } );
 }

/*--------------------------------------------------------------------------*/

// The intervals of [ a , b ] (within the domains of both) where G + off <=
// F, up to a tolerance, in increasing order and merged when contiguous. On
// each segment on which both are a single quadratic piece the difference is
// a quadratic, whose sign changes at most at its two roots.

void ThermalUnitDPSolverBase::not_larger( const PQFun & F , const PQFun & G ,
                                         double a , double b ,
                                         std::vector< std::pair< double ,
                                                      double > > & out ,
                                         double off )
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
  const double dc = F[ i ].gamma - G[ j ].gamma - off;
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

 }  // end( ThermalUnitDPSolverBase::not_larger )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::build_reserve_discounts( void )
{
 // once per solve, the reserve term g^0_t( p ) of the capacity band of the
 // instants with no on predecessor, as convex piecewise-linear PQFuns: with
 // the interior cap max_power[ t ] and with the start-up cap bound_on[ t ];
 // each is empty where no reserve cost is negative
 eff_disc.resize( time_horizon );
 eff_disc_su.resize( time_horizon );
 for( Index t = 0 ; t < time_horizon ; ++t ) {
  eff_disc[ t ] = build_reserve_discount( t , max_power[ t ] );
  eff_disc_su[ t ] = build_reserve_discount( t , bound_on[ t ] );
  }
 f_rewarded = false;
 for( auto c : primary_reserve_cost )
  if( c < 0 )
   f_rewarded = true;
 for( auto c : secondary_reserve_cost )
  if( c < 0 )
   f_rewarded = true;

 }  // end( ThermalUnitDPSolverBase::build_reserve_discounts )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::shut_cap( Index k , ShutCap & sc ) const
{
 sc.lo = min_power[ k ];
 sc.hi = bound_down[ k + 1 ];
 const bool rew = ( k < eff_disc.size() ) && ( ! eff_disc[ k ].empty() );
 sc.cap_bites = rew && ( sc.hi < max_power[ k ] - 1e-12 );

 // the difference g_sd - g of two reserve terms, the one under the cap and
 // the one the state carries
 auto delta = [ & ]( PQFun d , const PQFun & g ) {
  PQFun neg = g;
  for( auto & pc : neg ) {
   pc.beta = - pc.beta;
   pc.gamma = - pc.gamma;
   }
  add_pwq( d , neg );
  return( d );
  };

 // a run of one instant opens and closes at k: its band, priced under
 // bound_on[ k ], is also capped by the shut-down cap
 sc.use_delta1 = rew && ( sc.hi < bound_on[ k ] - 1e-12 );
 sc.delta1.clear();
 if( sc.use_delta1 )
  sc.delta1 = delta( build_reserve_discount( k , sc.hi ) , eff_disc_su[ k ] );

 // at 0 there is no transition within the horizon: the cap bites only the
 // term of the instant, both terms being those of the move from
 // InitialPower for the run that continues from before the horizon (a
 // unit off before the horizon has no such run)
 sc.use_delta0 = sc.cap_bites && ( k == 0 ) && ( init_up_down_time > 0 );
 sc.delta0.clear();
 if( sc.use_delta0 )
  sc.delta0 = delta( initial_reserve_discount( sc.hi ) ,
                     initial_reserve_discount( max_power[ 0 ] ) );

 }  // end( ThermalUnitDPSolverBase::shut_cap )

/*--------------------------------------------------------------------------*/

std::pair< double , double > ThermalUnitDPSolverBase::read_capped(
 const PQFun & G , const PQFun & d , double lo , double hi )
{
 // G is first cut to [ lo , hi ] (a single point if that is all there is),
 // or a piece of G starting at hi, which d leaves untouched, would reach
 // the readout with the value of the uncapped band
 PQFun F;
 for( const auto & pc : G ) {
  const double l = std::max( pc.left , lo );
  const double r = std::min( pc.right , hi );
  if( ( l < r - 1e-15 ) || ( F.empty() && ( l <= r + 1e-12 ) ) )
   F.push_back( { pc.alfa , pc.beta , pc.gamma , l , std::max( l , r ) } );
  }
 add_pwq( F , d );
 return( min_over( F , lo , hi ) );

 }  // end( ThermalUnitDPSolverBase::read_capped )

/*--------------------------------------------------------------------------*/

std::pair< double , double > ThermalUnitDPSolverBase::shut_read_start(
 const ShutCap & sc , const PQFun & F ) const
{
 if( ! sc.use_delta1 )
  return( min_over( F , sc.lo , sc.hi ) );
 return( read_capped( F , sc.delta1 , sc.lo , sc.hi ) );

 }  // end( ThermalUnitDPSolverBase::shut_read_start )

/*--------------------------------------------------------------------------*/

std::pair< double , double > ThermalUnitDPSolverBase::shut_read_first(
 const ShutCap & sc , const PQFun & F ) const
{
 if( ! sc.use_delta0 )
  return( min_over( F , sc.lo , sc.hi ) );
 return( read_capped( F , sc.delta0 , sc.lo , sc.hi ) );

 }  // end( ThermalUnitDPSolverBase::shut_read_first )

/*--------------------------------------------------------------------------*/

std::pair< double , double > ThermalUnitDPSolverBase::shut_read_moved(
 Scratch & scr , const ShutCap & sc , Index k , const PQFun * Fk ,
 const PQFun & Fp ,
 const OnMove & mv , PQFun & tmp )
{
 if( ! sc.cap_bites )
  return( min_over( *Fk , sc.lo , sc.hi ) );

 const double mid = 0.5 * ( sc.lo + sc.hi );
 const double rr = std::min( sc.hi , mid );
 if( Fk && ( rr >= sc.lo - 1e-12 ) ) {
  const auto vp = min_over( *Fk , sc.lo , std::max( rr , sc.lo ) );
  if( ( vp.first < TUEDPINF ) &&
      ( ( sc.hi <= mid ) || ( vp.second < rr - 1e-9 ) ) )
   return( vp );
  }

 // the closing transition, redone under the cap (the cap of the band of
 // the instant being folded into the transition)
 if( ! move_step( scr , Fp , k , mv , sc.lo , sc.hi , sc.hi , tmp ) )
  return( std::make_pair( TUEDPINF , 0.0 ) );
 return( min_over( tmp , sc.lo , sc.hi ) );

 }  // end( ThermalUnitDPSolverBase::shut_read_moved )

/*--------------------------------------------------------------------------*/
/*------------------- THE SOLVER INTERFACE AND THE DATA --------------------*/
/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::set_Block( Block * block )
{
 if( block == f_Block )
  return;

 Solver::set_Block( block );

 if( block ) {
  // note that we do not use dynamic_cast<>, since we want to avoid that the
  // check succeeds for possible derived classes of the expected Block which
  // may have other features / constraints that the Solver does not know
  // about and therefore cannot properly handle. typeid() works in this case
  // since the Block is a polymorphic object, i.e., it has at least one
  // virtual method
  if( block_class() != typeid( *f_Block ) )
   throw( std::runtime_error( classname() + "::set_Block: the Block is not "
                              "of the class the Solver is for" ) );
  load_parameters();
  }

 }  // end( ThermalUnitDPSolverBase::set_Block )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::recover_schedule( std::vector< double > & p ,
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
 // given the active power P[i], in the band the DP priced [see
 // reserve_band()], or the recovered solution would disagree with the
 // reported optimal value; none where the unit is off
 for( Index i = 0 ; i < time_horizon ; ++i ) {
  const double H = ( built && U[ i ] ) ? reserve_band( i , P , U ) : 0.0;
  reserve_alloc_band( i , p[ i ] , H , pr[ i ] , sr[ i ] );
  }

 // reactive power variables (AC instances): q[t] in [ Qmin(t) , Qmax(t) ] is
 // separable from the DP; under a dualizing Solver it carries the linear
 // cost reactive_linear_term[t] and the optimal q*[t] is the box endpoint
 // minimising c*q (lower if c>0, upper if c<0, else feasible 0). This
 // matches the contribution the DP adds to the value.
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

 }  // end( ThermalUnitDPSolverBase::recover_schedule )

/*--------------------------------------------------------------------------*/

double ThermalUnitDPSolverBase::reserve_band( Index i ,
                                              const std::vector< double > & p ,
                                              const std::vector< bool > & u )
 const
{
 const bool is_su = ( i == 0 ) ? ( init_up_down_time <= 0 )
                               : ( ! u[ i - 1 ] );
 double cap = is_su ? double( bound_on[ i ] )       // start-up
                    : max_power[ i ];               // interior / on-to-end
 if( ( i + 1 < time_horizon ) && ( ! u[ i + 1 ] ) &&
     ( bound_down[ i + 1 ] < cap ) )
  cap = bound_down[ i + 1 ];                        // shut-down (off at i+1),
                                                    // also after a start-up
 // capacity band
 double H = std::min( p[ i ] - min_power[ i ] , cap - p[ i ] );
 if( i ? bool( u[ i - 1 ] ) : ( init_up_down_time > 0 ) ) {
  // interior transition, or the move from InitialPower at 0
  const double d = p[ i ] - ( i ? p[ i - 1 ] : initial_power );
  H = std::min( H , std::min( delta_ramp_up[ i ] - d ,
                              delta_ramp_down[ i ] + d ) );
  }
 return( std::max( H , 0.0 ) );

 }  // end( ThermalUnitDPSolverBase::reserve_band )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::get_var_solution( Configuration * solc )
{
 // lock the Block
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error(
   classname() + "::get_var_solution: unable to lock the Block." ) );

 // the lock is released however the method ends, a throw included
 WriteUnlock unlock{ owned ? nullptr : f_Block , f_id };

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
  for( Index i = 0 ; i < time_horizon ; ++i ) {
   com_it->set_value( u[ i ] );
   // no reduced cost known here [see ThermalUnitDPSolver]
   write_reduced_cost( *( com_it++ ) , 0 );
   }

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

 }  // end( ThermalUnitDPSolverBase::get_var_solution )

/*--------------------------------------------------------------------------*/

Solution * ThermalUnitDPSolverBase::get_Solution( Configuration * solc )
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

 }  // end( ThermalUnitDPSolverBase::get_Solution )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::load_fixings( void )
{
 f_has_fixings = f_must_build = f_no_build = false;
 f_fix_u.assign( time_horizon , -1 );
 f_fix_design = -1;

 // locking the Block
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->read_lock() ) )
  throw( std::runtime_error(
   classname() + "::load_fixings: unable to lock the Block." ) );
 // the read lock is released however the method ends, a throw included
 ReadUnlock unlock{ owned ? nullptr : f_Block };

 auto b = static_cast< ThermalUnitBlock * >( f_Block );

 load_extra_fixings();  // under the same read lock, before the commitment

 // commitment fixings, translated into the "first instant >= t fixed
 // OFF / ON" tables that the DP uses to prune the arcs or the states
 if( auto u = b->get_commitment( 0 ) ) {
  nxt_off.assign( time_horizon + 1 , time_horizon );
  nxt_on.assign( time_horizon + 1 , time_horizon );
  for( Index t = time_horizon ; t-- > 0 ; ) {
   nxt_off[ t ] = nxt_off[ t + 1 ];
   nxt_on[ t ] = nxt_on[ t + 1 ];
   if( u[ t ].is_fixed() ) {
    f_has_fixings = true;
    f_fix_u[ t ] = u[ t ].get_value() >= 0.5 ? 1 : 0;
    if( u[ t ].get_value() >= 0.5 ) {
     nxt_on[ t ] = t;
     f_must_build = true;  // an ON instant requires the unit to exist
     }
    else
     nxt_off[ t ] = t;
    }
   }
  }

 // the instants at which the rules of a derived unit need it on [see
 // forced_on()] are fixed ON as well
 for( Index t = time_horizon ; t-- > 0 ; )
  if( forced_on( t ) ) {
   if( nxt_on.size() != time_horizon + 1 ) {
    nxt_on.assign( time_horizon + 1 , time_horizon );
    nxt_off.assign( time_horizon + 1 , time_horizon );
    }
   for( Index s = t + 1 ; s-- > 0 ; )
    if( forced_on( s ) )
     nxt_on[ s ] = s;
    else
     if( nxt_on[ s ] != s )
      nxt_on[ s ] = nxt_on[ s + 1 ];
   f_has_fixings = f_must_build = true;
   break;
   }

 // the design variable can be fixed, too
 if( has_design ) {
  const auto & d = b->get_const_design();
  if( d.is_fixed() ) {
   f_fix_design = d.get_value() >= 0.5 ? 1 : 0;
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
  refuse_fixed( v , n , "load_fixings" , name , structural );
  };

 const bool init_on = init_up_down_time > 0;
 auto zero = []( double val ) { return( std::abs( val ) <= FixEps ); };
 auto never = []( Index , double ) { return( false ); };
 auto pre_horizon_zero = [ & ]( Index t , double val ) {
  return( ( ! init_on ) && ( t < t_init ) && zero( val ) );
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
	  return( init_on && ( k < min_down_time ) && zero( val ) ); } );
 refuse( b->get_shut_down() , nsd , "shut-down" ,
	 [ & ]( Index k , double val ) {
	  return( ( ! init_on ) && ( k < min_up_time ) && zero( val ) ); } );

 // nor can a fixing of a Variable of an extended formulation be honoured,
 // and ThermalUnitBlock makes none
 const auto ext = fixed_extended_variable();
 if( ! ext.empty() )
  throw( std::logic_error( classname() + "::load_fixings: fixed Variable "
			   "of the group " + ext + " not supported" ) );

 force_on_fixed_to_maximum();

 }  // end( ThermalUnitDPSolverBase::load_fixings )

/*--------------------------------------------------------------------------*/

void ThermalUnitDPSolverBase::process_modifications( void )
{
 bool reload = false;

 // the Modifications are processed by reading the new data in the Block,
 // hence under its read lock, released however the method ends; the reload
 // takes it again, which is allowed to the thread that has it
 Block * lb = ( f_Block && ( ! f_Block->is_owned_by( f_id ) ) ) ? f_Block
                                                               : nullptr;
 if( lb && ( ! lb->read_lock() ) )
  throw( std::runtime_error( classname() +
                             "::process_modifications: unable to lock the "
                             "Block." ) );
 ReadUnlock unlock{ lb };

 // processing the Modification is fast, so it is all done with v_mod under
 // the spinlock, which is released however the processing ends; if it
 // throws, v_mod is left as it is, and the next call processes it again
 {
  FlagLock lck( f_mod_lock );

  for( auto mod : v_mod )
   if( guts_of_process_modifications( mod.get() ) ) {
    reload = true;  // a reset must be done
    break;          // ignore all the remaining Modifications
    }

  v_mod.clear();  // all Modifications tackled, clear the list
  }

 if( reload )
  load_parameters();

 // Variable in the Objective of the unit other than its own, e.g., those
 // that a LagBFunction adds for a relaxed row, have no counterpart in the
 // data the DP reads, hence it could not price them: the DP refuses to run
 // as long as they are there, whether they came before or after the Solver
 // was registered, and runs again once they are removed
 auto b = static_cast< ThermalUnitBlock * >( f_Block );
 if( b && b->get_objective() ) {
  const auto of = static_cast< FRealObjective * >( b->get_objective()
                                                   )->get_function();
  if( of && ( of->get_num_active_var() != b->objective_size() ) )
   throw( std::logic_error( classname() + "::process_modifications: the "
                            "Objective of the unit has Variable that the "
                            "unit does not price; if they are Variable of "
                            "the unit, the Configuration of its Objective "
                            "puts them there (bits 0-1 the reserves, 2-4 "
                            "the rules of NuclearUnitBlock)" ) );
  }

 }  // end( ThermalUnitDPSolverBase::process_modifications )

/*--------------------------------------------------------------------------*/

bool ThermalUnitDPSolverBase::guts_of_process_modifications( const p_Mod mod )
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
     invalidate( eHistory );
     return( false );

    case( ThermalUnitBlockMod::eSetInitUD ):
     init_up_down_time = b->get_init_up_down_time();
     min_up_time = b->get_min_up_time();
     min_down_time = b->get_min_down_time();
     compute_t_init();
     load_start_up_tiers();   // their layers start at min_down_time
     invalidate( eHistory );
     return( false );

    case( ThermalUnitBlockMod::eSetAv ):
     return( true );  // the operational bounds are reloaded

    case( ThermalUnitBlockMod::eSetSUC ):
     startup_costs = b->get_start_up_cost();
     invalidate( eFixedCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetSUTC ):
     load_start_up_tiers();
     invalidate( eFixedCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetSDC ):
     shutdown_costs = b->get_shut_down_cost();
     invalidate( eFixedCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetLinT ):
     retrieve_term( linear_term , b->get_linear_term() );
     invalidate( eCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetQuadT ):
     retrieve_term( quad_term , b->get_quad_term() );
     invalidate( eCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetConstT ):
     retrieve_term( const_term , b->get_const_term() );
     invalidate( eFixedCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetPrSpResCost ):
     // a unit without the reserve has neither its rows nor its cost, as
     // when the data are loaded [see load_common_parameters()]
     if( b->has_primary_reserve() )
      primary_reserve_cost = b->get_primary_spinning_reserve_cost();
     invalidate( eCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetSecSpResCost ):
     // a unit without the reserve has neither its rows nor its cost, as
     // when the data are loaded [see load_common_parameters()]
     if( b->has_secondary_reserve() )
      secondary_reserve_cost = b->get_secondary_spinning_reserve_cost();
     invalidate( eCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetReactiveLinT ):
     // the reactive price feeds the off-box constant and, when the box is
     // commitment-gated, the per-on-period increment reactive_delta [see
     // fill_reactive_delta()], which is part of the fixed costs; a unit
     // without reactive power (no box) keeps it empty
     if( ! reactive_min.empty() ) {
      retrieve_term( reactive_linear_term , b->get_reactive_linear_term() );
      fill_reactive_delta();
      }
     invalidate( eFixedCosts );
     return( false );

    case( ThermalUnitBlockMod::eSetInvCost ): {
     // the cost of the design (investment) variable has (possibly) changed,
     // e.g. because a dualizing Solver pushed a multiplier into its
     // Objective coefficient. Refresh the copy from get_design_cost(); it
     // only enters the value of the schedule [see design_value()], which is
     // done again only when the cost actually changed, since this is issued
     // whenever the Objective is touched (the design index is always in
     // range)
     auto nc = b->get_design_cost();
     if( nc != design_cost ) {
      design_cost = nc;
      invalidate( eDesign );
      }
     return( false );
     }

    case( ThermalUnitBlockMod::eFixVars ):
    case( ThermalUnitBlockMod::eUnfixVars ):
     // the fixed status of some Variable changed: the DP is done again from
     // scratch, as it re-reads the fixings [see load_fixings()]
     invalidate( eHistory );
     return( false );

    }  // end( switch )

  return( true );

  }  // end( ThermalUnitBlockMod )

 // Variable added to (or removed from) the Objective by others leave the
 // data alone: process_modifications() refuses to run while they are there

 return( false );  // any other Modification: I assume it's harmless

 }  // end( ThermalUnitDPSolverBase::guts_of_process_modifications )

/*--------------------------------------------------------------------------*/
/*--------------- End File ThermalUnitDPSolverBase.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
