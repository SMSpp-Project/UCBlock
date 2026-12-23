/*--------------------------------------------------------------------------*/
/*---------------------------- File test.cpp -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of the UCBlock module on instances built in memory.
 *
 * The dynamic programming Solver of the module, i.e., ThermalUnitDPSolver
 * and ThermalUnitExtDPSolver on a ThermalUnitBlock and
 * NuclearUnitExtDPSolver on a NuclearUnitBlock, are compared with each other
 * and with a brute force that enumerates the commitment and runs a dynamic
 * programming over the integer power levels. With linear costs and integer
 * data the vertices of the economic dispatch of a fixed commitment are
 * integer (its rows are differences of two consecutive powers), hence the
 * brute force is exact there; with quadratic costs it only bounds the
 * optimum from above, and the optimum of a few small cases is known in
 * closed form. The instances cover the horizon of one instant, the minimum
 * up and down times that the initial state or the end of the horizon cuts,
 * the ramps with the limits of the start-up and of the shut-down, the
 * commitment fixed ON or OFF in some instants (infeasibility included), the
 * number of copies, and the operating rules of a nuclear unit that modulates.
 * The design variable of a unit with an InvestmentCost is checked against
 * the optimum of the same unit without it, by every variant of the DP
 * Solver in TUDPBSCfg.txt and by a :MILPSolver [see test_DP_design()].
 *
 * Then every UnitBlock and NetworkBlock of the module, and a UCBlock with
 * no unit or with one unit of each kind on two nodes, is written in a
 * netCDF group, read back, written again and read back again: the two
 * groups written by the Block have to coincide, and the data read have to
 * be those written, with the degenerate cases of a single instant and of
 * the optional data left out.
 *
 * Finally the setters of the data of a ThermalUnitBlock and of a UCBlock
 * are called with a FakeSolver attached, which has to receive the
 * physical Modification, while the abstract representation has to follow
 * the change, the number of copies included; the DP Solver attached to the
 * unit has to follow it, too.
 *
 * The linking rows of a UCBlock are checked on two nodes: the zones of the
 * reserves (a node in no zone with one zone or with several, the zone
 * vector absent, the scaling of a unit in no zone), the constant terms of
 * the NetworkBlock (that of a group prevails, the bus case keeps them), and
 * the sign of the dual values of the node injection, reserve, inertia and
 * pollutant rows on instances whose duals are known.
 *
 * The changes of MaxPower, Availability, InitialPower and InitUpDownTime of
 * a ThermalUnitBlock and of a NuclearUnitBlock after the generation of the
 * abstract representation are compared, in every formulation, with the
 * unit read afresh from the changed data [see test_power_limits.cpp]: the
 * model that a :MILPSolver writes, row group by row group, and the values
 * of the :MILPSolver and of the dynamic programming Solver. By default the
 * reduced matrix of that test is run; with the option --power-limits the
 * tester runs only that test, the further options going to it (--full for
 * the whole matrix, see test_power_limits()).
 *
 * The test needs nothing but the core SMS++, so that the CI of UCBlock
 * builds this module alone; the signs of the duals and the test of the
 * power limits need a :MILPSolver in the factory, and are skipped when the
 * build has none. The netCDF groups are written in a dataset in memory, and
 * the test of the power limits writes the models in files of the working
 * directory, which it removes unless a case fails.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <memory>
#include <numbers>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

#include <netcdf>

#include "BatteryUnitBlock.h"
#include "ConversionUnitBlock.h"
#include "DCNetworkBlock.h"
#include "ACNetworkBlock.h"
#include "DesignNetworkBlock.h"
#include "BlockSolverConfig.h"
#include "CDASolver.h"
#include "ECNetworkBlock.h"
#include "FakeSolver.h"
#include "FRealObjective.h"
#include "DQuadFunction.h"
#include "HydroSystemUnitBlock.h"
#include "HydroUnitBlock.h"
#include "IntermittentUnitBlock.h"
#include "LinearFunction.h"
#include "SMSnetCDF.h"
#include "NuclearUnitBlock.h"
#include "NuclearUnitDPSolver.h"
#include "NuclearUnitExtDPSolver.h"
#include "SlackUnitBlock.h"
#include "ThermalUnitBlock.h"
#include "ThermalUnitDPSolver.h"
#include "ThermalUnitExtDPSolver.h"
#include "UCBlock.h"

// where the configuration files of test_power_limits() are
#ifndef UCBLOCK_TEST_DIR
#define UCBLOCK_TEST_DIR "."
#endif

// the changes of the power limits after the generation, compared with the
// unit read afresh [see test_power_limits.cpp]: the number of failed cases
int test_power_limits( const std::string & dir ,
                       const std::vector< std::string > & args );

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = Block::Index;
using Range = Block::Range;
using Subset = Block::Subset;
using sp_Mod = std::shared_ptr< Modification >;

/*--------------------------------------------------------------------------*/
/*-------------------------------- GLOBALS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static int failures = 0;  // number of failed checks

static const double INF = Inf< double >();

static int NCID = -1;  // the netCDF dataset in memory the groups go in

static unsigned int n_groups = 0;  // groups written so far

static std::mt19937 rg( 20260926 );  // fixed seed

static const std::vector< std::string > THERMAL_DP = {
 "ThermalUnitDPSolver" , "ThermalUnitExtDPSolver" ,
 "ThermalUnitExtDPSolver TUEDPCfg-w0.txt" };

// the DP Solvers of a NuclearUnitBlock, each as the name of the Solver
// followed, after a space, by the file of its ComputeConfig, if any [see
// new_DP()]: NUDPCfg-k.txt has the economic dispatches run by k threads on
// every horizon, TUDPCfg-b1.txt and NUDPCfg-b2.txt the search of the graph
// by the bounds in topological order and best first, NUDPCfg-b2-8.txt the
// latter by the batch A* on 8 threads; TUEDPCfg-w0.txt has the run-length
// DP build its cost-to-go at once, also in THERMAL_DP
static const std::vector< std::string > NUCLEAR_DP = {
 "NuclearUnitExtDPSolver" , "NuclearUnitDPSolver" ,
 "NuclearUnitDPSolver NUDPCfg-1.txt" , "NuclearUnitDPSolver NUDPCfg-2.txt" ,
 "NuclearUnitDPSolver NUDPCfg-8.txt" , "NuclearUnitDPSolver TUDPCfg-b1.txt" ,
 "NuclearUnitDPSolver NUDPCfg-b2.txt" ,
 "NuclearUnitDPSolver NUDPCfg-b2-8.txt" ,
 "NuclearUnitExtDPSolver TUEDPCfg-w0.txt" };

/*--------------------------------------------------------------------------*/
/// the Configuration in the file name of the directory of the test files
/// (UCBLOCK_TEST_DIR), nullptr if it cannot be read

static Configuration * read_test_cfg( const std::string & name )
{
 auto prefix = Configuration::get_filename_prefix();
 Configuration::set_filename_prefix( std::string( UCBLOCK_TEST_DIR ) + "/" );
 Configuration * c = nullptr;
 try {
  c = Configuration::deserialize( name );
  }
 catch( std::exception & e ) {
  std::cout << "cannot read " << name << ": " << e.what() << std::endl;
  }
 Configuration::set_filename_prefix( std::move( prefix ) );
 return( c );
 }

/*--------------------------------------------------------------------------*/
/// a new Solver by its name, e.g., in THERMAL_DP or in NUCLEAR_DP: the
/// Solver of the factory, with the ComputeConfig of the file after the space

static Solver * new_DP( const std::string & name )
{
 const auto cut = name.find( ' ' );
 auto slv = Solver::new_Solver( name.substr( 0 , cut ) );
 if( slv && ( cut != std::string::npos ) ) {
  const auto file = name.substr( cut + 1 );
  auto cc = dynamic_cast< ComputeConfig * >( read_test_cfg( file ) );
  if( ! cc ) {
   delete slv;
   throw( std::logic_error( "new_DP: " + file + " is not a ComputeConfig" ) );
   }
  slv->set_ComputeConfig( cc );
  delete cc;
  }
 return( slv );
 }

/*--------------------------------------------------------------------------*/
/// the Solver sname of the factory, with the ComputeConfig of the file cfg
/// of the tests (by default MILPCfg-quiet.txt, which silences its log),
/// registered to the Block b, which the caller unregisters [see new_DP()]

static Solver * attach_cfg( Block * b , const std::string & sname ,
                            const std::string & cfg = "MILPCfg-quiet.txt" )
{
 auto slv = new_DP( sname + " " + cfg );
 if( slv )
  b->register_Solver( slv );
 return( slv );
 }

/*--------------------------------------------------------------------------*/
/// a FakeSolver that takes the weights of the units
/** The FakeSolver of the core handles no weight, so that the refusal of a
 * change can be checked with it; the units of these tests are replicated
 * with it attached, and it only records the Modification. */

class WeightFakeSolver : public FakeSolver {
 public:

 [[nodiscard]] bool handles_weight_change( void ) const override {
  return( true );
  }

 [[nodiscard]] bool handles_constraints_weight( void ) const override {
  return( true );
  }
 };

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/

static bool close( double a , double b , double eps = 1e-6 )
{
 if( ( a == INF ) || ( b == INF ) )
  return( a == b );
 return( std::abs( a - b ) <= eps * std::max( 1.0 , std::abs( b ) ) );
 }

/*--------------------------------------------------------------------------*/

static std::string str( double v )
{
 std::ostringstream s;
 s << v;
 return( s.str() );
 }

/*--------------------------------------------------------------------------*/
/// a new group, with a name never used before, in the netCDF dataset in
/// memory; if fresh, the dataset is a new one, the groups of the previous
/// one being no longer usable (a dataset that holds all the groups of the
/// test gets slower and slower to write)

static netCDF::NcGroup new_group( const std::string & prefix ,
				  bool fresh = false )
{
 if( fresh || ( NCID < 0 ) ) {
  if( NCID >= 0 )
   nc_close( NCID );
  if( nc_create( "unit_test.nc4" , NC_DISKLESS | NC_NETCDF4 | NC_CLOBBER ,
		 & NCID ) != NC_NOERR )
   throw( std::runtime_error( "new_group: cannot create a netCDF dataset "
			      "in memory" ) );
  }
 return( netCDF::NcGroup( NCID ).addGroup( prefix + "_" +
					   std::to_string( n_groups++ ) ) );
 }

/*--------------------------------------------------------------------------*/

static int rnd( int lo , int hi )
{
 return( std::uniform_int_distribution< int >( lo , hi )( rg ) );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ WRITING THE NETCDF GROUPS -----------------------*/
/*--------------------------------------------------------------------------*/

static void put( netCDF::NcGroup & g , const std::string & n , double v )
{
 g.addVar( n , netCDF::NcDouble() ).putVar( & v );
 }

static void put_int( netCDF::NcGroup & g , const std::string & n , int v )
{
 g.addVar( n , netCDF::NcInt() ).putVar( & v );
 }

static void put_uint( netCDF::NcGroup & g , const std::string & n ,
		      unsigned int v )
{
 g.addVar( n , netCDF::NcUint() ).putVar( & v );
 }

static void put( netCDF::NcGroup & g , const std::string & n ,
		 const netCDF::NcDim & d , const std::vector< double > & v )
{
 g.addVar( n , netCDF::NcDouble() , d ).putVar( v.data() );
 }

static void put( netCDF::NcGroup & g , const std::string & n ,
		 const std::vector< netCDF::NcDim > & d ,
		 const std::vector< double > & v )
{
 g.addVar( n , netCDF::NcDouble() , d ).putVar( v.data() );
 }

static void put_int( netCDF::NcGroup & g , const std::string & n ,
		     const netCDF::NcDim & d , const std::vector< int > & v )
{
 g.addVar( n , netCDF::NcInt() , d ).putVar( v.data() );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- THE DATA OF A (NUCLEAR) THERMAL UNIT ----------------*/
/*--------------------------------------------------------------------------*/
/* The data of a ThermalUnitBlock, or of a NuclearUnitBlock, as the test
 * writes it. Bounds, ramps and limits are the same at every instant, since
 * the ramps and the limits are indexed differently by the two sides of a
 * step and the test only relies on what the documentation says; the costs
 * change with the instant. An empty cost vector is not written. */

struct TUData {
 Index T = 1;                 // time horizon
 double minP = 1;             // minimum power
 double maxP = 10;            // maximum power
 double ru = 10;              // ramp-up
 double rd = 10;              // ramp-down
 double su = 10;              // start-up limit
 double sd = 10;              // shut-down limit
 double initP = 0;            // initial power, if on before the horizon
 int initUD = -1;             // initial up (> 0) or down (<= 0) time
 unsigned int minUp = 1;      // minimum up time
 unsigned int minDown = 1;    // minimum down time
 std::vector< double > lin;   // linear term
 std::vector< double > quad;  // quadratic term
 std::vector< double > cnst;  // constant term
 std::vector< double > suc;   // start-up cost
 std::vector< unsigned int > tierL;  // StartUpTierDelay, none if empty
 std::vector< double > tierK;        // StartUpTierCost
 std::vector< double > sdc;   // shut-down cost
 double scale = 1;            // number of copies
 double inv = 0;              // InvestmentCost, 0 = no design variable
 std::vector< double > prho;  // PrimaryRho
 std::vector< double > srho;  // SecondaryRho
 std::vector< double > prc;   // PrimarySpinningReserveCost
 std::vector< double > src;   // SecondarySpinningReserveCost
 // the operating rules of a nuclear unit, used only if nuclear
 bool nuclear = false;
 unsigned int modT = 2;       // ModulationTime
 unsigned int initMod = 2;    // InitModulation
 double mru = 0;              // ModulationDeltaRampUp
 double mrd = 0;              // ModulationDeltaRampDown
 std::vector< double > bands; // PowerBands, the two breakpoints, if any
 };

/*--------------------------------------------------------------------------*/

static double at( const std::vector< double > & v , Index t )
{
 return( v.empty() ? 0 : v[ t ] );
 }

/*--------------------------------------------------------------------------*/

static void write_TU( netCDF::NcGroup g , const TUData & d )
{
 g.putAtt( "type" , d.nuclear ? "NuclearUnitBlock" : "ThermalUnitBlock" );
 g.addDim( "TimeHorizon" , d.T );
 auto NI = g.addDim( "NumberIntervals" , d.T );
 auto cst = [ & ]( double v ) { return( std::vector< double >( d.T , v ) ); };

 put( g , "MinPower" , NI , cst( d.minP ) );
 put( g , "MaxPower" , NI , cst( d.maxP ) );
 put( g , "DeltaRampUp" , NI , cst( d.ru ) );
 put( g , "DeltaRampDown" , NI , cst( d.rd ) );
 put( g , "StartUpLimit" , NI , cst( d.su ) );
 put( g , "ShutDownLimit" , NI , cst( d.sd ) );
 if( ! d.lin.empty() )
  put( g , "LinearTerm" , NI , d.lin );
 if( ! d.quad.empty() )
  put( g , "QuadTerm" , NI , d.quad );
 if( ! d.cnst.empty() )
  put( g , "ConstTerm" , NI , d.cnst );
 if( ! d.suc.empty() )
  put( g , "StartUpCost" , NI , d.suc );
 if( ! d.sdc.empty() )
  put( g , "ShutDownCost" , NI , d.sdc );
 if( ! d.tierL.empty() ) {
  auto ns = g.addDim( "NumberStartUpTiers" , d.tierL.size() );
  g.addVar( "StartUpTierDelay" , netCDF::NcUint() , ns ).putVar(
                                                          d.tierL.data() );
  put( g , "StartUpTierCost" , ns , d.tierK );
  }
 if( ! d.prho.empty() )
  put( g , "PrimaryRho" , NI , d.prho );
 if( ! d.srho.empty() )
  put( g , "SecondaryRho" , NI , d.srho );
 if( ! d.prc.empty() )
  put( g , "PrimarySpinningReserveCost" , NI , d.prc );
 if( ! d.src.empty() )
  put( g , "SecondarySpinningReserveCost" , NI , d.src );
 if( d.initUD > 0 )
  put( g , "InitialPower" , d.initP );
 put_int( g , "InitUpDownTime" , d.initUD );
 put_uint( g , "MinUpTime" , d.minUp );
 put_uint( g , "MinDownTime" , d.minDown );
 if( d.scale != 1 )
  put( g , "Scale" , d.scale );
 if( d.inv != 0 )
  put( g , "InvestmentCost" , d.inv );

 if( d.nuclear ) {
  put_uint( g , "ModulationTime" , d.modT );
  put_uint( g , "InitModulation" , d.initMod );
  put( g , "ModulationDeltaRampUp" , NI , cst( d.mru ) );
  put( g , "ModulationDeltaRampDown" , NI , cst( d.mrd ) );
  if( ! d.bands.empty() )
   put( g , "PowerBands" , g.addDim( "NumberPowerBands" , 2 ) , d.bands );
  }
 }

/*--------------------------------------------------------------------------*/
/// a ThermalUnitBlock (or NuclearUnitBlock) with the data d, read from netCDF

static ThermalUnitBlock * new_TU( const TUData & d )
{
 auto g = new_group( "TU" , true );
 write_TU( g , d );
 auto b = Block::new_Block( g );
 auto tub = dynamic_cast< ThermalUnitBlock * >( b );
 if( ! tub )
  throw( std::logic_error( "new_TU: the ThermalUnitBlock was not built" ) );
 return( tub );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ BRUTE FORCE -------------------------------*/
/*--------------------------------------------------------------------------*/
/* The optimum of the unit over the integer power levels: every commitment
 * that respects the minimum up and down times (with the state before the
 * horizon, and a run that the end of the horizon cuts being allowed) and
 * the fixings in fix[] (-1 free, 0 OFF, 1 ON) is enumerated, and for each
 * a dynamic programming over the power (and over the lockout of the
 * modulation of a nuclear unit, see NuclearUnitExtDPSolver.h) finds the
 * cheapest dispatch. The steps are
 *
 * - ON -> ON: the power moves within the ramps; for a nuclear unit within
 *   the modulation ramps (and the ramps), or, if the lockout is 0, within
 *   the ramps by a modulation that sets the lockout to ModulationTime - 1;
 *
 * - OFF -> ON: the power is at most the start-up limit, and the start-up
 *   pays the tier of the number of instants off before it;
 *
 * - ON -> OFF: the power before is at most the shut-down limit;
 *
 * and each of them but a modulation decreases the lockout by one. Returns
 * +INF if nothing is feasible. Exact for linear costs and integer data. */

static double brute_force( const TUData & d , const std::vector< int > & fix )
{
 const int P = int( d.maxP );
 const int L = d.nuclear ? int( d.modT ) : 1;
 const int l0 = d.nuclear ? std::max( int( d.modT ) - int( d.initMod ) , 0 )
                          : 0;
 const bool on0 = d.initUD > 0;
 const int run0 = std::abs( d.initUD );
 const int up = std::max( 1u , d.minUp );
 const int down = std::max( 1u , d.minDown );
 const int nru = d.nuclear ? int( std::min( d.ru , d.mru ) ) : int( d.ru );
 const int nrd = d.nuclear ? int( std::min( d.rd , d.mrd ) ) : int( d.rd );

 auto cost_on = [ & ]( Index t , int p ) {
  return( at( d.cnst , t ) + at( d.lin , t ) * p +
	  at( d.quad , t ) * p * p );
  };

 // the cost of the start-up tier after off instants off
 auto tier = [ & ]( int off ) {
  if( d.tierK.empty() )
   return( 0.0 );
  std::size_t s = 0;
  while( ( s + 1 < d.tierL.size() ) && ( int( d.tierL[ s + 1 ] ) <= off ) )
   ++s;
  return( d.tierK[ s ] );
  };
 std::vector< double > sut( d.T , 0 );

 double best = INF;
 const Index T = d.T;
 std::vector< double > f( ( P + 1 ) * L ) , g( ( P + 1 ) * L );
 auto id = [ L ]( int p , int l ) { return( p * L + l ); };

 for( unsigned long mask = 0 ; mask < ( 1ul << T ) ; ++mask ) {
  // the commitment, the fixings and the minimum up and down times
  bool ok = true;
  bool prev = on0;
  int run = run0;
  for( Index t = 0 ; ok && ( t < T ) ; ++t ) {
   const bool u = ( mask >> t ) & 1;
   if( ( fix[ t ] >= 0 ) && ( fix[ t ] != int( u ) ) )
    ok = false;
   else
    if( u != prev ) {
     if( prev ? ( run < up ) : ( run < down ) )
      ok = false;
     prev = u;
     run = 1;
     }
    else
     ++run;
   }
  if( ! ok )
   continue;

  // the tier of each start-up
  {
   bool pv = on0;
   int off = on0 ? 0 : run0;
   for( Index t = 0 ; t < T ; ++t ) {
    const bool u = ( mask >> t ) & 1;
    sut[ t ] = ( u && ( ! pv ) ) ? tier( off ) : 0;
    if( ! u )
     off = pv ? 1 : off + 1;
    pv = u;
    }
   }

  // the dispatch
  std::fill( f.begin() , f.end() , INF );
  f[ id( on0 ? int( d.initP ) : 0 , l0 ) ] = 0;
  prev = on0;
  for( Index t = 0 ; t < T ; ++t ) {
   const bool u = ( mask >> t ) & 1;
   std::fill( g.begin() , g.end() , INF );
   for( int q = 0 ; q <= P ; ++q )
    for( int l = 0 ; l < L ; ++l ) {
     const double fq = f[ id( q , l ) ];
     if( fq == INF )
      continue;
     const int ld = std::max( l - 1 , 0 );
     auto relax = [ & ]( int p , int nl , double c ) {
      if( fq + c < g[ id( p , nl ) ] )
       g[ id( p , nl ) ] = fq + c;
      };
     if( ! u ) {
      if( ! prev )
       relax( 0 , ld , 0 );
      else
       if( q <= d.sd )
	relax( 0 , ld , at( d.sdc , t ) );
      continue;
      }
     for( int p = int( d.minP ) ; p <= P ; ++p ) {
      if( ! prev ) {
       if( p <= d.su )
	relax( p , ld , cost_on( t , p ) + at( d.suc , t ) + sut[ t ] );
       continue;
       }
      if( ( p - q <= nru ) && ( q - p <= nrd ) )
       relax( p , ld , cost_on( t , p ) );
      else
       if( d.nuclear && ( l == 0 ) && ( p - q <= d.ru ) && ( q - p <= d.rd ) )
	relax( p , L - 1 , cost_on( t , p ) );
      }
     }
   std::swap( f , g );
   prev = u;
   }
  for( auto v : f )
   best = std::min( best , v );
  }

 return( best );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- RUNNING THE DP SOLVERS -------------------------*/
/*--------------------------------------------------------------------------*/
/* Solves the unit with the given Solver, attached for the occasion, and
 * checks that it gives the expected value (+INF = infeasible), that its
 * lower and upper bounds coincide and that the schedule of its Solution is
 * feasible for the unit. If the unit has its abstract representation, the
 * schedule is also written in the Variable, where it has to satisfy every
 * Constraint and to cost what the Solver says. check_solved() does it with
 * a Solver already registered to the unit, which it leaves there, and
 * tells whether the Solver has found a schedule. */

static bool check_solved( ThermalUnitBlock * tub , Solver * slv ,
			  double expected , const std::string & who )
{
 int status;
 try {
  status = slv->compute();
  }
 catch( std::exception & e ) {
  check( false , who + ": compute() throws " + e.what() );
  return( false );
  }

 if( expected == INF ) {
  check( status == Solver::kInfeasible ,
	 who + ": infeasible expected, status " + std::to_string( status ) );
  return( false );
  }

 check( status == Solver::kOK , who + ": status " + std::to_string( status ) );
 const double ub = slv->get_ub();
 check( close( ub , expected ) ,
	who + ": value " + str( ub ) + " instead of " + str( expected ) );
 check( close( slv->get_lb() , ub ) , who + ": lb differs from ub" );

 if( slv->has_var_solution() ) {
  SimpleConfiguration< double > tol( 1e-7 );
  // a unit whose schedule does not answer for it is checked through the
  // Variable, which have to be there
  if( tub->is_sol_feasible_physical() || tub->get_commitment( 0 ) ) {
   auto sol = slv->get_Solution();
   check( sol && tub->is_sol_feasible( sol , & tol ) ,
	  who + ": the schedule of the Solution is not feasible" );
   delete sol;
   }

  if( tub->get_commitment( 0 ) && tub->get_objective() ) {
   slv->get_var_solution();
   check( tub->is_feasible( true , & tol ) ,
	  who + ": the schedule in the Variable is not feasible" );
   auto obj = static_cast< FRealObjective * >( tub->get_objective() );
   obj->compute();
   check( close( obj->value() , ub ) ,
	  who + ": the Objective values the schedule " +
	  str( obj->value() ) + " instead of " + str( ub ) );
   }
  }
 return( status == Solver::kOK );
 }

/*--------------------------------------------------------------------------*/

static void check_DP( ThermalUnitBlock * tub , const std::string & sname ,
		      double expected , const std::string & what )
{
 const auto who = what + ", " + sname;
 auto slv = new_DP( sname );
 if( ! slv ) {
  check( false , who + ": the Solver is not in the factory" );
  return;
  }
 tub->register_Solver( slv );
 check_solved( tub , slv , expected , who );
 tub->unregister_Solver( slv , true );
 }

/*--------------------------------------------------------------------------*/
/// every DP Solver of the unit against the expected value

static void check_all_DP( ThermalUnitBlock * tub , double expected ,
			  const std::string & what )
{
 for( const auto & s : dynamic_cast< NuclearUnitBlock * >( tub ) ? NUCLEAR_DP
                                                           : THERMAL_DP )
  check_DP( tub , s , expected , what );
 }

/*--------------------------------------------------------------------------*/
/// the unit with its abstract representation, the default T formulation

static void generate_all( Block * b )
{
 b->generate_abstract_variables();
 b->generate_abstract_constraints();
 b->generate_objective();
 }

/*--------------------------------------------------------------------------*/
/*------------------------------ DP: KNOWN CASES ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a horizon of one instant, linear and quadratic cost

static void test_DP_one_instant( void )
{
 TUData d;  // off since long, starts if it pays
 d.initUD = -3;
 d.lin = { -2 };
 d.cnst = { 3 };
 d.suc = { 4 };
 // on at p = 10: 4 + 3 - 20 = -13
 auto tub = new_TU( d );
 check_all_DP( tub , -13 , "one instant, linear" );
 delete tub;

 d.quad = { 1 };
 d.lin = { -8 };
 // on at p = 4: 4 + 3 + 16 - 32 = -9
 tub = new_TU( d );
 check_all_DP( tub , -9 , "one instant, quadratic" );
 delete tub;

 d.cnst = { 20 };  // now starting does not pay
 tub = new_TU( d );
 check_all_DP( tub , 0 , "one instant, stays off" );
 delete tub;

 d.initUD = 1;  // on before, the minimum up time keeps it on
 d.initP = 4;
 d.minUp = 3;
 d.quad.clear();
 d.lin = { 5 };
 d.cnst = { 1 };
 d.rd = 1;
 // p >= 3 by the ramp-down: 1 + 15
 tub = new_TU( d );
 check_all_DP( tub , 16 , "one instant, kept on by the minimum up time" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/// ramps binding a quadratic cost, and the copies of the unit

static void test_DP_ramps( void )
{
 TUData d;  // on since long at 2, can move by 1 per instant
 d.T = 2;
 d.initUD = 5;
 d.initP = 2;
 d.ru = d.rd = 1;
 d.quad = { 1 , 1 };
 d.lin = { -12 , -12 };
 // p = 3 , 4: ( 9 - 36 ) + ( 16 - 48 ) = -59, better than shutting down at
 // 0 and restarting at 1 at p = 6 (-36)
 auto tub = new_TU( d );
 check_all_DP( tub , -59 , "ramps" );
 delete tub;

 // the DP solves one copy, whatever the number of copies, which is the
 // weight that a Solver of a Block holding the unit applies
 d.scale = 3;
 tub = new_TU( d );
 check_all_DP( tub , -59 , "ramps, 3 copies" );
 delete tub;

 d.scale = 0;
 tub = new_TU( d );
 check_all_DP( tub , -59 , "ramps, 0 copies" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/// the minimum down time cut by the initial state, the minimum up time cut
/// by the end of the horizon

static void test_DP_boundary( void )
{
 TUData d;  // off since 1 instant, has to stay off for 2 more
 d.T = 3;
 d.maxP = d.su = d.sd = d.ru = d.rd = 5;
 d.initUD = -1;
 d.minDown = 3;
 d.minUp = 3;
 d.lin = { -10 , -10 , -10 };
 // on at t = 2 only, which the minimum up time allows at the end: -50
 auto tub = new_TU( d );
 check_all_DP( tub , -50 , "minimum down time from the initial state" );
 delete tub;

 d.initUD = 0;  // shut down right at the end of -1: off at all the 3
 tub = new_TU( d );
 check_all_DP( tub , 0 , "just shut down" );
 delete tub;

 d.initUD = -3;  // free at once
 tub = new_TU( d );
 check_all_DP( tub , -150 , "free at once" );
 delete tub;

 d.initUD = 5;  // on at 5, cannot shut down at 0 above the limit
 d.initP = 5;
 d.sd = 2;
 d.rd = 1;
 d.lin = { 10 , 10 , 10 };
 // shutting down at t needs the power at t - 1 within the limit 2, which
 // the ramp-down reaches only at 2: on at 4 , 3 , 2, i.e. 90
 tub = new_TU( d );
 check_all_DP( tub , 90 , "shut-down trajectory" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- DP: RANDOM CASES ----------------------------*/
/*--------------------------------------------------------------------------*/

static TUData random_TU( bool quadratic )
{
 TUData d;
 d.T = rnd( 1 , 6 );
 d.minP = rnd( 1 , 3 );
 d.maxP = d.minP + rnd( 1 , 8 );
 d.ru = rnd( 1 , int( d.maxP ) );
 d.rd = rnd( 1 , int( d.maxP ) );
 d.su = rnd( int( d.minP ) , int( d.maxP ) );
 d.sd = rnd( int( d.minP ) , int( d.maxP ) );
 d.initUD = rnd( -6 , 6 );
 if( d.initUD > 0 )
  d.initP = rnd( int( d.minP ) , int( d.maxP ) );
 // also longer than the horizon, see test_DP_clamped_min_up_down()
 d.minUp = rnd( 1 , 9 );
 d.minDown = rnd( 1 , 9 );
 d.lin.resize( d.T );
 d.cnst.resize( d.T );
 d.suc.resize( d.T );
 for( Index t = 0 ; t < d.T ; ++t ) {
  d.lin[ t ] = rnd( -6 , 3 );
  d.cnst[ t ] = rnd( 0 , 6 );
  d.suc[ t ] = rnd( 0 , 8 );
  }
 if( rnd( 0 , 1 ) ) {
  d.sdc.resize( d.T );
  for( auto & c : d.sdc )
   c = rnd( 0 , 3 );
  }
 if( quadratic ) {
  d.quad.resize( d.T );
  for( auto & q : d.quad )
   q = rnd( 0 , 4 ) * 0.25;
  }
 return( d );
 }

/*--------------------------------------------------------------------------*/

static std::string describe( const TUData & d )
{
 std::ostringstream s;
 s << "T " << d.T << " P [" << d.minP << "," << d.maxP << "] ramps "
   << d.ru << "/" << d.rd << " limits " << d.su << "/" << d.sd
   << " init " << d.initUD << "@" << d.initP << " up/down " << d.minUp
   << "/" << d.minDown;
 if( d.nuclear )
  s << " modT " << d.modT << " initMod " << d.initMod << " mramps "
    << d.mru << "/" << d.mrd;
 return( s.str() );
 }

/*--------------------------------------------------------------------------*/
/// the two thermal DP Solvers against the brute force, linear costs

static void test_DP_random_linear( void )
{
 for( int i = 0 ; i < 150 ; ++i ) {
  auto d = random_TU( false );
  auto tub = new_TU( d );
  const auto bf = brute_force( d , std::vector< int >( d.T , -1 ) );
  check_all_DP( tub , bf , "random linear " + std::to_string( i ) + " (" +
		describe( d ) + ")" );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/// the two thermal DP Solvers against each other, quadratic costs

static void test_DP_random_quadratic( void )
{
 for( int i = 0 ; i < 100 ; ++i ) {
  auto d = random_TU( true );
  auto tub = new_TU( d );
  const auto what = "random quadratic " + std::to_string( i ) + " (" +
                    describe( d ) + ")";
  std::vector< double > val;
  for( const auto & s : THERMAL_DP ) {
   auto slv = new_DP( s );
   tub->register_Solver( slv );
   const int status = slv->compute();
   val.push_back( status == Solver::kOK ? slv->get_ub() : INF );
   tub->unregister_Solver( slv , true );
   }
  check( close( val[ 0 ] , val[ 1 ] ) ,
	 what + ": " + str( val[ 0 ] ) + " vs " + str( val[ 1 ] ) );
  // the integer powers are a restriction
  const auto bf = brute_force( d , std::vector< int >( d.T , -1 ) );
  check( val[ 1 ] <= bf + 1e-6 ,
	 what + ": " + str( val[ 1 ] ) + " above the integer " + str( bf ) );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/// the pool of the eps-optimal schedules of ThermalUnitDPSolver, with the
/// ComputeConfig of TUDPCfg-pool.txt and TUDPCfg-pool-opt.txt: each is
/// feasible, its value is that of the Objective, the values do not
/// decrease from the optimal one, the commitments are all different, none
/// is worse than the tolerance, and compute() goes back to the optimum

static void test_DP_pool( void )
{
 for( int i = 0 ; i < 60 ; ++i ) {
  auto d = random_TU( i % 2 );
  auto tub = new_TU( d );
  generate_all( tub );
  const auto what = "pool " + std::to_string( i ) + " (" + describe( d ) +
                    ")";
  auto slv = Solver::new_Solver( "ThermalUnitDPSolver" );
  tub->register_Solver( slv );
  auto obj = static_cast< FRealObjective * >( tub->get_objective() );
  SimpleConfiguration< double > tol( 1e-7 );
  // all the schedules up to intMaxSol, then the optimal ones only
  for( const auto & [ file , eps ] :
        { std::pair< std::string , double >( "TUDPCfg-pool.txt" , 1e+30 ) ,
          std::pair< std::string , double >( "TUDPCfg-pool-opt.txt" , 0 ) } ) {
   auto cc = dynamic_cast< ComputeConfig * >( read_test_cfg( file ) );
   check( cc != nullptr , what + ": " + file + " is not a ComputeConfig" );
   if( ! cc )
    break;
   slv->set_ComputeConfig( cc );
   delete cc;
   if( slv->compute() != Solver::kOK ) {
    check( brute_force( d , std::vector< int >( d.T , -1 ) ) == INF ,
	   what + ": no schedule" );
    break;
    }
   const double opt = slv->get_ub();
   std::vector< std::vector< bool > > seen;
   double last = opt;
   int n = 0;
   do {
    slv->get_var_solution();
    const double v = slv->get_var_value();
    check( tub->is_feasible( true , & tol ) ,
	   what + ": schedule " + std::to_string( n ) + " not feasible" );
    obj->compute();
    check( close( obj->value() , v ) ,
	   what + ": schedule " + std::to_string( n ) + " valued " +
	   str( obj->value() ) + " instead of " + str( v ) );
    check( v >= last - 1e-6 , what + ": the values decrease" );
    check( v <= opt + eps + 1e-6 , what + ": a schedule beyond the "
	   "tolerance" );
    check( close( slv->get_lb() , opt ) , what + ": the lb has moved" );
    std::vector< bool > u( d.T );
    for( Index t = 0 ; t < d.T ; ++t )
     u[ t ] = tub->get_commitment( 0 )[ t ].get_value() > 0.5;
    check( std::find( seen.begin() , seen.end() , u ) == seen.end() ,
	   what + ": schedule " + std::to_string( n ) + " given twice" );
    seen.push_back( u );
    last = v;
    ++n;
    } while( slv->new_var_solution() );
   check( n <= 40 , what + ": more than intMaxSol schedules" );
   check( slv->compute() == Solver::kOK , what + ": compute() again" );
   check( close( slv->get_var_value() , opt ) ,
	  what + ": compute() does not go back to the optimum" );
   slv->get_var_solution();
   obj->compute();
   check( close( obj->value() , opt ) ,
	  what + ": the schedule after compute() is not the optimal one" );
   }
  tub->unregister_Solver( slv , true );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/// the commitment fixed ON or OFF in some instants

static void test_DP_fixed( void )
{
 // a known case first: on every instant pays 50, OFF fixed at 1
 TUData d;
 d.T = 3;
 d.maxP = d.su = d.sd = d.ru = d.rd = 5;
 d.initUD = -10;
 d.lin = { -10 , -10 , -10 };

 auto run = [ & ]( const std::vector< int > & fix , double expected ,
		   const std::string & what ) {
  auto tub = new_TU( d );
  generate_all( tub );
  auto u = tub->get_commitment( 0 );
  for( Index t = 0 ; t < d.T ; ++t )
   if( ( fix[ t ] >= 0 ) && ( ! u[ t ].is_fixed() ) ) {
    u[ t ].set_value( fix[ t ] );
    u[ t ].is_fixed( true );
    }
  check( close( brute_force( d , fix ) , expected ) ,
	 what + ": the brute force gives " + str( brute_force( d , fix ) ) );
  check_all_DP( tub , expected , what );
  delete tub;
  };

 run( { -1 , -1 , -1 } , -150 , "fixed, none" );
 run( { -1 , 0 , -1 } , -100 , "fixed, OFF in the middle" );
 d.minDown = 2;
 run( { 1 , 0 , -1 } , -50 , "fixed, ON then OFF, minimum down time 2" );
 d.minDown = 1;
 d.minUp = 2;
 run( { -1 , 0 , -1 } , -50 , "fixed, OFF, minimum up time 2" );
 d.minUp = 1;
 d.lin = { 10 , 10 , 10 };
 run( { -1 , 1 , -1 } , 10 , "fixed ON where it does not pay" );

 // on since long above the shut-down limit: OFF at 0 is infeasible
 d.initUD = 5;
 d.initP = 5;
 d.sd = 2;
 d.rd = 1;
 run( { 0 , -1 , -1 } , INF , "fixed OFF, infeasible" );

 // random fixings against the brute force
 for( int i = 0 ; i < 60 ; ++i ) {
  auto r = random_TU( false );
  auto tub = new_TU( r );
  generate_all( tub );
  auto u = tub->get_commitment( 0 );
  std::vector< int > fix( r.T , -1 );
  for( Index t = 0 ; t < r.T ; ++t )
   if( u[ t ].is_fixed() )
    fix[ t ] = u[ t ].get_value() >= 0.5;  // fixed by the initial state
   else
    if( rnd( 0 , 2 ) == 0 ) {
     fix[ t ] = rnd( 0 , 1 );
     u[ t ].set_value( fix[ t ] );
     u[ t ].is_fixed( true );
     }
  check_all_DP( tub , brute_force( r , fix ) , "random fixed " +
		std::to_string( i ) + " (" + describe( r ) + ")" );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- DP: THE DESIGN VARIABLE ------------------------*/
/*--------------------------------------------------------------------------*/

static Configuration * read_test_cfg( const std::string & name );
static bool generate_from_file( ThermalUnitBlock * tub ,
                                const std::string & form );
static double conv_milp( Block * b );

/*--------------------------------------------------------------------------*/
/// the Solver of the BlockSolverConfig in the file name, registered to b;
/// returns the "clear" BlockSolverConfig, whose apply() removes them, or
/// nullptr (nothing registered) if the file cannot be read or one of its
/// Solver is not in the build

static BlockSolverConfig * register_from_file( Block * b ,
                                               const std::string & name )
{
 auto bsc = dynamic_cast< BlockSolverConfig * >( read_test_cfg( name ) );
 if( ! bsc )
  return( nullptr );
 for( const auto & s : bsc->get_SolverNames() )
  if( ! Solver::has_Solver( s ) ) {
   delete bsc;
   return( nullptr );
   }
 bsc->apply( b );
 bsc->clear();
 return( bsc );
 }

/*--------------------------------------------------------------------------*/
/// the name of a DP Solver with the parameters that tell it apart

static std::string DP_name( Solver * slv )
{
 if( auto dp = dynamic_cast< ThermalUnitDPSolver * >( slv ) )
  return( "ThermalUnitDPSolver/b" + std::to_string( dp->get_int_par(
                                      ThermalUnitDPSolver::intBoundPrune ) ) +
          "/" + dp->get_str_par( ThermalUnitDPSolver::strAStarScheme ) );
 if( dynamic_cast< ThermalUnitExtDPSolver * >( slv ) )
  return( "ThermalUnitExtDPSolver" );
 return( "unknown Solver" );
 }

/*--------------------------------------------------------------------------*/
/// a random unit off before the horizon, as a unit with a design variable
/// has to be, on 6 to 24 instants; with the reserves priced if reserves,
/// with a quadratic cost if quadratic

static TUData design_TU( bool reserves , bool quadratic )
{
 TUData d;
 d.T = rnd( 6 , 24 );
 d.minP = rnd( 1 , 3 );
 d.maxP = d.minP + rnd( 1 , 6 );
 d.ru = rnd( 1 , int( d.maxP ) );
 d.rd = rnd( 1 , int( d.maxP ) );
 d.su = rnd( int( d.minP ) , int( d.maxP ) );
 d.sd = rnd( int( d.minP ) , int( d.maxP ) );
 d.initUD = rnd( -6 , -1 );
 d.minUp = rnd( 1 , 6 );
 d.minDown = rnd( 1 , 6 );
 const bool sdc = rnd( 0 , 1 );
 for( Index t = 0 ; t < d.T ; ++t ) {
  d.lin.push_back( rnd( -6 , 3 ) );
  d.cnst.push_back( rnd( 0 , 6 ) );
  d.suc.push_back( rnd( 0 , 8 ) );
  if( sdc )
   d.sdc.push_back( rnd( 0 , 3 ) );
  if( quadratic )
   d.quad.push_back( rnd( 0 , 4 ) * 0.25 );
  if( reserves ) {
   d.prho.push_back( rnd( 5 , 30 ) / 100.0 );
   d.srho.push_back( rnd( 5 , 30 ) / 100.0 );
   d.prc.push_back( - rnd( 0 , 40 ) / 10.0 );
   d.src.push_back( - rnd( 0 , 40 ) / 10.0 );
   }
  }
 return( d );
 }

/*--------------------------------------------------------------------------*/
/* The design variable x of a ThermalUnitBlock with an InvestmentCost c. The
 * unit is off before the horizon (one that is not is refused), hence not
 * building it, i.e., the schedule all zero, costs 0, and by Lemma 1 of the
 * paper on the DP Solvers the optimum is min{ 0 , c + V }, V being the
 * optimum of the same unit with no InvestmentCost, x = 1 if c + V < 0 and
 * x = 0 if c + V > 0. With commitments fixed ON the unit has to be built
 * and the optimum is c + V (V with the fixings, +INF if they are
 * infeasible), as it is with x fixed to 1, while x fixed to 0 gives 0, or
 * +INF with a commitment fixed ON. Random units of 6 to 24 instants, with
 * and without the reserves priced and a quadratic cost, generated in the
 * formulations in turn, some with commitments fixed and some with x fixed,
 * are solved by every DP Solver of TUDPBSCfg.txt, once without and once
 * with the InvestmentCost, c being drawn around - V so that the unit is
 * built in some cases and not in others (and at a tie in some): the value
 * of each without the InvestmentCost has to be V, which is found by
 * enumeration [see brute_force()] when it is exact (integer data, linear
 * costs, no reserves, up to 14 instants) and by the :MILPSolver of
 * ConvMILPBSCfg.txt otherwise, and the one with it the above, which the
 * :MILPSolver has to find as well; x has to be binary and the one above,
 * the schedule all zero when x is 0, and the Solution has to carry x. With
 * nothing fixed, the coefficient of x in the Objective is then changed, as
 * a Lagrangian dual does, so that the decision changes side, and the
 * Solver, still registered, have to follow it. */

static void test_DP_design( void )
{
 // a designable unit on before the horizon is refused - - - - - - - - - - -
 for( int initUD : { 0 , 3 } ) {
  auto d = design_TU( false , false );
  d.initUD = initUD;
  d.initP = d.minP;
  d.inv = 5;
  bool thrown = false;
  try {
   delete new_TU( d );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown , "design, InitUpDownTime " + std::to_string( initUD ) +
         ": a unit with InvestmentCost on before the horizon is taken" );
  }

 const std::vector< std::string > forms = { "TUBCfg-T.txt" ,
  "TUBCfg-3bin.txt" , "TUBCfg-pt.txt" , "TUBCfg-DP.txt" , "TUBCfg-SU.txt" ,
  "TUBCfg-SD.txt" , "TUBCfg-SUSD.txt" };
 int skipped = 0;
 // the cases: x 0, x 1, either (a tie), infeasible; V enumerated
 std::vector< int > cases( 4 , 0 );
 int enumerated = 0;
 int no_milp = 0;  // units on which the :MILPSolver gives no value

 for( int i = 0 ; i < 96 ; ++i ) {
  const bool reserves = i % 2;
  const bool quadratic = ( i % 3 ) == 2;
  const int fixmode = ( i / 6 ) % 4;  // 0 none, 1 u, 2 x = 1, 3 u and x
  auto d = design_TU( reserves , quadratic );
  const auto & form = forms[ i % forms.size() ];
  const auto what = "design " + std::to_string( i ) + " (" + describe( d ) +
                    ( reserves ? ", reserves" : "" ) +
                    ( quadratic ? ", quadratic" : "" ) + ", " + form + ")";

  auto make = [ & ]( const TUData & dd ) {
   auto tub = new_TU( dd );
   if( reserves )
    tub->set_reserve_vars( 3 );
   if( ! generate_from_file( tub , form ) )
    check( false , what + ": " + form + " is not read" );
   return( tub );
   };

  // the commitments fixed, besides those that the initial state fixes
  std::vector< int > fix( d.T , -1 );
  bool any_on = false;
  {
   auto tub = make( d );
   auto u = tub->get_commitment( 0 );
   for( Index t = 0 ; t < d.T ; ++t )
    if( u[ t ].is_fixed() )
     fix[ t ] = u[ t ].get_value() >= 0.5;
    else
     if( ( fixmode % 2 ) && ( rnd( 0 , 3 ) == 0 ) ) {
      fix[ t ] = rnd( 0 , 1 );
      any_on |= ( fix[ t ] == 1 );
      }
   delete tub;
   }
  int xfix = -1;
  if( fixmode == 2 )
   xfix = 1;
  if( fixmode == 3 )
   xfix = rnd( 0 , 1 );

  auto fix_all = [ & ]( ThermalUnitBlock * tub ) {
   auto u = tub->get_commitment( 0 );
   for( Index t = 0 ; t < d.T ; ++t )
    if( ( fix[ t ] >= 0 ) && ( ! u[ t ].is_fixed() ) ) {
     u[ t ].set_value( fix[ t ] );
     u[ t ].is_fixed( true );
     }
   if( ( xfix >= 0 ) && ( d.inv != 0 ) ) {
    tub->get_design().set_value( xfix );
    tub->get_design().is_fixed( true );
    }
   };

  // V, without the InvestmentCost
  auto tub = make( d );
  fix_all( tub );
  double V = std::nan( "" );
  if( d.quad.empty() && d.prho.empty() && ( d.T <= 14 ) ) {
   V = brute_force( d , fix );
   ++enumerated;
   }
  const double vm = conv_milp( tub );
  no_milp += std::isnan( vm );
  if( std::isnan( V ) )
   V = vm;
  else
   if( ! std::isnan( vm ) )
    check( close( vm , V ) , what + ": the :MILPSolver gives " + str( vm ) +
           " instead of " + str( V ) + " without the InvestmentCost" );
  if( std::isnan( V ) ) {
   std::cout << what << ": no value without the InvestmentCost, skipped"
             << std::endl;
   ++skipped;
   delete tub;
   continue;
   }

  auto clr = register_from_file( tub , "TUDPBSCfg.txt" );
  if( ! clr ) {
   check( false , what + ": the Solver of TUDPBSCfg.txt are not there" );
   delete tub;
   return;
   }
  for( auto slv : tub->get_registered_solvers() )
   check_solved( tub , slv , V , what + ", no InvestmentCost, " +
                 DP_name( slv ) );
  clr->apply( tub );
  delete clr;
  delete tub;

  // c around - V, never 0, which is no InvestmentCost
  const double r = ( V < INF ) ? std::round( - V ) : 0;
  int delta = ( i % 8 ) ? rnd( -3 , 3 ) : 0;  // a tie if V is integer
  d.inv = r + delta;
  if( d.inv == 0 )
   d.inv = delta = ( rnd( 0 , 1 ) ? 1 : -1 );

  // the optimum with the InvestmentCost c, and whether x has to be 1 (1),
  // 0 (0) or either (-1)
  auto expected = [ & ]( double c , int & x ) {
   const bool must = any_on || ( xfix == 1 );
   if( xfix == 0 ) {
    x = 0;
    return( any_on ? INF : 0.0 );
    }
   if( V == INF ) {
    x = 0;
    return( must ? INF : 0.0 );
    }
   const double built = c + V;
   if( must ) {
    x = 1;
    return( built );
    }
   const double tol = 1e-6 * std::max( 1.0 , std::abs( V ) );
   x = ( built < - tol ) ? 1 : ( ( built > tol ) ? 0 : -1 );
   return( std::min( 0.0 , built ) );
   };

  tub = make( d );
  fix_all( tub );
  int x_exp;
  double E = expected( d.inv , x_exp );
  const double em = conv_milp( tub );
  if( ! std::isnan( em ) )
   check( close( em , E ) , what + ": with InvestmentCost " + str( d.inv ) +
          " the :MILPSolver gives " + str( em ) + " instead of " + str( E ) );

  // every DP Solver, with the InvestmentCost c
  auto run = [ & ]( double c ) {
   ++cases[ ( E == INF ) ? 3 : ( x_exp < 0 ) ? 2 : x_exp ];
   for( auto slv : tub->get_registered_solvers() ) {
    const auto who = what + ", InvestmentCost " + str( c ) + ", " +
                     DP_name( slv );
    if( ! check_solved( tub , slv , E , who ) )
     continue;
    const double x = tub->get_const_design().get_value();
    check( ( x == 0 ) || ( x == 1 ) , who + ": x is " + str( x ) );
    if( x_exp >= 0 )
     check( x == x_exp , who + ": x is " + str( x ) + " instead of " +
            std::to_string( x_exp ) );
    if( x == 0 ) {
     auto u = tub->get_commitment( 0 );
     auto p = tub->get_active_power( 0 );
     bool zero = true;
     for( Index t = 0 ; t < d.T ; ++t )
      zero &= ( u[ t ].get_value() == 0 ) && ( p[ t ].get_value() == 0 );
     check( zero , who + ": x is 0 and the schedule is not all zero" );
     }
    auto sol = dynamic_cast< ThermalUnitBlockSolution * >(
                                                   slv->get_Solution() );
    check( sol && ( sol->get_design() == x ) ,
           who + ": the Solution does not carry x" );
    delete sol;
    }
   };

  clr = register_from_file( tub , "TUDPBSCfg.txt" );
  run( d.inv );

  // the coefficient of x changed in the Objective, to the other side of
  // - V: the registered Solver follow it
  if( ( fixmode == 0 ) && clr ) {
   double c2 = r - ( delta ? delta : 2 );
   if( c2 == 0 )
    c2 = - d.inv;
   auto qf = static_cast< DQuadFunction * >( static_cast< FRealObjective * >(
                                     tub->get_objective() )->get_function() );
   qf->modify_linear_coefficient( qf->is_active( & tub->get_design() ) ,
                                  c2 );
   check( tub->get_design_cost() == c2 ,
          what + ": the design cost is not the new coefficient" );
   E = expected( c2 , x_exp );
   run( c2 );
   clr->apply( tub );
   delete clr;
   clr = nullptr;
   const double em2 = conv_milp( tub );
   if( ! std::isnan( em2 ) )
    check( close( em2 , E ) , what + ": with the coefficient " + str( c2 ) +
           " the :MILPSolver gives " + str( em2 ) + " instead of " +
           str( E ) );
   }
  if( clr ) {
   clr->apply( tub );
   delete clr;
   }
  delete tub;
  }

 if( skipped )
  std::cout << "design: " << skipped << " units skipped" << std::endl;
 std::cout << "design: " << enumerated << " units enumerated; x = 0 in "
           << cases[ 0 ] << " cases, 1 in " << cases[ 1 ] << ", either in "
           << cases[ 2 ] << ", infeasible in " << cases[ 3 ]
           << "; no value from the :MILPSolver on " << no_milp << " units"
           << std::endl;
 }

/*--------------------------------------------------------------------------*/
/// the minimum up and down times set before the Variable are generated

static void test_DP_set_min_up_down( void )
{
 TUData d;
 d.T = 4;
 d.maxP = d.su = d.sd = d.ru = d.rd = 5;
 d.initUD = -10;
 d.lin = { -10 , 20 , -10 , -10 };  // off at 1 unless the up time forbids
 auto tub = new_TU( d );
 check_all_DP( tub , -150 , "before set_min_up_down_time" );

 // a dry run changes nothing
 tub->set_min_up_down_time( 2 , 1 , eDryRun );
 check( tub->get_min_up_time() == 1 , "set_min_up_down_time: a dry run "
        "changes the up time" );

 // with a minimum up time of 2 it stays on at 1 at the minimum power
 tub->set_min_up_down_time( 2 , 1 );
 d.minUp = 2;
 check( close( brute_force( d , std::vector< int >( d.T , -1 ) ) , -130 ) ,
	"set_min_up_down_time: the brute force" );
 check( tub->get_min_up_time() == 2 , "set_min_up_down_time: up time" );
 check_all_DP( tub , -130 , "after set_min_up_down_time" );

 tub->generate_abstract_variables();
 bool thrown = false;
 try {
  tub->set_min_up_down_time( 1 , 1 );
  }
 catch( std::exception & ) {
  thrown = true;
  }
 check( thrown , "set_min_up_down_time does not throw after the Variable" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* A minimum up (down) time longer than the horizon is bounded by the
 * horizon plus the number of instants the unit has been on (off) before it
 * [see ThermalUnitBlock::deserialize()], which keeps the unit as it is for
 * the whole horizon if the minimum time says so: here the minimum time is 4,
 * the horizon 1 and the unit has been so for 3 instants, hence it has to
 * stay as it is at 0. Then the same through set_min_up_down_time(). */

static void test_DP_clamped_min_up_down( void )
{
 TUData d;
 d.maxP = d.su = d.sd = d.ru = d.rd = 5;
 d.initUD = -3;  // off since 3, starting at 0 would pay 50
 d.minDown = 4;
 d.lin = { -10 };
 check( brute_force( d , { -1 } ) == 0 ,
	"clamped down time: the brute force" );
 auto tub = new_TU( d );
 check( tub->get_min_down_time() == 4 ,
	"clamped down time: MinDownTime 4 is taken to be " +
	std::to_string( tub->get_min_down_time() ) );
 check_all_DP( tub , 0 , "clamped down time, off since 3 of 4" );
 tub->set_min_up_down_time( 1 , 9 );
 check( tub->get_min_down_time() == 4 ,
	"set_min_up_down_time: MinDownTime 9 is taken to be " +
	std::to_string( tub->get_min_down_time() ) );
 check_all_DP( tub , 0 , "clamped down time, set_min_up_down_time" );
 delete tub;

 d.initUD = 3;  // on since 3 at the minimum, staying on at 0 costs 10
 d.initP = 1;
 d.minDown = 1;
 d.minUp = 4;
 d.lin = { 10 };
 check( brute_force( d , { -1 } ) == 10 , "clamped up time: the brute force" );
 tub = new_TU( d );
 check( tub->get_min_up_time() == 4 ,
	"clamped up time: MinUpTime 4 is taken to be " +
	std::to_string( tub->get_min_up_time() ) );
 check_all_DP( tub , 10 , "clamped up time, on since 3 of 4" );
 delete tub;

 d.minUp = 9;  // larger than any bound: the same unit
 tub = new_TU( d );
 check( tub->get_min_up_time() == 4 ,
	"clamped up time: MinUpTime 9 is taken to be " +
	std::to_string( tub->get_min_up_time() ) );
 check_all_DP( tub , 10 , "clamped up time 9, on since 3" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/*------------------------------- DP: NUCLEAR ------------------------------*/
/*--------------------------------------------------------------------------*/
/// NuclearUnitExtDPSolver against the brute force, and against the thermal
/// DP Solvers when the modulation ramps are the ramps

static void test_DP_nuclear( void )
{
 // a known case: on since long at 2, the price asks to go up by 3 at 0
 // and down by 3 at 1, while stable moves are 1 and a modulation is 3
 TUData d;
 d.nuclear = true;
 d.T = 2;
 d.minP = 2;
 d.maxP = d.su = d.sd = 5;
 d.ru = d.rd = 3;
 d.mru = d.mrd = 1;
 d.initUD = 10;
 d.initP = 2;
 d.modT = 3;
 d.initMod = 3;
 d.lin = { -10 , 10 };
 d.sdc = { 100 , 100 };  // shutting down does not pay
 // one modulation only in 3 instants: up to 5 at 0 (-50), then 4 at 1
 // (40), i.e. -10; or 3 at 0 (-30) and 2 at 1 (20), i.e. -10 as well,
 // while a thermal unit with the same ramps goes 5 , 2, i.e. -30
 auto tub = new_TU( d );
 check( close( brute_force( d , { -1 , -1 } ) , -10 ) ,
	"nuclear known: the brute force gives " +
	str( brute_force( d , { -1 , -1 } ) ) );
 check_all_DP( tub , -10 , "nuclear, one modulation" );
 delete tub;

 auto td = d;
 td.nuclear = false;
 tub = new_TU( td );
 check_all_DP( tub , -30 , "nuclear, the thermal twin" );
 delete tub;

 d.modT = 2;  // two consecutive modulations are forbidden still
 d.initMod = 2;
 tub = new_TU( d );
 check_all_DP( tub , brute_force( d , { -1 , -1 } ) , "nuclear, modT 2" );
 delete tub;

 d.initMod = 1;  // a modulation right before the horizon
 tub = new_TU( d );
 check_all_DP( tub , brute_force( d , { -1 , -1 } ) ,
	       "nuclear, locked at 0" );
 delete tub;

 // a unit that once went wrong with intBoundPrune: on at 2 since 4
 // instants, the cheapest at the last instant
 d = TUData();
 d.nuclear = true;
 d.T = 4;
 d.minP = 2;
 d.maxP = 7;
 d.ru = 7;
 d.rd = 2;
 d.su = 2;
 d.sd = 7;
 d.initUD = 4;
 d.initP = 2;
 d.minUp = 4;
 d.minDown = 1;
 d.modT = 2;
 d.initMod = 2;
 d.mru = 5;
 d.mrd = 1;
 d.lin = { 0 , 2 , 2 , -5 };
 d.cnst = { 5 , 2 , 1 , 0 };
 d.suc = { 7 , 6 , 5 , 4 };
 tub = new_TU( d );
 check_all_DP( tub , brute_force( d , std::vector< int >( d.T , -1 ) ) ,
	       "nuclear, bounds" );
 delete tub;

 for( int i = 0 ; i < 80 ; ++i ) {
  auto r = random_TU( false );
  r.nuclear = true;
  r.modT = rnd( 2 , 4 );
  r.initMod = rnd( 1 , int( r.modT ) );
  r.mru = rnd( 0 , int( r.ru ) );
  r.mrd = rnd( 0 , int( r.rd ) );
  const auto what = "random nuclear " + std::to_string( i ) + " (" +
                    describe( r ) + ")";
  tub = new_TU( r );
  check_all_DP( tub , brute_force( r , std::vector< int >( r.T , -1 ) ) ,
		what );
  delete tub;

  // with the full ramps the modulation says nothing
  r.mru = r.ru;
  r.mrd = r.rd;
  tub = new_TU( r );
  auto tr = r;
  tr.nuclear = false;
  const auto bf = brute_force( tr , std::vector< int >( r.T , -1 ) );
  check_all_DP( tub , bf , what + ", full modulation ramps" );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/// the sliding minimum of the DP Solvers on a function with a sliver

/// the protected helpers of ThermalUnitDPSolverBase that the test calls
struct DPBaseProbe : public ThermalUnitDPSolverBase {
 using ThermalUnitDPSolverBase::PQFun;
 using ThermalUnitDPSolverBase::Scratch;
 using ThermalUnitDPSolverBase::eval;
 using ThermalUnitDPSolverBase::sliding_min;
 };

// a piece of F narrower than the rounding of its minimiser, which the
// shifts of the instants leave where two pieces meet, must not overlap the
// flat part of the sliding minimum: the domination of the states walks the
// pieces in order, and on overlapping ones it once removed the optimal
// schedule of a nuclear unit (NuclearUnitExtDPSolver with intWCtg 2)

static void test_DP_sliding_min_sliver( void )
{
 using PQFun = DPBaseProbe::PQFun;
 // ( x - 1 )^2 with a sliver of 1e-13 right of its minimiser, and the same
 // with the sliver on its left
 const double w = 1e-13;
 const std::vector< std::pair< std::string , PQFun > > cases = {
  { "right" , { { 1 , -2 , 1 , 0 , 1 } , { 0 , 1e-3 , -1e-3 , 1 , 1 + w } ,
                { 1 , -2 , 1 , 1 + w , 3 } } } ,
  { "left" , { { 1 , -2 , 1 , -1 , 1 - w } , { 0 , -1e-3 , 1e-3 , 1 - w , 1 } ,
               { 1 , -2 , 1 , 1 , 2 } } } };
 for( const auto & [ side , F ] : cases ) {
  DPBaseProbe::Scratch scr;
  PQFun G;
  DPBaseProbe::sliding_min( scr , F , 2 , 1.5 , -5 , 8 , G );
  const auto what = "sliding minimum, sliver " + side + " of the minimiser";
  bool ordered = ! G.empty();
  for( std::size_t k = 0 ; k < G.size() ; ++k )
   if( ( G[ k ].right < G[ k ].left ) ||
       ( ( k > 0 ) && ( G[ k ].left < G[ k - 1 ].right ) ) )
    ordered = false;
  check( ordered , what + ": overlapping pieces" );
  // min{ F( q ) : p - 2 <= q <= p + 1.5 }, on a grid of q with its ends
  for( double p = -3 ; p <= 5 ; p += 0.25 ) {
   const double ql = std::max( p - 2 , F.front().left );
   const double qr = std::min( p + 1.5 , F.back().right );
   double v = INF;
   for( int k = 0 ; ( ql <= qr ) && ( k <= 4000 ) ; ++k )
    v = std::min( v , DPBaseProbe::eval( F , ql + ( qr - ql ) * k / 4000 ) );
   check( close( DPBaseProbe::eval( G , p ) , v , 1e-5 ) ,
          what + ": wrong value at " + str( p ) );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------- THE CHECK OF A SCHEDULE IN A Solution ----------------*/
/*--------------------------------------------------------------------------*/
/// a schedule against the fixed Variable of the unit, and a nuclear one

static void test_sol_feasible( void )
{
 SimpleConfiguration< double > tol( 1e-7 );

 // off since long, then on at 1 and 2: the start-up is at 1
 TUData d;
 d.T = 3;
 d.maxP = d.su = d.sd = d.ru = d.rd = 5;
 d.initUD = -10;
 d.lin = { -10 , -10 , -10 };
 auto tub = new_TU( d );
 generate_all( tub );
 auto u = tub->get_commitment( 0 );
 auto p = tub->get_active_power( 0 );
 auto su = tub->get_start_up();
 const std::vector< double > U = { 0 , 1 , 1 };
 const std::vector< double > P = { 0 , 5 , 5 };
 for( Index t = 0 ; t < d.T ; ++t ) {
  u[ t ].set_value( U[ t ] );
  p[ t ].set_value( P[ t ] );
  }
 check( tub->get_number_start_up() == d.T ,
	"schedule: one start-up Variable per instant" );
 for( Index t = 0 ; t < tub->get_number_start_up() ; ++t )
  su[ t ].set_value( t == 1 ? 1 : 0 );

 auto sol = tub->get_Solution( nullptr , false );
 check( tub->is_sol_feasible_physical() ,
	"schedule: a thermal unit reads the Solution" );
 check( tub->is_sol_feasible( sol , & tol ) , "schedule: nothing fixed" );

 su[ 2 ].set_value( 1 );
 su[ 2 ].is_fixed( true );
 check( ! tub->is_sol_feasible( sol , & tol ) ,
	"schedule: a start-up fixed where the schedule has none" );
 su[ 2 ].is_fixed( false );
 su[ 2 ].set_value( 0 );
 su[ 1 ].is_fixed( true );
 check( tub->is_sol_feasible( sol , & tol ) ,
	"schedule: a start-up fixed where the schedule has it" );
 su[ 1 ].is_fixed( false );
 delete sol;
 delete tub;

 // on at 2, then 5 and 2: the ramps of a thermal unit allow it, while a
 // nuclear one modulates twice within its ModulationTime
 TUData n;
 n.nuclear = true;
 n.T = 2;
 n.minP = 2;
 n.maxP = n.su = n.sd = 5;
 n.ru = n.rd = 3;
 n.mru = n.mrd = 1;
 n.initUD = 10;
 n.initP = 2;
 n.modT = 3;
 n.initMod = 3;
 n.lin = { -10 , 10 };

 for( bool nuclear : { false , true } ) {
  n.nuclear = nuclear;
  const std::string who = nuclear ? "nuclear" : "the thermal twin";
  tub = new_TU( n );
  generate_all( tub );
  u = tub->get_commitment( 0 );
  p = tub->get_active_power( 0 );
  u[ 0 ].set_value( 1 );
  u[ 1 ].set_value( 1 );
  p[ 0 ].set_value( 5 );
  p[ 1 ].set_value( 2 );
  sol = tub->get_Solution( nullptr , false );
  check( tub->is_sol_feasible_physical() != nuclear ,
	 who + ": the schedule answers for a thermal unit only" );
  check( tub->is_sol_feasible( sol , & tol ) != nuclear ,
	 who + ": up by 3 and down by 3" );
  delete sol;
  delete tub;
  }

 // the nuclear DP does not read the bands of the output: a band that is
 // fixed is refused, rather than left out of the schedule it gives
 n.nuclear = true;
 n.bands = { 3 , 4 };
 for( bool fix : { false , true } ) {
  tub = new_TU( n );
  generate_all( tub );
  auto nub = static_cast< NuclearUnitBlock * >( tub );
  check( nub->get_band() , "bands: the band Variable are there" );
  if( fix && nub->get_band() ) {
   nub->get_band()[ 1 ].set_value( 1 );
   nub->get_band()[ 1 ].is_fixed( true );
   }
  for( const auto & sn : NUCLEAR_DP ) {
   auto slv = new_DP( sn );
   tub->register_Solver( slv );
   bool refused = false;
   int status = Solver::kError;
   try { status = slv->compute(); }
   catch( std::logic_error & ) { refused = true; }
   if( fix )
    check( refused , "bands: a fixed band is refused by " + sn );
   else
    check( ( ! refused ) && ( status == Solver::kOK ) ,
           "bands: with no band fixed " + sn + " solves, status " +
           std::to_string( status ) );
   tub->unregister_Solver( slv , true );
   }
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- ROUND TRIPS --------------------------------*/
/*--------------------------------------------------------------------------*/
/* Compares two netCDF groups: the same attributes, dimensions, variables
 * (over dimensions of the same names and sizes, with the same values) and
 * subgroups, recursively. The first difference goes in why. */

static std::string att_value( const netCDF::NcAtt & a )
{
 if( a.getType() == netCDF::NcChar() ) {
  std::string s;
  a.getValues( s );
  return( s );
  }
 std::vector< double > v( a.getAttLength() );
 a.getValues( v.data() );
 std::ostringstream s;
 for( auto x : v )
  s << x << " ";
 return( s.str() );
 }

static bool same_group( const netCDF::NcGroup & a , const netCDF::NcGroup & b ,
			std::string & why )
{
 const std::string where = a.getName() + " vs " + b.getName() + ": ";

 auto aa = a.getAtts();
 auto ba = b.getAtts();
 if( aa.size() != ba.size() ) {
  why = where + "different number of attributes";
  return( false );
  }
 for( auto & [ n , at ] : aa ) {
  auto it = ba.find( n );
  if( ( it == ba.end() ) || ( att_value( at ) != att_value( it->second ) ) ) {
   why = where + "attribute " + n;
   return( false );
   }
  }

 auto ad = a.getDims();
 auto bd = b.getDims();
 if( ad.size() != bd.size() ) {
  why = where + "different number of dimensions";
  return( false );
  }
 for( auto & [ n , dim ] : ad ) {
  auto it = bd.find( n );
  if( ( it == bd.end() ) || ( dim.getSize() != it->second.getSize() ) ) {
   why = where + "dimension " + n;
   return( false );
   }
  }

 auto av = a.getVars();
 auto bv = b.getVars();
 if( av.size() != bv.size() ) {
  why = where + "different number of variables";
  return( false );
  }
 for( auto & [ n , var ] : av ) {
  auto it = bv.find( n );
  if( it == bv.end() ) {
   why = where + "variable " + n + " missing";
   return( false );
   }
  const auto & wr = it->second;
  auto vd = var.getDims();
  auto wd = wr.getDims();
  if( vd.size() != wd.size() ) {
   why = where + "variable " + n + " has different dimensions";
   return( false );
   }
  std::size_t sz = 1;
  for( std::size_t i = 0 ; i < vd.size() ; ++i ) {
   if( ( vd[ i ].getName() != wd[ i ].getName() ) ||
       ( vd[ i ].getSize() != wd[ i ].getSize() ) ) {
    why = where + "variable " + n + " has different dimensions";
    return( false );
    }
   sz *= vd[ i ].getSize();
   }
  if( sz == 0 )
   continue;
  if( var.getType() == netCDF::NcString() ) {
   if( wr.getType() != netCDF::NcString() ) {
    why = where + "variable " + n + " has different types";
    return( false );
    }
   std::vector< char * > x( sz ) , y( sz );
   var.getVar( x.data() );
   wr.getVar( y.data() );
   bool eq = true;
   for( std::size_t i = 0 ; i < sz ; ++i ) {
    eq &= ( std::string( x[ i ] ) == std::string( y[ i ] ) );
    free( x[ i ] );
    free( y[ i ] );
    }
   if( ! eq ) {
    why = where + "variable " + n + " has different values";
    return( false );
    }
   continue;
   }
  std::vector< double > x( sz ) , y( sz );
  var.getVar( x.data() );
  wr.getVar( y.data() );
  if( x != y ) {
   why = where + "variable " + n + " has different values";
   return( false );
   }
  }

 auto ag = a.getGroups();
 auto bg = b.getGroups();
 if( ag.size() != bg.size() ) {
  why = where + "different number of groups";
  return( false );
  }
 for( auto & [ n , grp ] : ag ) {
  auto it = bg.find( n );
  if( it == bg.end() ) {
   why = where + "group " + n + " missing";
   return( false );
   }
  if( ! same_group( grp , it->second , why ) )
   return( false );
  }

 return( true );
 }

/*--------------------------------------------------------------------------*/
/* The round trip of the Block described by the group g: it is read, written,
 * read again and written again, and the two groups written have to
 * coincide. Returns the Block read the second time, which the caller checks
 * against the data written in g and deletes. */

static Block * round_trip( const netCDF::NcGroup & g ,
			   const std::string & what )
{
 Block * b1 = nullptr;
 Block * b2 = nullptr;
 try {
  b1 = Block::new_Block( g );
  if( ! b1 ) {
   check( false , what + ": the Block is not read" );
   return( nullptr );
   }
  auto g1 = new_group( "RT" );
  b1->serialize( g1 );
  b2 = Block::new_Block( g1 );
  if( ! b2 ) {
   check( false , what + ": the Block written is not read back" );
   delete b1;
   return( nullptr );
   }
  auto g2 = new_group( "RT" );
  b2->serialize( g2 );
  std::string why;
  // why is filled by same_group(), before the message is made
  const bool same = same_group( g1 , g2 , why );
  check( same , what + ": " + why );
  check( b2->classname() == b1->classname() ,
	 what + ": " + b2->classname() + " read back as " +
	 b1->classname() );
  #ifndef NDEBUG
  // what serialize() writes in the group of the Block is what deserialize()
  // expects there, or it says it is unexpected [see Block::deserialize()]
  const auto ed = b2->expected_dims();
  for( const auto & [ name , dim ] : g1.getDims() )
   check( std::find( ed.begin() , ed.end() , name ) != ed.end() ,
	  what + ": dimension " + name + " written but not expected" );
  const auto ev = b2->expected_vars();
  for( const auto & [ name , var ] : g1.getVars() )
   check( std::find( ev.begin() , ev.end() , name ) != ev.end() ,
	  what + ": variable " + name + " written but not expected" );
  #endif
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  delete b1;
  delete b2;
  return( nullptr );
  }
 delete b1;
 return( b2 );
 }

/*--------------------------------------------------------------------------*/
/// the spanning forest and the cycles of the CYCLE formulation
/** The DC graph has three parallel lines between nodes 0 and 1, one of them
 * reversed, a triangle 0, 1, 2, a second component 3, 4 with two opposite
 * lines, a node with no DC line and HVDC lines (zero susceptance) between
 * the components and towards a node reached only by them. The forest must
 * have one DC line per non-root node, oriented as its parent, of the three
 * parallel lines exactly one, and no HVDC line; every cycle must be a
 * circulation and every DC line out of the forest in some cycle. Then, on
 * two parallel DC lines 0 -> 1 and an HVDC line 2 -> 1 with efficiency 0.5,
 * a point that satisfies the nodal balance with the losses must satisfy the
 * constraints of the CYCLE formulation, which a flow of a tree line written
 * without the efficiency would violate, while one off the balance must
 * not. */

static void test_cycle_basis( void )
{
 auto g = new_group( "CY" , true );
 g.putAtt( "type" , "DCNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 7 );
 auto L = g.addDim( "NumberLines" , 9 );
 //                  0  1  2  3  4  5  6  7  8
 put_int( g , "StartLine" , L , { 0 , 0 , 1 , 1 , 2 , 3 , 4 , 2 , 5 } );
 put_int( g , "EndLine" ,   L , { 1 , 1 , 0 , 2 , 0 , 4 , 3 , 3 , 6 } );
 put( g , "MinPowerFlow" , L , std::vector< double >( 9 , -100 ) );
 put( g , "MaxPowerFlow" , L , std::vector< double >( 9 , 100 ) );
 put( g , "LineSusceptance" , L , { 1 , 2 , 3 , 1 , 1 , 1 , 1 , 0 , 0 } );
 put( g , "ActiveDemand" , N , std::vector< double >( 7 , 0 ) );

 std::unique_ptr< Block > b;
 try {
  b.reset( Block::new_Block( g ) );
  }
 catch( std::exception & e ) {
  check( false , std::string( "cycle basis: reading throws " ) + e.what() );
  return;
  }
 auto nb = dynamic_cast< DCNetworkBlock * >( b.get() );
 auto nd = nb ? dynamic_cast< DCNetworkBlock::DCNetworkData * >(
                                         nb->get_NetworkData() ) : nullptr;
 if( ! nd ) {
  check( false , "cycle basis: the DCNetworkBlock is not read" );
  return;
  }

 const auto & st = nd->get_start_line();
 const auto & en = nd->get_end_line();
 const auto tree = nd->get_lines_in_spanning_tree();
 const auto cycles = nd->get_lines_in_cycles();
 const auto & parent = nd->get_spanning_parent();

 check( tree.size() == 3 , "cycle basis: 3 DC lines in the forest, " +
	std::to_string( tree.size() ) );
 check( cycles.size() == 4 , "cycle basis: 4 cycles, " +
	std::to_string( cycles.size() ) );

 int parallel = 0;
 for( const auto & [ l , sign ] : tree ) {
  const Index child = ( sign > 0 ) ? en[ l ] : st[ l ];
  const Index father = ( sign > 0 ) ? st[ l ] : en[ l ];
  check( parent[ child ] == int( father ) ,
	 "cycle basis: tree line " + std::to_string( l ) + " oriented as "
	 "the parent of its child" );
  check( l < 7 , "cycle basis: HVDC line " + std::to_string( l ) +
	 " in the forest" );
  if( l < 3 )
   ++parallel;
  }
 check( parallel == 1 , "cycle basis: " + std::to_string( parallel ) +
	" of the 3 parallel lines in the forest" );

 std::vector< bool > covered( 9 , false );
 for( const auto & [ l , sign ] : tree )
  covered[ l ] = true;
 for( std::size_t c = 0 ; c < cycles.size() ; ++c ) {
  std::vector< int > balance( 7 , 0 );
  for( const auto & [ l , sign ] : cycles[ c ] ) {
   check( l < 7 , "cycle basis: HVDC line in a cycle" );
   check( ( sign == 1 ) || ( sign == -1 ) ,
	  "cycle basis: a line twice in a cycle" );
   covered[ l ] = true;
   if( st[ l ] != en[ l ] ) {
    balance[ st[ l ] ] -= sign;
    balance[ en[ l ] ] += sign;
    }
   }
  check( std::all_of( balance.begin() , balance.end() ,
		      []( int x ) { return( x == 0 ); } ) ,
	 "cycle basis: cycle " + std::to_string( c ) +
	 " is not a circulation" );
  }
 for( Index l = 0 ; l < 7 ; ++l )
  check( covered[ l ] , "cycle basis: DC line " + std::to_string( l ) +
	 " neither in the forest nor in a cycle" );
 check( parent[ 5 ] == -1 && parent[ 6 ] == -1 ,
	"cycle basis: nodes with no DC line have no parent" );

 // the HVDC line with losses in the flows of the CYCLE formulation
 g = new_group( "CY" , true );
 g.putAtt( "type" , "DCNetworkBlock" );
 N = g.addDim( "NumberNodes" , 3 );
 L = g.addDim( "NumberLines" , 3 );
 put_int( g , "StartLine" , L , { 0 , 0 , 2 } );
 put_int( g , "EndLine" ,   L , { 1 , 1 , 1 } );
 put( g , "MinPowerFlow" , L , { -100 , -100 , 0 } );
 put( g , "MaxPowerFlow" , L , { 100 , 100 , 100 } );
 put( g , "LineSusceptance" , L , { 1 , 1 , 0 } );
 put( g , "Efficiency" , L , { 1 , 1 , 0.5 } );
 put( g , "ActiveDemand" , N , { 4 , 1 , 0 } );

 b.reset( Block::new_Block( g ) );
 nb = dynamic_cast< DCNetworkBlock * >( b.get() );
 if( ! nb ) {
  check( false , "cycle flows: the DCNetworkBlock is not read" );
  return;
  }
 SimpleConfiguration< int > cycle( 1 );
 nb->generate_abstract_variables( & cycle );
 nb->generate_abstract_constraints();

 // node 2 injects 10 on the HVDC line, which brings 5 to node 1, whose
 // demand is 1: the 4 left go to node 0 over the two parallel lines, 2 each
 // as their susceptances are the same, with the cycle flow that makes it so
 auto set_point = [ & ]( double hvdc ) {
  auto inj = nb->get_node_injection( 0 );
  inj[ 0 ].set_value( 0 );
  inj[ 1 ].set_value( 0 );
  inj[ 2 ].set_value( hvdc );
  auto & f = nb->get_power_flow();
  const_cast< ColVariable & >( f[ 0 ] ).set_value( -2 );
  const_cast< ColVariable & >( f[ 1 ] ).set_value( -2 );
  const_cast< ColVariable & >( f[ 2 ] ).set_value( hvdc );
  auto & h = nb->get_cycle_flow();
  auto nd2 = static_cast< DCNetworkBlock::DCNetworkData * >(
                                                  nb->get_NetworkData() );
  const auto tree2 = nd2->get_lines_in_spanning_tree();
  const auto cycles2 = nd2->get_lines_in_cycles();
  for( std::size_t c = 0 ; c < h.size() ; ++c )
   for( const auto & [ l , sign ] : cycles2[ c ] )
    if( ! tree2.contains( l ) )
     const_cast< ColVariable & >( h[ c ] ).set_value( -2.0 * sign );
  };

 set_point( 10 );
 check( nb->is_feasible() ,
	"cycle flows: the balance with the losses of the HVDC line" );
 set_point( 5 );  // node 1 gets 2.5 from the HVDC line instead of 5
 check( ! nb->is_feasible() , "cycle flows: a point off the balance" );
 }

/*--------------------------------------------------------------------------*/
/*----------------- THE ROWS OF THE NETWORK FORMULATIONS -------------------*/
/*--------------------------------------------------------------------------*/
/* The rows of the three formulations of DCNetworkBlock are checked on
 * points that satisfy them or not, on networks with several components of
 * the lines with susceptance, a ReferenceNode that is not the lowest node
 * of its component, a singular matrix of the susceptances, and a change of
 * the demand after the rows are generated (for an ACNetworkBlock as well);
 * the Objective of an OTSNetworkBlock has to have the cost of each flow
 * once, and the dual prices of the flow limits one sign convention whether
 * the limits are bounds or rows. No Solver is needed.
 *
 * A line of a network written by write_net(): start and end node,
 * susceptance (0 for an HVDC line), flow bounds and efficiency. */

struct NetLine {
 Index s;
 Index e;
 double sus;
 double mn;
 double mx;
 double eta = 1;
 };

/*--------------------------------------------------------------------------*/
/// a NetworkBlock of the given type in a new group, with the given lines,
/// demand and (if positive) ReferenceNode

static netCDF::NcGroup write_net( const std::string & type , Index N ,
				  const std::vector< NetLine > & lines ,
				  const std::vector< double > & demand ,
				  Index ref = 0 )
{
 auto g = new_group( "NET" , true );
 g.putAtt( "type" , type );
 auto ND = g.addDim( "NumberNodes" , N );
 auto L = g.addDim( "NumberLines" , lines.size() );
 if( ref > 0 )  // a dimension of size 0 would be an unlimited one
  g.addDim( "ReferenceNode" , ref );
 std::vector< int > s , e;
 std::vector< double > sus , mn , mx , eta;
 for( const auto & l : lines ) {
  s.push_back( l.s );
  e.push_back( l.e );
  sus.push_back( l.sus );
  mn.push_back( l.mn );
  mx.push_back( l.mx );
  eta.push_back( l.eta );
  }
 if( ! lines.empty() ) {  // with no line there is no data of the lines
  put_int( g , "StartLine" , L , s );
  put_int( g , "EndLine" , L , e );
  put( g , "LineSusceptance" , L , sus );
  put( g , "MinPowerFlow" , L , mn );
  put( g , "MaxPowerFlow" , L , mx );
  put( g , "Efficiency" , L , eta );
  }
 put( g , "ActiveDemand" , ND , demand );
 return( g );
 }

/*--------------------------------------------------------------------------*/
/// the DCNetworkBlock of the group, with its abstract representation in
/// the formulation wf (0 PTDF, 1 CYCLE, 2 KIRCHHOFF)

static DCNetworkBlock * new_net( const netCDF::NcGroup & g , int wf )
{
 auto nb = dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) );
 if( ! nb )
  throw( std::logic_error( "new_net: not a DCNetworkBlock" ) );
 SimpleConfiguration< int > f( wf );
 nb->generate_abstract_variables( & f );
 nb->generate_abstract_constraints();
 nb->generate_objective();
 return( nb );
 }

/*--------------------------------------------------------------------------*/
/// sets node injections, flows and (if any) voltage angles of the network

static void set_net_point( DCNetworkBlock * nb ,
			   const std::vector< double > & S ,
			   const std::vector< double > & F ,
			   const std::vector< double > & theta = {} )
{
 auto inj = nb->get_node_injection( 0 );
 for( Index n = 0 ; n < S.size() ; ++n )
  inj[ n ].set_value( S[ n ] );
 auto & f = nb->get_power_flow();
 for( Index l = 0 ; l < F.size() ; ++l )
  const_cast< ColVariable & >( f[ l ] ).set_value( F[ l ] );
 if( auto a = nb->get_static_variable_v< ColVariable >( "voltage_angle" ) )
  for( Index n = 0 ; n < a->size() ; ++n )
   ( *a )[ n ].set_value( n < theta.size() ? theta[ n ] : 0 );
 }

/*--------------------------------------------------------------------------*/

static const std::vector< std::string > FORMULATION = {
 "PTDF" , "CYCLE" , "KIRCHHOFF" };

/*--------------------------------------------------------------------------*/
/* The balance of every component of the lines with nonzero susceptance, in
 * every formulation: a point that moves power from a node to another of a
 * different component, with no line carrying it, satisfies all the rows of
 * the flows and the overall balance, and it has to be cut by the balance of
 * the components. The networks: two components joined by an HVDC line of
 * capacity 0, two components and no HVDC line, a component and a node with
 * no line, an HVDC line and two nodes with no line; the point that only
 * moves power along the lines is feasible in all of them. */

static void test_net_components( void )
{
 const double B = 1000;
 struct Case {
  std::string what;
  Index N;
  std::vector< NetLine > lines;
  std::vector< double > demand;
  std::vector< double > S_teleport;  // power from a component to another
  std::vector< double > S_right;     // power where the demand is
  };
 const std::vector< Case > cases = {
  { "two components and an HVDC line of capacity 0" , 4 ,
    { { 0 , 1 , 10 , -B , B } , { 2 , 3 , 10 , -B , B } ,
      { 1 , 3 , 0 , 0 , 0 } } ,
    { 0 , 0 , 100 , 0 } , { 100 , 0 , 0 , 0 } , { 0 , 0 , 100 , 0 } } ,
  { "two components and no HVDC line" , 4 ,
    { { 0 , 1 , 10 , -B , B } , { 2 , 3 , 10 , -B , B } } ,
    { 0 , 0 , 100 , 0 } , { 100 , 0 , 0 , 0 } , { 0 , 0 , 100 , 0 } } ,
  { "a node with no line" , 3 , { { 0 , 1 , 10 , -B , B } } ,
    { 0 , 0 , 100 } , { 100 , 0 , 0 } , { 0 , 0 , 100 } } ,
  { "an HVDC line and two nodes with no line" , 4 ,
    { { 0 , 1 , 0 , -B , B } } ,
    { 0 , 0 , 100 , 0 } , { 0 , 0 , 0 , 100 } , { 0 , 0 , 100 , 0 } } };

 for( const auto & c : cases )
  for( int wf = 0 ; wf < 3 ; ++wf ) {
   const auto what = "components, " + FORMULATION[ wf ] + ", " + c.what;
   try {
    std::unique_ptr< DCNetworkBlock > nb( new_net(
		  write_net( "DCNetworkBlock" , c.N , c.lines , c.demand ) ,
		  wf ) );
    std::vector< double > F( c.lines.size() , 0 );
    set_net_point( nb.get() , c.S_right , F );
    check( nb->is_feasible() , what + ": the balanced point is cut" );
    set_net_point( nb.get() , c.S_teleport , F );
    check( ! nb->is_feasible() , what + ": power moves with no line" );
    }
   catch( std::exception & e ) {
    check( false , what + ": throws " + e.what() );
    }
   }
 }

/*--------------------------------------------------------------------------*/
/* The flow of an HVDC line in the rows of the other lines, on a network that
 * is not in a UCBlock: a line 0 -> 1 with susceptance and an HVDC line
 * 1 -> 2 of efficiency 0.9, which takes 50 from node 1 and delivers 45 to
 * the demand at node 2. In the PTDF formulation the row of the first line
 * holds the HVDC flow through its distribution factor, which is 1 since
 * the line starts at a node that is not a reference: the point that
 * carries the 50 along both lines is feasible in every formulation, the
 * one that has the HVDC line take them from nowhere is not. */

static void test_net_HVDC_flow( void )
{
 const double B = 1000;
 const std::vector< NetLine > lines = { { 0 , 1 , 10 , -B , B } ,
					{ 1 , 2 , 0 , -B , B , 0.9 } };
 for( int wf = 0 ; wf < 3 ; ++wf ) {
  const auto what = "HVDC flow, " + FORMULATION[ wf ];
  try {
   std::unique_ptr< DCNetworkBlock > nb( new_net(
	      write_net( "DCNetworkBlock" , 3 , lines , { 0 , 0 , 45 } ) ,
	      wf ) );
   set_net_point( nb.get() , { 50 , 0 , 0 } , { 50 , 50 } , { 0 , -5 , 0 } );
   check( nb->is_feasible() , what + ": the flow along both lines is cut" );
   set_net_point( nb.get() , { 50 , 0 , 0 } , { 0 , 50 } , { 0 , 0 , 0 } );
   check( ! nb->is_feasible() , what + ": the HVDC line takes power from "
	  "nowhere" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The distribution factors of the HVDC lines of a DCNetworkData shared by
 * networks of the same instant with different Tikhonov coefficients: a line
 * 0 -> 1 of susceptance 10 and an HVDC line 1 -> 2, whose factor in the
 * PTDF row of the first line is 10 / ( 10 + tau ), i.e., 1 with tau = 0 and
 * 0.5 with the coefficient 10 of DCNBCfg-PTDF-T.txt. The networks are not
 * in a UCBlock, hence all at the instant Inf< Index >(); each has to get
 * the factor of its own coefficient, in whatever order they are generated,
 * as one with its own DCNetworkData does. */

static Configuration * read_test_cfg( const std::string & name );
static double row_coef( const FRowConstraint & c , const Variable * v );

static void test_net_DCDF_shared( void )
{
 const double B = 1000;
 const auto g = write_net( "DCNetworkBlock" , 3 ,
			   { { 0 , 1 , 10 , -B , B } ,
			     { 1 , 2 , 0 , -B , B , 0.9 } } , { 0 , 0 , 45 } );

 // the factor of the HVDC flow in the row of the first line
 auto factor = []( DCNetworkBlock * nb ) {
  auto rows = nb->get_static_constraint_v< FRowConstraint >(
					        "AC/HVDC_powerflow_def" );
  if( ( ! rows ) || rows->empty() )
   return( std::numeric_limits< double >::quiet_NaN() );
  return( row_coef( ( *rows )[ 0 ] , & nb->get_power_flow()[ 1 ] ) );
  };

 // a network of the group in the PTDF formulation, sharing nd if given,
 // with the coefficient 10 if tikhonov and 0 otherwise
 auto net = [ & ]( NetworkBlock::NetworkData * nd , bool tikhonov ) {
  std::unique_ptr< DCNetworkBlock > nb;
  if( ! tikhonov ) {
   nb.reset( dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) ) );
   if( nd )
    nb->set_NetworkData( nd );
   SimpleConfiguration< int > f( 0 );
   nb->generate_abstract_variables( & f );
   generate_all( nb.get() );
   return( nb );
   }
  std::unique_ptr< BlockConfig > bc( dynamic_cast< BlockConfig * >(
				 read_test_cfg( "DCNBCfg-PTDF-T.txt" ) ) );
  if( ! bc )
   throw( std::logic_error( "DCNBCfg-PTDF-T.txt not read" ) );
  nb.reset( dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) ) );
  if( nd )
   nb->set_NetworkData( nd );
  bc->apply( nb.get() );
  generate_all( nb.get() );
  return( nb );
  };

 try {
  auto own = net( nullptr , true );
  check( close( factor( own.get() ) , 0.5 ) , "shared DCDF: the factor "
	 "with its own data is " + str( factor( own.get() ) ) + ", not 0.5" );

  auto a = net( nullptr , false );
  auto nd = a->get_NetworkData();
  auto b = net( nd , true );
  auto c = net( nd , false );
  check( close( factor( a.get() ) , 1 ) , "shared DCDF: the factor with "
	 "tau = 0 is " + str( factor( a.get() ) ) + ", not 1" );
  check( close( factor( b.get() ) , 0.5 ) , "shared DCDF: the factor with "
	 "tau = 10 after one with tau = 0 is " + str( factor( b.get() ) ) +
	 ", not 0.5" );
  check( close( factor( c.get() ) , 1 ) , "shared DCDF: the factor with "
	 "tau = 0 after one with tau = 10 is " + str( factor( c.get() ) ) +
	 ", not 1" );
  b.reset();
  c.reset();
  }
 catch( std::exception & e ) {
  check( false , std::string( "shared DCDF: throws " ) + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* The reference nodes. A line 0 -> 1 with susceptance, an HVDC line 0 -> 2
 * and ReferenceNode = 1, which is not the lowest node of its component:
 * the flow 100 on the line from 0 to the demand at 1 is feasible in every
 * formulation, with the angle of KIRCHHOFF of node 1 fixed to 0, the only
 * reference angle, since node 2, the only node of the other component, is
 * the end of no line with susceptance and has no angle. Then a
 * ReferenceNode that is not a node, and the PTDF
 * matrix with its default Tikhonov coefficient, which is 0: the factor of
 * a single line is exactly -1. */

static void test_net_reference( void )
{
 const double B = 1000;
 const std::vector< NetLine > lines = { { 0 , 1 , 10 , -B , B } ,
					{ 0 , 2 , 0 , -B , B } };
 for( int wf = 0 ; wf < 3 ; ++wf ) {
  const auto what = "reference, " + FORMULATION[ wf ];
  try {
   std::unique_ptr< DCNetworkBlock > nb( new_net(
		 write_net( "DCNetworkBlock" , 3 , lines , { 0 , 100 , 0 } ,
			    1 ) , wf ) );
   set_net_point( nb.get() , { 100 , 0 , 0 } , { 100 , 0 } , { 10 , 0 , 0 } );
   check( nb->is_feasible() , what + ": ReferenceNode = 1 cuts the flow "
	  "of its own component" );
   if( wf == 2 ) {
    auto ra = nb->get_static_constraint_v< BoxConstraint >(
							 "reference_angle" );
    check( ra && ( ra->size() == 1 ) , what + ": not one reference angle "
					     "for the component with angles" );
    auto ang = nb->get_static_variable_v< ColVariable >( "voltage_angle" );
    check( ang && ( ang->size() == 2 ) , what +
					  ": the node with no line "
					  "with susceptance has an angle" );
    }
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 // Block::new_Block() may report the exception and return nullptr
 bool thrown = false;
 try {
  auto b = Block::new_Block( write_net( "DCNetworkBlock" , 3 , lines ,
					{ 0 , 100 , 0 } , 3 ) );
  thrown = ! b;
  delete b;
  }
 catch( std::exception & ) { thrown = true; }
 check( thrown , "reference: ReferenceNode = NumberNodes is accepted" );

 std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
   Block::new_Block( write_net( "DCNetworkBlock" , 2 ,
                                { { 0 , 1 , 10 , -B , B } } ,
                                { 0 , 0 } ) ) ) );
 auto nd = static_cast< DCNetworkBlock::DCNetworkData * >(
					       nb->get_NetworkData() );
 auto ptdf = nd->get_PTDF( nd->get_DC_lines() );
 check( ( ptdf.cols() == 1 ) && close( ptdf.coeff( 0 , 0 ) , -1 , 1e-12 ) ,
	"reference: the PTDF factor of a single line is not -1" );
 }

/*--------------------------------------------------------------------------*/
/* The PTDF matrix: it cannot be computed when the matrix of the
 * susceptances of the nodes but the references is singular (susceptances
 * of opposite sign that cancel out), and the formulation throws instead of
 * using a zero matrix; with no line with susceptance it has no column,
 * also when asked with no argument. A network with a hyperarc and a line
 * with susceptance is accepted, a hyperarc with susceptance is not. */

static void test_net_ptdf( void )
{
 const double B = 1000;
 bool thrown = false;
 try {
  std::unique_ptr< DCNetworkBlock > nb( new_net(
	   write_net( "DCNetworkBlock" , 3 ,
		      { { 0 , 1 , 1 , -B , B } , { 1 , 2 , 1 , -B , B } ,
                        { 0 , 2 , -0.5 , -B , B } } ,
                      { 0 , 0 , 100 } ) , 0 ) );
  }
 catch( std::logic_error & ) { thrown = true; }
 catch( std::exception & ) {}
 check( thrown , "PTDF: a singular matrix of the susceptances does not "
	"throw" );

 try {
  std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
       Block::new_Block( write_net( "DCNetworkBlock" , 3 ,
				    { { 0 , 1 , 0 , -B , B } ,
				      { 1 , 2 , 0 , -B , B } } ,
				    { 0 , 0 , 0 } ) ) ) );
  auto nd = static_cast< DCNetworkBlock::DCNetworkData * >(
					       nb->get_NetworkData() );
  auto ptdf = nd->get_PTDF();
  check( ptdf.cols() == 0 , "PTDF: a pure HVDC network has a column" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "PTDF: a pure HVDC network throws " ) +
	 e.what() );
  }

 auto g = new_group( "NET" , true );
 g.putAtt( "type" , "DCNetworkBlock" );
 auto ND = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 auto BR = g.addDim( "NumberBranches" , 3 );
 put_int( g , "StartLine" , BR , { 0 , 0 , 1 } );
 put_int( g , "EndLine" , BR , { 1 , 2 , 2 } );
 put_int( g , "HyperArcID" , BR , { 0 , 0 , 1 } );
 put( g , "LineSusceptance" , L , { 0 , 5 } );
 put( g , "MaxPowerFlow" , L , { B , B } );
 put( g , "MinPowerFlow" , L , { -B , -B } );
 put( g , "ActiveDemand" , ND , { 0 , 0 , 0 } );
 thrown = false;
 try {
  auto b = Block::new_Block( g );
  thrown = ! b;
  delete b;
  }
 catch( std::exception & ) { thrown = true; }
 check( ! thrown , "PTDF: a hyperarc and a line with susceptance refused" );

 // the same network with the susceptance on the hyperarc
 g = new_group( "NET" , true );
 g.putAtt( "type" , "DCNetworkBlock" );
 ND = g.addDim( "NumberNodes" , 3 );
 L = g.addDim( "NumberLines" , 2 );
 BR = g.addDim( "NumberBranches" , 3 );
 put_int( g , "StartLine" , BR , { 0 , 0 , 1 } );
 put_int( g , "EndLine" , BR , { 1 , 2 , 2 } );
 put_int( g , "HyperArcID" , BR , { 0 , 0 , 1 } );
 put( g , "LineSusceptance" , L , { 5 , 0 } );
 put( g , "MaxPowerFlow" , L , { B , B } );
 put( g , "MinPowerFlow" , L , { -B , -B } );
 put( g , "ActiveDemand" , ND , { 0 , 0 , 0 } );
 thrown = false;
 try {
  auto b = Block::new_Block( g );
  thrown = ! b;
  delete b;
  }
 catch( std::exception & ) { thrown = true; }
 check( thrown , "PTDF: a hyperarc with susceptance accepted" );
 }

/*--------------------------------------------------------------------------*/
/* A change of the demand after the abstract representation is generated,
 * in every formulation, at a node at the end of an HVDC line: a pure HVDC
 * network, whose nodes all have a balance row, and a line with susceptance
 * 0 -> 1 with an HVDC line 0 -> 2; the point that meets the new demand has
 * to be feasible. Then an ACNetworkBlock, whose own active balance row of
 * the node changed has to hold the new demand. */

static void test_net_demand_change( void )
{
 const double B = 1000;
 for( int wf = 0 ; wf < 3 ; ++wf ) {
  auto what = "demand change, " + FORMULATION[ wf ] + ", pure HVDC";
  try {
   std::unique_ptr< DCNetworkBlock > nb( new_net(
	      write_net( "DCNetworkBlock" , 2 , { { 0 , 1 , 0 , -B , B } } ,
			 { 0 , 100 } ) , wf ) );
   std::vector< double > d = { 50 };
   nb->set_active_demand( Block::MF_dbl_sp( d ) , Subset( { 1 } ) , true );
   set_net_point( nb.get() , { 50 , 0 } , { 50 } );
   check( nb->is_feasible() , what + ": the new demand is not met" );
   set_net_point( nb.get() , { 100 , 0 } , { 100 } );
   check( ! nb->is_feasible() , what + ": the old demand is met" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }

  what = "demand change, " + FORMULATION[ wf ] + ", mixed";
  try {
   std::unique_ptr< DCNetworkBlock > nb( new_net(
	      write_net( "DCNetworkBlock" , 3 ,
			 { { 0 , 1 , 10 , -B , B } , { 0 , 2 , 0 , -B , B } } ,
			 { 0 , 100 , 0 } ) , wf ) );
   std::vector< double > d = { 10 };
   nb->set_active_demand( Block::MF_dbl_sp( d ) , Range( 2 , 3 ) );
   set_net_point( nb.get() , { 110 , 0 , 0 } , { 100 , 10 } ,
		  { 0 , -10 , 0 } );
   check( nb->is_feasible() , what + ": the new demand is not met" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 // an ACNetworkBlock of three nodes on a line
 auto g = new_group( "AC" , true );
 g.putAtt( "type" , "ACNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 put_int( g , "StartLine" , L , { 0 , 1 } );
 put_int( g , "EndLine" , L , { 1 , 2 } );
 put( g , "MinPowerFlow" , L , { -100 , -100 } );
 put( g , "MaxPowerFlow" , L , { 100 , 100 } );
 put( g , "LineSusceptance" , L , { 1 , 2 } );
 put( g , "LineRATEA" , L , { 100 , 100 } );
 put( g , "LineReactance" , L , { 0.1 , 0.2 } );
 put( g , "LineResistance" , L , { 0.01 , 0.02 } );
 put( g , "LineMinAngle" , L , { -30 , -30 } );
 put( g , "LineMaxAngle" , L , { 30 , 30 } );
 put( g , "NodeConductance" , N , { 0 , 0 , 0 } );
 put( g , "NodeSusceptance" , N , { 0 , 0 , 0 } );
 put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 , 1.1 } );
 put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 , 0.9 } );
 put( g , "ReactiveDemand" , N , { 0.5 , 0.5 , 0.5 } );
 put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
 const std::string what = "demand change, ACNetworkBlock";
 try {
  std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
						 Block::new_Block( g ) ) );
  for( Index n = 0 ; n < 3 ; ++n ) {
   ab->set_min_node_injection( -10 , n );
   ab->set_max_node_injection( 10 , n );
   ab->set_min_reactive_node_injection( -10 , n , 0 );
   ab->set_max_reactive_node_injection( 10 , n , 0 );
   }
  ab->generate_abstract_variables();
  ab->generate_abstract_constraints();
  std::vector< double > d = { 7 };
  ab->set_active_demand( Block::MF_dbl_sp( d ) , Subset( { 1 } ) , true );
  auto rows = ab->get_static_constraint_v< FRowConstraint >(
						   "AC_power_flow_injection" );
  check( rows && ( rows->size() == 6 ) &&
	 ( ( *rows )[ 1 ].get_lhs() == -7 ) &&
	 ( ( *rows )[ 1 ].get_rhs() == -7 ) &&
	 ( ( *rows )[ 0 ].get_rhs() == -1 ) ,
	 what + ": the active balance of the node does not hold the new "
	 "demand" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/// an ACNetworkBlock of three nodes on a line, with all its data but those
/// whose names are in skip

static netCDF::NcGroup write_AC_line( const std::set< std::string > & skip )
{
 auto g = new_group( "AC" , true );
 g.putAtt( "type" , "ACNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 auto line = [ & ]( const std::string & n , std::vector< double > v ) {
  if( ! skip.contains( n ) )
   put( g , n , L , v );
  };
 auto node = [ & ]( const std::string & n , std::vector< double > v ) {
  if( ! skip.contains( n ) )
   put( g , n , N , v );
  };
 put_int( g , "StartLine" , L , { 0 , 1 } );
 put_int( g , "EndLine" , L , { 1 , 2 } );
 line( "MinPowerFlow" , { -100 , -100 } );
 line( "MaxPowerFlow" , { 100 , 100 } );
 line( "LineSusceptance" , { 1 , 2 } );
 line( "LineRATEA" , { 100 , 100 } );
 line( "LineReactance" , { 0.1 , 0.2 } );
 line( "LineResistance" , { 0.01 , 0.02 } );
 line( "LineMinAngle" , { -30 , -30 } );
 line( "LineMaxAngle" , { 30 , 30 } );
 node( "NodeConductance" , { 0 , 0 , 0 } );
 node( "NodeSusceptance" , { 0 , 0 , 0 } );
 node( "NodeMaxVoltage" , { 1.1 , 1.1 , 1.1 } );
 node( "NodeMinVoltage" , { 0.9 , 0.9 , 0.9 } );
 node( "ReactiveDemand" , { 0.5 , 0.5 , 0.5 } );
 node( "ActiveDemand" , { 1 , 2 , 3 } );
 return( g );
 }

/*--------------------------------------------------------------------------*/
/* The optional data of an ACNetworkBlock that is not in a UCBlock. With no
 * angle bounds, no reactive demand and no bound on the reactive injections
 * the model is generated: the angle differences are not bounded, the
 * reactive balance has right-hand side 0 and the rows of the reactive
 * injections are free until a bound is given, which leaves the other side
 * free. The data with no default (the reactances and the resistances of
 * the lines, the thermal limits and the data of the nodes) are refused
 * with std::invalid_argument when they are missing: the first two when
 * reading, the others when generating, before anything is generated. */

static void test_net_ac_optional_data( void )
{
 std::string what = "AC optional data";
 try {
  std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
   Block::new_Block( write_AC_line( { "LineMinAngle" , "LineMaxAngle" ,
				      "ReactiveDemand" } ) ) ) );
  generate_all( ab.get() );
  auto ri = ab->get_static_constraint_v< BoxConstraint >(
			      "Reactive_Node_Injection_Bound_Const_Network" );
  auto bal = ab->get_static_constraint_v< FRowConstraint >(
						   "AC_power_flow_injection" );
  check( ab->get_s_const_index( "AC_angle_bounds_limit" ) >=
	 ab->get_number_static_constraints() ,
	 what + ": angle differences bounded with no LineMinAngle" );
  check( bal && ( bal->size() == 6 ) && ( ( *bal )[ 4 ].get_lhs() == 0 ) &&
	 ( ( *bal )[ 4 ].get_rhs() == 0 ) ,
	 what + ": the reactive balance with no ReactiveDemand is not 0" );
  check( ri && ( ri->size() == 3 ) &&
	 ( ( *ri )[ 1 ].get_lhs() == -Inf< double >() ) &&
	 ( ( *ri )[ 1 ].get_rhs() == Inf< double >() ) ,
	 what + ": the reactive injections are bounded with no bound" );
  ab->set_min_reactive_node_injection( -3 , 1 , 0 );
  check( ri && ( ( *ri )[ 1 ].get_lhs() == -3 ) &&
	 ( ( *ri )[ 1 ].get_rhs() == Inf< double >() ) &&
	 ( ( *ri )[ 0 ].get_lhs() == -Inf< double >() ) ,
	 what + ": a lower bound of the reactive injection bounds others" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }

 for( const std::string n : { "LineReactance" , "LineResistance" } ) {
  bool refused = false;
  try {
   auto b = Block::new_Block( write_AC_line( { n } ) );
   refused = ! b;
   delete b;
   }
  catch( std::invalid_argument & ) { refused = true; }
  catch( std::exception & ) {}
  check( refused , what + ": no " + n + " is not refused when reading" );
  }

 for( const std::string n : { "LineRATEA" , "NodeMinVoltage" ,
			      "NodeMaxVoltage" , "NodeConductance" ,
			      "NodeSusceptance" } ) {
  bool refused = false;
  try {
   std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
                       Block::new_Block( write_AC_line( { n } ) ) ) );
   ab->generate_abstract_variables();
   try {
    ab->generate_abstract_constraints();
    }
   catch( std::invalid_argument & ) {
    refused = ( ab->get_number_static_constraints() == 0 );
    }
   }
  catch( std::exception & ) {}
  check( refused , what + ": no " + n + " is not refused when "
	 "generating, or something is generated" );
  }
 }

/*--------------------------------------------------------------------------*/
/* The cost of the flows of an OTSNetworkBlock: each priced line has its
 * auxiliary Variable once in the Objective, with the cost of the data as
 * the coefficient, also if the Objective is asked for twice. */

static void test_net_OTS_cost( void )
{
 const double B = 1000;
 auto g = write_net( "OTSNetworkBlock" , 3 ,
		     { { 0 , 1 , 10 , -B , B } , { 1 , 2 , 5 , -B , B } } ,
		     { 0 , 0 , 1 } );
 put( g , "NetworkCost" , g.getDim( "NumberLines" ) , { 2 , 3 } );
 const std::string what = "OTS cost";
 try {
  std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
						 Block::new_Block( g ) ) );
  nb->generate_abstract_variables();
  nb->generate_abstract_constraints();
  nb->generate_objective();
  nb->generate_objective();
  auto lf = static_cast< LinearFunction * >( static_cast< FRealObjective * >(
				       nb->get_objective() )->get_function() );
  const auto & aux = nb->get_auxiliary_variable();
  const std::vector< double > cost = { 2 , 3 };
  for( Index l = 0 ; l < 2 ; ++l ) {
   int n = 0;
   double c = 0;
   for( const auto & [ v , coeff ] : lf->get_v_var() )
    if( v == & aux[ l ] ) {
     ++n;
     c += coeff;
     }
   check( ( n == 1 ) && ( c == cost[ l ] ) , what + ": line " +
	  std::to_string( l ) + " has its cost " + std::to_string( n ) +
	  " times, " + str( c ) + " in all" );
   }
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* The Solution of a DCNetworkBlock holds the auxiliary Variable V_l >= | F_l |
 * of the lines with a NetworkCost, which carry the cost of the flows: a
 * Solution that misses them, written in the Block, leaves them at whatever
 * value they had, and the cost of the point is not that of the solution (a
 * Solver that keeps its solutions as Solution, as PrimalProximalHeur does,
 * then wrote back a point whose cost was not the one it reported). The
 * Solution, its clone and the one deserialized from what it serialized are
 * written on a Block whose Variable have been changed, and the flows, the
 * auxiliary Variable and the value of the Objective must be back. The
 * lines have the minimum flows \p min0 and \p min1, a negative one first:
 * a line whose flow cannot be negative has no auxiliary Variable, its flow
 * carrying its cost, and the file has its flow in AuxiliaryValue. */

static void test_net_cost_solution( double min0 , double min1 )
{
 const double B = 1000;
 auto g =
   write_net( "DCNetworkBlock" , 3 ,
	      { { 0 , 1 , 0 , min0 , B } , { 1 , 2 , 0 , min1 , B } } ,
	      { 0 , 0 , 1 } );
 put( g , "NetworkCost" , g.getDim( "NumberLines" ) , { 2 , 3 } );
 const std::string what =
   "network cost Solution, minimum flows " + str( min0 ) + " , " + str( min1 );
 try {
  std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
						 Block::new_Block( g ) ) );
  nb->generate_abstract_variables();
  nb->generate_abstract_constraints();
  nb->generate_objective();

  const auto & flow = nb->get_power_flow();
  const auto & aux = nb->get_auxiliary_variable();
  const Index na = ( min0 < 0 ) + ( min1 < 0 );
  check( aux.size() == na , what + ": " + std::to_string( aux.size() ) +
			     " auxiliary Variable, not " +
			     std::to_string( na ) );
  if( aux.size() != na )
   return;

  auto lf = static_cast< LinearFunction * >( static_cast< FRealObjective * >(
				       nb->get_objective() )->get_function() );
  auto value = [ & ]( void ) {
   lf->compute( true );
   return( lf->get_value() );
   };

  // a point with V_l > | F_l |, which the Solution has to give back as it is
  const std::vector< double > f = { ( min0 < 0 ) ? -4. : 4. , 7 };
  std::vector< double > v = { 5 , 9 };
  v.resize( na );
  nb->set_power_flow( f );
  nb->set_auxiliary_variable( v );
  const double cost = value();

  std::unique_ptr< Solution > sol( nb->get_Solution( nullptr , false ) );
  std::unique_ptr< Solution > cln( sol->clone() );

  auto sg = new_group( "SOL" );
  sol->serialize( sg );
  // one value for each line, the flow for a line with no auxiliary Variable
  std::vector< double > file( 2 );
  sg.getVar( "AuxiliaryValue" ).getVar( file.data() );
  for( Index l = 0 ; l < 2 ; ++l )
   check( file[ l ] == ( ( l < na ) ? v[ l ] : f[ l ] ) ,
	  what +
	    ": "
	    "AuxiliaryValue of line " +
	    std::to_string( l ) + " is " + str( file[ l ] ) );
  std::unique_ptr< Solution > des( new DCNetworkBlockSolution() );
  des->deserialize( sg );

  auto restored = [ & ]( Solution * s , const std::string & which ) {
   nb->set_power_flow( { 1 , 1 } );
   nb->set_auxiliary_variable( std::vector< double >( na , 1 ) );
   s->write( nb.get() );
   for( Index l = 0 ; l < 2 ; ++l )
    check( ( flow[ l ].get_value() == f[ l ] ) &&
	     ( ( l >= na ) || ( aux[ l ].get_value() == v[ l ] ) ) ,
	   what + ": " + which + " does not write line " +
	   std::to_string( l ) );
   check( value() == cost , what + ": the point " + which + " writes "
	  "costs " + str( value() ) + ", not " + str( cost ) );
   };

  restored( sol.get() , "the Solution" );
  restored( cln.get() , "its clone" );
  restored( des.get() , "the deserialized one" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* Pricing a line after the abstract Variable have been generated with no
 * priced line: a line whose flow can be negative has then no auxiliary
 * Variable to carry its cost, and both set_network_cost() refuse it, while
 * with no such line the cost goes on the flow, also when the Objective is
 * generated afterwards. */

static void test_net_unpriced_cost( void )
{
 const double B = 1000;
 auto make = [ & ]( double min0 ) {
  std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
    Block::new_Block( write_net( "DCNetworkBlock" , 3 ,
				 { { 0 , 1 , 0 , min0 , B } ,
				   { 1 , 2 , 0 , 0 , B } } ,
				 { 0 , 0 , 1 } ) ) ) );
  nb->generate_abstract_variables();
  return( nb );
  };
 auto refused = [ & ]( auto f ) {
  try {
   f();
   }
  catch( std::logic_error & ) {
   return( true );
   }
  return( false );
  };
 const std::vector< double > val = { 2 };
 const std::string what = "network cost on an unpriced network";

 auto nb = make( -B );
 check( refused( [ & ]() {
	 nb->set_network_cost( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
	 } ) ,
	what + ": set_network_cost( range ) prices a two-way line" );
 check( refused( [ & ]() {
	 nb->set_network_cost( Block::MF_dbl_sp( val ) , Subset( { 0 } ) );
	 } ) ,
	what + ": set_network_cost( subset ) prices a two-way line" );

 nb = make( 0 );
 try {
  nb->set_network_cost( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
  nb->generate_objective();
  auto lf = static_cast< LinearFunction * >(
    static_cast< FRealObjective * >( nb->get_objective() )->get_function() );
  const auto idx = lf->is_active( &nb->get_power_flow()[ 0 ] );
  check( ( idx != Inf< Index >() ) && ( lf->get_coefficient( idx ) == 2 ) ,
	 what + ": the cost of a one-way line is not on its flow" );
  }
 catch( std::exception & e ) {
  check( false , what + ": a one-way line priced throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* A line whose flow can be negative has an auxiliary Variable if and only if
 * it has a cost, so that once the abstract Variable have been generated the
 * cost of such a line cannot become zero or nonzero, and both
 * set_network_cost() refuse it, while the cost of the line that has one can
 * change to another nonzero value, also when the Objective is generated. */

static void test_net_cost_flip( void )
{
 const double B = 1000;
 auto g = write_net( "DCNetworkBlock" , 3 ,
		     { { 0 , 1 , 0 , -B , B } , { 1 , 2 , 0 , -B , B } } ,
		     { 0 , 0 , 1 } );
 put( g , "NetworkCost" , g.getDim( "NumberLines" ) , { 2 , 0 } );
 const std::string what = "network cost flip";
 auto refused = [ & ]( auto f ) {
  try {
   f();
   }
  catch( std::logic_error & ) {
   return( true );
   }
  return( false );
  };
 try {
  std::unique_ptr< DCNetworkBlock > nb(
    dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) ) );
  nb->generate_abstract_variables();
  nb->generate_abstract_constraints();
  nb->generate_objective();
  check(
    ( nb->get_auxiliary_variable().size() == 1 ) &&
      nb->has_auxiliary_variable( 0 ) &&
      ( ! nb->has_auxiliary_variable( 1 ) ) ,
    what + ": the auxiliary Variable is not that of the priced line only" );

  const std::vector< double > three = { 3 } , zero = { 0 } , four = { 4 };
  check( ! refused( [ & ]() {
   nb->set_network_cost( Block::MF_dbl_sp( three ) , Range( 0 , 1 ) );
   } ) ,
	 what + ": a priced line cannot change its cost, range" );
  check( ! refused( [ & ]() {
   nb->set_network_cost( Block::MF_dbl_sp( four ) , Subset( { 0 } ) );
   } ) ,
	 what + ": a priced line cannot change its cost, subset" );
  auto lf = static_cast< LinearFunction * >(
    static_cast< FRealObjective * >( nb->get_objective() )->get_function() );
  const auto idx = lf->is_active( &nb->get_auxiliary_variable()[ 0 ] );
  check( ( idx != Inf< Index >() ) && ( lf->get_coefficient( idx ) == 4 ) ,
	 what + ": the new cost is not on the auxiliary Variable" );

  check( refused( [ & ]() {
	  nb->set_network_cost( Block::MF_dbl_sp( zero ) , Range( 0 , 1 ) );
	  } ) ,
	 what + ": set_network_cost( range ) takes a cost to zero" );
  check( refused( [ & ]() {
	  nb->set_network_cost( Block::MF_dbl_sp( zero ) , Subset( { 0 } ) );
	  } ) ,
	 what + ": set_network_cost( subset ) takes a cost to zero" );
  check( refused( [ & ]() {
	  nb->set_network_cost( Block::MF_dbl_sp( three ) , Range( 1 , 2 ) );
	  } ) ,
	 what + ": set_network_cost( range ) prices a line with no cost" );
  check( refused( [ & ]() {
	  nb->set_network_cost( Block::MF_dbl_sp( three ) , Subset( { 1 } ) );
	  } ) ,
	 what + ": set_network_cost( subset ) prices a line with no cost" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* The voltage angle of the KIRCHHOFF formulation exists only for a node that
 * is an end of a line with nonzero susceptance: node 3 here is the end of an
 * HVDC line only and node 4 of none, so the group "voltage_angle" has the
 * three angles of nodes 0, 1 and 2 and not five, while the rows that use
 * them and the reference angle are generated all the same. A network of HVDC
 * lines only has no angle at all. */

static void test_net_angles( void )
{
 const double B = 1000;
 const std::string what = "voltage angles";
 auto make = [ & ]( Index N , const std::vector< NetLine > & lines ,
		    const std::vector< double > & demand ) {
  std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
    Block::new_Block( write_net( "DCNetworkBlock" , N , lines , demand ) ) ) );
  nb->generate_abstract_variables();
  nb->generate_abstract_constraints();
  return( nb );
  };
 try {
  auto nb =
    make( 5 ,
	  { { 0 , 1 , 10 , -B , B } , { 1 , 2 , 5 , -B , B } ,
	    { 2 , 3 , 0 , -B , B } } ,
	  { 0 , 0 , 0 , 1 , 0 } );
  auto ang = nb->get_static_variable_v< ColVariable >( "voltage_angle" );
  check( ang && ( ang->size() == 3 ) , what +
					": not the angles of the three "
					"nodes of a line with susceptance" );
  auto ra = nb->get_static_constraint_v< BoxConstraint >( "reference_angle" );
  check( ra && ( ra->size() == 1 ) , what + ": not one reference angle" );

  nb = make( 3 , { { 0 , 1 , 0 , -B , B } , { 1 , 2 , 0 , -B , B } } ,
	     { 0 , 0 , 1 } );
  check( ! nb->get_static_variable_v< ColVariable >( "voltage_angle" ) ,
	 what + ": a network of HVDC lines has an angle" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* A negative NetworkCost leaves V_l >= | F_l | unbounded above in the
 * Objective: it is refused when read and by both set_network_cost(), while
 * a zero cost is accepted. */

static void test_net_negative_cost( void )
{
 const double B = 1000;
 auto make = [ & ]( const std::vector< double > & cost ) {
  auto g = write_net( "DCNetworkBlock" , 3 ,
		      { { 0 , 1 , 10 , -B , B } , { 1 , 2 , 5 , -B , B } } ,
		      { 0 , 0 , 1 } );
  put( g , "NetworkCost" , g.getDim( "NumberLines" ) , cost );
  DCNetworkBlock * nb = nullptr;
  try {
   nb = dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) );
   }
  catch( std::exception & ) {}
  return( nb );
  };

 auto nb = make( { 2 , -1 } );
 check( ! nb , "network cost -1: accepted when read" );
 delete nb;

 nb = make( { 2 , 0 } );
 if( ! nb ) {
  check( false , "network cost 0: refused when read" );
  return;
  }
 nb->generate_abstract_variables();
 nb->generate_abstract_constraints();
 nb->generate_objective();
 auto throws = [ & ]( auto f ) {
  try {
   f();
   }
  catch( std::invalid_argument & ) {
   return( true );
   }
  return( false );
  };
 std::vector< double > val = { -1 };
 check( throws( [ & ]() { nb->set_network_cost( Block::MF_dbl_sp( val ) ,
						Range( 1 , 2 ) ); } ) ,
	"network cost: set_network_cost( range ) accepts -1" );
 check( throws( [ & ]() { nb->set_network_cost( Block::MF_dbl_sp( val ) ,
						Subset( { 1 } ) ); } ) ,
	"network cost: set_network_cost( subset ) accepts -1" );
 val = { 4 };
 check( ! throws( [ & ]() {
  nb->set_network_cost( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
  } ) ,
	"network cost: set_network_cost( range ) refuses 4" );
 delete nb;
 }

/*--------------------------------------------------------------------------*/
/* The dual prices of the flow limits: for a line with a design variable
 * and a nonzero minimum flow the two sides are two rows, whose duals
 * (>= 0 for the upper one, <= 0 for the lower one) add up to the price of
 * the line, with the sign that the dual of the bound of a line with no
 * design variable has. Setting the prices is the inverse: the price of a
 * line with a design variable goes, by its sign, to the upper row or to
 * the lower side (the lower row, or the lower half of the bound), and 0 to
 * the other side, so that the prices set are those read back. */

static void test_net_dual_prices( void )
{
 auto g = write_net( "DCNetworkBlock" , 3 ,
		     { { 0 , 1 , 0 , -5 , 5 } , { 1 , 2 , 0 , 0 , 6 } ,
		       { 0 , 2 , 0 , -7 , 7 } } , { 0 , 0 , 1 } );
 const std::string what = "dual prices";
 try {
  std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
						 Block::new_Block( g ) ) );
  std::vector< ColVariable > x( 2 );
  Subset which = { 0 , 1 };
  nb->set_design_variables( & x , & which );
  SimpleConfiguration< int > kirchhoff( 2 );
  nb->generate_abstract_variables( & kirchhoff );
  nb->generate_abstract_constraints();
  auto up = nb->get_static_constraint_v< FRowConstraint >(
						 "Power_flow_limit_design" );
  auto lo = nb->get_static_constraint_v< FRowConstraint >(
					     "Power_flow_limit_design_min" );
  auto box = nb->get_static_constraint_v< BoxConstraint >(
							"Power_flow_limit" );
  if( ! ( up && lo && box && ( up->size() == 2 ) && ( lo->size() == 1 ) ) ) {
   check( false , what + ": the rows of the flow limits" );
   return;
   }
  ( *up )[ 0 ].set_dual( 0 );    // line 0: lower row active
  ( *lo )[ 0 ].set_dual( -3 );
  ( *up )[ 1 ].set_dual( 4 );    // line 1: upper row active
  ( *box )[ 1 ].set_dual( 0 );   // its lower half, a bound
  ( *box )[ 2 ].set_dual( -2 );  // line 2: no design, lower bound active
  std::vector< double > dp;
  nb->get_dual_prices( dp );
  check( ( dp.size() == 3 ) && ( dp[ 0 ] == -3 ) && ( dp[ 1 ] == 4 ) &&
	 ( dp[ 2 ] == -2 ) , what + ": " + str( dp[ 0 ] ) + " , " +
	 str( dp[ 1 ] ) + " , " + str( dp[ 2 ] ) + " instead of -3 , 4 , -2" );

  // line 0 upper row active, line 1 lower half of its bound active
  nb->set_dual_prices( { 2 , -1 , 3 } );
  check( ( ( *up )[ 0 ].get_dual() == 2 ) &&
	 ( ( *lo )[ 0 ].get_dual() == 0 ) &&
	 ( ( *up )[ 1 ].get_dual() == 0 ) &&
	 ( ( *box )[ 1 ].get_dual() == -1 ) &&
	 ( ( *box )[ 2 ].get_dual() == 3 ) ,
	 what + ": the prices set are not on the active sides" );
  nb->get_dual_prices( dp );
  check( ( dp.size() == 3 ) && ( dp[ 0 ] == 2 ) && ( dp[ 1 ] == -1 ) &&
	 ( dp[ 2 ] == 3 ) , what + ": set and read back as " +
	 str( dp[ 0 ] ) + " , " + str( dp[ 1 ] ) + " , " + str( dp[ 2 ] ) +
	 " instead of 2 , -1 , 3" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* Several nodes and no line (NumberLines == 0, no data of the lines): each
 * node is an island, whose injection has to equal its demand in every
 * formulation, also with ReferenceNode not 0, a node with neither demand
 * nor injection, after a change of the demand and for an ACNetworkBlock;
 * the data are written and read back, and the dual prices are none. */

static void test_net_no_lines( void )
{
 for( Index ref : { 0 , 2 } )
  for( int wf = 0 ; wf < 3 ; ++wf ) {
   const auto what = "no line, " + FORMULATION[ wf ] + ", ReferenceNode " +
                     std::to_string( ref );
   try {
    std::unique_ptr< DCNetworkBlock > nb( new_net(
	  write_net( "DCNetworkBlock" , 3 , { } , { 10 , 20 , 0 } , ref ) ,
	  wf ) );
    check( nb->get_number_lines() == 0 , what + ": lines read" );
    set_net_point( nb.get() , { 10 , 20 , 0 } , { } );
    check( nb->is_feasible() , what + ": the islands are not balanced" );
    set_net_point( nb.get() , { 30 , 0 , 0 } , { } );
    check( ! nb->is_feasible() , what + ": power moves with no line" );
    set_net_point( nb.get() , { 10 , 20 , 5 } , { } );
    check( ! nb->is_feasible() , what + ": an injection with no demand" );

    std::vector< double > d = { 5 };
    nb->set_active_demand( Block::MF_dbl_sp( d ) , Subset( { 1 } ) , true );
    set_net_point( nb.get() , { 10 , 5 , 0 } , { } );
    check( nb->is_feasible() , what + ": the new demand is not met" );
    set_net_point( nb.get() , { 10 , 20 , 0 } , { } );
    check( ! nb->is_feasible() , what + ": the old demand is met" );

    std::vector< double > dp( 1 , 1 );
    nb->get_dual_prices( dp );
    check( dp.empty() , what + ": dual prices of no line" );
    }
   catch( std::exception & e ) {
    check( false , what + ": throws " + e.what() );
    }
   }

 auto b = round_trip( write_net( "DCNetworkBlock" , 3 , { } ,
                                 { 10 , 20 , 0 } , 2 ) , "no line" );
 auto nb = dynamic_cast< DCNetworkBlock * >( b );
 check( nb && ( nb->get_number_nodes() == 3 ) &&
        ( nb->get_number_lines() == 0 ) ,
        "no line: the network read back" );
 delete b;

 // an ACNetworkBlock of two nodes and no line: the active and the reactive
 // balance of each node only have its injection and its voltage
 auto g = write_net( "ACNetworkBlock" , 2 , { } , { 1 , 2 } );
 auto N = g.getDim( "NumberNodes" );
 put( g , "NodeConductance" , N , { 0 , 0 } );
 put( g , "NodeSusceptance" , N , { 0 , 0 } );
 put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 } );
 put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 } );
 put( g , "ReactiveDemand" , N , { 0.5 , 0.5 } );
 const std::string what = "no line, ACNetworkBlock";
 try {
  std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
						 Block::new_Block( g ) ) );
  check( ab != nullptr , what + ": not read" );
  if( ! ab )
   return;
  for( Index n = 0 ; n < 2 ; ++n ) {
   ab->set_min_node_injection( -10 , n );
   ab->set_max_node_injection( 10 , n );
   ab->set_min_reactive_node_injection( -10 , n , 0 );
   ab->set_max_reactive_node_injection( 10 , n , 0 );
   }
  ab->generate_abstract_variables();
  ab->generate_abstract_constraints();
  auto rows = ab->get_static_constraint_v< FRowConstraint >(
						   "AC_power_flow_injection" );
  bool ok = rows && ( rows->size() == 4 );
  for( Index i = 0 ; ok && ( i < 4 ) ; ++i )
   ok = ( ( *rows )[ i ].get_function()->get_num_active_var() == 2 ) &&
        ( ( *rows )[ i ].get_lhs() == ( i < 2 ? - double( i + 1 ) : -0.5 ) );
  check( ok , what + ": the balances of the nodes" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/// ThermalUnitBlock and NuclearUnitBlock, with all the data and with the
/// fewest

static void test_RT_thermal( void )
{
 // all the data the test writes, over 3 instants
 TUData d;
 d.T = 3;
 d.minP = 2;
 d.maxP = 8;
 d.ru = 3;
 d.rd = 4;
 d.su = 5;
 d.sd = 6;
 d.initUD = 2;
 d.initP = 4;
 d.minUp = 3;
 d.minDown = 2;
 d.lin = { 1 , 2 , 3 };
 d.quad = { 0.1 , 0.2 , 0.3 };
 d.cnst = { 4 , 5 , 6 };
 d.suc = { 7 , 8 , 9 };
 d.sdc = { 1 , 0 , 1 };
 d.tierL = { 1 , 3 };
 d.tierK = { 2 , 5 };
 d.scale = 2;
 auto g = new_group( "TU" , true );
 write_TU( g , d );
 {
  auto nd = g.getDim( "NumberIntervals" );
  put( g , "PrimaryRho" , nd , { 0.1 , 0.1 , 0.2 } );
  put( g , "SecondaryRho" , nd , { 0.2 , 0.1 , 0.1 } );
  put( g , "Availability" , nd , { 1 , 1 , 0.75 } );
  put( g , "FixedConsumption" , nd , { 0.5 , 0.5 , 0.5 } );
  put( g , "InertiaCommitment" , nd , { 1 , 2 , 3 } );
  }
 auto b = dynamic_cast< ThermalUnitBlock * >( round_trip( g , "thermal" ) );
 if( b ) {
  check( b->get_time_horizon() == 3 , "thermal: time horizon" );
  check( b->get_min_up_time() == 3 , "thermal: MinUpTime" );
  check( b->get_min_down_time() == 2 , "thermal: MinDownTime" );
  check( b->get_init_up_down_time() == 2 , "thermal: InitUpDownTime" );
  check( b->get_initial_power() == 4 , "thermal: InitialPower" );
  check( b->get_scale() == 2 , "thermal: Scale" );
  check( b->get_delta_ramp_up( 1 ) == 3 , "thermal: DeltaRampUp" );
  check( b->get_delta_ramp_down( 2 ) == 4 , "thermal: DeltaRampDown" );
  check( b->get_linear_term( 2 ) == 3 , "thermal: LinearTerm" );
  check( b->get_quad_term( 1 ) == 0.2 , "thermal: QuadTerm" );
  check( b->get_const_term( 0 ) == 4 , "thermal: ConstTerm" );
  check( b->get_start_up_cost() == std::vector< double >( { 7 , 8 , 9 } ) ,
	 "thermal: StartUpCost" );
  check( ( b->get_start_up_tier_delay() ==
           std::vector< Block::Index >( { 1 , 3 } ) ) &&
         ( b->get_start_up_tier_cost() ==
           std::vector< double >( { 2 , 5 } ) ) ,
	 "thermal: StartUpTierDelay and StartUpTierCost" );
  check( b->get_shut_down_cost() == std::vector< double >( { 1 , 0 , 1 } ) ,
	 "thermal: ShutDownCost" );
  check( b->get_availability( 2 ) == 0.75 , "thermal: Availability" );
  check( b->get_max_power( 0 ) == 8 , "thermal: MaxPower" );
  check( b->get_min_power( 2 ) == 2 , "thermal: MinPower" );
  check( b->get_start_up_limit()[ 0 ] == 5 , "thermal: StartUpLimit" );
  check( b->get_shut_down_limit()[ 0 ] == 6 , "thermal: ShutDownLimit" );
  check( b->get_primary_rho()[ 2 ] == 0.2 , "thermal: PrimaryRho" );
  delete b;
  }

 // the fewest data over a single instant: the optional costs stay empty
 g = new_group( "TU" , true );
 g.putAtt( "type" , "ThermalUnitBlock" );
 g.addDim( "TimeHorizon" , 1 );
 put( g , "MinPower" , 0 );
 put( g , "MaxPower" , 5 );
 b = dynamic_cast< ThermalUnitBlock * >( round_trip( g , "thermal, fewest" ) );
 if( b ) {
  check( b->get_time_horizon() == 1 , "thermal, fewest: time horizon" );
  // the costs not given are 0, and a free shut-down keeps its vector empty
  check( ( b->get_linear_term( 0 ) == 0 ) && ( b->get_quad_term( 0 ) == 0 ) &&
	 ( b->get_const_term( 0 ) == 0 ) ,
	 "thermal, fewest: the costs not given are not 0" );
  check( std::all_of( b->get_start_up_cost().begin() ,
		      b->get_start_up_cost().end() ,
		      []( double c ) { return( c == 0 ); } ) ,
	 "thermal, fewest: StartUpCost" );
  check( b->get_shut_down_cost().empty() , "thermal, fewest: ShutDownCost" );
  check( b->get_max_power( 0 ) == 5 , "thermal, fewest: MaxPower" );
  check( b->get_scale() == 1 , "thermal, fewest: Scale" );
  delete b;
  }

 // a nuclear unit, with power bands
 d.nuclear = true;
 d.scale = 1;
 d.bands = { 4 , 6 };
 d.modT = 3;
 d.initMod = 2;
 d.mru = 1;
 d.mrd = 2;
 g = new_group( "NU" , true );
 write_TU( g , d );
 auto nb = dynamic_cast< NuclearUnitBlock * >( round_trip( g , "nuclear" ) );
 if( nb ) {
  check( nb->get_min_up_time() == 3 , "nuclear: MinUpTime" );
  check( nb->get_linear_term( 1 ) == 2 , "nuclear: LinearTerm" );
  delete nb;
  }
 }

/*--------------------------------------------------------------------------*/
/// HydroUnitBlock, one reservoir and one arc, and with the fewest data

static void test_RT_hydro( void )
{
 auto g = new_group( "HU" , true );
 g.putAtt( "type" , "HydroUnitBlock" );
 auto T = g.addDim( "TimeHorizon" , 3 );
 auto R = g.addDim( "NumberReservoirs" , 1 );
 auto A = g.addDim( "NumberArcs" , 1 );
 put_int( g , "StartArc" , A , { 0 } );
 put_int( g , "EndArc" , A , { 1 } );
 put( g , "Inflows" , { R , T } , { 1 , 2 , 3 } );
 put( g , "MinFlow" , { T , A } , { 0 , 0 , 0 } );
 put( g , "MaxFlow" , { T , A } , { 10 , 10 , 10 } );
 put( g , "MinPower" , { T , A } , { 0 , 0 , 0 } );
 put( g , "MaxPower" , { T , A } , { 20 , 20 , 20 } );
 put( g , "LinearTerm" , A , { 2 } );
 put( g , "ConstantTerm" , A , { 0 } );
 put( g , "InitialVolumetric" , R , { 50 } );
 put( g , "MinVolumetric" , { R , T } , { 0 , 0 , 0 } );
 put( g , "MaxVolumetric" , { R , T } , { 100 , 100 , 100 } );
 auto b = dynamic_cast< HydroUnitBlock * >( round_trip( g , "hydro" ) );
 if( b ) {
  check( b->get_time_horizon() == 3 , "hydro: time horizon" );
  check( b->get_number_reservoirs() == 1 , "hydro: NumberReservoirs" );
  check( b->get_number_generators() == 1 , "hydro: NumberArcs" );
  check( b->get_initial_volumetric( 0 ) == 50 , "hydro: InitialVolumetric" );
  delete b;
  }
 }

/*--------------------------------------------------------------------------*/
/// BatteryUnitBlock, IntermittentUnitBlock and SlackUnitBlock

static void test_RT_other_units( void )
{
 auto g = new_group( "BU" , true );
 g.putAtt( "type" , "BatteryUnitBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 put( g , "MinStorage" , T , { 0 , 0 } );
 put( g , "MaxStorage" , T , { 10 , 10 } );
 put( g , "MaxPower" , T , { 5 , 5 } );
 put( g , "MinPower" , T , { -4 , -4 } );
 put( g , "InitialStorage" , 3 );
 put( g , "StoringBatteryRho" , T , { 0.8 , 0.8 } );
 put( g , "ExtractingBatteryRho" , T , { 0.9 , 0.9 } );
 put( g , "Cost" , T , { 1 , 2 } );
 auto b = round_trip( g , "battery" );
 if( auto bb = dynamic_cast< BatteryUnitBlock * >( b ) ) {
  check( bb->get_time_horizon() == 2 , "battery: time horizon" );
  check( bb->get_initial_storage() == 3 , "battery: InitialStorage" );
  check( bb->get_max_power( 1 ) == 5 , "battery: MaxPower" );
  check( bb->get_min_power( 0 ) == -4 , "battery: MinPower" );
  }
 delete b;

 g = new_group( "IU" , true );
 g.putAtt( "type" , "IntermittentUnitBlock" );
 T = g.addDim( "TimeHorizon" , 2 );
 put( g , "MaxPower" , T , { 7 , 3 } );
 b = round_trip( g , "intermittent" );
 if( auto ib = dynamic_cast< IntermittentUnitBlock * >( b ) ) {
  check( ib->get_max_power( 0 ) == 7 , "intermittent: MaxPower" );
  check( ib->get_max_power( 1 ) == 3 , "intermittent: MaxPower" );
  check( ib->get_min_power( 1 ) == 0 , "intermittent: MinPower" );
  }
 delete b;

 g = new_group( "IU" , true );
 g.putAtt( "type" , "IntermittentUnitBlock" );
 T = g.addDim( "TimeHorizon" , 1 );
 put( g , "MaxPower" , T , { 2 } );
 put( g , "InvestmentCost" , 5 );
 put( g , "MaxCapacityDesign" , 1 );
 put( g , "Scale" , 2 );
 b = round_trip( g , "intermittent, design" );
 if( auto ib = dynamic_cast< IntermittentUnitBlock * >( b ) )
  check( ib->get_scale() == 2 , "intermittent, design: Scale" );
 delete b;

 g = new_group( "SU" , true );
 g.putAtt( "type" , "SlackUnitBlock" );
 T = g.addDim( "TimeHorizon" , 2 );
 put( g , "MaxPower" , T , { 100 , 100 } );
 put( g , "ActivePowerCost" , T , { 1000 , 1000 } );
 b = round_trip( g , "slack" );
 if( auto sb = dynamic_cast< SlackUnitBlock * >( b ) )
  check( sb->get_max_power( 1 ) == 100 , "slack: MaxPower" );
 delete b;

 g = new_group( "SU" , true );  // with no data at all but the horizon
 g.putAtt( "type" , "SlackUnitBlock" );
 g.addDim( "TimeHorizon" , 1 );
 delete round_trip( g , "slack, fewest" );
 }

/*--------------------------------------------------------------------------*/
/// DCNetworkBlock and ACNetworkBlock with their own NetworkData, and
/// ECNetworkBlock

static void test_RT_networks( void )
{
 auto write_DC = [ & ]( netCDF::NcGroup g , const std::string & type ) {
  g.putAtt( "type" , type );
  auto N = g.addDim( "NumberNodes" , 3 );
  auto L = g.addDim( "NumberLines" , 2 );
  put_int( g , "StartLine" , L , { 0 , 1 } );
  put_int( g , "EndLine" , L , { 1 , 2 } );
  put( g , "MinPowerFlow" , L , { -5 , -6 } );
  put( g , "MaxPowerFlow" , L , { 5 , 6 } );
  put( g , "LineSusceptance" , L , { 0 , 2 } );
  put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
  return( N );
  };

 auto g = new_group( "DC" , true );
 write_DC( g , "DCNetworkBlock" );
 auto b = round_trip( g , "DC network" );
 if( auto nb = dynamic_cast< DCNetworkBlock * >( b ) ) {
  check( nb->get_NetworkData() &&
	 ( nb->get_NetworkData()->get_number_nodes() == 3 ) ,
	 "DC network: NumberNodes" );
  auto nd = dynamic_cast< DCNetworkBlock::DCNetworkData * >(
					    nb->get_NetworkData() );
  check( nd && ( nd->get_number_lines() == 2 ) ,
	 "DC network: NumberLines" );
  auto ad = nb->get_active_demand( 0 );
  check( ad && ( ad[ 2 ] == 3 ) , "DC network: ActiveDemand" );
  }
 delete b;

 g = new_group( "DC" , true );  // a single node: no line at all
 g.putAtt( "type" , "DCNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 1 );
 put( g , "ActiveDemand" , N , { 4 } );
 delete round_trip( g , "DC network, one node" );

 g = new_group( "AC" , true );
 N = write_DC( g , "ACNetworkBlock" );
 {
  auto L = g.getDim( "NumberLines" );
  put( g , "LineReactance" , L , { 0.1 , 0.2 } );
  put( g , "LineResistance" , L , { 0.01 , 0.02 } );
  put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 , 1.1 } );
  put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 , 0.9 } );
  put( g , "ReactiveDemand" , N , { 0.5 , 0.5 , 0.5 } );
  }
 delete round_trip( g , "AC network" );

 g = new_group( "OTS" , true );
 write_DC( g , "OTSNetworkBlock" );
 put( g , "SwitchingCost" , g.getDim( "NumberLines" ) , { 3 , 4 } );
 delete round_trip( g , "OTS network" );

 g = new_group( "EC" , true );
 g.putAtt( "type" , "ECNetworkBlock" );
 auto I = g.addDim( "NumberIntervals" , 2 );
 N = g.addDim( "NumberNodes" , 2 );  // an energy community of two users
 put( g , "BuyPrice" , I , { 3 , 4 } );
 put( g , "SellPrice" , I , { 1 , 1 } );
 put( g , "PeakTariff" , 2 );
 put( g , "ActiveDemand" , { I , N } , { 5 , 6 , 7 , 8 } );
 delete round_trip( g , "EC network" );
 }

/*--------------------------------------------------------------------------*/
/// a UCBlock with one unit of each kind on two nodes, over two instants

static netCDF::NcGroup write_UC_units( void )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 5 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto L = g.addDim( "NumberLines" , 1 );
 auto G = g.addDim( "NumberElectricalGenerators" , 5 );
 put_int( g , "StartLine" , L , { 0 } );
 put_int( g , "EndLine" , L , { 1 } );
 put( g , "MinPowerFlow" , L , { -10 } );
 put( g , "MaxPowerFlow" , L , { 10 } );
 put( g , "ActivePowerDemand" , { N , T } , { 3 , 4 , 5 , 6 } );
 put_int( g , "GeneratorNode" , G , { 0 , 1 , 0 , 1 , 0 } );

 TUData d;
 d.T = 2;
 d.lin = { 1 , 2 };
 d.initUD = -1;
 auto u = g.addGroup( "UnitBlock_0" );
 write_TU( u , d );

 u = g.addGroup( "UnitBlock_1" );
 u.putAtt( "type" , "HydroUnitBlock" );
 auto R = u.addDim( "NumberReservoirs" , 1 );
 auto A = u.addDim( "NumberArcs" , 1 );
 put_int( u , "StartArc" , A , { 0 } );
 put_int( u , "EndArc" , A , { 1 } );
 put( u , "Inflows" , { R , T } , { 1 , 2 } );
 put( u , "MaxFlow" , { T , A } , { 10 , 10 } );
 put( u , "MaxPower" , { T , A } , { 20 , 20 } );
 put( u , "LinearTerm" , A , { 2 } );
 put( u , "InitialVolumetric" , R , { 50 } );
 put( u , "MaxVolumetric" , { R , T } , { 100 , 100 } );

 u = g.addGroup( "UnitBlock_2" );
 u.putAtt( "type" , "BatteryUnitBlock" );
 put( u , "MinStorage" , T , { 0 , 0 } );
 put( u , "MaxStorage" , T , { 10 , 10 } );
 put( u , "MaxPower" , T , { 5 , 5 } );

 u = g.addGroup( "UnitBlock_3" );
 u.putAtt( "type" , "IntermittentUnitBlock" );
 put( u , "MaxPower" , T , { 7 , 3 } );

 u = g.addGroup( "UnitBlock_4" );
 u.putAtt( "type" , "SlackUnitBlock" );
 put( u , "MaxPower" , T , { 100 , 100 } );
 put( u , "ActivePowerCost" , T , { 1000 , 1000 } );

 return( g );
 }

/*--------------------------------------------------------------------------*/
/// UCBlock with no unit, and with one unit of each kind on two nodes

static void test_RT_UCBlock( void )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 0 );
 auto one = g.addDim( "NumberNodes" , 1 );
 put( g , "ActivePowerDemand" , { one , T } , { 0 , 0 } );
 auto b = dynamic_cast< UCBlock * >( round_trip( g , "UCBlock, no unit" ) );
 if( b ) {
  check( b->get_number_units() == 0 , "UCBlock, no unit: NumberUnits" );
  check( b->get_time_horizon() == 2 , "UCBlock, no unit: TimeHorizon" );
  try {
   generate_all( b );
   }
  catch( std::exception & e ) {
   check( false , std::string( "UCBlock, no unit: the abstract "
			       "representation throws " ) + e.what() );
   }
  delete b;
  }

 g = write_UC_units();
 b = dynamic_cast< UCBlock * >( round_trip( g , "UCBlock, two nodes" ) );
 if( b ) {
  check( b->get_number_units() == 5 , "UCBlock: NumberUnits" );
  check( b->get_number_nodes() == 2 , "UCBlock: NumberNodes" );
  check( b->get_generator_node() ==
	 std::vector< Index >( { 0 , 1 , 0 , 1 , 0 } ) ,
	 "UCBlock: GeneratorNode" );
  check( dynamic_cast< ThermalUnitBlock * >( b->get_unit_block( 0 ) ) &&
	 dynamic_cast< HydroUnitBlock * >( b->get_unit_block( 1 ) ) &&
	 dynamic_cast< BatteryUnitBlock * >( b->get_unit_block( 2 ) ) &&
	 dynamic_cast< IntermittentUnitBlock * >( b->get_unit_block( 3 ) ) &&
	 dynamic_cast< SlackUnitBlock * >( b->get_unit_block( 4 ) ) ,
	 "UCBlock: the kinds of the units" );
  check( b->get_number_networks() == 2 , "UCBlock: NumberNetworks" );
  delete b;
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------------- SETTERS ---------------------------------*/
/*--------------------------------------------------------------------------*/
/// the Modification the FakeSolver received, GroupModification unpacked

static void flatten( const sp_Mod & m ,
		     std::vector< sp_Mod > & out )
{
 if( auto gm = std::dynamic_pointer_cast< const GroupModification >( m ) ) {
  for( const auto & s : gm->sub_Modifications() )
   flatten( s , out );
  }
 else
  out.push_back( m );
 }

static std::vector< sp_Mod > received( FakeSolver * fs )
{
 std::vector< sp_Mod > out;
 for( const auto & m : fs->get_Modification_list() )
  flatten( m , out );
 return( out );
 }

/*--------------------------------------------------------------------------*/
/// the physical Modification of the given type among those received

static int count_TUB_mods( FakeSolver * fs , int type )
{
 int n = 0;
 for( const auto & m : received( fs ) )
  if( auto um = std::dynamic_pointer_cast< const UnitBlockMod >( m ) )
   if( um->type() == type )
    ++n;
 return( n );
 }

/*--------------------------------------------------------------------------*/
/// the coefficients of the Objective of the unit on the Variable v

static double lin_coef( ThermalUnitBlock * tub , const ColVariable * v )
{
 auto qf = static_cast< DQuadFunction * >(
	   static_cast< FRealObjective * >( tub->get_objective() )
                                                         ->get_function() );
 return( qf->get_linear_coefficient( qf->is_active( v ) ) );
 }

static double quad_coef( ThermalUnitBlock * tub , const ColVariable * v )
{
 auto qf = static_cast< DQuadFunction * >(
	   static_cast< FRealObjective * >( tub->get_objective() )
                                                         ->get_function() );
 return( qf->get_quadratic_coefficient( qf->is_active( v ) ) );
 }

/*--------------------------------------------------------------------------*/
/* The cost setters of a ThermalUnitBlock, both in the Range and in the
 * Subset form: the FakeSolver receives the physical Modification, the data
 * change, and so does the Objective, which carries the cost of one copy. An
 * unchanged value issues nothing, eNoMod changes without issuing and eDryRun
 * does not change. The DP Solver attached to the unit follows every change. */

static void test_setters_thermal( double scale )
{
 const auto what = "setters, scale " + str( scale );
 TUData d;
 d.T = 3;
 d.maxP = d.su = d.sd = d.ru = d.rd = 5;
 d.initUD = -10;
 d.lin = { -10 , -10 , -10 };
 d.quad = { 0 , 0 , 0 };
 d.cnst = { 1 , 1 , 1 };
 d.suc = { 2 , 2 , 2 };
 d.sdc = { 1 , 1 , 1 };
 d.scale = scale;
 auto tub = new_TU( d );
 generate_all( tub );

 auto fs = new WeightFakeSolver();
 tub->register_Solver( fs );
 auto dp = Solver::new_Solver( "ThermalUnitExtDPSolver" );
 tub->register_Solver( dp );
 fs->get_Modification_list().clear();

 auto p = tub->get_active_power( 0 );
 auto u = tub->get_commitment( 0 );
 auto v = tub->get_start_up();
 auto w = tub->get_shut_down();

 auto resolve = [ & ]( const std::string & when ) {
  const int status = dp->compute();
  const auto bf = brute_force( d , std::vector< int >( d.T , -1 ) );
  check( ( status == Solver::kOK ) && close( dp->get_ub() , bf ) ,
	 what + ", " + when + ": the DP gives " + str( dp->get_ub() ) +
	 " instead of " + str( bf ) );
  };
 resolve( "at the start" );

 // linear term, Range
 std::vector< double > val = { 3 , 4 };
 tub->set_linear_term( Block::MF_dbl_sp( val ) , Range( 1 , 3 ) );
 d.lin = { -10 , 3 , 4 };
 check( count_TUB_mods( fs , ThermalUnitBlockMod::eSetLinT ) == 1 ,
	what + ": set_linear_term( Range ) issues no eSetLinT" );
 check( tub->get_linear_term( 2 ) == 4 ,
	what + ": set_linear_term( Range ) does not change the data" );
 check( close( lin_coef( tub , & p[ 1 ] ) , 3 ) &&
	close( lin_coef( tub , & p[ 2 ] ) , 4 ) ,
	what + ": set_linear_term( Range ) puts " +
	str( lin_coef( tub , & p[ 2 ] ) ) + " in the Objective, not " +
	str( 4 ) );
 resolve( "linear term changed" );
 fs->get_Modification_list().clear();

 // the same values again: nothing
 tub->set_linear_term( Block::MF_dbl_sp( val ) , Range( 1 , 3 ) );
 check( fs->get_Modification_list().empty() ,
	what + ": an unchanged linear term issues a Modification" );

 // linear term, Subset
 val = { -7 };
 tub->set_linear_term( Block::MF_dbl_sp( val ) , Subset( { 0 } ) );
 d.lin[ 0 ] = -7;
 check( count_TUB_mods( fs , ThermalUnitBlockMod::eSetLinT ) == 1 ,
	what + ": set_linear_term( Subset ) issues no eSetLinT" );
 check( close( lin_coef( tub , & p[ 0 ] ) , -7 ) ,
	what + ": set_linear_term( Subset ) puts " +
	str( lin_coef( tub , & p[ 0 ] ) ) + " in the Objective" );
 resolve( "linear term changed by Subset" );
 fs->get_Modification_list().clear();

 val = { -8 };
 tub->set_linear_term( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) , eNoMod ,
                       eNoMod );
 // eNoMod: the data and the Objective change, and the Objective issues no
 // Modification
 {
  int n = 0;
  for( const auto & m : received( fs ) )
   if( ! std::dynamic_pointer_cast< const UnitBlockMod >( m ) )
    ++n;
  check( n == 0 , what + ": eNoMod issues " + std::to_string( n ) +
	 " abstract Modification" );
  }
 check( tub->get_linear_term( 0 ) == -8 ,
	what + ": eNoMod does not change the data" );
 check( close( lin_coef( tub , & p[ 0 ] ) , -8 ) ,
	what + ": eNoMod does not change the Objective" );
 d.lin[ 0 ] = -8;

 // eDryRun: nothing changes
 val = { -9 };
 tub->set_linear_term( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) , eDryRun ,
                       eDryRun );
 check( tub->get_linear_term( 0 ) == -8 ,
	what + ": eDryRun changes the data" );
 check( close( lin_coef( tub , & p[ 0 ] ) , -8 ) ,
	what + ": eDryRun changes the Objective" );
 // the DP was not told of the eNoMod change: it is reloaded
 tub->unregister_Solver( dp , true );
 dp = Solver::new_Solver( "ThermalUnitExtDPSolver" );
 tub->register_Solver( dp );
 resolve( "reloaded" );
 fs->get_Modification_list().clear();

 // constant term
 val = { 5 , 6 };
 tub->set_const_term( Block::MF_dbl_sp( val ) , Range( 0 , 2 ) );
 d.cnst = { 5 , 6 , 1 };
 check( count_TUB_mods( fs , ThermalUnitBlockMod::eSetConstT ) == 1 ,
	what + ": set_const_term issues no eSetConstT" );
 check( close( lin_coef( tub , & u[ 1 ] ) , 6 ) ,
	what + ": set_const_term puts " + str( lin_coef( tub , & u[ 1 ] ) ) +
	" in the Objective" );
 resolve( "constant term changed" );
 fs->get_Modification_list().clear();

 // start-up cost; the unit is off since long, so every v_t is there
 val = { 9 };
 tub->set_startup_costs( Block::MF_dbl_sp( val ) , Subset( { 2 } ) );
 d.suc = { 2 , 2 , 9 };
 check( count_TUB_mods( fs , ThermalUnitBlockMod::eSetSUC ) == 1 ,
	what + ": set_startup_costs issues no eSetSUC" );
 check( v && close( lin_coef( tub , & v[ 2 ] ) , 9 ) ,
	what + ": set_startup_costs puts " +
	( v ? str( lin_coef( tub , & v[ 2 ] ) ) : "nothing" ) +
	" in the Objective" );
 resolve( "start-up cost changed" );
 fs->get_Modification_list().clear();

 // shut-down cost
 val = { 3 , 3 , 3 };
 tub->set_shutdown_costs( Block::MF_dbl_sp( val ) , Range( 0 , 3 ) );
 d.sdc = { 3 , 3 , 3 };
 check( count_TUB_mods( fs , ThermalUnitBlockMod::eSetSDC ) == 1 ,
	what + ": set_shutdown_costs issues no eSetSDC" );
 check( w && close( lin_coef( tub , & w[ 1 ] ) , 3 ) ,
	what + ": set_shutdown_costs puts " +
	( w ? str( lin_coef( tub , & w[ 1 ] ) ) : "nothing" ) +
	" in the Objective" );
 resolve( "shut-down cost changed" );
 fs->get_Modification_list().clear();

 // quadratic term: the linear coefficient of p_t stays
 val = { 0.5 };
 tub->set_quad_term( Block::MF_dbl_sp( val ) , Range( 1 , 2 ) );
 check( count_TUB_mods( fs , ThermalUnitBlockMod::eSetQuadT ) == 1 ,
	what + ": set_quad_term issues no eSetQuadT" );
 check( close( quad_coef( tub , & p[ 1 ] ) , 0.5 ) ,
	what + ": set_quad_term puts " + str( quad_coef( tub , & p[ 1 ] ) ) +
	" in the Objective" );
 check( close( lin_coef( tub , & p[ 1 ] ) , 3 ) ,
	what + ": set_quad_term changes the linear coefficient to " +
	str( lin_coef( tub , & p[ 1 ] ) ) );
 val = { 0 };  // back, so that the brute force stays exact
 tub->set_quad_term( Block::MF_dbl_sp( val ) , Range( 1 , 2 ) );
 resolve( "quadratic term changed back" );
 fs->get_Modification_list().clear();

 // the copies themselves: the weights of the unit, while its Objective
 // keeps the cost of one copy
 tub->replicate( 2 * scale + 1 , eModBlck );
 int nw = 0;
 for( const auto & m : received( fs ) )
  if( std::dynamic_pointer_cast< const BlockWeightMod >( m ) )
   ++nw;
 check( nw == 1 , what + ": replicate() issues " + std::to_string( nw ) +
	" BlockWeightMod" );
 check( ( tub->get_scale() == 2 * scale + 1 ) &&
	( tub->get_objective_weight() == 2 * scale + 1 ) ,
	what + ": replicate() does not change the weights" );
 check( close( lin_coef( tub , & p[ 2 ] ) , 4 ) ,
	what + ": replicate() puts " + str( lin_coef( tub , & p[ 2 ] ) ) +
	" in the Objective" );
 d.scale = 2 * scale + 1;
 resolve( "copies changed" );

 tub->unregister_Solver( dp , true );
 tub->unregister_Solver( fs , true );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/// the demand of a UCBlock, which the node balance has to follow

static void test_setters_UCBlock( void )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 1 );
 auto one = g.addDim( "NumberNodes" , 1 );
 put( g , "ActivePowerDemand" , { one , T } , { 3 , 4 } );
 TUData d;
 d.T = 2;
 d.lin = { 1 , 2 };
 auto u = g.addGroup( "UnitBlock_0" );
 write_TU( u , d );

 auto b = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
 if( ! b ) {
  check( false , "UCBlock setters: the UCBlock is not read" );
  return;
  }
 generate_all( b );
 auto fs = new WeightFakeSolver();
 b->register_Solver( fs );
 fs->get_Modification_list().clear();

 std::vector< double > val = { 7 };
 b->set_active_power_demand( Block::MF_dbl_sp( val ) , Range( 1 , 2 ) );
 int n = 0;
 for( const auto & m : received( fs ) )
  if( auto um = std::dynamic_pointer_cast< const UCBlockMod >( m ) )
   if( um->type() == UCBlockMod::eSetActD )
    ++n;
 check( n == 1 , "UCBlock: set_active_power_demand issues no eSetActD" );
 check( b->get_active_power_demand()[ 0 ][ 1 ] == 7 ,
	"UCBlock: set_active_power_demand does not change the demand" );
 const auto & nic = b->get_const_node_injection_constraints();
 check( ( nic[ 1 ][ 0 ].get_lhs() == 7 ) && ( nic[ 1 ][ 0 ].get_rhs() == 7 ) ,
	"UCBlock: the node balance has [ " + str( nic[ 1 ][ 0 ].get_lhs() ) +
	" , " + str( nic[ 1 ][ 0 ].get_rhs() ) + " ], not the demand 7" );
 check( ( nic[ 0 ][ 0 ].get_lhs() == 3 ) && ( nic[ 0 ][ 0 ].get_rhs() == 3 ) ,
	"UCBlock: the node balance of the instant not changed moved" );

 b->unregister_Solver( fs , true );
 delete b;
 }


/*--------------------------------------------------------------------------*/
/* What each physical Modification of the module says it changes [see
 * Modification::changes()], for every type of every class, against what
 * the change does to the model, written down here: the costs are the
 * Objective, in either direction; the demands, the inflows, the budgets and
 * the rows of the operating region are sides of the Constraint; the
 * powers, the initial conditions, the availability and the kappa are in
 * the coefficients too, and the initial up/down times also fix Variable
 * (and those of a ThermalUnitBlock change the coefficients of its start-up
 * tiers in the Objective); fixing Variable changes their data; each in
 * either direction but fixing Variable, which only shrinks the region, and
 * unfixing them, which only grows it. The Modification are built here, so
 * that those which no setter test issues are checked as well. */

static void test_mod_changes( void )
{
 using M = Modification;
 const auto obj = M::eModPhys | M::eModObj | M::eObjUp | M::eObjDown;
 const auto sides = M::eModPhys | M::eModCnsSide | M::eRegnShrink |
                    M::eRegnGrow;
 const auto cns = sides | M::eModCnsCoef;
 const auto vars = M::eModPhys | M::eModVarData | M::eRegnShrink |
                   M::eRegnGrow;
 const auto any = M::eModPhys | M::eEffAny;

 const auto one = [ & ]( const Modification & mod , M::ModConcern c ,
			 const std::string & what ) {
  check( mod.changes() == c , "Modification changes, " + what +
	 ": it says " + std::to_string( mod.changes() ) + " instead of " +
	 std::to_string( c ) );
  };

 using TM = ThermalUnitBlockMod;
 for( int t : { TM::eSetMaxP , TM::eSetInitP , TM::eSetAv } )
  one( TM( nullptr , t ) , cns , "ThermalUnitBlock " + std::to_string( t ) );
 one( TM( nullptr , TM::eSetInitUD ) , cns | vars | obj ,
      "ThermalUnitBlock eSetInitUD" );
 for( int t : { TM::eSetSUC , TM::eSetSDC , TM::eSetLinT , TM::eSetQuadT ,
                TM::eSetConstT , TM::eSetPrSpResCost , TM::eSetSecSpResCost ,
                TM::eSetReactiveLinT , TM::eSetInvCost } )
  one( TM( nullptr , t ) , obj , "ThermalUnitBlock " + std::to_string( t ) );
 one( TM( nullptr , TM::eFixVars ) , vars & ~M::eRegnGrow ,
      "ThermalUnitBlock eFixVars" );
 one( TM( nullptr , TM::eUnfixVars ) , vars & ~M::eRegnShrink ,
      "ThermalUnitBlock eUnfixVars" );

 using NM = NuclearUnitBlockMod;
 for( int t : { NM::eSetModDP , NM::eSetModDM } )
  one( NM( nullptr , t ) , cns , "NuclearUnitBlock " + std::to_string( t ) );
 for( int t : { NM::eSetModCost , NM::eSetDeepCost } )
  one( NM( nullptr , t ) , obj , "NuclearUnitBlock " + std::to_string( t ) );
 one( NM( nullptr , TM::eSetMaxP ) , cns ,
      "NuclearUnitBlock, a type of ThermalUnitBlock" );

 using HM = HydroUnitBlockMod;
 one( HM( nullptr , HM::eSetInf ) , sides , "HydroUnitBlock eSetInf" );
 for( int t : { HM::eSetInerP , HM::eSetInitF , HM::eSetInitV } )
  one( HM( nullptr , t ) , cns , "HydroUnitBlock " + std::to_string( t ) );
 one( HM( nullptr , HM::eSetActPCost ) , obj ,
      "HydroUnitBlock eSetActPCost" );

 using BM = BatteryUnitBlockMod;
 for( int t : { BM::eSetInitS , BM::eSetInitP , BM::eSetKappa ,
                BM::eSetConvKappa } )
  one( BM( nullptr , t ) , cns , "BatteryUnitBlock " + std::to_string( t ) );
 one( BM( nullptr , BM::eSetCost ) , obj , "BatteryUnitBlock eSetCost" );

 using IM = IntermittentUnitBlockMod;
 for( int t : { IM::eSetMaxP , IM::eSetKappa } )
  one( IM( nullptr , t ) , cns ,
       "IntermittentUnitBlock " + std::to_string( t ) );
 one( IM( nullptr , IM::eSetActPCost ) , obj ,
      "IntermittentUnitBlock eSetActPCost" );

 using SM = SlackUnitBlockMod;
 one( SM( nullptr , SM::eSetActPCost ) , obj ,
      "SlackUnitBlock eSetActPCost" );

 using CM = ConversionUnitBlockMod;
 for( int t : { CM::eSetLinT , CM::eSetQuadT , CM::eSetPrCost ,
                CM::eSetScCost , CM::eSetConstT , CM::eSetSUC , CM::eSetSDC ,
                CM::eSetInvCost } )
  one( CM( nullptr , t , 0 , Block::Subset() ) , obj ,
       "ConversionUnitBlock " + std::to_string( t ) );
 for( int t : { CM::eSetMaxP , CM::eSetMinP , CM::eSetRampUp ,
                CM::eSetRampDown , CM::eSetInitP , CM::eSetInitDelP } )
  one( CM( nullptr , t , 0 , Block::Subset() ) , cns ,
       "ConversionUnitBlock " + std::to_string( t ) );
 one( CM( nullptr , CM::eSetInitUD , 0 , Block::Subset() ) , cns | vars ,
      "ConversionUnitBlock eSetInitUD" );
 for( int t : { CM::eSetOpRHS , CM::eSetOpLHS } )
  one( CM( nullptr , t , 0 , Block::Subset() ) , sides ,
       "ConversionUnitBlock " + std::to_string( t ) );

 using NetM = NetworkBlockMod;
 one( NetM( nullptr , NetM::eSetActD ) , sides , "NetworkBlock eSetActD" );

 using DM = DCNetworkBlockMod;
 one( DM( nullptr , DM::eSetKappa ) , cns , "DCNetworkBlock eSetKappa" );
 one( DM( nullptr , DM::eSetNetCost ) , obj , "DCNetworkBlock eSetNetCost" );
 one( DM( nullptr , NetM::eSetActD ) , sides ,
      "DCNetworkBlock, a type of NetworkBlock" );

 using EM = ECNetworkBlockMod;
 for( int t : { EM::eSetBuyP , EM::eSetSellP , EM::eSetPeakT ,
                EM::eSetConstT , EM::eSetPenaltyP } )
  one( EM( nullptr , t ) , obj , "ECNetworkBlock " + std::to_string( t ) );
 one( EM( nullptr , NetM::eSetActD ) , sides ,
      "ECNetworkBlock, a type of NetworkBlock" );

 using UM = UCBlockMod;
 for( int t : { UM::eSetActD , UM::eSetPolB , UM::eSetPolMinB ,
                UM::eSetEnD } )
  one( UM( nullptr , t ) , sides , "UCBlock " + std::to_string( t ) );

 // a type that the class does not know says it may change anything
 one( UnitBlockMod( nullptr , 0 ) , any , "UnitBlock" );
 }

/*--------------------------------------------------------------------------*/
/* Fixing and unfixing a Variable of a ThermalUnitBlock: each VariableMod
 * gives one ThermalUnitBlockMod, eFixVars if the Variable is now fixed and
 * eUnfixVars if it is not, whose changes() have the region bits of the
 * VariableMod, one way for a fixing or an unfixing and both ways when the
 * VariableMod also changes another bit of the state, here the integrality
 * of the commitment [see Variable::state_changes()]. */

static void test_fix_mods( void )
{
 using M = Modification;
 using TM = ThermalUnitBlockMod;
 const auto vars = M::eModPhys | M::eModVarData;

 TUData d;
 d.T = 2;
 d.maxP = d.su = d.sd = d.ru = d.rd = 5;
 d.initUD = -10;
 d.lin = { -10 , -10 };
 auto tub = new_TU( d );
 generate_all( tub );
 auto fs = new WeightFakeSolver();
 tub->register_Solver( fs );
 fs->get_Modification_list().clear();
 auto u = tub->get_commitment( 0 );

 const auto one = [ & ]( int type , M::ModConcern c ,
			 const std::string & what ) {
  int n = 0;
  for( const auto & m : received( fs ) )
   if( auto tm = std::dynamic_pointer_cast< const TM >( m ) ) {
    ++n;
    check( tm->type() == type , "fix mods, " + what + ": the type is " +
	   std::to_string( tm->type() ) + " instead of " +
	   std::to_string( type ) );
    check( tm->changes() == c , "fix mods, " + what + ": it says " +
	   std::to_string( tm->changes() ) + " instead of " +
	   std::to_string( c ) );
    }
  check( n == 1 , "fix mods, " + what + ": " + std::to_string( n ) +
	 " ThermalUnitBlockMod instead of 1" );
  fs->get_Modification_list().clear();
  };

 u[ 0 ].is_fixed( true );
 one( TM::eFixVars , vars | M::eRegnShrink , "a fixing" );
 u[ 0 ].is_fixed( false );
 one( TM::eUnfixVars , vars | M::eRegnGrow , "an unfixing" );

 // the commitment fixed and made continuous at once: the region may shrink
 // and grow, and the unit says both
 check( u[ 1 ].is_integer() , "fix mods: the commitment is not integer" );
 const auto s = u[ 1 ].get_state();
 tub->add_Modification( std::make_shared< VariableMod >(
			 & u[ 1 ] , s , Variable::var_type( ( s | 1 ) & ~2 ) ) );
 one( TM::eFixVars , vars | M::eRegnShrink | M::eRegnGrow ,
      "a fixing that also makes the Variable continuous" );

 tub->unregister_Solver( fs , true );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* A Solver with one answer whatever the Block: kOK, with a solution of value
 * f_value and the lower bound f_lb, as a solve stopped at a feasible solution
 * worse than the optimum ends. The values are static, since the Solver of
 * the copy of a unit with no copies is made by name, from the factory. */

class BoundSolver : public Solver {
 public:

 BoundSolver( void ) : Solver() {}

 int compute( bool changedvars = true ) override { return( kOK ); }

 OFValue get_var_value( void ) override { return( f_value ); }

 OFValue get_lb( void ) override { return( f_lb ); }

 OFValue get_ub( void ) override { return( f_value ); }

 bool has_var_solution( void ) override { return( true ); }

 void get_var_solution( Configuration * solc = nullptr ) override {}

 // it solves nothing, hence whatever weight a sub-Block has is no matter
 bool handles_constraints_weight( void ) const override { return( true ); }

 static double f_value;  ///< the value of the solution found

 static double f_lb;     ///< the lower bound

 private:

 SMSpp_insert_in_factory_h;
 };

double BoundSolver::f_value = 0;
double BoundSolver::f_lb = 0;

SMSpp_insert_in_factory_cpp_0( BoundSolver );

/*--------------------------------------------------------------------------*/
/// a UCBlock of one node and one thermal unit with the given scale factor,
/// on two instants, nullptr if it is not read

static UCBlock * thermal_UC( double scale )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 1 );
 auto one = g.addDim( "NumberNodes" , 1 );
 put( g , "ActivePowerDemand" , { one , T } , { 3 , 4 } );
 TUData d;
 d.T = 2;
 d.lin = { 1 , 2 };
 d.scale = scale;
 auto u = g.addGroup( "UnitBlock_0" );
 write_TU( u , d );
 return( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 }

/*--------------------------------------------------------------------------*/
/// the derivative of the value of b with respect to the copies of unit 0,
/// read by name, as a consumer that does not know the class reads it

static double replicate_linearization( UCBlock * b )
{
 const auto query = Block::get_query_fs< Block::MF_dbl_msp , Block::Range >(
			         "UCBlock::get_replicate_linearization" );
 if( ! query )
  throw( std::logic_error( "UCBlock::get_replicate_linearization is not in "
			   "the methods factory" ) );
 std::vector< double > lin( 1 );
 std::invoke( *query , b , Block::MF_dbl_msp( lin ) , Range( 0 , 1 ) );
 return( lin[ 0 ] );
 }

/*--------------------------------------------------------------------------*/
/* The derivative with respect to the copies of a unit that has none is the
 * minimum over a copy of the unit [see
 * UCBlock::get_replicate_linearization()], and the cut it gives is valid
 * only if what is read is a lower bound of that minimum: the value of the
 * solution found bounds it from above. The Solver of the copy is the one of
 * the BlockSolverConfig in the extra Configuration of the BlockConfig of the
 * UCBlock, here the BoundSolver of UCBCfg-copy-bound.txt; with no such
 * BlockConfig the call throws, even with a Solver registered with the
 * UCBlock. With no Solver run on the UCBlock its duals are 0, so the
 * derivative is what the Solver of the copy gives. */

static void test_zero_copy_lower_bound( void )
{
 auto b = thermal_UC( 0 );
 if( ! b ) {
  check( false , "UCBlock, no copies: the UCBlock is not read" );
  return;
  }
 generate_all( b );

 std::vector< double > lin( 1 );
 const auto read = [ & ]() { lin[ 0 ] = replicate_linearization( b ); };

 auto bs = new BoundSolver();
 b->register_Solver( bs );
 bool thrown = false;
 try {
  read();
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "UCBlock, no copies: with no BlockSolverConfig in the "
	"BlockConfig the derivative is " + str( lin[ 0 ] ) + " instead of "
	"throwing" );
 b->unregister_Solver( bs , true );

 auto bc = dynamic_cast< BlockConfig * >(
				    read_test_cfg( "UCBCfg-copy-bound.txt" ) );
 if( ! bc ) {
  check( false , "UCBlock, no copies: UCBCfg-copy-bound.txt is not read" );
  delete b;
  return;
  }
 bc->apply( b );
 delete bc;

 BoundSolver::f_value = 5;
 BoundSolver::f_lb = 3;
 read();
 check( close( lin[ 0 ] , 3 ) ,
	"UCBlock, no copies: the derivative is " + str( lin[ 0 ] ) +
	", not the lower bound 3 of the copy, whose solution is worth 5" );

 BoundSolver::f_lb = - INF;
 thrown = false;
 try {
  read();
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "UCBlock, no copies: a copy with no finite lower bound "
	"gives the derivative " + str( lin[ 0 ] ) + " instead of throwing" );

 delete b;
 }

/*--------------------------------------------------------------------------*/
/* With fewer copies than UCBlock::kMinReadCopies, but more than 0, the
 * derivative is the minimum over one copy as with 0 copies, if the
 * BlockConfig gives a Solver for the copy, and the sum read off the
 * solution otherwise, without throwing: a Solver may have zeroed the terms
 * of the unit, and with them the subgradient (the first trial point of a
 * Bundle at 1e-10 copies of a unit gave 0). */

static void test_few_copies_minimum( void )
{
 auto b = thermal_UC( 1e-10 );
 auto bc = dynamic_cast< BlockConfig * >(
				    read_test_cfg( "UCBCfg-copy-bound.txt" ) );
 if( ! ( b && bc ) ) {
  check( false , "UCBlock, 1e-10 copies: the UCBlock or "
	 "UCBCfg-copy-bound.txt is not read" );
  delete b;
  delete bc;
  return;
  }
 generate_all( b );

 double lin = 0;
 try {
  lin = replicate_linearization( b );
  }
 catch( std::exception & e ) {
  check( false , std::string( "UCBlock, 1e-10 copies: with no Solver for "
			      "the copy the derivative throws " ) + e.what() );
  }

 bc->apply( b );
 delete bc;
 BoundSolver::f_value = 5;
 BoundSolver::f_lb = 3;
 try {
  lin = replicate_linearization( b );
  }
 catch( std::exception & e ) {
  check( false , std::string( "UCBlock, 1e-10 copies: throws " ) + e.what() );
  }
 check( close( lin , 3 ) , "UCBlock, 1e-10 copies: the derivative is " +
	str( lin ) + ", not the lower bound 3 of the copy" );

 delete b;
 }

/*--------------------------------------------------------------------------*/
/* The derivative with respect to the copies of a unit that has none scales
 * the unit to 1 and back to 0, and leaves the UCBlock as it was found: a
 * FakeSolver registered with the UCBlock receives no Modification, the rows
 * of the UCBlock keep their sides and coefficients, and the unit its scale
 * 0 and the coefficients of its Objective. */

static std::vector< double > static_rows( Block * b );

static void test_zero_copy_no_modification( void )
{
 auto b = thermal_UC( 0 );
 auto bc = dynamic_cast< BlockConfig * >(
				    read_test_cfg( "UCBCfg-copy-bound.txt" ) );
 if( ! ( b && bc ) ) {
  check( false , "UCBlock, no copies, no Modification: the UCBlock or "
	 "UCBCfg-copy-bound.txt is not read" );
  delete b;
  delete bc;
  return;
  }
 generate_all( b );
 bc->apply( b );
 delete bc;

 const auto unit = b->get_unit_block( 0 );
 const auto objective = [ & ]() {
  std::vector< double > v;
  const auto f = static_cast< const DQuadFunction * >(
	  static_cast< FRealObjective * >( unit->get_objective() )->
							    get_function() );
  for( Index i = 0 ; i < f->get_num_active_var() ; ++i ) {
   v.push_back( f->get_linear_coefficient( i ) );
   v.push_back( f->get_quadratic_coefficient( i ) );
   }
  return( v );
  };
 const auto rows = static_rows( b );
 const auto cost = objective();

 auto fs = new WeightFakeSolver();
 b->register_Solver( fs );
 fs->get_Modification_list().clear();
 BoundSolver::f_value = 5;
 BoundSolver::f_lb = 3;
 double lin = 0;
 try {
  lin = replicate_linearization( b );
  }
 catch( std::exception & e ) {
  check( false , std::string( "UCBlock, no copies, no Modification: "
			      "throws " ) + e.what() );
  }
 const auto n = received( fs ).size();
 b->unregister_Solver( fs , true );

 check( close( lin , 3 ) , "UCBlock, no copies, no Modification: the "
	"derivative is " + str( lin ) + " instead of 3" );
 check( n == 0 , "UCBlock, no copies, no Modification: the Solver of the "
	"UCBlock receives " + std::to_string( n ) + " Modification" );
 check( static_rows( b ) == rows , "UCBlock, no copies, no Modification: "
	"the rows of the UCBlock change" );
 check( ( unit->get_scale() == 0 ) && ( objective() == cost ) ,
	"UCBlock, no copies, no Modification: the unit has the scale " +
	str( unit->get_scale() ) + " or its Objective changes" );

 delete b;
 }

/*--------------------------------------------------------------------------*/
/* The derivative with respect to the copies of a unit counts the cost of one
 * copy, read off the Objective of the unit: with that Objective not
 * generated it throws, rather than leaving the cost out. */

static void test_replicate_without_objective( void )
{
 auto b = thermal_UC( 1 );
 if( ! b ) {
  check( false , "UCBlock, no Objective: the UCBlock is not read" );
  return;
  }
 b->generate_abstract_variables();
 b->generate_abstract_constraints();

 double lin = 0;
 bool thrown = false;
 try {
  lin = replicate_linearization( b );
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "UCBlock, no Objective: the derivative with respect to "
	"the copies of a unit whose Objective is not generated is " +
	str( lin ) + " instead of throwing" );

 delete b;
 }

/*--------------------------------------------------------------------------*/
/* The Solver of the copy of a unit with no copies is named by the extra
 * Configuration of the BlockConfig of the UCBlock: a name that the factory
 * does not know [see UCBCfg-copy-unknown.txt] makes the call throw, with
 * the unit back at its scale and nothing built for the copy left behind
 * (which a leak checker sees). */

static void test_zero_copy_unknown_solver( void )
{
 auto b = thermal_UC( 0 );
 if( ! b ) {
  check( false , "UCBlock, unknown Solver: the UCBlock is not read" );
  return;
  }
 generate_all( b );
 auto bc = dynamic_cast< BlockConfig * >(
				  read_test_cfg( "UCBCfg-copy-unknown.txt" ) );
 if( ! bc ) {
  check( false , "UCBlock, unknown Solver: UCBCfg-copy-unknown.txt is not "
	 "read" );
  delete b;
  return;
  }
 bc->apply( b );
 delete bc;

 bool thrown = false;
 try {
  replicate_linearization( b );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "UCBlock, unknown Solver: the copy of a unit with no "
	"copies is given a Solver that the factory does not know, and the "
	"call does not throw" );
 const auto scale = b->get_unit_block( 0 )->get_scale();
 check( scale == 0 , "UCBlock, unknown Solver: the unit is left with the "
	"scale " + str( scale ) + " instead of 0" );

 delete b;
 }

/*--------------------------------------------------------------------------*/
/*--------------------------------- HYDRO ----------------------------------*/
/*--------------------------------------------------------------------------*/
/* The data of a HydroUnitBlock as the test writes it: an empty vector is
 * not written. The matrices indexed by instant and arc are stored [ t ][ l ],
 * those indexed by reservoir and instant [ n ][ t ], InertiaPower
 * [ l ][ t ]. */

struct HUData
{
 Index T = 1;                    // time horizon
 Index R = 1;                    // number of reservoirs
 Index A = 1;                    // number of arcs
 std::vector< int > start;       // StartArc
 std::vector< int > end;         // EndArc
 std::vector< int > up;          // UphillFlow
 std::vector< int > dn;          // DownhillFlow
 std::vector< double > minF;     // MinFlow
 std::vector< double > maxF;     // MaxFlow
 std::vector< double > minP;     // MinPower
 std::vector< double > maxP;     // MaxPower
 std::vector< double > rampUp;   // DeltaRampUp
 std::vector< double > lin;      // LinearTerm
 std::vector< double > cnst;     // ConstantTerm
 std::vector< int > exact;       // ExactFlowToPower
 std::vector< double > inertia;  // InertiaPower
 std::vector< double > initV;    // InitialVolumetric
 std::vector< double > maxV;     // MaxVolumetric
 std::vector< double > inflows;  // Inflows
 };

/*--------------------------------------------------------------------------*/

static void write_HU( netCDF::NcGroup g , const HUData & d )
{
 g.putAtt( "type" , "HydroUnitBlock" );
 auto T = g.addDim( "TimeHorizon" , d.T );
 auto R = g.addDim( "NumberReservoirs" , d.R );
 auto A = g.addDim( "NumberArcs" , d.A );
 auto put_i = [ & ]( const std::string & n , const std::vector< int > & v ) {
  if( ! v.empty() )
   put_int( g , n , A , v );
  };
 auto put_ta = [ & ]( const std::string & n ,
		      const std::vector< double > & v ) {
  if( ! v.empty() )
   put( g , n , { T , A } , v );
  };
 auto put_rt = [ & ]( const std::string & n ,
		      const std::vector< double > & v ) {
  if( ! v.empty() )
   put( g , n , { R , T } , v );
  };
 put_i( "StartArc" , d.start );
 put_i( "EndArc" , d.end );
 put_i( "UphillFlow" , d.up );
 put_i( "DownhillFlow" , d.dn );
 put_i( "ExactFlowToPower" , d.exact );
 put_ta( "MinFlow" , d.minF );
 put_ta( "MaxFlow" , d.maxF );
 put_ta( "MinPower" , d.minP );
 put_ta( "MaxPower" , d.maxP );
 put_ta( "DeltaRampUp" , d.rampUp );
 if( ! d.lin.empty() )
  put( g , "LinearTerm" , A , d.lin );
 if( ! d.cnst.empty() )
  put( g , "ConstantTerm" , A , d.cnst );
 if( ! d.inertia.empty() )
  put( g , "InertiaPower" , { A , T } , d.inertia );
 if( ! d.initV.empty() )
  put( g , "InitialVolumetric" , R , d.initV );
 put_rt( "MaxVolumetric" , d.maxV );
 put_rt( "Inflows" , d.inflows );
 }

/*--------------------------------------------------------------------------*/
/// the HydroUnitBlock of the data, nullptr (and the message) if it throws

static HydroUnitBlock * new_HU( const HUData & d , std::string & why )
{
 auto g = new_group( "HU" , true );
 write_HU( g , d );
 try {
  return( dynamic_cast< HydroUnitBlock * >( Block::new_Block( g ) ) );
  }
 catch( std::exception & e ) {
  why = e.what();
  }
 return( nullptr );
 }

/*--------------------------------------------------------------------------*/
/// a HydroUnitBlock whose data are a turbine from reservoir 0 to the sea

static HUData turbine_HU( Index T )
{
 HUData d;
 d.T = T;
 d.start = { 0 };
 d.end = { 1 };
 d.maxF.assign( T , 10 );
 d.maxP.assign( T , 10 );
 d.lin = { 1 };
 d.maxV.assign( T , 100 );
 return( d );
 }

/*--------------------------------------------------------------------------*/
/// whether the point of flows f, powers p and volumes v (reservoir by
/// reservoir) of the HydroUnitBlock is feasible, absolute tolerance 1e-9; a
/// flow or a power without its Variable has to be the one that the other
/// Variable, or the data, give

static bool hydro_point( HydroUnitBlock * b ,
			 const std::vector< std::vector< double > > & f ,
			 const std::vector< std::vector< double > > & p ,
			 const std::vector< std::vector< double > > & v )
{
 for( Index l = 0 ; l < f.size() ; ++l )
  for( Index t = 0 ; t < f[ l ].size() ; ++t ) {
   const auto power = b->get_active_power( l , t );
   b->set_flow_rate_value( l , t , f[ l ][ t ] );
   if( power )
    power->set_value( p[ l ][ t ] );
   if( ( std::abs( b->get_flow_rate_value( l , t ) - f[ l ][ t ] ) > 1e-9 ) ||
       ( ( ! power ) && ( p[ l ][ t ] != 0 ) ) )
    return( false );
   }
 for( Index n = 0 ; n < v.size() ; ++n )
  for( Index t = 0 ; t < v[ n ].size() ; ++t )
   b->get_volume( n , t )->set_value( v[ n ][ t ] );
 SimpleConfiguration< std::pair< double , int > > tol( { 1e-9 , 0 } );
 return( b->is_feasible( false , & tol ) );
 }

/*--------------------------------------------------------------------------*/
/* The delays of the water balance at the borders of the horizon. With
 * UphillFlow = -1 the flow at instant s is withdrawn from the reservoir at
 * s - 1: the flow at 1 at 0, the flow at 0 never (it left before the
 * horizon). With UphillFlow = 1 the flow at 2 would be withdrawn at 3, after
 * the horizon, hence never. A negative delay must not drop the withdrawals
 * from the balance altogether. */

static void test_hydro_delays( void )
{
 std::string why;
 auto d = turbine_HU( 3 );
 d.initV = { 5 };
 d.up = { -1 };
 auto b = new_HU( d , why );
 if( ! b ) {
  check( false , "hydro, UphillFlow -1: throws " + why );
  return;
  }
 generate_all( b );
 check( hydro_point( b , { { 0 , 1 , 0 } } , { { 0 , 1 , 0 } } ,
		     { { 4 , 4 , 4 } } ) ,
	"hydro, UphillFlow -1: the flow at 1 is not withdrawn at 0" );
 check( ! hydro_point( b , { { 0 , 1 , 0 } } , { { 0 , 1 , 0 } } ,
		       { { 5 , 5 , 5 } } ) ,
	"hydro, UphillFlow -1: the flow at 1 is never withdrawn" );
 check( hydro_point( b , { { 1 , 0 , 0 } } , { { 1 , 0 , 0 } } ,
		     { { 5 , 5 , 5 } } ) ,
	"hydro, UphillFlow -1: the flow at 0, which left before the "
	"horizon, is withdrawn" );
 delete b;

 d.up = { 1 };
 b = new_HU( d , why );
 if( ! b ) {
  check( false , "hydro, UphillFlow 1: throws " + why );
  return;
  }
 generate_all( b );
 check( hydro_point( b , { { 1 , 0 , 0 } } , { { 1 , 0 , 0 } } ,
		     { { 5 , 4 , 4 } } ) ,
	"hydro, UphillFlow 1: the flow at 0 is not withdrawn at 1" );
 check( hydro_point( b , { { 0 , 0 , 1 } } , { { 0 , 0 , 1 } } ,
		     { { 5 , 5 , 5 } } ) ,
	"hydro, UphillFlow 1: the flow at 2, due after the horizon, is "
	"withdrawn" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* A negative InitialVolumetric is the cyclic closure, which shapes the rows
 * of instant 0: once they are generated the sign of the value cannot
 * change, while a change that keeps it moves the right-hand side. */

static void test_hydro_initial_volume( void )
{
 std::string why;
 auto d = turbine_HU( 2 );
 d.initV = { 5 };
 auto b = new_HU( d , why );
 if( ! b ) {
  check( false , "hydro initial volume: throws " + why );
  return;
  }
 generate_all( b );
 std::vector< double > val = { 3 };
 b->set_initial_volume( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
 check( hydro_point( b , { { 0 , 0 } } , { { 0 , 0 } } , { { 3 , 3 } } ) ,
	"hydro initial volume: the change to 3 is not in the balance" );
 bool thrown = false;
 try {
  val = { -1 };
  b->set_initial_volume( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "hydro initial volume: the cyclic closure set after the "
	"rows are generated" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* The cyclic closure (InitialVolumetric < 0): the data check asks only the
 * total inflow to fit the total flows (an inflow above the capacity of the
 * arcs at one instant is buffered by the reservoir), also for one reservoir
 * without StartArc and EndArc; a change of the inflow at instant 0, or of
 * the (negative) initial volume, keeps the initial volume out of the
 * balance of instant 0, as the generation does. */

static void test_hydro_cyclic( void )
{
 std::string why;
 auto d = turbine_HU( 3 );
 d.initV = { -1 };
 d.inflows = { 9 , 3 , 3 };      // within MaxFlow 10 at every instant
 auto b = new_HU( d , why );
 if( ! b ) {
  check( false , "hydro cyclic: throws " + why );
  return;
  }
 generate_all( b );
 check( hydro_point( b , { { 5 , 5 , 5 } } , { { 5 , 5 , 5 } } ,
		     { { 4 , 2 , 0 } } ) ,
	"hydro cyclic: the point of the data is not feasible" );

 // set_inflow( range ) at instant 0: the row is v_0 - v_2 + f_0 = 12
 std::vector< double > val = { 12 };
 b->set_inflow( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
 check( hydro_point( b , { { 6 , 6 , 6 } } , { { 6 , 6 , 6 } } ,
		     { { 6 , 3 , 0 } } ) ,
	"hydro cyclic, set_inflow( range ): the initial volume is in the "
	"balance of instant 0" );

 // set_inflow( subset ) at instant 0: back to 9
 val = { 9 };
 b->set_inflow( Block::MF_dbl_sp( val ) , Subset( { 0 } ) , true );
 check( hydro_point( b , { { 5 , 5 , 5 } } , { { 5 , 5 , 5 } } ,
		     { { 4 , 2 , 0 } } ) ,
	"hydro cyclic, set_inflow( subset ): the initial volume is in the "
	"balance of instant 0" );

 // a new negative initial volume keeps the closure: nothing moves
 val = { -7 };
 b->set_initial_volume( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
 check( hydro_point( b , { { 5 , 5 , 5 } } , { { 5 , 5 , 5 } } ,
		     { { 4 , 2 , 0 } } ) ,
	"hydro cyclic, set_initial_volume( range ): the initial volume is in "
	"the balance of instant 0" );
 val = { -3 };
 b->set_initial_volume( Block::MF_dbl_sp( val ) , Subset( { 0 } ) , true );
 check( hydro_point( b , { { 5 , 5 , 5 } } , { { 5 , 5 , 5 } } ,
		     { { 4 , 2 , 0 } } ) ,
	"hydro cyclic, set_initial_volume( subset ): the initial volume is "
	"in the balance of instant 0" );
 delete b;

 // an inflow above the capacity of the arcs at one instant is buffered
 d.inflows = { 15 , 0 , 0 };
 b = new_HU( d , why );
 if( b ) {
  generate_all( b );
  check( hydro_point( b , { { 5 , 5 , 5 } } , { { 5 , 5 , 5 } } ,
		      { { 10 , 5 , 0 } } ) ,
	 "hydro cyclic, inflow 15 at one instant: the buffered point is not "
	 "feasible" );
  delete b;
  }
 else
  check( false , "hydro cyclic, inflow 15 > MaxFlow 10 at one instant: "
	 "refused " + why );

 // a total inflow equal to the total capacity is accepted, one more no
 d.inflows = { 15 , 15 , 0 };
 b = new_HU( d , why );
 check( b != nullptr , "hydro cyclic, total inflow 30 = capacity: "
	"throws " + why );
 delete b;
 d.inflows = { 15 , 15 , 1 };
 b = new_HU( d , why );
 check( ! b , "hydro cyclic, total inflow 31 > capacity 30: accepted" );
 delete b;

 // the same with one reservoir and no StartArc / EndArc
 d.start.clear();
 d.end.clear();
 b = new_HU( d , why );
 check( ! b , "hydro cyclic, one reservoir without arcs, total inflow "
	"31 > capacity 30: accepted" );
 delete b;
 d.inflows = { 30 , 0 , 0 };
 b = new_HU( d , why );
 check( b != nullptr , "hydro cyclic, one reservoir without arcs, total "
	"inflow 30: throws " + why );
 delete b;

 // an arc that enters the reservoir: its minimum flow must be absorbed
 // too; reservoir 1 receives arc 0 (MinFlow 4) and is emptied by arc 1
 HUData e;
 e.T = 2;
 e.R = 2;
 e.A = 2;
 e.start = { 0 , 1 };
 e.end = { 1 , 2 };
 e.minF = { 4 , 0 , 4 , 0 };
 e.maxF = { 10 , 5 , 10 , 5 };
 e.maxP = { 10 , 5 , 10 , 5 };
 e.lin = { 1 , 1 };
 e.initV = { 50 , -1 };
 e.maxV.assign( 4 , 100 );
 e.inflows = { 0 , 0 , 2 , 0 };  // reservoir 1: 2 + 8 in, at most 10 out
 b = new_HU( e , why );
 check( b != nullptr , "hydro cyclic, entering arc, net inflow 10 = "
	"capacity: throws " + why );
 delete b;
 e.inflows = { 0 , 0 , 3 , 0 };
 b = new_HU( e , why );
 check( ! b , "hydro cyclic, entering arc, net inflow 11 > capacity 10: "
	"accepted" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* The data that the HydroUnitBlock rejects, and the limit cases it accepts:
 * the arcs, the kind of an arc (turbine, pump, idle) and the LinearTerm of a
 * turbine. */

static void test_hydro_data_checks( void )
{
 std::string why;
 auto expect = [ & ]( const HUData & d , bool ok , const std::string & what ) {
  why.clear();
  auto b = new_HU( d , why );
  if( ok )
   check( b != nullptr , "hydro data, " + what + ": throws " + why );
  else  // Block::new_Block() reports the exception and returns nullptr
   check( ! b , "hydro data, " + what + ": accepted" );
  delete b;
  };

 auto d = turbine_HU( 2 );
 d.lin.clear();
 expect( d , false , "turbine without LinearTerm" );

 d.maxF = { 0 , 0 };
 expect( d , true , "idle arc without LinearTerm" );

 d.minF = { -10 , -10 };
 d.minP = { -10 , -10 };
 d.maxP = { 0 , 0 };
 expect( d , true , "pump without LinearTerm" );

 d = turbine_HU( 2 );
 d.minF = { -5 , -5 };
 d.maxF = { 5 , 5 };
 expect( d , false , "MinFlow < 0 < MaxFlow" );

 d.minF = { 0 , -10 };
 d.maxF = { 10 , 0 };
 expect( d , false , "a turbine at 0 and a pump at 1" );

 d.minF = { 0 , 0 };
 d.maxF = { 10 , 0 };
 expect( d , true , "a turbine at 0 and idle at 1" );

 d = turbine_HU( 2 );
 d.R = 2;
 d.maxV.assign( 4 , 100 );
 expect( d , true , "two reservoirs" );

 d.start.clear();
 d.end.clear();
 expect( d , false , "two reservoirs without StartArc and EndArc" );

 d.R = 1;
 d.maxV.assign( 2 , 100 );
 expect( d , true , "one reservoir without StartArc and EndArc" );

 d.start = { 0 };
 expect( d , false , "StartArc without EndArc" );

 d = turbine_HU( 2 );
 d.R = 2;
 d.maxV.assign( 4 , 100 );
 d.start = { 2 };
 expect( d , false , "StartArc == NumberReservoirs" );

 d.start = { 0 };
 d.end = { 3 };
 expect( d , false , "EndArc > NumberReservoirs" );

 d.end = { 0 };
 expect( d , false , "a self-loop" );
 }

/*--------------------------------------------------------------------------*/
/* The flow-to-power row of a single-piece turbine with no constant term is
 * an equality only if a spillage arc can take the water that the turbine
 * would pass without producing: same StartArc, EndArc and delays, enough
 * MaxFlow at every instant, a turbine with MinFlow 0 and no ramp
 * constraint. The point "the turbine passes 5 and produces nothing" is
 * feasible exactly when the row is an inequality. */

static void test_hydro_spillage( void )
{
 // arc 0: turbine 0 -> 1; arc 1: spillage 0 -> 1; volumes 10 and 0
 auto base = []( void ) {
  HUData d;
  d.R = 2;
  d.A = 2;
  d.start = { 0 , 0 };
  d.end = { 1 , 1 };
  d.maxF = { 10 , 10 };
  d.maxP = { 10 , 0 };
  d.lin = { 1 , 0 };
  d.cnst = { 0 , 0 };
  d.initV = { 10 , 0 };
  d.maxV = { 100 , 100 };
  return( d );
  };

 // whether the row of the turbine is an equality
 auto equality = [ & ]( const HUData & d , const std::string & what ) {
  std::string why;
  auto b = new_HU( d , why );
  if( ! b ) {
   check( false , "hydro spillage, " + what + ": throws " + why );
   return( false );
   }
  generate_all( b );
  std::vector< std::vector< double > > f( d.A , { 0 } );
  std::vector< std::vector< double > > p( d.A , { 0 } );
  f[ 0 ][ 0 ] = 5;
  const bool eq = ! hydro_point( b , f , p , { { 5 } , { 5 } } );
  delete b;
  return( eq );
  };

 auto d = base();
 check( equality( d , "compatible" ) ,
	"hydro spillage: a compatible spillage arc gives no equality" );

 d.end = { 1 , 2 };
 check( ! equality( d , "other EndArc" ) ,
	"hydro spillage: equality with a spillage arc to another reservoir" );

 d = base();
 d.maxF = { 10 , 9 };
 check( ! equality( d , "small spillage" ) ,
	"hydro spillage: equality with a spillage arc smaller than the "
	"turbine" );

 d = base();
 d.dn = { 0 , 1 };
 check( ! equality( d , "other delay" ) ,
	"hydro spillage: equality with a spillage arc with another delay" );

 d = base();
 d.minF = { 1 , 0 };
 check( ! equality( d , "MinFlow" ) ,
	"hydro spillage: equality on a turbine with MinFlow > 0" );

 d = base();
 d.rampUp = { 100 , 100 };
 check( ! equality( d , "ramps" ) ,
	"hydro spillage: equality on a turbine with ramp constraints" );

 d = base();
 d.cnst = { 1 , 0 };
 check( ! equality( d , "ConstantTerm" ) ,
	"hydro spillage: equality on a turbine with a constant term" );

 // two turbines on one spillage arc, whose MaxFlow has to cover both
 d = base();
 d.A = 3;
 d.start = { 0 , 0 , 0 };
 d.end = { 1 , 1 , 1 };
 d.maxF = { 10 , 10 , 15 };
 d.maxP = { 10 , 10 , 0 };
 d.lin = { 1 , 1 , 0 };
 d.cnst = { 0 , 0 , 0 };
 check( ! equality( d , "two turbines" ) ,
	"hydro spillage: equality with a spillage arc smaller than the two "
	"turbines" );
 d.maxF = { 10 , 10 , 20 };
 check( equality( d , "two turbines, large spillage" ) ,
	"hydro spillage: no equality with a spillage arc as large as the "
	"two turbines" );
 }

/*--------------------------------------------------------------------------*/
/// a UCBlock with one node, one instant, one inertia zone requiring 5 and
/// the given unit (written by unit) as UnitBlock_0

static UCBlock * inertia_UC( std::function< void( netCDF::NcGroup ) > unit )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto T = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 1 );
 auto one = g.addDim( "NumberNodes" , 1 );
 auto Z = g.addDim( "NumberInertiaZones" , 1 );
 put( g , "ActivePowerDemand" , { one , T } , { 3 } );
 put( g , "InertiaDemand" , { Z , T } , { 5 } );
 unit( g.addGroup( "UnitBlock_0" ) );
 return( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 }

/*--------------------------------------------------------------------------*/
/// the coefficient of v in the inertia row of the UCBlock, NaN if absent

static double inertia_coef( UCBlock * b , const ColVariable * v )
{
 auto lf = static_cast< LinearFunction * >(
	    b->get_inertia_demand_constraints()[ 0 ][ 0 ].get_function() );
 const auto i = lf->is_active( v );
 if( i >= lf->get_num_active_var() )
  return( std::nan( "" ) );
 return( lf->get_coefficient( i ) );
 }

/*--------------------------------------------------------------------------*/
/* A change of the InertiaPower of a HydroUnitBlock has to reach the inertia
 * row of the UCBlock, both when the HydroUnitBlock is a unit of the UCBlock
 * and when it is inside a HydroSystemUnitBlock (with no
 * PolyhedralFunctionBlock, which is allowed); an InertiaPower given after
 * the rows were generated without it cannot be added to them, and is
 * refused. */

static void test_hydro_inertia( void )
{
 auto d = turbine_HU( 1 );
 d.inertia = { 1 };
 d.initV = { 50 };

 for( int sys = 0 ; sys < 2 ; ++sys ) {
  const std::string what = sys ? "hydro inertia, in a HydroSystemUnitBlock"
                               : "hydro inertia";
  auto b = inertia_UC( [ & ]( netCDF::NcGroup u ) {
   if( sys ) {
    u.putAtt( "type" , "HydroSystemUnitBlock" );
    u.addDim( "TimeHorizon" , 1 );
    u.addDim( "NumberHydroUnits" , 1 );
    write_HU( u.addGroup( "HydroUnitBlock_0" ) , d );
    }
   else
    write_HU( u , d );
   } );
  if( ! b ) {
   check( false , what + ": the UCBlock is not read" );
   continue;
   }
  HydroUnitBlock * hub = nullptr;
  if( sys ) {
   auto hsub = dynamic_cast< HydroSystemUnitBlock * >(
						  b->get_unit_block( 0 ) );
   if( hsub ) {
    check( hsub->get_polyhedral_function_block() == nullptr ,
	   what + ": a PolyhedralFunctionBlock out of nothing" );
    hub = hsub->get_hydro_unit_block( 0 );
    }
   }
  else
   hub = dynamic_cast< HydroUnitBlock * >( b->get_unit_block( 0 ) );
  if( ! hub ) {
   check( false , what + ": the HydroUnitBlock is not there" );
   delete b;
   continue;
   }
  try {
   generate_all( b );
   }
  catch( std::exception & e ) {
   check( false , what + ": the abstract representation throws " +
	  e.what() );
   delete b;
   continue;
   }
  auto fs = new WeightFakeSolver();
  b->register_Solver( fs );
  const auto p = hub->get_active_power( 0 , 0 );
  check( close( inertia_coef( b , p ) , 1 ) ,
	 what + ": coefficient " + str( inertia_coef( b , p ) ) +
	 " instead of 1" );
  std::vector< double > val = { 2 };
  hub->set_inertia_power( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
  check( close( inertia_coef( b , p ) , 2 ) ,
	 what + ": coefficient " + str( inertia_coef( b , p ) ) +
	 " after set_inertia_power( 2 )" );

  // the copies of the HydroUnitBlock, also inside the HydroSystemUnitBlock,
  // which reach the UCBlock through the unit that holds it, and multiply
  // those of the unit; the rows keep the coefficients of one copy
  try {
   hub->set_weight( 3 );
   if( sys )
    b->get_unit_block( 0 )->set_weight( 2 );
   const double copies = sys ? 6 : 3;
   check( close( b->get_unit_block( 0 )->get_copies( 0 ) , copies ) ,
	  what + ": " + str( b->get_unit_block( 0 )->get_copies( 0 ) ) +
	  " copies of the generator instead of " + str( copies ) );
   check( close( inertia_coef( b , p ) , 2 ) ,
	  what + ": coefficient " + str( inertia_coef( b , p ) ) +
	  " after the copies" );
   }
  catch( std::exception & e ) {
   check( false , what + ": the copies throw " + e.what() );
   }
  b->unregister_Solver( fs , true );
  delete b;
  }

 d.inertia.clear();
 auto b = inertia_UC( [ & ]( netCDF::NcGroup u ) { write_HU( u , d ); } );
 if( ! b ) {
  check( false , "hydro inertia added: the UCBlock is not read" );
  return;
  }
 generate_all( b );
 auto fs = new WeightFakeSolver();
 b->register_Solver( fs );
 bool thrown = false;
 try {
  std::vector< double > val = { 2 };
  static_cast< HydroUnitBlock * >( b->get_unit_block( 0 ) )->
   set_inertia_power( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "hydro inertia added after the rows: accepted" );
 b->unregister_Solver( fs , true );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* HydroSystemUnitBlock: the active Variable of the PolyhedralFunction are
 * the final volumes, unit after unit and reservoir after reservoir; a
 * concave PolyhedralFunction is refused. */

static void test_hydro_system( void )
{
 auto d0 = turbine_HU( 2 );  // two reservoirs
 d0.R = 2;
 d0.maxV.assign( 4 , 100 );
 auto d1 = turbine_HU( 2 );  // one reservoir

 for( int concave = 0 ; concave < 2 ; ++concave ) {
  auto g = new_group( "HS" , true );
  g.putAtt( "type" , "HydroSystemUnitBlock" );
  g.addDim( "TimeHorizon" , 2 );
  g.addDim( "NumberHydroUnits" , 2 );
  write_HU( g.addGroup( "HydroUnitBlock_0" ) , d0 );
  write_HU( g.addGroup( "HydroUnitBlock_1" ) , d1 );
  auto pg = g.addGroup( "PolyhedralFunctionBlock" );
  pg.putAtt( "type" , "PolyhedralFunctionBlock" );
  auto nv = pg.addDim( "PolyFunction_NumVar" , 3 );
  auto nr = pg.addDim( "PolyFunction_NumRow" , 1 );
  put( pg , "PolyFunction_A" , { nr , nv } , { -1 , -2 , -3 } );
  put( pg , "PolyFunction_b" , nr , { 0 } );
  if( concave )
   pg.addDim( "PolyFunction_sign" , 0 );

  HydroSystemUnitBlock * b = nullptr;
  std::string why;
  try {
   b = dynamic_cast< HydroSystemUnitBlock * >( Block::new_Block( g ) );
   }
  catch( std::invalid_argument & e ) {
   why = e.what();
   }
  if( concave ) {
   check( ! b , "hydro system: a concave future cost accepted" );
   delete b;
   continue;
   }
  if( ! b ) {
   check( false , "hydro system: not read " + why );
   continue;
   }
  generate_all( b );
  auto & pf = b->get_polyhedral_function_block()->get_PolyhedralFunction();
  const auto h0 = b->get_hydro_unit_block( 0 );
  const auto h1 = b->get_hydro_unit_block( 1 );
  check( ( pf.get_num_active_var() == 3 ) &&
	 ( pf.get_active_var( 0 ) == h0->get_volume( 0 , 1 ) ) &&
	 ( pf.get_active_var( 1 ) == h0->get_volume( 1 , 1 ) ) &&
	 ( pf.get_active_var( 2 ) == h1->get_volume( 0 , 1 ) ) ,
	 "hydro system: the arguments of the future cost are not the final "
	 "volumes in order" );
  #ifndef NDEBUG
  bool thrown = false;
  try {
   b->get_hydro_unit_block( 2 );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , "hydro system: get_hydro_unit_block( 2 ) of 2 accepted" );
  #endif
  delete b;
  }
 }

/*--------------------------------------------------------------------------*/
/* HydroSystemUnitBlock: its Solution holds all the Variable of its tree,
 * those of the PolyhedralFunctionBlock included, which carry the future cost
 * of the water; a Solution that misses them, written in the Block, leaves
 * them at whatever value they had, and the cost of the point is not that of
 * the solution. */

static Configuration * read_test_cfg( const std::string & name );

static void test_hydro_system_solution( void )
{
 auto d0 = turbine_HU( 2 );
 d0.R = 2;
 d0.maxV.assign( 4 , 100 );
 auto d1 = turbine_HU( 2 );

 auto g = new_group( "HSS" , true );
 g.putAtt( "type" , "HydroSystemUnitBlock" );
 g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberHydroUnits" , 2 );
 write_HU( g.addGroup( "HydroUnitBlock_0" ) , d0 );
 write_HU( g.addGroup( "HydroUnitBlock_1" ) , d1 );
 auto pg = g.addGroup( "PolyhedralFunctionBlock" );
 pg.putAtt( "type" , "PolyhedralFunctionBlock" );
 auto nv = pg.addDim( "PolyFunction_NumVar" , 3 );
 auto nr = pg.addDim( "PolyFunction_NumRow" , 2 );
 put( pg , "PolyFunction_A" , { nr , nv } , { -1 , -2 , -3 , -2 , -1 , 0 } );
 put( pg , "PolyFunction_b" , nr , { 500 , 300 } );

 std::unique_ptr< HydroSystemUnitBlock > b(
       dynamic_cast< HydroSystemUnitBlock * >( Block::new_Block( g ) ) );
 if( ! b ) {
  check( false , "hydro system Solution: not read" );
  return;
  }

 // the linearized representation, whose epigraph Variable carries the
 // value of the future cost [see PFBCfg.txt]
 const auto pfb = b->get_polyhedral_function_block();
 std::unique_ptr< BlockConfig > bc(
       dynamic_cast< BlockConfig * >( read_test_cfg( "PFBCfg.txt" ) ) );
 if( ! bc ) {
  check( false , "hydro system Solution: PFBCfg.txt not read" );
  return;
  }
 bc->apply( pfb );
 generate_all( b.get() );

 // all the ColVariable of the tree, with the Block they belong to
 std::vector< std::pair< ColVariable * , Block * > > vars;
 std::function< void( Block * ) > collect = [ & ]( Block * blk ) {
  blk->for_each_variable_group( [ & ]( const BaseGroup & grp ) {
    grp.for_each( [ & ]( Variable & v ) {
      if( auto cv = dynamic_cast< ColVariable * >( & v ) )
       vars.emplace_back( cv , blk ); } ); } );
  for( auto nb : blk->get_nested_Blocks() )
   collect( nb );
  };
 collect( b.get() );

 check( std::any_of( vars.begin() , vars.end() ,
                     [ pfb ]( const auto & p ) {
                      return( p.second == pfb ); } ) ,
	"hydro system Solution: the PolyhedralFunctionBlock has no Variable" );

 for( Index i = 0 ; i < vars.size() ; ++i )
  vars[ i ].first->set_value( 0.5 * ( i + 1 ) );

 std::unique_ptr< Solution > sol( b->get_Solution( nullptr , false ) );
 std::unique_ptr< Solution > cln( sol->clone() );

 auto restored = [ & ]( Solution * s , const std::string & what ) {
  for( auto & p : vars )
   p.first->set_value( -7 );
  s->write( b.get() );
  for( Index i = 0 ; i < vars.size() ; ++i )
   if( vars[ i ].first->get_value() != 0.5 * ( i + 1 ) ) {
    check( false , "hydro system Solution: " + what + " does not write a "
	   "Variable of the " + vars[ i ].second->classname() );
    return;
    }
  };

 restored( sol.get() , "the Solution" );
 restored( cln.get() , "its clone" );
 }

/*--------------------------------------------------------------------------*/
/*----------------- THE Solution IN netCDF, BOTH FORMATS -------------------*/
/*--------------------------------------------------------------------------*/
/// the ColVariable and the RowConstraint of the tree of b, in a fixed order

static void tree_of( Block * b , std::vector< ColVariable * > & vars ,
		     std::vector< RowConstraint * > & rows )
{
 b->for_each_variable_group( [ & ]( const BaseGroup & g ) {
   g.for_each( [ & ]( Variable & v ) {
     if( auto cv = dynamic_cast< ColVariable * >( & v ) )
      vars.push_back( cv ); } ); } );
 b->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
   g.for_each( [ & ]( Constraint & c ) {
     if( auto rc = dynamic_cast< RowConstraint * >( & c ) )
      rows.push_back( rc ); } ); } );
 for( auto nb : b->get_nested_Blocks() )
  tree_of( nb , vars , rows );
 }

/*--------------------------------------------------------------------------*/
/// a different value for each ColVariable and a different dual for each
/// RowConstraint of the tree of b, all positive

static void set_distinct( Block * b )
{
 std::vector< ColVariable * > vars;
 std::vector< RowConstraint * > rows;
 tree_of( b , vars , rows );
 for( Index k = 0 ; k < vars.size() ; ++k )
  vars[ k ]->set_value( 1 + 0.125 * k );
 for( Index k = 0 ; k < rows.size() ; ++k )
  rows[ k ]->set_dual( 0.5 + 0.125 * k );
 }

/*--------------------------------------------------------------------------*/
/* The Solution s, read from b, and r, read back from what s wrote in
 * netCDF, are written in turn in the tree of b, whose Variable and duals are
 * first set to -7, which no Solution holds: they have to leave the same
 * values and duals, bitwise. The Variable in must have to be given back by
 * r with the value they had when s was read, as the ones the Solution is
 * there for. The values and duals of b are left as they were. */

static void same_writing( Block * b , Solution * s , Solution * r ,
			  const std::vector< const ColVariable * > & must ,
			  const std::string & who )
{
 std::vector< ColVariable * > vars;
 std::vector< RowConstraint * > rows;
 tree_of( b , vars , rows );

 auto state = [ & ]( std::vector< double > & x , std::vector< double > & d ) {
  for( auto v : vars )
   x.push_back( v->get_value() );
  for( auto c : rows )
   d.push_back( c->get_dual() );
  };

 std::vector< double > x0 , d0 , xs , ds , xr , dr;
 state( x0 , d0 );

 auto written = [ & ]( Solution * sol , std::vector< double > & x ,
		       std::vector< double > & d ) {
  for( auto v : vars )
   v->set_value( -7 );
  for( auto c : rows )
   c->set_dual( -7 );
  sol->write( b );
  state( x , d );
  };

 try {
  written( s , xs , ds );
  written( r , xr , dr );
  bool ok = true;
  for( Index k = 0 ; ok && ( k < vars.size() ) ; ++k )
   if( xs[ k ] != xr[ k ] ) {
    check( false , who + ": Variable " + std::to_string( k ) + " is " +
	   str( xr[ k ] ) + " read back, " + str( xs[ k ] ) + " from the "
	   "Solution" );
    ok = false;
    }
  for( Index k = 0 ; ok && ( k < rows.size() ) ; ++k )
   if( ds[ k ] != dr[ k ] ) {
    check( false , who + ": the dual of row " + std::to_string( k ) +
	   " is " + str( dr[ k ] ) + " read back, " + str( ds[ k ] ) +
	   " from the Solution" );
    ok = false;
    }
  for( Index k = 0 ; ok && ( k < vars.size() ) ; ++k )
   if( ( xr[ k ] != x0[ k ] ) &&
       ( std::find( must.begin() , must.end() , vars[ k ] ) != must.end() ) ) {
    check( false , who + ": Variable " + std::to_string( k ) + " is " +
	   str( xr[ k ] ) + " read back, not " + str( x0[ k ] ) );
    ok = false;
    }
  }
 catch( std::exception & e ) {
  check( false , who + ": writing throws " + e.what() );
  }

 for( Index k = 0 ; k < vars.size() ; ++k )
  vars[ k ]->set_value( x0[ k ] );
 for( Index k = 0 ; k < rows.size() ; ++k )
  rows[ k ]->set_dual( d0[ k ] );
 }

/*--------------------------------------------------------------------------*/
/// what r, read back from the group sg, writes in a new group has to be
/// what is in sg

static void same_again( Solution * r , const netCDF::NcGroup & sg ,
			const std::string & who )
{
 try {
  auto sg2 = new_group( "SOL" );
  r->serialize( sg2 );
  std::string why;
  const bool same = same_group( sg , sg2 , why );
  check( same , who + ": written again, " + why );
  }
 catch( std::exception & e ) {
  check( false , who + ": writing it again throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/// the node injections of the network nb and, if flows, its flows (one per
/// line, the "from" ones of an ACNetworkBlock) and auxiliary Variable

static std::vector< const ColVariable * > flow_vars( NetworkBlock * nb ,
						     bool flows = true )
{
 std::vector< const ColVariable * > v;
 for( Index t = 0 ; t < nb->get_number_intervals() ; ++t ) {
  if( auto inj = nb->get_const_node_injection( t ) )
   for( Index n = 0 ; n < nb->get_number_nodes() ; ++n )
    v.push_back( & inj[ n ] );
  }
 auto dc = dynamic_cast< DCNetworkBlock * >( nb );
 if( dc && flows ) {
  const auto & f = dc->get_power_flow();
  for( Index l = 0 ; ( l < dc->get_number_lines() ) && ( l < f.size() ) ;
       ++l )
   v.push_back( & f[ l ] );
  for( const auto & a : dc->get_auxiliary_variable() )
   v.push_back( & a );
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/
/* Two networks of the same kind, with every Variable and dual different,
 * have their Solution (in the Configuration of file cfg, the default one if
 * cfg is empty) written in netCDF in the natural format, one group each,
 * and in the compressed one, both in a single group, and read back: the
 * Solution read back has to write in each network what the one written
 * writes, and the clone of the latter as well, the node injections and, if
 * flows, the flows given back, and to write in netCDF what it was read
 * from. The compressed format, which needs all the Solution, refuses an
 * absent one and leaves its group empty. The networks are those of the
 * group g, generated in the formulation wf if it is not negative; who
 * names the case. */

static void check_net_solution( const netCDF::NcGroup & g , int wf ,
				const std::string & cfg , bool flows ,
				const std::string & who )
{
 std::unique_ptr< Configuration > c;
 if( ! cfg.empty() ) {
  c.reset( read_test_cfg( cfg ) );
  if( ! c ) {
   check( false , who + ": " + cfg + " not read" );
   return;
   }
  }

 std::vector< std::unique_ptr< NetworkBlock > > nb;
 std::vector< std::unique_ptr< NetworkBlockSolution > > sol;
 try {
  for( Index i = 0 ; i < 2 ; ++i ) {
   nb.emplace_back( dynamic_cast< NetworkBlock * >( Block::new_Block( g ) ) );
   // the bounds of the node injections, which a UCBlock would set
   for( Index t = 0 ; t < nb[ i ]->get_number_intervals() ; ++t )
    for( Index n = 0 ; n < nb[ i ]->get_number_nodes() ; ++n ) {
     nb[ i ]->set_min_node_injection( -10 , n , t );
     nb[ i ]->set_max_node_injection( 10 , n , t );
     }
   if( auto ac = dynamic_cast< ACNetworkBlock * >( nb[ i ].get() ) )
    for( Index n = 0 ; n < ac->get_number_nodes() ; ++n ) {
     ac->set_min_reactive_node_injection( -10 , n , 0 );
     ac->set_max_reactive_node_injection( 10 , n , 0 );
     }
   if( wf >= 0 ) {
    SimpleConfiguration< int > f( wf );
    nb[ i ]->generate_abstract_variables( & f );
    }
   generate_all( nb[ i ].get() );
   set_distinct( nb[ i ].get() );
   if( i )  // the second network has values of its own
    for( auto v : flow_vars( nb[ i ].get() ) )
     const_cast< ColVariable * >( v )->set_value( v->get_value() + 1000 );
   sol.emplace_back( dynamic_cast< NetworkBlockSolution * >(
				 nb[ i ]->get_Solution( c.get() , false ) ) );
   }
  }
 catch( std::exception & e ) {
  check( false , who + ": the networks throw " + e.what() );
  return;
  }

 for( Index i = 0 ; i < 2 ; ++i ) {
  std::unique_ptr< Solution > cln( sol[ i ]->clone() );
  same_writing( nb[ i ].get() , sol[ i ].get() , cln.get() ,
		flow_vars( nb[ i ].get() , flows ) ,
		who + ", the clone of network " + std::to_string( i ) );
  }

 // the natural format
 for( Index i = 0 ; i < 2 ; ++i ) {
  const auto what = who + ", natural format, network " + std::to_string( i );
  try {
   auto sg = new_group( "SOL" );
   sol[ i ]->serialize( sg );
   std::unique_ptr< Solution > r( Solution::new_Solution( sg ) );
   check( r != nullptr , what + ": not read back" );
   if( r ) {
    same_writing( nb[ i ].get() , sol[ i ].get() , r.get() ,
		  flow_vars( nb[ i ].get() , flows ) , what );
    same_again( r.get() , sg , what );
    }
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 // the compressed format
 const auto what = who + ", compressed format";
 try {
  auto sg = new_group( "SOL" );
  std::vector< NetworkBlockSolution * > s = { sol[ 0 ].get() ,
					      sol[ 1 ].get() };
  NetworkBlockSolution::serialize( sg , s );
  std::vector< NetworkBlockSolution * > r( 2 , nullptr );
  std::vector< std::unique_ptr< NetworkBlockSolution > > keep;
  try {
   NetworkBlockSolution::deserialize( sg , r );
   }
  catch( ... ) {
   for( auto ri : r )
    delete ri;
   throw;
   }
  for( auto ri : r )
   keep.emplace_back( ri );
  for( Index i = 0 ; i < 2 ; ++i )
   same_writing( nb[ i ].get() , sol[ i ].get() , r[ i ] ,
		 flow_vars( nb[ i ].get() , flows ) ,
		 what + ", network " + std::to_string( i ) );
  auto sg2 = new_group( "SOL" );
  NetworkBlockSolution::serialize( sg2 , r );
  std::string why;
  const bool same = same_group( sg , sg2 , why );
  check( same , what + ": written again, " + why );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }

 // the compressed format cannot say that a Solution is absent
 auto sg = new_group( "SOL" );
 bool refused = false;
 try {
  std::vector< NetworkBlockSolution * > s = { sol[ 0 ].get() , nullptr };
  NetworkBlockSolution::serialize( sg , s );
  }
 catch( std::invalid_argument & ) { refused = true; }
 catch( std::exception & ) {}
 check( refused && sg.getDims().empty() && sg.getVars().empty() &&
	sg.getAtts().empty() , what + ": an absent Solution is not refused, "
	"or the group is written" );
 }

/*--------------------------------------------------------------------------*/
/* The Solution of each kind of network goes through netCDF in both formats
 * [see check_net_solution()], on the edges: a DCNetworkBlock with no cost of
 * the lines (no auxiliary Variable), and with one; an ACNetworkBlock with a
 * cost, with everything and with the reactive injections but no flow; an
 * ECNetworkBlock of one interval (whose scalars are netCDF scalars) and of
 * two (whose compressed format has "EndInstant"). */

static void test_net_solution_formats( void )
{
 const double B = 100;
 const std::vector< NetLine > tri = { { 0 , 1 , 1 , -B , B } ,
				      { 1 , 2 , 2 , -B , B } ,
				      { 0 , 2 , 4 , -B , B } };
 for( bool cost : { false , true } ) {
  auto g = write_net( "DCNetworkBlock" , 3 , tri , { 1 , 2 , 3 } );
  put( g , "NetworkCost" , g.getDim( "NumberLines" ) ,
       cost ? std::vector< double >{ 2 , 0 , 3 } :
	      std::vector< double >{ 0 , 0 , 0 } );
  check_net_solution( g , 0 , "" , true ,
		      std::string( "DC network Solution, " ) +
		      ( cost ? "a cost" : "no cost" ) );
  }

 auto g = write_net( "ACNetworkBlock" , 3 , tri , { 1 , 2 , 3 } );
 auto L = g.getDim( "NumberLines" );
 auto N = g.getDim( "NumberNodes" );
 put( g , "NetworkCost" , L , { 1 , 1 , 1 } );
 put( g , "LineRATEA" , L , { 100 , 100 , 100 } );
 put( g , "LineReactance" , L , { 0.1 , 0.2 , 0.3 } );
 put( g , "LineResistance" , L , { 0.01 , 0.02 , 0.03 } );
 put( g , "LineMinAngle" , L , { -30 , -30 , -30 } );
 put( g , "LineMaxAngle" , L , { 30 , 30 , 30 } );
 put( g , "NodeConductance" , N , { 0 , 0 , 0 } );
 put( g , "NodeSusceptance" , N , { 0 , 0 , 0 } );
 put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 , 1.1 } );
 put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 , 0.9 } );
 put( g , "ReactiveDemand" , N , { 0.5 , 0.5 , 0.5 } );
 check_net_solution( g , -1 , "" , true ,
		     "AC network Solution, everything" );
 check_net_solution( g , -1 , "ACSolCfg-injection.txt" , false ,
		     "AC network Solution, no flow" );

 for( Index ni : { 1 , 2 } ) {
  auto e = new_group( "EC" , true );
  e.putAtt( "type" , "ECNetworkBlock" );
  auto I = e.addDim( "NumberIntervals" , ni );
  auto EN = e.addDim( "NumberNodes" , 2 );
  put( e , "BuyPrice" , I , std::vector< double >( ni , 3 ) );
  put( e , "SellPrice" , I , std::vector< double >( ni , 1 ) );
  put( e , "PeakTariff" , 2 );
  put( e , "ActiveDemand" , { I , EN } ,
       std::vector< double >( 2 * ni , 5 ) );
  check_net_solution( e , -1 , "" , true , "EC network Solution, " +
		      std::to_string( ni ) + " interval(s)" );
  }
 }

/*--------------------------------------------------------------------------*/
/* The data of the networks given as netCDF scalars, which are the same for
 * every line, node or instant: a DCNetworkBlock with two lines and two
 * instants and every datum of the lines a scalar (the efficiency on HVDC
 * lines, that of a line with susceptance being 1), an ACNetworkBlock with
 * its impedances, its rate and the bounds of the voltages scalars, and an
 * ECNetworkBlock of three intervals with scalar prices. */

static void test_net_scalar_data( void )
{
 auto lines = []( const std::string & type , double sus ) {
  auto g = new_group( "NET" , true );
  g.putAtt( "type" , type );
  auto ND = g.addDim( "NumberNodes" , 3 );
  auto L = g.addDim( "NumberLines" , 2 );
  g.addDim( "NumberInstants" , 2 );
  put_int( g , "StartLine" , L , { 0 , 1 } );
  put_int( g , "EndLine" , L , { 1 , 2 } );
  put( g , "LineSusceptance" , sus );
  put( g , "MaxPowerFlow" , 7 );
  put( g , "MinPowerFlow" , -7 );
  put( g , "Efficiency" , 0.9 );
  put( g , "NetworkCost" , 2 );
  put( g , "ActiveDemand" , ND , { 0 , 0 , 0 } );
  return( g );
  };

 try {
  for( double sus : { 5 , 0 } ) {
   std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
		       Block::new_Block( lines( "DCNetworkBlock" , sus ) ) ) );
   auto nd = static_cast< DCNetworkBlock::DCNetworkData * >(
						     nb->get_NetworkData() );
   bool ok = ( nd->get_network_cost().size() == 2 ) &&
	     ( nd->get_line_susceptance().size() == ( sus ? 2 : 0 ) );
   for( Index l = 0 ; ok && ( l < 2 ) ; ++l ) {
    ok = ( nd->get_network_cost()[ l ] == 2 ) &&
	 ( ( ! sus ) || ( nd->get_line_susceptance()[ l ] == sus ) );
    for( Index t = 0 ; t < 2 ; ++t )
     ok = ok && ( nd->get_max_power_flow( l , t ) == 7 ) &&
	  ( nd->get_min_power_flow( l , t ) == -7 ) &&
	  ( nd->get_line_efficiency( l , t ) == ( sus ? 1 : 0.9 ) );
    }
   check( ok , "scalar data: a scalar of the DC lines of susceptance " +
	  str( sus ) + " is not the same for every line and instant" );
   }
  }
 catch( std::exception & e ) {
  check( false , std::string( "scalar data: the DC network throws " ) +
	 e.what() );
  }

 try {
  auto g = lines( "ACNetworkBlock" , 5 );
  put( g , "LineReactance" , 0.1 );
  put( g , "LineResistance" , 0.01 );
  put( g , "LineRATEA" , 100 );
  put( g , "NodeMaxVoltage" , 1.1 );
  put( g , "NodeMinVoltage" , 0.9 );
  std::unique_ptr< ACNetworkBlock > nb( dynamic_cast< ACNetworkBlock * >(
						  Block::new_Block( g ) ) );
  auto nd = static_cast< ACNetworkBlock::ACNetworkData * >(
						    nb->get_NetworkData() );
  const std::vector< double > x( 2 , 0.1 ) , r( 2 , 0.01 ) ,
			      vmx( 3 , 1.1 ) , vmn( 3 , 0.9 );
  check( ( nd->get_line_reactance() == x ) &&
	 ( nd->get_line_resistance() == r ) &&
	 ( nd->get_node_max_voltage() == vmx ) &&
	 ( nd->get_node_min_voltage() == vmn ) , "scalar data: a scalar of "
	 "the AC lines or nodes is not the same for every line or node" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "scalar data: the AC network throws " ) +
	 e.what() );
  }

 try {
  auto e = new_group( "EC" , true );
  e.putAtt( "type" , "ECNetworkBlock" );
  auto I = e.addDim( "NumberIntervals" , 3 );
  auto N = e.addDim( "NumberNodes" , 2 );
  put( e , "BuyPrice" , 3 );
  put( e , "SellPrice" , 1 );
  put( e , "RewardPrice" , 2 );
  put( e , "PeakTariff" , 2 );
  put( e , "ActiveDemand" , { I , N } , std::vector< double >( 6 , 5 ) );
  std::unique_ptr< ECNetworkBlock > nb( dynamic_cast< ECNetworkBlock * >(
						  Block::new_Block( e ) ) );
  bool ok = true;
  for( Index t = 0 ; t < 3 ; ++t )
   ok = ok && ( nb->get_buy_price( t ) == 3 ) &&
	( nb->get_sell_price( t ) == 1 );
  check( ok , "scalar data: a scalar price is not the same for every "
	 "interval" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "scalar data: the EC network throws " ) +
	 e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* A Solution whose values indexed over the lines, the nodes or the instants
 * are netCDF scalars, which its format does not have: read() and write()
 * run over the lines, the nodes or the instants of the Block, and a vector
 * of one value read past its end. Each value of a DCNetworkBlockSolution
 * and of an ACNetworkBlockSolution of three lines and three nodes, and the
 * storage level and the intake of a BatteryUnitBlockSolution of three
 * instants, has to be refused by deserialize() when it is a scalar. A
 * UnitBlockSolution with no "NumberGenerators", instead, takes its values
 * as scalars, which are the same at every instant as with
 * "NumberGenerators". */

static BatteryUnitBlock * new_BU( Index T ,
				  const std::vector< std::pair< std::string ,
				   std::vector< double > > > & data ,
				  std::string * why );

static void test_sol_scalars( void )
{
 const double B = 100;
 const std::vector< NetLine > tri = { { 0 , 1 , 1 , -B , B } ,
				      { 1 , 2 , 2 , -B , B } ,
				      { 0 , 2 , 4 , -B , B } };

 // the Solution of the network b out of a group with the scalar name and
 // the values of the lines in full: true if deserialize() refuses it,
 // otherwise it is read from and written into b
 auto refused = []( Block * b , const std::string & type ,
		    const std::string & name ,
		    const std::vector< std::string > & full ) {
  auto sg = new_group( "SOL" );
  sg.putAtt( "type" , type );
  sg.addDim( "NumberNodes" , 3 );
  auto L = sg.addDim( "NumberLines" , 3 );
  for( const auto & f : full )
   put( sg , f , L , { 1 , 2 , 3 } );
  put( sg , name , 1 );
  std::unique_ptr< Solution > s( Solution::new_Solution( type ) );
  try {
   s->deserialize( sg );
   }
  catch( std::invalid_argument & ) { return( true ); }
  s->read( b );
  s->write( b );
  return( false );
  };

 for( const std::string type : { "DCNetworkBlock" , "ACNetworkBlock" } ) {
  auto g = write_net( type , 3 , tri , { 1 , 2 , 3 } );
  std::vector< std::string > names = { "FlowValue" , "AuxiliaryValue" ,
				       "DualCost" };
  if( type == "ACNetworkBlock" ) {
   auto L = g.getDim( "NumberLines" );
   auto N = g.getDim( "NumberNodes" );
   put( g , "LineRATEA" , L , { 100 , 100 , 100 } );
   put( g , "LineReactance" , L , { 0.1 , 0.2 , 0.3 } );
   put( g , "LineResistance" , L , { 0.01 , 0.02 , 0.03 } );
   put( g , "NodeConductance" , N , { 0 , 0 , 0 } );
   put( g , "NodeSusceptance" , N , { 0 , 0 , 0 } );
   put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 , 1.1 } );
   put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 , 0.9 } );
   put( g , "ReactiveDemand" , N , { 0.5 , 0.5 , 0.5 } );
   names.insert( names.end() , { "NodeInjectionReactive" ,
				 "ReactiveFlowFromValue" ,
				 "ReactiveFlowToValue" } );
   }
  put( g , "NetworkCost" , g.getDim( "NumberLines" ) , { 2 , 0 , 3 } );
  for( const auto & name : names ) {
   const auto what = type + " Solution, scalar " + name;
   try {
    std::unique_ptr< NetworkBlock > nb( dynamic_cast< NetworkBlock * >(
						  Block::new_Block( g ) ) );
    for( Index n = 0 ; n < 3 ; ++n ) {
     nb->set_min_node_injection( -10 , n , 0 );
     nb->set_max_node_injection( 10 , n , 0 );
     }
    if( auto ac = dynamic_cast< ACNetworkBlock * >( nb.get() ) )
     for( Index n = 0 ; n < 3 ; ++n ) {
      ac->set_min_reactive_node_injection( -10 , n , 0 );
      ac->set_max_reactive_node_injection( 10 , n , 0 );
      }
    generate_all( nb.get() );
    // the reactive flows go in pairs
    std::vector< std::string > full;
    if( name == "ReactiveFlowFromValue" )
     full = { "ReactiveFlowToValue" };
    if( name == "ReactiveFlowToValue" )
     full = { "ReactiveFlowFromValue" };
    check( refused( nb.get() , type + "Solution" , name , full ) ,
	   what + ": not refused" );
    }
   catch( std::exception & e ) {
    check( false , what + ": throws " + e.what() );
    }
   }
  }

 for( const std::string name : { "StorageLevel" , "InOutTake" } ) {
  const auto what = "BatteryUnitBlock Solution, scalar " + name;
  try {
   std::unique_ptr< BatteryUnitBlock > bu( new_BU( 3 ,
	{ { "MinStorage" , { 0 , 0 , 0 } } ,
	  { "MaxStorage" , { 20 , 20 , 20 } } ,
	  { "MaxPower" , { 10 , 10 , 10 } } ,
	  { "MinPower" , { -10 , -10 , -10 } } ,
	  { "InitialStorage" , { 5 } } } , nullptr ) );
   generate_all( bu.get() );
   auto sg = new_group( "SOL" );
   sg.putAtt( "type" , "BatteryUnitBlockSolution" );
   auto TH = sg.addDim( "TimeHorizon" , 3 );
   const std::string other = ( name == "StorageLevel" ) ? "InOutTake" :
							"StorageLevel";
   put( sg , other , TH , { 1 , 2 , 3 } );
   put( sg , name , 1 );
   bool no = false;
   std::unique_ptr< Solution > s( Solution::new_Solution(
					      "BatteryUnitBlockSolution" ) );
   try {
    s->deserialize( sg );
    }
   catch( std::invalid_argument & ) { no = true; }
   if( ! no ) {
    s->read( bu.get() );
    s->write( bu.get() );
    }
   check( no , what + ": not refused" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 for( bool ng : { false , true } ) {
  const std::string what = std::string( "UnitBlock Solution, scalar " ) +
			   "ActivePower, " + ( ng ? "with" : "no" ) +
			   " NumberGenerators";
  try {
   TUData d;
   d.T = 3;
   std::unique_ptr< ThermalUnitBlock > tub( new_TU( d ) );
   generate_all( tub.get() );
   auto sg = new_group( "SOL" );
   sg.putAtt( "type" , "UnitBlockSolution" );
   sg.addDim( "TimeHorizon" , 3 );
   if( ng )
    sg.addDim( "NumberGenerators" , 1 );
   put( sg , "ActivePower" , 7 );
   std::unique_ptr< Solution > s( Solution::new_Solution( sg ) );
   if( ! s ) {
    check( false , what + ": not read" );
    continue;
    }
   s->write( tub.get() );
   bool ok = true;
   for( Index t = 0 ; t < 3 ; ++t )
    ok = ok && ( tub->get_active_power( 0 )[ t ].get_value() == 7 );
   check( ok , what + ": not the same at every instant" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The Solution of a DesignNetworkBlock with three sub-networks goes through
 * netCDF with the default Configuration, whose sub-Solution are in the
 * compressed format in its own group, together with the dimensions of its
 * own node injections (which it does not hold), with that of
 * DNBSolCfg-natural.txt, whose sub-Solution have a group each, and with
 * that of DNBSolCfg-noinjection.txt, whose sub-Solution are compressed and
 * hold the flows but not the node injections, bit 3 of the Configuration
 * (the compressed format) not being one of those passed to them: the one
 * read back has to write what the one written writes, and to write in
 * netCDF what it was read from. */

static void test_design_solution_formats( void )
{
 auto base = new_net( write_net( "DCNetworkBlock" , 2 , { { 0 , 1 , 1 ,
					      -5 , 5 } } , { 1 , 2 } ) , 0 );
 auto nd = base->get_NetworkData();

 for( const std::string cfg : { "" , "DNBSolCfg-natural.txt" ,
				"DNBSolCfg-noinjection.txt" } ) {
  const bool natural = ( cfg == "DNBSolCfg-natural.txt" );
  const bool injection = ( cfg != "DNBSolCfg-noinjection.txt" );
  const std::string who = "Design Solution, " +
   ( cfg.empty() ? std::string( "compressed format" ) : cfg );
  std::unique_ptr< Configuration > c;
  if( ! cfg.empty() ) {
   c.reset( read_test_cfg( cfg ) );
   if( ! c ) {
    check( false , who + ": not read" );
    continue;
    }
   }

  auto g = new_group( "DNB" , true );
  g.putAtt( "type" , "DesignNetworkBlock" );
  auto D = g.addDim( "NumberDesignLines" , 1 );
  g.addDim( "NumberSubNetwork" , 3 );
  put( g , "InvestmentCost" , D , { 10 } );
  put_int( g , "DesignLines" , D , { 0 } );

  auto d = new DesignNetworkBlock();
  d->set_NetworkData( nd );
  try {
   d->deserialize( g );
   d->generate_abstract_variables();  // all that a Solution needs
   set_distinct( d );
   std::vector< const ColVariable * > must;
   for( auto b : d->get_nested_Blocks() )
    if( injection )
     for( auto v : flow_vars( static_cast< NetworkBlock * >( b ) ) )
      must.push_back( v );
    else
     for( const auto & f : static_cast< DCNetworkBlock * >( b )
	                                               ->get_power_flow() )
      must.push_back( & f );
   if( injection )
    for( const auto & v : d->get_const_design() )
     must.push_back( & v );

   std::unique_ptr< Solution > s( d->get_Solution( c.get() , false ) );
   auto sg = new_group( "SOL" );
   s->serialize( sg );
   check( sg.getGroups().empty() != natural , who + ": the "
	  "sub-Solution are not in the format of the Configuration" );
   // the compressed sub-Solution have their node injections in sg
   check( natural || ( sg.getVar( "NodeInjection" ).isNull() != injection ) ,
	  who + ": the node injections of the sub-Solution are not as the "
	  "Configuration asks" );
   std::unique_ptr< Solution > r( Solution::new_Solution( sg ) );
   check( r != nullptr , who + ": not read back" );
   if( r ) {
    same_writing( d , s.get() , r.get() , must , who );
    same_again( r.get() , sg , who );
    }
   }
  catch( std::exception & e ) {
   check( false , who + ": throws " + e.what() );
   }
  for( auto b : d->get_nested_Blocks() )
   delete b;
  delete d;
  }

 delete base;
 }

/*--------------------------------------------------------------------------*/
/// a UCBlock of horizon T on the triangle 0 - 1 - 2 of DC lines whose
/// NetworkCost is cost, with an IntermittentUnitBlock on each node and a
/// SlackUnitBlock on node 2

static netCDF::NcGroup write_UC_triangle( Index T ,
					  const std::vector< double > & cost )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 g.addDim( "NumberUnits" , 4 );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 3 );
 auto G = g.addDim( "NumberElectricalGenerators" , 4 );
 put_int( g , "StartLine" , L , { 0 , 1 , 0 } );
 put_int( g , "EndLine" , L , { 1 , 2 , 2 } );
 put( g , "MinPowerFlow" , L , { -30 , -30 , -30 } );
 put( g , "MaxPowerFlow" , L , { 30 , 30 , 30 } );
 put( g , "LineSusceptance" , L , { 1 , 2 , 4 } );
 put( g , "NetworkCost" , L , cost );
 std::vector< double > demand( 3 * T );
 for( Index i = 0 ; i < demand.size() ; ++i )
  demand[ i ] = 10 + i;
 put( g , "ActivePowerDemand" , { N , TH } , demand );
 put_int( g , "GeneratorNode" , G , { 0 , 1 , 2 , 2 } );

 for( Index i = 0 ; i < 3 ; ++i ) {
  auto u = g.addGroup( "UnitBlock_" + std::to_string( i ) );
  u.putAtt( "type" , "IntermittentUnitBlock" );
  put( u , "MaxPower" , 100.0 );
  put( u , "ActivePowerCost" , 10.0 * ( i + 1 ) );
  }

 auto u = g.addGroup( "UnitBlock_3" );
 u.putAtt( "type" , "SlackUnitBlock" );
 put( u , "MaxPower" , 1000.0 );
 put( u , "ActivePowerCost" , 1000.0 );

 return( g );
 }

/*--------------------------------------------------------------------------*/
/* The UCBlockSolution of a UCBlock on three nodes, with every Variable and
 * dual different, goes through netCDF in the natural format of
 * UCSolCfg-natural.txt (a group per NetworkBlock, each of one instant) and
 * in the compressed one of UCSolCfg-compressed.txt, with a horizon of one
 * instant and of four, and lines with no cost (hence no auxiliary
 * Variable) and with one: the Solution read back has to write in the
 * UCBlock what the one written writes, the node injections, the flows and
 * the auxiliary Variable of every network included, and to write in netCDF
 * what it was read from. */

static void test_UC_solution_formats( void )
{
 for( const std::string cfg : { "UCSolCfg-natural.txt" ,
				"UCSolCfg-compressed.txt" } ) {
  std::unique_ptr< Configuration > c( read_test_cfg( cfg ) );
  if( ! c ) {
   check( false , "UCBlock Solution: " + cfg + " not read" );
   continue;
   }
  const bool natural = ( cfg == "UCSolCfg-natural.txt" );

  for( Index T : { 1 , 4 } )
   for( bool cost : { false , true } ) {
    const std::string who = "UCBlock Solution, " + cfg + ", T = " +
     std::to_string( T ) + ( cost ? ", a cost" : ", no cost" );
    auto g = write_UC_triangle( T , cost ?
				std::vector< double >{ 1 , 0 , 2 } :
				std::vector< double >{ 0 , 0 , 0 } );
    std::unique_ptr< UCBlock > uc;
    try {
     uc.reset( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
     generate_all( uc.get() );
     set_distinct( uc.get() );
     std::vector< const ColVariable * > must;
     for( Index t = 0 ; t < uc->get_number_networks() ; ++t ) {
      auto nbt = uc->get_network_block( t );
      auto dc = dynamic_cast< DCNetworkBlock * >( nbt );
      const Index na = cost ? 2 : 0;  // the line of cost 0 has none
      check( dc && ( dc->get_auxiliary_variable().size() == na ) ,
	     who + ": NetworkBlock " + std::to_string( t ) + " has not the "
	     "auxiliary Variable of its cost" );
      for( auto v : flow_vars( nbt ) )
       must.push_back( v );
      }

     std::unique_ptr< Solution > s( uc->get_Solution( c.get() , false ) );
     auto sg = new_group( "SOL" );
     s->serialize( sg );
     // both formats in the group "NetworkBlock", the natural one stacked
     // [see write_stacked()] and the compressed one not
     const auto nb = sg.getGroup( "NetworkBlock" );
     check( ( ! nb.isNull() ) && sg.getGroup( "NetworkBlock_0" ).isNull() &&
	    ( stacked_size( nb ) ==
	      ( natural ? uc->get_number_networks() : 0 ) ) ,
	    who + ": the NetworkBlock are not in the format of the "
	    "Configuration" );
     std::unique_ptr< Solution > r( Solution::new_Solution( sg ) );
     check( r != nullptr , who + ": not read back" );
     if( r ) {
      same_writing( uc.get() , s.get() , r.get() , must , who );
      same_again( r.get() , sg , who );
      }
     }
    catch( std::exception & e ) {
     check( false , who + ": throws " + e.what() );
     }
    }
  }
 }

/*--------------------------------------------------------------------------*/
/* The empty clone of a UCBlockSolution of the UCBlock on three nodes, with
 * the units, the networks and the node duals, in the natural format (11)
 * and in the compressed one (15), has the shape of the original: read from
 * the UCBlock it writes in it what the original writes, and in netCDF what
 * the original wrote. Summing to the original one with no duals (3) throws
 * std::invalid_argument, while the sum with its own copy doubles it. */

static void test_UC_solution_clone_sum( void )
{
 for( int wsol : { 11 , 15 } ) {
  const std::string who = "UCBlockSolution " + std::to_string( wsol );
  auto g = write_UC_triangle( 4 , { 1 , 0 , 2 } );
  std::unique_ptr< UCBlock > uc;
  try {
   uc.reset( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
   generate_all( uc.get() );
   set_distinct( uc.get() );
   std::vector< const ColVariable * > must;
   for( Index t = 0 ; t < uc->get_number_networks() ; ++t )
    for( auto v : flow_vars( uc->get_network_block( t ) ) )
     must.push_back( v );

   SimpleConfiguration< int > c( wsol );
   std::unique_ptr< Solution > s( uc->get_Solution( & c , false ) );
   auto sg = new_group( "SOL" );
   s->serialize( sg );

   std::unique_ptr< Solution > e( s->clone( true ) );
   check( dynamic_cast< UCBlockSolution * >( e.get() ) != nullptr ,
	  who + ": the empty clone is not a UCBlockSolution" );
   e->read( uc.get() );
   same_writing( uc.get() , s.get() , e.get() , must ,
		 who + ", empty clone" );
   same_again( e.get() , sg , who + ", empty clone" );

   SimpleConfiguration< int > c3( 3 );
   std::unique_ptr< Solution > p( uc->get_Solution( & c3 , false ) );
   bool thrown = false;
   try {
    s->sum( p.get() , 1 );
    }
   catch( std::invalid_argument & ) {
    thrown = true;
    }
   check( thrown , who + ": the sum with no duals does not throw" );

   std::unique_ptr< Solution > d( s->clone() );
   d->sum( s.get() , 1 );
   std::unique_ptr< Solution > h( d->scale( 0.5 ) );
   same_writing( uc.get() , s.get() , h.get() , must ,
		 who + ", half of the sum with itself" );
   }
  catch( std::exception & ex ) {
   check( false , who + ": throws " + ex.what() );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------- STORAGE, INTERMITTENT AND SLACK UNITS ----------------*/
/*--------------------------------------------------------------------------*/
/// the coefficient of v in the row c, NaN if v is not in it

static double row_coef( const FRowConstraint & c , const Variable * v )
{
 auto lf = dynamic_cast< const LinearFunction * >( c.get_function() );
 if( ! lf )
  return( std::numeric_limits< double >::quiet_NaN() );
 const auto i = lf->is_active( v );
 if( i >= lf->get_num_active_var() )
  return( std::numeric_limits< double >::quiet_NaN() );
 return( lf->get_coefficient( i ) );
 }

/*--------------------------------------------------------------------------*/
/// the coefficient of v in the (linear) Objective of the unit b, NaN if v is
/// not in it

static double obj_coef( Block * b , const Variable * v )
{
 auto lf = dynamic_cast< const LinearFunction * >(
	    static_cast< FRealObjective * >( b->get_objective() )
	                                                    ->get_function() );
 if( ! lf )
  return( std::numeric_limits< double >::quiet_NaN() );
 const auto i = lf->is_active( v );
 if( i >= lf->get_num_active_var() )
  return( std::numeric_limits< double >::quiet_NaN() );
 return( lf->get_coefficient( i ) );
 }

/*--------------------------------------------------------------------------*/
/// a BatteryUnitBlock of horizon T with the given data, read from a group;
/// nullptr (and the message in why) if reading it throws

static BatteryUnitBlock * new_BU( Index T ,
				  const std::vector< std::pair< std::string ,
				   std::vector< double > > > & data ,
				  std::string * why = nullptr )
{
 auto g = new_group( "BU" , true );
 g.putAtt( "type" , "BatteryUnitBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 for( const auto & d : data )
  if( d.second.size() == 1 )
   put( g , d.first , d.second[ 0 ] );
  else
   put( g , d.first , TH , d.second );
 try {
  return( dynamic_cast< BatteryUnitBlock * >( Block::new_Block( g ) ) );
  }
 catch( std::exception & e ) {
  if( why )
   *why = e.what();
  return( nullptr );
  }
 }

/*--------------------------------------------------------------------------*/
/// the sides of every RowConstraint in the static groups of b, each followed
/// by its coefficients if it is an FRowConstraint with a LinearFunction

static std::vector< double > static_rows( Block * b )
{
 std::vector< double > v;
 for( const auto & group : b->get_static_constraint_groups() )
  group->for_each( [ & ]( Constraint & c ) {
   auto r = dynamic_cast< RowConstraint * >( & c );
   if( ! r )
    return;
   v.push_back( r->get_lhs() );
   v.push_back( r->get_rhs() );
   if( auto f = dynamic_cast< FRowConstraint * >( r ) )
    if( auto lf = dynamic_cast< const LinearFunction * >( f->get_function() ) )
     for( Index k = 0 ; k < lf->get_num_active_var() ; ++k )
      v.push_back( lf->get_coefficient( k ) );
   } );
 return( v );
 }

/*--------------------------------------------------------------------------*/
/* "BatteryUnitBlock::resize" with a pair of sizes leaves the rows, the
 * kappas and whether the converter follows kappa as set_converter_kappa()
 * and set_kappa() leave them: with the converter following and the sizes
 * equal, which is set_kappa() alone, following and different, and with a
 * size of its own. */

static void test_battery_resize_as_setters( void )
{
 const std::vector< std::pair< std::string , std::vector< double > > > data =
  { { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 } } , { "MinPower" , { -10 , -10 } } ,
    { "InitialStorage" , { 5 } } , { "ConverterMaxPower" , { 3 , 3 } } };
 const auto resize = Block::get_method_fs< double , double >(
						  "BatteryUnitBlock::resize" );
 std::unique_ptr< BatteryUnitBlock > a( new_BU( 2 , data ) );
 std::unique_ptr< BatteryUnitBlock > b( new_BU( 2 , data ) );
 if( ( ! resize ) || ( ! a ) || ( ! b ) ) {
  check( false , "battery, resize as the setters: no BatteryUnitBlock::resize "
	 "with a pair of scalars, or the battery is not read" );
  return;
  }
 generate_all( a.get() );
 generate_all( b.get() );
 auto previous = static_rows( a.get() );

 for( const auto & [ k , kc ] : std::vector< std::pair< double , double > >{
				{ 2 , 2 } , { 2 , 0.5 } , { 1 , 3 } } ) {
  std::invoke( *resize , a.get() , k , kc , eNoBlck , eNoBlck );
  if( ! ( b->converter_follows_kappa() && ( kc == k ) ) )
   b->set_converter_kappa( kc );
  b->set_kappa( k );

  const std::string who = "battery, resize( " + str( k ) + " , " + str( kc ) +
                          " )";
  check( ( a->get_kappa() == b->get_kappa() ) &&
	 ( a->get_converter_kappa() == b->get_converter_kappa() ) &&
	 ( a->converter_follows_kappa() == b->converter_follows_kappa() ) ,
	 who + ": the kappas are not those of the setters" );
  const auto rows = static_rows( a.get() );
  check( rows != previous , who + ": the rows do not change" );
  check( rows == static_rows( b.get() ) ,
	 who + ": the rows are not those of the setters" );
  previous = rows;
  }
 }

/*--------------------------------------------------------------------------*/
/* The names that size a unit take the one scalar a unit has, or the pair of
 * sizes of a BatteryUnitBlock, with no slice: they are in the families for
 * one scalar and for a pair, and in none with a Range or a Subset; so are
 * the getters reading the derivatives back. Called by name, they do what the
 * methods of the class do: an IntermittentUnitBlock resized to 2 has kappa
 * 2, a ThermalUnitBlock replicated to 3 has 3 copies. */

static netCDF::NcGroup write_UC_two_nodes( Index T ,
                                           const std::vector< double > &
                                           demand , bool slack_inertia );

static void test_unit_sizing_names( void )
{
 for( const std::string name : { "ThermalUnitBlock::replicate" ,
				  "NuclearUnitBlock::replicate" ,
				  "IntermittentUnitBlock::replicate" ,
				  "BatteryUnitBlock::replicate" ,
				  "ConversionUnitBlock::replicate" ,
				  "IntermittentUnitBlock::resize" ,
				  "BatteryUnitBlock::resize" } ) {
  check( Block::get_method_fs< double >( name ) != nullptr ,
	 name + ": not registered with one scalar" );
  check( ( ! Block::get_method_fs< Block::MF_dbl_sp , Block::Range >(
								  name ) ) &&
	 ( ! Block::get_method_fs< Block::MF_dbl_sp , Block::Subset && ,
				   bool >( name ) ) ,
	 name + ": still registered with a slice" );
  }
 check( Block::get_method_fs< double , double >(
					      "BatteryUnitBlock::resize" ) &&
	( ! Block::get_method_fs< Block::MF_dbl_sp , Block::MF_dbl_sp ,
			       Block::Range >( "BatteryUnitBlock::resize" ) ) ,
	"BatteryUnitBlock::resize: not registered with a pair of scalars, or "
	"still with two spans" );

 for( const std::string name :
	{ "IntermittentUnitBlock::get_resize_linearization" ,
	  "BatteryUnitBlock::get_resize_linearization" } ) {
  check( Block::get_query_fs< double & >( name ) != nullptr ,
	 name + ": not registered with one scalar" );
  check( ! Block::get_query_fs< Block::MF_dbl_msp , Block::Range >( name ) ,
	 name + ": still registered with a slice" );
  }
 check( Block::get_query_fs< double & , double & >(
			      "BatteryUnitBlock::get_resize_linearization" ) ,
	"BatteryUnitBlock::get_resize_linearization: not registered with a "
	"pair of scalars" );

 auto g = write_UC_two_nodes( 1 , { 10 , 60 } , false );
 std::unique_ptr< UCBlock > uc(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 const auto resize = Block::get_method_fs< double >(
					     "IntermittentUnitBlock::resize" );
 if( uc && resize ) {
  auto unit = uc->get_unit_block( 0 );
  std::invoke( *resize , unit , 2.0 , eNoBlck , eNoBlck );
  check( unit->get_kappa() == 2 , "IntermittentUnitBlock::resize: kappa " +
	 str( unit->get_kappa() ) + " after resizing to 2 by name" );
  }

 TUData d;
 std::unique_ptr< ThermalUnitBlock > tub( new_TU( d ) );
 const auto replicate = Block::get_method_fs< double >(
					       "ThermalUnitBlock::replicate" );
 if( tub && replicate ) {
  std::invoke( *replicate , tub.get() , 3.0 , eNoBlck , eNoBlck );
  check( tub->get_scale() == 3 , "ThermalUnitBlock::replicate: scale " +
	 str( tub->get_scale() ) + " after replicating to 3 by name" );
  }
 }

/*--------------------------------------------------------------------------*/
/* The storage balance with a single efficiency given: the absent one is 1,
 * so that with only "ExtractingBatteryRho" the intake fills the battery
 * with coefficient 1, as with "StoringBatteryRho" = 1 written out, and with
 * only "StoringBatteryRho" the outtake empties it with coefficient 1; at
 * instant 0 (InitialStorage on the right-hand side) as at the others. With
 * the two efficiencies equal the pair is folded and the common value
 * multiplies the active power. */

static void test_battery_storage_balance( void )
{
 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 } } , { "MinPower" , { -10 , -10 } } ,
    { "InitialStorage" , { 5 } } };

 struct Case {
  std::string what;
  std::vector< double > sbr , ebr;
  double in , out;  // expected coefficients of intake and outtake
  };
 const std::vector< Case > cases = {
  { "only ExtractingBatteryRho" , { } , { 1.25 , 1.25 } , -1 , 1.25 } ,
  { "both, StoringBatteryRho = 1" , { 1 , 1 } , { 1.25 , 1.25 } , -1 , 1.25 } ,
  { "only StoringBatteryRho" , { 0.8 , 0.8 } , { } , -0.8 , 1 } };

 for( const auto & c : cases ) {
  auto data = base;
  if( ! c.sbr.empty() )
   data.push_back( { "StoringBatteryRho" , c.sbr } );
  if( ! c.ebr.empty() )
   data.push_back( { "ExtractingBatteryRho" , c.ebr } );
  auto bu = new_BU( 2 , data );
  if( ! bu ) {
   check( false , "battery balance, " + c.what + ": not read" );
   continue;
   }
  generate_all( bu );
  const auto & bal = bu->get_storage_balance_constraints();
  auto & il = bu->get_intake_level();
  auto & ol = bu->get_outtake_level();
  auto & sl = bu->get_storage_level();
  check( ( bal.size() == 2 ) && ( il.size() == 2 ) && ( ol.size() == 2 ) ,
	 "battery balance, " + c.what + ": intake and outtake not split" );
  if( ( bal.size() == 2 ) && ( il.size() == 2 ) && ( ol.size() == 2 ) )
   for( Index t = 0 ; t < 2 ; ++t ) {
    check( close( row_coef( bal[ t ] , & il[ t ] ) , c.in ) &&
	   close( row_coef( bal[ t ] , & ol[ t ] ) , c.out ) ,
	   "battery balance, " + c.what + ", t = " + std::to_string( t ) +
	   ": intake " + str( row_coef( bal[ t ] , & il[ t ] ) ) +
	   " and outtake " + str( row_coef( bal[ t ] , & ol[ t ] ) ) +
	   " instead of " + str( c.in ) + " and " + str( c.out ) );
    check( close( row_coef( bal[ t ] , & sl[ t ] ) , 1 ) ,
	   "battery balance, " + c.what + ": level coefficient" );
    }
  if( ! bal.empty() )
   check( ( bal[ 0 ].get_lhs() == 5 ) && ( bal[ 0 ].get_rhs() == 5 ) ,
	  "battery balance, " + c.what + ": instant 0 has InitialStorage " +
	  str( bal[ 0 ].get_rhs() ) + " on the right-hand side" );
  delete bu;
  }

 // the two efficiencies equal: folded onto the active power
 auto data = base;
 data.push_back( { "StoringBatteryRho" , { 2 , 2 } } );
 data.push_back( { "ExtractingBatteryRho" , { 2 , 2 } } );
 if( auto bu = new_BU( 2 , data ) ) {
  generate_all( bu );
  const auto & bal = bu->get_storage_balance_constraints();
  check( bu->get_intake_level().empty() ,
	 "battery balance, equal efficiencies: the pair is split" );
  auto p = bu->get_active_power( 0 );
  if( p && ( bal.size() == 2 ) )
   check( close( row_coef( bal[ 1 ] , & p[ 1 ] ) , 2 ) ,
	  "battery balance, equal efficiencies: active power coefficient " +
	  str( row_coef( bal[ 1 ] , & p[ 1 ] ) ) + " instead of 2" );
  delete bu;
  }
 else
  check( false , "battery balance, equal efficiencies: not read" );
 }

/*--------------------------------------------------------------------------*/
/* The sign of InitialStorage selects the cyclic balance at instant 0: once
 * the Constraints are generated a change of sign throws, a change that
 * keeps the sign only moves the right-hand side (a change between two
 * negative values changes nothing), and before generation any value is
 * accepted and decides the form of the row. */

static void test_battery_initial_storage_sign( void )
{
 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MinStorage" , { 0 , 0 , 0 } } , { "MaxStorage" , { 20 , 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 , 10 } } };

 auto with_init = [ & ]( double v0 ) {
  auto data = base;
  data.push_back( { "InitialStorage" , { v0 } } );
  return( new_BU( 3 , data ) );
  };

 auto throws = [ & ]( BatteryUnitBlock * bu , double v ) {
  std::vector< double > val = { v };
  try {
   bu->set_initial_storage( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
   }
  catch( std::logic_error & ) {
   return( true );
   }
  return( false );
  };

 if( auto bu = with_init( 5 ) ) {
  generate_all( bu );
  check( throws( bu , -1 ) ,
	 "battery: InitialStorage from 5 to -1 after generation accepted" );
  check( ! throws( bu , 3 ) , "battery: InitialStorage from 5 to 3 throws" );
  const auto & bal = bu->get_storage_balance_constraints();
  check( ( bu->get_initial_storage() == 3 ) && ( bal[ 0 ].get_rhs() == 3 ) ,
	 "battery: InitialStorage 3 gives the right-hand side " +
	 str( bal[ 0 ].get_rhs() ) );
  // the Subset version too
  std::vector< double > val = { -2 };
  bool thrown = false;
  try {
   bu->set_initial_storage( Block::MF_dbl_sp( val ) , Subset( { 0 } ) );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown , "battery: set_initial_storage( Subset ) accepts a change "
	 "of sign after generation" );
  delete bu;
  }
 else
  check( false , "battery, InitialStorage 5: not read" );

 if( auto bu = with_init( -1 ) ) {
  generate_all( bu );
  auto & sl = bu->get_storage_level();
  const auto & bal = bu->get_storage_balance_constraints();
  check( ! std::isnan( row_coef( bal[ 0 ] , & sl[ 2 ] ) ) ,
	 "battery, cyclic: the row of instant 0 lacks the last level" );
  check( throws( bu , 4 ) ,
	 "battery: InitialStorage from -1 to 4 after generation accepted" );
  check( ! throws( bu , -2 ) ,
	 "battery: InitialStorage from -1 to -2 throws" );
  check( bal[ 0 ].get_rhs() == 0 ,
	 "battery, cyclic: right-hand side " + str( bal[ 0 ].get_rhs() ) );
  delete bu;
  }
 else
  check( false , "battery, InitialStorage -1: not read" );

 if( auto bu = with_init( 5 ) ) {  // before generation: anything goes
  check( ! throws( bu , -1 ) ,
	 "battery: a change of sign before generation throws" );
  generate_all( bu );
  auto & sl = bu->get_storage_level();
  check( ! std::isnan( row_coef( bu->get_storage_balance_constraints()[ 0 ] ,
				 & sl[ 2 ] ) ) ,
	 "battery: made cyclic before generation, the row of instant 0 "
	 "lacks the last level" );
  delete bu;
  }
 }

/*--------------------------------------------------------------------------*/
/* The Cost of a battery set by an unsorted Subset: each value goes to the
 * index it is given with, in the data and in the Objective, where the price
 * on the net injection is - Cost times the active power. */

static void test_battery_set_cost_unsorted( void )
{
 auto bu = new_BU( 4 , { { "MinStorage" , { 0 , 0 , 0 , 0 } } ,
			 { "MaxStorage" , { 9 , 9 , 9 , 9 } } ,
			 { "MaxPower" , { 5 , 5 , 5 , 5 } } ,
			 { "Cost" , { 1 , 2 , 3 , 4 } } } );
 if( ! bu ) {
  check( false , "battery set_cost: not read" );
  return;
  }
 generate_all( bu );
 std::vector< double > val = { 7 , 9 };
 bu->set_cost( Block::MF_dbl_sp( val ) , Subset( { 3 , 1 } ) , false );
 check( bu->get_cost() == std::vector< double >( { 1 , 9 , 3 , 7 } ) ,
	"battery set_cost( { 3 , 1 } , { 7 , 9 } ) gives Cost " +
        str( bu->get_cost()[ 1 ] ) + " at 1 and " +
        str( bu->get_cost()[ 3 ] ) +
	" at 3" );
 auto p = bu->get_active_power( 0 );
 check( close( obj_coef( bu , & p[ 3 ] ) , -7 ) &&
	close( obj_coef( bu , & p[ 1 ] ) , -9 ) ,
	"battery set_cost: Objective coefficients " +
	str( obj_coef( bu , & p[ 1 ] ) ) + " and " +
	str( obj_coef( bu , & p[ 3 ] ) ) + " instead of -9 and -7" );
 delete bu;
 }

/*--------------------------------------------------------------------------*/
/* A battery with a positive MinPower is refused when intake and outtake are
 * split (the intake would have a negative upper bound), accepted when they
 * are folded; a store with an unbounded MinStorage is accepted. */

static void test_battery_data_checks( void )
{
 std::string why;
 auto bu = new_BU( 2 , { { "MinStorage" , { 0 , 0 } } ,
			 { "MaxStorage" , { 9 , 9 } } ,
                         { "MaxPower" , { 5 , 5 } } ,
                         { "MinPower" , { 0 , 1 } } ,
			 { "StoringBatteryRho" , { 0.8 , 0.8 } } } , & why );
 check( ! bu , "battery: split with MinPower 1 accepted" );
 delete bu;

 bu = new_BU( 2 , { { "MinStorage" , { 0 , 0 } } ,
		    { "MaxStorage" , { 9 , 9 } } ,
		    { "MaxPower" , { 5 , 5 } } , { "MinPower" , { 0 , 1 } } } ,
	      & why );
 check( bu != nullptr , "battery: folded with MinPower 1 refused: " + why );
 delete bu;

 bu = new_BU( 2 , { { "MinStorage" , { -INF , -INF } } ,
		    { "MaxStorage" , { 9 , 9 } } ,
		    { "MaxPower" , { 5 , 5 } } ,
		    { "StoringBatteryRho" , { 0.8 , 0.8 } } } , & why );
 check( bu != nullptr , "battery: MinStorage -inf refused: " + why );
 if( bu ) {
  generate_all( bu );
  delete bu;
  }
 }

/*--------------------------------------------------------------------------*/
/* The converter fence of a battery with no design Variable: there only if
 * "ConverterMaxPower" is in the data (or the converter is designed), one
 * row on intake plus outtake or two on the active power, kappa times the
 * converter power on the right-hand side, and no row at the instants where
 * the latter is 0 or + inf, where it would be free; set_kappa() moves it;
 * the default is not written back. */

static void test_battery_converter( void )
{
 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 } } };

 // no datum, no row
 if( auto bu = new_BU( 2 , base ) ) {
  generate_all( bu );
  check( bu->get_converter_bounds().num_elements() == 0 ,
	 "battery: converter rows with no ConverterMaxPower" );
  auto g = new_group( "BUs" );
  bu->serialize( g );
  check( g.getVar( "ConverterMaxPower" ).isNull() ,
	 "battery: the default ConverterMaxPower is written" );
  delete bu;
  }

 // split, the second converter power 0 or + inf: a row at the first
 // instant only
 auto data = base;
 for( double off : { 0.0 , INF } ) {
  data = base;
  data.push_back( { "StoringBatteryRho" , { 0.8 , 0.8 } } );
  data.push_back( { "ConverterMaxPower" , { 2 , off } } );
  auto bu = new_BU( 2 , data );
  if( ! bu )
   continue;
  generate_all( bu );
  const auto & cb = bu->get_converter_bounds();
  auto & il = bu->get_intake_level();
  auto & ol = bu->get_outtake_level();
  check( ( cb.shape()[ 0 ] == 1 ) && ( cb.shape()[ 1 ] == 1 ) ,
	 "battery, split, converter power " + str( off ) + " at the second "
	 "instant: not one converter row at the first instant only" );
  if( cb.num_elements() == 1 )
   check( close( cb[ 0 ][ 0 ].get_rhs() , 2 ) &&
	  close( row_coef( cb[ 0 ][ 0 ] , & il[ 0 ] ) , 1 ) &&
	  close( row_coef( cb[ 0 ][ 0 ] , & ol[ 0 ] ) , 1 ) ,
	  "battery, split: converter row il + ol <= " +
	  str( cb[ 0 ][ 0 ].get_rhs() ) + " instead of 2" );
  auto g = new_group( "BUs" );
  bu->serialize( g );
  check( ! g.getVar( "ConverterMaxPower" ).isNull() ,
	 "battery: the ConverterMaxPower given is not written" );
  delete bu;
  }

 // folded, kappa 2, then set_kappa( 0.5 )
 data = base;
 data.push_back( { "ConverterMaxPower" , { 3 , 3 } } );
 data.push_back( { "Kappa" , { 2 } } );
 if( auto bu = new_BU( 2 , data ) ) {
  generate_all( bu );
  const auto & cb = bu->get_converter_bounds();
  auto p = bu->get_active_power( 0 );
  check( ( cb.shape()[ 0 ] == 2 ) && ( cb.shape()[ 1 ] == 2 ) ,
	 "battery, folded: not two converter rows per instant" );
  if( cb.num_elements() == 4 ) {
   check( close( cb[ 0 ][ 1 ].get_rhs() , 6 ) &&
	  close( cb[ 1 ][ 1 ].get_rhs() , 6 ) &&
	  close( row_coef( cb[ 0 ][ 1 ] , & p[ 1 ] ) , 1 ) &&
	  close( row_coef( cb[ 1 ][ 1 ] , & p[ 1 ] ) , -1 ) ,
	  "battery, folded: converter rows are not | p | <= 6" );
   bu->set_kappa( 0.5 );
   check( close( cb[ 0 ][ 0 ].get_rhs() , 1.5 ) &&
	  close( cb[ 1 ][ 1 ].get_rhs() , 1.5 ) ,
	  "battery, folded: set_kappa( 0.5 ) leaves the converter at " +
	  str( cb[ 0 ][ 0 ].get_rhs() ) );
   }
  delete bu;
  }

 // a designed converter on a battery with no design: the power is a
 // coefficient of the converter design Variable
 data = base;
 data.push_back( { "StoringBatteryRho" , { 0.8 , 0.8 } } );
 data.push_back( { "ConverterInvestmentCost" , { 1 } } );
 data.push_back( { "ConverterMaxCapacityDesign" , { 2 } } );
 if( auto bu = new_BU( 2 , data ) ) {
  generate_all( bu );
  const auto & cb = bu->get_converter_bounds();
  check( cb.num_elements() == 2 ,
	 "battery: a designed converter with no battery design has no row" );
  if( cb.num_elements() == 2 )
   check( close( row_coef( cb[ 0 ][ 0 ] , & bu->get_conv_design() ) , -10 ) &&
	  ( cb[ 0 ][ 0 ].get_rhs() == 0 ) ,
	  "battery: the designed converter row has coefficient " +
	  str( row_coef( cb[ 0 ][ 0 ] , & bu->get_conv_design() ) ) +
	  " instead of - kappa MaxPower = -10" );
  delete bu;
  }
 }

/*--------------------------------------------------------------------------*/
/* get_kappa_linearization() of a unit with a design Variable throws, also
 * when only the converter of a battery is designed; with none it does not
 * (the duals being all 0 it returns 0). */

static void test_kappa_linearization_design( void )
{
 auto throws = []( UnitBlock * ub ) {
  try {
   ub->get_kappa_linearization();
   }
  catch( std::logic_error & ) {
   return( true );
   }
  return( false );
  };

 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 } } };

 for( const std::string & cost : { "" , "BatteryInvestmentCost" ,
				   "ConverterInvestmentCost" } ) {
  auto data = base;
  if( ! cost.empty() )
   data.push_back( { cost , { 1 } } );
  auto bu = new_BU( 2 , data );
  if( ! bu ) {
   check( false , "kappa linearization, battery " + cost + ": not read" );
   continue;
   }
  generate_all( bu );
  check( throws( bu ) == ( ! cost.empty() ) ,
	 "kappa linearization, battery " + ( cost.empty() ? "with no design"
	 : "with " + cost ) + ": throws " + ( cost.empty() ? "" : "not " ) );
  delete bu;
  }

 for( bool design : { false , true } ) {
  auto g = new_group( "IU" , true );
  g.putAtt( "type" , "IntermittentUnitBlock" );
  auto T = g.addDim( "TimeHorizon" , 2 );
  put( g , "MaxPower" , T , { 7 , 3 } );
  if( design )
   put( g , "InvestmentCost" , 1 );
  auto ib = dynamic_cast< IntermittentUnitBlock * >( Block::new_Block( g ) );
  if( ! ib ) {
   check( false , "kappa linearization, intermittent: not read" );
   continue;
   }
  generate_all( ib );
  check( throws( ib ) == design ,
	 std::string( "kappa linearization, intermittent " ) +
         ( design ? "with design: does not throw" :
                    "with no design: throws" ) );
  delete ib;
  }
 }

/*--------------------------------------------------------------------------*/
/* The reserve rows (1)-(2) of an intermittent unit with a design Variable:
 * they exist, with gamma kappa MaxPower and kappa MinPower as coefficients
 * of the design Variable (0 where MinPower is), and follow set_kappa() and
 * set_maximum_power(); with Gamma = 0 there is no reserve and no row; with
 * no design the rows keep the data on the right-hand side. */

static void test_intermittent_design_reserve( void )
{
 auto make = []( double gamma , bool design ) {
  auto g = new_group( "IU" , true );
  g.putAtt( "type" , "IntermittentUnitBlock" );
  auto T = g.addDim( "TimeHorizon" , 2 );
  put( g , "MaxPower" , T , { 10 , 10 } );
  put( g , "MinPower" , T , { 1 , 0 } );
  put( g , "Gamma" , gamma );
  if( design ) {
   put( g , "InvestmentCost" , 1 );
   put( g , "MaxCapacityDesign" , 2 );
   }
  auto ib = dynamic_cast< IntermittentUnitBlock * >( Block::new_Block( g ) );
  if( ib ) {
   ib->set_reserve_vars( 3 );
   generate_all( ib );
   }
  return( ib );
  };

 if( auto ib = make( 0.5 , true ) ) {
  const auto & mn = ib->get_min_power_constraints();
  const auto & mx = ib->get_max_power_constraints();
  const auto & x = ib->get_const_design();
  check( ( mn.size() == 2 ) && ( mx.size() == 2 ) ,
	 "intermittent, design: no reserve rows" );
  if( ( mn.size() == 2 ) && ( mx.size() == 2 ) ) {
   auto p = ib->get_active_power( 0 );
   auto pr = ib->get_primary_spinning_reserve( 0 );
   check( close( row_coef( mx[ 0 ] , & x ) , -5 ) &&
	  ( mx[ 0 ].get_rhs() == 0 ) &&
	  close( row_coef( mx[ 0 ] , & p[ 0 ] ) , 0.5 ) &&
	  close( row_coef( mx[ 0 ] , & pr[ 0 ] ) , 1 ) ,
	  "intermittent, design: row (1) design coefficient " +
	  str( row_coef( mx[ 0 ] , & x ) ) + " instead of -5" );
   check( close( row_coef( mn[ 0 ] , & x ) , -1 ) &&
	  close( row_coef( mn[ 1 ] , & x ) , 0 ) &&
	  ( mn[ 0 ].get_lhs() == 0 ) &&
	  close( row_coef( mn[ 0 ] , & pr[ 0 ] ) , -1 ) ,
	  "intermittent, design: row (2) design coefficients " +
	  str( row_coef( mn[ 0 ] , & x ) ) + " and " +
	  str( row_coef( mn[ 1 ] , & x ) ) + " instead of -1 and 0" );
   ib->set_kappa( 2 );
   check( close( row_coef( mx[ 1 ] , & x ) , -10 ) &&
	  close( row_coef( mn[ 0 ] , & x ) , -2 ) ,
	  "intermittent, design: set_kappa( 2 ) gives " +
	  str( row_coef( mx[ 1 ] , & x ) ) + " in (1)" );
   std::vector< double > val = { 4 };
   ib->set_maximum_power( Block::MF_dbl_sp( val ) , Subset( { 1 } ) );
   check( close( row_coef( mx[ 1 ] , & x ) , -4 ) ,
	  "intermittent, design: set_maximum_power gives " +
	  str( row_coef( mx[ 1 ] , & x ) ) + " in (1) instead of -4" );
   }
  delete ib;
  }

 if( auto ib = make( 0 , true ) ) {
  check( ib->get_min_power_constraints().empty() &&
	 ib->get_max_power_constraints().empty() &&
	 ( ib->get_primary_spinning_reserve( 0 ) == nullptr ) ,
	 "intermittent, design, Gamma 0: reserve rows or variables" );
  delete ib;
  }

 if( auto ib = make( 0.5 , false ) ) {
  const auto & mx = ib->get_max_power_constraints();
  const auto & mn = ib->get_min_power_constraints();
  check( ( mx.size() == 2 ) && close( mx[ 0 ].get_rhs() , 5 ) &&
	 ( mn.size() == 2 ) && close( mn[ 0 ].get_lhs() , 1 ) ,
	 "intermittent, no design: reserve rows not on the data" );
  delete ib;
  }
 }

/*--------------------------------------------------------------------------*/
// the :MILPSolver of the build and the value it finds (defined below)

static std::string milp_solver( bool quadratic = false );
static double milp_value( Block * b , const std::string & sname );
static double relaxation_value( ThermalUnitBlock * tub ,
                                const char * bscf = "LPRelaxBSCfg.txt" );

/*--------------------------------------------------------------------------*/
/* A design variable whose two bounds are 1 is fixed to 1, i.e., the asset
 * is built and its investment cost paid, for a battery (battery and
 * converter design) and for an intermittent unit; with the bounds 0 and 1
 * it is not built. The Block alone, with no other cost, is solved by a
 * :MILPSolver. */

static void test_design_fixed_to_one( void )
{
 const auto sname = milp_solver();
 if( sname.empty() ) {
  std::cout << "design fixed to 1: no :MILPSolver, skipped" << std::endl;
  return;
  }

 for( const std::string & what : { "Battery" , "Converter" } )
  for( double lb : { 1.0 , 0.0 } ) {
   auto bu = new_BU( 2 , { { "MinStorage" , { 0 , 0 } } ,
			   { "MaxStorage" , { 20 , 20 } } ,
			   { "MaxPower" , { 10 , 10 } } ,
			   { what + "InvestmentCost" , { 7 } } ,
			   { what + "MinCapacityDesign" , { lb } } ,
			   { what + "MaxCapacityDesign" , { 1 } } } );
   if( ! bu ) {
    check( false , "design fixed to 1, " + what + ": not read" );
    continue;
    }
   generate_all( bu );
   const double v = milp_value( bu , sname );
   check( close( v , 7 * lb ) , "design fixed to 1, " + what +
	  ", bounds [ " + str( lb ) + " , 1 ]: value " + str( v ) +
	  " instead of " + str( 7 * lb ) );
   delete bu;
   }

 for( double lb : { 1.0 , 0.0 } )
  for( double ub : { 1.0 , -1.0 } ) {  // continuous and binary
   auto g = new_group( "IU" , true );
   g.putAtt( "type" , "IntermittentUnitBlock" );
   auto T = g.addDim( "TimeHorizon" , 2 );
   put( g , "MaxPower" , T , { 7 , 3 } );
   put( g , "InvestmentCost" , 5 );
   put( g , "MinCapacityDesign" , lb );
   put( g , "MaxCapacityDesign" , ub );
   auto ib = dynamic_cast< IntermittentUnitBlock * >( Block::new_Block( g ) );
   if( ! ib ) {
    check( false , "design fixed to 1, intermittent: not read" );
    continue;
    }
   generate_all( ib );
   const double v = milp_value( ib , sname );
   check( close( v , 5 * lb ) , "design fixed to 1, intermittent, bounds [ "
	  + str( lb ) + " , " + str( ub ) + " ]: value " + str( v ) +
	  " instead of " + str( 5 * lb ) );
   delete ib;
   }
 }

/*--------------------------------------------------------------------------*/
/* The storage and the converter of a battery as two assets, each with its
 * kappa. On a single bus over 4 instants with demand 0, 0, 150, 150, a
 * source of 100 at price 10 and one of 1000 at price 50, a battery moves
 * energy bought at 10 to the last two instants: q per instant saves 80 q,
 * and it needs a storage of 2 q and a converter of q. With the storage
 * priced 10 per unit of energy and the converter 25 per unit of power, the
 * continuous relaxation of the battery with the two design variables, i.e.,
 * of the whole problem, builds a storage of 100 and a converter of 50 for
 * 7000 - 4000 + 1000 + 1250 = 5250, and so do the two kappas at ( 100 , 50
 * ), while a single kappa, which resizes both, does best at 100 for 6500.
 * With a storage of 4 per unit, priced 40, the optimum is 25 units of
 * storage and 50 of converter, again 5250, and the single kappa does best at
 * 50 for 6250. The linearizations of the operational cost are checked at
 * ( 60 , 20 ), where the converter binds ( 0 , -80 ), and at ( 30 , 40 ),
 * where the storage does ( -40 , 0 ); at ( 0 , 0 ), where every fence of
 * the battery meets the other, they are checked to be a subgradient, as the
 * one of the single kappa is along the diagonal. A battery with no
 * "ConverterKappa" resizes its converter with set_kappa(), the datum is
 * written by serialize() only if given, and the kappa of the converter is
 * refused once the Constraint of a battery with no converter rows exist,
 * while before it gives them. */

static void test_battery_two_kappas( void )
{
 const auto sname = milp_solver();
 if( sname.empty() ) {
  std::cout << "battery, two kappas: no :MILPSolver, skipped" << std::endl;
  return;
  }

 const double NaN = std::numeric_limits< double >::quiet_NaN();

 // the UCBlock, with a battery of storage vmax per unit: with the design
 // variables (price cs per unit of storage, 25 per unit of converter) if
 // design, otherwise with the kappas ks and kc (kc not written if NaN)
 auto make = [ & ]( double vmax , double cs , bool design , double ks ,
		    double kc ) -> UCBlock * {
  auto g = new_group( "UC2K" , true );
  g.putAtt( "type" , "UCBlock" );
  auto th = g.addDim( "TimeHorizon" , 4 );
  g.addDim( "NumberUnits" , 3 );
  auto ng = g.addDim( "NumberElectricalGenerators" , 3 );
  auto nn = g.addDim( "NumberNodes" , 1 );
  put_int( g , "GeneratorNode" , ng , { 0 , 0 , 0 } );
  put( g , "ActivePowerDemand" , { nn , th } , { 0 , 0 , 150 , 150 } );
  for( Index u = 0 ; u < 2 ; ++u ) {
   auto s = g.addGroup( "UnitBlock_" + std::to_string( u ) );
   s.putAtt( "type" , "SlackUnitBlock" );
   put( s , "MaxPower" , u ? 1000 : 100 );
   put( s , "ActivePowerCost" , u ? 50 : 10 );
   }
  auto b = g.addGroup( "UnitBlock_2" );
  b.putAtt( "type" , "BatteryUnitBlock" );
  put( b , "MinStorage" , 0 );
  put( b , "MaxStorage" , vmax );
  put( b , "MaxPower" , 10 );
  put( b , "ConverterMaxPower" , 1 );
  if( design ) {
   put( b , "BatteryInvestmentCost" , cs );
   put( b , "BatteryMaxCapacityDesign" , 1000 );
   put( b , "ConverterInvestmentCost" , 25 );
   put( b , "ConverterMaxCapacityDesign" , 1000 );
   }
  else {
   put( b , "Kappa" , ks );
   if( ! std::isnan( kc ) )
    put( b , "ConverterKappa" , kc );
   }
  return( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  };

 auto battery = []( UCBlock * uc ) {
  return( static_cast< BatteryUnitBlock * >( uc->get_unit_block( 2 ) ) );
  };

 // the operational cost of uc, its dual values written in its Constraint;
 // the Solver stays registered, and receives the changes of kappa
 std::vector< std::pair< UCBlock * , Solver * > > registered;
 auto lp = [ & ]( UCBlock * uc ) {
  if( uc->get_registered_solvers().empty() )
   registered.emplace_back( uc , attach_cfg( uc , sname ) );
  auto slv = static_cast< CDASolver * >(
                                     uc->get_registered_solvers().front() );
  if( ( slv->compute( false ) != Solver::kOK ) ||
      ( ! slv->has_dual_solution() ) )
   return( NaN );
  slv->get_var_solution();
  slv->get_dual_solution();
  return( slv->get_var_value() );
  };

 auto release = [ & ]( UCBlock * uc ) {
  for( auto & [ b , slv ] : registered )
   if( b == uc ) {
    uc->unregister_Solver( slv , true );
    b = nullptr;
    }
  delete uc;
  };

 // the two instances: storage per unit, its price, the optimal kappas, and
 // the best single kappa with its value
 struct Case { double vmax , cs , ks , kc , k1 , v1; };
 for( const Case & c : { Case{ 1 , 10 , 100 , 50 , 100 , 6500 } ,
			 Case{ 4 , 40 , 25 , 50 , 50 , 6250 } } ) {
  const std::string what = "battery, two kappas, storage " + str( c.vmax ) +
                           " per unit";

  // the whole problem, with the design variables
  if( auto uc = make( c.vmax , c.cs , true , 1 , NaN ) ) {
   const double v = milp_value( uc , sname );
   check( close( v , 5250 ) , what + ": the design gives " + str( v ) +
	  " instead of 5250" );
   delete uc;
   }
  else
   check( false , what + ": the design UCBlock is not read" );

  // the two kappas at the optimum
  auto uc = make( c.vmax , c.cs , false , c.ks , c.kc );
  if( ! uc ) {
   check( false , what + ": the UCBlock is not read" );
   continue;
   }
  auto bu = battery( uc );
  check( ( ! bu->converter_follows_kappa() ) &&
	 close( bu->get_converter_kappa() , c.kc ) ,
	 what + ": the converter kappa read is " +
	 str( bu->get_converter_kappa() ) );
  const double v2 = lp( uc ) + c.cs * c.ks + 25 * c.kc;
  check( close( v2 , 5250 ) , what + ": the two kappas at ( " + str( c.ks )
	 + " , " + str( c.kc ) + " ) give " + str( v2 ) + " instead of 5250" );

  // the best single kappa, on a grid that contains it, is worse
  auto uc1 = make( c.vmax , c.cs , false , 0 , NaN );
  if( ! uc1 ) {
   check( false , what + ": the single kappa UCBlock is not read" );
   release( uc );
   continue;
   }
  auto b1 = battery( uc1 );
  double best = INF , kbest = -1;
  for( double k = 0 ; k <= 200 ; k += 5 ) {
   b1->set_kappa( k );
   check( close( b1->get_converter_kappa() , k ) , what +
	  ": the converter does not follow set_kappa( " + str( k ) + " )" );
   const double v = lp( uc1 ) + ( c.cs + 25 ) * k;
   if( v < best - 1e-9 ) {
    best = v;
    kbest = k;
    }
   }
  check( close( best , c.v1 ) && close( kbest , c.k1 ) ,
	 what + ": the single kappa does best at " + str( kbest ) + " with " +
	 str( best ) + " instead of " + str( c.k1 ) + " with " + str( c.v1 ) );

  // the linearization of the single kappa along the diagonal, from 0 too
  for( double k0 : { 0.0 , 40.0 } ) {
   b1->set_kappa( k0 );
   const double v0 = lp( uc1 );
   const double g = b1->get_kappa_linearization();
   for( double k : { 0.0 , 20.0 , 50.0 , 100.0 , 150.0 } ) {
    b1->set_kappa( k );
    const double v = lp( uc1 );
    check( v >= v0 + g * ( k - k0 ) - 1e-6 , what + ": the linearization "
	   + str( g ) + " of the single kappa at " + str( k0 ) +
	   " is above the value " + str( v ) + " at " + str( k ) );
    }
   }
  release( uc1 );
  release( uc );
  }

 // the coefficients of the two kappas where one of them binds, and their
 // validity at ( 0 , 0 )
 auto uc = make( 1 , 10 , false , 60 , 20 );
 if( ! uc ) {
  check( false , "battery, two kappas: the UCBlock is not read" );
  return;
  }
 auto bu = battery( uc );
 auto at = [ & ]( double ks , double kc , double & gs , double & gc ) {
  bu->set_kappa( ks );
  bu->set_converter_kappa( kc );
  const double v = lp( uc );
  gs = bu->get_kappa_linearization();
  gc = bu->get_converter_kappa_linearization();
  return( v );
  };
 double gs , gc;
 at( 60 , 20 , gs , gc );
 check( close( gs , 0 ) && close( gc , -80 ) , "battery, two kappas: at ( "
	"60 , 20 ) the linearization is ( " + str( gs ) + " , " + str( gc ) +
	" ) instead of ( 0 , -80 )" );
 at( 30 , 40 , gs , gc );
 check( close( gs , -40 ) && close( gc , 0 ) , "battery, two kappas: at ( "
	"30 , 40 ) the linearization is ( " + str( gs ) + " , " + str( gc ) +
	" ) instead of ( -40 , 0 )" );

 // the same through the names that a Block holding the UCBlock calls: the
 // pair of sizes of the battery, unit 2, written by "UCBlock::resize_unit"
 // and read back by "UCBlock::get_resize_unit_linearization"
 const auto set2 = Block::get_method_fs< Block::MF_dbl_sp , Block::MF_dbl_sp ,
					 Block::Subset && , bool >(
						      "UCBlock::resize_unit" );
 const auto get2 = Block::get_method< Block::QueryType< Block::MF_dbl_msp ,
		    Block::MF_dbl_msp , Block::c_Subset & , bool > >(
				    "UCBlock::get_resize_unit_linearization" );
 if( set2 && get2 )
  for( const auto & p : std::vector< std::vector< double > >{
	 { 60 , 20 , 0 , -80 } , { 30 , 40 , -40 , 0 } } ) {
   const std::vector< double > ks = { p[ 0 ] } , kc = { p[ 1 ] };
   std::invoke( *set2 , uc , Block::MF_dbl_sp( ks ) , Block::MF_dbl_sp( kc ) ,
		Block::Subset{ 2 } , true , eNoBlck , eNoBlck );
   lp( uc );
   double hs = NaN , hc = NaN;
   std::invoke( *get2 , uc , Block::MF_dbl_msp( & hs , 1 ) ,
		Block::MF_dbl_msp( & hc , 1 ) , Block::Subset{ 2 } , true );
   check( close( hs , p[ 2 ] ) && close( hc , p[ 3 ] ) , "battery, two "
	  "kappas by name: at ( " + str( p[ 0 ] ) + " , " + str( p[ 1 ] ) +
	  " ) the linearization is ( " + str( hs ) + " , " + str( hc ) +
	  " ) instead of ( " + str( p[ 2 ] ) + " , " + str( p[ 3 ] ) + " )" );
   }
 else
  check( false , "battery, two kappas: UCBlock::resize_unit or its getter "
	 "is not registered with a pair of sizes" );
 const double v0 = at( 0 , 0 , gs , gc );
 check( close( v0 , 7000 ) , "battery, two kappas: at ( 0 , 0 ) the value "
	"is " + str( v0 ) + " instead of 7000" );
 for( const auto & [ ks , kc ] : std::vector< std::pair< double , double > >
	{ { 100 , 50 } , { 30 , 40 } , { 60 , 20 } , { 10 , 80 } ,
	  { 0 , 50 } , { 100 , 0 } } ) {
  double hs , hc;
  const double v = at( ks , kc , hs , hc );
  check( v >= v0 + gs * ks + gc * kc - 1e-6 , "battery, two kappas: the "
	 "linearization ( " + str( gs ) + " , " + str( gc ) + " ) at ( 0 , 0 "
	 ") is above the value " + str( v ) + " at ( " + str( ks ) + " , " +
	 str( kc ) + " )" );
  }
 {
  auto g = new_group( "BUs" );
  bu->serialize( g );
  check( ! g.getVar( "ConverterKappa" ).isNull() ,
	 "battery, two kappas: the ConverterKappa given is not written" );
  }
 release( uc );

 // no "ConverterKappa": not written, and the converter follows the kappa
 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 } } };
 auto data = base;
 data.push_back( { "ConverterMaxPower" , { 3 , 3 } } );
 if( auto b = new_BU( 2 , data ) ) {
  generate_all( b );
  b->set_kappa( 2 );
  check( b->converter_follows_kappa() && close( b->get_converter_kappa() , 2 )
	 && close( b->get_converter_bounds()[ 0 ][ 0 ].get_rhs() , 6 ) ,
	 "battery, one kappa: the converter does not follow set_kappa( 2 )" );
  auto g = new_group( "BUs" );
  b->serialize( g );
  check( g.getVar( "ConverterKappa" ).isNull() ,
	 "battery, one kappa: a ConverterKappa is written" );
  // its own kappa from now on, and set_kappa() leaves it
  b->set_converter_kappa( 0.5 );
  b->set_kappa( 3 );
  check( close( b->get_converter_bounds()[ 0 ][ 0 ].get_rhs() , 1.5 ) ,
	 "battery: the converter kappa 0.5 gives the converter rows " +
	 str( b->get_converter_bounds()[ 0 ][ 0 ].get_rhs() ) );
  delete b;
  }

 // no converter rows: refused after the Constraint are generated, while
 // before they are given
 if( auto b = new_BU( 2 , base ) ) {
  generate_all( b );
  bool thrown = false;
  try {
   b->set_converter_kappa( 2 );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown , "battery: a converter kappa is accepted with no rows" );
  delete b;
  }
 if( auto b = new_BU( 2 , base ) ) {
  b->set_converter_kappa( 2 );
  generate_all( b );
  const auto & cb = b->get_converter_bounds();
  check( ( cb.num_elements() == 4 ) && close( cb[ 0 ][ 1 ].get_rhs() , 20 ) ,
	 "battery: a converter kappa 2 given before the Constraint does not "
	 "give the rows | p | <= 20" );
  delete b;
  }
 }

/*--------------------------------------------------------------------------*/
/* A single bus over 4 instants with demand 40 , 40 , 160 , 160, a source of
 * 100 at no cost, a slack of 1000 at price 1000 and a lossless battery with
 * no design Variable, of storage 50 and power bmax (with MinPower - bmax),
 * whose "ConverterMaxPower" is conv and "ConverterKappa" kc, neither written
 * if NaN: with the converter not binding, the battery stores 50 of the
 * surplus of the first two instants, and the slack covers the remaining 70
 * of the last two, for 70000. If pr is not NaN the battery has
 * "MaxPrimaryPower" pr, in a primary zone with demand 1 that only the
 * battery serves. */

static UCBlock * new_UC_battery_slack( double conv , double kc , double bmax ,
                                       double pr =
                                       std::numeric_limits< double >::
                                       quiet_NaN() )
{
 auto g = new_group( "UCBS" , true );
 g.putAtt( "type" , "UCBlock" );
 auto th = g.addDim( "TimeHorizon" , 4 );
 g.addDim( "NumberUnits" , 3 );
 auto ng = g.addDim( "NumberElectricalGenerators" , 3 );
 auto nn = g.addDim( "NumberNodes" , 1 );
 put_int( g , "GeneratorNode" , ng , { 0 , 0 , 0 } );
 put( g , "ActivePowerDemand" , { nn , th } , { 40 , 40 , 160 , 160 } );
 if( ! std::isnan( pr ) ) {
  auto zp = g.addDim( "NumberPrimaryZones" , 1 );
  put( g , "PrimaryDemand" , { zp , th } , { 1 , 1 , 1 , 1 } );
  }

 auto u = g.addGroup( "UnitBlock_0" );
 u.putAtt( "type" , "IntermittentUnitBlock" );
 put( u , "MaxPower" , th , { 100 , 100 , 100 , 100 } );

 u = g.addGroup( "UnitBlock_1" );
 u.putAtt( "type" , "SlackUnitBlock" );
 put( u , "MaxPower" , th , { 1000 , 1000 , 1000 , 1000 } );
 put( u , "ActivePowerCost" , th , { 1000 , 1000 , 1000 , 1000 } );

 u = g.addGroup( "UnitBlock_2" );
 u.putAtt( "type" , "BatteryUnitBlock" );
 put( u , "MinStorage" , th , { 0 , 0 , 0 , 0 } );
 put( u , "MaxStorage" , th , { 50 , 50 , 50 , 50 } );
 put( u , "MaxPower" , th , { bmax , bmax , bmax , bmax } );
 put( u , "MinPower" , th , { -bmax , -bmax , -bmax , -bmax } );
 if( ! std::isnan( conv ) )
  put( u , "ConverterMaxPower" , th , { conv , conv , conv , conv } );
 if( ! std::isnan( kc ) )
  put( u , "ConverterKappa" , kc );
 if( ! std::isnan( pr ) )
  put( u , "MaxPrimaryPower" , th , { pr , pr , pr , pr } );

 return( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 }

/*--------------------------------------------------------------------------*/
/* The linearizations of the battery of new_UC_battery_slack(), with respect
 * to kappa (the converter following it) at 1 and to the kappa of the
 * converter at 0.5, against the finite differences of the optimal value,
 * which is convex in either kappa: each has to lie between the left and
 * the right derivative, for the converter powers 30 (binding at the kappa
 * 0.5 of the converter), 1e3, 1e6 and + inf. An infinite converter power is
 * no limit, as a large one, and the converter has rows only at the instants
 * where its power is positive and finite, i.e., none here. */

static void test_battery_converter_infinite( void )
{
 const auto sname = milp_solver();
 if( sname.empty() ) {
  std::cout << "battery, infinite converter: no :MILPSolver, skipped"
	    << std::endl;
  return;
  }

 const double NaN = std::numeric_limits< double >::quiet_NaN();

 for( double conv : { 30.0 , 1e3 , 1e6 , INF } )
  for( bool follows : { true , false } ) {
   const std::string what = "battery, converter power " + str( conv ) +
                            ( follows ? ", kappa" : ", converter kappa" );
   auto uc = new_UC_battery_slack( conv , follows ? NaN : 0.5 , 50 );
   if( ! uc ) {
    check( false , what + ": the UCBlock is not read" );
    continue;
    }
   auto bu = static_cast< BatteryUnitBlock * >( uc->get_unit_block( 2 ) );

   auto slv = static_cast< CDASolver * >( attach_cfg( uc , sname ) );

   auto value = [ & ]( double k ) {
    if( follows )
     bu->set_kappa( k );
    else
     bu->set_converter_kappa( k );
    if( ( slv->compute( false ) != Solver::kOK ) ||
	( ! slv->has_dual_solution() ) )
     return( NaN );
    slv->get_var_solution();
    slv->get_dual_solution();
    return( slv->get_var_value() );
    };

   const double k0 = follows ? 1 : 0.5;
   const double h = 1e-2;
   const double vr = value( k0 + h );
   const double vl = value( k0 - h );
   const double v0 = value( k0 );
   const double g = follows ? bu->get_kappa_linearization()
                            : bu->get_converter_kappa_linearization();
   const double left = ( v0 - vl ) / h;
   const double right = ( vr - v0 ) / h;
   const double tol = 1e-6 * std::max( 1.0 , std::abs( g ) );
   check( std::isfinite( g ) && ( g >= left - tol ) && ( g <= right + tol ) ,
	  what + ": the linearization " + str( g ) + " is not between the "
	  "left and right derivatives " + str( left ) + " and " + str( right )
	  );

   if( std::isinf( conv ) )
    check( bu->get_converter_bounds().num_elements() == 0 , what +
	   ": an infinite converter power gives converter rows" );

   uc->unregister_Solver( slv , true );
   delete uc;
   }
 }

/*--------------------------------------------------------------------------*/
/* The battery of new_UC_battery_slack() with a primary reserve, of
 * "MaxPrimaryPower" 30 or + inf, in a zone with demand 1: an infinite one
 * is no limit, its row is free whatever kappa is (also 0, where the right-
 * hand side would be 0 times + inf), and get_kappa_linearization() at
 * kappa 1 has to lie between the left and the right derivative of the
 * optimal value, as in test_battery_converter_infinite(). */

static void test_battery_reserve_infinite( void )
{
 const auto sname = milp_solver();
 if( sname.empty() ) {
  std::cout << "battery, infinite reserve: no :MILPSolver, skipped"
	    << std::endl;
  return;
  }

 const double NaN = std::numeric_limits< double >::quiet_NaN();

 for( double pr : { 30.0 , INF } ) {
  const std::string what = "battery, MaxPrimaryPower " + str( pr );
  auto uc = new_UC_battery_slack( NaN , NaN , 50 , pr );
  if( ! uc ) {
   check( false , what + ": the UCBlock is not read" );
   continue;
   }
  auto bu = static_cast< BatteryUnitBlock * >( uc->get_unit_block( 2 ) );

  auto slv = static_cast< CDASolver * >( attach_cfg( uc , sname ) );

  auto value = [ & ]( double k ) {
   bu->set_kappa( k );
   if( ( slv->compute( false ) != Solver::kOK ) ||
       ( ! slv->has_dual_solution() ) )
    return( NaN );
   slv->get_var_solution();
   slv->get_dual_solution();
   return( slv->get_var_value() );
   };

  // kappa 0: the row of the reserve has a right-hand side, not NaN
  bu->set_kappa( 0 );
  const auto & rb = bu->get_primary_reserve_bounds();
  check( ( ! rb.empty() ) && ( ! std::isnan( rb[ 0 ].get_rhs() ) ) ,
	 what + ": at kappa 0 the reserve bound is NaN or missing" );

  const double h = 1e-2;
  const double vr = value( 1 + h );
  const double vl = value( 1 - h );
  const double v0 = value( 1 );
  const double g = bu->get_kappa_linearization();
  const double left = ( v0 - vl ) / h;
  const double right = ( vr - v0 ) / h;
  const double tol = 1e-6 * std::max( 1.0 , std::abs( g ) );
  check( std::isfinite( g ) && ( g >= left - tol ) && ( g <= right + tol ) ,
	 what + ": the linearization " + str( g ) + " is not between the "
	 "left and right derivatives " + str( left ) + " and " + str( right )
	 );

  uc->unregister_Solver( slv , true );
  delete uc;
  }
 }

/*--------------------------------------------------------------------------*/
/* Rows free on both sides and a warm re-solve, with each :MILPSolver of the
 * build: in new_UC_battery_slack() the battery with an infinite converter
 * power, and the one with power + inf (MinPower - inf, as the Store of
 * PyPSA, whose two rows of the active power are free), are solved, the
 * source is scaled to 0.5, which changes its coefficients in the node
 * balance, and the problem is solved again, warm: the value is that of a
 * Solver loaded from scratch, 200000 (the battery stores the surplus 20). */

static void test_battery_free_rows_resolve( void )
{
 const double NaN = std::numeric_limits< double >::quiet_NaN();

 for( const auto & sname : { "CPXMILPSolver" , "GRBMILPSolver" ,
			     "HiGHSMILPSolver" , "SCIPMILPSolver" } ) {
  if( ! Solver::has_Solver( sname ) )
   continue;

  for( const auto & [ conv , bmax ] :
	 std::vector< std::pair< double , double > >{ { INF , 50 } ,
						      { NaN , INF } } ) {
   const std::string what = std::string( "free rows, " ) + sname +
    ( std::isnan( conv ) ? ", infinite power" : ", infinite converter" );
   auto uc = new_UC_battery_slack( conv , NaN , bmax );
   if( ! uc ) {
    check( false , what + ": the UCBlock is not read" );
    continue;
    }

   auto slv = attach_cfg( uc , sname );

   const auto s0 = slv->compute();
   const double v0 = ( s0 == Solver::kOK ) ? slv->get_var_value() : NaN;
   uc->get_unit_block( 0 )->replicate( 0.5 , eModBlck , eModBlck );
   const auto s1 = slv->compute();
   const double v1 = ( s1 == Solver::kOK ) ? slv->get_var_value() : NaN;
   const double fresh = milp_value( uc , sname );

   check( close( v0 , 70000 ) , what + ": the value is " + str( v0 ) +
	  " (status " + str( s0 ) + ") instead of 70000" );
   check( close( v1 , 200000 ) && close( fresh , 200000 ) , what +
	  ": after the scaling the value is " + str( v1 ) + " (status " +
	  str( s1 ) + ") warm and " + str( fresh ) + " from scratch instead "
	  "of 200000" );

   uc->unregister_Solver( slv , true );
   delete uc;
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* A battery of 3 modules (BatteryMinCapacityDesign = BatteryMaxCapacityDesign
 * = 3) with the binary variables (negative prices and a round-trip loss)
 * and the reserves: the binary rows (8) let the 3 modules (with a converter
 * of 30) charge and discharge 3 times the power of one, and the reserve
 * bounds (9) are those of the modules built, x_b kappa MaxPrimaryPower,
 * also after set_kappa(); with up to 1 module the rows are those of one
 * module. Integer designs with a minimum above 1 are accepted. */

static void test_battery_design_modules( void )
{
 auto make = []( double mn , double mx ) {
  auto bu = new_BU( 2 , { { "MinStorage" , { 0 , 0 } } ,
			  { "MaxStorage" , { 100 , 100 } } ,
			  { "MaxPower" , { 10 , 10 } } ,
			  { "MinPower" , { -10 , -10 } } ,
			  { "ConverterMaxPower" , { 30 , 30 } } ,
			  { "MaxPrimaryPower" , { 4 , 4 } } ,
			  { "StoringBatteryRho" , { 0.9 , 0.9 } } ,
			  { "Cost" , { -5 , 5 } } ,
			  { "BatteryInvestmentCost" , { 1 } } ,
			  { "BatteryMinCapacityDesign" , { mn } } ,
			  { "BatteryMaxCapacityDesign" , { mx } } } );
  if( bu ) {
   bu->set_reserve_vars( 1 );
   SimpleConfiguration< int > negative_prices( 1 );
   bu->generate_abstract_variables( & negative_prices );
   bu->generate_abstract_constraints();
   bu->generate_objective();
   }
  return( bu );
  };

 auto bu = make( 3 , 3 );
 if( ! bu ) {
  check( false , "battery modules: not read" );
  return;
  }
 const auto & x = bu->get_const_batt_design();
 const auto & lb0 = bu->get_primary_reserve_bounds();
 const auto & rd = bu->get_primary_reserve_design_rows();
 check( bu->get_max_intake_binary_constraints() != nullptr ,
	"battery modules: no binary rows" );
 check( ( lb0.size() == 2 ) && close( lb0[ 0 ].get_rhs() , 12 ) ,
	"battery modules: reserve bound " +
	( lb0.empty() ? std::string( "absent" ) : str( lb0[ 0 ].get_rhs() ) ) +
	" instead of 3 * 4" );
 check( ( rd.size() == 2 ) && close( row_coef( rd[ 1 ] , & x ) , -4 ) &&
	( rd[ 1 ].get_rhs() == 0 ) ,
	"battery modules: no reserve row of the design, or coefficient " +
        ( rd.empty() ? std::string( "-" ) :
                       str( row_coef( rd[ 1 ] , & x ) ) ) );
 const auto sname = milp_solver();
 if( ! sname.empty() ) {
  // charge 30 at 0 (3 modules of 10, paid 5 each), store 27, discharge
  // them at 1 (paid 5 each), investment 3
  const double v = milp_value( bu , sname );
  check( close( v , 3 - 5 * 30 - 5 * 27 ) , "battery modules: value " +
	 str( v ) + " instead of " + str( 3 - 5 * 30 - 5 * 27 ) + " (the "
	 "binary rows cap the power at one module)" );
  }
 bu->set_kappa( 2 );
 check( ( rd.size() == 2 ) && close( row_coef( rd[ 0 ] , & x ) , -8 ) &&
	close( lb0[ 0 ].get_rhs() , 24 ) ,
	"battery modules, set_kappa( 2 ): reserve rows not updated" );
 if( auto r = bu->get_max_outtake_binary_constraint( 1 ) )
  check( close( r->get_rhs() , 60 ) , "battery modules, set_kappa( 2 ): "
	 "binary row with right-hand side " + str( r->get_rhs() ) +
	 " instead of 2 * 3 * 10" );
 delete bu;

 bu = make( 2 , -3 );  // integer, at least 2 modules: accepted
 check( bu != nullptr , "battery, integer design in { 2 , 3 }: refused" );
 delete bu;

 bu = make( 0 , -1 );  // one module at most: the rows of one module
 if( bu ) {
  const auto & b0 = bu->get_primary_reserve_bounds();
  auto r = bu->get_max_outtake_binary_constraint( 0 );
  check( ( b0.size() == 2 ) && close( b0[ 0 ].get_rhs() , 4 ) && r &&
	 close( r->get_rhs() , 10 ) ,
	 "battery, one module: the rows are not those of one module" );
  delete bu;
  }
 }

/*--------------------------------------------------------------------------*/
/* A slack unit with the reactive power: the absolute value of the latter
 * costs 0.7 times ActivePowerCost, nothing when that is absent; a slack
 * unit in a UCBlock with inertia zones but no MaxInertia has no commitment
 * and its Objective is generated, while with MaxInertia the commitment
 * costs InertiaCost times MaxInertia. A negative MaxPower is a sink. */

static void test_slack_unit( void )
{
 auto make = []( const std::vector< std::pair< std::string ,
		  std::vector< double > > > & data , bool reactive ,
		 unsigned char reserve ) {
  auto g = new_group( "SU" , true );
  g.putAtt( "type" , "SlackUnitBlock" );
  auto T = g.addDim( "TimeHorizon" , 2 );
  for( const auto & d : data )
   put( g , d.first , T , d.second );
  auto sb = dynamic_cast< SlackUnitBlock * >( Block::new_Block( g ) );
  if( sb ) {
   sb->set_reactive_power( reactive );
   sb->set_reserve_vars( reserve );
   }
  return( sb );
  };

 auto all_coef = []( SlackUnitBlock * sb ) {
  auto lf = static_cast< const LinearFunction * >(
	    static_cast< FRealObjective * >( sb->get_objective() )
	                                                   ->get_function() );
  std::vector< double > c;
  for( const auto & vp : lf->get_v_var() )
   c.push_back( vp.second );
  return( c );
  };

 if( auto sb = make( { { "MaxPower" , { 100 , 100 } } } , true , 0 ) ) {
  try {
   generate_all( sb );
   const auto c = all_coef( sb );
   check( std::all_of( c.begin() , c.end() ,
		       []( double v ) { return( v == 0 ); } ) ,
	  "slack, reactive, no ActivePowerCost: a nonzero cost" );
   }
  catch( std::exception & e ) {
   check( false , std::string( "slack, reactive, no ActivePowerCost: " )
	  + e.what() );
   }
  delete sb;
  }

 if( auto sb = make( { { "MaxPower" , { 100 , 100 } } ,
		       { "ActivePowerCost" , { 10 , 20 } } } , true , 0 ) ) {
  generate_all( sb );
  const auto c = all_coef( sb );
  check( ( std::count_if( c.begin() , c.end() , []( double v ) {
	   return( close( v , 7 ) ); } ) == 1 ) &&
	 ( std::count_if( c.begin() , c.end() , []( double v ) {
	   return( close( v , 14 ) ); } ) == 1 ) ,
	 "slack, reactive: the absolute reactive power does not cost 0.7 "
	 "times ActivePowerCost" );
  delete sb;
  }

 if( auto sb = make( { { "MaxPower" , { -5 , 3 } } } , false , 4 ) ) {
  try {
   generate_all( sb );
   check( ( ! sb->has_commitment() ) &&
	  ( sb->get_commitment( 0 ) == nullptr ) ,
	  "slack, inertia zones, no MaxInertia: a commitment" );
   }
  catch( std::exception & e ) {
   check( false , std::string( "slack, inertia zones, no MaxInertia: " )
	  + e.what() );
   }
  check( ( sb->get_min_power( 0 ) == -5 ) && ( sb->get_max_power( 0 ) == 0 )
         && ( sb->get_min_power( 1 ) == 0 ) &&
         ( sb->get_max_power( 1 ) == 3 ) ,
	 "slack: the bounds of a negative and a positive MaxPower" );
  delete sb;
  }

 if( auto sb = make( { { "MaxPower" , { 5 , 5 } } ,
		       { "MaxInertia" , { 5 , 5 } } ,
		       { "InertiaCost" , { 2 , 2 } } } , false , 4 ) ) {
  generate_all( sb );
  auto u = sb->get_commitment( 0 );
  check( u && close( obj_coef( sb , & u[ 1 ] ) , 10 ) ,
	 "slack, MaxInertia: the commitment does not cost InertiaCost times "
	 "MaxInertia" );
  delete sb;
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- THE LINKING ROWS OF UCBlock --------------------*/
/*--------------------------------------------------------------------------*/
/// a UCBlock on two nodes joined by one line of capacity 30, with three
/// IntermittentUnitBlock (costs 10, 30 and 50, the first at node 0, the
/// others at node 1, the third the only one with an inertia) and a
/// SlackUnitBlock at node 1; the caller adds the data of the linking rows

static netCDF::NcGroup write_UC_two_nodes( Index T ,
                                const std::vector< double > & demand ,
					   bool slack_inertia = false )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 g.addDim( "NumberUnits" , 4 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto L = g.addDim( "NumberLines" , 1 );
 auto G = g.addDim( "NumberElectricalGenerators" , 4 );
 put_int( g , "StartLine" , L , { 0 } );
 put_int( g , "EndLine" , L , { 1 } );
 put( g , "MinPowerFlow" , L , { -30 } );
 put( g , "MaxPowerFlow" , L , { 30 } );
 put( g , "ActivePowerDemand" , { N , TH } , demand );
 put_int( g , "GeneratorNode" , G , { 0 , 1 , 1 , 1 } );

 const std::vector< double > cost = { 10 , 30 , 50 };
 for( Index i = 0 ; i < 3 ; ++i ) {
  auto u = g.addGroup( "UnitBlock_" + std::to_string( i ) );
  u.putAtt( "type" , "IntermittentUnitBlock" );
  put( u , "MaxPower" , 100.0 );
  put( u , "ActivePowerCost" , cost[ i ] );
  if( i < 2 )
   put( u , "Gamma" , 1.0 );
  else
   put( u , "InertiaPower" , 1.0 );
  }

 auto u = g.addGroup( "UnitBlock_3" );
 u.putAtt( "type" , "SlackUnitBlock" );
 put( u , "MaxPower" , 1000.0 );
 put( u , "ActivePowerCost" , 1000.0 );
 if( slack_inertia )
  put( u , "MaxInertia" , 0.0 );

 return( g );
 }

/*--------------------------------------------------------------------------*/
/// the units whose Variable are in the given row, in increasing order

static std::vector< Index > units_in( UCBlock * uc ,
				      const FRowConstraint & row )
{
 std::vector< Index > units;
 for( Index k = 0 ; k < row.get_num_active_var() ; ++k ) {
  const auto bk = row.get_active_var( k )->get_Block();
  for( Index i = 0 ; i < uc->get_number_units() ; ++i )
   if( bk == uc->get_unit_block( i ) )
    if( std::find( units.begin() , units.end() , i ) == units.end() )
     units.push_back( i );
  }
 std::sort( units.begin() , units.end() );
 return( units );
 }

/*--------------------------------------------------------------------------*/
/// the coefficient in the LinearFunction of the row of the first Variable
/// of the given unit, NaN if there is none

static double coef_of( UCBlock * uc , const FRowConstraint & row ,
		       Index unit )
{
 const auto lf = static_cast< const LinearFunction * >( row.get_function() );
 for( Index k = 0 ; k < row.get_num_active_var() ; ++k )
  if( row.get_active_var( k )->get_Block() == uc->get_unit_block( unit ) )
   return( lf->get_coefficient( k ) );
 return( std::numeric_limits< double >::quiet_NaN() );
 }

/*--------------------------------------------------------------------------*/
/* The zones of the reserve and inertia rows: with one primary zone the
 * marker of a node in no zone (a zone index >= NumberPrimaryZones) keeps
 * the units of that node out of the row, as it does with several zones
 * (C08); a zone vector absent with more than one zone of that kind is
 * refused (C33); and scaling, with the rows generated, a unit at a node in
 * no zone leaves the rows as they are, while scaling a unit in a zone
 * changes its coefficient (N2). */

static void test_zones_UCBlock( void )
{
 // one primary zone, node 1 in no zone: only unit 0 is in the row - - - -
 {
  auto g = write_UC_two_nodes( 1 , { 10 , 60 } );
  g.addDim( "NumberPrimaryZones" , 1 );
  auto N = g.getDim( "NumberNodes" );
  put_int( g , "PrimaryZones" , N , { 0 , 1 } );
  put( g , "PrimaryDemand" , { g.getDim( "NumberPrimaryZones" ) ,
                               g.getDim( "TimeHorizon" ) } , { 50 } );
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  check( uc , "zones, one zone with a marker: the UCBlock is not read" );
  if( uc ) {
   generate_all( uc );
   const auto units = units_in( uc ,
                                uc->get_const_primary_demand_constraints()
                                [ 0 ][ 0 ] );
   check( units == std::vector< Index >( { 0 } ) ,
	  "zones, one zone with a marker: the primary row has " +
	  std::to_string( units.size() ) + " units, not unit 0 alone" );
   delete uc;
   }
  }

 // one primary zone and no vector: every unit with a reserve is in the row
 {
  auto g = write_UC_two_nodes( 1 , { 10 , 60 } );
  g.addDim( "NumberPrimaryZones" , 1 );
  put( g , "PrimaryDemand" , { g.getDim( "NumberPrimaryZones" ) ,
                               g.getDim( "TimeHorizon" ) } , { 50 } );
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  check( uc , "zones, one zone, no vector: the UCBlock is not read" );
  if( uc ) {
   generate_all( uc );
   const auto units = units_in( uc ,
                                uc->get_const_primary_demand_constraints()
                                [ 0 ][ 0 ] );
   // the two units with a reserve, at nodes 0 and 1
   check( units == std::vector< Index >( { 0 , 1 } ) ,
	  "zones, one zone, no vector: the primary row has " +
	  std::to_string( units.size() ) + " units, not units 0 and 1" );
   delete uc;
   }
  }

 // two zones of each kind and no vector: refused- - - - - - - - - - - - - -
 for( const std::string kind : { "Primary" , "Secondary" , "Inertia" } ) {
  auto g = write_UC_two_nodes( 1 , { 10 , 60 } , true );
  auto Z = g.addDim( "Number" + kind + "Zones" , 2 );
  put( g , kind + "Demand" , { Z , g.getDim( "TimeHorizon" ) } , { 5 , 5 } );
  Block * b = nullptr;
  bool refused = false;
  try {
   b = Block::new_Block( g );
   refused = ( b == nullptr );
   }
  catch( std::exception & ) {
   refused = true;
   }
  check( refused , "zones: two " + kind + " zones and no " + kind +
	 "Zones are not refused" );
  delete b;
  }

 // two primary zones, node 1 in no zone; scale the units- - - - - - - - - -
 {
  auto g = write_UC_two_nodes( 1 , { 10 , 60 } );
  auto Z = g.addDim( "NumberPrimaryZones" , 2 );
  put_int( g , "PrimaryZones" , g.getDim( "NumberNodes" ) , { 0 , 2 } );
  put( g , "PrimaryDemand" , { Z , g.getDim( "TimeHorizon" ) } , { 5 , 0 } );
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  check( uc , "zones, node in no zone: the UCBlock is not read" );
  if( uc ) {
   generate_all( uc );
   auto fs = new WeightFakeSolver();
   uc->register_Solver( fs );
   const auto & rows = uc->get_const_primary_demand_constraints();
   check( ( units_in( uc , rows[ 0 ][ 0 ] ) ==
	    std::vector< Index >( { 0 } ) ) &&
	  units_in( uc , rows[ 0 ][ 1 ] ).empty() ,
	  "zones, node in no zone: the rows do not hold unit 0 alone" );

   uc->get_unit_block( 1 )->replicate( 0.5 , eModBlck , eModBlck );
   check( ( units_in( uc , rows[ 0 ][ 0 ] ) ==
	    std::vector< Index >( { 0 } ) ) &&
	  units_in( uc , rows[ 0 ][ 1 ] ).empty() &&
	  close( coef_of( uc , rows[ 0 ][ 0 ] , 0 ) , 1 ) ,
	  "zones, node in no zone: scaling a unit in no zone changes the "
	  "rows" );

   // the copies are the weight of the unit, the row keeps one copy
   uc->get_unit_block( 0 )->replicate( 3 , eModBlck , eModBlck );
   check( close( coef_of( uc , rows[ 0 ][ 0 ] , 0 ) , 1 ) &&
	  ( uc->get_unit_block( 0 )->get_constraints_weight() == 3 ) ,
	  "zones, node in no zone: 3 copies of unit 0 put " +
	  str( coef_of( uc , rows[ 0 ][ 0 ] , 0 ) ) +
	  " in its primary row, not 1, or are not its weight" );

   uc->unregister_Solver( fs , true );
   delete uc;
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* An inertia zone with a SlackUnitBlock that gives no inertia, i.e., has no
 * "MaxInertia" (N1): the abstract representation is generated, and the
 * slack is not in the inertia rows. */

static void test_slack_no_inertia_UCBlock( void )
{
 auto g = write_UC_two_nodes( 2 , { 10 , 10 , 60 , 20 } );
 auto Z = g.addDim( "NumberInertiaZones" , 1 );
 put( g , "InertiaDemand" , { Z , g.getDim( "TimeHorizon" ) } , { 15 , 0 } );
 auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
 check( uc , "slack without inertia: the UCBlock is not read" );
 if( ! uc )
  return;
 try {
  generate_all( uc );
  const auto units = units_in( uc ,
			       uc->get_const_inertia_demand_constraints()
			       [ 0 ][ 0 ] );
  check( std::find( units.begin() , units.end() , 3 ) == units.end() ,
	 "slack without inertia: the slack is in the inertia row" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "slack without inertia: the abstract "
			      "representation throws " ) + e.what() );
  }
 delete uc;
 }

/*--------------------------------------------------------------------------*/
/* The constant terms of the NetworkBlock (C09): the "ConstantTerm" of a
 * "NetworkBlock_n" group prevails over NetworkConstantTerms[ n ], which
 * applies to the NetworkBlock without it; with a single node, where the
 * NetworkBlock are deleted, the constants go in the Objective of the
 * UCBlock and survive a round trip. */

static void test_network_constants_UCBlock( void )
{
 auto network_group = []( netCDF::NcGroup & g , Index n , double c ) {
  auto nb = g.addGroup( "NetworkBlock_" + std::to_string( n ) );
  nb.putAtt( "type" , "DCNetworkBlock" );
  put( nb , "ConstantTerm" , c );
  };

 auto read = []( netCDF::NcGroup & g , const std::string & what ) {
  UCBlock * uc = nullptr;
  try {
   uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
   }
  catch( std::exception & e ) {
   check( false , what + ": deserialize() throws " + e.what() );
   return( uc );
   }
  check( uc , what + ": the UCBlock is not read" );
  return( uc );
  };

 auto ucb_constant = []( UCBlock * uc ) {
  generate_all( uc );
  return( static_cast< FRealObjective * >( uc->get_objective() )
	  ->get_constant_term() );
  };

 // two nodes, the group with its constant, no NetworkConstantTerms - - - - -
 {
  auto g = write_UC_two_nodes( 2 , { 10 , 10 , 60 , 20 } );
  g.addDim( "NumberNetworks" , 2 );
  network_group( g , 0 , 1000 );
  if( auto uc = read( g , "network constants, own" ) ) {
   check( uc->get_network_block( 0 )->get_const_term() == 1000 ,
	  "network constants, own: the ConstantTerm of the group is lost" );
   check( uc->get_network_block( 1 )->get_const_term() == 0 ,
	  "network constants, own: a NetworkBlock without one has " +
	  str( uc->get_network_block( 1 )->get_const_term() ) );
   check( ucb_constant( uc ) == 0 ,
	  "network constants, own: the UCBlock has a constant" );
   delete uc;
   }
  }

 // two nodes, the group with its constant and NetworkConstantTerms- - - - -
 {
  auto g = write_UC_two_nodes( 2 , { 10 , 10 , 60 , 20 } );
  auto NN = g.addDim( "NumberNetworks" , 2 );
  put( g , "NetworkConstantTerms" , NN , { 7 , 8 } );
  network_group( g , 0 , 1000 );
  if( auto uc = read( g , "network constants, both" ) ) {
   check( uc->get_network_block( 0 )->get_const_term() == 1000 ,
	  "network constants, both: NetworkConstantTerms prevails over the "
	  "ConstantTerm of the group" );
   check( uc->get_network_block( 1 )->get_const_term() == 8 ,
	  "network constants, both: NetworkConstantTerms is not applied to "
	  "the NetworkBlock without a group" );
   delete uc;
   }
  }

 // one node, the group with its constant: in the UCBlock Objective- - - - -
 {
  auto g = new_group( "UC" , true );
  g.putAtt( "type" , "UCBlock" );
  auto T = g.addDim( "TimeHorizon" , 2 );
  g.addDim( "NumberUnits" , 1 );
  g.addDim( "NumberNetworks" , 2 );
  auto one = g.addDim( "NumberNodes" , 1 );
  put( g , "ActivePowerDemand" , { one , T } , { 3 , 4 } );
  auto u = g.addGroup( "UnitBlock_0" );
  u.putAtt( "type" , "SlackUnitBlock" );
  put( u , "MaxPower" , 100.0 );
  put( u , "ActivePowerCost" , 1.0 );
  network_group( g , 1 , 1000 );
  if( auto uc = read( g , "network constants, one node" ) ) {
   check( uc->get_network_blocks().empty() ,
	  "network constants, one node: NetworkBlock left" );
   check( ucb_constant( uc ) == 1000 ,
	  "network constants, one node: the UCBlock Objective has the "
	  "constant " + str( ucb_constant( uc ) ) + ", not 1000" );
   delete uc;
   }
  if( auto b = dynamic_cast< UCBlock * >( round_trip( g ,
                                     "network constants, one node" ) ) ) {
   check( ucb_constant( b ) == 1000 ,
	  "network constants, one node: the constant read back is " +
	  str( ucb_constant( b ) ) );
   delete b;
   }
  }

 // one node, NetworkConstantTerms only- - - - - - - - - - - - - - - - - - -
 {
  auto g = new_group( "UC" , true );
  g.putAtt( "type" , "UCBlock" );
  auto T = g.addDim( "TimeHorizon" , 2 );
  g.addDim( "NumberUnits" , 1 );
  auto NN = g.addDim( "NumberNetworks" , 2 );
  auto one = g.addDim( "NumberNodes" , 1 );
  put( g , "ActivePowerDemand" , { one , T } , { 3 , 4 } );
  put( g , "NetworkConstantTerms" , NN , { 5 , 6 } );
  auto u = g.addGroup( "UnitBlock_0" );
  u.putAtt( "type" , "SlackUnitBlock" );
  put( u , "MaxPower" , 100.0 );
  put( u , "ActivePowerCost" , 1.0 );
  if( auto uc = read( g , "network constants, one node, NCT" ) ) {
   check( ucb_constant( uc ) == 11 ,
	  "network constants, one node, NCT: the UCBlock Objective has the "
	  "constant " + str( ucb_constant( uc ) ) + ", not 11" );
   delete uc;
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The sign of the dual values of the linking rows (C48), on instances whose
 * duals are known: the dual of a node injection row is minus the marginal
 * cost of the demand of the node, those of the >= rows of the reserves and
 * of the inertia are minus the marginal cost of the requirement, that of a
 * pollutant row is the marginal saving of a unit more of budget when the
 * budget binds, minus the marginal cost of a unit more of the lower bound
 * when the latter binds. The ActivePowerDuals of the UCBlockSolution are
 * indexed [ TimeHorizon , NumberNodes ]. Needs a :MILPSolver in the
 * factory, skipped otherwise. */

static void test_dual_signs_UCBlock( void )
{
 std::string sname;
 for( const auto & name : { "CPXMILPSolver" , "GRBMILPSolver" ,
                            "HiGHSMILPSolver" , "SCIPMILPSolver" } )
  if( Solver::has_Solver( name ) ) {
   sname = name;
   break;
   }

 if( sname.empty() ) {
  std::cout << "no :MILPSolver in this build, the signs of the duals are "
	    << "not checked" << std::endl;
  return;
  }

 // solves the UCBlock read from g, returns it with its duals, or nullptr
 auto solve = [ & ]( netCDF::NcGroup & g , double opt ,
		     const std::string & what ) -> UCBlock * {
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  if( ! uc ) {
   check( false , what + ": the UCBlock is not read" );
   return( nullptr );
   }
  auto slv = static_cast< CDASolver * >( attach_cfg( uc , sname ) );
  const auto status = slv->compute( false );
  bool ok = ( status == Solver::kOK ) && slv->has_dual_solution();
  if( ok ) {
   slv->get_var_solution();
   slv->get_dual_solution();
   ok = close( slv->get_var_value() , opt );
   }
  check( ok , what + ": " + sname + " gives status " +
	 std::to_string( status ) + " and value " +
	 str( slv->get_var_value() ) + ", not " + str( opt ) );
  uc->unregister_Solver( slv , true );
  if( ok )
   return( uc );
  delete uc;
  return( nullptr );
  };

 auto check_dual = []( const FRowConstraint & row , double expected ,
		       const std::string & what ) {
  check( close( row.get_dual() , expected , 1e-5 ) ,
	 what + ": the dual is " + str( row.get_dual() ) + ", not " +
	 str( expected ) );
  };

 // node injection, inertia and pollutant budget- - - - - - - - - - - - - -
 // t = 0: the line binds, the inertia 15 is met by unit 2 alone; t = 1:
 // the emission of unit 0, the only one emitting, binds at 25
 {
  auto g = write_UC_two_nodes( 2 , { 10 , 10 , 60 , 20 } , true );
  auto TH = g.getDim( "TimeHorizon" );
  auto Z = g.addDim( "NumberInertiaZones" , 1 );
  put( g , "InertiaDemand" , { Z , TH } , { 15 , 0 } );
  g.addDim( "NumberPollutants" , 1 );
  auto TZ = g.addDim( "TotalNumberPollutantZones" , 1 );
  put( g , "PollutantBudget" , TZ , { 25 } );
  put( g , "PollutantRho" , { TH , g.getDim( "NumberPollutants" ) ,
			      g.getDim( "NumberElectricalGenerators" ) } ,
       { 0 , 0 , 0 , 0 , 1 , 0 , 0 , 0 } );
  if( auto uc = solve( g , 2000 , "duals, base" ) ) {
   const auto & nic = uc->get_const_node_injection_constraints();
   check_dual( nic[ 0 ][ 0 ] , -10 , "duals, base, node 0 at t = 0" );
   check_dual( nic[ 0 ][ 1 ] , -30 , "duals, base, node 1 at t = 0" );
   check_dual( nic[ 1 ][ 0 ] , -30 , "duals, base, node 0 at t = 1" );
   check_dual( nic[ 1 ][ 1 ] , -30 , "duals, base, node 1 at t = 1" );
   check_dual( uc->get_const_inertia_demand_constraints()[ 0 ][ 0 ] , -20 ,
	       "duals, base, inertia at t = 0" );
   check_dual( uc->get_const_pollutant_constraints()[ 0 ][ 0 ] , 20 ,
	       "duals, base, pollutant budget" );

   SimpleConfiguration< int > wsol( 8 );
   auto sol = uc->get_Solution( & wsol , false );
   auto sg = new_group( "SOL" );
   sol->serialize( sg );
   auto apd = sg.getVar( "ActivePowerDuals" );
   check( ( ! apd.isNull() ) && ( apd.getDimCount() == 2 ) &&
	  ( apd.getDim( 0 ).getName() == "TimeHorizon" ) &&
	  ( apd.getDim( 1 ).getName() == "NumberNodes" ) ,
	  "duals, base: ActivePowerDuals is not indexed [ TimeHorizon , "
	  "NumberNodes ]" );
   if( ( ! apd.isNull() ) && ( apd.getDimCount() == 2 ) ) {
    std::vector< double > v( 4 );
    apd.getVar( v.data() );
    check( close( v[ 1 ] , -30 , 1e-5 ) && close( v[ 2 ] , -30 , 1e-5 ) ,
	   "duals, base: ActivePowerDuals[ 0 , 1 ] is " + str( v[ 1 ] ) +
	   ", not -30" );
    }
   delete sol;
   delete uc;
   }
  }

 // primary and secondary reserve - - - - - - - - - - - - - - - - - - - - -
 {
  auto g = write_UC_two_nodes( 1 , { 80 , 20 } );
  auto TH = g.getDim( "TimeHorizon" );
  auto Zp = g.addDim( "NumberPrimaryZones" , 1 );
  auto Zs = g.addDim( "NumberSecondaryZones" , 1 );
  put( g , "PrimaryDemand" , { Zp , TH } , { 4 } );
  put( g , "SecondaryDemand" , { Zs , TH } , { 6 } );
  if( auto uc = solve( g , 1100 , "duals, reserves" ) ) {
   const auto & nic = uc->get_const_node_injection_constraints();
   check_dual( nic[ 0 ][ 0 ] , -20 , "duals, reserves, node 0" );
   check_dual( nic[ 0 ][ 1 ] , -20 , "duals, reserves, node 1" );
   check_dual( uc->get_const_primary_demand_constraints()[ 0 ][ 0 ] , -10 ,
	       "duals, reserves, primary" );
   check_dual( uc->get_const_secondary_demand_constraints()[ 0 ][ 0 ] , -10 ,
	       "duals, reserves, secondary" );
   delete uc;
   }
  }

 // pollutant row whose lower bound binds- - - - - - - - - - - - - - - - - -
 {
  auto g = write_UC_two_nodes( 2 , { 10 , 10 , 60 , 20 } );
  g.addDim( "NumberPollutants" , 1 );
  auto TZ = g.addDim( "TotalNumberPollutantZones" , 1 );
  auto PT = g.addDim( "PollutantRhoTime" , 1 );
  put( g , "PollutantBudget" , TZ , { 1000 } );
  put( g , "PollutantMinBudget" , TZ , { 50 } );
  put( g , "PollutantRho" , { PT , g.getDim( "NumberPollutants" ) ,
			      g.getDim( "NumberElectricalGenerators" ) } ,
       { 0 , 0 , 1 , 0 } );
  if( auto uc = solve( g , 3000 , "duals, lower budget" ) ) {
   check_dual( uc->get_const_pollutant_constraints()[ 0 ][ 0 ] , -40 ,
	       "duals, lower budget" );
   delete uc;
   }
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------- THE CARRIERS OF A UCBlock ----------------------*/
/*--------------------------------------------------------------------------*/
/* A UCBlock with three carriers over two instants: the electricity, with
 * demand 50 and 80, the heat, with demand 40 and 40, and the gas, with no
 * demand. The units are IntermittentUnitBlock, i.e., with power in [ 0 ,
 * pmax ] and no commitment, so that the duals are there, whose outputs say
 * where their power goes: a back-pressure plant (10 per MWh,
 * electricity 1, heat 0.5, gas -2), a boiler (30, heat 1, gas -1.25), the
 * supply of the gas (5, gas 1) and a peaker (50, the default electricity
 * 1). The plant, which costs 20 per MWh of electricity with its gas, covers
 * the electric demand, and the boiler the heat it leaves, 15 at the instant
 * 0: the optimum is 1000 + 450 + 93.75 + 1600 = 3143.75. With heat_network
 * the heat has two nodes, the plant at the node 1, where the demand is, and
 * the boiler at the node 0, with a line between them that costs nothing:
 * the optimum is the same. */

static void put_carrier_unit( netCDF::NcGroup & g , int i , double pmax ,
			      double cost ,
			      const std::vector< std::string > & carriers ,
			      const std::vector< double > & eta )
{
 auto u = g.addGroup( "UnitBlock_" + std::to_string( i ) );
 u.putAtt( "type" , "IntermittentUnitBlock" );
 put( u , "MaxPower" , pmax );
 put( u , "ActivePowerCost" , cost );
 if( carriers.empty() )
  return;
 auto NO = u.addDim( "NumberOutputs" , carriers.size() );
 ::serialize( u , "OutputCarrier" , NO , carriers );
 put( u , "OutputEfficiency" , { u.addDim( "OutputTime" , 1 ) , NO } , eta );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

static netCDF::NcGroup write_UC_carriers( bool heat_network ,
					 bool pollutants = false ,
					 bool heat_design = false ,
					 bool per_carrier = false )
{
 auto g = new_group( "UCcarriers" );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 4 );
 auto NG = g.addDim( "NumberGenerators" , 4 );
 auto NC = g.addDim( "NumberCarriers" , 3 );
 ::serialize( g , "CarrierName" , NC ,
	      std::vector< std::string >{ "electricity" , "heat" , "gas" } );
 put( g , "ActivePowerDemand" , { g.addDim( "NumberNodes" , 1 ) , TH } ,
      { 50 , 80 } );

 auto h = g.addGroup( "Carrier_1" );
 if( heat_network ) {
  auto HN = h.addDim( "NumberNodes" , 2 );
  auto HL = h.addDim( "NumberLines" , 1 );
  std::vector< unsigned int > start{ 0 } , end{ 1 };
  h.addVar( "StartLine" , netCDF::NcUint() , HL ).putVar( start.data() );
  h.addVar( "EndLine" , netCDF::NcUint() , HL ).putVar( end.data() );
  put( h , "MaxPowerFlow" , HL , { 1000 } );
  put( h , "MinPowerFlow" , HL , { -1000 } );
  put( h , "EnergyDemand" , { HN , h.addDim( "TimeHorizon" , 2 ) } ,
       { 0 , 0 , 40 , 40 } );
  if( heat_design ) {
   // the network given in the group, one DesignNetworkBlock over the two
   // instants whose line has a design of no cost, at most 1
   h.addDim( "NumberNetworks" , 1 );
   auto d = h.addGroup( "NetworkBlock_0" );
   d.putAtt( "type" , "DesignNetworkBlock" );
   auto DL = d.addDim( "NumberDesignLines" , 1 );
   d.addDim( "NumberSubNetwork" , 2 );
   std::vector< unsigned int > lines{ 0 };
   d.addVar( "DesignLines" , netCDF::NcUint() , DL ).putVar( lines.data() );
   put( d , "InvestmentCost" , DL , { 0 } );
   put( d , "MaxCapacityDesign" , DL , { 1 } );
   }
  }
 else
  put( h , "EnergyDemand" , { h.addDim( "NumberNodes" , 1 ) ,
			      h.addDim( "TimeHorizon" , 2 ) } , { 40 , 40 } );

 if( pollutants ) {
  // one pollutant with two zones: the electricity in the zone 0, the heat
  // and the gas in the zone 1
  auto P = g.addDim( "NumberPollutants" , 1 );
  std::vector< unsigned int > nz{ 2 };
  g.addVar( "NumberPollutantZones" , netCDF::NcUint() , P ).putVar(
							       nz.data() );
  put( g , "PollutantBudget" , g.addDim( "TotalNumberPollutantZones" , 2 ) ,
       { 1e6 , 1e6 } );
  put( g , "PollutantRho" , { g.addDim( "PollutantTime" , 1 ) , P , NG } ,
       { 1 , 1 , 1 , 1 } );
  std::vector< unsigned int > z0{ 0 } , z1( heat_network ? 2 : 1 , 1 );
  g.addVar( "PollutantZones" , netCDF::NcUint() ,
	    { P , g.getDim( "NumberNodes" ) } ).putVar( z0.data() );
  h.addVar( "PollutantZones" , netCDF::NcUint() ,
	    { P , h.getDim( "NumberNodes" ) } ).putVar( z1.data() );
  auto gas = g.addGroup( "Carrier_2" );
  gas.addVar( "PollutantZones" , netCDF::NcUint() ,
	      { P , gas.addDim( "NumberNodes" , 1 ) } ).putVar( z1.data() );
  }

 // the nodes of the plant, the boiler, the supply and the peaker on the
 // electricity, the heat and the gas, -1 where they have none: all at once
 // in two dimensions, or per_carrier those of the electricity in the
 // UCBlock and those of the heat in its group, the gas, with one node and
 // no output of the peaker, having none
 const int hp = heat_network ? 1 : 0;
 std::vector< int > nodes{ 0 , hp , 0 ,  -1 , 0 , 0 ,  -1 , -1 , 0 ,
			   0 , -1 , -1 };
 if( per_carrier ) {
  std::vector< int > elec{ 0 , -1 , -1 , 0 } , heat{ hp , 0 , -1 , -1 };
  g.addVar( "GeneratorNode" , netCDF::NcInt() , NG ).putVar( elec.data() );
  h.addVar( "GeneratorNode" , netCDF::NcInt() , NG ).putVar( heat.data() );
  }
 else
  g.addVar( "GeneratorNode" , netCDF::NcInt() , { NG , NC } ).putVar(
							     nodes.data() );

 put_carrier_unit( g , 0 , 100 , 10 , { "electricity" , "heat" , "gas" } ,
		   { 1 , 0.5 , -2 } );
 put_carrier_unit( g , 1 , 100 , 30 , { "heat" , "gas" } , { 1 , -1.25 } );
 put_carrier_unit( g , 2 , 1000 , 5 , { "gas" } , { 1 } );
 put_carrier_unit( g , 3 , 100 , 50 , {} , {} );
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

/// the coefficient of var in row, 0 if it is not there

static double coefficient_of( const FRowConstraint & row ,
			      const ColVariable & var )
{
 auto lf = static_cast< const LinearFunction * >( row.get_function() );
 for( Index i = 0 ; i < lf->get_num_active_var() ; ++i )
  if( lf->get_active_var( i ) == & var )
   return( lf->get_coefficient( i ) );
 return( 0 );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/* The rows (1c) of the heat and of the gas carry the efficiencies of the
 * outputs, those of one copy of the unit, the units without a node on a
 * carrier are not in its rows, and the optimum is the one by hand, in the
 * three forms of the heat (one node, a network of one NetworkBlock per
 * instant, a network given in its group as one DesignNetworkBlock whose line
 * has a design of no cost); the duals are the prices of the boiler (heat at
 * the instant 0), of the supply (gas) and of the plant net of its heat
 * (electricity at the instant 0). Then the demand of the heat changes through
 * set_energy_demand(), the copies of the boiler through
 * UnitBlock::replicate(), which leave the rows (1c) as they are and which
 * the Solver applies as the weight of the boiler, the UCBlockSolution writes
 * the duals of (1c) in the group of the carrier, the UCBlock goes through its
 * netCDF group and back with the same optimum, the pollutant zones of the
 * units without a node on the electricity are those of their first carrier,
 * and the data that cannot be read are refused. */

static void test_carriers_UCBlock( void )
{
 std::string sname;
 for( const auto & name : { "CPXMILPSolver" , "GRBMILPSolver" ,
                            "HiGHSMILPSolver" , "SCIPMILPSolver" } )
  if( Solver::has_Solver( name ) ) {
   sname = name;
   break;
   }

 // the optimum of uc, with its duals; NaN if it is not found
 auto solve = [ & ]( UCBlock * uc ) -> double {
  auto slv = static_cast< CDASolver * >( attach_cfg( uc , sname ) );
  double value = std::nan( "" );
  if( slv->compute( false ) == Solver::kOK ) {
   slv->get_var_solution();
   if( slv->has_dual_solution() )
    slv->get_dual_solution();
   value = slv->get_var_value();
   }
  uc->unregister_Solver( slv , true );
  return( value );
  };

 // the heat with one node, with a network of one NetworkBlock per instant,
 // and with a network given as one DesignNetworkBlock over the horizon,
 // with the nodes of the generators all at once or carrier by carrier
 for( const int form : { 0 , 1 , 2 , 3 , 4 , 5 } ) {
  const bool net = ( form % 3 ) > 0;
  const bool design = ( form % 3 ) == 2;
  const bool per_carrier = form >= 3;
  const Index networks = net ? ( design ? 1 : 2 ) : 0;
  const std::string what = std::string( "carriers" ) +
                     ( net ? ( design ? ", heat design network" :
			       ", heat network" ) : "" ) +
                     ( per_carrier ? ", nodes per carrier" : "" );
  auto g = write_UC_carriers( net , false , design , per_carrier );
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  check( uc && ( uc->get_number_carriers() == 3 ) &&
	 ( uc->get_number_nodes( 1 ) == ( net ? 2 : 1 ) ) &&
	 ( uc->get_carrier_index( "gas" ) == 2 ) &&
	 ( uc->get_generator_node( 1 , 0 ) == Inf< Index >() ) &&
	 ( uc->get_network_blocks( 1 ).size() == networks ) ,
	 what + ": the carriers are not read" );
  if( ! uc )
   continue;

  SimpleConfiguration< int > wf( 0 );
  uc->generate_abstract_variables( & wf );
  uc->generate_abstract_constraints();
  uc->generate_objective();

  // the coefficients of the rows (1c) at the instant 0
  const auto & heat = uc->get_const_carrier_balance_constraints( 1 );
  const auto & gas = uc->get_const_carrier_balance_constraints( 2 );
  const auto & elec = uc->get_const_node_injection_constraints();
  auto p = [ & ]( Index u ) -> const ColVariable & {
   return( uc->get_unit_block( u )->get_active_power( 0 )[ 0 ] );
   };
  check( close( coefficient_of( heat[ 0 ][ net ? 1 : 0 ] , p( 0 ) ) , 0.5 ) &&
	 close( coefficient_of( heat[ 0 ][ 0 ] , p( 1 ) ) , 1 ) &&
	 close( coefficient_of( gas[ 0 ][ 0 ] , p( 0 ) ) , -2 ) &&
	 close( coefficient_of( gas[ 0 ][ 0 ] , p( 1 ) ) , -1.25 ) &&
	 close( coefficient_of( gas[ 0 ][ 0 ] , p( 2 ) ) , 1 ) &&
	 ( coefficient_of( gas[ 0 ][ 0 ] , p( 3 ) ) == 0 ) &&
         ( coefficient_of( elec[ 0 ][ 0 ] , p( 1 ) ) == 0 ) ,
	 what + ": the rows (1c) do not carry the efficiencies" );

  if( sname.empty() ) {
   delete uc;
   continue;
   }

  check( close( solve( uc ) , 3143.75 ) , what + ": the optimum is not "
	 "3143.75" );
  if( ! net ) {
   check( close( heat[ 0 ][ 0 ].get_dual() , -36.25 , 1e-5 ) &&
	  close( gas[ 0 ][ 0 ].get_dual() , -5 , 1e-5 ) &&
          close( elec[ 0 ][ 0 ].get_dual() , -1.875 , 1e-5 ) ,
          what + ": the duals are " + str( heat[ 0 ][ 0 ].get_dual() ) +
          " , " + str( gas[ 0 ][ 0 ].get_dual() ) + " , " +
          str( elec[ 0 ][ 0 ].get_dual() ) + ", not the prices of the "
          "boiler, of the supply and of the plant" );

   // the duals of (1c) in the group of the carrier
   SimpleConfiguration< int > wsol( 8 );
   auto sol = uc->get_Solution( & wsol , false );
   auto sg = new_group( "SOLc" );
   sol->serialize( sg );
   auto cg = sg.getGroup( "Carrier_1" );
   auto ed = cg.isNull() ? netCDF::NcVar() : cg.getVar( "EnergyDuals" );
   double d0 = 0;
   if( ! ed.isNull() )
    ed.getVar( { 0 , 0 } , & d0 );
   check( close( d0 , -36.25 , 1e-5 ) , what + ": EnergyDuals of Carrier_1 "
	  "is " + str( d0 ) + ", not the price of the heat" );
   auto back = Solution::new_Solution( sg );
   check( dynamic_cast< UCBlockSolution * >( back ) , what +
	  ": the UCBlockSolution is not read back" );
   delete back;
   delete sol;
   }

  // a Solution with the networks and without the duals of the carriers
  // through its netCDF group and back to the UCBlock
  {
   SimpleConfiguration< int > wsol( 2 );
   auto sol = uc->get_Solution( & wsol , false );
   auto sg = new_group( "SOLnet" );
   sol->serialize( sg );
   auto back = Solution::new_Solution( sg );
   bool written = back != nullptr;
   try {
    if( back )
     back->write( uc );
    }
   catch( const std::exception & ) {
    written = false;
    }
   check( written , what + ": a Solution without the duals of the carriers "
	  "is not written back" );
   delete back;
   delete sol;
   }

  // the demand of the heat at the instant 0 down to 25: no boiler
  std::vector< double > d{ 25 };
  const Index index = ( net ? 2 : 1 ) * 2;  // the demand node of the heat
  uc->set_energy_demand( Block::MF_dbl_sp( d ) , Block::Subset{ index } ,
                         true );
  check( close( solve( uc ) , 2600 ) , what + ": after set_energy_demand() "
	 "the optimum is not 2600" );
  d[ 0 ] = 40;
  uc->set_energy_demand( Block::MF_dbl_sp( d ) , Block::Subset{ index } ,
                         true );

  // 2 copies of the boiler: the coefficients stay those of one copy, the
  // Solver applies the weight, and the optimum does not change
  const auto heat_coef = coefficient_of( heat[ 0 ][ 0 ] , p( 1 ) );
  const auto gas_coef = coefficient_of( gas[ 0 ][ 0 ] , p( 1 ) );
  uc->get_unit_block( 1 )->replicate( 2 );
  check( close( coefficient_of( heat[ 0 ][ 0 ] , p( 1 ) ) , heat_coef ) &&
	 close( coefficient_of( gas[ 0 ][ 0 ] , p( 1 ) ) , gas_coef ) &&
	 ( uc->get_unit_block( 1 )->get_constraints_weight() == 2 ) ,
	 what + ": the rows (1c) change with the copies" );
  check( close( solve( uc ) , 3143.75 ) , what + ": with 2 copies of the "
	 "boiler the optimum is not 3143.75" );

  // the UCBlock through its netCDF group and back
  auto wg = new_group( "UCcarriersRT" );
  uc->serialize( wg );
  auto uc2 = dynamic_cast< UCBlock * >( Block::new_Block( wg ) );
  check( uc2 && ( uc2->get_number_carriers() == 3 ) &&
	 ( uc2->get_carrier_name( 2 ) == "gas" ) &&
	 wg.getVar( "CarrierName" ).isNull() &&
	 ( ! wg.getGroup( "Carrier_2" ).getVar( "CarrierType" ).isNull() ) &&
	 ( uc2->get_number_nodes( 1 ) == ( net ? 2 : 1 ) ) &&
	 ( uc2->get_generator_node( 2 , 2 ) == 0 ) &&
	 ( uc2->get_generator_node( 3 , 1 ) == Inf< Index >() ) &&
	 ( uc2->get_network_blocks( 1 ).size() == networks ) &&
	 close( solve( uc2 ) , 3143.75 ) ,
	 what + ": the UCBlock written and read back is not the same" );
  // the nodes are written carrier by carrier: the heat, which has a
  // generator with no node, in its group, the gas, read with no node of
  // its own (all at its only node), nowhere, and read in two dimensions,
  // with the -1 of the peaker, in its group
  check( ( wg.getVar( "GeneratorNode" ).getDimCount() == 1 ) &&
	 ( ! wg.getGroup( "Carrier_1" ).getVar( "GeneratorNode" ).isNull() )
	 && ( wg.getGroup( "Carrier_2" ).getVar( "GeneratorNode" ).isNull() ==
	      per_carrier ) ,
	 what + ": the nodes of the generators are not written carrier by "
	 "carrier" );
  delete uc2;
  delete uc;
  }

 // the pollutant zones of the units without a node on the electricity
 {
  auto g = write_UC_carriers( false , true );
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  check( uc && ( uc->get_generator_pollutant_zone( 0 , 0 ) == 0 ) &&
	 ( uc->get_generator_pollutant_zone( 0 , 1 ) == 1 ) &&
	 ( uc->get_generator_pollutant_zone( 0 , 2 ) == 1 ) &&
	 ( uc->get_generator_pollutant_zone( 0 , 3 ) == 0 ) ,
	 "carriers: the pollutant zones are not those of the first carrier "
	 "of each unit" );
  delete uc;
  }

 // the type of each carrier c > 0 in its group as "CarrierType", the names
 // of the constants of UnitBlock standing for their values, without
 // CarrierName, the carrier 0 being then the electricity
 auto put_types = []( netCDF::NcGroup & g , const std::string & heat ,
		      const std::string & gas ) {
  auto gg = g.getGroup( "Carrier_2" );
  if( gg.isNull() )
   gg = g.addGroup( "Carrier_2" );
  auto hg = g.getGroup( "Carrier_1" );
  ::serialize( hg , "CarrierType" , netCDF::NcString() , heat );
  ::serialize( gg , "CarrierType" , netCDF::NcString() , gas );
  };
 {
  auto g = write_UC_carriers( true );
  g.getVar( "CarrierName" ).rename( "CarrierNames" );
  put_types( g , "kHeat" , "gas" );
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  check( uc && ( uc->get_number_carriers() == 3 ) &&
	 ( uc->get_carrier_name( 0 ) == UnitBlock::kElectricity ) &&
	 ( uc->get_carrier_name( 1 ) == UnitBlock::kHeat ) &&
	 ( uc->get_carrier_index( "gas" ) == 2 ) &&
	 ( uc->get_number_nodes( 1 ) == 2 ) ,
	 "carriers: the CarrierType of the groups are not read" );
  if( uc && ( ! sname.empty() ) ) {
   SimpleConfiguration< int > wf( 0 );
   uc->generate_abstract_variables( & wf );
   uc->generate_abstract_constraints();
   uc->generate_objective();
   check( close( solve( uc ) , 3143.75 ) , "carriers: with CarrierType "
	  "the optimum is not 3143.75" );
   }
  delete uc;

  // with both, the same names are accepted
  auto g2 = write_UC_carriers( false );
  put_types( g2 , "heat" , "kGas" );
  uc = dynamic_cast< UCBlock * >( Block::new_Block( g2 ) );
  check( uc && ( uc->get_carrier_name( 2 ) == UnitBlock::kGas ) ,
	 "carriers: CarrierType equal to CarrierName is not read" );
  delete uc;
  }

 // a network with no unit, whose GeneratorNode has nothing to say and is
 // not there, is read
 {
  auto g = new_group( "UCnounits" );
  g.putAtt( "type" , "UCBlock" );
  auto TH = g.addDim( "TimeHorizon" , 1 );
  g.addDim( "NumberUnits" , 0 );
  auto NN = g.addDim( "NumberNodes" , 2 );
  auto NL = g.addDim( "NumberLines" , 1 );
  std::vector< unsigned int > start{ 0 } , end{ 1 };
  g.addVar( "StartLine" , netCDF::NcUint() , NL ).putVar( start.data() );
  g.addVar( "EndLine" , netCDF::NcUint() , NL ).putVar( end.data() );
  put( g , "MaxPowerFlow" , NL , { 10 } );
  put( g , "MinPowerFlow" , NL , { -10 } );
  put( g , "ActivePowerDemand" , { NN , TH } , { 0 , 0 } );
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  check( uc && ( uc->get_number_nodes() == 2 ) , "carriers: a network "
	 "with no unit and no GeneratorNode is not read" );
  delete uc;
  }

 // what cannot be read
 auto refused = []( const std::function< void( netCDF::NcGroup & ) > & spoil ,
		    bool net , const std::string & what ,
		    bool per_carrier = false ) {
  auto g = write_UC_carriers( net , false , false , per_carrier );
  spoil( g );
  // new_Block() gives nullptr when the reading throws
  bool thrown = false;
  try {
   auto b = Block::new_Block( g );
   thrown = ! b;
   delete b;
   }
  catch( const std::exception & ) {
   thrown = true;
   }
  check( thrown , "carriers: " + what + " is not refused" );
  };

 refused( []( netCDF::NcGroup & g ) {
  g.getVar( "CarrierName" ).rename( "CarrierNames" );
  } , false , "NumberCarriers without CarrierName" );

 refused( [ & ]( netCDF::NcGroup & g ) {
  put_types( g , "gas" , "heat" );
  } , false , "a CarrierType other than CarrierName" );

 refused( [ & ]( netCDF::NcGroup & g ) {
  g.getVar( "CarrierName" ).rename( "CarrierNames" );
  put_types( g , "kElectricity" , "gas" );
  } , false , "the electricity as CarrierType of Carrier_1" );

 refused( [ & ]( netCDF::NcGroup & g ) {
  g.getVar( "CarrierName" ).rename( "CarrierNames" );
  auto hg = g.getGroup( "Carrier_1" );
  ::serialize( hg , "CarrierType" , netCDF::NcString() ,
	       std::string( "heat" ) );
  } , false , "a carrier with neither CarrierType nor CarrierName" );

 refused( []( netCDF::NcGroup & g ) {
  g.getVar( "GeneratorNode" ).rename( "GeneratorNodes" );
  std::vector< unsigned int > nodes{ 0 , 0 , 0 , 0 };
  g.addVar( "GeneratorNode" , netCDF::NcUint() ,
	    g.getDim( "NumberGenerators" ) ).putVar( nodes.data() );
  } , true , "GeneratorNode in one dimension with two heat nodes" );

 refused( []( netCDF::NcGroup & g ) {
  std::vector< unsigned int > nodes{ 0 , 0 , 0 , 0 };
  g.getGroup( "Carrier_1" ).addVar( "GeneratorNode" , netCDF::NcUint() ,
				    g.getDim( "NumberGenerators" ) ).putVar(
							      nodes.data() );
  } , true , "GeneratorNode in two dimensions and in Carrier_1" );

 refused( []( netCDF::NcGroup & g ) {
  std::vector< unsigned int > nodes{ 0 , 2 , 0 , 0 };
  g.getGroup( "Carrier_1" ).getVar( "GeneratorNode" ).putVar(
							      nodes.data() );
  } , true , "a node of Carrier_1 that is not there" , true );

 // the lines of the heat cannot be those of the electricity: the dimension
 // is looked for in the group of the carrier alone
 refused( []( netCDF::NcGroup & g ) {
  g.addDim( "NumberLines" , 1 );
  g.getGroup( "Carrier_1" ).getDim( "NumberLines" ).rename( "Lines" );
  } , true , "a heat network whose NumberLines is only in the UCBlock" );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- THE COPY OF A UCBlock --------------------------*/
/*--------------------------------------------------------------------------*/
/* The R3 Block with r3bc == nullptr of the UCBlock, of its UnitBlock and of
 * its NetworkBlock is the copy, of the same class and with the same data:
 * those of the UCBlock with one unit of each kind, the copy of the UCBlock
 * in a base given, and that of the carriers after set_energy_demand() has
 * changed the demand of the heat, whose optimum is that of the original,
 * 2600, and whose solution goes back and forth by map_back_solution() and
 * map_forward_solution(). A base of another class is refused, and any
 * other r3bc is Block::get_R3_Block(), which gives nothing for a unit. */

static void test_R3_copy( void )
{
 auto uc = dynamic_cast< UCBlock * >( Block::new_Block( write_UC_units() ) );
 check( uc , "copy: the UCBlock is not read" );
 if( ! uc )
  return;

 auto copy = dynamic_cast< UCBlock * >( uc->get_R3_Block() );
 check( copy && ( copy->get_number_units() == 5 ) &&
	( copy->get_number_nodes() == 2 ) &&
	( copy->get_number_networks() == 2 ) &&
	( copy->get_generator_node() == uc->get_generator_node() ) ,
	"copy: the copy of the UCBlock is not the same" );
 for( Index i = 0 ; copy && ( i < 5 ) ; ++i ) {
  auto ub = uc->get_unit_block( i );
  std::unique_ptr< Block > cub( ub->get_R3_Block( nullptr , nullptr ,
						  copy ) );
  check( cub && ( typeid( * cub ) == typeid( * ub ) ) &&
	 ( typeid( * copy->get_unit_block( i ) ) == typeid( * ub ) ) &&
	 ( static_cast< UnitBlock * >( cub.get() )->get_time_horizon() ==
	   2 ) && ( cub->get_f_Block() == copy ) ,
	 "copy: the copy of the unit " + std::to_string( i ) + ", a " +
	 ub->classname() + ", is not the same" );
  }
 for( Index n = 0 ; n < 2 ; ++n ) {
  auto nb = uc->get_network_block( n );
  std::unique_ptr< Block > cnb( nb->get_R3_Block() );
  check( cnb && ( typeid( * cnb ) == typeid( * nb ) ) &&
	 ( static_cast< NetworkBlock * >( cnb.get() )->get_number_nodes() ==
	   2 ) , "copy: the copy of the NetworkBlock " + std::to_string( n ) +
	 " is not the same" );
  }
 delete copy;

 // in a base given, and with a base of another class
 auto base = new UCBlock;
 check( ( uc->get_R3_Block( nullptr , base ) == base ) &&
	( base->get_number_units() == 5 ) ,
	"copy: the copy in a base is not the same" );
 delete base;
 bool thrown = false;
 IntermittentUnitBlock wrong;
 try {
  uc->get_unit_block( 0 )->get_R3_Block( nullptr , & wrong );
  }
 catch( const std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "copy: a base of another class is not refused" );

 // any other r3bc is that of Block
 SimpleConfiguration< int > r3bc( 0 );
 check( uc->get_unit_block( 3 )->get_R3_Block( & r3bc ) == nullptr ,
	"copy: an r3bc other than nullptr gives a copy of the unit" );
 delete uc;

 const auto sname = milp_solver();
 if( sname.empty() )
  return;

 // the optimum of b, whose abstract representation is there, with its
 // solution in its Variable
 auto solve = [ & ]( UCBlock * b ) -> double {
  auto slv = new_DP( sname );
  b->register_Solver( slv );
  double v = std::nan( "" );
  if( slv->compute() == Solver::kOK ) {
   slv->get_var_solution();
   v = slv->get_var_value();
   }
  b->unregister_Solver( slv , true );
  return( v );
  };
 auto power = []( UCBlock * b , Index u ) {
  return( b->get_unit_block( u )->get_active_power( 0 )[ 0 ].get_value() );
  };

 uc = dynamic_cast< UCBlock * >( Block::new_Block( write_UC_carriers( true
									) ) );
 check( uc , "copy: the UCBlock of the carriers is not read" );
 if( ! uc )
  return;
 generate_all( uc );
 std::vector< double > d{ 25 };
 uc->set_energy_demand( Block::MF_dbl_sp( d ) , Block::Subset{ 4 } , true );
 copy = dynamic_cast< UCBlock * >( uc->get_R3_Block() );
 if( copy )
  generate_all( copy );
 check( copy && close( solve( copy ) , 2600 ) , "copy: the optimum of the "
	"copy of the carriers is not 2600" );
 if( copy ) {
  for( Index u = 0 ; u < 4 ; ++u )
   uc->get_unit_block( u )->get_active_power( 0 )[ 0 ].set_value( -1 );
  uc->map_back_solution( copy );
  bool same = true;
  for( Index u = 0 ; u < 4 ; ++u )
   same = same && close( power( uc , u ) , power( copy , u ) );
  check( same , "copy: map_back_solution() does not give the solution of "
	 "the copy" );

  for( Index u = 0 ; u < 4 ; ++u )
   copy->get_unit_block( u )->get_active_power( 0 )[ 0 ].set_value( -1 );
  uc->map_forward_solution( copy );
  same = true;
  for( Index u = 0 ; u < 4 ; ++u )
   same = same && close( power( uc , u ) , power( copy , u ) );
  check( same , "copy: map_forward_solution() does not give the solution "
	 "to the copy" );
  }
 check( close( solve( uc ) , 2600 ) , "copy: the optimum of the carriers "
	"is not 2600" );
 delete copy;
 delete uc;
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------- THERMAL UNIT: DATA AND 3BIN EDGE CASES ---------------*/
/*--------------------------------------------------------------------------*/
/* A ThermalUnitBlock written from per-instant vectors, so that the data
 * that TUData keeps constant (or always writes, as the ramps) can change
 * with the instant or be left out; names and vectors are written as they
 * are, over "NumberIntervals" = T. */

static ThermalUnitBlock * new_TU_vec(
 Index T , const std::vector< std::pair< std::string ,
                                         std::vector< double > > > & vecs ,
 int initUD , double initP , unsigned int minUp , unsigned int minDown )
{
 auto g = new_group( "TUv" , true );
 g.putAtt( "type" , "ThermalUnitBlock" );
 g.addDim( "TimeHorizon" , T );
 auto NI = g.addDim( "NumberIntervals" , T );
 for( const auto & nv : vecs )
  put( g , nv.first , NI , nv.second );
 if( initUD > 0 )
  put( g , "InitialPower" , initP );
 put_int( g , "InitUpDownTime" , initUD );
 put_uint( g , "MinUpTime" , minUp );
 put_uint( g , "MinDownTime" , minDown );
 auto tub = dynamic_cast< ThermalUnitBlock * >( Block::new_Block( g ) );
 if( ! tub )
  throw( std::logic_error( "new_TU_vec: no ThermalUnitBlock built" ) );
 return( tub );
 }

/*--------------------------------------------------------------------------*/
/// the unit with the abstract representation of the formulation wf

static void generate_all_wf( Block * b , int wf )
{
 SimpleConfiguration< int > f( wf );
 b->generate_abstract_variables( & f );
 b->generate_abstract_constraints();
 b->generate_objective();
 }

/*--------------------------------------------------------------------------*/
/* The maximum power rows of the 3bin formulation: a horizon of one instant
 * with the minimum up time 1 or 2 and the commitment free at 0, and a unit
 * held off for the whole horizon (init_t == T) with the minimum up time 1,
 * the cases in which the rows were counted wrong or read past the end; the
 * DP Solvers write their schedule in the Variable, which has to satisfy
 * the rows. Then a start-up at 0 with the minimum up time 1 and no ramp,
 * whose power has to be capped by the start-up limit as in the T
 * formulation and in the DP Solvers. */

static void test_thermal_3bin_max_power( void )
{
 // one instant, on since long at 5, can shut down at 0
 for( unsigned int up : { 1u , 2u } ) {
  TUData d;
  d.minP = 1;
  d.maxP = d.su = d.sd = d.ru = d.rd = 10;
  d.initUD = 5;
  d.initP = 5;
  d.minUp = up;
  d.lin = { -1 };
  const auto what = "3bin, T = 1, MinUpTime " + std::to_string( up );
  auto tub = new_TU( d );
  try {
   generate_all_wf( tub , ThermalUnitBlock::tbinForm );
   check_all_DP( tub , brute_force( d , { -1 } ) , what );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  delete tub;
  }

 // off for 1 instant, MinDownTime 5: init_t = min( 4 , T ) = T = 2
 {
  TUData d;
  d.T = 2;
  d.minP = 1;
  d.maxP = d.su = d.sd = d.ru = d.rd = 10;
  d.initUD = -1;
  d.minDown = 5;
  d.lin = { -1 , -1 };
  const std::string what = "3bin, init_t == T";
  auto tub = new_TU( d );
  try {
   generate_all_wf( tub , ThermalUnitBlock::tbinForm );
   check_all_DP( tub , brute_force( d , { 0 , 0 } ) , what );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  delete tub;
  }

 // off since long, MinUpTime 1, StartUpLimit 5 < MaxPower 10, no ramp: a
 // start-up at 0 at full power is not feasible, in 3bin as in T
 for( int wf : { int( ThermalUnitBlock::tbinForm ) ,
                 int( ThermalUnitBlock::TForm ) } ) {
  const auto what = "start-up at 0 above StartUpLimit, wf " +
                    std::to_string( wf );
  auto tub = new_TU_vec( 2 , { { "MinPower" , { 1 , 1 } } ,
                               { "MaxPower" , { 10 , 10 } } ,
                               { "StartUpLimit" , { 5 , 5 } } ,
                               { "ShutDownLimit" , { 10 , 10 } } ,
                               { "LinearTerm" , { -1 , -1 } } } ,
                         -5 , 0 , 1 , 1 );
  generate_all_wf( tub , wf );
  auto u = tub->get_commitment( 0 );
  auto p = tub->get_active_power( 0 );
  auto v = tub->get_start_up();
  auto w = tub->get_shut_down();
  // on at 0 and 1, started at 0 at 10
  u[ 0 ].set_value( 1 );  u[ 1 ].set_value( 1 );
  v[ 0 ].set_value( 1 );  v[ 1 ].set_value( 0 );
  w[ 0 ].set_value( 0 );  w[ 1 ].set_value( 0 );
  p[ 0 ].set_value( 10 );  p[ 1 ].set_value( 10 );
  SimpleConfiguration< double > tol( 1e-7 );
  check( ! tub->is_feasible( true , & tol ) ,
         what + ": p_0 = 10 > StartUpLimit[ 0 ] = 5 is feasible" );
  // at the start-up limit it is
  p[ 0 ].set_value( 5 );
  check( tub->is_feasible( true , & tol ) ,
         what + ": p_0 = 5 = StartUpLimit[ 0 ] is not feasible" );
  // the optimum: 5 at 0 and 10 at 1, i.e. -15, in the DP Solvers as well
  TUData d;
  d.T = 2;
  d.minP = 1;
  d.maxP = d.sd = d.ru = d.rd = 10;
  d.su = 5;
  d.initUD = -5;
  d.lin = { -1 , -1 };
  check( close( brute_force( d , { -1 , -1 } ) , -15 ) ,
         what + ": the brute force gives " +
         str( brute_force( d , { -1 , -1 } ) ) );
  check_all_DP( tub , -15 , what );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The checks of the data of a ThermalUnitBlock: an InitialPower below the
 * minimum power of a unit on before the horizon is raised to MinPower[ 0 ]
 * also when the unit is unavailable at 0 (where the operational minimum
 * power is 0), and one above MaxPower[ 0 ] is only warned about; a negative
 * FixedConsumption is rejected, a zero one is not; the check of the
 * initial power against the ramp-down of a unit on before the horizon
 * throws with the name of the method. */

static void test_thermal_data_checks( void )
{
 // InitialPower 0.5 < MinPower 1, available at 0 or not
 for( double av0 : { 1.0 , 0.0 } ) {
  const auto what = "InitialPower below MinPower, Availability[ 0 ] " +
                    str( av0 );
  try {
   auto tub = new_TU_vec( 2 , { { "MinPower" , { 1 , 1 } } ,
                                { "MaxPower" , { 10 , 10 } } ,
                                { "Availability" , { av0 , 1 } } ,
                                { "StartUpLimit" , { av0 , 10 } } ,
                                { "ShutDownLimit" , { av0 , 10 * av0 } } ,
                                { "DeltaRampDown" , { 10 , 10 } } } ,
                          3 , 0.5 , 1 , 1 );
   check( close( tub->get_initial_power() , 1 ) ,
          what + ": InitialPower is " + str( tub->get_initial_power() ) +
          " instead of 1" );
   delete tub;
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 // InitialPower 12 > MaxPower 10: kept, with a warning
 try {
  auto tub = new_TU_vec( 1 , { { "MinPower" , { 1 } } ,
                               { "MaxPower" , { 10 } } } ,
                         3 , 12 , 1 , 1 );
  check( close( tub->get_initial_power() , 12 ) ,
         "InitialPower above MaxPower is changed to " +
         str( tub->get_initial_power() ) );
  delete tub;
  }
 catch( std::exception & e ) {
  check( false , std::string( "InitialPower above MaxPower: throws " ) +
         e.what() );
  }

 // FixedConsumption: -1 is rejected, 0 is not
 for( double fc : { -1.0 , 0.0 } ) {
  bool thrown = false;
  try {
   auto tub = new_TU_vec( 2 , { { "MinPower" , { 1 , 1 } } ,
                                { "MaxPower" , { 10 , 10 } } ,
                                { "FixedConsumption" , { 0 , fc } } } ,
                          -3 , 0 , 1 , 1 );
   delete tub;
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown == ( fc < 0 ) ,
         "FixedConsumption " + str( fc ) + ( thrown ? " is" : " is not" ) +
         " rejected" );
  }

 // on before at 10 = MaxPower, half available at 0 (operational maximum 5),
 // DeltaRampDown 2: 10 - 2 > 5, which generate_abstract_constraints() rejects
 {
  auto tub = new_TU_vec( 2 , { { "MinPower" , { 1 , 1 } } ,
                               { "MaxPower" , { 10 , 10 } } ,
                               { "Availability" , { 0.5 , 1 } } ,
                               { "StartUpLimit" , { 5 , 10 } } ,
                               { "ShutDownLimit" , { 5 , 5 } } ,
                               { "DeltaRampDown" , { 2 , 2 } } } ,
                         3 , 10 , 1 , 1 );
  std::string msg;
  try {
   generate_all_wf( tub , ThermalUnitBlock::TForm );
   }
  catch( std::logic_error & e ) {
   msg = e.what();
   }
  const std::string who = "ThermalUnitBlock::generate_abstract_constraints";
  check( msg.compare( 0 , who.size() , who ) == 0 ,
         "infeasible initial ramp-down: the message is \"" + msg + "\"" );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The DP formulation caps the power of a run of one instant by the smaller
 * of the start-up and of the shut-down limit, as the other formulations and
 * the DP Solvers do: a unit off since long, on at 0 only, StartUpLimit 10
 * and ShutDownLimit 3, cannot produce more than 3 at 0. The schedule is
 * written in every Variable of the formulation, the run being the interval
 * ( h , k ) = ( 1 , 1 ) of the state-space graph. */

static void test_thermal_DP_one_instant_run( void )
{
 const std::string what = "DP formulation, run of one instant";
 auto tub = new_TU_vec( 2 , { { "MinPower" , { 1 , 1 } } ,
                              { "MaxPower" , { 10 , 10 } } ,
                              { "StartUpLimit" , { 10 , 10 } } ,
                              { "ShutDownLimit" , { 3 , 3 } } ,
                              { "LinearTerm" , { -1 , 20 } } } ,
                        -5 , 0 , 1 , 1 );
 generate_all_wf( tub , ThermalUnitBlock::DPForm );

 auto u = tub->get_commitment( 0 );
 auto p = tub->get_active_power( 0 );
 auto v = tub->get_start_up();
 auto w = tub->get_shut_down();
 auto yp = tub->get_static_variable_v< ColVariable >( "y_plus_thermal" );
 auto ym = tub->get_static_variable_v< ColVariable >( "y_minus_thermal" );
 auto phk = tub->get_static_variable_v< ColVariable >( "p_h_k_thermal" );
 const auto & Y = tub->get_Y_plus();
 if( ( ! yp ) || ( ! ym ) || ( ! phk ) || ( ym->size() != 5 ) ) {
  check( false , what + ": unexpected Variable of the DP formulation" );
  delete tub;
  return;
  }

 // on at 0 only: started at 0, shut down at 1
 u[ 0 ].set_value( 1 );  u[ 1 ].set_value( 0 );
 v[ 0 ].set_value( 1 );  v[ 1 ].set_value( 0 );
 w[ 0 ].set_value( 0 );  w[ 1 ].set_value( 1 );
 p[ 1 ].set_value( 0 );
 for( auto & y : *yp ) y.set_value( 0 );
 for( auto & y : *ym ) y.set_value( 0 );
 for( auto & q : *phk ) q.set_value( 0 );
 // the arcs: y^-( 0 , 1 ) (off until the start at 0), y^+( 1 , 1 ), and
 // y^-( 1 , 3 ) (off from the shut-down at 1 to the end), in the order in
 // which generate_abstract_variables() makes them, ( 0 , 1 ) , ( 0 , 2 ) ,
 // ( 0 , 3 ) , ( 1 , 3 ) , ( 2 , 3 )
 ( *ym )[ 0 ].set_value( 1 );
 ( *ym )[ 3 ].set_value( 1 );
 // p^{hk}_t are made interval by interval, instant by instant
 ColVariable * p11 = nullptr;
 for( Index i = 0 , j = 0 ; i < Y.size() ; ++i )
  for( Index t = 0 ; t < 2 ; ++t )
   if( ( Y[ i ].first <= t + 1 ) && ( t + 1 <= Y[ i ].second ) ) {
    if( ( Y[ i ].first == 1 ) && ( Y[ i ].second == 1 ) ) {
     ( *yp )[ i ].set_value( 1 );
     p11 = & ( *phk )[ j ];
     }
    ++j;
    }
 if( ! p11 ) {
  check( false , what + ": no run ( 1 , 1 )" );
  delete tub;
  return;
  }

 SimpleConfiguration< double > tol( 1e-7 );
 for( double p0 : { 10.0 , 3.0 } ) {
  p[ 0 ].set_value( p0 );
  p11->set_value( p0 );
  check( tub->is_feasible( true , & tol ) == ( p0 <= 3 ) ,
         what + ": p_0 = " + str( p0 ) + ( p0 <= 3 ? " is not" : " is" ) +
         " feasible" );
  }

 delete tub;

 // the optimum, -3 (staying on at 1 costs at least 20), in the DP Solvers
 // as well, on a twin unit with no abstract representation, since the
 // Solution of a DP Solver does not set the Variable of the DP formulation
 tub = new_TU_vec( 2 , { { "MinPower" , { 1 , 1 } } ,
                         { "MaxPower" , { 10 , 10 } } ,
                         { "StartUpLimit" , { 10 , 10 } } ,
                         { "ShutDownLimit" , { 3 , 3 } } ,
                         { "LinearTerm" , { -1 , 20 } } } ,
                   -5 , 0 , 1 , 1 );
 check_all_DP( tub , -3 , what );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* The initial power changed after the abstract representation is
 * generated: in every formulation the rows that contain it follow (in the
 * SUSD one some of them appear or disappear), and the schedule of the DP
 * Solvers (which read the new value) satisfies them and costs what a fresh
 * load of the unit with the new value costs, both when the initial power
 * goes down (ramp-down binding, the unit forced on) and up (ramp-up
 * binding); the initial up/down time cannot change after the generation,
 * and the change is refused with std::logic_error. Then the same changes,
 * and that of the initial up/down time, before the generation: the SUSD
 * formulation, whose number of ramp rows from the initial power depends on
 * both, has then as many rows as a fresh load. */

static void test_thermal_initial_power_change( void )
{
 for( double lin : { -1.0 , 1.0 } )
  for( double ip : { 20.0 , 90.0 } )
   for( int wf = 0 ; wf < 7 ; ++wf ) {
    TUData d;
    d.T = 4;
    d.minP = 10;
    d.maxP = d.su = d.sd = 100;
    d.ru = d.rd = 15;
    d.initUD = 3;
    d.initP = 50;
    d.minUp = lin > 0 ? 10 : 1;  // forced on with a positive price
    d.lin = std::vector< double >( d.T , lin );
    const auto what = "InitialPower 50 -> " + str( ip ) + ", price " +
                      str( lin ) + ", wf " + std::to_string( wf );
    auto tub = new_TU( d );
    generate_all_wf( tub , wf );
    std::vector< double > val = { ip };
    try {
     tub->set_initial_power( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
     }
    catch( std::exception & e ) {
     check( false , what + ": throws " + e.what() );
     delete tub;
     continue;
     }
    d.initP = ip;
    check_all_DP( tub , brute_force( d , std::vector< int >( d.T , -1 ) ) ,
                  what );
    delete tub;
    }

 // the initial up/down time cannot change after the generation
 {
  TUData d;
  d.T = 4;
  d.minP = 10;
  d.maxP = d.su = d.sd = 100;
  d.ru = d.rd = 15;
  d.initUD = 3;
  d.initP = 50;
  auto tub = new_TU( d );
  generate_all_wf( tub , ThermalUnitBlock::ptForm );
  std::vector< int > ud = { -2 };
  bool thrown = false;
  try {
   tub->set_init_updown_time( Block::MF_int_sp( ud ) , Range( 0 , 1 ) );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown && ( tub->get_init_up_down_time() == 3 ) ,
         "InitUpDownTime after the generation: " +
         std::string( thrown ? "refused" : "accepted" ) + ", now " +
         std::to_string( tub->get_init_up_down_time() ) );
  delete tub;
  }

 // before the generation, SUSD: as many ramp rows as a fresh load (the
 // rows of the ramps of several steps are dynamic)
 auto rows = []( ThermalUnitBlock * b , const std::string & n ) -> Index {
  auto v = b->get_static_constraint_v< FRowConstraint >( n );
  auto l = b->get_dynamic_constraint< FRowConstraint >( n );
  return( ( v ? v->size() : 0 ) + ( l ? l->size() : 0 ) );
  };
 for( int c = 0 ; c < 3 ; ++c ) {
  TUData d;
  d.T = 6;
  d.minP = 10;
  d.maxP = d.su = d.sd = 100;
  d.ru = d.rd = 15;
  d.initUD = c == 0 ? -1 : 3;
  d.initP = c == 1 ? 20 : 90;
  auto tub = new_TU( d );
  std::string what;
  if( c == 0 ) {  // off -> on before the horizon
   std::vector< int > ud = { 3 };
   tub->set_init_updown_time( Block::MF_int_sp( ud ) , Range( 0 , 1 ) );
   std::vector< double > val = { 50 };
   tub->set_initial_power( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
   d.initUD = 3;
   d.initP = 50;
   what = "SUSD, InitUpDownTime -1 -> 3 before the generation";
   }
  else {
   std::vector< double > val = { c == 1 ? 90.0 : 20.0 };
   tub->set_initial_power( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
   d.initP = val[ 0 ];
   what = "SUSD, InitialPower " + str( c == 1 ? 20 : 90 ) + " -> " +
          str( val[ 0 ] ) + " before the generation";
   }
  generate_all_wf( tub , ThermalUnitBlock::SUSDForm );
  auto fresh = new_TU( d );
  generate_all_wf( fresh , ThermalUnitBlock::SUSDForm );
  for( const std::string n : { "RampUp_Const_Thermal" ,
                               "RampDown_Const_Thermal" ,
                               "RampUp_SUSD_Const_Thermal" ,
                               "RampDown_SUSD_Const_Thermal" } )
   check( rows( tub , n ) == rows( fresh , n ) ,
          what + ": " + std::to_string( rows( tub , n ) ) + " rows of " + n +
          " instead of " + std::to_string( rows( fresh , n ) ) );
  delete fresh;
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/*---------------- NUCLEAR: BANDS AT THE END OF THE HORIZON ----------------*/
/*--------------------------------------------------------------------------*/
/* A NuclearUnitBlock whose output is split into the bands [ 10 , 20 ],
 * [ 20 , 40 ] and [ 40 , 50 ], whose modulations may last 2 instants and
 * move the output by the full ramp 5, while a stable output does not move.
 * A modulation that the horizon cuts does not land, and its steps keep the
 * output in the band of origin, but it still leaves that band towards an
 * adjacent one: none starts
 * upwards from the top band, nor downwards from the bottom one, not even at
 * the last instant of the horizon or at the first one. The schedules that
 * do are written in the Variable, which then have to violate the rows of
 * the bands, while the mirror schedules, which move towards the inside of
 * the range, have to satisfy all of them; the dynamic programming Solver,
 * which never starts such a modulation, has to find the value of the unit
 * that keeps its output, whose schedule has to satisfy the rows as well.
 *
 * The test needs nothing but the core SMS++ (no MILP Solver): the rows are
 * checked on given points. */

/// the nuclear unit of test_nuclear_band_horizon(), initial power initP and
/// linear cost lin, over the horizon lin.size()

static NuclearUnitBlock * new_band_NU( const TUData & d , unsigned int L ,
				       const std::vector< double > & bands )
{
 auto g = new_group( "NU_bands" , true );
 write_TU( g , d );
 put_uint( g , "MaxModulationLength" , L );
 auto nb = g.addDim( "NumberPowerBands" , 2 );
 put( g , "PowerBands" , nb , bands );

 auto nub = dynamic_cast< NuclearUnitBlock * >( Block::new_Block( g ) );
 if( ! nub )
  throw( std::logic_error( "new_band_NU: the NuclearUnitBlock was not "
			   "built" ) );
 return( nub );
 }

static NuclearUnitBlock * new_banded_NU( double initP ,
					 const std::vector< double > & lin )
{
 TUData d;
 d.nuclear = true;
 d.T = lin.size();
 d.minP = 10;
 d.maxP = 50;
 d.ru = d.rd = 5;
 d.su = d.sd = 10;       // a unit above 10 cannot shut down
 d.initUD = 10;
 d.initP = initP;
 d.modT = 2;
 d.initMod = 2;          // free to modulate at 0
 d.mru = d.mrd = 0;      // a stable output does not move
 d.lin = lin;
 return( new_band_NU( d , 2 , { 20 , 40 } ) );
 }

/*--------------------------------------------------------------------------*/
/// writes the schedule ( p , m , d ), the unit being always on, in the
/// Variable of the unit, derives the others, and checks the rows

static bool banded_feasible( NuclearUnitBlock * nub ,
			     const std::vector< double > & p ,
			     const std::vector< double > & m ,
			     const std::vector< double > & d )
{
 auto P = nub->get_active_power( 0 );
 auto U = nub->get_commitment( 0 );
 auto M = nub->get_modulation();
 auto D = nub->get_modulation_down();
 if( ( ! P ) || ( ! U ) || ( ! M ) || ( ! D ) )
  throw( std::logic_error( "banded_feasible: Variable missing" ) );
 for( Index t = 0 ; t < p.size() ; ++t ) {
  P[ t ].set_value( p[ t ] );
  U[ t ].set_value( 1 );
  M[ t ].set_value( m[ t ] );
  D[ t ].set_value( d[ t ] );
  }
 nub->set_solution();
 SimpleConfiguration< double > tol( 1e-7 );
 return( nub->is_feasible( true , & tol ) );
 }

/*--------------------------------------------------------------------------*/
/* The band of an output that a MILP solver leaves below the minimum power
 * within its integrality tolerance, u_t = 1 - 3e-6 and p_t = 10 u_t, is the
 * lowest one: NuclearUnitBlock::set_solution() gives every on instant its
 * band. */

static void test_nuclear_band_tolerance( void )
{
 auto nub = new_banded_NU( 10 , { 0 , 0 , 0 } );
 generate_all( nub );
 banded_feasible( nub , { 10 , 10 * ( 1 - 3e-6 ) , 10 } , { 0 , 0 , 0 } ,
                  { 0 , 0 , 0 } );
 auto b = nub->get_band();
 const Index T = nub->get_time_horizon();
 bool one = b;
 for( Index t = 0 ; one && ( t < T ) ; ++t )
  one = ( b[ t ].get_value() + b[ T + t ].get_value() +
          b[ 2 * T + t ].get_value() == 1 ) && ( b[ t ].get_value() == 1 );
 check( one , "nuclear bands: an output below the minimum power within the "
        "integrality tolerance gets no band" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/

static void test_nuclear_band_horizon( void )
{
 // stable in the top band, a price at the last instant: going up by the
 // full ramp at 2 is a modulation out of the top band that the horizon
 // cuts (it stays in the top band, hence only the rows on the extreme
 // bands exclude it); going down by the full ramp, cut as well, is valid
 // as long as the output stays in the top band (from 46), and from 41 the
 // same step is the last one of a modulation that lands in the band below
 auto nub = new_banded_NU( 41 , { 0 , 0 , -10 } );
 generate_all( nub );
 check( ! banded_feasible( nub , { 41 , 41 , 46 } , { 0 , 0 , 1 } ,
			   { 0 , 0 , 0 } ) ,
	"nuclear bands: a step up out of the top band cut by the horizon is "
	"feasible" );
 check( banded_feasible( nub , { 41 , 41 , 36 } , { 0 , 0 , 1 } ,
			 { 0 , 0 , 1 } ) ,
	"nuclear bands: a full step down from the top band into the one below "
	"at the last instant is infeasible" );
 delete nub;
 nub = new_banded_NU( 46 , { 0 , 0 , -10 } );
 generate_all( nub );
 check( banded_feasible( nub , { 46 , 46 , 41 } , { 0 , 0 , 1 } ,
			 { 0 , 0 , 1 } ) ,
	"nuclear bands: a step down from the top band cut by the horizon is "
	"infeasible" );
 delete nub;
 // a modulation down to the breakpoint 40 at 0, which lands in the
 // intermediate band, and one up to 45 at 2: -450 (the MILP without the
 // rows on the extreme bands gets -460, going up from 41 at 2)
 nub = new_banded_NU( 41 , { 0 , 0 , -10 } );
 generate_all( nub );
 check_all_DP( nub , -450 , "nuclear bands, top at the end" );
 delete nub;

 // the mirror: stable in the bottom band, a cost at the last instant
 nub = new_banded_NU( 15 , { 0 , 0 , 10 } );
 generate_all( nub );
 check( ! banded_feasible( nub , { 15 , 15 , 10 } , { 0 , 0 , 1 } ,
			   { 0 , 0 , 1 } ) ,
	"nuclear bands: a step down out of the bottom band cut by the "
	"horizon is feasible" );
 check( banded_feasible( nub , { 15 , 15 , 20 } , { 0 , 0 , 1 } ,
			 { 0 , 0 , 0 } ) ,
	"nuclear bands: a step up from the bottom band cut by the horizon "
	"is infeasible" );
 delete nub;
 // the output cannot leave 15 downwards, nor shut down from above 10: 150
 // (the MILP without the rows gets 100)
 nub = new_banded_NU( 15 , { 0 , 0 , 10 } );
 generate_all( nub );
 check_all_DP( nub , 150 , "nuclear bands, bottom at the end" );
 delete nub;

 // a horizon of one instant, shorter than the longest modulation: the
 // band of the instant before is the band of the initial power, and the
 // modulation that starts at 0 is cut by the horizon
 nub = new_banded_NU( 41 , { -10 } );
 generate_all( nub );
 check( ! banded_feasible( nub , { 46 } , { 1 } , { 0 } ) ,
	"nuclear bands: a step up out of the top band at 0 is feasible" );
 check( banded_feasible( nub , { 36 } , { 1 } , { 1 } ) ,
	"nuclear bands: a full step down at 0 from the top band into the one "
	"below is infeasible" );
 delete nub;
 nub = new_banded_NU( 46 , { -10 } );
 generate_all( nub );
 check( banded_feasible( nub , { 41 } , { 1 } , { 1 } ) ,
	"nuclear bands: a step down from the top band at 0, cut by the "
	"horizon, is infeasible" );
 delete nub;
 nub = new_banded_NU( 41 , { -10 } );
 generate_all( nub );
 check_all_DP( nub , -410 , "nuclear bands, top at 0" );
 delete nub;

 nub = new_banded_NU( 15 , { 10 } );
 generate_all( nub );
 check( ! banded_feasible( nub , { 10 } , { 1 } , { 1 } ) ,
	"nuclear bands: a step down out of the bottom band at 0 is "
	"feasible" );
 check( banded_feasible( nub , { 20 } , { 1 } , { 0 } ) ,
	"nuclear bands: a step up from the bottom band at 0, cut by the "
	"horizon, is infeasible" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The initial power of a banded NuclearUnitBlock changed after its abstract
 * representation is generated (T formulation): within the band of the
 * initial power the rows are updated, and the unit has to be the one a
 * fresh load gives (the dynamic programming Solver and the rows, which
 * check_DP() checks on its schedule); towards another band the rows of the
 * band at instant 0 cannot be updated, hence set_initial_power() has to
 * throw and leave the initial power as it was. */

static void test_nuclear_band_initial_power( void )
{
 // 41 -> 45, both in the top band [ 40 , 50 ]: the output stays at 45
 auto nub = new_banded_NU( 41 , { 0 , 0 , -10 } );
 generate_all( nub );
 std::vector< double > ip = { 45 };
 bool thrown = false;
 try {
  nub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
  }
 catch( std::logic_error & ) { thrown = true; }
 check( ! thrown , "nuclear bands: set_initial_power() in the same band "
	"throws" );
 check( close( nub->get_initial_power() , 45 ) ,
	"nuclear bands: set_initial_power() in the same band is not applied" );
 check_all_DP( nub , -450 , "nuclear bands, initial power 41 -> 45" );
 delete nub;

 auto fresh = new_banded_NU( 45 , { 0 , 0 , -10 } );
 generate_all( fresh );
 check_all_DP( fresh , -450 , "nuclear bands, initial power 45" );
 delete fresh;

 // 41 -> 30, from the top band to the intermediate one
 nub = new_banded_NU( 41 , { 0 , 0 , -10 } );
 generate_all( nub );
 ip = { 30 };
 thrown = false;
 try {
  nub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
  }
 catch( std::logic_error & ) { thrown = true; }
 check( thrown , "nuclear bands: set_initial_power() to another band does "
	"not throw" );
 check( close( nub->get_initial_power() , 41 ) ,
	"nuclear bands: a failed set_initial_power() changes the initial "
	"power" );
 check_all_DP( nub , -450 , "nuclear bands, failed initial power change" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/*------------------ NUCLEAR: A MODULATION CROSSES ONE BAND ----------------*/
/*--------------------------------------------------------------------------*/
/* The optimum of a banded nuclear unit that is on before the horizon and
 * stays on, over the integer power levels, enumerated from the definition
 * of the operating rules: a stable instant moves the output by at most the
 * stability ramps within its band; a modulation starts from a stable
 * instant with no lockout, the steps that precede its last one move the
 * output by exactly the full ramp and keep it in the band of origin, the
 * last one moves it by at most the full ramp, in the same direction, into
 * the adjacent band, a modulation lasts at most L steps, and after its end
 * no step happens for ModulationTime - 1 instants. A modulation that the
 * horizon cuts is accepted. The band of the initial power is the lowest one
 * that contains it. Exact for linear costs and integer data (no deep
 * decrease, no daily limit, no cost of the downward steps). */

static double brute_force_bands( const TUData & d , unsigned int L ,
				 const std::vector< double > & bands )
{
 const int P0 = int( d.minP ) , P1 = int( d.maxP );
 const int np = P1 - P0 + 1;
 const int lo[ 3 ] = { P0 , int( bands[ 0 ] ) , int( bands[ 1 ] ) };
 const int hi[ 3 ] = { int( bands[ 0 ] ) , int( bands[ 1 ] ) , P1 };
 auto in = [ & ]( int p , int b ) { return( ( p >= lo[ b ] ) &&
					     ( p <= hi[ b ] ) ); };
 const int B = int( d.modT ) - 1;  // the lockout after the end
 // mode 0 stable, with lockout k in { 0 , ... , B }; mode 1 ( 2 ) in the
 // middle of an upward (downward) modulation, with k in { 1 , ... , L - 1 }
 // steps taken; b the band, or the band of origin in mode 1, 2
 const int nk = std::max( B + 1 , int( L ) );
 auto id = [ & ]( int p , int mode , int k , int b ) {
  return( ( ( ( p - P0 ) * 3 + mode ) * nk + k ) * 3 + b ); };
 const int ns = np * 3 * nk * 3;
 std::vector< double > f( ns , INF ) , g( ns );

 const int p_1 = int( d.initP );
 const int b_1 = ( p_1 <= hi[ 0 ] ) ? 0 : ( ( p_1 <= hi[ 1 ] ) ? 1 : 2 );
 const int l_1 = std::max( int( d.modT ) - int( d.initMod ) , 0 );
 f[ id( p_1 , 0 , l_1 , b_1 ) ] = 0;
 const int ru = int( d.ru ) , rd = int( d.rd );
 const int sru = int( std::min( d.ru , d.mru ) );
 const int srd = int( std::min( d.rd , d.mrd ) );

 for( Index t = 0 ; t < d.T ; ++t ) {
  std::fill( g.begin() , g.end() , INF );
  auto cost = [ & ]( int p ) {
   return( at( d.cnst , t ) + at( d.lin , t ) * p ); };
  auto relax = [ & ]( double fq , int p , int mode , int k , int b ) {
   if( ( p < P0 ) || ( p > P1 ) )
    return;
   const double v = fq + cost( p );
   if( v < g[ id( p , mode , k , b ) ] )
    g[ id( p , mode , k , b ) ] = v;
   };
  for( int q = P0 ; q <= P1 ; ++q )
   for( int mode = 0 ; mode < 3 ; ++mode )
    for( int k = 0 ; k < nk ; ++k )
     for( int b = 0 ; b < 3 ; ++b ) {
      const double fq = f[ id( q , mode , k , b ) ];
      if( fq == INF )
       continue;
      if( mode == 0 ) {
       // stable
       for( int p = q - srd ; p <= q + sru ; ++p )
	if( in( p , b ) )
	 relax( fq , p , 0 , std::max( k - 1 , 0 ) , b );
       if( k > 0 )
	continue;
       // a modulation of one step, up or down, landing next door
       if( b < 2 )
	for( int p = q ; p <= q + ru ; ++p )
	 if( in( p , b + 1 ) )
	  relax( fq , p , 0 , B , b + 1 );
       if( b > 0 )
	for( int p = q - rd ; p <= q ; ++p )
	 if( in( p , b - 1 ) )
	  relax( fq , p , 0 , B , b - 1 );
       // the first step of a longer one, staying in the band
       if( L > 1 ) {
	if( ( b < 2 ) && in( q + ru , b ) )
	 relax( fq , q + ru , 1 , 1 , b );
	if( ( b > 0 ) && in( q - rd , b ) )
	 relax( fq , q - rd , 2 , 1 , b );
	}
       continue;
       }
      // in the middle of a modulation: continue, or land next door
      const int dir = ( mode == 1 ) ? 1 : -1;
      const int r = ( mode == 1 ) ? ru : rd;
      if( ( k + 1 < int( L ) ) && in( q + dir * r , b ) )
       relax( fq , q + dir * r , mode , k + 1 , b );
      const int nb = b + dir;
      for( int s = 0 ; s <= r ; ++s )
       if( in( q + dir * s , nb ) )
	relax( fq , q + dir * s , 0 , B , nb );
      }
  std::swap( f , g );
  }

 double best = INF;
 for( auto v : f )
  best = std::min( best , v );
 return( best );
 }

/*--------------------------------------------------------------------------*/
/* A modulation crosses exactly one boundary of its band: the steps before
 * the last one keep the output in the band of origin and the last one lands
 * in the adjacent band. Two cases: (a) the bands [ 230 , 248 ],
 * [ 248 , 432 ], [ 432 , 450 ] with the full ramps 15 down and 30 up, where
 * a modulation out of an extreme band has a single step; (b) the bands
 * [ 200 , 268 ], [ 268 , 382 ], [ 382 , 450 ] with the full ramp 30, halved
 * to [ 100 , 134 ], [ 134 , 191 ], [ 191 , 225 ] and 15 so that the brute
 * force stays small, where a modulation down from 150 is 150 -> 135 and a
 * last step into [ 120 , 134 ], while 150 -> 135 -> 120 -> [ 105 , 120 ],
 * whose second step leaves the band of origin, is not a modulation even if
 * MaxModulationLength allows 3 steps. Then random instances of both units,
 * with a large constant cost that keeps them on, against the brute force
 * of the operating rules. */

static void test_nuclear_band_rule( void )
{
 TUData a;
 a.nuclear = true;
 a.minP = 230;
 a.maxP = 450;
 a.ru = 30;
 a.rd = 15;
 a.su = a.sd = 230;
 a.initUD = 10;
 a.modT = 2;
 a.initMod = 2;
 a.mru = a.mrd = 0;
 const std::vector< double > ba = { 248 , 432 };

 // (a) from 440 in the top band, down: one step into [ 425 , 432 ]
 a.T = 2;
 a.initP = 440;
 a.lin = { 1 , 1 };
 auto nub = new_band_NU( a , 2 , ba );
 generate_all( nub );
 check( banded_feasible( nub , { 425 , 425 } , { 1 , 0 } , { 1 , 0 } ) ,
	"nuclear band rule (a): a one-step modulation 440 -> 425 is "
	"infeasible" );
 check( ! banded_feasible( nub , { 425 , 410 } , { 1 , 1 } , { 1 , 1 } ) ,
	"nuclear band rule (a): a modulation whose first step leaves the top "
	"band is feasible" );
 delete nub;
 nub = new_band_NU( a , 2 , ba );
 generate_all( nub );
 // 440 -> 425 at 0, locked at 1: 850
 check_all_DP( nub , brute_force_bands( a , 2 , ba ) ,
	       "nuclear band rule (a), down from 440" );
 check( close( brute_force_bands( a , 2 , ba ) , 850 ) ,
	"nuclear band rule (a): the brute force gives " +
	str( brute_force_bands( a , 2 , ba ) ) );
 delete nub;

 // (b) from 150 in the intermediate band, down, with L^M = 3
 TUData b = a;
 b.minP = 100;
 b.maxP = 225;
 b.ru = b.rd = 15;
 b.su = b.sd = 100;
 b.T = 3;
 b.initP = 150;
 b.lin = { 1 , 1 , 1 };
 const std::vector< double > bb = { 134 , 191 };
 nub = new_band_NU( b , 3 , bb );
 generate_all( nub );
 check( banded_feasible( nub , { 135 , 125 , 125 } , { 1 , 1 , 0 } ,
			 { 1 , 1 , 0 } ) ,
	"nuclear band rule (b): 150 -> 135 -> 125 is infeasible" );
 check( ! banded_feasible( nub , { 135 , 120 , 110 } , { 1 , 1 , 1 } ,
			   { 1 , 1 , 1 } ) ,
	"nuclear band rule (b): 150 -> 135 -> 120 -> 110 is feasible" );
 delete nub;
 nub = new_band_NU( b , 3 , bb );
 generate_all( nub );
 // 150 -> 135 -> 120 (landing at the end of the full ramp), locked at 2:
 // 135 + 120 + 120 = 375
 check( close( brute_force_bands( b , 3 , bb ) , 375 ) ,
	"nuclear band rule (b): the brute force gives " +
	str( brute_force_bands( b , 3 , bb ) ) );
 check_all_DP( nub , 375 , "nuclear band rule (b), down from 150" );
 delete nub;

 // random instances of the two units
 for( int i = 0 ; i < 60 ; ++i ) {
  TUData r = ( i % 2 ) ? b : a;
  const auto & bands = ( i % 2 ) ? bb : ba;
  r.T = rnd( 2 , 5 );
  const unsigned int L = rnd( 2 , 4 );
  r.modT = rnd( 2 , 3 );
  r.initMod = rnd( 1 , int( r.modT ) );
  r.mru = rnd( 0 , 2 );
  r.mrd = rnd( 0 , 2 );
  r.initP = rnd( int( r.minP ) , int( r.maxP ) );
  r.lin.resize( r.T );
  r.cnst.assign( r.T , -1e5 );       // shutting down never pays
  for( auto & c : r.lin )
   c = rnd( -3 , 3 );
  const auto what = "random band rule " + std::to_string( i ) + " (L = " +
                    std::to_string( L ) + ", " + describe( r ) + ")";
  nub = new_band_NU( r , L , bands );
  generate_all( nub );
  check_all_DP( nub , brute_force_bands( r , L , bands ) , what );
  delete nub;
  }
 }

/*--------------------------------------------------------------------------*/
/*------------- RESERVES, AVAILABILITY AND THE CHANGES OF DATA -------------*/
/*--------------------------------------------------------------------------*/
/// the first :MILPSolver of the build, empty if there is none; with
/// quadratic, the first that solves a quadratic Objective with integer
/// Variable and quadratic Constraint, which HiGHS does not

static std::string milp_solver( bool quadratic )
{
 for( const auto & name : { "CPXMILPSolver" , "GRBMILPSolver" ,
                            "HiGHSMILPSolver" , "SCIPMILPSolver" } )
  if( Solver::has_Solver( name ) &&
      ( ( ! quadratic ) || ( std::string( name ) != "HiGHSMILPSolver" ) ) )
   return( name );
 return( "" );
 }

/*--------------------------------------------------------------------------*/
/// the value of the Block, with its abstract representation, that the
/// :MILPSolver sname finds: INF if infeasible, NaN if it finds none

static double milp_value( Block * b , const std::string & sname )
{
 auto slv = new_DP( sname );
 if( ! slv )
  return( std::nan( "" ) );
 b->register_Solver( slv );
 double v = std::nan( "" );
 try {
  const auto status = slv->compute();
  if( status == Solver::kOK )
   v = slv->get_var_value();
  else
   if( status == Solver::kInfeasible )
    v = INF;
  }
 catch( std::exception & e ) {
  std::cout << sname << " throws " << e.what() << std::endl;
  }
 b->unregister_Solver( slv , true );
 return( v );
 }

/*--------------------------------------------------------------------------*/
/* A meshed electric network and a heat node in one DCNetworkBlock: the
 * electric nodes 0, 1 and 2 form a triangle of lines of susceptance 1, the
 * line 0 -> 1 with capacity 60, the heat node 3 has no line with
 * susceptance, and a back-pressure CHP on its private node 4 feeds the
 * electric node 0 and the heat node 3 through the hyperarc 4 -> { 0 , 3 }
 * of efficiencies 1 and 1.25. One instant; demand 150 at node 1 and 50 of
 * heat at node 3; a cheap unit at node 0 (10), an expensive one at node 2
 * (100), the CHP (40 per unit of electricity) and a boiler at node 3 (60).
 * By the voltage law the flow on 0 -> 1 is 2/3 of the injection at node 0
 * plus 1/3 of that at node 2, so the injection at node 0 is at most 30 and
 * the node 2 gives 120; the CHP runs at 30 (heat 37.5), which displaces
 * the cheap unit and 37.5 of the boiler, and the optimum is
 * 1200 + 12000 + 12.5 * 60 = 13950 in every formulation. With no
 * susceptance (a transport model) the path 0 -> 2 -> 1 is free, the CHP
 * covers the heat (40, i.e., 50 of heat), the cheap unit the rest, and the
 * optimum is 1600 + 110 * 10 = 2700. */

static netCDF::NcGroup write_UC_meshed_heat( double sus )
{
 const double B = 1000;
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 4 );
 auto N = g.addDim( "NumberNodes" , 5 );
 auto L = g.addDim( "NumberLines" , 4 );
 auto BR = g.addDim( "NumberBranches" , 5 );
 auto G = g.addDim( "NumberElectricalGenerators" , 4 );
 put_int( g , "StartLine" , BR , { 0 , 1 , 0 , 4 , 4 } );
 put_int( g , "EndLine" , BR , { 1 , 2 , 2 , 0 , 3 } );
 put_int( g , "HyperArcID" , BR , { 0 , 1 , 2 , 3 , 3 } );
 put( g , "Efficiency" , BR , { 1 , 1 , 1 , 1 , 1.25 } );
 put( g , "LineSusceptance" , L , { sus , sus , sus , 0 } );
 put( g , "MinPowerFlow" , L , { -60 , -B , -B , 0 } );
 put( g , "MaxPowerFlow" , L , { 60 , B , B , 100 } );
 put( g , "ActivePowerDemand" , { N , TH } , { 0 , 150 , 0 , 50 , 0 } );
 put_int( g , "GeneratorNode" , G , { 4 , 0 , 2 , 3 } );

 const std::vector< double > maxp = { 100 , 300 , 300 , 300 };
 const std::vector< double > cost = { 40 , 10 , 100 , 60 };
 for( Index i = 0 ; i < 4 ; ++i ) {
  auto u = g.addGroup( "UnitBlock_" + std::to_string( i ) );
  u.putAtt( "type" , "ThermalUnitBlock" );
  put( u , "MaxPower" , maxp[ i ] );
  put( u , "LinearTerm" , cost[ i ] );
  put_int( u , "InitUpDownTime" , 5 );
  }

 return( g );
 }

static void test_net_hyperarc_susceptance( void )
{
 const auto sname = milp_solver();
 if( sname.empty() ) {
  std::cout << "meshed network with a hyperarc: no :MILPSolver, skipped"
	    << std::endl;
  return;
  }

 for( double sus : { 1.0 , 0.0 } ) {
  const double expected = sus ? 13950 : 2700;
  for( int wf = 0 ; wf < 3 ; ++wf ) {
   const auto what = "meshed network with a hyperarc, " +
                     FORMULATION[ wf ] + ", susceptance " + str( sus );
   try {
    std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
                         Block::new_Block( write_UC_meshed_heat( sus ) ) ) );
    if( ! uc ) {
     check( false , what + ": the UCBlock is not built" );
     continue;
     }
    SimpleConfiguration< int > f( wf );
    for( auto nb : uc->get_network_blocks() )
     nb->generate_abstract_variables( & f );
    generate_all( uc.get() );
    const double v = milp_value( uc.get() , sname );
    check( close( v , expected ) , what + ": optimum " + str( v ) +
	   " instead of " + str( expected ) );
    }
   catch( std::exception & e ) {
    check( false , what + ": throws " + e.what() );
    }
   }
  }
 }

/*--------------------------------------------------------------------------*/
/// whether the Variable v is in the Objective of the unit

static bool in_obj( ThermalUnitBlock * tub , const ColVariable * v )
{
 auto qf = static_cast< DQuadFunction * >(
	   static_cast< FRealObjective * >( tub->get_objective() )
                                                         ->get_function() );
 return( qf->is_active( v ) < qf->get_num_active_var() );
 }

/*--------------------------------------------------------------------------*/
/// every DP Solver of the unit, generated in any formulation (the last
/// argument), against the expected value, with the schedule they write in
/// the Variable, which ThermalUnitBlock::set_solution() completes in every
/// formulation

static void check_all_DP_wf( ThermalUnitBlock * tub , double expected ,
                             const std::string & what , int )
{
 check_all_DP( tub , expected , what );
 }

/*--------------------------------------------------------------------------*/
/// every DP Solver of the unit against the expected value, the value alone
/// (for a unit whose rows are not those of its data, e.g., after a change
/// whose abstract part is a dry run)

static void check_all_DP_value( ThermalUnitBlock * tub , double expected ,
                                const std::string & what )
{
 std::vector< std::string > names = THERMAL_DP;
 if( dynamic_cast< NuclearUnitBlock * >( tub ) )
  names = NUCLEAR_DP;
 for( const auto & s : names ) {
  auto slv = new_DP( s );
  tub->register_Solver( slv );
  const auto status = slv->compute();
  check( ( status == Solver::kOK ) && close( slv->get_ub() , expected ) ,
         what + ", " + s + ": status " + std::to_string( status ) +
         ", value " + str( slv->get_ub() ) + " instead of " +
         str( expected ) );
  tub->unregister_Solver( slv , true );
  }
 }

/*--------------------------------------------------------------------------*/
/* Two cases of the dynamic programming Solvers of a thermal unit. A unit on
 * before the horizon whose ramp-down from InitialPower cannot reach its
 * maximum power at 0 (70 - 10 > 50), and which cannot shut down at 0 either
 * (70 > 40), has no feasible schedule, which both Solvers must say (the
 * base one used to clamp the inverted domain and go on). And a run of one
 * period that a longer run dominates at its period, thanks to the wider
 * reserve band of the latter, but is the cheaper of the two to shut down,
 * since the shut-down limit caps both bands alike: the value of the
 * shut-down must be read before the domination (it used to be read after,
 * and the run of one period was lost); on a thermal unit and on a nuclear
 * one, against the :MILPSolver. */

static void test_thermal_DP_domain_and_shutdown( void )
{
 // the inverted domain at 0- - - - - - - - - - - - - - - - - - - - - - - - -
 {
  TUData d;
  d.T = 3;
  d.minP = 10;
  d.maxP = 50;
  d.ru = 10;
  d.rd = 10;
  d.su = 40;
  d.sd = 40;
  d.initP = 70;
  d.initUD = 5;
  d.lin = { -1 , -1 , -1 };
  auto tub = new_TU( d );
  for( const auto & s : THERMAL_DP ) {
   auto slv = new_DP( s );
   tub->register_Solver( slv );
   const auto status = slv->compute();
   check( status == Solver::kInfeasible , "inverted domain at 0, " + s +
          ": status " + std::to_string( status ) + " instead of " +
          std::to_string( Solver::kInfeasible ) );
   tub->unregister_Solver( slv , true );
   }
  delete tub;
  }

 // the shut-down of a run of one period dominated at its period- - - - - -
 const auto sname = milp_solver();
 if( sname.empty() )
  return;
 for( bool nuclear : { false , true } ) {
  TUData d;
  d.T = 3;
  d.minP = 0;
  d.maxP = 100;
  d.ru = 100;
  d.rd = 100;
  d.su = 20;
  d.sd = 20;
  d.initUD = -5;
  d.lin = { 0 , -2 , 10 };
  d.cnst = { 5 , 0 , 0 };
  d.suc = { 10 , 10 , 10 };
  d.prho = { 0.99 , 0.99 , 0.99 };
  d.prc = { 0 , -1 , 0 };
  if( nuclear ) {
   d.nuclear = true;
   d.mru = 100;
   d.mrd = 100;
   }
  auto tub = new_TU( d );
  tub->set_reserve_vars( 1 );
  generate_all_wf( tub , ThermalUnitBlock::TForm );
  const auto what = std::string( "shut-down after the domination, " ) +
                    ( nuclear ? "nuclear" : "thermal" );
  const auto v = milp_value( tub , sname );
  if( std::isnan( v ) )
   check( false , what + ": " + sname + " finds nothing" );
  else
   check_all_DP_wf( tub , v , what , ThermalUnitBlock::TForm );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The cost of the reserves of a ThermalUnitBlock is 0 when the data do not
 * give it, PrimaryRho and SecondaryRho being only the fractions: a reserve
 * whose cost is 0 is in the Objective only if the Configuration of the
 * Objective (the parameter of generate_objective(), or else the one of the
 * BlockConfig) asks for it, bit 0 the primary and bit 1 the secondary, and
 * with a nonzero cost it is there anyway. A cost changed after the
 * Objective is generated without the term is refused, unless it is 0;
 * zeros set before and after the generation give the same Objective; and a
 * cost of the secondary reserve lands on the secondary Variable also when
 * the shut-down section moves the reserve sections. */

static void test_thermal_reserve_cost( void )
{
 const Index T = 3;
 auto unit = [ & ]( const std::vector< double > & prc ) {
  std::vector< std::pair< std::string , std::vector< double > > > v = {
   { "MinPower" , { 10 , 10 , 10 } } , { "MaxPower" , { 100 , 100 , 100 } } ,
   { "LinearTerm" , { 1 , 1 , 1 } } , { "ShutDownCost" , { 5 , 5 , 5 } } ,
   { "PrimaryRho" , { 0.1 , 0.1 , 0.1 } } ,
   { "SecondaryRho" , { 0.2 , 0.2 , 0.2 } } };
  if( ! prc.empty() )
   v.push_back( { "PrimarySpinningReserveCost" , prc } );
  auto tub = new_TU_vec( T , v , 2 , 50 , 1 , 1 );
  tub->set_reserve_vars( 3 );
  tub->generate_abstract_variables();
  tub->generate_abstract_constraints();
  return( tub );
  };

 auto coefs = []( ThermalUnitBlock * tub , const ColVariable * v ) {
  std::vector< double > c;
  for( Index t = 0 ; t < T ; ++t )
   c.push_back( in_obj( tub , v + t ) ? lin_coef( tub , v + t )
                                      : std::nan( "" ) );
  return( c );
  };

 // no Configuration, no cost: neither reserve in the Objective - - - - - -
 {
  auto tub = unit( { } );
  tub->generate_objective();
  check( ( ! in_obj( tub , tub->get_primary_spinning_reserve( 0 ) ) ) &&
         ( ! in_obj( tub , tub->get_secondary_spinning_reserve( 0 ) ) ) ,
         "reserve cost, no cost and no Configuration: a reserve term in "
         "the Objective" );
  check( tub->get_primary_spinning_reserve_cost().empty() ,
         "reserve cost, no cost: the cost is not 0" );
  // zeros are accepted, and a nonzero cost refused with nothing changed
  std::vector< double > z( T , 0 ) , c( T , 2 );
  bool thrown = false;
  try {
   tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( z ) ,
                                           Range( 0 , T ) );
   }
  catch( std::exception & ) {
   thrown = true;
   }
  check( ! thrown , "reserve cost, no term: zeros are refused" );
  thrown = false;
  try {
   tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( c ) ,
                                           Range( 0 , T ) );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  const auto & pc = tub->get_primary_spinning_reserve_cost();
  check( thrown && std::all_of( pc.begin() , pc.end() ,
                                []( double v ) { return( v == 0 ); } ) ,
         "reserve cost, no term: a nonzero cost is not refused, or it "
         "changes the data" );
  delete tub;
  }

 // the parameter asks for the primary alone, then for both - - - - - - - -
 for( int bits : { 1 , 3 } ) {
  auto tub = unit( { } );
  SimpleConfiguration< int > objc( bits );
  tub->generate_objective( & objc );
  const auto pr = coefs( tub , tub->get_primary_spinning_reserve( 0 ) );
  const auto sr = coefs( tub , tub->get_secondary_spinning_reserve( 0 ) );
  check( ( pr == std::vector< double >( T , 0 ) ) &&
         ( ( bits == 3 ) ? ( sr == std::vector< double >( T , 0 ) )
                         : std::isnan( sr[ 0 ] ) ) ,
         "reserve cost, Configuration " + std::to_string( bits ) +
         ": the reserve terms are not those asked for, with cost 0" );
  if( bits == 3 ) {
   // the secondary cost after the shut-down and the primary sections
   std::vector< double > c2( T , 4 ) , c1 = { 0 , 2 , 0 };
   tub->set_secondary_spinning_reserve_cost( Block::MF_dbl_sp( c2 ) ,
                                             Range( 0 , T ) );
   tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( c1 ) ,
                                           Range( 0 , T ) );
   const auto pr2 = coefs( tub , tub->get_primary_spinning_reserve( 0 ) );
   const auto sr2 = coefs( tub , tub->get_secondary_spinning_reserve( 0 ) );
   const auto sd = coefs( tub , tub->get_shut_down() );
   const auto p = coefs( tub , tub->get_active_power( 0 ) );
   check( ( pr2 == c1 ) && ( sr2 == c2 ) &&
          ( sd == std::vector< double >( T , 5 ) ) &&
          ( p == std::vector< double >( T , 1 ) ) ,
          "reserve cost, both terms: the costs set after the generation "
          "are not on the reserve Variable, or they move other costs" );
   }
  delete tub;
  }

 // the BlockConfig asks for both - - - - - - - - - - - - - - - - - - - - -
 {
  auto tub = unit( { } );
  std::istringstream text( "BlockConfig 1 2 * * * * * "
                           "SimpleConfiguration<int> 3 * * * * " );
  auto bc = dynamic_cast< BlockConfig * >(
                                     Configuration::deserialize( text ) );
  check( bc , "reserve cost, BlockConfig: not read" );
  if( bc ) {
   bc->apply( tub );
   delete bc;
   tub->generate_objective();
   check( in_obj( tub , tub->get_primary_spinning_reserve( 0 ) ) &&
          in_obj( tub , tub->get_secondary_spinning_reserve( 0 ) ) ,
          "reserve cost, BlockConfig: the reserve terms are not there" );
   }
  delete tub;
  }

 // a nonzero cost in the data: the primary is there, with its cost - - - -
 {
  auto tub = unit( { 0 , 2 , 0 } );
  tub->generate_objective();
  check( ( coefs( tub , tub->get_primary_spinning_reserve( 0 ) ) ==
           std::vector< double >( { 0 , 2 , 0 } ) ) &&
         ( ! in_obj( tub , tub->get_secondary_spinning_reserve( 0 ) ) ) ,
         "reserve cost, cost given: the terms are not the primary alone "
         "with its cost" );
  delete tub;
  }

 // zeros before and after the generation give the same Objective - - - - -
 {
  std::vector< std::vector< double > > got;
  for( int after = 0 ; after < 2 ; ++after ) {
   auto tub = unit( { } );
   SimpleConfiguration< int > objc( 1 );
   std::vector< double > z( T , 0 );
   if( ! after )
    tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( z ) ,
                                            Range( 0 , T ) );
   tub->generate_objective( & objc );
   if( after )
    tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( z ) ,
                                            Range( 0 , T ) );
   got.push_back( coefs( tub , tub->get_primary_spinning_reserve( 0 ) ) );
   delete tub;
   }
  check( got[ 0 ] == got[ 1 ] ,
         "reserve cost, zeros before and after the generation: different "
         "Objective" );
  }
 }

/*--------------------------------------------------------------------------*/
/// the data of a unit with reserves and ramps whose instant 0 the ramps
/// from InitialPower bind; random if i > 0, the case below if i == 0

static TUData reserve_TU( int i )
{
 TUData d;
 if( i == 0 ) {  // on at 20 MW, ramps 2, every MW of output worth 1
  d.T = 3;
  d.minP = 13;
  d.maxP = 54;
  d.ru = d.rd = 2;
  d.su = 43;
  d.sd = 44;
  d.initP = 20;
  d.initUD = 100;
  d.lin.assign( d.T , -1 );
  d.suc.assign( d.T , 1000 );  // no shut-down and start-up at 43 MW
  d.prho.assign( d.T , 0.05 );
  d.srho.assign( d.T , 0.08 );
  d.prc.assign( d.T , -0.05 );
  d.src.assign( d.T , -0.05 );
  return( d );
  }

 d.T = rnd( 2 , 5 );
 d.minP = 10;
 d.maxP = rnd( 30 , 60 );
 d.ru = rnd( 2 , 15 );
 d.rd = rnd( 2 , 15 );
 d.su = rnd( 10 , int( d.maxP ) );
 d.sd = rnd( 10 , int( d.maxP ) );
 d.initUD = rnd( -2 , 3 );
 if( d.initUD == 0 )
  d.initUD = 1;
 d.initP = rnd( 10 , int( d.maxP ) );
 d.minUp = rnd( 1 , 2 );
 d.minDown = rnd( 1 , 2 );
 for( Index t = 0 ; t < d.T ; ++t ) {
  d.lin.push_back( rnd( -30 , 30 ) / 10.0 );
  d.cnst.push_back( rnd( 0 , 5 ) );
  d.suc.push_back( rnd( 0 , 20 ) );
  d.prho.push_back( rnd( 5 , 30 ) / 100.0 );
  d.srho.push_back( rnd( 5 , 30 ) / 100.0 );
  // a reserve worth more than the output, often
  d.prc.push_back( - rnd( 0 , 40 ) / 10.0 );
  d.src.push_back( - rnd( 0 , 40 ) / 10.0 );
  }
 return( d );
 }

/*--------------------------------------------------------------------------*/
/* The rows of the reserve deliverability at instant 0 of a unit on before
 * the horizon: they bound the reserve by the ramp left after the move from
 * InitialPower, in every formulation, and the dynamic programming Solvers
 * do the same. The instance on at 20 MW with ramps 2, whose output goes up
 * by the full ramp, has no reserve at 0 (value -72, while without the rows
 * the reserve at 0 earns 0.143); random instances with reserves worth more
 * than the output (on and off before the horizon, ramps that bind at 0) give
 * the same value to the :MILPSolver in the seven formulations and to the
 * dynamic programming Solvers, whose schedule satisfies the rows; a unit
 * that shuts down at 0 leaves the row slack; the rows at 0 follow a
 * change of InitialPower; with the reserves in the rows of the T
 * formulation (TRes, with and without PCuts) the rows of the reserves are
 * not written, and the random instances have the same optimum as with the
 * T formulation, and a continuous relaxation that is not weaker; and a
 * NuclearUnitBlock with reserves gives the same value to the :MILPSolver
 * and to NuclearUnitExtDPSolver when its primary reserve is rewarded. */

static void test_thermal_reserve_t0( void )
{
 const auto sname = milp_solver();
 auto rows = []( ThermalUnitBlock * tub ) {
  return( tub->get_static_constraint_v< FRowConstraint >(
                                              "Reserve_Const_Thermal" ) );
  };
 auto make = []( const TUData & d , int wf ) {
  auto tub = new_TU( d );
  tub->set_reserve_vars( 3 );
  generate_all_wf( tub , wf );
  return( tub );
  };

 // the instance on at 20 MW: no reserve at 0, both DPs and the MILP - - - -
 for( int wf = 0 ; wf < 7 ; ++wf ) {
  const auto d = reserve_TU( 0 );
  auto tub = make( d , wf );
  const auto what = "reserve at 0, on at 20 MW, wf " + std::to_string( wf );
  auto r = rows( tub );
  check( r && ( r->size() == 5 * d.T ) ,
         what + ": not 5 T reserve rows" );
  if( ! sname.empty() ) {
   const auto v = milp_value( tub , sname );
   check( close( v , -72 ) , what + ": " + sname + " gives " + str( v ) +
          " instead of -72" );
   }
  check_all_DP_wf( tub , -72 , what , wf );
  delete tub;
  }

 // off before the horizon: no row at 0 - - - - - - - - - - - - - - - - - -
 {
  auto d = reserve_TU( 0 );
  d.initUD = -1;
  auto tub = make( d , ThermalUnitBlock::TForm );
  auto r = rows( tub );
  check( r && ( r->size() == 5 * d.T - 2 ) ,
         "reserve at 0, off before: not 5 T - 2 reserve rows" );
  delete tub;
  }

 // on before, positive prices: shut down at 0, the row (5) at 0 slack - - -
 {
  auto d = reserve_TU( 0 );
  d.initUD = 3;
  d.initP = 40;
  d.lin.assign( d.T , 1 );
  for( int wf = 0 ; wf < 7 ; ++wf ) {
   auto tub = make( d , wf );
   const auto what = "reserve at 0, shut-down at 0, wf " +
                     std::to_string( wf );
   if( ! sname.empty() ) {
    const auto v = milp_value( tub , sname );
    check( close( v , 0 ) , what + ": " + sname + " gives " + str( v ) +
           " instead of 0" );
    }
   check_all_DP_wf( tub , 0 , what , wf );
   delete tub;
   }
  }

 // InitialPower changed after the generation, 3bin and T formulations- - -
 for( int wf : { int( ThermalUnitBlock::tbinForm ) ,
                 int( ThermalUnitBlock::TForm ) } ) {
  auto d = reserve_TU( 0 );
  auto tub = make( d , wf );
  std::vector< double > ip = { 30 };
  tub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
  const auto what = "reserve at 0, InitialPower 20 -> 30, wf " +
                    std::to_string( wf );
  auto r = rows( tub );
  if( r && ( r->size() == 5 * d.T ) ) {
   auto & r4 = ( *r )[ 3 * d.T ];
   auto & r5 = ( *r )[ 4 * d.T ];
   check( close( r4.get_rhs() , 32 ) ,
          what + ": the right-hand side of the ramp-up row at 0 is " +
          str( r4.get_rhs() ) );
   check( close( row_coef( r5 , tub->get_commitment( 0 ) ) , 28 ) ,
          what + ": the commitment at 0 has " +
          str( row_coef( r5 , tub->get_commitment( 0 ) ) ) +
          " in the ramp-down row at 0" );
   }
  else
   check( false , what + ": not 5 T reserve rows" );
  d.initP = 30;
  auto fresh = make( d , wf );
  if( ! sname.empty() ) {
   const auto v = milp_value( tub , sname );
   const auto vf = milp_value( fresh , sname );
   check( close( v , vf ) , what + ": " + sname + " gives " + str( v ) +
          ", a fresh load " + str( vf ) );
   check_all_DP( tub , vf , what );
   }
  delete fresh;
  delete tub;
  }

 if( sname.empty() ) {
  std::cout << "no :MILPSolver in this build, the reserves at 0 of random "
            << "instances are not checked" << std::endl;
  return;
  }

 // random instances, all the formulations in turn- - - - - - - - - - - - - -
 for( int i = 1 ; i <= 60 ; ++i ) {
  const auto d = reserve_TU( i );
  for( int wf : { 1 , i % 7 } ) {
   auto tub = make( d , wf );
   const auto what = "reserve at 0, random " + std::to_string( i ) +
                     ", wf " + std::to_string( wf ) + " (" + describe( d ) +
                     ")";
   const auto v = milp_value( tub , sname );
   if( std::isnan( v ) )
    check( false , what + ": " + sname + " finds nothing" );
   else
    check_all_DP_wf( tub , v , what , wf );
   delete tub;
   }
  }

 // the reserves in the rows of the T formulation: the same optimum, a
 // relaxation not weaker - - - - - - - - - - - - - - - - - - - - - - - - - -
 for( int i = 1 ; i <= 60 ; ++i ) {
  const auto d = reserve_TU( i );
  auto ref = make( d , ThermalUnitBlock::TForm );
  const auto vr = milp_value( ref , sname );
  const auto lr = relaxation_value( ref );
  delete ref;
  for( int wf : { ThermalUnitBlock::TForm + ThermalUnitBlock::TRes ,
                  ThermalUnitBlock::TForm + ThermalUnitBlock::PCuts +
                  ThermalUnitBlock::TRes } ) {
   auto tub = make( d , wf );
   const auto what = "reserves in the T rows, random " + std::to_string( i ) +
                     ", wf " + std::to_string( wf ) + " (" + describe( d ) +
                     ")";
   check( tub->has_reserves_in_T() , what + ": TRes not set" );
   check( ( ! rows( tub ) ) || rows( tub )->empty() ,
          what + ": the rows of the reserves are written, although the "
          "rows of the T formulation imply them" );
   const auto v = milp_value( tub , sname );
   check( close( v , vr ) , what + ": " + sname + " gives " + str( v ) +
          " instead of " + str( vr ) );
   if( wf == ThermalUnitBlock::TForm + ThermalUnitBlock::TRes ) {
    const auto l = relaxation_value( tub );
    if( ( ! std::isnan( l ) ) && ( ! std::isnan( lr ) ) )
     check( l >= lr - 1e-6 * std::max( 1.0 , std::abs( lr ) ) ,
            what + ": relaxation " + str( l ) + " below " + str( lr ) +
            " of the T formulation" );
    }
   check_all_DP_wf( tub , vr , what , ThermalUnitBlock::TForm );
   delete tub;
   }
  }

 // TRes with another formulation is rejected- - - - - - - - - - - - - - - -
 {
  bool thrown = false;
  auto tub = new_TU( reserve_TU( 1 ) );
  tub->set_reserve_vars( 3 );
  try {
   generate_all_wf( tub , ThermalUnitBlock::tbinForm +
                          ThermalUnitBlock::TRes );
   }
  catch( std::invalid_argument & ) { thrown = true; }
  delete tub;
  check( thrown , "TRes with the 3bin formulation: no exception" );
  }

 // a NuclearUnitBlock with reserves, on before the horizon - - - - - - - - -
 for( int i = 0 ; i < 10 ; ++i ) {
  auto d = reserve_TU( i + 1 );
  d.nuclear = true;
  d.initUD = 3;
  d.mru = d.ru;
  d.mrd = d.rd;
  d.src.assign( d.T , 0 );  // the primary reserve alone is rewarded
  auto tub = make( d , ThermalUnitBlock::TForm );
  const auto what = "reserve at 0, nuclear " + std::to_string( i ) + " (" +
                    describe( d ) + ")";
  const auto v = milp_value( tub , sname );
  if( std::isnan( v ) )
   check( false , what + ": " + sname + " finds nothing" );
  else
   check_all_DP( tub , v , what );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The on-to-on transition of the dynamic programming Solvers when the
 * rewarded reserves fill a fraction kappa = rho^pr + rho^sc (or a
 * single rho) of the output larger than 1/2 and the ramp-down
 * deliverability row binds: the minimiser q of (4) of
 * ThermalUnitDPSolverBase.h then moves with the landing power p by
 * 1 - kappa < 1/2. The unit on at 27 MW before a horizon of 2 instants,
 * with no energy cost and both reserves rewarded (kappa = 0.51 at 1), has
 * its optimum at the outputs 25 and 25.5, where the rows (30), (31) and
 * (32) of ThermalUnitBlock.h all leave 12.5 MW of reserve at 1: the value
 * is 7 - 2.8 * 7 - 0.2 * 1.75 - 3.7 * 6.63 - 2.2 * 5.87 = -50.395. The same
 * transition away from instant 0 (an instant with no reserve price in
 * front, -48.395), with the secondary reserve the more rewarded one
 * (ordering swapped), with the primary reserve alone (rho^pr = 0.51 at 1, cost
 * -2.2: 7 - 19.95 - 2.2 * 12.5 = -40.45), and for a NuclearUnitBlock with
 * the modulation window of the ramps and a narrower one (-50.395, the move
 * being 0.5); a unit on before the horizon that shuts down at 1 with its
 * output at 0 on the shut-down limit, which is the lowest output that the
 * window of the ramp-down allows from InitialPower (the shut-down cap then
 * leaves no reserve at 0, a nuclear unit with the narrower window of the
 * modulation, -100.5, and a thermal unit with the same ramp-down); then
 * random instances whose rewarded reserves are often above one half of the
 * output, against the :MILPSolver. */

static void test_thermal_DP_two_rewarded_reserves( void )
{
 const auto sname = milp_solver();
 const auto rg0 = rg;  // the random instances of the other tests unchanged
 auto t2 = []( void ) {
  TUData d;
  d.T = 2;
  d.minP = 10;
  d.maxP = 38;
  d.ru = 13;
  d.rd = 12;
  d.su = 22;
  d.sd = 20;
  d.initP = 27;
  d.initUD = 3;
  d.minUp = 1;
  d.minDown = 2;
  d.cnst = { 2 , 5 };
  d.suc = { 16 , 20 };
  d.prho = { 0.28 , 0.26 };
  d.srho = { 0.07 , 0.25 };
  d.prc = { -2.8 , -3.7 };
  d.src = { -0.2 , -2.2 };
  return( d );
  };
 auto run = [ & ]( const TUData & d , double expected ,
                   const std::string & what , int wf ) {
  auto tub = new_TU( d );
  tub->set_reserve_vars( 3 );
  generate_all_wf( tub , wf );
  const auto who = what + ", wf " + std::to_string( wf );
  double v = expected;
  if( ! sname.empty() ) {
   v = milp_value( tub , sname );
   if( ! std::isnan( expected ) )
    check( close( v , expected ) , who + ": " + sname + " gives " +
           str( v ) + " instead of " + str( expected ) );
   }
  if( ! std::isnan( v ) )
   check_all_DP_wf( tub , v , who , wf );
  else
   if( ! sname.empty() )
    check( false , who + ": " + sname + " finds nothing" );
  delete tub;
  };

 for( int wf : { int( ThermalUnitBlock::tbinForm ) ,
                 int( ThermalUnitBlock::TForm ) } ) {
  run( t2() , -50.395 , "two rewarded reserves, T = 2" , wf );

  auto d = t2();  // an instant with no reserve price in front
  d.T = 3;
  d.cnst = { 2 , 2 , 5 };
  d.suc = { 16 , 16 , 20 };
  d.prho = { 0.28 , 0.28 , 0.26 };
  d.srho = { 0.07 , 0.07 , 0.25 };
  d.prc = { 0 , -2.8 , -3.7 };
  d.src = { 0 , -0.2 , -2.2 };
  run( d , -48.395 , "two rewarded reserves, T = 3" , wf );

  d = t2();       // the secondary reserve is the more rewarded one at 1
  d.prc[ 1 ] = -1.5;
  run( d , std::nan( "" ) , "two rewarded reserves, swapped" , wf );

  d = t2();       // the primary reserve alone, half of the output
  d.prho[ 1 ] = 0.51;
  d.prc[ 1 ] = -2.2;
  d.src[ 1 ] = 0;
  run( d , -40.45 , "one rewarded reserve, rho 0.51" , wf );

  if( wf != int( ThermalUnitBlock::TForm ) )
   continue;
  d = t2();       // nuclear, the window of the ramps and a narrower one
  d.nuclear = true;
  d.modT = 2;
  d.initMod = 2;
  d.mru = 13;
  d.mrd = 12;
  run( d , -50.395 , "two rewarded reserves, nuclear" , wf );
  d.mrd = 6;
  run( d , -50.395 , "two rewarded reserves, nuclear, window 6" , wf );
  }

 // on at 49 before the horizon, shut down at 1 with p_0 = 45, the shut-down
 // limit and the lowest output the ramp-down window allows from 49
 {
  TUData d;
  d.T = 4;
  d.minP = 10;
  d.maxP = 53;
  d.ru = 12;
  d.rd = 8;
  d.su = 10;
  d.sd = 45;
  d.initP = 49;
  d.initUD = 3;
  d.minDown = 2;
  d.lin = { -2.3 , 1.3 , 0.4 , 0.7 };
  d.cnst = { 3 , 5 , 3 , 1 };
  d.suc = { 15 , 18 , 2 , 20 };
  d.prho = { 0.31 , 0.59 , 0.23 , 0.59 };
  d.srho = { 0.31 , 0.28 , 0.05 , 0.27 };
  d.prc = { -1.8 , -0.5 , -1.7 , -2.5 };
  d.src = { -1.6 , -2 , -0.8 , -2.8 };
  d.nuclear = true;
  d.modT = 2;
  d.initMod = 2;
  d.mru = 12;
  d.mrd = 4;
  run( d , -100.5 , "two rewarded reserves, nuclear, shut-down cap at the "
       "edge of the window" , int( ThermalUnitBlock::TForm ) );
  d.nuclear = false;
  d.rd = 4;
  run( d , std::nan( "" ) , "two rewarded reserves, shut-down cap at the "
       "edge of the window" , int( ThermalUnitBlock::TForm ) );
  }

 if( sname.empty() ) {
  std::cout << "no :MILPSolver in this build, random instances with two "
            << "rewarded reserves are not checked" << std::endl;
  return;
  }

 for( int i = 1 ; i <= 40 ; ++i ) {
  auto d = reserve_TU( i );
  for( Index t = 0 ; t < d.T ; ++t ) {
   d.prho[ t ] = rnd( 20 , 60 ) / 100.0;
   d.srho[ t ] = rnd( 5 , 40 ) / 100.0;
   }
  if( i > 30 ) {  // nuclear, on before the horizon
   d.nuclear = true;
   d.initUD = 3;
   d.mru = d.ru;
   d.mrd = ( i % 2 ) ? d.rd : std::max( 1.0 , d.rd / 2 );
   }
  run( d , std::nan( "" ) , "two rewarded reserves, random " +
       std::to_string( i ) + " (" + describe( d ) + ")" ,
       d.nuclear ? int( ThermalUnitBlock::TForm ) : 1 + i % 6 );
  }
 rg = rg0;
 }

/*--------------------------------------------------------------------------*/
/* The dynamic programming Solvers use the operational bounds of the rows,
 * Availability included, and, without ramp data, a ramp that no move
 * reaches: an availability 0.6 at 1 with ramps 30 (-3300), an availability
 * 0 at 1 that keeps the unit on at no output (-1997), and a maximum power
 * 30 at 2 with no ramp data, which the output reaches from 100 at once
 * (-3300); the :MILPSolver gives the same values in the seven
 * formulations. An availability 0 at 2 and 3 (MinPower 50, ConstTerm 600)
 * lets the unit shut down at 2 from the minimum power at 1, the default
 * ShutDownLimit[ 2 ] being the minimum power at 1, whose power it caps
 * (-300: on at 0 and 1, 100 then 50, off at 2), also when ShutDownLimit is
 * given as 50 at 2 and 0 at 3, which the bounds of 1 and 2 allow and those
 * of 2 and 3 would not (with the bounds of 2 the shut-down at 2 would need
 * the power 0 at 1, and the best would be on at 0 to 2 for -200). A change
 * of the availability after a solve that is only physical (the abstract
 * one being a dry run) reaches the Solvers, which then give the value of a
 * fresh load. */

static void test_thermal_DP_availability( void )
{
 const auto sname = milp_solver();
 struct Case {
  std::string what;
  std::vector< std::pair< std::string , std::vector< double > > > data;
  double value;
  };
 const std::vector< Case > cases = {
  { "availability 0.6 at 1, ramps 30" ,
    { { "MinPower" , { 10 , 10 , 10 , 10 } } ,
      { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
      { "DeltaRampUp" , { 30 , 30 , 30 , 30 } } ,
      { "DeltaRampDown" , { 30 , 30 , 30 , 30 } } ,
      { "LinearTerm" , { -10 , -10 , -10 , -10 } } ,
      { "Availability" , { 1 , 0.6 , 1 , 1 } } } , -3300 } ,
  { "availability 0 at 1" ,
    { { "MinPower" , { 10 , 10 , 10 } } ,
      { "MaxPower" , { 100 , 100 , 100 } } ,
      { "LinearTerm" , { -10 , -10 , -10 } } ,
      { "ConstTerm" , { 1 , 1 , 1 } } ,
      { "StartUpCost" , { 200 , 200 , 200 } } ,
      { "Availability" , { 1 , 0 , 1 } } } , -1997 } ,
  { "maximum power 30 at 2, no ramp data" ,
    { { "MinPower" , { 10 , 10 , 10 , 10 } } ,
      { "MaxPower" , { 100 , 100 , 30 , 100 } } ,
      { "LinearTerm" , { -10 , -10 , -10 , -10 } } } , -3300 } ,
  { "availability 0 at 2 and 3, shut-down at 2" ,
    { { "MinPower" , { 50 , 50 , 50 , 50 } } ,
      { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
      { "LinearTerm" , { -10 , -10 , -10 , -10 } } ,
      { "ConstTerm" , { 600 , 600 , 600 , 600 } } ,
      { "Availability" , { 1 , 1 , 0 , 0 } } } , -300 } ,
  { "availability 0 at 2 and 3, ShutDownLimit given" ,
    { { "MinPower" , { 50 , 50 , 50 , 50 } } ,
      { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
      { "LinearTerm" , { -10 , -10 , -10 , -10 } } ,
      { "ConstTerm" , { 600 , 600 , 600 , 600 } } ,
      { "ShutDownLimit" , { 50 , 50 , 50 , 0 } } ,
      { "Availability" , { 1 , 1 , 0 , 0 } } } , -300 } };

 for( const auto & c : cases ) {
  const Index T = c.data.front().second.size();
  const double ip = ( c.what[ 0 ] == 'm' ) ? 100 : 50;
  for( int wf = 0 ; wf < 7 ; ++wf ) {
   auto tub = new_TU_vec( T , c.data , 2 , ip , 1 , 1 );
   if( c.what.find( "shut-down at 2" ) != std::string::npos )
    check( tub->get_shut_down_limit()[ 2 ] == 50 ,
           c.what + ": the default ShutDownLimit[ 2 ] is " +
           str( tub->get_shut_down_limit()[ 2 ] ) + " instead of 50" );
   generate_all_wf( tub , wf );
   const auto what = c.what + ", wf " + std::to_string( wf );
   if( ! sname.empty() ) {
    const auto v = milp_value( tub , sname );
    check( close( v , c.value ) , what + ": " + sname + " gives " +
           str( v ) + " instead of " + str( c.value ) );
    }
   check_all_DP_wf( tub , c.value , what , wf );
   delete tub;
   }
  }

 // the availability changed, the abstract change being a dry run - - - - -
 auto data = cases[ 0 ].data;
 data.pop_back();  // no Availability
 auto tub = new_TU_vec( 4 , data , 2 , 50 , 1 , 1 );
 generate_all_wf( tub , ThermalUnitBlock::TForm );
 check_all_DP( tub , -3800 , "availability set by a dry run, before" );
 std::vector< double > av = { 0.6 };
 tub->set_availability( Block::MF_dbl_sp( av ) , Range( 1 , 2 ) , eModBlck ,
                        eDryRun );
 check_all_DP( tub , -3300 , "availability set by a dry run" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* The maximum power and the availability of a ThermalUnitBlock changed once
 * the Constraint are generated, in every formulation, with and without ramp
 * data: the change is made, and the dynamic programming Solver give the
 * value of a fresh load with a schedule that satisfies the rows as they
 * are after the change [see check_DP()], while a change whose abstract
 * part is a dry run leaves the rows as they were, and the value alone is
 * that of a fresh load. Values that a fresh load refuses (a maximum power
 * below the minimum one, an availability outside [ 0 , 1 ]) are refused,
 * and the data stay as they were. MaxRampUpSteps and MaxRampDownSteps
 * given in the data are refused. Every formulation, compared row by row
 * with the unit read afresh, is in test_power_limits(). */

static void test_thermal_power_limits_change( void )
{
 for( int ramps = 0 ; ramps < 2 ; ++ramps )
  for( int wf = 0 ; wf < 7 ; ++wf ) {
   std::vector< std::pair< std::string , std::vector< double > > > data = {
    { "MinPower" , { 10 , 10 , 10 , 10 } } ,
    { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
    { "LinearTerm" , { -10 , -10 , -10 , -10 } } };
   if( ramps ) {
    data.push_back( { "DeltaRampUp" , { 30 , 30 , 30 , 30 } } );
    data.push_back( { "DeltaRampDown" , { 30 , 30 , 30 , 30 } } );
    }
   auto tub = new_TU_vec( 4 , data , 2 , 100 , 1 , 1 );
   generate_all_wf( tub , wf );
   const auto what = "maximum power change, wf " + std::to_string( wf ) +
                     ( ramps ? ", ramps" : ", no ramps" );

   // 150 at 1: the ramps let it reach 130 only
   std::vector< double > mp = { 150 } , av = { 0.6 } , bad = { 5 };
   tub->set_maximum_power( Block::MF_dbl_sp( mp ) , Range( 1 , 2 ) );
   check( tub->get_max_power()[ 1 ] == 150 ,
          what + ": MaxPower not changed after the generation" );
   check_all_DP_wf( tub , ramps ? -4300 : -4500 , what , wf );

   // below the minimum power: refused
   bool thrown = false;
   try {
    tub->set_maximum_power( Block::MF_dbl_sp( bad ) , Range( 2 , 3 ) );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( thrown && ( tub->get_max_power()[ 2 ] == 100 ) ,
          what + ": MaxPower below MinPower accepted, or the datum changed" );

   // the availability 0.6 at 1, i.e., 90 there, without ramps (with them
   // the unit can neither go down to 90 nor shut down there)
   if( ! ramps ) {
    tub->set_availability( Block::MF_dbl_sp( av ) , Range( 1 , 2 ) );
    check( ( ! tub->get_availability().empty() ) &&
           ( tub->get_availability()[ 1 ] == 0.6 ) ,
           what + ": Availability not changed after the generation" );
    check_all_DP_wf( tub , -3900 , what + ", availability" , wf );
    }
   std::vector< double > av_bad = { 1.5 };
   thrown = false;
   try {
    tub->set_availability( Block::MF_dbl_sp( av_bad ) , Range( 2 , 3 ) );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( thrown && ( tub->get_availability().empty() ||
                      ( tub->get_availability()[ 2 ] == 1 ) ) ,
          what + ": Availability 1.5 accepted, or the datum changed" );

   if( ! ramps ) {
    // the rows are those of the old MaxPower, which a dry run leaves:
    // the value alone
    std::vector< double > mp2 = { 200 };
    tub->set_maximum_power( Block::MF_dbl_sp( mp2 ) , Range( 2 , 3 ) ,
                            eModBlck ,
                            eDryRun );
    check( tub->get_max_power()[ 2 ] == 200 ,
           what + ": MaxPower not changed by a dry run" );
    check_all_DP_value( tub , -4900 , what + ", dry run" );
    }
   delete tub;
   }

 for( const std::string n : { "MaxRampUpSteps" , "MaxRampDownSteps" } ) {
  auto g = new_group( "TUs" , true );
  g.putAtt( "type" , "ThermalUnitBlock" );
  g.addDim( "TimeHorizon" , 3 );
  auto NI = g.addDim( "NumberIntervals" , 3 );
  put( g , "MinPower" , NI , { 10 , 10 , 10 } );
  put( g , "MaxPower" , NI , { 100 , 100 , 100 } );
  put( g , "DeltaRampUp" , NI , { 30 , 30 , 30 } );
  put( g , "DeltaRampDown" , NI , { 30 , 30 , 30 } );
  put_int( g , n , NI , { 1 , 1 , 1 } );
  put_int( g , "InitUpDownTime" , -1 );
  bool refused = false;
  Block * b = nullptr;
  try {
   b = Block::new_Block( g );
   refused = ( b == nullptr );
   }
  catch( std::exception & ) {
   refused = true;
   }
  check( refused , n + " given in the data: accepted" );
  delete b;
  }
 }

/*--------------------------------------------------------------------------*/
/* The reactive power of a ThermalUnitBlock may be negative (absorbed), and
 * an absent bound of it is 0: with MinReactivePower -20, MaxReactivePower
 * 30 and a reactive term 1 the reactive power is -20 (value -3060), and with
 * no reactive data and a term -1 it is 0 (-3000, unbounded if the bounds
 * were not written), for the :MILPSolver in the seven formulations as for
 * the dynamic programming Solvers. A unit held on for 2 instants of 4 by
 * its minimum up time has 2 rows fixing its commitment, not 4. */

static void test_thermal_reactive_bounds( void )
{
 const auto sname = milp_solver();
 for( int given = 0 ; given < 2 ; ++given )
  for( int wf = 0 ; wf < 7 ; ++wf ) {
   std::vector< std::pair< std::string , std::vector< double > > > data = {
    { "MinPower" , { 10 , 10 , 10 } } , { "MaxPower" , { 100 , 100 , 100 } } ,
    { "LinearTerm" , { -10 , -10 , -10 } } };
   if( given ) {
    data.push_back( { "MinReactivePower" , { -20 , -20 , -20 } } );
    data.push_back( { "MaxReactivePower" , { 30 , 30 , 30 } } );
    }
   auto tub = new_TU_vec( 3 , data , 2 , 50 , 1 , 1 );
   tub->set_reactive_power( true );
   generate_all_wf( tub , wf );
   std::vector< double > rt( 3 , given ? 1 : -1 );
   tub->set_reactive_linear_term( Block::MF_dbl_sp( rt ) , Range( 0 , 3 ) );
   const double value = given ? -3060 : -3000;
   const auto what = std::string( "reactive power, " ) +
                     ( given ? "bounds -20 and 30" : "no bounds" ) +
                     ", wf " + std::to_string( wf );
   if( ! sname.empty() ) {
    const auto v = milp_value( tub , sname );
    check( close( v , value ) , what + ": " + sname + " gives " + str( v ) +
           " instead of " + str( value ) );
    }
   check_all_DP_wf( tub , value , what , wf );
   delete tub;
   }

 auto tub = new_TU_vec( 4 , { { "MinPower" , { 10 , 10 , 10 , 10 } } ,
                              { "MaxPower" , { 100 , 100 , 100 , 100 } } } ,
                        1 , 50 , 3 , 1 );
 generate_all( tub );
 auto fx = tub->get_static_constraint_v< BoxConstraint >(
                                       "Commitment_fixed_to_one_Thermal" );
 check( fx && ( fx->size() == 2 ) ,
        "commitment fixed to one: " +
        std::to_string( fx ? fx->size() : 0 ) + " rows, not 2" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* The bounds of the node injections given to the NetworkBlock follow the
 * scale and the kappa of the units after the generation, as a fresh load
 * would compute them: in a UCBlock on two nodes, unit 0 at node 0 scaled
 * to 3 and the kappa of unit 1 at node 1 set to 2; and a NetworkBlock
 * whose rows of the bounds are generated (ECNetworkBlock) rewrites them. */

static void test_node_injection_bounds( void )
{
 auto g = write_UC_two_nodes( 1 , { 10 , 60 } );
 auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
 check( uc , "node injection bounds: the UCBlock is not read" );
 if( uc ) {
  generate_all( uc );
  auto fs = new WeightFakeSolver();
  uc->register_Solver( fs );
  auto nb = uc->get_network_block( 0 );
  // node 0: unit 0 (100); node 1: units 1 and 2 (100) and the slack (1000)
  check( close( nb->get_max_node_injection( 0 )[ 0 ] , 100 ) &&
         close( nb->get_max_node_injection( 0 )[ 1 ] , 1200 ) ,
         "node injection bounds: not 100 and 1200 at load" );
  uc->get_unit_block( 0 )->replicate( 3 , eModBlck , eModBlck );
  check( close( nb->get_max_node_injection( 0 )[ 0 ] , 300 ) ,
         "node injection bounds: node 0 has " +
         str( nb->get_max_node_injection( 0 )[ 0 ] ) +
         " after the scale 3 of its unit, not 300" );
  static_cast< IntermittentUnitBlock * >( uc->get_unit_block( 1 ) )->
   set_kappa( 2 , eModBlck , eModBlck );
  check( close( nb->get_max_node_injection( 0 )[ 1 ] , 1300 ) ,
         "node injection bounds: node 1 has " +
         str( nb->get_max_node_injection( 0 )[ 1 ] ) +
         " after the kappa 2 of unit 1, not 1300" );
  uc->unregister_Solver( fs , true );
  delete uc;
  }

 auto e = new_group( "EC" , true );
 e.putAtt( "type" , "ECNetworkBlock" );
 auto I = e.addDim( "NumberIntervals" , 2 );
 auto N = e.addDim( "NumberNodes" , 2 );
 put( e , "BuyPrice" , I , { 3 , 4 } );
 put( e , "SellPrice" , I , { 1 , 1 } );
 put( e , "PeakTariff" , 2 );
 put( e , "ActiveDemand" , { I , N } , { 5 , 6 , 7 , 8 } );
 auto ec = dynamic_cast< NetworkBlock * >( Block::new_Block( e ) );
 check( ec , "node injection bounds, EC: not read" );
 if( ec ) {
  for( Index i = 0 ; i < 2 ; ++i )
   for( Index n = 0 ; n < 2 ; ++n ) {
    ec->set_min_node_injection( -10 , n , i );
    ec->set_max_node_injection( 10 , n , i );
    }
  generate_all( ec );
  ec->set_min_node_injection( -7 , 1 , 1 );
  ec->set_max_node_injection( 9 , 0 , 1 );
  auto b = ec->get_static_constraint< BoxConstraint , 2 >(
                                  "Node_Injection_Bound_Const_Network" );
  check( b && ( ( *b )[ 1 ][ 1 ].get_lhs() == -7 ) &&
         ( ( *b )[ 0 ][ 1 ].get_rhs() == 9 ) &&
         ( ( *b )[ 0 ][ 0 ].get_rhs() == 10 ) ,
         "node injection bounds, EC: the rows do not follow the bounds" );
  delete ec;
  }
 }

/*--------------------------------------------------------------------------*/
/* The rows of the inertia and of the reserves of a zone hold the Variable
 * node by node, so that those of a unit with generators at two nodes are
 * not consecutive: a HydroUnitBlock with arcs at nodes 0 and 1 (inertia 2
 * and 3) and an IntermittentUnitBlock at node 0 (inertia 1) in one zone,
 * the inertia of the arcs set to 5 and 7 after the generation, give 5, 7
 * and 1. A secondary zone over two nodes, its units scaled after the
 * generation, gives each unit its scale. */

static void test_zone_rows_two_nodes( void )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 2 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto L = g.addDim( "NumberLines" , 1 );
 auto G = g.addDim( "NumberElectricalGenerators" , 3 );
 auto Z = g.addDim( "NumberInertiaZones" , 1 );
 put_int( g , "StartLine" , L , { 0 } );
 put_int( g , "EndLine" , L , { 1 } );
 put( g , "MinPowerFlow" , L , { -30 } );
 put( g , "MaxPowerFlow" , L , { 30 } );
 put( g , "ActivePowerDemand" , { N , TH } , { 5 , 5 } );
 put( g , "InertiaDemand" , { Z , TH } , { 40 } );
 put_int( g , "GeneratorNode" , G , { 0 , 1 , 0 } );
 HUData d;
 d.A = 2;
 d.start = { 0 , 0 };
 d.end = { 1 , 1 };
 d.maxF = { 10 , 10 };
 d.maxP = { 10 , 10 };
 d.lin = { 1 , 1 };
 d.inertia = { 2 , 3 };
 d.initV = { 100 };
 d.maxV = { 1000 };
 d.inflows = { 0 };
 write_HU( g.addGroup( "UnitBlock_0" ) , d );
 auto u = g.addGroup( "UnitBlock_1" );
 u.putAtt( "type" , "IntermittentUnitBlock" );
 put( u , "MaxPower" , 100.0 );
 put( u , "ActivePowerCost" , 50.0 );
 put( u , "InertiaPower" , 1.0 );

 auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
 check( uc , "zone rows, two nodes: the UCBlock is not read" );
 if( uc ) {
  generate_all( uc );
  auto fs = new WeightFakeSolver();
  uc->register_Solver( fs );
  auto hub = static_cast< HydroUnitBlock * >( uc->get_unit_block( 0 ) );
  std::vector< double > val = { 5 , 7 };
  hub->set_inertia_power( Block::MF_dbl_sp( val ) , Range( 0 , 2 ) );
  auto ub = static_cast< UnitBlock * >( hub );
  const auto c0 = inertia_coef( uc , ub->get_active_power( 0 ) );
  const auto c1 = inertia_coef( uc , ub->get_active_power( 1 ) );
  const auto c2 = inertia_coef( uc ,
                          uc->get_unit_block( 1 )->get_active_power( 0 ) );
  check( close( c0 , 5 ) && close( c1 , 7 ) && close( c2 , 1 ) ,
         "zone rows, two nodes: inertia coefficients " + str( c0 ) + ", " +
         str( c1 ) + " and " + str( c2 ) + " instead of 5, 7 and 1" );
  uc->unregister_Solver( fs , true );
  delete uc;
  }

 auto s = write_UC_two_nodes( 1 , { 10 , 60 } );
 auto SZ = s.addDim( "NumberSecondaryZones" , 1 );
 put( s , "SecondaryDemand" , { SZ , s.getDim( "TimeHorizon" ) } , { 5 } );
 auto us = dynamic_cast< UCBlock * >( Block::new_Block( s ) );
 check( us , "zone rows, secondary: the UCBlock is not read" );
 if( us ) {
  generate_all( us );
  auto fs = new WeightFakeSolver();
  us->register_Solver( fs );
  const auto & row = us->get_const_secondary_demand_constraints()[ 0 ][ 0 ];
  us->get_unit_block( 1 )->replicate( 0.5 , eModBlck , eModBlck );
  us->get_unit_block( 0 )->replicate( 3 , eModBlck , eModBlck );
  check( close( coef_of( us , row , 0 ) , 1 ) &&
         close( coef_of( us , row , 1 ) , 1 ) &&
         ( us->get_unit_block( 0 )->get_constraints_weight() == 3 ) &&
         ( us->get_unit_block( 1 )->get_constraints_weight() == 0.5 ) ,
         "zone rows, secondary: coefficients " +
         str( coef_of( us , row , 0 ) ) + " and " +
         str( coef_of( us , row , 1 ) ) + " instead of 1 and 1 (one copy), "
         "or weights other than 3 and 0.5" );
  us->unregister_Solver( fs , true );
  delete us;
  }
 }

/*--------------------------------------------------------------------------*/
/* BatteryUnitBlock: with one instant and the cyclic balance the storage
 * level is once in the row of instant 0, with coefficient 1 minus the
 * standing loss; an infinite MinStorage stays infinite whatever kappa is
 * (also 0), and with a design variable it gives that variable no (infinite
 * or NaN) coefficient, the row being free on that side; the :MILPSolver
 * gives -50 and -497 to the first and the last. SlackUnitBlock with the
 * reactive power and no bound of it has the rows of its absolute value,
 * the reactive power being 0. */

static void test_storage_infinite_bounds( void )
{
 const auto sname = milp_solver();
 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MaxStorage" , { 100 } } , { "MaxPower" , { 50 } } ,
    { "MinPower" , { -50 } } , { "Cost" , { -5 } } };

 auto data = base;
 data.push_back( { "MinStorage" , { 0 } } );
 data.push_back( { "InitialStorage" , { -1 } } );
 data.push_back( { "StandingBatteryRho" , { 0.9 } } );
 if( auto bu = new_BU( 1 , data ) ) {
  generate_all( bu );
  const auto & bal = bu->get_storage_balance_constraints();
  const auto sl = & bu->get_storage_level()[ 0 ];
  Index n = 0;
  for( Index k = 0 ;
       ( ! bal.empty() ) && ( k < bal[ 0 ].get_num_active_var() ) ; ++k )
   if( bal[ 0 ].get_active_var( k ) == sl )
    ++n;
  check( ( n == 1 ) && close( row_coef( bal[ 0 ] , sl ) , 0.1 ) ,
         "battery, one instant, cyclic: the level is " + std::to_string( n ) +
         " times in the row, coefficient " +
         str( row_coef( bal[ 0 ] , sl ) ) );
  if( ! sname.empty() ) {
   const auto v = milp_value( bu , sname );
   check( close( v , -50 ) , "battery, one instant, cyclic: " + sname +
          " gives " + str( v ) + " instead of -50" );
   }
  delete bu;
  }
 else
  check( false , "battery, one instant, cyclic: not read" );

 for( int design = 0 ; design < 2 ; ++design ) {
  auto data2 = base;
  data2.push_back( { "MinStorage" , { -INF , -INF } } );
  data2.push_back( { "InitialStorage" , { 0 } } );
  data2.push_back( { "Kappa" , { design ? 1.0 : 0.0 } } );
  if( design )
   data2.push_back( { "BatteryInvestmentCost" , { 3 } } );
  for( auto & dd : data2 )  // the per-instant data over 2 instants
   if( ( dd.second.size() == 1 ) && ( dd.first != "InitialStorage" ) &&
       ( dd.first != "Kappa" ) && ( dd.first != "BatteryInvestmentCost" ) ) {
    const double v0 = dd.second[ 0 ];  // assign() takes no reference into it
    dd.second.assign( 2 , v0 );
    }
  const auto what = std::string( "battery, MinStorage -inf, " ) +
                    ( design ? "design" : "kappa 0" );
  auto bu = new_BU( 2 , data2 );
  if( ! bu ) {
   check( false , what + ": not read" );
   continue;
   }
  generate_all( bu );
  if( design ) {
   auto rows = bu->get_static_constraint< FRowConstraint , 2 >(
                                         "StorageLevel_Design_Battery" );
   bool ok = rows && ( rows->num_elements() > 0 );
   if( ok )
    for( auto it = rows->data() ; it != rows->data() + rows->num_elements() ;
         ++it ) {
     auto lf = static_cast< const LinearFunction * >( it->get_function() );
     for( const auto & vp : lf->get_v_var() )
      ok = ok && std::isfinite( vp.second );
     }
   ok = ok && ( ( *rows )[ 0 ][ 0 ].get_lhs() == -INF );
   check( ok , what + ": an infinite or NaN coefficient, or a bound row" );
   if( ! sname.empty() ) {
    const auto v = milp_value( bu , sname );
    check( close( v , -497 ) , what + ": " + sname + " gives " + str( v ) +
           " instead of -497" );
    }
   }
  else {
   const auto & sb = bu->get_storage_level_bounds();
   check( ( sb.size() == 2 ) && ( sb[ 0 ].get_lhs() == -INF ) ,
          what + ": the lower bound of the level is " +
          str( sb.empty() ? 0 : sb[ 0 ].get_lhs() ) );
   }
  delete bu;
  }

 auto g = new_group( "SU" , true );
 g.putAtt( "type" , "SlackUnitBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 put( g , "MaxPower" , T , { 50 , 50 } );
 put( g , "ActivePowerCost" , T , { 10 , 10 } );
 auto sb = dynamic_cast< SlackUnitBlock * >( Block::new_Block( g ) );
 if( sb ) {
  sb->set_reactive_power( true );
  generate_all( sb );
  auto ab = sb->get_static_constraint_v< FRowConstraint >(
                                                   "Lin_of_Abs_Reactive" );
  auto qb = sb->get_static_constraint_v< BoxConstraint >(
                                            "ReactivePowerBound_thermal" );
  check( ab && ( ab->size() == 4 ) && qb && ( qb->size() == 2 ) &&
         ( ( *qb )[ 0 ].get_lhs() == 0 ) && ( ( *qb )[ 0 ].get_rhs() == 0 ) ,
         "slack, reactive power with no bound: the rows are not there, or "
         "do not hold it at 0" );
  delete sb;
  }
 else
  check( false , "slack, reactive power with no bound: not read" );
 }

/*--------------------------------------------------------------------------*/
/* The flows of an ACNetworkBlock are one group of static Variable, the one
 * that holds all of them, and no other group holds them. */

static void test_ac_flow_group( void )
{
 auto g = new_group( "AC" , true );
 g.putAtt( "type" , "ACNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 put_int( g , "StartLine" , L , { 0 , 1 } );
 put_int( g , "EndLine" , L , { 1 , 2 } );
 put( g , "MinPowerFlow" , L , { -5 , -6 } );
 put( g , "MaxPowerFlow" , L , { 5 , 6 } );
 put( g , "LineSusceptance" , L , { 0 , 2 } );
 put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
 put( g , "LineReactance" , L , { 0.1 , 0.2 } );
 put( g , "LineResistance" , L , { 0.01 , 0.02 } );
 put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 , 1.1 } );
 put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 , 0.9 } );
 put( g , "ReactiveDemand" , N , { 0.5 , 0.5 , 0.5 } );
 auto ac = dynamic_cast< ACNetworkBlock * >( Block::new_Block( g ) );
 check( ac , "AC flows: not read" );
 if( ! ac )
  return;
 ac->generate_abstract_variables();
 auto f = ac->get_static_variable_v< ColVariable >( "v_power_flow_real" );
 Index holders = 0;
 for( Index i = 0 ; i < ac->get_number_static_variables() ; ++i )
  if( f && ( ac->get_static_variable_v< ColVariable >( i ) == f ) )
   ++holders;
 check( f && ( f->size() == 4 ) && ( holders == 1 ) ,
        "AC flows: " + std::to_string( holders ) + " groups hold the " +
        std::to_string( f ? f->size() : 0 ) + " flows" );
 delete ac;
 }

/*--------------------------------------------------------------------------*/
/*------------------- THERMAL: EDGE CASES OF THE ROWS ----------------------*/
/*--------------------------------------------------------------------------*/
/* A ThermalUnitBlock or a NuclearUnitBlock written from per-instant vectors
 * and named scalars, so that every datum can change with the instant or be
 * left out; the vectors are written over "NumberIntervals" = T, the bands
 * (if any) over "NumberPowerBands". */

static ThermalUnitBlock * new_unit_gen(
 bool nuclear , Index T ,
 const std::vector< std::pair< std::string , std::vector< double > > > & vecs ,
 const std::vector< std::pair< std::string , double > > & dbls ,
 const std::vector< std::pair< std::string , int > > & ints ,
 const std::vector< std::pair< std::string , unsigned int > > & uints ,
 const std::vector< double > & bands = { } )
{
 auto g = new_group( "TUg" , true );
 g.putAtt( "type" , nuclear ? "NuclearUnitBlock" : "ThermalUnitBlock" );
 g.addDim( "TimeHorizon" , T );
 auto NI = g.addDim( "NumberIntervals" , T );
 for( const auto & nv : vecs )
  put( g , nv.first , NI , nv.second );
 for( const auto & nv : dbls )
  put( g , nv.first , nv.second );
 for( const auto & nv : ints )
  put_int( g , nv.first , nv.second );
 for( const auto & nv : uints )
  put_uint( g , nv.first , nv.second );
 if( ! bands.empty() ) {
  auto nb = g.addDim( "NumberPowerBands" , bands.size() );
  put( g , "PowerBands" , nb , bands );
  }
 auto tub = dynamic_cast< ThermalUnitBlock * >( Block::new_Block( g ) );
 if( ! tub )
  throw( std::logic_error( "new_unit_gen: no ThermalUnitBlock built" ) );
 return( tub );
 }

/*--------------------------------------------------------------------------*/
/// the value of the unit in every formulation (MILP, if a :MILPSolver is
/// there) and with every DP Solver, against the expected one

static void check_all_forms( const std::function< ThermalUnitBlock *( void )
                             > & make , double expected ,
                             const std::string & what ,
                             std::vector< int > forms = { 0 , 1 , 2 , 3 ,
                                                          4 , 5 , 6 } )
{
 const auto sname = milp_solver();
 for( int wf : forms ) {
  auto tub = make();
  generate_all_wf( tub , wf );
  const auto who = what + ", wf " + std::to_string( wf );
  if( ! sname.empty() ) {
   const auto v = milp_value( tub , sname );
   check( close( v , expected ) , who + ": " + sname + " gives " + str( v ) +
          " instead of " + str( expected ) );
   }
  check_all_DP_wf( tub , expected , who , wf );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The minimum up and down times over a horizon shorter than them: on since
 * 5 instants with the minimum up time 5 over T = 4, the unit may shut down
 * at 0 and start again at 1 (minimum down time 1), but then it has to stay
 * on to the end of the horizon, a run of 2 instants that ends inside it
 * being shorter than the minimum up time even if no window of 5 instants
 * fits in the horizon (the optimum -190, the run of 2 giving -200); the
 * same for the minimum down time with a unit off since 5 instants (-180,
 * the restart after 2 instants giving -200). Every formulation and both DP
 * Solvers, against the brute force. */

static void test_thermal_short_horizon_min_up_down( void )
{
 TUData d;
 d.T = 4;
 d.minP = 1;
 d.maxP = d.ru = d.rd = d.su = d.sd = 10;
 d.initUD = 5;
 d.initP = 5;
 d.minUp = 5;
 d.minDown = 1;
 d.lin = { 10 , -10 , -10 , 10 };
 const std::vector< int > free( d.T , -1 );
 check( close( brute_force( d , free ) , -190 ) ,
        "short horizon, minimum up time: the brute force gives " +
        str( brute_force( d , free ) ) + " instead of -190" );
 check_all_forms( [ & ]() { return( new_TU( d ) ); } , -190 ,
                  "short horizon, minimum up time 5 over T = 4" );

 d.initUD = -5;
 d.minUp = 1;
 d.minDown = 5;
 d.lin = { -10 , 10 , 10 , -10 };
 check( close( brute_force( d , free ) , -180 ) ,
        "short horizon, minimum down time: the brute force gives " +
        str( brute_force( d , free ) ) + " instead of -180" );
 check_all_forms( [ & ]() { return( new_TU( d ) ); } , -180 ,
                  "short horizon, minimum down time 5 over T = 4" );
 }

/*--------------------------------------------------------------------------*/
/* The multi-step ramp rows of the SUSD formulation with bounds that change
 * in time: an outage at 2 (Availability 0) of a unit on at 100 with the
 * ramp-up 20, which then restarts from 0 and reaches at most 20 at 3
 * (-200; the rows that start at the outage instant are not implied by the
 * bounds there); and a minimum power that drops from 90 to 10 at 2 with the
 * ramp-down 20, which keeps the output at least 70 at 2 and 50 at 3 (500,
 * a shut-down being too expensive).
 * Every formulation and both DP Solvers. */

static void test_thermal_SUSD_varying_bounds( void )
{
 check_all_forms( []() {
   return( new_unit_gen( false , 4 ,
           { { "MinPower" , { 0 , 0 , 0 , 0 } } ,
             { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
             { "Availability" , { 1 , 1 , 0 , 1 } } ,
             { "DeltaRampUp" , { 20 , 20 , 20 , 20 } } ,
             { "DeltaRampDown" , { 100 , 100 , 100 , 100 } } ,
             { "StartUpLimit" , { 100 , 100 , 0 , 100 } } ,
             { "ShutDownLimit" , { 100 , 100 , 0 , 0 } } ,
             { "LinearTerm" , { 0 , 0 , 0 , -10 } } ,
             { "StartUpCost" , { 0 , 0 , 0 , 10000 } } } ,
           { { "InitialPower" , 100 } } , { { "InitUpDownTime" , 2 } } ,
           { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) ); } ,
   -200 , "SUSD ramps, outage at 2" );

 check_all_forms( []() {
   return( new_unit_gen( false , 4 ,
           { { "MinPower" , { 90 , 90 , 10 , 10 } } ,
             { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
             { "DeltaRampUp" , { 100 , 100 , 100 , 100 } } ,
             { "DeltaRampDown" , { 20 , 20 , 20 , 20 } } ,
             { "LinearTerm" , { 0 , 0 , 0 , 10 } } ,
             { "ShutDownCost" , { 1e4 , 1e4 , 1e4 , 1e4 } } } ,
           { { "InitialPower" , 100 } } , { { "InitUpDownTime" , 2 } } ,
           { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) ); } ,
   500 , "SUSD ramps, minimum power from 90 to 10" );
 }

/*--------------------------------------------------------------------------*/
/* The ramps of the bound rows of the T formulation equal to 0: a unit that
 * cannot move from the start-up limit 30 (DeltaRampUp 0) is generated with
 * no division by 0 and its value is the one of every other formulation. */

static void test_thermal_zero_ramp( void )
{
 check_all_forms( []() {
   return( new_unit_gen( false , 3 ,
           { { "MinPower" , { 10 , 10 , 10 } } ,
             { "MaxPower" , { 100 , 100 , 100 } } ,
             { "DeltaRampUp" , { 0 , 0 , 0 } } ,
             { "DeltaRampDown" , { 0 , 0 , 0 } } ,
             { "StartUpLimit" , { 30 , 30 , 30 } } ,
             { "ShutDownLimit" , { 30 , 30 , 30 } } ,
             { "LinearTerm" , { -1 , -1 , -1 } } } ,
           { } , { { "InitUpDownTime" , -1 } } ,
           { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) ); } ,
   -90 , "zero ramps" );
 }

/*--------------------------------------------------------------------------*/
/* InitialPower changed after the generation without ramp data, across
 * ShutDownLimit[ 0 ] (50): the unit may shut down at 0 iff InitialPower <=
 * ShutDownLimit[ 0 ], in every formulation, and the change is accepted both
 * after the Variable alone and after the Constraint are generated; with
 * the rows, the dynamic programming Solver (which read the new value)
 * give the value of a fresh load with a schedule that satisfies them: 0
 * with InitialPower 45, the unit shutting down at 0, and 10 with 60, the
 * unit on at 0 at MinPower and off from 1 on. */

static void test_thermal_initial_power_no_ramps( void )
{
 auto make = []() {
  return( new_unit_gen( false , 3 ,
          { { "MinPower" , { 10 , 10 , 10 } } ,
            { "MaxPower" , { 100 , 100 , 100 } } ,
            { "ShutDownLimit" , { 50 , 50 , 50 } } ,
            { "LinearTerm" , { 1 , 1 , 1 } } } ,
          { { "InitialPower" , 40 } } , { { "InitUpDownTime" , 2 } } ,
          { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) );
  };
 for( int wf = 0 ; wf < 7 ; ++wf )
  for( int what = 0 ; what < 2 ; ++what ) {
   auto tub = make();
   SimpleConfiguration< int > f( wf );
   tub->generate_abstract_variables( & f );
   if( what ) {
    tub->generate_abstract_constraints();
    tub->generate_objective();
    }
   const auto who = std::string( "InitialPower, no ramps, wf " ) +
                    std::to_string( wf ) + ( what ? ", all" : ", Variable" );
   std::vector< double > ip = { 45 };
   bool thrown = false;
   try {
    tub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( ( ! thrown ) && ( tub->get_initial_power() == 45 ) ,
          who + ": 40 -> 45 refused" );
   if( what )
    check_all_DP_wf( tub , 0 , who + ", 45" , wf );
   ip = { 60 };
   thrown = false;
   try {
    tub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( ( ! thrown ) && ( tub->get_initial_power() == 60 ) ,
          who + ": 45 -> 60 refused" );
   if( what )
    check_all_DP_wf( tub , 10 , who + ", 60" , wf );
   delete tub;
   }

 // a NuclearUnitBlock with its Variable alone: the change is accepted
 auto nub = new_unit_gen( true , 3 ,
                          { { "MinPower" , { 10 , 10 , 10 } } ,
                            { "MaxPower" , { 100 , 100 , 100 } } ,
                            { "DeltaRampUp" , { 20 , 20 , 20 } } ,
                            { "DeltaRampDown" , { 20 , 20 , 20 } } ,
                            { "ModulationDeltaRampUp" , { 20 , 20 , 20 } } ,
                            { "ModulationDeltaRampDown" , { 20 , 20 , 20 } } ,
                            { "LinearTerm" , { 1 , 1 , 1 } } } ,
                          { { "InitialPower" , 40 } } ,
                          { { "InitUpDownTime" , 2 } } ,
                          { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } ,
                            { "ModulationTime" , 2 } ,
                            { "InitModulation" , 2 } } );
 nub->generate_abstract_variables();
 std::vector< double > ip = { 45 };
 bool thrown = false;
 try {
  nub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
  }
 catch( std::exception & ) {
  thrown = true;
  }
 check( ( ! thrown ) && ( nub->get_initial_power() == 45 ) ,
        "InitialPower of a NuclearUnitBlock with the Variable alone: "
        "refused" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The shut-down at 0 of a unit on before the horizon, whose minimum up
 * time is over (InitUpDownTime 2, MinUpTime 1), with the default
 * ShutDownLimit (MinPower, 10) and a positive price, so that the unit wants
 * to be off: the output before a shut-down is at most the shut-down limit,
 * hence with InitialPower 80 the unit cannot shut down at 0 and it is on at
 * 0 at its minimum power, off from 1 on (100), without ramp data ("sd0")
 * and with a ramp-down that does not bind ("sd0r"); with InitialPower 10
 * it shuts down at 0 (0, "sd0e"); with a ramp-down of 30 it goes down
 * 80 -> 50 -> 20 -> 10 and shuts down at 3 (800, "sd0d"). The same value in
 * every formulation (with a :MILPSolver, if there is one) and with every
 * dynamic programming Solver. */

static void test_thermal_shut_down_at_zero( void )
{
 struct Case {
  const char * name;
  double ip;            // InitialPower
  double rd;            // DeltaRampDown, if > 0
  double value;
  };
 for( const auto & c : { Case{ "sd0" , 80 , 0 , 100 } ,
                         Case{ "sd0r" , 80 , 200 , 100 } ,
                         Case{ "sd0e" , 10 , 0 , 0 } ,
                         Case{ "sd0d" , 80 , 30 , 800 } } )
  check_all_forms( [ & ]() {
   std::vector< std::pair< std::string , std::vector< double > > > v = {
    { "MinPower" , { 10 , 10 , 10 , 10 } } ,
    { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
    { "LinearTerm" , { 10 , 10 , 10 , 10 } } };
   if( c.rd > 0 )
    v.push_back( { "DeltaRampDown" , std::vector< double >( 4 , c.rd ) } );
   return( new_unit_gen( false , 4 , v , { { "InitialPower" , c.ip } } ,
                         { { "InitUpDownTime" , 2 } } ,
                         { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) );
   } , c.value , std::string( "shut-down at 0, " ) + c.name );
 }

/*--------------------------------------------------------------------------*/
/* A unit on before the horizon whose InitialPower (80) is above MaxPower at
 * every instant, without ramp data and with the default limits: no row
 * limits the move from InitialPower, the unit cannot shut down at 0 (80 is
 * above ShutDownLimit[ 0 ]), so it is on at 0 at its minimum power and off
 * from 1 on. Unavailable over the whole horizon (MinPower = MaxPower = 0,
 * "ip>mx0"): value 0; MaxPower 50 and MinPower 10 ("ip>mx"): value 100.
 * The same value in every formulation and with every dynamic programming
 * Solver, which must not take the largest MaxPower as the ramp the move
 * from InitialPower is limited by. */

static void test_thermal_initial_power_above_max( void )
{
 struct Case {
  const char * name;
  double mn;            // MinPower
  double mx;            // MaxPower
  double value;
  };
 for( const auto & c : { Case{ "ip>mx0" , 0 , 0 , 0 } ,
                         Case{ "ip>mx" , 10 , 50 , 100 } } )
  check_all_forms( [ & ]() {
   return( new_unit_gen( false , 4 ,
                         { { "MinPower" , std::vector< double >( 4 , c.mn ) } ,
                           { "MaxPower" , std::vector< double >( 4 , c.mx ) } ,
                           { "LinearTerm" , { 10 , 10 , 10 , 10 } } } ,
                         { { "InitialPower" , 80 } } ,
                         { { "InitUpDownTime" , 2 } } ,
                         { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) );
   } , c.value , std::string( "InitialPower above MaxPower, " ) + c.name );
 }

/*--------------------------------------------------------------------------*/
/* The unit of test_thermal_initial_power_above_max() ("ip>mx"), without
 * ramp data, with InitialPower 40 changed to 80 by set_initial_power()
 * between two compute() of the same dynamic programming Solver. Both are
 * above ShutDownLimit[ 0 ] (MinPower 10), so the unit is on at 0 at its
 * minimum power and off from 1 on, value 100, the move from InitialPower
 * being free; a Solver that keeps the ramp 50 it took for InitialPower 40
 * needs p_0 >= 30 at 80, and then p_1 = 10 to shut down, value 400. */

static void test_thermal_initial_power_above_max_change( void )
{
 for( const auto & s : THERMAL_DP ) {
  const auto what = "InitialPower 40 -> 80 above MaxPower, " + s;
  auto tub = new_unit_gen( false , 4 ,
                           { { "MinPower" , std::vector< double >( 4 , 10 ) } ,
                             { "MaxPower" , std::vector< double >( 4 , 50 ) } ,
                             { "LinearTerm" , { 10 , 10 , 10 , 10 } } } ,
                           { { "InitialPower" , 40 } } ,
                           { { "InitUpDownTime" , 2 } } ,
                           { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } );
  auto slv = new_DP( s );
  tub->register_Solver( slv );
  try {
   auto status = slv->compute();
   check( ( status == Solver::kOK ) && close( slv->get_ub() , 100 ) ,
          what + ", at 40: status " + std::to_string( status ) +
          ", value " + str( slv->get_ub() ) + " instead of 100" );
   std::vector< double > val = { 80 };
   tub->set_initial_power( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
   status = slv->compute();
   check( ( status == Solver::kOK ) && close( slv->get_ub() , 100 ) ,
          what + ", at 80: status " + std::to_string( status ) +
          ", value " + str( slv->get_ub() ) + " instead of 100" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  tub->unregister_Solver( slv , true );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The setters of the data of a ThermalUnitBlock with a Subset given out of
 * order (ordered = false): each value goes with the instant it is given
 * with, e.g., MaxPower 60 at 4 and 140 at 1 for the Subset { 4 , 1 } and
 * the values { 60 , 140 }, for the ten setters that take a Subset. */

static void test_thermal_unordered_subset( void )
{
 const Index T = 6;
 auto cst = [ & ]( double v ) { return( std::vector< double >( T , v ) ); };
 auto tub = new_unit_gen( false , T ,
                          { { "MinPower" , cst( 10 ) } ,
                            { "MaxPower" , cst( 100 ) } ,
                            { "Availability" , cst( 1 ) } ,
                            { "LinearTerm" , cst( 1 ) } ,
                            { "QuadTerm" , cst( 0.1 ) } ,
                            { "ConstTerm" , cst( 5 ) } ,
                            { "StartUpCost" , cst( 7 ) } ,
                            { "ShutDownCost" , cst( 3 ) } ,
                            { "ReactiveLinearTerm" , cst( 2 ) } ,
                            { "PrimaryRho" , cst( 0.1 ) } ,
                            { "SecondaryRho" , cst( 0.1 ) } ,
                            { "PrimarySpinningReserveCost" , cst( 1 ) } ,
                            { "SecondarySpinningReserveCost" ,
                              cst( 1 ) } } ,
                          { } , { { "InitUpDownTime" , -1 } } ,
                          { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } );

 using Setter = std::function< void( Block::MF_dbl_sp , Subset && ) >;
 using Getter = std::function< const std::vector< double > & ( void ) >;
 struct S {
  const char * name;
  Setter set;
  Getter get;
  std::vector< double > val;  // the values for the instants 4 and 1
  };
 std::vector< S > setters = {
  { "MaxPower" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_maximum_power( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_max_power() ); } , { 60 , 140 } } ,
  { "Availability" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_availability( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_availability() ); } , { 0.5 , 0.8 } } ,
  { "StartUpCost" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_startup_costs( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_start_up_cost() ); } , { 11 , 13 } } ,
  { "ShutDownCost" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_shutdown_costs( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_shut_down_cost() ); } , { 4 , 6 } } ,
  { "ConstTerm" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_const_term( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_const_term() ); } , { 8 , 9 } } ,
  { "LinearTerm" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_linear_term( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_linear_term() ); } , { -2 , 3 } } ,
  { "ReactiveLinearTerm" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_reactive_linear_term( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_reactive_linear_term() ); } , { -4 , 5 } } ,
  { "QuadTerm" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_quad_term( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_quad_term() ); } , { 0.2 , 0.3 } } ,
  { "PrimarySpinningReserveCost" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_primary_spinning_reserve_cost( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_primary_spinning_reserve_cost() ); } , { 2 , 4 } } ,
  { "SecondarySpinningReserveCost" ,
    [ & ]( Block::MF_dbl_sp v , Subset && s ) {
     tub->set_secondary_spinning_reserve_cost( v , std::move( s ) ); } ,
    [ & ]() -> const std::vector< double > & {
     return( tub->get_secondary_spinning_reserve_cost() ); } ,
    { 6 , 8 } } };

 for( auto & st : setters ) {
  st.set( Block::MF_dbl_sp( st.val ) , Subset( { 4 , 1 } ) );
  const auto & v = st.get();
  check( ( v.size() == T ) && ( v[ 4 ] == st.val[ 0 ] ) &&
         ( v[ 1 ] == st.val[ 1 ] ) ,
         std::string( "unordered Subset, " ) + st.name + ": [ 4 ] = " +
         ( v.size() == T ? str( v[ 4 ] ) : std::string( "?" ) ) +
         ", [ 1 ] = " + ( v.size() == T ? str( v[ 1 ] ) :
                                           std::string( "?" ) ) +
         " instead of " + str( st.val[ 0 ] ) + ", " + str( st.val[ 1 ] ) );
  }
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* The costs of the reserves and of the shut-down set before the Variable
 * are generated: a reserve cost set before set_reserve_vars() and before
 * the generation is in the Objective; after the generation, a unit with no
 * reserve Variable ignores it; a nonzero shut-down cost of a unit generated
 * without the shut-down term is refused and leaves the data as they are. */

static void test_thermal_cost_order( void )
{
 auto make = []() {
  return( new_unit_gen( false , 2 ,
          { { "MinPower" , { 10 , 10 } } , { "MaxPower" , { 100 , 100 } } ,
            { "LinearTerm" , { 1 , 1 } } ,
            { "PrimaryRho" , { 0.1 , 0.1 } } ,
            { "SecondaryRho" , { 0.1 , 0.1 } } } ,
          { { "InitialPower" , 50 } } , { { "InitUpDownTime" , 2 } } ,
          { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) );
  };

 auto tub = make();
 std::vector< double > c = { -3 , -4 };
 tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( c ) ,
                                         Range( 0 , 2 ) );
 tub->set_secondary_spinning_reserve_cost( Block::MF_dbl_sp( c ) ,
                                           Range( 0 , 2 ) );
 tub->set_reserve_vars( 3 );
 generate_all( tub );
 auto pr = tub->get_primary_spinning_reserve( 0 );
 auto sc = tub->get_secondary_spinning_reserve( 0 );
 check( pr && sc && in_obj( tub , pr + 1 ) && in_obj( tub , sc + 1 ) &&
        close( lin_coef( tub , pr + 1 ) , -4 ) &&
        close( lin_coef( tub , sc + 1 ) , -4 ) ,
        "reserve costs set before the generation: not in the Objective" );
 delete tub;

 tub = make();  // no reserve Variable: the cost is ignored, no throw
 generate_all( tub );
 bool thrown = false;
 try {
  tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( c ) ,
                                          Range( 0 , 2 ) );
  }
 catch( std::exception & ) {
  thrown = true;
  }
 check( ( ! thrown ) && tub->get_primary_spinning_reserve_cost().empty() ,
        "reserve cost of a unit with no reserve Variable: refused, or kept" );

 thrown = false;  // no ShutDownCost: a nonzero one refused, nothing kept
 try {
  tub->set_shutdown_costs( Block::MF_dbl_sp( c ) , Range( 0 , 2 ) );
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown && tub->get_shut_down_cost().empty() ,
        "shut-down cost of a unit with no shut-down term: not refused, or "
        "the data changed" );
 std::vector< double > z = { 0 , 0 };
 thrown = false;
 try {
  tub->set_shutdown_costs( Block::MF_dbl_sp( z ) , Range( 0 , 2 ) );
  }
 catch( std::exception & ) {
  thrown = true;
  }
 check( ! thrown , "zero shut-down cost of a unit with no shut-down term: "
        "refused" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* What the DP Solvers take from the data must be what the rows have: a unit
 * with priced reserves (PrimaryRho, SecondaryRho and negative costs) whose
 * reserve Variable are not there, the enclosing UCBlock not asking for
 * them, has no reserve reward (the value of the brute force, which has no
 * reserve, i.e., 0 for a unit with no energy cost whose reserve would be
 * worth -1 per MW); a unit with FixToMaximum produces its operational
 * maximum power, being on also at an outage instant at p = 0 (154 instead
 * of 0); a NuclearUnitBlock with PowerBands that cannot shut down at an
 * outage is on there at p = 0, in the lowest band, as for the DP Solver
 * (20, the rows with the nominal MinPower being infeasible); a deep decrease
 * fixed to 1 is refused by NuclearUnitExtDPSolver, and one fixed to 0 is
 * not. */

static void test_thermal_DP_as_rows( void )
{
 // priced reserves with no Variable - - - - - - - - - - - - - - - - - - - -
 {
  auto d = reserve_TU( 0 );  // on at 20 MW, no energy cost: the reserve
  d.lin.assign( d.T , 0 );    // of the DP would be worth -1 per MW
  d.prc.assign( d.T , -1 );
  d.src.assign( d.T , -1 );
  auto d0 = d;
  d0.prho.clear();
  d0.srho.clear();
  d0.prc.clear();
  d0.src.clear();
  const double v = brute_force( d0 , std::vector< int >( d0.T , -1 ) );
  check_all_forms( [ & ]() { return( new_TU( d ) ); } , v ,
                   "priced reserves without reserve Variable" );
  }

 // FixToMaximum, with an outage at 1 - - - - - - - - - - - - - - - - - - -
 check_all_forms( []() {
   return( new_unit_gen( false , 4 ,
           { { "MinPower" , { 1 , 1 , 1 , 1 } } ,
             { "MaxPower" , { 10 , 10 , 10 , 10 } } ,
             { "Availability" , { 1 , 0 , 1 , 1 } } ,
             { "StartUpLimit" , { 10 , 0 , 10 , 10 } } ,
             { "ShutDownLimit" , { 10 , 1 , 0 , 10 } } ,
             { "LinearTerm" , { 5 , 5 , 5 , 5 } } ,
             { "ConstTerm" , { 1 , 1 , 1 , 1 } } } ,
           { { "InitialPower" , 10 } } ,
           { { "InitUpDownTime" , 2 } , { "FixToMaximum" , 1 } } ,
           { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) ); } ,
   154 , "FixToMaximum, outage at 1" );

 // nuclear, PowerBands, outage at 1 - - - - - - - - - - - - - - - - - - - -
 auto nuclear = []( bool deep ) {
  std::vector< std::pair< std::string , std::vector< double > > > v = {
   { "MinPower" , { 10 , 10 , 10 } } , { "MaxPower" , { 50 , 50 , 50 } } ,
   { "Availability" , { 1 , 0 , 1 } } ,
   { "DeltaRampUp" , { 50 , 50 , 50 } } ,
   { "DeltaRampDown" , { 50 , 50 , 50 } } ,
   { "ModulationDeltaRampUp" , { 50 , 50 , 50 } } ,
   { "ModulationDeltaRampDown" , { 50 , 50 , 50 } } ,
   { "StartUpLimit" , { 10 , 0 , 10 } } ,
   { "ShutDownLimit" , { 10 , 10 , 0 } } ,
   { "LinearTerm" , { 1 , 1 , 1 } } ,
   { "ShutDownCost" , { 100 , 100 , 100 } } };
  if( deep ) {
   v.push_back( { "DeepDecreaseThreshold" , { 15 , 15 , 15 } } );
   v.push_back( { "DeepDecreaseGradient" , { 3 , 3 , 3 } } );
   }
  return( new_unit_gen( true , 3 , v , { { "InitialPower" , 15 } } ,
                        { { "InitUpDownTime" , 10 } } ,
                        { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } ,
                          { "ModulationTime" , 2 } ,
                          { "InitModulation" , 2 } } ,
                        deep ? std::vector< double >( )
                             : std::vector< double >( { 20 , 40 } ) ) );
  };
 check_all_forms( [ & ]() { return( nuclear( false ) ); } , 20 ,
                  "nuclear, PowerBands, outage at 1" ,
                  { int( ThermalUnitBlock::TForm ) } );

 // nuclear, deep decrease fixed - - - - - - - - - - - - - - - - - - - - - -
 for( int val : { 0 , 1 } ) {
  auto nub = static_cast< NuclearUnitBlock * >( nuclear( true ) );
  generate_all( nub );
  auto dd = nub->get_deep_decrease();
  if( ! dd ) {
   check( false , "nuclear, deep decrease: no Variable" );
   delete nub;
   continue;
   }
  dd[ 2 ].set_value( val );
  dd[ 2 ].is_fixed( true , eNoMod );
  for( const auto & sn : NUCLEAR_DP ) {
   auto slv = new_DP( sn );
   nub->register_Solver( slv );
   bool thrown = false;
   try {
    slv->compute();
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( thrown == ( val == 1 ) , "nuclear, deep decrease fixed to " +
          std::to_string( val ) + ", " + sn +
          ( val ? ": not refused" : ": refused" ) );
   nub->unregister_Solver( slv , true );
   }
  delete nub;
  }
 }

/*--------------------------------------------------------------------------*/
/* A Solution of a ThermalUnitBlock saved and written back gives a feasible
 * point of the same value in every formulation: the MILP schedule of a unit
 * that shuts down, restarts and shuts down again (and of one with the same
 * data, on to the end), saved, every Variable of the formulation then set
 * to 0.37, and the Solution written back; ThermalUnitBlock::set_solution()
 * rebuilds the path of the schedule and the power of each run in the five
 * path formulations. With PCuts (bit 8) the Variable of the cuts take the
 * square of the power, i.e., the value is that of the quadratic cost. */

static void test_thermal_solution_restore( void )
{
 const auto sname = milp_solver( true );
 if( sname.empty() ) {
  std::cout << "no :MILPSolver of a MIQP in this build, the Solution of "
            << "the formulations is not checked" << std::endl;
  return;
  }

 static const std::vector< std::string > names = {
  "u_thermal" , "p_thermal" , "v_thermal" , "w_thermal" , "pr_thermal" ,
  "sc_thermal" , "y_plus_thermal" , "y_minus_thermal" , "p_h_k_thermal" ,
  "p_h_thermal" , "p_k_thermal" , "z_thermal" , "z_h_k_thermal" ,
  "z_h_thermal" , "z_k_thermal" , "teta_thermal" };

 TUData base;
 base.T = 6;
 base.minP = 2;
 base.maxP = 10;
 base.ru = base.rd = 4;
 base.su = base.sd = 6;
 base.initUD = 3;
 base.initP = 5;
 base.minUp = 2;
 base.minDown = 1;
 base.lin = { 4 , 4 , -6 , -6 , 4 , -3 };
 base.quad = { 0.1 , 0.1 , 0.1 , 0.1 , 0.1 , 0.1 };
 base.cnst = { 1 , 1 , 1 , 1 , 1 , 1 };
 base.suc = { 2 , 2 , 2 , 2 , 2 , 2 };
 auto ending = base;  // on to the end of the horizon
 ending.lin = { 4 , 4 , -6 , -6 , -6 , -6 };

 for( const auto * d : { & base , & ending } )
  for( int wf = 0 ; wf < 15 ; ++wf ) {
   if( wf == 7 )
    continue;
   const int form = ( wf < 7 ) ? wf : ( wf - 8 ) | 8;
   auto tub = new_TU( *d );
   tub->set_reserve_vars( 3 );
   generate_all_wf( tub , form );
   const auto who = std::string( "Solution restored, " ) +
                    ( d == & base ? "two runs" : "on to the end" ) +
                    ", wf " + std::to_string( form );
   auto slv = new_DP( sname );
   tub->register_Solver( slv );
   const auto status = slv->compute();
   if( status != Solver::kOK ) {
    check( false , who + ": " + sname + " status " +
           std::to_string( status ) );
    tub->unregister_Solver( slv , true );
    delete tub;
    continue;
    }
   slv->get_var_solution();
   auto obj = static_cast< FRealObjective * >( tub->get_objective() );
   obj->compute();
   const double v0 = obj->value();
   auto sol = tub->get_Solution( nullptr , false );
   tub->unregister_Solver( slv , true );

   for( const auto & n : names )
    if( auto vv = tub->get_static_variable_v< ColVariable >( n ) )
     for( auto & var : *vv )
      if( ! var.is_fixed() )
       var.set_value( 0.37 );

   try {
    sol->write( tub );
    }
   catch( std::exception & e ) {
    check( false , who + ": writing the Solution throws " + e.what() );
    }
   delete sol;
   SimpleConfiguration< double > tol( 1e-6 );
   check( tub->is_feasible( true , & tol ) ,
          who + ": the restored point is not feasible" );
   obj->compute();
   if( form < 8 )
    check( close( obj->value() , v0 , 1e-5 ) , who + ": value " +
           str( obj->value() ) + " instead of " + str( v0 ) );
   else  // the cuts give at most the quadratic cost, the restore that
    check( obj->value() >= v0 - 1e-5 , who + ": value " +
           str( obj->value() ) + " below the one of the MILP " + str( v0 ) );
   delete tub;
   }
 }

/*--------------------------------------------------------------------------*/
/* A battery of modules whose converter has no size of its own (no
 * "ConverterMaxPower", no converter design variable): each module has a
 * converter of the power of the module, so that the design that chooses 3
 * modules has 3 times the converter power of one. With and without the
 * binary variables and a round-trip loss (the split of the active power)
 * and with neither (the folded one), 3 modules fixed and up to 3 modules
 * chosen, the value is that of 3 modules of 10 (charge 30, store 27 or 30,
 * discharge as much); the converter rows
 * have the coefficient -10 of the battery design, -20 after set_kappa( 2 ).
 * With "ConverterMaxPower" 10 given the converter stays of one module. */

static void test_battery_converter_modules( void )
{
 const auto sname = milp_solver();
 auto make = []( double mn , double mx , bool conv , bool split ) {
  std::vector< std::pair< std::string , std::vector< double > > > data = {
   { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 100 , 100 } } ,
   { "MaxPower" , { 10 , 10 } } , { "MinPower" , { -10 , -10 } } ,
   { "Cost" , { -5 , 5 } } ,
   { "BatteryInvestmentCost" , { 1 } } ,
   { "BatteryMinCapacityDesign" , { mn } } ,
   { "BatteryMaxCapacityDesign" , { mx } } };
  if( conv )
   data.push_back( { "ConverterMaxPower" , { 10 , 10 } } );
  if( split )  // a round-trip loss: the pair is not folded
   data.push_back( { "StoringBatteryRho" , { 0.9 , 0.9 } } );
  auto bu = new_BU( 2 , data );
  if( bu ) {
   SimpleConfiguration< int > negative_prices( split ? 1 : 0 );
   bu->generate_abstract_variables( & negative_prices );
   bu->generate_abstract_constraints();
   bu->generate_objective();
   }
  return( bu );
  };

 for( int split = 0 ; split < 2 ; ++split )
  for( double mx : { 3.0 , -3.0 } ) {
   const double mn = ( mx > 0 ) ? 3 : 0;
   const auto who = std::string( "battery converter per module, " ) +
                    ( split ? "split" : "folded" ) +
                    ( mx > 0 ? ", 3 modules" : ", up to 3 modules" );
   auto bu = make( mn , mx , false , split );
   if( ! bu ) {
    check( false , who + ": not read" );
    continue;
    }
   const auto & rows = bu->get_intake_outtake_design_rows();
   const auto & x = bu->get_const_batt_design();
   const Index nconv = split ? 1 : 2;
   // the converter of the module, of the power of the module and with the
   // C-rates 1, implies the rows of the C-rates and the bounds of the power
   const Index c0 = bu->get_converter_design_row();
   check( ( bu->get_implied_design_rows() == 15 ) && ( c0 == 0 ) ,
          who + ": the rows implied by the converter are generated" );
   bool ok = ( rows.shape()[ 0 ] == c0 + nconv );
   for( Index r = c0 ; ok && ( r < c0 + nconv ) ; ++r )
    ok = close( row_coef( rows[ r ][ 0 ] , & x ) , -10 );
   check( ok , who + ": no converter row with the coefficient -10 of the "
          "battery design" );
   if( ! sname.empty() ) {
    const double v = milp_value( bu , sname );
    const double e = split ? 3 - 5 * 30 - 5 * 27 : 3 - 5 * 30 - 5 * 30;
    check( close( v , e ) , who + ": value " + str( v ) + " instead of " +
           str( e ) + " (the converter of one module)" );
    }
   bu->set_kappa( 2 );
   ok = ( rows.shape()[ 0 ] == c0 + nconv );
   for( Index r = c0 ; ok && ( r < c0 + nconv ) ; ++r )
    ok = close( row_coef( rows[ r ][ 1 ] , & x ) , -20 );
   check( ok , who + ", set_kappa( 2 ): converter rows not updated" );
   // a kappa of the converter of its own may not imply the missing rows
   bool threw = false;
   try {
    bu->set_converter_kappa( 0.5 );
    }
   catch( std::logic_error & ) {
    threw = true;
    }
   check( threw , who + ": set_converter_kappa() does not throw with the "
          "implied rows missing" );
   delete bu;
   }

 // with the C-rate in charge 0.5 the converter of the module no longer
 // implies the row of the intake, which is generated, and the
 // value is the same
 for( int split = 0 ; split < 2 ; ++split ) {
  const auto who = std::string( "battery converter per module, C-rate in "
                                "charge 0.5, " ) +
                   ( split ? "split" : "folded" );
  std::vector< std::pair< std::string , std::vector< double > > > data = {
   { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 100 , 100 } } ,
   { "MaxPower" , { 10 , 10 } } , { "MinPower" , { -10 , -10 } } ,
   { "Cost" , { -5 , 5 } } , { "MaxCRateCharge" , { 0.5 } } ,
   { "BatteryInvestmentCost" , { 1 } } ,
   { "BatteryMinCapacityDesign" , { 3 } } ,
   { "BatteryMaxCapacityDesign" , { 3 } } };
  if( split )
   data.push_back( { "StoringBatteryRho" , { 0.9 , 0.9 } } );
  auto bu = new_BU( 2 , data );
  if( ! bu ) {
   check( false , who + ": not read" );
   continue;
   }
  SimpleConfiguration< int > negative_prices( split ? 1 : 0 );
  bu->generate_abstract_variables( & negative_prices );
  bu->generate_abstract_constraints();
  bu->generate_objective();
  const auto & rows = bu->get_intake_outtake_design_rows();
  const auto & x = bu->get_const_batt_design();
  const Index c0 = bu->get_converter_design_row();
  check( ( bu->get_implied_design_rows() == 14 ) && ( c0 == 1 ) &&
         close( row_coef( rows[ 0 ][ 0 ] , & x ) , -5 ) ,
         who + ": the row of the intake is not generated with the "
         "coefficient -5 of the battery design" );
  delete bu;
  }

 // ConverterMaxPower given: the converter is of fixed size, one module's
 if( ! sname.empty() ) {
  auto bu = make( 3 , 3 , true , true );
  if( bu ) {
   const double v = milp_value( bu , sname );
   check( close( v , 3 - 5 * 10 - 5 * 9 ) , "battery modules, converter "
          "10 given: value " + str( v ) + " instead of " +
          str( 3 - 5 * 10 - 5 * 9 ) );
   delete bu;
   }
  }
 }

/*--------------------------------------------------------------------------*/
/*--------------- THE MODULATION RAMPS OF A NuclearUnitBlock ---------------*/
/*--------------------------------------------------------------------------*/
/// a nuclear unit on since long at 30 over 6 instants, whose prices ask to
/// move at every instant, with the modulation ramps mru and mrd, modulations
/// of at most L instants and, if deep, deep decreases from 25 by 6

static NuclearUnitBlock * new_ramp_NU( unsigned int L ,
                                       const std::vector< double > & mru ,
                                       const std::vector< double > & mrd ,
                                       bool deep )
{
 std::vector< std::pair< std::string , std::vector< double > > > vecs = {
  { "MinPower" , std::vector< double >( 6 , 10 ) } ,
  { "MaxPower" , std::vector< double >( 6 , 50 ) } ,
  { "DeltaRampUp" , std::vector< double >( 6 , 20 ) } ,
  { "DeltaRampDown" , std::vector< double >( 6 , 20 ) } ,
  { "StartUpLimit" , std::vector< double >( 6 , 50 ) } ,
  { "ShutDownLimit" , std::vector< double >( 6 , 50 ) } ,
  { "ShutDownCost" , std::vector< double >( 6 , 1000 ) } ,
  { "LinearTerm" , { -10 , 10 , -10 , 10 , -10 , 10 } } ,
  { "ModulationDeltaRampUp" , mru } ,
  { "ModulationDeltaRampDown" , mrd } };
 if( deep ) {
  vecs.push_back( { "DeepDecreaseThreshold" ,
                    std::vector< double >( 6 , 25 ) } );
  vecs.push_back( { "DeepDecreaseGradient" ,
                    std::vector< double >( 6 , 6 ) } );
  vecs.push_back( { "DeepDecreaseCost" , std::vector< double >( 6 , 1 ) } );
  }
 auto tub = new_unit_gen( true , 6 , vecs , { { "InitialPower" , 30 } } ,
                          { { "InitUpDownTime" , 10 } } ,
                          { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } ,
                            { "ModulationTime" , 2 } ,
                            { "InitModulation" , 2 } ,
                            { "MaxModulationLength" , L } } );
 auto nub = dynamic_cast< NuclearUnitBlock * >( tub );
 if( ! nub )
  throw( std::logic_error( "new_ramp_NU: no NuclearUnitBlock built" ) );
 return( nub );
 }

/*--------------------------------------------------------------------------*/
/// the value of the NuclearUnitExtDPSolver on the unit (NaN if not kOK),
/// which every other nuclear DP Solver has to give as well

static double nuclear_DP_value( NuclearUnitBlock * nub )
{
 double v0 = std::nan( "" );
 for( const auto & sn : NUCLEAR_DP ) {
  auto slv = new_DP( sn );
  nub->register_Solver( slv );
  const auto status = slv->compute();
  const double v = ( status == Solver::kOK ) ? slv->get_ub()
                                             : std::nan( "" );
  nub->unregister_Solver( slv , true );
  if( sn == NUCLEAR_DP.front() )
   v0 = v;
  else
   check( ( std::isnan( v ) && std::isnan( v0 ) ) || close( v , v0 ) ,
          sn + " gives " + str( v ) + " and " + NUCLEAR_DP.front() +
          " gives " + str( v0 ) );
  }
 return( v0 );
 }

/*--------------------------------------------------------------------------*/
/// the first difference between the static groups of rows of two units
/// built alike, i.e., in the number of groups or of rows, in the sides or in
/// the coefficients, in order, of a row (the Variable being those of each
/// unit); "" if there is none

static std::string rows_differ( Block * a , Block * b )
{
 if( a->get_number_static_constraints() !=
     b->get_number_static_constraints() )
  return( "the numbers of groups differ" );
 for( Index i = 0 ; i < a->get_number_static_constraints() ; ++i ) {
  auto ra = a->get_static_constraint_v< FRowConstraint >( i );
  auto rb = b->get_static_constraint_v< FRowConstraint >( i );
  if( ( ! ra ) || ( ! rb ) ) {
   if( ra || rb )
    return( "group " + std::to_string( i ) + " is a row group in one only" );
   continue;
   }
  const auto g = "group " + std::to_string( i ) + " row ";
  if( ra->size() != rb->size() )
   return( "group " + std::to_string( i ) + " has " +
           std::to_string( ra->size() ) + " rows instead of " +
           std::to_string( rb->size() ) );
  for( Index r = 0 ; r < ra->size() ; ++r ) {
   const auto & x = ( *ra )[ r ];
   const auto & y = ( *rb )[ r ];
   if( ( x.get_lhs() != y.get_lhs() ) || ( x.get_rhs() != y.get_rhs() ) )
    return( g + std::to_string( r ) + ": the sides differ" );
   const auto & vx = static_cast< const LinearFunction * >(
                                          x.get_function() )->get_v_var();
   const auto & vy = static_cast< const LinearFunction * >(
                                          y.get_function() )->get_v_var();
   if( vx.size() != vy.size() )
    return( g + std::to_string( r ) + ": the numbers of Variable differ" );
   for( Index k = 0 ; k < vx.size() ; ++k )
    if( vx[ k ].second != vy[ k ].second )
     return( g + std::to_string( r ) + ": coefficient " +
             std::to_string( k ) + " is " + str( vx[ k ].second ) +
             " instead of " + str( vy[ k ].second ) );
   }
  }
 return( "" );
 }

/*--------------------------------------------------------------------------*/
/* The modulation ramps of a NuclearUnitBlock changed after the generation
 * of the abstract representation, in the T and 3bin formulations with and
 * without the tight operating rules, ramps and cuts, with single-instant
 * modulations and with modulations of 2 instants (the direction of a step
 * matters, and the ramp down is not in the coefficient of m_t as without
 * it): the ramp up at 0 (in the right-hand side of the unit on before the
 * horizon) and at 3 given as an unordered Subset, the ramp down on a Range,
 * the down ramp 0 at an instant included. The unit has then to have the
 * rows of a unit generated from the new data, coefficient by coefficient,
 * and its value, for the :MILPSolver (if
 * any) and for the DP Solver, both the one attached before the change and
 * a new one, whose schedule has to satisfy the changed rows; the old value
 * differs, so that the change is seen. Each setter issues the physical
 * Modification of its own type. A ramp larger than the full ramp is
 * refused, leaving the data and the rows; a dry run of the abstract part
 * changes the data and not the rows. With deep decreases and the tight
 * rules the down ramp decides which instants have the row dd_t <= d_t:
 * a change that adds or removes some of them, all of them included, is
 * refused with the data restored, one that keeps them is done; without
 * the tight rules it is done. */

static void test_nuclear_modulation_ramps_change( void )
{
 const auto sname = milp_solver();
 const std::vector< double > base( 6 , 5 );
 const std::vector< double > mru1 = { 2 , 5 , 5 , 8 , 5 , 5 };
 const std::vector< double > mrd1 = { 5 , 12 , 0 , 7 , 5 , 5 };

 for( unsigned int L : { 1u , 2u } )
  for( int wf : { 1 , 0 , 1 + 32 , 1 + 32 + 64 , 0 + 32 + 64 ,
                  1 + 32 + 64 + 128 } ) {
   const auto what = "modulation ramps change, L " + std::to_string( L ) +
                     ", wf " + std::to_string( wf );

   auto ref_unit = new_ramp_NU( L , mru1 , mrd1 , false );
   generate_all_wf( ref_unit , wf );
   const double ref = nuclear_DP_value( ref_unit );
   if( ! sname.empty() ) {
    const auto v = milp_value( ref_unit , sname );
    check( close( v , ref ) , what + ": the unit generated from the new "
           "data gives " + str( v ) + " with " + sname + " and " +
           str( ref ) + " with the DP" );
    }

   auto nub = new_ramp_NU( L , base , base , false );
   generate_all_wf( nub , wf );
   auto fs = new WeightFakeSolver();
   nub->register_Solver( fs );
   std::vector< Solver * > dps;
   for( const auto & sn : NUCLEAR_DP ) {
    dps.push_back( new_DP( sn ) );
    nub->register_Solver( dps.back() );
    const double old = ( dps.back()->compute() == Solver::kOK ) ?
                       dps.back()->get_ub() : std::nan( "" );
    check( ! close( old , ref ) , what + ", " + sn + ": the change does "
           "not change the value (" + str( old ) + ")" );
    }
   fs->get_Modification_list().clear();

   std::vector< double > up = { 8 , 2 } , down = { 12 , 0 , 7 };
   nub->set_modulation_ramp_up( Block::MF_dbl_sp( up ) , Block::Subset{ 3 ,
                                0 } ,
                                false );
   nub->set_modulation_ramp_down( Block::MF_dbl_sp( down ) , Range( 1 , 4 ) );
   check( ( nub->get_modulation_ramp_up() == mru1 ) &&
          ( nub->get_modulation_ramp_down() == mrd1 ) ,
          what + ": the ramps are not the new ones" );
   check( ( count_TUB_mods( fs , NuclearUnitBlockMod::eSetModDP ) == 1 ) &&
          ( count_TUB_mods( fs , NuclearUnitBlockMod::eSetModDM ) == 1 ) ,
          what + ": not one physical Modification of each ramp" );
   const auto diff = rows_differ( nub , ref_unit );
   check( diff.empty() , what + ": the rows are not those of the new data, " +
          diff );

   for( std::size_t i = 0 ; i < dps.size() ; ++i ) {
    const auto st = dps[ i ]->compute();
    check( ( st == Solver::kOK ) && close( dps[ i ]->get_ub() , ref ) ,
           what + ": " + NUCLEAR_DP[ i ] + " attached before gives " +
           str( dps[ i ]->get_ub() ) + " instead of " + str( ref ) );
    nub->unregister_Solver( dps[ i ] , true );
    }
   nub->unregister_Solver( fs , true );
   if( ! sname.empty() ) {
    const auto v = milp_value( nub , sname );
    check( close( v , ref ) , what + ": " + sname + " gives " + str( v ) +
           " instead of " + str( ref ) );
    }
   check_all_DP( nub , ref , what );

   // larger than the full ramp: refused, nothing changes
   std::vector< double > bad = { 25 };
   bool thrown = false;
   try {
    nub->set_modulation_ramp_down( Block::MF_dbl_sp( bad ) , Range( 2 , 3 ) );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( thrown && ( nub->get_modulation_ramp_down()[ 2 ] == 0 ) ,
          what + ": a ramp down of 25 > 20 accepted, or the datum changed" );
   if( ! sname.empty() ) {
    const auto v = milp_value( nub , sname );
    check( close( v , ref ) , what + ": after the refusal " + sname +
           " gives " + str( v ) + " instead of " + str( ref ) );
    }

   // a dry run of the abstract part: the datum alone
   std::vector< double > up0 = { 5 };
   nub->set_modulation_ramp_up( Block::MF_dbl_sp( up0 ) , Range( 0 , 1 ) ,
                                eModBlck ,
                                eDryRun );
   check( nub->get_modulation_ramp_up()[ 0 ] == 5 ,
          what + ": the ramp up not changed by a dry run" );
   if( ! sname.empty() ) {
    const auto v = milp_value( nub , sname );
    check( close( v , ref ) , what + ": after a dry run " + sname +
           " gives " + str( v ) + " instead of " + str( ref ) );
    }
   delete nub;
   delete ref_unit;
   }

 // the rows dd_t <= d_t of the tight rules exist where the deep gradient
 // (6) is not smaller than the down ramp, i.e., at every instant but 3
 std::vector< double > mrd = { 5 , 5 , 5 , 7 , 5 , 5 };
 for( int wf : { 1 + 32 , 1 } ) {
  const auto what = "modulation ramps change, deep decreases, wf " +
                    std::to_string( wf );
  const bool tight = ( wf & 32 );
  auto nub = new_ramp_NU( 1 , base , mrd , true );
  generate_all_wf( nub , wf );

  auto refused = [ & ]( std::vector< double > v , Range rng ,
                        const std::string & which ) {
   const auto before = nub->get_modulation_ramp_down();
   bool thrown = false;
   try {
    nub->set_modulation_ramp_down( Block::MF_dbl_sp( v ) , rng );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   if( tight )
    check( thrown && ( nub->get_modulation_ramp_down() == before ) ,
           what + ": " + which + " accepted, or the data changed" );
   else
    check( ! thrown , what + ": " + which + " refused" );
   };
  refused( { 5 } , Range( 3 , 4 ) , "a row added at 3" );
  refused( { 7 } , Range( 1 , 2 ) , "the row at 1 removed" );
  refused( std::vector< double >( 6 , 7 ) , Range( 0 , 6 ) ,
           "every row removed" );

  // the same instants: done
  std::vector< double > v2 = { 4 };
  nub->set_modulation_ramp_down( Block::MF_dbl_sp( v2 ) , Range( 2 , 3 ) );
  auto ref_unit = new_ramp_NU( 1 , base , nub->get_modulation_ramp_down() ,
                               true );
  generate_all_wf( ref_unit , wf );
  const auto diff = rows_differ( nub , ref_unit );
  check( diff.empty() , what + ": the rows are not those of the new data, " +
         diff );
  const double ref = nuclear_DP_value( ref_unit );
  if( ! sname.empty() ) {
   const auto r = milp_value( ref_unit , sname );
   const auto v = milp_value( nub , sname );
   check( close( r , ref ) && close( v , ref ) ,
          what + ": " + sname + " gives " + str( v ) + " (new unit " +
          str( r ) + ") instead of " + str( ref ) );
   }
  check_all_DP( nub , ref , what );
  delete ref_unit;
  delete nub;
  }
 }

/*--------------------------------------------------------------------------*/
/* A fixing of a Variable of the operating rules that the
 * NuclearUnitExtDPSolver refuses (a modulation fixed to 0.5, a deep
 * decrease fixed to 1) makes compute() throw, and the read lock that
 * load_fixings() takes on the unit has to be released all the same. */

static void test_nuclear_DP_fixing_unlocks( void )
{
 const std::vector< double > base( 6 , 5 );
 for( int c = 0 ; c < 2 ; ++c ) {
  const std::string what = c ? "deep decrease fixed to 1" :
                               "modulation fixed to 0.5";
  auto nub = new_ramp_NU( 1 , base , base , c == 1 );
  generate_all_wf( nub , 1 );
  ColVariable * v = c ? nub->get_deep_decrease() : nub->get_modulation();
  if( ! v ) {
   check( false , what + ": Variable missing" );
   delete nub;
   continue;
   }
  v[ 2 ].set_value( c ? 1 : 0.5 );
  v[ 2 ].is_fixed( true , eNoMod );

  for( const auto & sn : NUCLEAR_DP ) {
   auto slv = new_DP( sn );
   nub->register_Solver( slv );
   bool thrown = false;
   try {
    slv->compute();
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( thrown , what + ", " + sn + ": compute() does not throw" );
   check( nub->is_owned_by( nullptr ) ,
          what + ", " + sn + ": the unit is left locked after the throw" );
   if( nub->is_owned_by( nullptr ) )
    nub->unregister_Solver( slv , true );
   }
  delete nub;
  }
 }

/*--------------------------------------------------------------------------*/
/*------------- THE ROWS OF A DERIVED CLASS IN update_rows() ---------------*/
/*--------------------------------------------------------------------------*/
/* A ThermalUnitBlock with rows of its own, written as a derived class writes
 * them [see ThermalUnitBlock::build_rows()]: p_t <= MaxPower[ t ] - 5 by
 * push_row() at the instants t < 2 where MaxPower[ t ] > 50, the group
 * registered only if it has rows, and the same rows in a dynamic group at
 * the instants t >= 2, registered only if it has rows when generated. */

class PushRowsTUB : public ThermalUnitBlock {
 public:
  PushRowsTUB( void ) : ThermalUnitBlock( nullptr ) {}

  ~PushRowsTUB() override {
   Constraint::clear( pushed );
   Constraint::clear( late.rows );
   }

  std::vector< FRowConstraint > pushed;
  DynRows late;

 protected:
  void build_rows( bool generate_ZOConstraints ) override {
   ThermalUnitBlock::build_rows( generate_ZOConstraints );
   auto p = get_active_power( 0 );
   pushed.reserve( 2 );  // Constraint cannot be copied
   for( Index t = 0 ; t < 2 ; ++t )
    if( get_max_power( t ) > 50 )
     push_row( pushed , { std::make_pair( p + t , 1.0 ) } ,
               -Inf< double >() , get_max_power( t ) - 5 );
   if( ! pushed.empty() )
    add_rows( pushed , "Pushed_Test" );
   for( Index t = 2 ; t < get_time_horizon() ; ++t )
    if( get_max_power( t ) > 50 )
     put_dyn_row( late , { int( t ) } , { std::make_pair( p + t , 1.0 ) } ,
                  -Inf< double >() , get_max_power( t ) - 5 );
   if( ! late.rows.empty() )
    add_dyn_rows( late , "Late_Test" );
   }
 };

/*--------------------------------------------------------------------------*/
/* MaxPower 60 60 40 40, i.e., two pushed rows and no dynamic group: 70 at 1
 * keeps the count and changes the row; 45 at 0 (one row less) and 45 at 0
 * and 1 (no row left) are refused, as 55 at 3 (a row of a dynamic group
 * that is not there) is, all with the data and the rows kept. */

static void test_thermal_update_rows_groups( void )
{
 auto g = new_group( "TUpush" , true );
 g.addDim( "TimeHorizon" , 4 );
 auto NI = g.addDim( "NumberIntervals" , 4 );
 put( g , "MinPower" , NI , { 10 , 10 , 10 , 10 } );
 put( g , "MaxPower" , NI , { 60 , 60 , 40 , 40 } );
 put( g , "LinearTerm" , NI , { -10 , -10 , -10 , -10 } );
 put_int( g , "InitUpDownTime" , 1 );
 put( g , "InitialPower" , 20 );
 PushRowsTUB tub;
 tub.deserialize( g );
 generate_all_wf( & tub , 0 );
 check( tub.pushed.size() == 2 , "derived rows: " +
        std::to_string( tub.pushed.size() ) + " pushed rows, not 2" );

 auto refused = [ & ]( std::vector< double > mp , Range rng ,
                       const std::string & what ) {
  const auto old = tub.get_max_power();
  const auto n = tub.pushed.size();
  std::vector< double > rhs;
  for( const auto & r : tub.pushed )
   rhs.push_back( r.get_rhs() );
  bool thrown = false;
  try {
   tub.set_maximum_power( Block::MF_dbl_sp( mp ) , rng );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  bool kept = ( tub.get_max_power() == old ) && ( tub.pushed.size() == n ) &&
              tub.late.rows.empty();
  for( Index i = 0 ; kept && ( i < n ) ; ++i )
   kept = ( tub.pushed[ i ].get_rhs() == rhs[ i ] );
  check( thrown && kept , "derived rows, " + what + ": " +
         ( thrown ? "the data or the rows changed" : "accepted" ) );
  };

 std::vector< double > mp = { 70 };
 tub.set_maximum_power( Block::MF_dbl_sp( mp ) , Range( 1 , 2 ) );
 check( ( tub.pushed.size() == 2 ) && ( tub.pushed[ 1 ].get_rhs() == 65 ) &&
        ( tub.pushed[ 0 ].get_rhs() == 55 ) ,
        "derived rows: MaxPower 70 at 1 does not give the rhs 65 there" );

 refused( { 45 } , Range( 0 , 1 ) , "one pushed row less" );
 refused( { 45 , 45 } , Range( 0 , 2 ) , "no pushed row left" );
 refused( { 55 } , Range( 3 , 4 ) , "a row of a dynamic group not there" );
 }

/*--------------------------------------------------------------------------*/
/*------------------ InitUpDownTime AFTER THE GENERATION -------------------*/
/*--------------------------------------------------------------------------*/
/* With MinUpTime 3 and MinDownTime 2 over 6 instants and prices that ask to
 * switch, in the seven formulations: a unit on since 5 becomes on since 8
 * or since 3 (free from 0 in all three), and a unit off since 4 becomes off
 * since 2 (free from 0 in both): these are done, the value of a :MILPSolver
 * attached before the change and of the DP Solvers being that of the unit
 * read with the new value. On since 5 to on since 2 or off since 2, off
 * since 4 to off since 1 or on since 3 change the Variable and are refused
 * with the datum kept, as on since 1 to on since 2 is with MinUpTime 9,
 * which the old state cuts to 7 (fixed on for the whole horizon in both,
 * but the minimum time of the data, hence the one of the new unit, is not
 * known); a change whose abstract part is a dry run is done. */

static void test_thermal_init_updown_change( void )
{
 const auto sname = milp_solver();
 struct Case { int from; int to; unsigned int min_up; bool done; };
 const std::vector< Case > cases = {
  { 5 , 8 , 3 , true } , { 5 , 3 , 3 , true } , { -4 , -2 , 3 , true } ,
  { 5 , 2 , 3 , false } , { 5 , -2 , 3 , false } , { -4 , -1 , 3 , false } ,
  { -4 , 3 , 3 , false } , { 1 , 2 , 9 , false } };

 for( int wf = 0 ; wf < 7 ; ++wf )
  for( const auto & c : cases ) {
   const std::vector< std::pair< std::string , std::vector< double > > >
    data = { { "MinPower" , std::vector< double >( 6 , 10 ) } ,
             { "MaxPower" , std::vector< double >( 6 , 100 ) } ,
             { "DeltaRampUp" , std::vector< double >( 6 , 40 ) } ,
             { "DeltaRampDown" , std::vector< double >( 6 , 40 ) } ,
             { "LinearTerm" , { -10 , 20 , -10 , 20 , -10 , -10 } } };
   const auto what = "InitUpDownTime " + std::to_string( c.from ) + " to " +
                     std::to_string( c.to ) + ", MinUpTime " +
                     std::to_string( c.min_up ) + ", wf " +
                     std::to_string( wf );
   auto tub = new_TU_vec( 6 , data , c.from , 50 , c.min_up , 2 );
   generate_all_wf( tub , wf );

   Solver * ms = sname.empty() ? nullptr : Solver::new_Solver( sname );
   if( ms ) {
    tub->register_Solver( ms );
    ms->compute();
    }

   std::vector< int > v = { c.to };
   bool thrown = false;
   try {
    tub->set_init_updown_time( Block::MF_int_sp( v ) , Range( 0 , 1 ) );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   const int now = c.done ? c.to : c.from;
   check( ( thrown != c.done ) && ( tub->get_init_up_down_time() == now ) ,
          what + ": " + ( thrown ? "refused" : "done" ) +
          ", InitUpDownTime " +
          std::to_string( tub->get_init_up_down_time() ) );

   // the unit read with the value it should have
   auto fresh = new_TU_vec( 6 , data , now , 50 , c.min_up , 2 );
   generate_all_wf( fresh , wf );
   double expected = std::nan( "" );
   if( ! sname.empty() ) {
    expected = milp_value( fresh , sname );
    double value = std::nan( "" );
    if( ms->compute() == Solver::kOK )
     value = ms->get_var_value();
    check( close( value , expected ) , what + ": the attached " + sname +
           " finds " + str( value ) + " instead of " + str( expected ) );
    tub->unregister_Solver( ms , true );
    }
   else {
    auto dp = Solver::new_Solver( "ThermalUnitDPSolver" );
    fresh->register_Solver( dp );
    if( dp->compute() == Solver::kOK )
     expected = dp->get_ub();
    fresh->unregister_Solver( dp , true );
    }
   check_all_DP_wf( tub , expected , what , wf );
   delete fresh;

   // a dry run of the abstract part: the datum alone
   if( ( wf == 0 ) && ( ! c.done ) ) {
    tub->set_init_updown_time( Block::MF_int_sp( v ) , Range( 0 , 1 ) ,
                               eModBlck ,
                               eDryRun );
    check( tub->get_init_up_down_time() == c.to ,
           what + ": not changed by a dry run of the abstract part" );
    }
   delete tub;
   }
 }

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*---------------- THERMAL AND NUCLEAR: FINAL VERIFICATION -----------------*/
/*--------------------------------------------------------------------------*/
/* A change of the start-up or shut-down costs after a solve reaches a DP
 * Solver that stays attached: off before the horizon with a cheap start-up
 * the unit runs at every instant, and a start-up cost of 200 keeps it off;
 * on before the horizon with a cheap shut-down it shuts down at 0, and a
 * shut-down cost of 100 keeps it on at the minimum power. Each value is the
 * brute force of the data, after a first compute() of the same Solver. */

static void test_thermal_DP_cost_change( void )
{
 for( int sd = 0 ; sd < 2 ; ++sd )
  for( const auto & sname : THERMAL_DP ) {
   TUData d;
   d.T = 3;
   d.maxP = d.su = d.sd = d.ru = d.rd = 5;
   if( sd ) {
    d.initUD = 10;
    d.initP = 5;
    d.lin = { 10 , 10 , 10 };
    d.sdc = { 1 , 1 , 1 };
    }
   else {
    d.initUD = -10;
    d.lin = { -10 , -10 , -10 };
    d.suc = { 1 , 1 , 1 };
    }
   const std::string what = std::string( "DP cost change, " ) +
                            ( sd ? "shut-down" : "start-up" ) + ", " + sname;
   const std::vector< int > nofix( d.T , -1 );
   auto tub = new_TU( d );
   auto slv = new_DP( sname );
   tub->register_Solver( slv );
   auto st = slv->compute();
   check( ( st == Solver::kOK ) &&
          close( slv->get_ub() , brute_force( d , nofix ) ) ,
          what + ": before the change, " + str( slv->get_ub() ) );

   const std::vector< double > c( d.T , sd ? 100 : 200 );
   if( sd ) {
    tub->set_shutdown_costs( Block::MF_dbl_sp( c ) );
    d.sdc = c;
    }
   else {
    tub->set_startup_costs( Block::MF_dbl_sp( c ) );
    d.suc = c;
    }
   const double expected = brute_force( d , nofix );
   check( ! close( expected , slv->get_ub() ) ,
          what + ": the change does not change the optimum" );
   st = slv->compute();
   check( ( st == Solver::kOK ) && close( slv->get_ub() , expected ) ,
          what + ": after the change " + str( slv->get_ub() ) +
          " instead of " + str( expected ) );
   tub->unregister_Solver( slv , true );
   delete tub;
   }
 }

/*--------------------------------------------------------------------------*/
/* A fixed Variable of an extended formulation, which the DP Solvers cannot
 * honour, is refused by them with std::logic_error, also for a nuclear
 * unit, while the same unit with no such fixing is solved; the MILP takes
 * the fixing, here an arc of the DP formulation fixed to 0, which leaves
 * the optimum as it is. */

static void test_thermal_DP_extended_fixing( void )
{
 const auto sname = milp_solver();
 for( int nuc = 0 ; nuc < 2 ; ++nuc ) {
  TUData d;
  d.T = 3;
  d.maxP = d.su = d.sd = d.ru = d.rd = 5;
  d.initUD = -10;
  d.lin = { -10 , -10 , -10 };
  d.nuclear = nuc;
  if( nuc )
   d.mru = d.mrd = 5;
  const std::string what = std::string( "DP extended fixing, " ) +
                           ( nuc ? "nuclear" : "thermal" );
  auto tub = new_TU( d );
  generate_all_wf( tub , ThermalUnitBlock::DPForm );
  auto y = tub->get_static_variable_v< ColVariable >( "y_plus_thermal" );
  check( y && ( ! y->empty() ) , what + ": no y_plus_thermal" );
  if( ( ! y ) || y->empty() ) {
   delete tub;
   continue;
   }
  check_all_DP( tub , brute_force( d , std::vector< int >( d.T , -1 ) ) ,
                what + ", not fixed" );

  // the last arc, a run that is never the optimal one
  y->back().set_value( 0 );
  y->back().is_fixed( true );
  std::vector< std::string > names = THERMAL_DP;
  if( nuc )
   names = NUCLEAR_DP;
  for( const auto & s : names ) {
   auto slv = new_DP( s );
   tub->register_Solver( slv );
   bool refused = false;
   try {
    slv->compute();
    }
   catch( std::logic_error & ) {
    refused = true;
    }
   check( refused , what + ", " + s + ": the fixing is not refused" );
   tub->unregister_Solver( slv , true );
   }
  if( ! sname.empty() ) {
   const auto v = milp_value( tub , sname );
   check( close( v , -150 ) , what + ": " + sname + " gives " + str( v ) +
          " instead of -150" );
   }
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* set_initial_power() refuses, before any change, a negative value and,
 * for a unit on before the horizon, a value below MinPower[ 0 ], as
 * check_data_consistency() does: the initial power stays as it was, with
 * and without the abstract representation; for a unit off before the
 * horizon a value below the minimum power is taken. */

static void test_thermal_initial_power_refused( void )
{
 for( int gen = 0 ; gen < 2 ; ++gen )
  for( int on = 0 ; on < 2 ; ++on ) {
   TUData d;
   d.T = 3;
   d.minP = 2;
   d.maxP = d.su = d.sd = d.ru = d.rd = 5;
   d.initUD = on ? 3 : -3;
   d.initP = on ? 4 : 0;
   d.lin = { -10 , -10 , -10 };
   const std::string what = std::string( "initial power refused, " ) +
                            ( on ? "on" : "off" ) +
                            ( gen ? ", generated" : "" );
   auto tub = new_TU( d );
   if( gen )
    generate_all( tub );
   const double old = tub->get_initial_power();

   auto refused = [ & ]( double v ) {
    std::vector< double > val = { v };
    try {
     tub->set_initial_power( Block::MF_dbl_sp( val ) );
     }
    catch( std::logic_error & ) {
     return( true );
     }
    return( false );
    };

   check( refused( -1 ) && ( tub->get_initial_power() == old ) ,
          what + ": a negative value is not refused" );
   if( on )
    check( refused( 1 ) && ( tub->get_initial_power() == old ) ,
           what + ": 1 < MinPower is not refused" );
   else
    check( ( ! refused( 1 ) ) && ( tub->get_initial_power() == 1 ) ,
           what + ": 1 is not taken" );
   check( ( ! refused( 3 ) ) && ( tub->get_initial_power() == 3 ) ,
          what + ": 3 is not taken" );
   delete tub;
   }
 }

/*--------------------------------------------------------------------------*/
/* is_feasible() checks every row, those of FixToMaximum (p_t at the
 * operational maximum power) included: a unit on before the horizon, fixed
 * to its maximum 10, at 10 is feasible and at 5 is not, in the 3bin and in
 * the T formulation. */

static void test_thermal_is_feasible_fix_to_max( void )
{
 for( int wf : { 0 , 1 } ) {
  auto tub = new_unit_gen( false , 1 ,
                           { { "MinPower" , { 1 } } , { "MaxPower" , { 10 } } ,
                             { "DeltaRampUp" , { 10 } } ,
                             { "DeltaRampDown" , { 10 } } ,
                             { "StartUpLimit" , { 10 } } ,
                             { "ShutDownLimit" , { 10 } } } ,
                           { { "InitialPower" , 10 } } ,
                           { { "InitUpDownTime" , 5 } ,
                             { "FixToMaximum" , 1 } } ,
                           { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } );
  generate_all_wf( tub , wf );
  const auto what = "is_feasible, FixToMaximum, wf " + std::to_string( wf );
  auto u = tub->get_commitment( 0 );
  auto p = tub->get_active_power( 0 );
  auto v = tub->get_start_up();
  auto w = tub->get_shut_down();
  u[ 0 ].set_value( 1 );
  if( v )
   v[ 0 ].set_value( 0 );
  if( w )
   w[ 0 ].set_value( 0 );
  p[ 0 ].set_value( 10 );
  check( tub->is_feasible( true ) , what + ": the maximum is not feasible" );
  p[ 0 ].set_value( 5 );
  check( ! tub->is_feasible( true ) , what + ": 5 is feasible" );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The costs of the downward modulation steps and of the deep decreases set
 * through an unordered Subset go to the instants of the Subset: the values
 * 7 and 3 at the instants 3 and 0 give 3 at 0 and 7 at 3. */

static void test_nuclear_rule_costs_unordered( void )
{
 TUData d;
 d.T = 4;
 d.maxP = d.su = d.sd = d.ru = d.rd = 10;
 d.initUD = -10;
 d.lin = { -10 , -10 , -10 , -10 };
 d.nuclear = true;
 d.mru = d.mrd = 2;
 auto g = new_group( "NU" , true );
 write_TU( g , d );
 auto NI = g.getDim( "NumberIntervals" );
 put( g , "DownModulationCost" , NI , { 1 , 1 , 1 , 1 } );
 auto nub = dynamic_cast< NuclearUnitBlock * >( Block::new_Block( g ) );
 check( nub , "nuclear rule costs, unordered: not read" );
 if( ! nub )
  return;
 const std::vector< double > val = { 7 , 3 };
 nub->set_down_modulation_costs( Block::MF_dbl_sp( val ) , Block::Subset{ 3 ,
                                 0 } ,
                                 false );
 const auto & c = nub->get_down_modulation_cost();
 check( ( c.size() == 4 ) && ( c[ 0 ] == 3 ) && ( c[ 3 ] == 7 ) &&
        ( c[ 1 ] == 1 ) && ( c[ 2 ] == 1 ) ,
        "nuclear rule costs, unordered: the costs are not 3 , 1 , 1 , 7" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The bounds of the reactive node injections that a UCBlock gives to an
 * ACNetworkBlock cover a ThermalUnitBlock on as well as off: with
 * Q^mn = -5, Q^mx = 5, Q^{mn,on} = -10 and Q^{mx,on} = 20 the unit at node
 * 0 can inject from -15 to 25, which the rows of node 0 have to allow. */

static void test_reactive_injection_bounds_on( void )
{
 auto g = new_group( "UCQ" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 2 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto L = g.addDim( "NumberLines" , 1 );
 auto G = g.addDim( "NumberElectricalGenerators" , 2 );
 {
  const char * cls = "ACNetworkBlock";
  g.addVar( "NetworkBlockClassname" , netCDF::NcString() ).putVar( & cls );
  }
 put_int( g , "StartLine" , L , { 0 } );
 put_int( g , "EndLine" , L , { 1 } );
 put( g , "MinPowerFlow" , L , { -30 } );
 put( g , "MaxPowerFlow" , L , { 30 } );
 put( g , "LineReactance" , L , { 0.1 } );
 put( g , "LineResistance" , L , { 0.01 } );
 put( g , "LineMinAngle" , L , { -30 } );
 put( g , "LineMaxAngle" , L , { 30 } );
 put( g , "LineRATEA" , L , { 30 } );
 put( g , "NodeConductance" , N , { 0 , 0 } );
 put( g , "NodeSusceptance" , N , { 0 , 0 } );
 put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 } );
 put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 } );
 put( g , "ActivePowerDemand" , { N , TH } , { 1 , 2 } );
 put( g , "ReactivePowerDemand" , { N , TH } , { 0.5 , 0.5 } );
 put_int( g , "GeneratorNode" , G , { 0 , 1 } );

 auto u = g.addGroup( "UnitBlock_0" );
 u.putAtt( "type" , "ThermalUnitBlock" );
 put( u , "MinPower" , 1.0 );
 put( u , "MaxPower" , 10.0 );
 put( u , "MinReactivePower" , -5.0 );
 put( u , "MaxReactivePower" , 5.0 );
 put( u , "MinReactivePowerOn" , -10.0 );
 put( u , "MaxReactivePowerOn" , 20.0 );
 put_int( u , "InitUpDownTime" , -5 );
 put_uint( u , "MinUpTime" , 1 );
 put_uint( u , "MinDownTime" , 1 );

 auto s = g.addGroup( "UnitBlock_1" );
 s.putAtt( "type" , "SlackUnitBlock" );
 put( s , "MaxPower" , 1000.0 );
 put( s , "ActivePowerCost" , 1000.0 );

 std::unique_ptr< UCBlock > uc;
 try {
  uc.reset( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  }
 catch( std::exception & e ) {
  check( false , std::string( "reactive injection bounds: " ) + e.what() );
  return;
  }
 check( uc != nullptr , "reactive injection bounds: the UCBlock is not read" );
 if( ! uc )
  return;
 generate_all( uc.get() );
 auto nb = uc->get_network_block( 0 );
 auto b = nb->get_static_constraint_v< BoxConstraint >(
                              "Reactive_Node_Injection_Bound_Const_Network" );
 const bool ok = b && ( b->size() == 2 );
 check( ok && close( ( *b )[ 0 ].get_lhs() , -15 ) &&
        close( ( *b )[ 0 ].get_rhs() , 25 ) ,
        "reactive injection bounds: node 0 has [ " +
        str( ok ? ( *b )[ 0 ].get_lhs() : std::nan( "" ) ) + " , " +
        str( ok ? ( *b )[ 0 ].get_rhs() : std::nan( "" ) ) +
        " ], not [ -15 , 25 ]" );
 }

/*--------------------------------------------------------------------------*/
/* An ACNetworkBlock whose data do not have "LineMinAngle" and
 * "LineMaxAngle": the angle differences are not bounded, so the rows
 * AC_angle_bounds_limit and AC_elem_bounds are not there, the strengthened
 * relaxation is not generated by default and refused if asked, the data
 * written keep the bounds out, and one of the two without the other is
 * refused. A UCBlock on such a network, a ThermalUnitBlock and a
 * SlackUnitBlock on two nodes, is solved by the :MILPSolver of the build,
 * and its value is at most that with the bounds of +-30 degrees. */

static void test_ac_no_angle_bounds( void )
{
 auto net = [ & ]( bool min_angle , bool max_angle ) {
  auto g = new_group( "ACA" , true );
  g.putAtt( "type" , "ACNetworkBlock" );
  auto N = g.addDim( "NumberNodes" , 3 );
  auto L = g.addDim( "NumberLines" , 2 );
  put_int( g , "StartLine" , L , { 0 , 1 } );
  put_int( g , "EndLine" , L , { 1 , 2 } );
  put( g , "MinPowerFlow" , L , { -100 , -100 } );
  put( g , "MaxPowerFlow" , L , { 100 , 100 } );
  put( g , "LineRATEA" , L , { 100 , 100 } );
  put( g , "LineReactance" , L , { 0.1 , 0.2 } );
  put( g , "LineResistance" , L , { 0.01 , 0.02 } );
  if( min_angle )
   put( g , "LineMinAngle" , L , { -30 , -30 } );
  if( max_angle )
   put( g , "LineMaxAngle" , L , { 30 , 30 } );
  put( g , "NodeConductance" , N , { 0 , 0 , 0 } );
  put( g , "NodeSusceptance" , N , { 0 , 0 , 0 } );
  put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 , 1.1 } );
  put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 , 0.9 } );
  put( g , "ReactiveDemand" , N , { 0.5 , 0.5 , 0.5 } );
  put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
  return( g );
  };

 // one of the two bounds without the other is refused
 for( bool min_angle : { true , false } ) {
  const std::string what = std::string( "AC angles, only " ) +
                           ( min_angle ? "LineMinAngle" : "LineMaxAngle" );
  // Block::new_Block() reports the exception and returns nullptr
  bool refused = false;
  try {
   std::unique_ptr< Block > b( Block::new_Block( net( min_angle ,
                                                      ! min_angle ) ) );
   refused = ! b;
   }
  catch( std::invalid_argument & ) {
   refused = true;
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   continue;
   }
  check( refused , what + ": accepted" );
  }

 // neither: no bound on the angle differences
 std::string what = "AC angles absent";
 try {
  std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
                              Block::new_Block( net( false , false ) ) ) );
  check( ab != nullptr , what + ": not read" );
  if( ! ab )
   return;
  auto nd = static_cast< ACNetworkBlock::ACNetworkData * >(
                                                      ab->get_NetworkData() );
  check( ( ! nd->has_angle_bounds() ) && nd->get_line_min_angle().empty() &&
         nd->get_line_max_angle().empty() ,
         what + ": the data have bounds on the angle differences" );

  // the data written have no bound either, and are read back
  auto w = new_group( "ACW" );
  ab->serialize( w );
  check( w.getVar( "LineMinAngle" ).isNull() &&
         w.getVar( "LineMaxAngle" ).isNull() ,
         what + ": the bounds are written" );
  std::unique_ptr< ACNetworkBlock > rb( dynamic_cast< ACNetworkBlock * >(
                                                   Block::new_Block( w ) ) );
  check( rb && ( ! static_cast< ACNetworkBlock::ACNetworkData * >(
                            rb->get_NetworkData() )->has_angle_bounds() ) ,
         what + ": not read back without bounds" );

  for( Index n = 0 ; n < 3 ; ++n ) {
   ab->set_min_node_injection( -10 , n );
   ab->set_max_node_injection( 10 , n );
   ab->set_min_reactive_node_injection( -10 , n , 0 );
   ab->set_max_reactive_node_injection( 10 , n , 0 );
   }
  generate_all( ab.get() );
  check( ( ! ab->get_static_variable_v< ColVariable >( "v_theta" ) ) &&
         ( ! ab->get_static_constraint_v< FRowConstraint >(
                                              "v_theta_bounds" ) ) ,
         what + ": the strengthened relaxation is generated" );
  check( ! ab->get_static_constraint_v< FRowConstraint >(
                                             "AC_angle_bounds_limit" ) ,
         what + ": the rows AC_angle_bounds_limit are there" );
  check( ! ab->get_static_constraint_v< BoxConstraint >( "AC_elem_bounds" ) ,
         what + ": the bounds AC_elem_bounds are there" );
  auto socp = ab->get_static_constraint_v< FRowConstraint >(
                                                         "AC_socp_const" );
  check( socp && ( socp->size() == 2 ) ,
         what + ": no cone for each of the 2 lines" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }

 // the strengthened relaxation asked for is refused, before any Variable
 what = "AC angles absent, strengthened relaxation asked";
 try {
  std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
                              Block::new_Block( net( false , false ) ) ) );
  SimpleConfiguration< int > strong( 1 );
  bool thrown = false;
  try {
   ab->generate_abstract_variables( & strong );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , what + ": accepted" );
  check( ab->get_number_static_variables() == 0 ,
         what + ": " + std::to_string( ab->get_number_static_variables() ) +
         " groups of Variable added before refusing" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }

 // the UCBlock, with and without the bounds
 const auto sname = milp_solver( true );
 if( sname.empty() ) {
  std::cout << "AC angles absent: no :MILPSolver of a QCP, solve skipped"
            << std::endl;
  return;
  }
 auto uc_value = [ & ]( bool angles , const std::string & what ) {
  auto g = new_group( "UCA" , true );
  g.putAtt( "type" , "UCBlock" );
  auto TH = g.addDim( "TimeHorizon" , 1 );
  g.addDim( "NumberUnits" , 2 );
  auto N = g.addDim( "NumberNodes" , 2 );
  auto L = g.addDim( "NumberLines" , 1 );
  auto G = g.addDim( "NumberElectricalGenerators" , 2 );
  {
   const char * cls = "ACNetworkBlock";
   g.addVar( "NetworkBlockClassname" , netCDF::NcString() ).putVar( & cls );
   }
  put_int( g , "StartLine" , L , { 0 } );
  put_int( g , "EndLine" , L , { 1 } );
  put( g , "MinPowerFlow" , L , { -30 } );
  put( g , "MaxPowerFlow" , L , { 30 } );
  put( g , "LineReactance" , L , { 0.1 } );
  put( g , "LineResistance" , L , { 0.01 } );
  if( angles ) {
   put( g , "LineMinAngle" , L , { -30 } );
   put( g , "LineMaxAngle" , L , { 30 } );
   }
  put( g , "LineRATEA" , L , { 30 } );
  put( g , "NodeConductance" , N , { 0 , 0 } );
  put( g , "NodeSusceptance" , N , { 0 , 0 } );
  put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 } );
  put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 } );
  put( g , "ActivePowerDemand" , { N , TH } , { 1 , 2 } );
  put( g , "ReactivePowerDemand" , { N , TH } , { 0.5 , 0.5 } );
  put_int( g , "GeneratorNode" , G , { 0 , 1 } );

  auto u = g.addGroup( "UnitBlock_0" );
  u.putAtt( "type" , "ThermalUnitBlock" );
  put( u , "MinPower" , 1.0 );
  put( u , "MaxPower" , 10.0 );
  put( u , "LinearTerm" , 1.0 );
  put( u , "MinReactivePower" , -5.0 );
  put( u , "MaxReactivePower" , 5.0 );
  put_int( u , "InitUpDownTime" , -5 );
  put_uint( u , "MinUpTime" , 1 );
  put_uint( u , "MinDownTime" , 1 );

  auto s = g.addGroup( "UnitBlock_1" );
  s.putAtt( "type" , "SlackUnitBlock" );
  put( s , "MaxPower" , 1000.0 );
  put( s , "ActivePowerCost" , 1000.0 );

  double v = std::nan( "" );
  try {
   std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
                                                  Block::new_Block( g ) ) );
   if( ! uc ) {
    check( false , what + ": the UCBlock is not read" );
    return( v );
    }
   generate_all( uc.get() );
   v = milp_value( uc.get() , sname );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  return( v );
  };

 const double unb = uc_value( false , "AC angles absent, UCBlock" );
 const double bounded = uc_value( true , "AC angles of +-30, UCBlock" );
 check( std::isfinite( unb ) && std::isfinite( bounded ) &&
        ( unb <= bounded + 1e-6 * std::max( 1.0 , std::abs( bounded ) ) ) ,
        "AC angles absent, UCBlock: value " + str( unb ) +
        ", with the bounds " + str( bounded ) );
 }

/*--------------------------------------------------------------------------*/
/* Whether a maximum power row of the unit at instant t, among the static
 * rows of MaxPower_Const_Thermal and the dynamic ones of MaxPower5 and
 * MaxPower6, has exactly the given coefficients (u_t and p_t included). */

static bool has_max_row( ThermalUnitBlock * tub , const std::vector<
                         std::pair< const Variable * , double > > & coef ,
                         double eps = 1e-9 )
{
 auto match = [ & ]( const FRowConstraint & c ) {
  auto lf = dynamic_cast< const LinearFunction * >( c.get_function() );
  if( ( ! lf ) || ( lf->get_num_active_var() != coef.size() ) )
   return( false );
  for( const auto & vc : coef ) {
   const double a = row_coef( c , vc.first );
   if( std::isnan( a ) || ( std::abs( a - vc.second ) > eps ) )
    return( false );
   }
  return( true );
  };
 if( auto v = tub->get_static_constraint_v< FRowConstraint >(
                                              "MaxPower_Const_Thermal" ) )
  for( const auto & c : *v )
   if( match( c ) )
    return( true );
 for( const std::string n : { "MaxPower5_Const_Thermal" ,
                              "MaxPower6_Const_Thermal" } )
  if( auto l = tub->get_dynamic_constraint< FRowConstraint >( n ) )
   for( const auto & c : *l )
    if( match( c ) )
     return( true );
 return( false );
 }

/*--------------------------------------------------------------------------*/
/* An ACNetworkBlock that is a chain of AC lines, line l from node l to node
 * l + 1, with the given bounds on the angle differences (in degrees, NaN
 * written as such) and voltage bounds that change from node to node; no
 * "LineName" unless names is true. flows are the "MinPowerFlow" and
 * "MaxPowerFlow" of every line. */

static netCDF::NcGroup write_ac_chain(
                const std::vector< std::pair< double , double > > & angles ,
                bool names = false ,
                std::pair< double , double > flows = { -100 , 100 } )
{
 const Index nl = angles.size();
 auto g = new_group( "ACC" , true );
 g.putAtt( "type" , "ACNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , nl + 1 );
 auto L = g.addDim( "NumberLines" , nl );
 std::vector< int > st( nl ) , en( nl );
 std::vector< double > mn( nl ) , mx( nl ) , fl( nl , flows.first ) ,
                       fu( nl , flows.second ) , ra( nl , 100 ) ,
                       x( nl ) , r( nl );
 for( Index l = 0 ; l < nl ; ++l ) {
  st[ l ] = l;
  en[ l ] = l + 1;
  mn[ l ] = angles[ l ].first;
  mx[ l ] = angles[ l ].second;
  x[ l ] = 0.1 + 0.01 * l;
  r[ l ] = 0.01 + 0.001 * l;
  }
 std::vector< double > vmn( nl + 1 ) , vmx( nl + 1 ) , zero( nl + 1 , 0 ) ,
                       dem( nl + 1 , 0.1 );
 for( Index n = 0 ; n <= nl ; ++n ) {
  vmn[ n ] = 0.85 + 0.01 * ( n % 5 );
  vmx[ n ] = 1.05 + 0.02 * ( n % 3 );
  }
 put_int( g , "StartLine" , L , st );
 put_int( g , "EndLine" , L , en );
 put( g , "MinPowerFlow" , L , fl );
 put( g , "MaxPowerFlow" , L , fu );
 put( g , "LineRATEA" , L , ra );
 put( g , "LineReactance" , L , x );
 put( g , "LineResistance" , L , r );
 put( g , "LineMinAngle" , L , mn );
 put( g , "LineMaxAngle" , L , mx );
 if( names ) {
  auto v = g.addVar( "LineName" , netCDF::NcString() , L );
  for( Index l = 0 ; l < nl ; ++l ) {
   const std::string s = "L" + std::to_string( l );
   const char * p = s.c_str();
   v.putVar( { l } , & p );
   }
  }
 put( g , "NodeConductance" , N , zero );
 put( g , "NodeSusceptance" , N , zero );
 put( g , "NodeMaxVoltage" , N , vmx );
 put( g , "NodeMinVoltage" , N , vmn );
 put( g , "ReactiveDemand" , N , dem );
 put( g , "ActiveDemand" , N , dem );
 return( g );
 }

/*--------------------------------------------------------------------------*/
/* The bounds on the angle differences of an ACNetworkBlock, read with the
 * convention of MATPOWER and turned into rows (8) and bounds (8a) line by
 * line [see ACNetworkBlock::generate_abstract_constraints()]: +-360 and
 * beyond, NaN and 0 / 0 leave a side (or both) unbounded, and such a line
 * has no row and no bound; a line with a range over 180 degrees has the
 * bounds and no row; all the others have both. Each row and each bound is
 * checked against a sampling of the box of the angle difference and of
 * the voltages, independent of the formulas: no sampled point violates
 * them, and every bound is the extreme of the sample (it is attained). The
 * strengthened relaxation covers the lines within +-90 degrees only. */

static void test_ac_angle_bounds_matpower( void )
{
 const double nan = std::nan( "" );
 const double pi = std::numbers::pi;
 // the cases, and whether the line has the bounds (8a) and the rows (8)
 struct Case { double mn , mx; bool box , rows , qc; };
 const std::vector< Case > cases = {
  { -360 , 360 , false , false , false } ,
  { -400 , 30 , false , false , false } ,
  { -30 , 360 , false , false , false } ,
  { 0 , 0 , false , false , false } ,
  { nan , 20 , false , false , false } ,
  { -80 , 80 , true , true , true } ,     // the rows divided by cos 80
  { 10 , 40 , true , true , true } ,      // not containing 0
  { -60 , -20 , true , true , true } ,    // not containing 0, negative
  { -120 , 120 , true , false , false } , // range over 180
  { 100 , 170 , true , true , false } ,   // c < 0 , s > 0
  { -30 , 30 , true , true , true } ,
  { -180 , 180 , false , false , false } ,// a whole turn
  { -170 , -100 , true , true , false } , // c < 0 , s < 0
  { 0 , 0.5 , true , true , true } ,      // one side 0
  { -10 , 200 , true , false , false } }; // over a maximizer of sin
 std::vector< std::pair< double , double > > angles;
 for( const auto & c : cases )
  angles.emplace_back( c.mn , c.mx );

 const std::string what = "AC angles, MATPOWER convention";
 std::unique_ptr< ACNetworkBlock > ab;
 try {
  ab.reset( dynamic_cast< ACNetworkBlock * >(
                              Block::new_Block( write_ac_chain( angles ) ) ) );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  return;
  }
 check( ab != nullptr , what + ": not read" );
 if( ! ab )
  return;
 auto nd = static_cast< ACNetworkBlock::ACNetworkData * >(
                                                      ab->get_NetworkData() );
 for( Index l = 0 ; l < cases.size() ; ++l ) {
  const auto [ mn , mx ] = nd->get_angle_difference_bounds( l );
  const bool lo = std::isfinite( mn ) , up = std::isfinite( mx );
  const bool exp_lo = ( cases[ l ].mn > -360 ) && ( ! ( ( cases[ l ].mn == 0 )
                      && ( cases[ l ].mx == 0 ) ) );
  const bool exp_up = ( cases[ l ].mx < 360 ) && ( ! ( ( cases[ l ].mn == 0 )
                      && ( cases[ l ].mx == 0 ) ) );
  check( ( lo == exp_lo ) && ( up == exp_up ) &&
         ( ( ! lo ) || ( mn == cases[ l ].mn ) ) &&
         ( ( ! up ) || ( mx == cases[ l ].mx ) ) ,
         what + ": line " + std::to_string( l ) + " [ " +
         str( cases[ l ].mn ) + " , " + str( cases[ l ].mx ) + " ] read as [ "
         + str( mn ) + " , " + str( mx ) + " ]" );
  }

 for( Index n = 0 ; n <= cases.size() ; ++n ) {
  ab->set_min_node_injection( -10 , n );
  ab->set_max_node_injection( 10 , n );
  ab->set_min_reactive_node_injection( -10 , n , 0 );
  ab->set_max_reactive_node_injection( 10 , n , 0 );
  }
 try {
  generate_all( ab.get() );
  }
 catch( std::exception & e ) {
  check( false , what + ": generating throws " + e.what() );
  return;
  }

 auto rows = ab->get_static_constraint< FRowConstraint , 2 >(
                                                    "AC_angle_bounds_limit" );
 auto box = ab->get_static_constraint< BoxConstraint , 2 >(
                                                           "AC_elem_bounds" );
 auto c = ab->get_static_variable_v< ColVariable >(
                                                  "v_sum_product_voltages" );
 auto s = ab->get_static_variable_v< ColVariable >(
                                                 "v_diff_product_voltages" );
 Index nrows = 0 , nbox = 0;
 for( const auto & cs : cases ) {
  nrows += cs.rows;
  nbox += cs.box;
  }
 check( rows && ( rows->shape()[ 0 ] == 2 ) &&
        ( rows->shape()[ 1 ] == nrows ) ,
        what + ": not " + std::to_string( nrows ) + " pairs of rows (8)" );
 check( box && ( box->shape()[ 0 ] == 2 ) && ( box->shape()[ 1 ] == nbox ) ,
        what + ": not " + std::to_string( nbox ) + " pairs of bounds (8a)" );
 check( c && s && ( c->size() == cases.size() ) &&
        ( s->size() == cases.size() ) , what + ": no c and s" );
 if( ( ! rows ) || ( ! box ) || ( ! c ) || ( ! s ) ||
     ( rows->shape()[ 1 ] != nrows ) || ( box->shape()[ 1 ] != nbox ) )
  return;

 const auto & vmn = nd->get_node_min_voltage();
 const auto & vmx = nd->get_node_max_voltage();
 Index ir = 0 , ib = 0;
 for( Index l = 0 ; l < cases.size() ; ++l ) {
  const auto & cs = cases[ l ];
  const std::string wl = what + ": line " + std::to_string( l ) + " [ " +
                         str( cs.mn ) + " , " + str( cs.mx ) + " ]";
  // no row and no bound of another line uses c_l and s_l
  auto uses = [ & ]( Index i ) {
   return( ( ! std::isnan( row_coef( ( *rows )[ 0 ][ i ] , & ( *s )[ l ] ) ) )
           || ( ( *box )[ 0 ][ i ].get_active_var( 0 ) == & ( *c )[ l ] ) );
   };
  if( cs.rows ) {
   check( uses( ir ) , wl + ": the row (8) is not that of the line" );
   if( ! uses( ir ) )
    return;
   }
  if( cs.box &&
      ( ( *box )[ 0 ][ ib ].get_active_var( 0 ) != & ( *c )[ l ] ) ) {
   check( false , wl + ": the bound (8a) is not that of the line" );
   return;
   }
  if( ! cs.box )
   continue;

  // the sample: the angle on a grid of 0.05 degrees, the voltages at
  // their bounds and in the middle
  const double a = pi * cs.mn / 180 , b = pi * cs.mx / 180;
  const Index ns = l , ne = l + 1;
  std::vector< double > z;
  for( double vs : { vmn[ ns ] , vmx[ ns ] , ( vmn[ ns ] + vmx[ ns ] ) / 2 } )
   for( double ve : { vmn[ ne ] , vmx[ ne ] , ( vmn[ ne ] + vmx[ ne ] ) / 2 } )
    z.push_back( vs * ve );
  const Index K = std::ceil( ( cs.mx - cs.mn ) / 0.05 );
  double cmn = INF , cmx = -INF , smn = INF , smx = -INF;
  bool row_ok = true , box_ok = true;
  const double tol = 1e-9;
  for( Index k = 0 ; k <= K ; ++k ) {
   const double th = a + ( b - a ) * k / K;
   for( double zz : z ) {
    const double cv = zz * std::cos( th ) , sv = zz * std::sin( th );
    cmn = std::min( cmn , cv );
    cmx = std::max( cmx , cv );
    smn = std::min( smn , sv );
    smx = std::max( smx , sv );
    for( int h = 0 ; h < 2 ; ++h ) {
     const auto & bc = ( *box )[ h ][ ib ];
     const double v = h ? sv : cv;
     if( ( v < bc.get_lhs() - tol ) || ( v > bc.get_rhs() + tol ) )
      box_ok = false;
     if( cs.rows ) {
      const auto & rc = ( *rows )[ h ][ ir ];
      const double rv = row_coef( rc , & ( *s )[ l ] ) * sv +
                        row_coef( rc , & ( *c )[ l ] ) * cv;
      if( ( rv < rc.get_lhs() - tol ) || ( rv > rc.get_rhs() + tol ) )
       row_ok = false;
      }
     }
    }
   }
  check( box_ok , wl + ": a feasible point violates the bounds (8a)" );
  check( row_ok , wl + ": a feasible point violates the rows (8)" );
  const double eps = 1e-5;
  check( ( std::abs( ( *box )[ 0 ][ ib ].get_lhs() - cmn ) <= eps ) &&
         ( std::abs( ( *box )[ 0 ][ ib ].get_rhs() - cmx ) <= eps ) &&
         ( std::abs( ( *box )[ 1 ][ ib ].get_lhs() - smn ) <= eps ) &&
         ( std::abs( ( *box )[ 1 ][ ib ].get_rhs() - smx ) <= eps ) ,
         wl + ": bounds c in [ " + str( ( *box )[ 0 ][ ib ].get_lhs() ) +
         " , " + str( ( *box )[ 0 ][ ib ].get_rhs() ) + " ], s in [ " +
         str( ( *box )[ 1 ][ ib ].get_lhs() ) + " , " +
         str( ( *box )[ 1 ][ ib ].get_rhs() ) + " ], sampled [ " + str( cmn ) +
         " , " + str( cmx ) + " ] and [ " + str( smn ) + " , " + str( smx ) +
         " ]" );
  if( cs.rows ) {
   // written s - tan( phi ) c if cos( phi ) >= 1 / 2, rotated otherwise
   for( int h = 0 ; h < 2 ; ++h ) {
    const double phi = h ? b : a;
    const double cs_exp = std::cos( phi ) >= 0.5 ? 1 : std::cos( phi );
    check( close( row_coef( ( *rows )[ h ][ ir ] , & ( *s )[ l ] ) ,
                  cs_exp , 1e-12 ) ,
           wl + ": the row (8) on side " + std::to_string( h ) +
           " has coefficient " +
           str( row_coef( ( *rows )[ h ][ ir ] , & ( *s )[ l ] ) ) +
           " of s, not " + str( cs_exp ) );
    }
   ++ir;
   }
  ++ib;
  }

 // the strengthened relaxation (on by default) only covers the lines within
 // +-90 degrees: v_theta_bounds has their bounds, in order
 auto tb = ab->get_static_constraint_v< FRowConstraint >( "v_theta_bounds" );
 auto al = ab->get_static_variable_v< ColVariable >( "v_alpha" );
 std::vector< Index > qc;
 for( Index l = 0 ; l < cases.size() ; ++l )
  if( cases[ l ].qc )
   qc.push_back( l );
 check( tb && al && ( tb->size() == qc.size() ) &&
        ( al->size() == qc.size() ) ,
        what + ": the strengthened relaxation does not cover " +
        std::to_string( qc.size() ) + " lines" );
 if( tb && ( tb->size() == qc.size() ) )
  for( Index i = 0 ; i < qc.size() ; ++i )
   check( close( ( *tb )[ i ].get_lhs() , pi * cases[ qc[ i ] ].mn / 180 ,
                 1e-12 ) &&
          close( ( *tb )[ i ].get_rhs() , pi * cases[ qc[ i ] ].mx / 180 ,
                 1e-12 ) ,
          what + ": v_theta_bounds " + std::to_string( i ) +
          " is not that of line " + std::to_string( qc[ i ] ) );

 // the dynamic cuts of the strengthened relaxation, at the point 0, use
 // only the Variable of the lines covered, and separating them again at
 // the same point adds none of those already there
 try {
  ab->generate_dynamic_constraints();
  auto cuts = ab->get_dynamic_constraint< FRowConstraint >( "AC_SOCP_cuts" );
  const auto n = cuts ? cuts->size() : 0;
  ab->generate_dynamic_constraints();
  check( cuts && ( cuts->size() == n ) , what + ": separating again at the "
         "same point adds " + std::to_string( cuts ? cuts->size() - n : 0 ) +
         " cuts" );
  }
 catch( std::exception & e ) {
  check( false , what + ": separating the cuts throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* Bounds on the angle differences that are not read as such: a network
 * whose lines are all +-360, or 0 / 0, has no row (8), no bound (8a) and
 * no strengthened relaxation, which is refused if asked for; a finite pair
 * with LineMinAngle > LineMaxAngle is refused; a UCBlock on such a network
 * has the value of the same network without "LineMinAngle" and
 * "LineMaxAngle", and one with +-80 degrees a value between that and the
 * one with +-30 degrees. */

static void test_ac_angle_bounds_unbounded( void )
{
 for( const auto & p : std::vector< std::pair< double , double > >{
                       { -360 , 360 } , { 0 , 0 } , { -720 , 400 } } ) {
  const std::string what = "AC angles [ " + str( p.first ) + " , " +
                           str( p.second ) + " ]";
  try {
   std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
                         Block::new_Block( write_ac_chain( { p , p } ) ) ) );
   check( ab != nullptr , what + ": not read" );
   if( ! ab )
    continue;
   for( Index n = 0 ; n < 3 ; ++n ) {
    ab->set_min_node_injection( -10 , n );
    ab->set_max_node_injection( 10 , n );
    ab->set_min_reactive_node_injection( -10 , n , 0 );
    ab->set_max_reactive_node_injection( 10 , n , 0 );
    }
   generate_all( ab.get() );
   check( ! ab->get_static_constraint< FRowConstraint , 2 >(
                                              "AC_angle_bounds_limit" ) ,
          what + ": the rows (8) are there" );
   check( ! ab->get_static_constraint< BoxConstraint , 2 >(
                                                     "AC_elem_bounds" ) ,
          what + ": the bounds (8a) are there" );
   check( ! ab->get_static_variable_v< ColVariable >( "v_theta" ) ,
          what + ": the strengthened relaxation is generated" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  try {
   std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
                         Block::new_Block( write_ac_chain( { p , p } ) ) ) );
   SimpleConfiguration< int > strong( 1 );
   bool thrown = false;
   try {
    ab->generate_abstract_variables( & strong );
    }
   catch( std::invalid_argument & ) {
    thrown = true;
    }
   check( thrown , what + ": the strengthened relaxation asked is accepted" );
   }
  catch( std::exception & e ) {
   check( false , what + ", strengthened asked: throws " + e.what() );
   }
  }

 // LineMinAngle > LineMaxAngle, both finite
 {
  bool refused = false;
  try {
   std::unique_ptr< Block > b( Block::new_Block( write_ac_chain(
                                     { { -30 , 30 } , { 20 , 10 } } ) ) );
   refused = ! b;
   }
  catch( std::invalid_argument & ) {
   refused = true;
   }
  catch( std::exception & e ) {
   check( false , std::string( "AC angles [ 20 , 10 ]: throws " ) +
          e.what() );
   }
  check( refused , "AC angles [ 20 , 10 ]: accepted" );
  }

 const auto sname = milp_solver( true );
 if( sname.empty() ) {
  std::cout << "AC angles, unbounded: no :MILPSolver of a QCP, solve "
            << "skipped"
            << std::endl;
  return;
  }

 // the UCBlock of test_ac_no_angle_bounds(), the line given the angles
 auto uc_value = [ & ]( bool angles , double mn , double mx ) {
  const std::string what = "AC angles " + ( angles ? "[ " + str( mn ) +
                           " , " + str( mx ) + " ]" : std::string( "absent" ) )
                           + ", UCBlock";
  auto g = new_group( "UCM" , true );
  g.putAtt( "type" , "UCBlock" );
  auto TH = g.addDim( "TimeHorizon" , 1 );
  g.addDim( "NumberUnits" , 2 );
  auto N = g.addDim( "NumberNodes" , 2 );
  auto L = g.addDim( "NumberLines" , 1 );
  auto G = g.addDim( "NumberElectricalGenerators" , 2 );
  {
   const char * cls = "ACNetworkBlock";
   g.addVar( "NetworkBlockClassname" , netCDF::NcString() ).putVar( & cls );
   }
  put_int( g , "StartLine" , L , { 0 } );
  put_int( g , "EndLine" , L , { 1 } );
  put( g , "MinPowerFlow" , L , { -30 } );
  put( g , "MaxPowerFlow" , L , { 30 } );
  put( g , "LineReactance" , L , { 0.1 } );
  put( g , "LineResistance" , L , { 0.01 } );
  if( angles ) {
   put( g , "LineMinAngle" , L , { mn } );
   put( g , "LineMaxAngle" , L , { mx } );
   }
  put( g , "LineRATEA" , L , { 30 } );
  put( g , "NodeConductance" , N , { 0 , 0 } );
  put( g , "NodeSusceptance" , N , { 0 , 0 } );
  put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 } );
  put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 } );
  put( g , "ActivePowerDemand" , { N , TH } , { 1 , 9 } );
  put( g , "ReactivePowerDemand" , { N , TH } , { 0.5 , 0.5 } );
  put_int( g , "GeneratorNode" , G , { 0 , 1 } );

  auto u = g.addGroup( "UnitBlock_0" );
  u.putAtt( "type" , "ThermalUnitBlock" );
  put( u , "MinPower" , 1.0 );
  put( u , "MaxPower" , 20.0 );
  put( u , "LinearTerm" , 1.0 );
  put( u , "MinReactivePower" , -5.0 );
  put( u , "MaxReactivePower" , 5.0 );
  put_int( u , "InitUpDownTime" , -5 );
  put_uint( u , "MinUpTime" , 1 );
  put_uint( u , "MinDownTime" , 1 );

  auto sl = g.addGroup( "UnitBlock_1" );
  sl.putAtt( "type" , "SlackUnitBlock" );
  put( sl , "MaxPower" , 1000.0 );
  put( sl , "ActivePowerCost" , 1000.0 );

  double v = std::nan( "" );
  try {
   std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
                                                  Block::new_Block( g ) ) );
   if( ! uc ) {
    check( false , what + ": the UCBlock is not read" );
    return( v );
    }
   generate_all( uc.get() );
   v = milp_value( uc.get() , sname );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  check( std::isfinite( v ) , what + ": value " + str( v ) );
  return( v );
  };

 auto same = [ & ]( double a , double b ) {
  return( std::abs( a - b ) <= 1e-6 * std::max( 1.0 , std::abs( b ) ) );
  };
 const double absent = uc_value( false , 0 , 0 );
 const double m360 = uc_value( true , -360 , 360 );
 const double zero = uc_value( true , 0 , 0 );
 const double b80 = uc_value( true , -80 , 80 );
 const double b30 = uc_value( true , -30 , 30 );
 std::cout << "AC angles, UCBlock values: absent " << absent << ", +-360 "
           << m360 << ", 0 / 0 " << zero << ", +-80 " << b80 << ", +-30 "
           << b30 << std::endl;
 check( same( m360 , absent ) , "AC angles +-360, UCBlock: value " +
        str( m360 ) + ", without the bounds " + str( absent ) );
 check( same( zero , absent ) , "AC angles 0 / 0, UCBlock: value " +
        str( zero ) + ", without the bounds " + str( absent ) );
 check( ( absent <= b80 + 1e-6 * std::max( 1.0 , std::abs( b80 ) ) ) &&
        ( b80 <= b30 + 1e-6 * std::max( 1.0 , std::abs( b30 ) ) ) ,
        "AC angles +-80, UCBlock: value " + str( b80 ) + " not between " +
        str( absent ) + " (no bound) and " + str( b30 ) + " (+-30)" );
 }

/*--------------------------------------------------------------------------*/
/* The elementary check of the flows of ACNetworkBlock prints the name of a
 * line whose flow bounds cannot be met: with no "LineName" in the data it
 * prints an empty name, with the names the name of the line. */

static void test_ac_flow_check_no_names( void )
{
 for( bool names : { false , true } ) {
  const std::string what = std::string( "AC flow check, " ) +
                           ( names ? "with" : "without" ) + " line names";
  std::ostringstream out;
  auto old = std::cout.rdbuf( out.rdbuf() );
  try {
   // flows that the AC equations cannot give
   std::unique_ptr< ACNetworkBlock > ab( dynamic_cast< ACNetworkBlock * >(
       Block::new_Block( write_ac_chain( { { -30 , 30 } , { -360 , 360 } } ,
                                         names , { -2e6 , -1e6 } ) ) ) );
   if( ab ) {
    for( Index n = 0 ; n < 3 ; ++n ) {
     ab->set_min_node_injection( -10 , n );
     ab->set_max_node_injection( 10 , n );
     ab->set_min_reactive_node_injection( -10 , n , 0 );
     ab->set_max_reactive_node_injection( 10 , n , 0 );
     }
    generate_all( ab.get() );
    }
   std::cout.rdbuf( old );
   check( ab != nullptr , what + ": not read" );
   }
  catch( std::exception & e ) {
   std::cout.rdbuf( old );
   check( false , what + ": throws " + e.what() );
   continue;
   }
  const auto s = out.str();
  for( Index l = 0 ; l < 2 ; ++l ) {
   const std::string line = " The power line with index = " +
                            std::to_string( l ) + " and name " +
                            ( names ? "L" + std::to_string( l ) : "" ) +
                            " has induced bounds";
   check( s.find( line ) != std::string::npos ,
          what + ": the check of line " + std::to_string( l ) +
          " does not print \"" + line + "\"" );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The maximum power rows (24)-(26) of the T formulation: a unit started at
 * t - s reaches at most StartUpLimit plus s ramps at t, and one shut down
 * at t + 1 + s at most ShutDownLimit plus s ramps. With P = 54.27,
 * SU = 43.41 and a ramp of 6.78 (MinUpTime 3) the row (24) at t = 2 has
 * the coefficients 10.86 of v_2 and 4.08 of v_1; with constant data
 * P = 100, SU = SD = 20 and ramps of 30 the rows are (38), (40) and (41) of
 * the T formulation of Knueven, Ostrowski and Watson, e.g., (24) at t = 3
 * with MinUpTime 4 is p_3 <= 100 u_3 - 80 w_4 - 80 v_3 - 50 v_2 - 20 v_1. */

static void test_thermal_T_ramp_bound_rows( void )
{
 {  // the hand values
  auto tub = new_unit_gen( false , 4 ,
                           { { "MinPower" , { 1 , 1 , 1 , 1 } } ,
                             { "MaxPower" , std::vector< double >( 4 ,
                                                                  54.27 ) } ,
                             { "StartUpLimit" , std::vector< double >( 4 ,
                                                                 43.41 ) } ,
                             { "ShutDownLimit" , std::vector< double >( 4 ,
                                                                 54.27 ) } ,
                             { "DeltaRampUp" , std::vector< double >( 4 ,
                                                                  6.78 ) } } ,
                           { } , { { "InitUpDownTime" , -5 } } ,
                           { { "MinUpTime" , 3 } , { "MinDownTime" , 1 } } );
  generate_all_wf( tub , ThermalUnitBlock::TForm );
  auto u = tub->get_commitment( 0 );
  auto p = tub->get_active_power( 0 );
  auto v = tub->get_start_up();
  auto w = tub->get_shut_down();
  check( has_max_row( tub , { { &u[ 2 ] , 54.27 } , { &p[ 2 ] , -1 } ,
                              { &w[ 3 ] , 0 } , { &v[ 2 ] , -10.86 } ,
                              { &v[ 1 ] , -4.08 } } , 1e-6 ) ,
         "T rows (24): no row p_2 <= 54.27 u_2 - 10.86 v_2 - 4.08 v_1" );
  delete tub;
  }

 for( unsigned int up : { 3u , 4u } ) {  // KOW (38), (40), (41)
  auto tub = new_unit_gen( false , 6 ,
                           { { "MinPower" , std::vector< double >( 6 , 1 ) } ,
                             { "MaxPower" , std::vector< double >( 6 ,
                                                                   100 ) } ,
                             { "StartUpLimit" , std::vector< double >( 6 ,
                                                                    20 ) } ,
                             { "ShutDownLimit" , std::vector< double >( 6 ,
                                                                     20 ) } ,
                             { "DeltaRampUp" , std::vector< double >( 6 ,
                                                                   30 ) } ,
                             { "DeltaRampDown" , std::vector< double >( 6 ,
                                                                     30 ) } } ,
                           { } , { { "InitUpDownTime" , -5 } } ,
                           { { "MinUpTime" , up } , { "MinDownTime" , 1 } } );
  generate_all_wf( tub , ThermalUnitBlock::TForm );
  auto u = tub->get_commitment( 0 );
  auto p = tub->get_active_power( 0 );
  auto v = tub->get_start_up();
  auto w = tub->get_shut_down();
  const auto what = "T rows, MinUpTime " + std::to_string( up );
  if( up == 4 ) {
   check( has_max_row( tub , { { &u[ 3 ] , 100 } , { &p[ 3 ] , -1 } ,
                               { &w[ 4 ] , -80 } , { &v[ 3 ] , -80 } ,
                               { &v[ 2 ] , -50 } , { &v[ 1 ] , -20 } } ) ,
          what + ": (24) at 3 is not KOW (38)" );
   check( has_max_row( tub , { { &u[ 1 ] , 100 } , { &p[ 1 ] , -1 } ,
                               { &w[ 2 ] , -80 } , { &w[ 3 ] , -50 } ,
                               { &w[ 4 ] , -20 } , { &v[ 1 ] , -80 } } ) ,
          what + ": (26) at 1 is not KOW (41)" );
   }
  else {
   check( has_max_row( tub , { { &u[ 3 ] , 100 } , { &p[ 3 ] , -1 } ,
                               { &w[ 4 ] , -80 } , { &v[ 3 ] , -80 } ,
                               { &v[ 2 ] , -50 } } ) ,
          what + ": (24) at 3 is not KOW (38)" );
   check( has_max_row( tub , { { &u[ 3 ] , 100 } , { &p[ 3 ] , -1 } ,
                               { &v[ 3 ] , -80 } , { &v[ 2 ] , -50 } ,
                               { &v[ 1 ] , -20 } } ) ,
          what + ": (25) at 3 is not KOW (40)" );
   check( has_max_row( tub , { { &u[ 1 ] , 100 } , { &p[ 1 ] , -1 } ,
                               { &w[ 2 ] , -80 } , { &w[ 3 ] , -50 } ,
                               { &w[ 4 ] , -20 } } ) ,
          what + ": (26) at 1 is not KOW (41)" );
   }
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The shut-down limit of the run that the state before the horizon
 * imposes: on since 1 instant with MinUpTime 3, the unit stays on at 0 and
 * 1 and may shut down at 2 only from at most ShutDownLimit[ 2 ] = 2 at 1;
 * with no ramp, a profit at 0 and 1 and a cost at 2, the optimum is -120
 * (10 at 0, 2 at 1, off at 2), in every formulation and with the DP
 * Solvers. */

static void test_thermal_shut_down_limit_at_t0( void )
{
 auto make = []( void ) {
  return( new_unit_gen( false , 3 ,
                        { { "MinPower" , { 1 , 1 , 1 } } ,
                          { "MaxPower" , { 10 , 10 , 10 } } ,
                          { "StartUpLimit" , { 10 , 10 , 10 } } ,
                          { "ShutDownLimit" , { 2 , 2 , 2 } } ,
                          { "LinearTerm" , { -10 , -10 , 100 } } } ,
                        { { "InitialPower" , 5 } } ,
                        { { "InitUpDownTime" , 1 } } ,
                        { { "MinUpTime" , 3 } , { "MinDownTime" , 1 } } ) );
  };
 check_all_forms( make , -120 , "shut-down limit at t0" );
 }


/*--------------------------------------------------------------------------*/
/* Tests of fvfix-HYD, to be pasted in UCBlock/test/test.cpp after
 * test_slack_unit() (they use write_HU(), new_HU(), turbine_HU(),
 * hydro_point(), new_BU(), obj_coef(), generate_all(), check(), close(),
 * str(), new_group(), put()). Extra #include: none (<cmath> is there).
 *
 * Call lines for main(), after test_slack_unit();
 *
 *  test_hydro_set_inflow_subset();
 *  test_hydro_initial_flow_absent();
 *  test_hydro_cost_without_datum();
 *  test_hydro_volume_bound_alone();
 *  test_single_value_costs();
 *  test_battery_design_ub();
 *  test_battery_design_zero_max();
 *  test_battery_kappa_infinite_storage();
 */
/*--------------------------------------------------------------------------*/
/* set_inflow( Subset ) takes the indices n T + t of all the instants, not
 * only those below the number of reservoirs, and refuses those from R T on;
 * the balance of the instant follows. */

static void test_hydro_set_inflow_subset( void )
{
 std::string why;
 auto d = turbine_HU( 3 );
 d.initV = { 5 };
 auto b = new_HU( d , why );
 if( ! b ) {
  check( false , "hydro set_inflow( Subset ): throws " + why );
  return;
  }
 generate_all( b );
 std::vector< double > val = { 4 };
 try {
  b->set_inflow( Block::MF_dbl_sp( val ) , Subset( { 2 } ) );
  check( b->get_inflows()[ 0 ][ 2 ] == 4 ,
	 "hydro set_inflow( { 2 } ): inflow at 2 is " +
	 str( b->get_inflows()[ 0 ][ 2 ] ) + " instead of 4" );
  check( hydro_point( b , { { 0 , 0 , 0 } } , { { 0 , 0 , 0 } } ,
		      { { 5 , 5 , 9 } } ) ,
	 "hydro set_inflow( { 2 } ): the inflow 4 is not in the balance "
	 "of instant 2" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "hydro set_inflow( { 2 } ) with R = 1, "
			      "T = 3: " ) + e.what() );
  }
 bool thrown = false;
 try {
  b->set_inflow( Block::MF_dbl_sp( val ) , Subset( { 3 } ) );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "hydro set_inflow( { 3 } ) with R T = 3 accepted" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* With "InitialFlowRate" absent, set_initial_flow_rate() on some of the
 * arcs gives the vector one entry per arc: the arcs not set keep 0 (a vector
 * of size 1 would be read as the value of every arc, a shorter one read out
 * of range). */

static void test_hydro_initial_flow_absent( void )
{
 HUData d;
 d.T = 2;
 d.A = 3;
 d.start = { 0 , 0 , 0 };
 d.end = { 1 , 1 , 1 };
 d.maxF.assign( 6 , 10 );
 d.maxP.assign( 6 , 10 );
 d.lin = { 1 , 1 , 1 };
 d.maxV.assign( 2 , 100 );
 std::string why;
 auto b = new_HU( d , why );
 if( ! b ) {
  check( false , "hydro initial flow, absent: throws " + why );
  return;
  }
 std::vector< double > val = { 2 };
 b->set_initial_flow_rate( Block::MF_dbl_sp( val ) , Subset( { 0 } ) );
 check( ( b->get_initial_flow_rate( 0 ) == 2 ) &&
	( b->get_initial_flow_rate( 1 ) == 0 ) &&
	( b->get_initial_flow_rate( 2 ) == 0 ) ,
	"hydro set_initial_flow_rate( { 0 } , 2 ), datum absent: flows " +
	str( b->get_initial_flow_rate( 0 ) ) + ", " +
	str( b->get_initial_flow_rate( 1 ) ) + ", " +
	str( b->get_initial_flow_rate( 2 ) ) + " instead of 2, 0, 0" );
 delete b;

 b = new_HU( d , why );
 val = { 1 , 3 };
 b->set_initial_flow_rate( Block::MF_dbl_sp( val ) , Range( 0 , 2 ) );
 check( ( b->get_initial_flow_rate( 0 ) == 1 ) &&
	( b->get_initial_flow_rate( 1 ) == 3 ) &&
	( b->get_initial_flow_rate( 2 ) == 0 ) ,
	"hydro set_initial_flow_rate( [ 0 , 2 ) ), datum absent: flow of "
	"arc 2 " + str( b->get_initial_flow_rate( 2 ) ) + " instead of 0" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* An Objective generated without "ActivePowerCost" has no term in the
 * active power: set_active_power_cost() then adds the terms of the arcs it
 * sets, at every instant, instead of throwing after changing the data. */

static void test_hydro_cost_without_datum( void )
{
 for( bool range : { false , true } ) {
  const std::string w = range ? "( Range )" : "( Subset )";
  std::string why;
  auto b = new_HU( turbine_HU( 2 ) , why );
  if( ! b ) {
   check( false , "hydro cost without datum: throws " + why );
   return;
   }
  generate_all( b );
  std::vector< double > val = { 7 };
  try {
   if( range )
    b->set_active_power_cost( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
   else
    b->set_active_power_cost( Block::MF_dbl_sp( val ) , Subset( { 0 } ) );
   check( close( obj_coef( b , b->get_active_power( 0 , 0 ) ) , 7 ) &&
	  close( obj_coef( b , b->get_active_power( 0 , 1 ) ) , 7 ) ,
	  "hydro set_active_power_cost" + w + " without the datum: "
	  "coefficients " + str( obj_coef( b , b->get_active_power( 0 , 0 ) ) )
	  + " and " + str( obj_coef( b , b->get_active_power( 0 , 1 ) ) ) +
	  " instead of 7" );
   val = { 2 };
   if( range )
    b->set_active_power_cost( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
   else
    b->set_active_power_cost( Block::MF_dbl_sp( val ) , Subset( { 0 } ) );
   check( close( obj_coef( b , b->get_active_power( 0 , 1 ) ) , 2 ) ,
	  "hydro set_active_power_cost" + w + ", second change: "
	  "coefficient " + str( obj_coef( b , b->get_active_power( 0 , 1 ) ) )
	  + " instead of 2" );
   }
  catch( std::exception & e ) {
   check( false , "hydro set_active_power_cost" + w + " without the "
	  "datum: " + e.what() );
   }
  delete b;
  }
 }

/*--------------------------------------------------------------------------*/
/* An arc has only the Variable that the data and the other one do not give:
 * the turbine with the equality and the pump only the power, the spillway
 * only the flow, the idle arc none. With ramps that never bind every arc has
 * the flow, and the problem is the same: the two values are equal and the
 * Solution of each Block is a feasible point of the other one. */

static void test_hydro_one_variable( void )
{
 // two reservoirs; arcs: turbine 0 -> 1 (power 2 per unit of flow), pump
 // 0 -> 1 (power 4), spillway 0 -> 1, idle arc 0 -> 1, turbine 1 -> sea with
 // a piece that may produce less (no spillway), spillway 1 -> sea too small
 auto data = []( bool ramps ) {
  HUData d;
  d.T = 3;
  d.R = 2;
  d.A = 6;
  d.start = { 0 , 0 , 0 , 0 , 1 , 1 };
  d.end = { 1 , 1 , 1 , 1 , 2 , 2 };
  d.dn = { 1 , 0 , 1 , 0 , 0 , 0 };
  d.exact = { 1 , 0 , 0 , 0 , 0 , 0 };
  d.lin = { 2 , 4 , 0 , 1 , 3 , 0 };
  for( Index t = 0 ; t < d.T ; ++t ) {
   for( double x : { 0 , -5 , 0 , 0 , 0 , 0 } )
    d.minF.push_back( x );
   for( double x : { 10 , 0 , 50 , 0 , 8 , 1 } )
    d.maxF.push_back( x );
   for( double x : { 0 , -12 , 0 , 0 , 0 , 0 } )
    d.minP.push_back( x );
   for( double x : { 14 , 0 , 0 , 0 , 24 , 0 } )
    d.maxP.push_back( x );
   }
  d.initV = { 20 , 2 };
  d.maxV = { 21 , 21 , 21 , 9 , 9 , 9 };
  d.inflows = { 6 , 12 , 0 , 1 , 0 , 3 };
  if( ramps )
   d.rampUp.assign( d.T * d.A , 1000 );
  return( d );
  };

 std::string why;
 std::unique_ptr< HydroUnitBlock > one( new_HU( data( false ) , why ) );
 std::unique_ptr< HydroUnitBlock > both( new_HU( data( true ) , why ) );
 if( ( ! one ) || ( ! both ) ) {
  check( false , "hydro one Variable: throws " + why );
  return;
  }
 generate_all( one.get() );
 generate_all( both.get() );

 const std::vector< bool > flow = { false , false , true , false , true ,
				    true };
 const std::vector< bool > power = { true , true , false , false , true ,
				     false };
 for( Index l = 0 ; l < flow.size() ; ++l ) {
  const auto arc = "hydro one Variable, arc " + std::to_string( l ) + ": ";
  check( ( one->get_flow_rate( l ) != nullptr ) == flow[ l ] ,
	 arc + "the flow is there or not against the data" );
  check( ( one->get_active_power( l ) != nullptr ) == power[ l ] ,
	 arc + "the power is there or not against the data" );
  check( both->get_flow_rate( l ) != nullptr ,
	 arc + "no flow with the ramps" );
  }

 // the costs reach the arcs without power as well, where they do nothing
 std::vector< double > cost = { -3 , -2 , 5 , 5 , -1 , 5 };
 one->set_active_power_cost( Block::MF_dbl_sp( cost ) , Range( 0 , 6 ) );
 both->set_active_power_cost( Block::MF_dbl_sp( cost ) , Range( 0 , 6 ) );

 const auto sname = milp_solver();
 if( sname.empty() )
  return;

 SimpleConfiguration< std::pair< double , int > > tol( { 1e-6 , 0 } );
 auto solve = [ & ]( HydroUnitBlock * from , HydroUnitBlock * to ,
		     const std::string & what ) {
  auto slv = new_DP( sname );
  from->register_Solver( slv );
  double v = std::nan( "" );
  if( slv->compute() == Solver::kOK ) {
   v = slv->get_var_value();
   slv->get_var_solution();
   std::unique_ptr< Solution > sol( from->get_Solution( nullptr , false ) );
   sol->write( to );
   check( to->is_feasible( false , &tol ) ,
	  "hydro one Variable: the Solution " + what +
	    " is not feasible in the other Block" );
   for( Index l = 0 ; l < flow.size() ; ++l )
    for( Index t = 0 ; t < 3 ; ++t )
     check( close( from->get_flow_rate_value( l , t ) ,
		   to->get_flow_rate_value( l , t ) ) ,
	    "hydro one Variable: the Solution " + what + " changes a flow" );
   }
  from->unregister_Solver( slv , true );
  return( v );
  };

 const auto v1 = solve( one.get() , both.get() , "without the Variable" );
 const auto v2 = solve( both.get() , one.get() , "with all of them" );
 check( ( v1 < -1 ) && close( v1 , v2 ) , "hydro one Variable: the value is " +
					  str( v1 ) + " instead of " +
					  str( v2 ) );
 }

/*--------------------------------------------------------------------------*/
/* A volume bound given alone is checked against the other one, absent and
 * hence 0: a positive MinVolumetric without MaxVolumetric (an empty
 * feasible set) and a negative MaxVolumetric are refused, a zero
 * MinVolumetric alone is accepted. */

static void test_hydro_volume_bound_alone( void )
{
 auto make = []( const std::string & name , double v ) -> HydroUnitBlock * {
  auto d = turbine_HU( 2 );
  d.maxV.clear();
  auto g = new_group( "HU" , true );
  write_HU( g , d );
  put( g , name , { g.getDim( "NumberReservoirs" ) ,
		    g.getDim( "TimeHorizon" ) } , { v , v } );
  try {
   return( dynamic_cast< HydroUnitBlock * >( Block::new_Block( g ) ) );
   }
  catch( std::exception & ) {
   return( nullptr );
   }
  };

 auto b = make( "MinVolumetric" , 3 );
 check( ! b , "hydro: MinVolumetric 3 without MaxVolumetric accepted" );
 delete b;
 b = make( "MaxVolumetric" , -1 );
 check( ! b , "hydro: MaxVolumetric -1 without MinVolumetric accepted" );
 delete b;
 b = make( "MinVolumetric" , 0 );
 check( b != nullptr , "hydro: MinVolumetric 0 without MaxVolumetric "
	"refused" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* The overloads that set one cost value give it to every arc (hydro) or
 * every instant (battery, intermittent, slack), in the data and in the
 * Objective. */

static void test_single_value_costs( void )
{
 // hydro, two arcs
 {
  HUData d;
  d.T = 2;
  d.A = 2;
  d.start = { 0 , 0 };
  d.end = { 1 , 1 };
  d.maxF.assign( 4 , 10 );
  d.maxP.assign( 4 , 10 );
  d.lin = { 1 , 1 };
  d.maxV.assign( 2 , 100 );
  std::string why;
  if( auto b = new_HU( d , why ) ) {
   generate_all( b );
   b->set_active_power_cost( 5.0 );
   bool ok = true;
   for( Index l = 0 ; l < 2 ; ++l )
    for( Index t = 0 ; t < 2 ; ++t )
     ok = ok && close( obj_coef( b , b->get_active_power( l , t ) ) , 5 );
   check( ok , "hydro set_active_power_cost( 5 ): not 5 on every arc" );
   delete b;
   }
  else
   check( false , "hydro, two arcs: throws " + why );
  }

 // battery
 if( auto bu = new_BU( 4 , { { "MinStorage" , { 0 , 0 , 0 , 0 } } ,
			     { "MaxStorage" , { 9 , 9 , 9 , 9 } } ,
			     { "MaxPower" , { 5 , 5 , 5 , 5 } } } ) ) {
  generate_all( bu );
  bu->set_cost( 3.0 );
  check( bu->get_cost() == std::vector< double >( 4 , 3 ) ,
	 "battery set_cost( 3 ): the cost is not 3 at every instant" );
  auto p = bu->get_active_power( 0 );
  check( close( obj_coef( bu , & p[ 3 ] ) , -3 ) ,
	 "battery set_cost( 3 ): coefficient at 3 is " +
	 str( obj_coef( bu , & p[ 3 ] ) ) + " instead of -3" );
  delete bu;
  }
 else
  check( false , "battery for set_cost( double ): not read" );

 // intermittent
 {
  auto g = new_group( "IU" , true );
  g.putAtt( "type" , "IntermittentUnitBlock" );
  auto T = g.addDim( "TimeHorizon" , 3 );
  put( g , "MaxPower" , T , { 7 , 3 , 5 } );
  auto ib = dynamic_cast< IntermittentUnitBlock * >( Block::new_Block( g ) );
  if( ib ) {
   generate_all( ib );
   ib->set_active_power_cost( 4.0 );
   check( ib->get_active_power_cost() == std::vector< double >( 3 , 4 ) ,
	  "intermittent set_active_power_cost( 4 ): not 4 at every instant" );
   delete ib;
   }
  else
   check( false , "intermittent for set_active_power_cost( double ): not "
	  "read" );
  }

 // slack
 {
  auto g = new_group( "SU" , true );
  g.putAtt( "type" , "SlackUnitBlock" );
  auto T = g.addDim( "TimeHorizon" , 3 );
  put( g , "MaxPower" , T , { 100 , 100 , 100 } );
  auto sb = dynamic_cast< SlackUnitBlock * >( Block::new_Block( g ) );
  if( sb ) {
   generate_all( sb );
   sb->set_active_power_cost( 6.0 );
   check( sb->get_active_power_cost() == std::vector< double >( 3 , 6 ) ,
	  "slack set_active_power_cost( 6 ): not 6 at every instant" );
   delete sb;
   }
  else
   check( false , "slack for set_active_power_cost( double ): not read" );
  }
 }

/*--------------------------------------------------------------------------*/
/* The bound of the design used by the node injection bounds of a battery is
 * that of the battery design, which alone bounds the power: 5 with a
 * battery design up to 5 and no converter design (the default 1 of the
 * latter does not count), also with a converter design up to 2, and 1 with
 * a converter design alone. */

static void test_battery_design_ub( void )
{
 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 } } };

 struct Case { bool batt; bool conv; double ub; };
 for( const auto & c : { Case{ true , false , 5 } , Case{ true , true , 5 } ,
			 Case{ false , true , 1 } } ) {
  auto data = base;
  if( c.batt ) {
   data.push_back( { "BatteryInvestmentCost" , { 1 } } );
   data.push_back( { "BatteryMaxCapacityDesign" , { 5 } } );
   }
  if( c.conv ) {
   data.push_back( { "ConverterInvestmentCost" , { 1 } } );
   data.push_back( { "ConverterMaxCapacityDesign" , { 2 } } );
   }
  std::string why;
  auto bu = new_BU( 2 , data , & why );
  if( ! bu ) {
   check( false , "battery design ub: not read: " + why );
   continue;
   }
  check( bu->get_design_ub() == c.ub ,
	 std::string( "battery design ub with " ) +
	 ( c.batt ? "battery " : "" ) + ( c.conv ? "converter " : "" ) +
	 "design: " + str( bu->get_design_ub() ) + " instead of " +
	 str( c.ub ) );
  delete bu;
  }
 }

/*--------------------------------------------------------------------------*/
/* A continuous battery design with BatteryMaxCapacityDesign = 0 and a
 * positive BatteryMinCapacityDesign has an empty domain and is refused;
 * with both bounds 0 it is accepted. */

static void test_battery_design_zero_max( void )
{
 const std::vector< std::pair< std::string , std::vector< double > > > base =
  { { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
    { "MaxPower" , { 10 , 10 } } , { "BatteryInvestmentCost" , { 1 } } ,
    { "BatteryMaxCapacityDesign" , { 0 } } };
 auto data = base;
 data.push_back( { "BatteryMinCapacityDesign" , { 1 } } );
 auto bu = new_BU( 2 , data );
 check( ! bu , "battery: design in [ 1 , 0 ] accepted" );
 delete bu;
 std::string why;
 bu = new_BU( 2 , base , & why );
 check( bu != nullptr , "battery: design in [ 0 , 0 ] refused: " + why );
 delete bu;
 }

/*--------------------------------------------------------------------------*/
/* get_kappa_linearization() of a battery with an infinite MaxStorage (and
 * MinStorage) and all the duals 0 is 0, not the NaN of 0 times an infinite
 * bound. */

static void test_battery_kappa_infinite_storage( void )
{
 auto bu = new_BU( 2 , { { "MinStorage" , { -INF , -INF } } ,
			 { "MaxStorage" , { INF , INF } } ,
			 { "MaxPower" , { 10 , 10 } } } );
 if( ! bu ) {
  check( false , "battery with infinite storage bounds: not read" );
  return;
  }
 generate_all( bu );
 const double l = bu->get_kappa_linearization();
 check( l == 0 , "battery kappa linearization, infinite storage bounds and "
	"zero duals: " + str( l ) + " instead of 0" );
 delete bu;
 }

/*--------------------------------------------------------------------------*/
/* get_kappa_linearization() of a battery with infinite bounds, with the
 * duals that a Solver leaves on rows that bound nothing: noise of the order
 * of 1e-16, of either sign, here on every row. An infinite side gives no
 * term, so the linearization is finite, and as small as the noise times the
 * finite bounds. Once the storage is infinite, once the power, as in the
 * Store of PyPSA. */

static void test_battery_kappa_noise_duals( void )
{
 using Data = std::vector< std::pair< std::string , std::vector< double > > >;
 const std::vector< std::pair< std::string , Data > > cases = {
  { "infinite storage" ,
    { { "MinStorage" , { -INF , -INF } } ,
      { "MaxStorage" , { INF , INF } } ,
      { "MinPower" , { -10 , -10 } } ,
      { "MaxPower" , { 10 , 10 } } } } ,
  { "infinite power" ,
    { { "MinStorage" , { 0 , 0 } } ,
      { "MaxStorage" , { 50 , 50 } } ,
      { "MinPower" , { -INF , -INF } } ,
      { "MaxPower" , { INF , INF } } } } ,
  { "infinite power, C-rates 0" ,
    { { "MinStorage" , { 0 , 0 } } ,
      { "MaxStorage" , { 50 , 50 } } ,
      { "MinPower" , { -INF , -INF } } ,
      { "MaxPower" , { INF , INF } } ,
      { "MaxCRateCharge" , { 0 } } ,
      { "MaxCRateDischarge" , { 0 } } } }
  };

 for( const auto & [ what , data ] : cases ) {
  auto bu = new_BU( 2 , data );
  if( ! bu ) {
   check( false , "battery, " + what + ", noise duals: not read" );
   continue;
   }
  generate_all( bu );
  std::vector< ColVariable * > vars;
  std::vector< RowConstraint * > rows;
  tree_of( bu , vars , rows );
  for( const double noise : { 1e-16 , -1e-16 } ) {
   for( auto r : rows )
    r->set_dual( noise );
   const double l = bu->get_kappa_linearization();
   check( std::isfinite( l ) && ( std::abs( l ) < 1e-12 ) ,
	  "battery, " + what + ", duals " + str( noise ) +
	    ": kappa linearization " + str( l ) );
   }
  delete bu;
  }
 }

/*--------------------------------------------------------------------------*/
/* The bounds of the node injections of an ECNetworkBlock whose only unit is
 * a battery of power in [ - inf , + inf ], as the Store of PyPSA: they are
 * infinite, not NaN, also at kappa 0, where the unit is still free [see
 * BatteryUnitBlock], and the derivative with respect to the kappa is finite
 * with the duals 0 and with a noise of either sign on the bound of the
 * node, an infinite side giving no term. */

static void test_injection_bounds_infinite_store( void )
{
 using QrySbst =
   Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & , bool >;
 using SetSbst =
   Block::FunctionType< Block::MF_dbl_sp , Block::Subset && , bool >;
 const std::string tag = "injection bounds, infinite store";

 auto g = new_group( "UCECS" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 1 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto G = g.addDim( "NumberElectricalGenerators" , 1 );
 g.addDim( "NumberNetworks" , 1 );
 g.addDim( "NumberIntervals" , 1 );
 for( const auto & [ name , value ] :
      { std::pair< const char * , const char * >( "NetworkBlockClassname" ,
						 "ECNetworkBlock" ) ,
	std::pair< const char * , const char * >( "NetworkDataClassname" ,
						 "ECNetworkData" ) } )
  g.addVar( name , netCDF::NcString() ).putVar( &value );
 put( g , "ActivePowerDemand" , { N , TH } , { 0 , 50 } );
 put( g , "SellPrice" , 50.0 );
 put( g , "BuyPrice" , 200.0 );
 put( g , "RewardPrice" , 100.0 );
 put( g , "PeakTariff" , 0.0 );
 put_int( g , "GeneratorNode" , G , { 0 } );
 auto u = g.addGroup( "UnitBlock_0" );
 u.putAtt( "type" , "BatteryUnitBlock" );
 put( u , "MinPower" , -INF );
 put( u , "MaxPower" , INF );
 put( u , "MinStorage" , 0.0 );
 put( u , "MaxStorage" , 50.0 );

 std::unique_ptr< UCBlock > uc(
   dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 if( ! uc ) {
  check( false , tag + ": the UCBlock is not read" );
  return;
  }
 generate_all( uc.get() );
 auto rows =
   uc->get_network_block( 0 )->get_static_constraint< BoxConstraint , 2 >(
     "Node_Injection_Bound_Const_Network" );
 const auto setter = Block::get_method< SetSbst >( "UCBlock::resize_unit" );
 const auto getter =
   Block::get_method< QrySbst >( "UCBlock::get_resize_unit_linearization" );
 if( ! ( rows && setter && getter ) ) {
  check( false , tag + ": no rows of the bounds, or the methods are not "
		      "registered" );
  return;
  }
 auto & row = ( *rows )[ 0 ][ 0 ];

 for( const double kappa : { 1.0 , 0.0 } ) {
  const std::vector< double > f = { kappa };
  std::invoke( *setter , uc.get() , Block::MF_dbl_sp( f ) ,
	       Block::Subset{ 0 } ,
	       true , eNoBlck , eNoBlck );
  const std::string at = tag + ", kappa " + str( kappa );
  check( ( row.get_lhs() == -INF ) && ( row.get_rhs() == INF ) ,
	 at + ": the bound of node 0 is [ " + str( row.get_lhs() ) + " , " +
	   str( row.get_rhs() ) + " ], not [ - inf , + inf ]" );
  for( const double dual : { 0.0 , 1e-16 , -1e-16 } ) {
   row.set_dual( dual );
   double d = 7;
   std::invoke( *getter , uc.get() , Block::MF_dbl_msp( &d , 1 ) ,
		Block::Subset{ 0 } , true );
   check( std::isfinite( d ) ,
	  at + ", dual " + str( dual ) + ": the derivative is " + str( d ) );
   }
  row.set_dual( 0 );
  }
 }

/*--------------------------------------------------------------------------*/
/* An infinite power or flow limit with a design is refused, since the design
 * multiplies it in its rows, where it would be an infinite coefficient: an
 * IntermittentUnitBlock with InvestmentCost and an infinite MaxPower is not
 * read, and one with a finite MaxPower refuses an infinite one in
 * set_maximum_power(); a DCNetworkBlock line with a design variable and an
 * infinite MaxPowerFlow throws when its rows are generated. */

static void test_design_infinite_refused( void )
{
 const auto refused = []( const std::function< void( void ) > & f ) {
  try {
   f();
   }
  catch( const std::exception & ) {
   return( true );
   }
  return( false );
  };

 const auto iu_group = []( double maxp ) {
  auto g = new_group( "IUDES" , true );
  g.putAtt( "type" , "IntermittentUnitBlock" );
  auto T = g.addDim( "TimeHorizon" , 2 );
  put( g , "MaxPower" , T , { maxp , maxp } );
  put( g , "InvestmentCost" , 1 );
  return( g );
  };

 // Block::new_Block() reports the exception and gives no Block
 check( refused( [ & ]() {
	 auto b = Block::new_Block( iu_group( INF ) );
	 delete b;
	 if( ! b )
	  throw( std::logic_error( "not read" ) );
	 } ) ,
	"intermittent with a design and an infinite power: read" );

 std::unique_ptr< IntermittentUnitBlock > iu(
   dynamic_cast< IntermittentUnitBlock * >(
     Block::new_Block( iu_group( 5 ) ) ) );
 if( ! iu )
  check( false , "intermittent with a design and a finite power: not read" );
 else {
  const std::vector< double > p = { INF };
  check( refused( [ & ]() {
	  iu->set_maximum_power( Block::MF_dbl_sp( p ) , Block::Subset{ 0 } ,
				 true );
	  } ) ,
	 "intermittent with a design: an infinite power accepted by the "
	 "Subset setter" );
  check( refused( [ & ]() {
	  iu->set_maximum_power( Block::MF_dbl_sp( p ) ,
				 Block::Range( 0 , 1 ) );
	  } ) ,
	 "intermittent with a design: an infinite power accepted by the "
	 "Range setter" );
  }

 auto g = write_net( "DCNetworkBlock" , 2 , { { 0 , 1 , 0 , -5 , INF } } ,
		     { 0 , 0 } );
 std::unique_ptr< DCNetworkBlock > nb(
   dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) ) );
 std::vector< ColVariable > x( 1 );
 Subset which = { 0 };
 nb->set_design_variables( &x , &which );
 SimpleConfiguration< int > kirchhoff( 2 );
 nb->generate_abstract_variables( &kirchhoff );
 check( refused( [ & ]() { nb->generate_abstract_constraints(); } ) ,
	"line with a design and an infinite flow limit: rows generated" );
 }

static netCDF::NcGroup
write_ac_uc( Index nodes ,
	     const std::vector< std::pair< int , int > > & lines ,
	     const std::vector< double > & dem , double qdem );

/*--------------------------------------------------------------------------*/
/* The same infinite bounds elsewhere, with no design: an IntermittentUnitBlock
 * of power + inf and a DCNetworkBlock line with flow limits - inf and + inf
 * keep infinite, not NaN, the sides of their rows at kappa 0, and their
 * derivatives with respect to the kappa are finite with the duals 0 and with
 * a noise of either sign on every row; the bounds of the reactive node
 * injections of the ACNetworkBlock of write_ac_uc(), whose thermal unit has
 * reactive power in [ - inf , + inf ], stay infinite with no copies. */

static void test_infinite_bounds_elsewhere( void )
{
 const auto noise = [ & ]( Block * b , const std::string & what ,
			   const std::function< double( void ) > & lin ) {
  std::vector< ColVariable * > vars;
  std::vector< RowConstraint * > rows;
  tree_of( b , vars , rows );
  for( const double dual : { 0.0 , 1e-16 , -1e-16 } ) {
   for( auto r : rows )
    r->set_dual( dual );
   const double l = lin();
   check( std::isfinite( l ) , what + ", duals " + str( dual ) +
				": the derivative is " + str( l ) );
   }
  };

 const auto free_row = []( const RowConstraint & r ) {
  return( ( ( r.get_lhs() == -INF ) || ( r.get_rhs() == INF ) ) &&
	   ( ! std::isnan( r.get_lhs() ) ) &&
	   ( ! std::isnan( r.get_rhs() ) ) );
  };

 // the intermittent unit
 {
  auto g = new_group( "IUINF" , true );
  g.putAtt( "type" , "IntermittentUnitBlock" );
  auto T = g.addDim( "TimeHorizon" , 2 );
  put( g , "MaxPower" , T , { INF , INF } );
  auto iu = dynamic_cast< IntermittentUnitBlock * >( Block::new_Block( g ) );
  if( ! iu )
   check( false , "intermittent of infinite power: not read" );
  else {
   generate_all( iu );
   for( const double kappa : { 1.0 , 0.0 } ) {
    iu->set_kappa( kappa );
    const auto & rows = iu->get_active_power_bound_constraints();
    check( ( ! rows.empty() ) && free_row( rows[ 0 ] ) ,
	   "intermittent of infinite power, kappa " + str( kappa ) +
	     ": the bound of the power is not free" );
    noise( iu , "intermittent of infinite power, kappa " + str( kappa ) ,
	   [ & ]() { return( iu->get_kappa_linearization() ); } );
    }
   delete iu;
   }
  }

 // the line
 {
  auto g =
    write_net( "DCNetworkBlock" , 2 , { { 0 , 1 , 1.0 , -INF , INF } } ,
	       { 0 , 0 } );
  auto nb = new_net( g , 2 );
  const auto setter = Block::get_method<
    Block::FunctionType< Block::MF_dbl_sp , Block::Subset && , bool > >(
    "DCNetworkBlock::resize" );
  const auto getter = Block::get_method<
    Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & , bool > >(
    "DCNetworkBlock::get_resize_linearization" );
  if( ! ( setter && getter ) )
   check( false , "line of infinite limits: the methods are not registered" );
  else
   for( const double kappa : { 1.0 , 0.0 } ) {
    const std::vector< double > k = { kappa };
    std::invoke( *setter , nb , Block::MF_dbl_sp( k ) , Block::Subset{ 0 } ,
		 true ,
		 eNoBlck , eNoBlck );
    const auto & rows = nb->get_power_flow_limit_HVDC_bounds();
    check( ( ! rows.empty() ) && free_row( rows[ 0 ] ) ,
	   "line of infinite limits, kappa " + str( kappa ) +
	     ": the limit of the flow is not free" );
    noise( nb , "line of infinite limits, kappa " + str( kappa ) , [ & ]() {
     double d = 7;
     std::invoke( *getter , nb , Block::MF_dbl_msp( &d , 1 ) ,
		  Block::Subset{ 0 } ,
		  true );
     return( d );
     } );
    }
  delete nb;
  }

 // the reactive injections
 {
  auto g = write_ac_uc( 2 , { { 0 , 1 } } , { 5 , 5 } , 0.5 );
  auto u = g.getGroup( "UnitBlock_0" );
  const double minus_inf = -INF;
  u.getVar( "MinReactivePower" ).putVar( &minus_inf );
  u.getVar( "MaxReactivePower" ).putVar( &INF );
  std::unique_ptr< UCBlock > uc(
    dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  const auto setter = Block::get_method<
    Block::FunctionType< Block::MF_dbl_sp , Block::Subset && , bool > >(
    "UCBlock::replicate" );
  if( ! ( uc && setter ) )
   check( false ,
	  "reactive injections, infinite reactive power: the "
	  "UCBlock is not read, or UCBlock::replicate is not registered" );
  else {
   generate_all( uc.get() );
   auto rows =
     uc->get_network_block( 0 )->get_static_constraint_v< BoxConstraint >(
       "Reactive_Node_Injection_Bound_Const_Network" );
   for( const double copies : { 1.0 , 0.0 } ) {
    const std::vector< double > f = { copies };
    std::invoke( *setter , uc.get() , Block::MF_dbl_sp( f ) ,
		 Block::Subset{ 0 } ,
		 true , eNoBlck , eNoBlck );
    check( rows && ( ! rows->empty() ) &&
	     ( ( *rows )[ 0 ].get_lhs() == -INF ) &&
	     ( ( *rows )[ 0 ].get_rhs() == INF ) ,
	   "reactive injections, infinite reactive power, copies " +
	     str( copies ) + ": the bound of node 0 is not [ - inf , + inf ]" +
	     ( rows && ( ! rows->empty() )
		 ? ", it is [ " + str( ( *rows )[ 0 ].get_lhs() ) + " , " +
		     str( ( *rows )[ 0 ].get_rhs() ) + " ]"
		 : std::string() ) );
    }
   }
  }
 }

/* Tests of fvfix-NET, to be put in wt-ucb/test/test.cpp next to
 * test_ac_flow_group() (they use write_net(), new_net(), NetLine, put*(),
 * new_group(), check(), close(), str()).
 *
 * Extra #include (after "DCNetworkBlock.h"):
 *
 *   #include "DesignNetworkBlock.h"
 *
 * Call lines for main(), after test_ac_flow_group();
 *
 *   test_ac_line_losses_virtual();
 *   test_design_missing_subnetworks();
 */

/*--------------------------------------------------------------------------*/
/* The losses of an ACNetworkBlock read through a DCNetworkBlock pointer, as
 * UCBlock and InvestmentFunction do: the AC get_line_losses() overrides the
 * DC one (all 0), and gives for each line the sum of its "from" and "to"
 * flows; an HVDC line (all impedances 0) is among them. The stub
 * recover_feasible_solution() returns an empty vector, also with values on
 * the flows. */

static void test_ac_line_losses_virtual( void )
{
 auto g = new_group( "ACL" , true );
 g.putAtt( "type" , "ACNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 put_int( g , "StartLine" , L , { 0 , 1 } );
 put_int( g , "EndLine" , L , { 1 , 2 } );
 put( g , "MinPowerFlow" , L , { -5 , -6 } );
 put( g , "MaxPowerFlow" , L , { 5 , 6 } );
 put( g , "LineSusceptance" , L , { 0 , 2 } );
 put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
 put( g , "LineReactance" , L , { 0 , 0.2 } );
 put( g , "LineResistance" , L , { 0 , 0.02 } );
 put( g , "NodeMaxVoltage" , N , { 1.1 , 1.1 , 1.1 } );
 put( g , "NodeMinVoltage" , N , { 0.9 , 0.9 , 0.9 } );
 put( g , "ReactiveDemand" , N , { 0.5 , 0.5 , 0.5 } );
 auto ac = dynamic_cast< ACNetworkBlock * >( Block::new_Block( g ) );
 check( ac , "AC losses: not read" );
 if( ! ac )
  return;
 ac->generate_abstract_variables();
 auto f = ac->get_static_variable_v< ColVariable >( "v_power_flow_real" );
 check( f && ( f->size() == 4 ) , "AC losses: no 4 flows" );
 if( ! ( f && ( f->size() == 4 ) ) ) {
  delete ac;
  return;
  }

 // from flows of lines 0, 1, then their to flows
 const std::vector< double > val = { 3 , -2 , -3 , 2.5 };
 for( Index i = 0 ; i < 4 ; ++i )
  ( *f )[ i ].set_value( val[ i ] );

 const DCNetworkBlock * dc = ac;
 const auto loss = dc->get_line_losses();
 check( loss.size() == 2 , "AC losses: " + std::to_string( loss.size() ) +
        " values through DCNetworkBlock instead of 2" );
 if( loss.size() == 2 ) {
  check( close( loss[ 0 ] , 0 ) , "AC losses: HVDC line " +
         str( loss[ 0 ] ) + " instead of 0" );
  check( close( loss[ 1 ] , 0.5 ) , "AC losses: AC line " +
         str( loss[ 1 ] ) + " instead of 0.5 (the DC version gives 0)" );
  }

 check( ac->recover_feasible_solution().empty() ,
        "AC recover_feasible_solution(): not empty" );

 delete ac;
 }

/*--------------------------------------------------------------------------*/
/* A DesignNetworkBlock with "NumberSubNetwork" = 3 and only the group
 * "NetworkBlock_0" (and then with none): the sub-Block 1 and 2 (all of
 * them, in the second case) are DCNetworkBlock with the NetworkData of the
 * DesignNetworkBlock, instead of being read out of range. */

static void test_design_missing_subnetworks( void )
{
 // the NetworkData of a two-node network with one line
 auto base = new_net( write_net( "DCNetworkBlock" , 2 , { { 0 , 1 , 1 ,
					      -5 , 5 } } , { 1 , 2 } ) , 2 );
 auto nd = base->get_NetworkData();

 for( bool first : { true , false } ) {
  const std::string who = std::string( "Design, " ) +
   ( first ? "only NetworkBlock_0" : "no NetworkBlock_<i>" );
  auto g = new_group( "DNB" , true );
  g.putAtt( "type" , "DesignNetworkBlock" );
  auto D = g.addDim( "NumberDesignLines" , 1 );
  g.addDim( "NumberSubNetwork" , 3 );
  put( g , "InvestmentCost" , D , { 10 } );
  put_int( g , "DesignLines" , D , { 0 } );
  if( first ) {
   auto s = g.addGroup( "NetworkBlock_0" );
   s.putAtt( "type" , "DCNetworkBlock" );
   auto SN = s.addDim( "NumberNodesD" , 2 );
   put( s , "ActiveDemand" , SN , { 1 , 2 } );
   }

  auto d = new DesignNetworkBlock();
  d->set_NetworkData( nd );
  try {
   d->deserialize( g );
   const auto & sub = d->get_nested_Blocks();
   check( sub.size() == 3 , who + ": " + std::to_string( sub.size() ) +
	  " sub-Block instead of 3" );
   for( Index n = 0 ; n < sub.size() ; ++n ) {
    auto nb = dynamic_cast< DCNetworkBlock * >( sub[ n ] );
    check( nb && ( nb->get_NetworkData() == nd ) , who + ": sub-Block " +
	   std::to_string( n ) + " not a DCNetworkBlock with the "
	   "NetworkData of the DesignNetworkBlock" );
    }
   }
  catch( std::exception & e ) {
   check( false , who + ": " + e.what() );
   }
  for( auto b : d->get_nested_Blocks() )
   delete b;
  delete d;
  }

 delete base;
 }

/*--------------------------------------------------------------------------*/
/* The bound psi of the run from before the horizon keeps the shut-down
 * term, as every other run: on since 5 instants at 40, with ShutDownLimit
 * 20 and a ramp down of 30, the run (0,2) (on at 0 and 1, off at 2) is at
 * most 20 + 30 = 50 at 0, which is the coefficient of its arc in the row
 * (27) of the pt formulation at 0 (100 without the term); the optimum, on
 * at 100 at every instant, is the same in every formulation. */

static void test_thermal_psi_initial_run( void )
{
 auto make = []( void ) {
  return( new_unit_gen( false , 3 ,
                        { { "MinPower" , { 10 , 10 , 10 } } ,
                          { "MaxPower" , { 100 , 100 , 100 } } ,
                          { "StartUpLimit" , { 100 , 100 , 100 } } ,
                          { "ShutDownLimit" , { 20 , 20 , 20 } } ,
                          { "DeltaRampUp" , { 100 , 100 , 100 } } ,
                          { "DeltaRampDown" , { 30 , 30 , 30 } } ,
                          { "LinearTerm" , { -10 , -10 , -10 } } } ,
                        { { "InitialPower" , 40 } } ,
                        { { "InitUpDownTime" , 5 } } ,
                        { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) );
  };
 auto tub = make();
 generate_all_wf( tub , ThermalUnitBlock::ptForm );
 auto rows = tub->get_static_constraint_v< FRowConstraint >(
                                                  "MaxPower_Const_Thermal" );
 std::vector< double > cf;
 if( rows && ( ! rows->empty() ) )
  if( auto lf = dynamic_cast< const LinearFunction * >(
                                       ( *rows )[ 0 ].get_function() ) )
   for( Index k = 0 ; k < lf->get_num_active_var() ; ++k )
    cf.push_back( lf->get_coefficient( k ) );
 std::string got;
 for( auto c : cf )
  got += " " + str( c );
 check( std::count( cf.begin() , cf.end() , 50.0 ) == 1 ,
        "psi of the initial run: the row (27) at 0 has" + got +
        ", no coefficient 50 of the arc ( 0 , 2 )" );
 delete tub;
 check_all_forms( make , -3000 , "psi of the initial run" );
 }

/*--------------------------------------------------------------------------*/
/// the unit generated in the formulation that the BlockConfig in the file
/// form selects [see TUBCfg-*.txt]; false if the file cannot be read

static bool generate_from_file( ThermalUnitBlock * tub ,
                                const std::string & form )
{
 auto bc = dynamic_cast< BlockConfig * >( read_test_cfg( form ) );
 if( ! bc )
  return( false );
 bc->apply( tub );
 delete bc;
 tub->generate_abstract_variables();
 tub->generate_abstract_constraints();
 tub->generate_objective();
 return( true );
 }

/*--------------------------------------------------------------------------*/
/// the value of the continuous relaxation of the unit, given by the
/// :MILPSolver of LPRelaxBSCfg.txt (or of the BlockSolverConfig file bscf,
/// e.g., LPRelaxBSCfg-cuts.txt, which separates the rows of the unit in
/// the relaxation): NaN if that Solver is not in the build or finds no
/// value, INF if the relaxation is infeasible

static double relaxation_value( ThermalUnitBlock * tub ,
                                const char * bscf )
{
 auto bsc = dynamic_cast< BlockSolverConfig * >( read_test_cfg( bscf ) );
 if( ! bsc )
  return( std::nan( "" ) );
 for( const auto & s : bsc->get_SolverNames() )
  if( ! Solver::has_Solver( s ) ) {
   delete bsc;
   return( std::nan( "" ) );
   }
 bsc->apply( tub );
 bsc->clear();
 double v = std::nan( "" );
 if( ! tub->get_registered_solvers().empty() ) {
  auto slv = tub->get_registered_solvers().front();
  try {
   const auto status = slv->compute();
   if( status == Solver::kOK )
    v = slv->get_var_value();
   else
    if( status == Solver::kInfeasible )
     v = INF;
   }
  catch( std::exception & e ) {
   std::cout << "the relaxation throws " << e.what() << std::endl;
   }
  }
 bsc->apply( tub );
 delete bsc;
 return( v );
 }

/*--------------------------------------------------------------------------*/
/* The restricted DP formulation [see ThermalUnitBlock::DPRestr], on a unit
 * off before the horizon and on one on since long (which has the arc
 * ( 0 , 0 ) of the shut-down at 0), six instants, ramps and minimum up and
 * down times of 2. It begins with fewer arcs than the DP formulation, and
 * generate_dynamic_variables() adds those of the path of the schedule in
 * the Variable, issuing Modification, and writes the path in them; called
 * again on the same path, it adds nothing and issues no Modification. Then
 * every arc of the graph of the DP formulation is added through a path that
 * passes by it, while a :MILPSolver is attached and receives the
 * Modification, but the on-arcs ( h , T ) and the off-arc ( T , T + 1 ),
 * which no schedule gives (its last run ends at T + 1) and which are the
 * same as ( h , T + 1 ): with all of them, the optimum and the value of
 * the continuous relaxation are those of the DP formulation, the latter
 * being the optimum, as the costs are linear. The same with priced
 * primary and secondary reserves, whose rows of the runs make the
 * continuous relaxation that of the convex hull of the schedules also
 * when the reserve is worth more than the output. The same with a
 * quadratic cost and the perspective cuts (PCuts), whose variables
 * \f$ z_t^{hk} \f$ and initial cuts the new arcs bring with them, the
 * formulations being then those of the cuts. Last, a unit
 * on before the horizon whose runs out of the source of the two paths are
 * both infeasible, and another one is not: the first arcs keep a path by
 * the latter, and the restricted formulation is feasible. */

static void test_thermal_DP_restricted( void )
{
 const Index T = 6;
 auto make = []( int initUD , double initP , bool res , bool pc ) {
  std::vector< std::pair< std::string , std::vector< double > > > vecs = {
                            { "MinPower" , { 2 , 2 , 2 , 2 , 2 , 2 } } ,
                            { "MaxPower" , { 10 , 10 , 10 , 10 , 10 , 10 } } ,
                            { "StartUpLimit" , { 5 , 5 , 5 , 5 , 5 , 5 } } ,
                            { "ShutDownLimit" , { 5 , 5 , 5 , 5 , 5 , 5 } } ,
                            { "DeltaRampUp" , { 4 , 4 , 4 , 4 , 4 , 4 } } ,
                            { "DeltaRampDown" , { 4 , 4 , 4 , 4 , 4 , 4 } } ,
                            { "LinearTerm" , { 3 , -4 , -6 , 2 , -5 , 4 } } ,
                            { "ConstTerm" , { 6 , 6 , 6 , 6 , 6 , 6 } } ,
                            { "StartUpCost" , { 10 , 10 , 10 , 10 , 10 ,
                                                10 } } };
  if( pc )
   vecs.push_back( { "QuadTerm" , { 0.5 , 0.3 , 0.4 , 0.2 , 0.6 , 0.1 } } );
  if( res ) {
   vecs.push_back( { "PrimaryRho" , { 0.2 , 0.2 , 0.3 , 0.2 , 0.2 , 0.3 } } );
   vecs.push_back( { "SecondaryRho" , { 0.1 , 0.2 , 0.1 , 0.2 , 0.1 ,
                                        0.2 } } );
   vecs.push_back( { "PrimarySpinningReserveCost" , { -9 , -1 , -12 , -2 ,
                                                      -8 , -3 } } );
   vecs.push_back( { "SecondarySpinningReserveCost" , { -4 , -7 , -1 , -6 ,
                                                        -2 , -5 } } );
   }
  auto tub = new_TU_vec( T , vecs , initUD , initP , 2 , 2 );
  if( res )
   tub->set_reserve_vars( 3 );
  return( tub );
  };
 const auto sname = milp_solver( false );

 struct Init { int ud; double p; bool res; bool pc; };
 for( const auto & init : std::vector< Init >{ { -3 , 0 , false , false } ,
                                               { 5 , 4 , false , false } ,
                                               { -3 , 0 , true , false } ,
                                               { 5 , 4 , true , false } ,
                                               { -3 , 0 , false , true } ,
                                               { 5 , 4 , true , true } } ) {
  const std::string what = "restricted DP formulation, InitUpDownTime " +
                           std::to_string( init.ud ) +
                           ( init.res ? ", reserves" : "" ) +
                           ( init.pc ? ", perspective cuts" : "" );
  auto full = make( init.ud , init.p , init.res , init.pc );
  auto tub = make( init.ud , init.p , init.res , init.pc );
  if( ( ! generate_from_file( full , init.pc ? "TUBCfg-DP-PC.txt"
                                             : "TUBCfg-DP.txt" ) ) ||
      ( ! generate_from_file( tub , init.pc ? "TUBCfg-DPRestr-PC.txt"
                                            : "TUBCfg-DPRestr.txt" ) ) ) {
   check( false , what + ": cannot read the BlockConfig" );
   delete full;
   delete tub;
   continue;
   }
  const auto & Yf = full->get_Y_plus();
  const auto & Ymf = full->get_Y_minus();
  check( tub->is_dp_restricted() && ( ! tub->get_commitment_plus() ) &&
         ( tub->get_Y_plus().size() + tub->get_Y_minus().size() <
           Yf.size() + Ymf.size() ) ,
         what + ": the formulation is not restricted" );

  // the graph: the source 0, the node 1 + h from which the on-arcs ( h , . )
  // start, the node 2 + T + k from which the off-arcs ( k , . ) start, the
  // sink 3 + 2 T
  const int SRC = 0 , SNK = 3 + 2 * T;
  auto ON = [ & ]( Index h ) { return( int( 1 + h ) ); };
  auto OFF = [ & ]( Index k ) { return( int( 2 + T + k ) ); };
  struct Arc { int tail; int head; bool on; std::pair< Index , Index > hk; };
  std::vector< Arc > arcs;
  for( const auto & a : Yf )
   arcs.push_back( { ( a.first == 0 ) && ( init.ud > 0 ) ? SRC :
                     ON( a.first ) ,
                     a.second == T + 1 ? SNK : OFF( a.second ) , true , a } );
  for( const auto & a : Ymf )
   arcs.push_back( { ( a.first == 0 ) && ( init.ud <= 0 ) ? SRC :
                     OFF( a.first ) ,
                     a.second == T + 1 ? SNK : ON( a.second ) , false , a } );

  // the arcs from the source to each node and from each node to the sink
  std::vector< int > pred( SNK + 1 , -1 ) , succ( SNK + 1 , -1 );
  for( bool changed = true ; changed ; ) {
   changed = false;
   for( int e = 0 ; e < int( arcs.size() ) ; ++e ) {
    const auto & a = arcs[ e ];
    if( ( ( a.tail == SRC ) || ( pred[ a.tail ] >= 0 ) ) &&
        ( pred[ a.head ] < 0 ) ) {
     pred[ a.head ] = e;
     changed = true;
     }
    if( ( ( a.head == SNK ) || ( succ[ a.head ] >= 0 ) ) &&
        ( succ[ a.tail ] < 0 ) ) {
     succ[ a.tail ] = e;
     changed = true;
     }
    }
   }

  // writes in the commitment the schedule of a path by the arc e; false if
  // there is none
  auto write_path = [ & ]( int e ) {
   std::vector< int > path = { e };
   for( int v = arcs[ e ].tail ; v != SRC ; v = arcs[ pred[ v ] ].tail )
    if( pred[ v ] < 0 )
     return( false );
    else
     path.push_back( pred[ v ] );
   for( int v = arcs[ e ].head ; v != SNK ; v = arcs[ succ[ v ] ].head )
    if( succ[ v ] < 0 )
     return( false );
    else
     path.push_back( succ[ v ] );
   auto u = tub->get_commitment( 0 );
   for( Index t = 0 ; t < T ; ++t )
    u[ t ].set_value( 0 );
   for( int f : path )
    if( arcs[ f ].on ) {
     const auto [ h , k ] = arcs[ f ].hk;
     for( Index t = h > 0 ? h - 1 : 0 ; t < std::min( k , T ) ; ++t )
      u[ t ].set_value( 1 );
     }
   return( true );
   };
  auto has_arc = [ & ]( const Arc & a ) {
   const auto & Y = a.on ? tub->get_Y_plus() : tub->get_Y_minus();
   return( std::find( Y.begin() , Y.end() , a.hk ) != Y.end() );
   };

  // an arc that is not there: added, with Modification, and written as 1
  int e0 = 0;
  while( ( e0 < int( arcs.size() ) ) &&
         ( has_arc( arcs[ e0 ] ) || ( arcs[ e0 ].on ? arcs[ e0 ].hk.second == T
                                      : arcs[ e0 ].hk.first == T ) ) )
   ++e0;
  if( ( e0 == int( arcs.size() ) ) || ( ! write_path( e0 ) ) ) {
   check( false , what + ": no arc to add" );
   delete full;
   delete tub;
   continue;
   }
  auto fs = new FakeSolver();
  tub->register_Solver( fs );
  fs->get_Modification_list().clear();
  tub->generate_dynamic_variables();
  const auto n1 = received( fs ).size();
  bool one = false;
  if( arcs[ e0 ].on ) {
   const auto & Y = tub->get_Y_plus();
   for( Index i = 0 ; i < Y.size() ; ++i )
    if( Y[ i ] == arcs[ e0 ].hk )
     one = ( tub->get_dp_y( i )->get_value() == 1 );
   }
  else {
   const auto & Y = tub->get_Y_minus();
   for( Index i = 0 ; i < Y.size() ; ++i )
    if( Y[ i ] == arcs[ e0 ].hk )
     one = ( tub->get_dp_ym( i )->get_value() == 1 );
   }
  check( has_arc( arcs[ e0 ] ) && ( n1 > 0 ) && one ,
         what + ": the arc is not added, or with no Modification, or not "
         "written as 1" );

  // the same path again: nothing changes
  const auto ny = tub->get_Y_plus().size() + tub->get_Y_minus().size();
  fs->get_Modification_list().clear();
  tub->generate_dynamic_variables();
  const auto n2 = received( fs ).size();
  check( ( n2 == 0 ) &&
         ( tub->get_Y_plus().size() + tub->get_Y_minus().size() == ny ) ,
         what + ": the same path again issues " + std::to_string( n2 ) +
         " Modification" );
  tub->unregister_Solver( fs , true );

  // all the arcs, a :MILPSolver attached
  Solver * slv = sname.empty() ? nullptr : Solver::new_Solver( sname );
  double v0 = std::nan( "" ) , v1 = std::nan( "" );
  if( slv ) {
   tub->register_Solver( slv );
   if( slv->compute() == Solver::kOK )
    v0 = slv->get_var_value();
   }
  auto by_schedule = [ & ]( const Arc & a ) {
   return( a.on ? a.hk.second != T : a.hk.first != T );
   };
  Index added = 0;
  for( int e = 0 ; e < int( arcs.size() ) ; ++e )
   if( by_schedule( arcs[ e ] ) && ( ! has_arc( arcs[ e ] ) ) ) {
    if( write_path( e ) )
     tub->generate_dynamic_variables();
    check( has_arc( arcs[ e ] ) , what + ": an arc is not added" );
    ++added;
    }
  check( added > 0 , what + ": no arc added" );
  double vf = std::nan( "" );
  if( slv ) {
   if( slv->compute() == Solver::kOK )
    v1 = slv->get_var_value();
   tub->unregister_Solver( slv , true );
   vf = milp_value( full , sname );
   check( v0 >= vf - 1e-6 , what + ": the optimum with the first arcs is " +
          str( v0 ) + ", below the " + str( vf ) + " of all of them" );
   check( close( v1 , vf ) , what + ": the optimum with all the arcs is " +
          str( v1 ) + " instead of " + str( vf ) );
   }
  else
   std::cout << what << ": no :MILPSolver, the optimum skipped"
             << std::endl;

  const auto r = relaxation_value( tub );
  const auto rf = relaxation_value( full );
  if( std::isnan( r ) || std::isnan( rf ) )
   std::cout << what << ": no relaxation value (no :MILPSolver of "
             << "LPRelaxBSCfg.txt?), skipped" << std::endl;
  else {
   check( close( r , rf ) , what + ": the continuous relaxation with all "
          "the arcs is " + str( r ) + " instead of " + str( rf ) );
   if( ! std::isnan( vf ) )
    check( close( rf , vf ) , what + ": the continuous relaxation of the "
           "DP formulation is " + str( rf ) + ", not its optimum " +
           str( vf ) );
   }

  delete full;
  delete tub;
  }

 // on since 1 at 10, MinUpTime 3 (init_t = 2), DeltaRampDown 1: the run
 // ( 0 , 2 ) cannot go down to ShutDownLimit[ 2 ] = 3, the run ( 0 , T + 1 )
 // to MaxPower[ 4 ] = 4, but ( 0 , 3 ) can to ShutDownLimit[ 3 ] = 8: the
 // first arcs have to keep it, or no path leaves the source
 const std::string what = "restricted DP formulation, no first run feasible";
 auto make2 = []( void ) {
  return( new_TU_vec( T , { { "MinPower" , { 1 , 1 , 1 , 1 , 1 , 1 } } ,
                            { "MaxPower" , { 10 , 10 , 10 , 10 , 4 , 10 } } ,
                            { "StartUpLimit" , { 3 , 3 , 3 , 3 , 3 , 3 } } ,
                            { "ShutDownLimit" , { 3 , 3 , 3 , 8 , 3 , 3 } } ,
                            { "DeltaRampDown" , { 1 , 1 , 1 , 1 , 1 , 1 } } ,
                            { "LinearTerm" , { 1 , 1 , 1 , 1 , 1 , 1 } } } ,
                      1 , 10 , 3 , 1 ) );
  };
 auto full = make2();
 auto tub = make2();
 if( ( ! generate_from_file( full , "TUBCfg-DP.txt" ) ) ||
     ( ! generate_from_file( tub , "TUBCfg-DPRestr.txt" ) ) )
  check( false , what + ": cannot read the BlockConfig" );
 else {
  const auto & Y = tub->get_Y_plus();
  const auto & Ym = tub->get_Y_minus();
  const std::pair< Index , Index > a03( 0 , 3 ) , a37( 3 , T + 1 );
  check( ( std::find( Y.begin() , Y.end() , a03 ) != Y.end() ) &&
         ( std::find( Ym.begin() , Ym.end() , a37 ) != Ym.end() ) ,
         what + ": the path by the run ( 0 , 3 ) is not there" );
  if( sname.empty() )
   std::cout << what << ": no :MILPSolver, skipped" << std::endl;
  else {
   const auto v = milp_value( tub , sname );
   const auto vf = milp_value( full , sname );
   check( ( vf < INF ) && ( v < INF ) && ( v >= vf - 1e-6 ) ,
          what + ": the optimum of the first arcs is " + str( v ) +
          ", that of the DP formulation " + str( vf ) );
   }
  }
 delete full;
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/*---------- THE SOCP AND THE STRENGTHENED RELAXATION OF THE AC MODEL ------*/
/*--------------------------------------------------------------------------*/
/// the first :MILPSolver of the build that solves a convex QCP (GUROBI
/// first, then CPLEX), empty if there is none

static std::string conic_solver( void )
{
 for( const auto & name : { "GRBMILPSolver" , "CPXMILPSolver" } )
  if( Solver::has_Solver( name ) )
   return( name );
 return( "" );
 }

/*--------------------------------------------------------------------------*/
/* A UCBlock of one instant on an ACNetworkBlock of nodes nodes and the AC
 * lines lines (start and end node of each; reactance 0.1 and resistance
 * 0.01 upwards with the index of the line, angle differences within +-30
 * degrees, a rating of 30), a ThermalUnitBlock at node 0 (power in
 * [ 1 , 20 ] at the cost of 1, reactive power in [ -5 , 5 ], on since 5
 * instants at the power of 5) and a
 * SlackUnitBlock at the last node (power cost 1000); the active demand of
 * node n is dem[ n ], the reactive one 0.5 at node 0 and qdem at the
 * others. */

static netCDF::NcGroup write_ac_uc( Index nodes ,
                    const std::vector< std::pair< int , int > > & lines ,
                    const std::vector< double > & dem , double qdem )
{
 auto g = new_group( "UCS" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 2 );
 auto N = g.addDim( "NumberNodes" , nodes );
 auto L = g.addDim( "NumberLines" , lines.size() );
 auto G = g.addDim( "NumberElectricalGenerators" , 2 );
 {
  const char * cls = "ACNetworkBlock";
  g.addVar( "NetworkBlockClassname" , netCDF::NcString() ).putVar( & cls );
  }
 if( ! lines.empty() ) {  // with no line there is no data of the lines
  const Index nl = lines.size();
  std::vector< int > st( nl ) , en( nl );
  std::vector< double > x( nl ) , r( nl );
  for( Index l = 0 ; l < nl ; ++l ) {
   st[ l ] = lines[ l ].first;
   en[ l ] = lines[ l ].second;
   x[ l ] = 0.1 + 0.02 * l;
   r[ l ] = 0.01 + 0.002 * l;
   }
  put_int( g , "StartLine" , L , st );
  put_int( g , "EndLine" , L , en );
  put( g , "MinPowerFlow" , L , std::vector< double >( nl , -30 ) );
  put( g , "MaxPowerFlow" , L , std::vector< double >( nl , 30 ) );
  put( g , "LineReactance" , L , x );
  put( g , "LineResistance" , L , r );
  put( g , "LineMinAngle" , L , std::vector< double >( nl , -30 ) );
  put( g , "LineMaxAngle" , L , std::vector< double >( nl , 30 ) );
  put( g , "LineRATEA" , L , std::vector< double >( nl , 30 ) );
  }
 put( g , "NodeConductance" , N , std::vector< double >( nodes , 0 ) );
 put( g , "NodeSusceptance" , N , std::vector< double >( nodes , 0 ) );
 put( g , "NodeMaxVoltage" , N , std::vector< double >( nodes , 1.1 ) );
 put( g , "NodeMinVoltage" , N , std::vector< double >( nodes , 0.9 ) );
 std::vector< double > qd( nodes , qdem );
 qd[ 0 ] = 0.5;
 put( g , "ActivePowerDemand" , { N , TH } , dem );
 put( g , "ReactivePowerDemand" , { N , TH } , qd );
 put_int( g , "GeneratorNode" , G , { 0 , int( nodes ) - 1 } );

 auto u = g.addGroup( "UnitBlock_0" );
 u.putAtt( "type" , "ThermalUnitBlock" );
 put( u , "MinPower" , 1.0 );
 put( u , "MaxPower" , 20.0 );
 put( u , "LinearTerm" , 1.0 );
 put( u , "MinReactivePower" , -5.0 );
 put( u , "MaxReactivePower" , 5.0 );
 put( u , "InitialPower" , 5.0 );
 put_int( u , "InitUpDownTime" , 5 );
 put_uint( u , "MinUpTime" , 1 );
 put_uint( u , "MinDownTime" , 1 );

 auto sl = g.addGroup( "UnitBlock_1" );
 sl.putAtt( "type" , "SlackUnitBlock" );
 put( sl , "MaxPower" , 1000.0 );
 put( sl , "ActivePowerCost" , 1000.0 );
 return( g );
 }

/*--------------------------------------------------------------------------*/
/* The derivative of the value with respect to the copies of a unit takes in
 * the dual of the bound of the reactive injection at its node, which a
 * DesignNetworkBlock keeps in its sub-network of the instant [see
 * DesignNetworkBlock::set_min_reactive_node_injection()]: with the same dual
 * on that bound, the thermal unit of write_ac_uc() gives the same
 * derivative on an ACNetworkBlock and on a DesignNetworkBlock over one. No
 * Solver has run, so all the other duals are 0. */

static void test_design_reactive_bounds_linearization( void )
{
 const auto derivative = []( bool design , double & lin ) {
  auto g = write_ac_uc( 2 , { { 0 , 1 } } , { 5 , 5 } , 0.5 );
  if( design ) {
   g.addDim( "NumberNetworks" , 1 );
   auto d = g.addGroup( "NetworkBlock_0" );
   d.putAtt( "type" , "DesignNetworkBlock" );
   auto DL = d.addDim( "NumberDesignLines" , 1 );
   d.addDim( "NumberSubNetwork" , 1 );
   put_int( d , "DesignLines" , DL , { 0 } );
   put( d , "InvestmentCost" , DL , { 0 } );
   d.addGroup( "NetworkBlock_0" ).putAtt( "type" , "ACNetworkBlock" );
   }
  std::unique_ptr< UCBlock > b(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  if( ! b )
   return( false );
  generate_all( b.get() );
  Block * net = b->get_network_block( 0 );
  if( design )
   net = net->get_nested_Block( 0 );
  auto rows = net->get_static_constraint_v< BoxConstraint >(
			   "Reactive_Node_Injection_Bound_Const_Network" );
  if( ( ! rows ) || rows->empty() )
   return( false );
  ( *rows )[ 0 ].set_dual( 3 );
  lin = replicate_linearization( b.get() );
  return( true );
  };

 double ac = 0;
 double dn = 0;
 if( ! derivative( false , ac ) ) {
  check( false , "UCBlock on an ACNetworkBlock: no bound of the reactive "
	 "injections" );
  return;
  }
 if( ! derivative( true , dn ) ) {
  check( false , "UCBlock on a DesignNetworkBlock over AC: no bound of the "
	 "reactive injections in its sub-network" );
  return;
  }
 check( ac != 0 , "UCBlock on an ACNetworkBlock: the dual of the bound of "
	"the reactive injection does not enter the derivative with respect to "
	"the copies" );
 check( close( ac , dn ) , "UCBlock on a DesignNetworkBlock over AC: the "
	"derivative with respect to the copies is " + str( dn ) + ", on the "
	"ACNetworkBlock it is " + str( ac ) );
 }

/*--------------------------------------------------------------------------*/
/* A line of an OTSNetworkBlock is sized only through the methods factory,
 * as "OTSNetworkBlock::resize": set_kappa() throws, since a
 * consumer that sizes the line through DCNetworkBlock and reads the
 * sensitivity off the rows of DCNetworkBlock alone would miss the limit of
 * the switching. The switchable line 1 (susceptance 2) has its switching
 * limited by min( 1 , kappa ): 0.5 for a kappa of 0.5, 1 for one of 2, and
 * 0.25 for a kappa of 0.25 written by the name of DCNetworkBlock, whose
 * resize() this class overrides. */

static void test_OTS_resize_by_name( void )
{
 auto g = new_group( "OTS" , true );
 g.putAtt( "type" , "OTSNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 put_int( g , "StartLine" , L , { 0 , 1 } );
 put_int( g , "EndLine" , L , { 1 , 2 } );
 put( g , "MinPowerFlow" , L , { -5 , -6 } );
 put( g , "MaxPowerFlow" , L , { 5 , 6 } );
 put( g , "LineSusceptance" , L , { 0 , 2 } );
 put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
 put( g , "SwitchingCost" , L , { 3 , 4 } );
 std::unique_ptr< DCNetworkBlock > nb(
		   dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) ) );
 if( ! nb ) {
  check( false , "OTS, resize: the OTSNetworkBlock is not read" );
  return;
  }
 generate_all( nb.get() );

 std::vector< double > k = { 0.5 };
 bool thrown = false;
 try {
  nb->set_kappa( Block::MF_dbl_sp( k ) , Range( 1 , 2 ) );
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "OTS, resize: set_kappa() sizes a line instead of "
	"refusing" );

 const auto resize = Block::get_method_fs< Block::MF_dbl_sp , Block::Range >(
						   "OTSNetworkBlock::resize" );
 const auto bound = nb->get_static_constraint_v< UBConstraint >(
						       "OTS_switching_bound" );
 if( ( ! resize ) || ( ! bound ) || bound->empty() ) {
  check( false , "OTS, resize: no OTSNetworkBlock::resize, or no limit of "
	 "the switching" );
  return;
  }
 for( double kappa : { 0.5 , 2.0 } ) {
  k[ 0 ] = kappa;
  std::invoke( *resize , nb.get() , Block::MF_dbl_sp( k ) , Range( 1 , 2 ) ,
	       eNoBlck , eNoBlck );
  check( close( nb->get_kappa( 1 ) , kappa ) &&
	 close( ( *bound )[ 0 ].get_rhs() , std::min( 1.0 , kappa ) ) ,
	 "OTS, resize: the kappa " + str( nb->get_kappa( 1 ) ) + " and the "
	 "limit of the switching " + str( ( *bound )[ 0 ].get_rhs() ) +
	 " after OTSNetworkBlock::resize to " + str( kappa ) );
  }

 const auto dc_resize = Block::get_method_fs< Block::MF_dbl_sp ,
					      Block::Range >(
						    "DCNetworkBlock::resize" );
 k[ 0 ] = 0.25;
 if( dc_resize )
  std::invoke( *dc_resize , nb.get() , Block::MF_dbl_sp( k ) , Range( 1 , 2 ) ,
	       eNoBlck , eNoBlck );
 check( dc_resize && close( nb->get_kappa( 1 ) , 0.25 ) &&
	close( ( *bound )[ 0 ].get_rhs() , 0.25 ) ,
	"OTS, resize: the kappa " + str( nb->get_kappa( 1 ) ) + " and the "
	"limit of the switching " + str( ( *bound )[ 0 ].get_rhs() ) +
	" after DCNetworkBlock::resize to 0.25" );
 }

/*--------------------------------------------------------------------------*/
/* The derivative with respect to the kappa of a line, by the name of the
 * class of its network and by that of the UCBlock, with a dual set by hand
 * on the flow limit row of the line, no Solver having run: minus the dual
 * times the side of the row that the dual is of, per unit of kappa, so that
 * resizing the line to kappa 2 leaves it the same, and 0 with no dual. In a
 * minimization the dual of the upper side is the positive one, the sign
 * that a finite difference of the value gives. On the
 * DCNetworkBlock of write_UC_two_nodes() and on the ACNetworkBlock of
 * write_ac_uc(), which registers the getter of DCNetworkBlock under a name
 * of its own, and whose set_kappa() refuses. */

static void test_line_resize_linearization_by_name( void )
{
 using QrySbst = Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & ,
				   bool >;
 using QryRngd = Block::QueryType< Block::MF_dbl_msp , Block::Range >;
 using SetSbst = Block::FunctionType< Block::MF_dbl_sp , Block::Subset && ,
				      bool >;

 const auto root = Block::get_method< QrySbst >(
				    "UCBlock::get_resize_line_linearization" );

 for( const bool ac : { false , true } ) {
  auto g = ac ? write_ac_uc( 2 , { { 0 , 1 } } , { 5 , 5 } , 0.5 )
	      : write_UC_two_nodes( 1 , { 10 , 60 } );
  std::unique_ptr< UCBlock > b(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  const std::string tag = ac ? "ACNetworkBlock" : "DCNetworkBlock";
  if( ! b ) {
   check( false , tag + ", the derivative of a line: the UCBlock is not "
	  "read" );
   continue;
   }
  generate_all( b.get() );
  auto net = b->get_network_block( 0 );
  const auto & cls = net->classname();
  const auto qs = Block::get_method< QrySbst >(
				     cls + "::get_resize_linearization" );
  const auto qr = Block::get_method< QryRngd >(
				     cls + "::get_resize_linearization" );
  const auto resize = Block::get_method< SetSbst >( cls + "::resize" );
  auto rows = net->get_static_constraint_v< BoxConstraint >(
							 "Power_flow_limit" );
  if( ( cls != tag ) || ( ! ( root && qs && qr && resize && rows ) ) ||
      ( rows->size() != 1 ) ) {
   check( false , tag + ", the derivative of a line: a " + cls + ", or a "
	  "name or the flow limit row missing" );
   continue;
   }
  check( net->get_objective_sense() == Objective::eMin , tag + ", the "
	 "derivative of a line: the network does not minimize" );

  if( ac ) {  // the line is sized by resize() alone
   const std::vector< double > k = { 2 };
   bool thrown = false;
   try {
    static_cast< DCNetworkBlock * >( net )->set_kappa( Block::MF_dbl_sp( k ) ,
						       Range( 0 , 1 ) );
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( thrown , tag + ": set_kappa() sizes a line instead of refusing" );
   }

  auto & row = ( *rows )[ 0 ];
  for( const double kappa : { 1.0 , 2.0 } ) {
   const std::vector< double > k = { kappa };
   std::invoke( *resize , net , Block::MF_dbl_sp( k ) , Block::Subset{ 0 } ,
		true , eNoBlck , eNoBlck );
   for( const double dual : { 3.0 , -2.0 , 0.0 } ) {
    row.set_dual( dual );
    const double expected = - dual * ( ( dual > 0 ) ? row.get_rhs()
				                     : row.get_lhs() ) / kappa;
    double by_subset = 7 , by_range = 7 , by_root = 7;
    std::invoke( *qs , net , Block::MF_dbl_msp( & by_subset , 1 ) ,
		 Block::Subset{ 0 } , true );
    std::invoke( *qr , net , Block::MF_dbl_msp( & by_range , 1 ) ,
		 Block::Range( 0 , 1 ) );
    std::invoke( *root , b.get() , Block::MF_dbl_msp( & by_root , 1 ) ,
		 Block::Subset{ 0 } , true );
    const std::string at = tag + ", kappa " + str( kappa ) + ", dual " +
                           str( dual ) + ": expected " + str( expected );
    check( ( dual == 0 ) || ( expected != 0 ) , at + ", the row has no "
	   "side" );
    check( by_subset == expected , at + ", by the name of the network " +
	   str( by_subset ) );
    check( by_range == expected , at + ", by the name of the network over "
	   "a Range " + str( by_range ) );
    check( by_root == expected , at + ", by the name of the UCBlock " +
	   str( by_root ) );
    }
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* UCBlock::resize_unit computes the bounds of the node injections again
 * only if a unit has changed its power range: a sentinel written by hand
 * into the upper bound of the injection at node 0 of write_UC_two_nodes(),
 * where the IntermittentUnitBlock 0 of power 100 is the only generator,
 * stays there when the unit is resized by name to the kappa it has, and
 * gives way to 200 when it is resized to 2. */

static void test_resize_unit_unchanged_bounds( void )
{
 auto g = write_UC_two_nodes( 1 , { 10 , 60 } );
 std::unique_ptr< UCBlock > b(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 const auto resize = Block::get_method_fs< Block::MF_dbl_sp ,
					   Block::Subset && , bool >(
						      "UCBlock::resize_unit" );
 if( ( ! b ) || ( ! resize ) ) {
  check( false , "resize_unit, the bounds of the injections: the UCBlock "
	 "is not read, or UCBlock::resize_unit is not registered" );
  return;
  }
 generate_all( b.get() );
 auto net = b->get_network_block( 0 );
 const auto bound = [ & ]() {
  const auto mx = net->get_max_node_injection( 0 );
  return( mx ? mx[ 0 ] : -1 );
  };
 check( bound() == 100 , "resize_unit, the bounds of the injections: the "
	"upper bound at node 0 is " + str( bound() ) + " instead of 100" );

 constexpr double sentinel = 12345;
 for( const double kappa : { 1.0 , 2.0 } ) {
  net->set_max_node_injection( sentinel , 0 , 0 );
  const std::vector< double > k = { kappa };
  std::invoke( *resize , b.get() , Block::MF_dbl_sp( k ) , Block::Subset{ 0 } ,
	       true , eNoBlck , eNoBlck );
  const double expected = ( kappa == 1 ) ? sentinel : 200;
  check( bound() == expected , "resize_unit to kappa " + str( kappa ) +
	 ": the upper bound of the injection at node 0 is " +
	 str( bound() ) + ", not " + str( expected ) );
  }
 }

/*--------------------------------------------------------------------------*/
/* The derivative of the value with respect to the size of a unit follows
 * the bounds of the node injections that set_node_injection_bounds()
 * writes: with a dual set by hand on the bound of the node where the unit
 * is the only generator, no Solver having run, the derivative by name
 * moves from that with no dual by minus the dual times the side of the row
 * that the dual is of, divided by the factor being sized. In a minimization
 * the dual of the upper side is the positive one. The active bounds on an
 * ECNetworkBlock, for the kappa of an IntermittentUnitBlock of power 100
 * ("UCBlock::get_resize_unit_linearization"); the reactive ones on the
 * ACNetworkBlock of write_ac_uc(), for the copies of its ThermalUnitBlock
 * of reactive power in [ -5 , 5 ] ("UCBlock::get_replicate_linearization").
 * A change of either formula alone breaks the match. */

static void test_injection_bounds_derivative( void )
{
 using QrySbst = Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & ,
				   bool >;
 using SetSbst = Block::FunctionType< Block::MF_dbl_sp , Block::Subset && ,
				      bool >;

 const auto match = [ & ]( UCBlock * uc , BoxConstraint & row ,
			   const std::string & set , const std::string & get ,
			   const std::string & tag ) {
  const auto setter = Block::get_method< SetSbst >( set );
  const auto getter = Block::get_method< QrySbst >( get );
  if( ! ( setter && getter ) ) {
   check( false , tag + ": " + set + " or " + get + " is not registered" );
   return;
   }
  check( uc->get_objective_sense() == Objective::eMin , tag + ": the "
	 "UCBlock does not minimize" );
  const auto derivative = [ & ]( double dual ) {
   row.set_dual( dual );
   double d = 7;
   std::invoke( *getter , uc , Block::MF_dbl_msp( & d , 1 ) ,
		Block::Subset{ 0 } , true );
   return( d );
   };
  for( const double factor : { 1.0 , 2.0 } ) {
   const std::vector< double > f = { factor };
   std::invoke( *setter , uc , Block::MF_dbl_sp( f ) , Block::Subset{ 0 } ,
		true , eNoBlck , eNoBlck );
   const double base = derivative( 0 );
   for( const double dual : { 3.0 , -2.0 } ) {
    const double side = ( dual > 0 ) ? row.get_rhs() : row.get_lhs();
    const double expected = - dual * side / factor;
    const double moved = derivative( dual ) - base;
    check( close( moved , expected ) , tag + ", factor " + str( factor ) +
	   ", dual " + str( dual ) + ": the derivative moves by " +
	   str( moved ) + ", the bound gives " + str( expected ) );
    }
   row.set_dual( 0 );
   }
  };

 // the active bounds, on an energy community of two nodes
 {
  auto g = new_group( "UCEC" , true );
  g.putAtt( "type" , "UCBlock" );
  auto TH = g.addDim( "TimeHorizon" , 1 );
  g.addDim( "NumberUnits" , 1 );
  auto N = g.addDim( "NumberNodes" , 2 );
  auto G = g.addDim( "NumberElectricalGenerators" , 1 );
  g.addDim( "NumberNetworks" , 1 );
  g.addDim( "NumberIntervals" , 1 );
  for( const auto & [ name , value ] :
	 { std::pair< const char * , const char * >( "NetworkBlockClassname" ,
						     "ECNetworkBlock" ) ,
	   std::pair< const char * , const char * >( "NetworkDataClassname" ,
						     "ECNetworkData" ) } )
   g.addVar( name , netCDF::NcString() ).putVar( & value );
  put( g , "ActivePowerDemand" , { N , TH } , { 0 , 50 } );
  put( g , "SellPrice" , 50.0 );
  put( g , "BuyPrice" , 200.0 );
  put( g , "RewardPrice" , 100.0 );
  put( g , "PeakTariff" , 0.0 );
  put_int( g , "GeneratorNode" , G , { 0 } );
  auto u = g.addGroup( "UnitBlock_0" );
  u.putAtt( "type" , "IntermittentUnitBlock" );
  put( u , "MaxPower" , 100.0 );
  put( u , "ActivePowerCost" , 0.0 );
  std::unique_ptr< UCBlock > uc(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  if( ! uc )
   check( false , "the derivative of the active injection bounds: the "
	  "UCBlock is not read" );
  else {
   generate_all( uc.get() );
   auto rows = uc->get_network_block( 0 )->get_static_constraint<
		BoxConstraint , 2 >( "Node_Injection_Bound_Const_Network" );
   if( ! rows )
    check( false , "the derivative of the active injection bounds: the "
	   "ECNetworkBlock has no rows of the bounds" );
   else
    match( uc.get() , ( *rows )[ 0 ][ 0 ] , "UCBlock::resize_unit" ,
	   "UCBlock::get_resize_unit_linearization" ,
	   "the derivative of the active injection bounds" );
   }
  }

 // the reactive bounds, on an ACNetworkBlock
 {
  auto g = write_ac_uc( 2 , { { 0 , 1 } } , { 5 , 5 } , 0.5 );
  std::unique_ptr< UCBlock > uc(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  if( ! uc )
   check( false , "the derivative of the reactive injection bounds: the "
	  "UCBlock is not read" );
  else {
   generate_all( uc.get() );
   auto rows = uc->get_network_block( 0 )->get_static_constraint_v<
		BoxConstraint >(
			 "Reactive_Node_Injection_Bound_Const_Network" );
   if( ( ! rows ) || rows->empty() )
    check( false , "the derivative of the reactive injection bounds: the "
	   "ACNetworkBlock has no rows of the bounds" );
   else
    match( uc.get() , ( *rows )[ 0 ] , "UCBlock::replicate" ,
	   "UCBlock::get_replicate_linearization" ,
	   "the derivative of the reactive injection bounds" );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* UCBlock::resize_line by name hands the size of a line to every
 * NetworkBlock of the horizon, each with a Subset of its own: on the three
 * DCNetworkBlock of write_UC_two_nodes() over three instants, the kappa of
 * line 0 is 2 in all three after the Subset form, 0.5 after the Range form,
 * and an empty Subset leaves it at 0.5. A FakeSolver listens, since a
 * NetworkBlock consumes its Subset only when it issues the Modification
 * [see DCNetworkBlock::set_kappa()], so that a Subset shared among them
 * would leave the later ones empty only then. */

static void test_resize_line_by_name( void )
{
 auto g = write_UC_two_nodes( 3 , { 10 , 10 , 10 , 60 , 60 , 60 } );
 std::unique_ptr< UCBlock > b(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 const auto by_subset = Block::get_method_fs< Block::MF_dbl_sp ,
					      Block::Subset && , bool >(
						      "UCBlock::resize_line" );
 const auto by_range = Block::get_method_fs< Block::MF_dbl_sp ,
					     Block::Range >(
						      "UCBlock::resize_line" );
 if( ( ! ( b && by_subset && by_range ) ) ||
     ( b->get_number_networks() != 3 ) ) {
  check( false , "resize_line by name: the UCBlock is not read, it has not "
	 "three NetworkBlock, or a form of the name is not registered" );
  return;
  }
 generate_all( b.get() );
 auto fs = new WeightFakeSolver();
 b->register_Solver( fs );

 const auto all_at = [ & ]( double kappa , const std::string & after ) {
  for( Index n = 0 ; n < 3 ; ++n ) {
   const auto nb = dynamic_cast< DCNetworkBlock * >(
						 b->get_network_block( n ) );
   check( nb && ( nb->get_kappa( 0 ) == kappa ) , "resize_line by name, " +
	  after + ": the kappa of line 0 in NetworkBlock " +
	  std::to_string( n ) + " is " + str( nb ? nb->get_kappa( 0 ) : -1 ) +
	  ", not " + str( kappa ) );
   }
  };

 std::vector< double > v = { 2 };
 std::invoke( *by_subset , b.get() , Block::MF_dbl_sp( v ) ,
	      Block::Subset{ 0 } , true , eNoBlck , eNoBlck );
 all_at( 2 , "the Subset form" );
 v[ 0 ] = 0.5;
 std::invoke( *by_range , b.get() , Block::MF_dbl_sp( v ) , Block::Range( 0 ,
	      1 ) , eNoBlck , eNoBlck );
 all_at( 0.5 , "the Range form" );
 v[ 0 ] = 3;
 std::invoke( *by_subset , b.get() , Block::MF_dbl_sp( v ) , Block::Subset() ,
	      true , eNoBlck , eNoBlck );
 all_at( 0.5 , "an empty Subset" );
 b->unregister_Solver( fs , true );
 }

/*--------------------------------------------------------------------------*/
/* The derivative of an OTSNetworkBlock with respect to the kappa of a line
 * reads the dual of the row of the switching that OTSNetworkBlock::resize
 * writes, the limit of the switching in the standard and elastic
 * formulations and the row of the exclusivity in the directional and
 * elastic directional ones: on the switchable line 1 of
 * test_OTS_resize_by_name(), resized by name, the row has the right-hand
 * side min( 1 , kappa ), and a dual set by hand on it moves the derivative
 * by name by minus the dual for a kappa of 0, whose row pins the switching
 * to 0, and of 0.5, and not at all for a kappa of 2, whose row stays at 1,
 * and for a kappa of exactly 1, where the derivative is the one from the
 * right. No Solver has run, so all the other duals are 0. */

static void test_OTS_resize_linearization_by_name( void )
{
 using QryRngd = Block::QueryType< Block::MF_dbl_msp , Block::Range >;

 const char * names[] = { "standard" , "directional" , "elastic" ,
			  "elastic directional" };
 for( const int formulation : { 0 , 1 , 2 , 3 } ) {
  const bool directional = ( formulation & 1 );
  const std::string tag = std::string( "OTS, the derivative, " ) +
                          names[ formulation ];
  auto g = new_group( "OTS" , true );
  g.putAtt( "type" , "OTSNetworkBlock" );
  auto N = g.addDim( "NumberNodes" , 3 );
  auto L = g.addDim( "NumberLines" , 2 );
  put_int( g , "StartLine" , L , { 0 , 1 } );
  put_int( g , "EndLine" , L , { 1 , 2 } );
  put( g , "MinPowerFlow" , L , { -5 , -6 } );
  put( g , "MaxPowerFlow" , L , { 5 , 6 } );
  put( g , "LineSusceptance" , L , { 0 , 2 } );
  put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
  put( g , "SwitchingCost" , L , { 3 , 4 } );
  std::unique_ptr< DCNetworkBlock > nb(
		   dynamic_cast< DCNetworkBlock * >( Block::new_Block( g ) ) );
  if( ! nb ) {
   check( false , tag + ": the OTSNetworkBlock is not read" );
   continue;
   }
  SimpleConfiguration< int > f( formulation );
  nb->generate_abstract_variables( & f );
  nb->generate_abstract_constraints();
  nb->generate_objective();

  const auto resize = Block::get_method_fs< Block::MF_dbl_sp ,
					    Block::Range >(
						   "OTSNetworkBlock::resize" );
  const auto getter = Block::get_method< QryRngd >(
				 "OTSNetworkBlock::get_resize_linearization" );
  RowConstraint * row = nullptr;
  if( directional ) {
   const auto rows = nb->get_static_constraint_v< FRowConstraint >(
							   "OTS_exclusivity" );
   if( rows && ( rows->size() == 1 ) )
    row = & ( *rows )[ 0 ];
   }
  else {
   const auto rows = nb->get_static_constraint_v< UBConstraint >(
						       "OTS_switching_bound" );
   if( rows && ( rows->size() == 1 ) )
    row = & ( *rows )[ 0 ];
   }
  if( ! ( resize && getter && row ) ) {
   check( false , tag + ": a name, or the row of the switching of the "
	  "line, missing" );
   continue;
   }

  const auto derivative = [ & ]( double dual ) {
   row->set_dual( dual );
   double d = 7;
   std::invoke( *getter , nb.get() , Block::MF_dbl_msp( & d , 1 ) ,
		Range( 1 , 2 ) );
   return( d );
   };
  for( const double kappa : { 0.0 , 0.5 , 1.0 , 2.0 } ) {
   const std::vector< double > k = { kappa };
   std::invoke( *resize , nb.get() , Block::MF_dbl_sp( k ) , Range( 1 , 2 ) ,
		eNoBlck , eNoBlck );
   check( row->get_rhs() == std::min( 1.0 , kappa ) , tag + ", kappa " +
	  str( kappa ) + ": the row of the switching has the right-hand "
	  "side " + str( row->get_rhs() ) );
   const double base = derivative( 0 );
   const double moved = derivative( 3 ) - base;
   const double expected = ( kappa < 1 ) ? -3 : 0;
   check( moved == expected , tag + ", kappa " + str( kappa ) + ": a dual "
	  "of 3 on the row of the switching moves the derivative by " +
	  str( moved ) + ", not " + str( expected ) );
   row->set_dual( 0 );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* ThermalUnitBlock::replicate by name sets the weights of the unit to the
 * number of copies and leaves its Objective as it is, the one of one copy,
 * in every formulation, with the perspective cuts and without: on a unit
 * with all the costs of the Objective and both reserves, after replicating
 * to 3 and then to 0.5 the weights are the copies and the Objective has the
 * same Variable in the same order, each coefficient exactly the one at 1. */

static void test_thermal_replicate_objective( void )
{
 const auto replicate = Block::get_method_fs< double >(
					       "ThermalUnitBlock::replicate" );
 if( ! replicate ) {
  check( false , "ThermalUnitBlock::replicate: not registered with one "
	 "scalar" );
  return;
  }

 TUData d;
 d.T = 4;
 d.minP = 2;
 d.maxP = 10;
 d.ru = d.rd = 4;
 d.su = d.sd = 6;
 d.initUD = 3;
 d.initP = 5;
 d.minUp = 2;
 d.lin = { 4 , 3 , -6 , 2 };
 d.quad = { 0.1 , 0.2 , 0.3 , 0.4 };
 d.cnst = { 1 , 2 , 3 , 4 };
 d.suc = { 5 , 6 , 7 , 8 };
 d.sdc = { 9 , 10 , 11 , 12 };
 d.prc = { 1 , 1 , 2 , 2 };
 d.src = { 3 , 3 , 4 , 4 };

 for( int wf = 0 ; wf < 15 ; ++wf ) {
  if( wf == 7 )
   continue;
  const int form = ( wf < 7 ) ? wf : ( wf - 8 ) | 8;
  const auto tag = "ThermalUnitBlock::replicate, wf " +
		   std::to_string( form );
  std::unique_ptr< ThermalUnitBlock > tub( new_TU( d ) );
  tub->set_reserve_vars( 3 );
  generate_all_wf( tub.get() , form );
  const auto f = static_cast< const DQuadFunction * >(
	  static_cast< FRealObjective * >( tub->get_objective() )->
							    get_function() );

  // the terms of one copy: Variable, linear and quadratic coefficient
  std::vector< std::tuple< const Variable * , double , double > > one;
  for( Index i = 0 ; i < f->get_num_active_var() ; ++i )
   one.emplace_back( f->get_active_var( i ) ,
		     f->get_linear_coefficient( i ) ,
		     f->get_quadratic_coefficient( i ) );

  for( const double k : { 3.0 , 0.5 } ) {
   std::invoke( *replicate , tub.get() , k , eModBlck , eModBlck );
   Index i = 0;
   if( f->get_num_active_var() == one.size() )
    while( ( i < one.size() ) &&
	   ( f->get_active_var( i ) == std::get< 0 >( one[ i ] ) ) &&
	   ( f->get_linear_coefficient( i ) == std::get< 1 >( one[ i ] ) ) &&
	   ( f->get_quadratic_coefficient( i ) == std::get< 2 >( one[ i ] ) ) )
     ++i;
   check( i == one.size() , tag + ", " + str( k ) + " copies: the term " +
	  std::to_string( i ) + " of the " + std::to_string( one.size() ) +
	  " of the Objective is not the one of a copy" );
   check( ( tub->get_objective_weight() == k ) &&
	  ( tub->get_constraints_weight() == k ) ,
	  tag + ", " + str( k ) + " copies: the weights are not the copies" );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The derivative by copies counts, of the rows of the reserves and of the
 * pollutant budget, the terms of the unit alone, in the zone of its node:
 * three nodes on a path with a ThermalUnitBlock each, the nodes 0 and 2 in
 * the primary zone 0 and the node 1 in the primary zone 1, the nodes 0 and
 * 1 in the secondary zone 0 and the node 2 in the secondary zone 1, one
 * pollutant that the unit at node u emits at the rate u + 1, and two
 * BatteryUnitBlock, at the nodes 1 and 0, whose storages weigh 4 and 5 in
 * the pollutant row. With the reserves, the power and the storage levels
 * set by hand, and no Solver having run, so that all the duals are 0, a
 * dual set by hand on one row moves the derivative by name of each unit
 * from that with no dual by the dual times the terms of the unit in the
 * row: on the primary row of zone 0 at instant 1 those of the units 0 and 2
 * by their primary reserve at 1, on the secondary row of zone 1 at instant
 * 0 that of the unit 2 by its secondary reserve at 0, on the pollutant row
 * that of each thermal unit by its rate times its power summed over the
 * horizon and that of each battery by the weight of its storage times its
 * level summed over the horizon; the others do not move. */

static void test_replicate_linearization_zones( void )
{
 auto g = new_group( "UCZ" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 5 );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 auto G = g.addDim( "NumberElectricalGenerators" , 5 );
 put_int( g , "StartLine" , L , { 0 , 1 } );
 put_int( g , "EndLine" , L , { 1 , 2 } );
 put( g , "MinPowerFlow" , L , { -30 , -30 } );
 put( g , "MaxPowerFlow" , L , { 30 , 30 } );
 put( g , "ActivePowerDemand" , { N , TH } , { 3 , 3 , 3 , 3 , 3 , 3 } );
 put_int( g , "GeneratorNode" , G , { 0 , 1 , 2 , 1 , 0 } );
 auto Zp = g.addDim( "NumberPrimaryZones" , 2 );
 put_int( g , "PrimaryZones" , N , { 0 , 1 , 0 } );
 put( g , "PrimaryDemand" , { Zp , TH } , { 1 , 1 , 1 , 1 } );
 auto Zs = g.addDim( "NumberSecondaryZones" , 2 );
 put_int( g , "SecondaryZones" , N , { 0 , 0 , 1 } );
 put( g , "SecondaryDemand" , { Zs , TH } , { 1 , 1 , 1 , 1 } );
 auto P = g.addDim( "NumberPollutants" , 1 );
 auto TZ = g.addDim( "TotalNumberPollutantZones" , 1 );
 put( g , "PollutantBudget" , TZ , { 1000 } );
 put( g , "PollutantRho" , { TH , P , G } ,
      { 1 , 2 , 3 , 0 , 0 , 1 , 2 , 3 , 0 , 0 } );
 auto S = g.addDim( "NumberStorages" , 2 );
 put( g , "PollutantStorageRho" , { TH , P , S } , { 4 , 5 , 4 , 5 } );
 for( Index u = 0 ; u < 3 ; ++u ) {
  TUData d;
  d.T = 2;
  d.lin = { 1 , 2 };
  d.prho = { 1 , 1 };
  d.srho = { 1 , 1 };
  auto ug = g.addGroup( "UnitBlock_" + std::to_string( u ) );
  write_TU( ug , d );
  }
 for( Index u = 3 ; u < 5 ; ++u ) {
  auto ug = g.addGroup( "UnitBlock_" + std::to_string( u ) );
  ug.putAtt( "type" , "BatteryUnitBlock" );
  put( ug , "MinStorage" , TH , { 0 , 0 } );
  put( ug , "MaxStorage" , TH , { 50 , 50 } );
  put( ug , "MaxPower" , TH , { 10 , 10 } );
  put( ug , "MinPower" , TH , { -10 , -10 } );
  }

 std::unique_ptr< UCBlock > uc(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 const auto query = Block::get_query_fs< Block::MF_dbl_msp , Block::Range >(
				      "UCBlock::get_replicate_linearization" );
 if( ! ( uc && query ) ) {
  check( false , "the derivative by copies in the zones: the UCBlock is not "
	 "read, or UCBlock::get_replicate_linearization is not registered" );
  return;
  }
 generate_all( uc.get() );

 // the primary reserve 10 u + t + 1, the secondary 100 + 10 u + t, the
 // power u + t + 2 of the thermal unit u at the instant t, the storage
 // level 10 ( u - 2 ) + t of the battery u
 for( Index u = 3 ; u < 5 ; ++u ) {
  const auto v = uc->get_unit_block( u )->get_storage_level( 0 );
  if( ! v ) {
   check( false , "the derivative by copies in the zones: battery " +
	  std::to_string( u ) + " has no storage level" );
   return;
   }
  for( Index t = 0 ; t < 2 ; ++t )
   v[ t ].set_value( 10 * ( u - 2 ) + t );
  }
 for( Index u = 0 ; u < 3 ; ++u ) {
  const auto unit = uc->get_unit_block( u );
  const auto r = unit->get_primary_spinning_reserve( 0 );
  const auto s = unit->get_secondary_spinning_reserve( 0 );
  const auto p = unit->get_active_power( 0 );
  if( ! ( r && s && p ) ) {
   check( false , "the derivative by copies in the zones: unit " +
	  std::to_string( u ) + " has no reserves or no power" );
   return;
   }
  for( Index t = 0 ; t < 2 ; ++t ) {
   r[ t ].set_value( 10 * u + t + 1 );
   s[ t ].set_value( 100 + 10 * u + t );
   p[ t ].set_value( u + t + 2 );
   }
  }

 const auto derivatives = [ & ]() {
  std::vector< double > lin( 5 , 7 );
  std::invoke( *query , uc.get() , Block::MF_dbl_msp( lin ) ,
	       Block::Range( 0 , 5 ) );
  return( lin );
  };
 const auto base = derivatives();

 const auto moves = [ & ]( FRowConstraint & row , double dual ,
			   const std::vector< double > & expected ,
			   const std::string & what ) {
  row.set_dual( dual );
  const auto lin = derivatives();
  row.set_dual( 0 );
  for( Index u = 0 ; u < 5 ; ++u )
   check( lin[ u ] - base[ u ] == expected[ u ] , "the derivative by "
	  "copies in the zones, a dual of " + str( dual ) + " on " + what +
	  ": that of unit " + std::to_string( u ) + " moves by " +
	  str( lin[ u ] - base[ u ] ) + ", not " + str( expected[ u ] ) );
  };

 moves( uc->get_primary_demand_constraints()[ 1 ][ 0 ] , 3 ,
	{ 3 * 2 , 0 , 3 * 22 , 0 , 0 } ,
	"the primary row of zone 0 at instant 1" );
 moves( uc->get_secondary_demand_constraints()[ 0 ][ 1 ] , 5 ,
	{ 0 , 0 , 5 * 120 , 0 , 0 } ,
	"the secondary row of zone 1 at instant 0" );
 moves( uc->get_pollutant_constraints()[ 0 ][ 0 ] , 2 ,
	{ 2 * 1 * 5 , 2 * 2 * 7 , 2 * 3 * 9 , 2 * 4 * 21 , 2 * 5 * 41 } ,
	"the pollutant row" );
 }

/*--------------------------------------------------------------------------*/
/* A getter of a derivative reads the duals of the rows of the abstract
 * representation, and with no rows it has nothing to answer with: it
 * throws, as a getter not finding the state it requires does [see the
 * methods factory in Block.h]. By name, with nothing generated, all throw
 * std::logic_error: the derivatives with respect to the kappa of a line of
 * a DCNetworkBlock, an ACNetworkBlock and an OTSNetworkBlock and that of
 * UCBlock::get_resize_line_linearization; those with respect to the kappa
 * of an IntermittentUnitBlock and of a BatteryUnitBlock, with one size and
 * with two, and those of UCBlock::get_resize_unit_linearization; the
 * derivative by copies of UCBlock::get_replicate_linearization. */

static void test_getters_refuse_without_rows( void )
{
 using Qry = Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & ,
			       bool >;
 using Qry2 = Block::QueryType< Block::MF_dbl_msp , Block::MF_dbl_msp ,
				Block::c_Subset & , bool >;

 const auto refuses = [ & ]( const std::string & what , auto && call ) {
  bool thrown = false;
  try {
   call();
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown , what + ": answers with no rows instead of throwing" );
  };

 std::vector< double > v( 1 , 7 ) , w( 1 , 7 );
 double d = 7 , e = 7;

 // the forms on a slice, for the index i
 const auto slice = [ & ]( Block * b , const std::string & name , Index i ,
			   const std::string & tag = "" ) {
  const auto q = Block::get_method< Qry >( name );
  if( ! ( b && q ) ) {
   check( false , name + ": no Block, or not registered" );
   return;
   }
  refuses( name + tag , [ & ]() {
   std::invoke( *q , b , Block::MF_dbl_msp( v ) , Block::Subset{ i } ,
		true ); } );
  };

 std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
		 Block::new_Block( write_UC_two_nodes( 1 , { 10 , 60 } ) ) ) );
 if( uc ) {
  slice( uc->get_network_block( 0 ) ,
	 "DCNetworkBlock::get_resize_linearization" , 0 );
  slice( uc.get() , "UCBlock::get_resize_line_linearization" , 0 );
  slice( uc.get() , "UCBlock::get_resize_unit_linearization" , 0 );
  slice( uc.get() , "UCBlock::get_replicate_linearization" , 0 );
  const auto q = Block::get_query_fs< double & >(
			   "IntermittentUnitBlock::get_resize_linearization" );
  if( q )
   refuses( "IntermittentUnitBlock::get_resize_linearization" , [ & ]() {
    std::invoke( *q , uc->get_unit_block( 0 ) , d ); } );
  else
   check( false , "IntermittentUnitBlock::get_resize_linearization: not "
	  "registered" );
  }
 else
  check( false , "the getters with no rows: the UCBlock is not read" );

 std::unique_ptr< UCBlock > ac( dynamic_cast< UCBlock * >(
	   Block::new_Block( write_ac_uc( 2 , { { 0 , 1 } } , { 5 , 5 } ,
					  0.5 ) ) ) );
 if( ac )
  slice( ac->get_network_block( 0 ) ,
	 "ACNetworkBlock::get_resize_linearization" , 0 );
 else
  check( false , "the getters with no rows: the AC UCBlock is not read" );

 auto g = new_group( "OTS" , true );
 g.putAtt( "type" , "OTSNetworkBlock" );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 2 );
 put_int( g , "StartLine" , L , { 0 , 1 } );
 put_int( g , "EndLine" , L , { 1 , 2 } );
 put( g , "MinPowerFlow" , L , { -5 , -6 } );
 put( g , "MaxPowerFlow" , L , { 5 , 6 } );
 put( g , "LineSusceptance" , L , { 0 , 2 } );
 put( g , "ActiveDemand" , N , { 1 , 2 , 3 } );
 put( g , "SwitchingCost" , L , { 3 , 4 } );
 std::unique_ptr< Block > ots( Block::new_Block( g ) );
 slice( ots.get() , "OTSNetworkBlock::get_resize_linearization" , 1 );

 // the battery is unit 2
 std::unique_ptr< UCBlock > ub( new_UC_battery_slack(
		       std::numeric_limits< double >::quiet_NaN() ,
		       std::numeric_limits< double >::quiet_NaN() , 10 ) );
 if( ub ) {
  const auto unit = ub->get_unit_block( 2 );
  const auto q = Block::get_query_fs< double & >(
				"BatteryUnitBlock::get_resize_linearization" );
  const auto q2 = Block::get_query_fs< double & , double & >(
				"BatteryUnitBlock::get_resize_linearization" );
  const auto root2 = Block::get_method< Qry2 >(
				    "UCBlock::get_resize_unit_linearization" );
  if( q && q2 && root2 ) {
   refuses( "BatteryUnitBlock::get_resize_linearization" , [ & ]() {
    std::invoke( *q , unit , d ); } );
   refuses( "BatteryUnitBlock::get_resize_linearization, two sizes" ,
	    [ & ]() { std::invoke( *q2 , unit , d , e ); } );
   refuses( "UCBlock::get_resize_unit_linearization, two sizes" , [ & ]() {
    std::invoke( *root2 , ub.get() , Block::MF_dbl_msp( v ) ,
		 Block::MF_dbl_msp( w ) , Block::Subset{ 2 } , true ); } );
   }
  else
   check( false , "the getters with no rows: a getter of the battery is not "
	  "registered" );
  slice( ub.get() , "UCBlock::get_resize_unit_linearization" , 2 ,
	 ", battery" );
  }
 else
  check( false , "the getters with no rows: the UCBlock with a battery is "
	 "not read" );
 }

/*--------------------------------------------------------------------------*/
/* The names of UCBlock refuse what they cannot do, with no Solver: on
 * write_UC_two_nodes(), whose units 0 to 2 are IntermittentUnitBlock and 3
 * a SlackUnitBlock, with one line, std::logic_error from
 * "UCBlock::resize_unit", "UCBlock::replicate" and
 * "UCBlock::get_resize_unit_linearization" on the slack, from the form of
 * "UCBlock::resize_unit" with a pair of sizes on an IntermittentUnitBlock,
 * which has one size, and from "UCBlock::resize_line" on a UCBlock of one
 * node; std::invalid_argument for the unit 4 or the line 1, which are not
 * there, and for a span shorter than the Subset, of the getters and of the
 * setters, "DCNetworkBlock::resize" included. Each message says what is
 * refused. */

static void test_sizing_names_refuse( void )
{
 using Set = Block::FunctionType< Block::MF_dbl_sp , Block::Subset && ,
				  bool >;
 using Set2 = Block::FunctionType< Block::MF_dbl_sp , Block::MF_dbl_sp ,
				   Block::Subset && , bool >;
 using Qry = Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & ,
			       bool >;

 // call throws std::invalid_argument if invalid, otherwise a
 // std::logic_error that is not one, with part in its message
 const auto refuses = [ & ]( const std::string & what , bool invalid ,
			     const std::string & part , auto && call ) {
  std::string got = "nothing thrown";
  const auto said = [ & ]( const std::exception & e , bool is_invalid ,
			   const char * type ) {
   got = ( ( is_invalid == invalid ) &&
	   ( std::string( e.what() ).find( part ) != std::string::npos ) )
	 ? "" : std::string( type ) + " '" + e.what() + "'";
   };
  try {
   call();
   }
  catch( std::invalid_argument & e ) {
   said( e , true , "std::invalid_argument" );
   }
  catch( std::logic_error & e ) {
   said( e , false , "std::logic_error" );
   }
  catch( std::exception & e ) {
   got = std::string( "another exception '" ) + e.what() + "'";
   }
  check( got.empty() , what + ": " + got + " instead of " +
	 ( invalid ? "std::invalid_argument" : "std::logic_error" ) +
	 " saying " + part );
  };

 std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
		 Block::new_Block( write_UC_two_nodes( 1 , { 10 , 60 } ) ) ) );
 std::unique_ptr< UCBlock > one( thermal_UC( 1 ) );
 const auto resize_unit = Block::get_method< Set >( "UCBlock::resize_unit" );
 const auto replicate = Block::get_method< Set >( "UCBlock::replicate" );
 const auto resize_line = Block::get_method< Set >( "UCBlock::resize_line" );
 const auto resize_dc = Block::get_method< Set >( "DCNetworkBlock::resize" );
 const auto resize_unit2 = Block::get_method< Set2 >(
						      "UCBlock::resize_unit" );
 const auto get_unit = Block::get_method< Qry >(
				    "UCBlock::get_resize_unit_linearization" );
 const auto get_line = Block::get_method< Qry >(
				    "UCBlock::get_resize_line_linearization" );
 const auto get_copies = Block::get_method< Qry >(
				      "UCBlock::get_replicate_linearization" );
 if( ! ( uc && one && resize_unit && replicate && resize_line && resize_dc &&
	 resize_unit2 && get_unit && get_line && get_copies ) ) {
  check( false , "the refusals by name: a UCBlock is not read, or a name is "
	 "not registered" );
  return;
  }

 const std::vector< double > k = { 2 , 2 };
 const auto write = [ & ]( auto f , Block * b , Block::Subset s ) {
  std::invoke( *f , b , Block::MF_dbl_sp( k ) , std::move( s ) , true ,
	       eNoBlck , eNoBlck ); };
 refuses( "UCBlock::resize_unit on the slack" , false ,
	  "'SlackUnitBlock::resize'" ,
	  [ & ]() { write( resize_unit , uc.get() , { 3 } ); } );
 refuses( "UCBlock::replicate on the slack" , false ,
	  "'SlackUnitBlock::replicate'" ,
	  [ & ]() { write( replicate , uc.get() , { 3 } ); } );
 refuses( "UCBlock::resize_unit on unit 4" , true ,
	  "there is no unit of index 4" ,
	  [ & ]() { write( resize_unit , uc.get() , { 4 } ); } );
 refuses( "UCBlock::replicate on unit 4" , true ,
	  "there is no unit of index 4" ,
	  [ & ]() { write( replicate , uc.get() , { 4 } ); } );
 refuses( "UCBlock::resize_line on line 1" , true ,
	  "there is no line of index 1" ,
	  [ & ]() { write( resize_line , uc.get() , { 1 } ); } );
 refuses( "UCBlock::resize_line on one node" , false , "has no lines" ,
	  [ & ]() { write( resize_line , one.get() , { 0 } ); } );

 // a span of one value for a Subset of two
 const auto write_short = [ & ]( auto f , Block * b , Block::Subset s ) {
  std::invoke( *f , b , Block::MF_dbl_sp( k.data() , 1 ) , std::move( s ) ,
	       true , eNoBlck , eNoBlck ); };
 refuses( "UCBlock::resize_unit with a short span" , true ,
	  "the span is shorter" ,
	  [ & ]() { write_short( resize_unit , uc.get() , { 0 , 1 } ); } );
 refuses( "UCBlock::replicate with a short span" , true ,
	  "the span is shorter" ,
	  [ & ]() { write_short( replicate , uc.get() , { 0 , 1 } ); } );
 refuses( "UCBlock::resize_line with a short span" , true ,
	  "the span is shorter" ,
	  [ & ]() { write_short( resize_line , uc.get() , { 0 , 0 } ); } );
 refuses( "DCNetworkBlock::resize with a short span" , true ,
	  "the span is shorter" , [ & ]() {
	   write_short( resize_dc , uc->get_network_block( 0 ) ,
			{ 0 , 0 } ); } );

 const std::vector< double > a = { 2 } , b = { 2 };
 const auto write2 = [ & ]( Block::Subset s ) {
  std::invoke( *resize_unit2 , uc.get() , Block::MF_dbl_sp( a ) ,
	       Block::MF_dbl_sp( b ) , std::move( s ) , true , eNoBlck ,
	       eNoBlck ); };
 refuses( "UCBlock::resize_unit with a pair of sizes on unit 0" , false ,
	  "with a pair of scalars" , [ & ]() { write2( { 0 } ); } );
 refuses( "UCBlock::resize_unit with a pair of sizes, a short span" , true ,
	  "span is shorter" , [ & ]() { write2( { 0 , 1 } ); } );

 std::vector< double > g( 1 , 7 );
 const auto read = [ & ]( auto q , Block::Subset s ) {
  std::invoke( *q , uc.get() , Block::MF_dbl_msp( g ) , s , true ); };
 refuses( "UCBlock::get_resize_unit_linearization, a short span" , true ,
	  "span is shorter" , [ & ]() { read( get_unit , { 0 , 1 } ); } );
 refuses( "UCBlock::get_resize_unit_linearization on unit 4" , true ,
	  "there is no unit of index 4" ,
	  [ & ]() { read( get_unit , { 4 } ); } );
 refuses( "UCBlock::get_resize_unit_linearization on the slack" , false ,
	  "'SlackUnitBlock::get_resize_linearization'" ,
	  [ & ]() { read( get_unit , { 3 } ); } );
 refuses( "UCBlock::get_resize_line_linearization, a short span" , true ,
	  "span is shorter" , [ & ]() { read( get_line , { 0 , 0 } ); } );
 refuses( "UCBlock::get_resize_line_linearization on line 1" , true ,
	  "there is no line of index 1" ,
	  [ & ]() { read( get_line , { 1 } ); } );
 refuses( "UCBlock::get_replicate_linearization, a short span" , true ,
	  "span is shorter" , [ & ]() { read( get_copies , { 0 , 1 } ); } );
 refuses( "UCBlock::get_replicate_linearization on unit 4" , true ,
	  "there is no unit of index 4" ,
	  [ & ]() { read( get_copies , { 4 } ); } );
 }

/*--------------------------------------------------------------------------*/
/* The derivative with respect to the size of a line, read by name after a
 * solve, against the value worked out by hand. On write_UC_two_nodes(),
 * with the demand 10 at node 0 and 60 at node 1 at every instant, the unit
 * of cost 10 at node 0 covers its node and sends 30 over the line, which is
 * then full, and the unit of cost 30 covers the rest of node 1, for
 * 10 * 40 + 30 * 30 = 1300 per instant: one more unit of capacity saves
 * 30 - 10 = 20, and the capacity being kappa times 30 the derivative is
 * -20 * 30 = -600 per instant. At kappa 1.5 the line carries 45 and is
 * still full, for 10 * 55 + 30 * 15 = 1000 per instant, and the same
 * derivative. The line resized by name ("UCBlock::resize_line"), on one
 * instant and on two, the :MILPSolver of the build finds these values, and
 * "UCBlock::get_resize_line_linearization" these derivatives. Skipped if
 * there is no :MILPSolver. */

static void test_line_derivative_solved( void )
{
 const auto sname = milp_solver();
 if( sname.empty() ) {
  std::cout << "the derivative of a line after a solve: no :MILPSolver, "
	    << "skipped" << std::endl;
  return;
  }
 const auto resize = Block::get_method_fs< Block::MF_dbl_sp ,
					   Block::Subset && , bool >(
						      "UCBlock::resize_line" );
 const auto query = Block::get_method< Block::QueryType< Block::MF_dbl_msp ,
		     Block::c_Subset & , bool > >(
				    "UCBlock::get_resize_line_linearization" );
 if( ! ( resize && query ) ) {
  check( false , "the derivative of a line after a solve: a name is not "
	 "registered" );
  return;
  }

 for( const Index T : { 1 , 2 } ) {
  std::vector< double > demand( 2 * T , 10 );
  std::fill( demand.begin() + T , demand.end() , 60 );
  std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
				 Block::new_Block( write_UC_two_nodes( T ,
								demand ) ) ) );
  if( ! uc ) {
   check( false , "the derivative of a line after a solve: the UCBlock is "
	  "not read" );
   continue;
   }
  generate_all( uc.get() );
  for( const auto & [ kappa , value ] :
	 std::vector< std::pair< double , double > >{ { 1 , 1300 } ,
						      { 1.5 , 1000 } } ) {
   const std::vector< double > k = { kappa };
   std::invoke( *resize , uc.get() , Block::MF_dbl_sp( k ) ,
		Block::Subset{ 0 } , true , eNoBlck , eNoBlck );
   auto slv = dynamic_cast< CDASolver * >( Solver::new_Solver( sname ) );
   uc->register_Solver( slv );
   double v = std::nan( "" ) , d = std::nan( "" );
   if( ( slv->compute() == Solver::kOK ) && slv->has_dual_solution() ) {
    v = slv->get_var_value();
    slv->get_dual_solution();
    std::invoke( *query , uc.get() , Block::MF_dbl_msp( & d , 1 ) ,
		 Block::Subset{ 0 } , true );
    }
   uc->unregister_Solver( slv , true );
   check( close( v , T * value ) && close( d , - 600.0 * T ) , "the "
	  "derivative of a line after a solve, " + std::to_string( T ) +
	  " instant(s), kappa " + str( kappa ) + ": value " + str( v ) +
	  " and derivative " + str( d ) + " instead of " + str( T * value ) +
	  " and " + str( - 600.0 * T ) );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The bounds of the node injections follow the size of a BatteryUnitBlock:
 * a battery of power in [ -10 , 10 ] alone at node 0 of two nodes gives
 * the injection there the bounds -10 and 10, and kappa times those when it
 * is resized to kappa, by the names of its class ("BatteryUnitBlock::resize"
 * with one size and with a pair, which reach the UCBlock through the
 * Modification of the unit) and by that of UCBlock ("UCBlock::resize_unit",
 * with one size and with a pair), down to [ 0 , 0 ] at kappa 0. */

static void test_battery_resize_injection_bounds( void )
{
 auto g = new_group( "UCBN" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 2 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto L = g.addDim( "NumberLines" , 1 );
 auto G = g.addDim( "NumberElectricalGenerators" , 2 );
 put_int( g , "StartLine" , L , { 0 } );
 put_int( g , "EndLine" , L , { 1 } );
 put( g , "MinPowerFlow" , L , { -30 } );
 put( g , "MaxPowerFlow" , L , { 30 } );
 put( g , "ActivePowerDemand" , { N , TH } , { 0 , 10 } );
 put_int( g , "GeneratorNode" , G , { 0 , 1 } );
 auto bg = g.addGroup( "UnitBlock_0" );
 bg.putAtt( "type" , "BatteryUnitBlock" );
 put( bg , "MinStorage" , TH , { 0 } );
 put( bg , "MaxStorage" , TH , { 50 } );
 put( bg , "MaxPower" , TH , { 10 } );
 put( bg , "MinPower" , TH , { -10 } );
 auto sg = g.addGroup( "UnitBlock_1" );
 sg.putAtt( "type" , "SlackUnitBlock" );
 put( sg , "MaxPower" , 1000.0 );
 put( sg , "ActivePowerCost" , 1000.0 );

 std::unique_ptr< UCBlock > uc(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 const auto unit1 = Block::get_method_fs< double >(
					       "BatteryUnitBlock::resize" );
 const auto unit2 = Block::get_method_fs< double , double >(
					       "BatteryUnitBlock::resize" );
 const auto root1 = Block::get_method_fs< Block::MF_dbl_sp ,
					  Block::Subset && , bool >(
						      "UCBlock::resize_unit" );
 const auto root2 = Block::get_method_fs< Block::MF_dbl_sp ,
					  Block::MF_dbl_sp , Block::Subset && ,
					  bool >( "UCBlock::resize_unit" );
 if( ! ( uc && unit1 && unit2 && root1 && root2 ) ) {
  check( false , "the injection bounds of a battery: the UCBlock is not "
	 "read, or a name is not registered" );
  return;
  }
 generate_all( uc.get() );
 auto net = uc->get_network_block( 0 );
 const auto bounds = [ & ]( double kappa , const std::string & how ) {
  const auto mn = net->get_min_node_injection( 0 );
  const auto mx = net->get_max_node_injection( 0 );
  check( mn && mx && ( mn[ 0 ] == - 10 * kappa ) && ( mx[ 0 ] == 10 * kappa ) ,
	 "the injection bounds of a battery, " + how + ": [ " +
	 str( mn ? mn[ 0 ] : -1 ) + " , " + str( mx ? mx[ 0 ] : -1 ) +
	 " ] at node 0 instead of [ " + str( - 10 * kappa ) + " , " +
	 str( 10 * kappa ) + " ]" );
  };

 bounds( 1 , "as read" );
 const auto unit = uc->get_unit_block( 0 );
 std::invoke( *unit1 , unit , 2.0 , eNoBlck , eNoBlck );
 bounds( 2 , "after BatteryUnitBlock::resize( 2 )" );
 std::invoke( *unit2 , unit , 0.5 , 0.5 , eNoBlck , eNoBlck );
 bounds( 0.5 , "after BatteryUnitBlock::resize( 0.5 , 0.5 )" );
 const std::vector< double > k = { 3 };
 std::invoke( *root1 , uc.get() , Block::MF_dbl_sp( k ) , Block::Subset{ 0 } ,
	      true , eNoBlck , eNoBlck );
 bounds( 3 , "after UCBlock::resize_unit( 3 )" );
 const std::vector< double > a = { 4 } , c = { 4 };
 std::invoke( *root2 , uc.get() , Block::MF_dbl_sp( a ) ,
	      Block::MF_dbl_sp( c ) , Block::Subset{ 0 } , true , eNoBlck ,
	      eNoBlck );
 bounds( 4 , "after UCBlock::resize_unit( 4 , 4 )" );
 std::invoke( *unit2 , unit , 0.0 , 0.0 , eNoBlck , eNoBlck );
 bounds( 0 , "after BatteryUnitBlock::resize( 0 , 0 )" );
 }

/*--------------------------------------------------------------------------*/
/* UCBlock::resize_unit writes the bounds of the node injections once, when
 * all the units it is given are sized, and not once per unit: on an energy
 * community of two nodes, whose ECNetworkBlock has the rows of those bounds,
 * with an IntermittentUnitBlock of power 100 at node 0 and two of power 50
 * at node 1, resizing the units 1 and 2 by name to 2 and 3 takes the upper
 * bound at node 1 from 100 to 250 with one change of the side of its row,
 * the one a FakeSolver receives, and not with two (through 150). */

static void test_resize_unit_bounds_once( void )
{
 auto g = new_group( "UCEC2" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 3 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto G = g.addDim( "NumberElectricalGenerators" , 3 );
 g.addDim( "NumberNetworks" , 1 );
 g.addDim( "NumberIntervals" , 1 );
 for( const auto & [ name , value ] :
	{ std::pair< const char * , const char * >( "NetworkBlockClassname" ,
						    "ECNetworkBlock" ) ,
	  std::pair< const char * , const char * >( "NetworkDataClassname" ,
						    "ECNetworkData" ) } )
  g.addVar( name , netCDF::NcString() ).putVar( & value );
 put( g , "ActivePowerDemand" , { N , TH } , { 0 , 50 } );
 put( g , "SellPrice" , 50.0 );
 put( g , "BuyPrice" , 200.0 );
 put( g , "RewardPrice" , 100.0 );
 put( g , "PeakTariff" , 0.0 );
 put_int( g , "GeneratorNode" , G , { 0 , 1 , 1 } );
 for( Index u = 0 ; u < 3 ; ++u ) {
  auto ug = g.addGroup( "UnitBlock_" + std::to_string( u ) );
  ug.putAtt( "type" , "IntermittentUnitBlock" );
  put( ug , "MaxPower" , u ? 50.0 : 100.0 );
  put( ug , "ActivePowerCost" , 0.0 );
  }

 std::unique_ptr< UCBlock > uc(
			  dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 const auto resize = Block::get_method_fs< Block::MF_dbl_sp ,
					   Block::Subset && , bool >(
						      "UCBlock::resize_unit" );
 if( ! ( uc && resize ) ) {
  check( false , "the bounds written once: the UCBlock is not read, or "
	 "UCBlock::resize_unit is not registered" );
  return;
  }
 generate_all( uc.get() );
 auto rows = uc->get_network_block( 0 )->get_static_constraint<
		BoxConstraint , 2 >( "Node_Injection_Bound_Const_Network" );
 if( ! rows ) {
  check( false , "the bounds written once: the ECNetworkBlock has no rows "
	 "of the bounds" );
  return;
  }
 auto & row = ( *rows )[ 1 ][ 0 ];  // node 1, interval 0
 check( row.get_rhs() == 100 , "the bounds written once: the upper bound at "
	"node 1 is " + str( row.get_rhs() ) + " instead of 100" );

 auto fs = new WeightFakeSolver();
 uc->register_Solver( fs );
 fs->get_Modification_list().clear();
 const std::vector< double > k = { 2 , 3 };
 std::invoke( *resize , uc.get() , Block::MF_dbl_sp( k ) , Block::Subset{ 1 ,
	      2 } , true , eNoBlck , eNoBlck );
 int changes = 0;
 for( const auto & m : received( fs ) )
  if( const auto rm =
       std::dynamic_pointer_cast< const RowConstraintMod >( m ) )
   if( ( rm->constraint() == & row ) &&
       ( ( rm->type() == RowConstraintMod::eChgRHS ) ||
	 ( rm->type() == RowConstraintMod::eChgBTS ) ) )
    ++changes;
 check( ( row.get_rhs() == 250 ) && ( changes == 1 ) , "the bounds written "
	"once: the upper bound at node 1 is " + str( row.get_rhs() ) +
	", reached with " + std::to_string( changes ) + " change(s) of its "
	"side, instead of 250 with 1" );
 uc->unregister_Solver( fs , true );
 }

/*--------------------------------------------------------------------------*/
/// whether call throws an exception of type E, whose message has part in it

template< class E , class F >
static bool throws_with( F && call , const std::string & part = "" )
{
 try {
  call();
  }
 catch( E & e ) {
  return( std::string( e.what() ).find( part ) != std::string::npos );
  }
 catch( ... ) {
  return( false );
  }
 return( false );
 }

/*--------------------------------------------------------------------------*/
/* A unit resized to 0 by name: the IntermittentUnitBlock 0 of power 100 of
 * write_UC_two_nodes(), alone at node 0, has its bound [ 0 , 0 ] and the
 * upper bound 0 of the injection at its node, and a dual of 3 on its bound
 * moves its derivative ("IntermittentUnitBlock::get_resize_linearization")
 * by minus the dual times the power of one unit, -300, as at kappa 1. The
 * battery of new_UC_battery_slack(), of power in [ -10 , 10 ], with the
 * duals 2 on its minimum power row and -3 on its maximum one at instant 0:
 * at kappa 1 the two rows give 2 * -10 - 3 * 10 = -50, at kappa 0 they are
 * one equality, and of the two terms the smaller, -30, is taken [see
 * BatteryUnitBlock::get_kappa_linearization()]. */

static void test_unit_resize_zero( void )
{
 const auto resize_unit = Block::get_method_fs< Block::MF_dbl_sp ,
					        Block::Subset && , bool >(
						      "UCBlock::resize_unit" );
 const auto get_iu = Block::get_query_fs< double & >(
			   "IntermittentUnitBlock::get_resize_linearization" );
 const auto resize_bu = Block::get_method_fs< double , double >(
						  "BatteryUnitBlock::resize" );
 const auto get_bu = Block::get_query_fs< double & >(
				"BatteryUnitBlock::get_resize_linearization" );
 if( ! ( resize_unit && get_iu && resize_bu && get_bu ) ) {
  check( false , "kappa 0: a name is not registered" );
  return;
  }

 std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
		 Block::new_Block( write_UC_two_nodes( 1 , { 10 , 60 } ) ) ) );
 auto iu = uc ? dynamic_cast< IntermittentUnitBlock * >(
					   uc->get_unit_block( 0 ) ) : nullptr;
 if( iu ) {
  generate_all( uc.get() );
  const std::vector< double > zero = { 0 };
  std::invoke( *resize_unit , uc.get() , Block::MF_dbl_sp( zero ) ,
	       Block::Subset{ 0 } , true , eNoBlck , eNoBlck );
  auto & bound = const_cast< BoxConstraint & >(
			       iu->get_active_power_bound_constraints()[ 0 ] );
  const auto mx = uc->get_network_block( 0 )->get_max_node_injection( 0 );
  check( ( iu->get_kappa() == 0 ) && ( bound.get_lhs() == 0 ) &&
	 ( bound.get_rhs() == 0 ) && mx && ( mx[ 0 ] == 0 ) ,
	 "kappa 0, intermittent: kappa " + str( iu->get_kappa() ) +
	 ", bound [ " + str( bound.get_lhs() ) + " , " +
	 str( bound.get_rhs() ) + " ], upper bound of the injection " +
	 str( mx ? mx[ 0 ] : -1 ) + " instead of 0 , [ 0 , 0 ] , 0" );
  double base = 7 , moved = 7;
  std::invoke( *get_iu , iu , base );
  bound.set_dual( 3 );
  std::invoke( *get_iu , iu , moved );
  bound.set_dual( 0 );
  check( close( moved - base , -300 ) , "kappa 0, intermittent: a dual of 3 "
	 "on the bound moves the derivative by " + str( moved - base ) +
	 " instead of -300" );
  }
 else
  check( false , "kappa 0: the UCBlock is not read" );

 std::unique_ptr< UCBlock > ub( new_UC_battery_slack(
			       std::numeric_limits< double >::quiet_NaN() ,
			   std::numeric_limits< double >::quiet_NaN() , 10 ) );
 auto bu = ub ? dynamic_cast< BatteryUnitBlock * >( ub->get_unit_block( 2 ) )
	      : nullptr;
 if( ! bu ) {
  check( false , "kappa 0: the UCBlock with a battery is not read" );
  return;
  }
 generate_all( ub.get() );
 auto mn_row = const_cast< FRowConstraint * >(
					   bu->get_min_power_constraint( 0 ) );
 auto mx_row = const_cast< FRowConstraint * >(
					   bu->get_max_power_constraint( 0 ) );
 if( ! ( mn_row && mx_row ) ) {
  check( false , "kappa 0, battery: no rows of the minimum and maximum "
	 "power" );
  return;
  }
 for( const auto & [ kappa , expected ] :
	std::vector< std::pair< double , double > >{ { 1 , -50 } ,
						     { 0 , -30 } } ) {
  std::invoke( *resize_bu , bu , kappa , kappa , eNoBlck , eNoBlck );
  double base = 7 , moved = 7;
  std::invoke( *get_bu , bu , base );
  mn_row->set_dual( 2 );
  mx_row->set_dual( -3 );
  std::invoke( *get_bu , bu , moved );
  mn_row->set_dual( 0 );
  mx_row->set_dual( 0 );
  check( ( bu->get_kappa() == kappa ) &&
	 ( bu->get_converter_kappa() == kappa ) &&
	 close( moved - base , expected ) , "kappa 0, battery resized to ( " +
	 str( kappa ) + " , " + str( kappa ) + " ): the kappas are " +
	 str( bu->get_kappa() ) + " and " + str( bu->get_converter_kappa() ) +
	 ", the duals move the derivative by " + str( moved - base ) +
	 " instead of " + str( expected ) );
  }
 }

/*--------------------------------------------------------------------------*/
/* A line resized to 0 by name: the line of write_UC_two_nodes(), of flows in
 * [ -30 , 30 ], has its flow limit row [ 0 , 0 ], and the derivative by name
 * ("UCBlock::get_resize_line_linearization") is minus the dual times the
 * flow of one line on the side the dual is of: -90 for a dual of 3, the
 * upper side in a minimization, and -60 for one of -2, the lower side. */

static void test_line_resize_zero( void )
{
 const auto resize = Block::get_method_fs< Block::MF_dbl_sp ,
					   Block::Subset && , bool >(
						      "UCBlock::resize_line" );
 const auto query = Block::get_method< Block::QueryType< Block::MF_dbl_msp ,
		     Block::c_Subset & , bool > >(
				    "UCBlock::get_resize_line_linearization" );
 std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
		 Block::new_Block( write_UC_two_nodes( 1 , { 10 , 60 } ) ) ) );
 if( ! ( uc && resize && query ) ) {
  check( false , "a line at kappa 0: the UCBlock is not read, or a name is "
	 "not registered" );
  return;
  }
 generate_all( uc.get() );
 auto rows = uc->get_network_block( 0 )->get_static_constraint_v<
					 BoxConstraint >( "Power_flow_limit" );
 if( ( ! rows ) || ( rows->size() != 1 ) ) {
  check( false , "a line at kappa 0: no flow limit row" );
  return;
  }
 auto & row = ( *rows )[ 0 ];
 const std::vector< double > zero = { 0 };
 std::invoke( *resize , uc.get() , Block::MF_dbl_sp( zero ) ,
	      Block::Subset{ 0 } , true , eNoBlck , eNoBlck );
 check( ( row.get_lhs() == 0 ) && ( row.get_rhs() == 0 ) , "a line at kappa "
	"0: the flow limit row is [ " + str( row.get_lhs() ) + " , " +
	str( row.get_rhs() ) + " ] instead of [ 0 , 0 ]" );
 for( const auto & [ dual , expected ] :
	std::vector< std::pair< double , double > >{ { 3 , -90 } ,
						     { -2 , -60 } } ) {
  row.set_dual( dual );
  double d = 7;
  std::invoke( *query , uc.get() , Block::MF_dbl_msp( & d , 1 ) ,
	       Block::Subset{ 0 } , true );
  check( d == expected , "a line at kappa 0, dual " + str( dual ) +
	 ": the derivative is " + str( d ) + " instead of " +
	 str( expected ) );
  }
 row.set_dual( 0 );
 }

/*--------------------------------------------------------------------------*/
/* The sizing names on what has a design Variable: an IntermittentUnitBlock
 * with a continuous design of at most 2 modules, resized by name
 * ("IntermittentUnitBlock::resize") to 2, has its row (1) rewritten as
 * set_kappa( 2 ) does (the design coefficient -gamma kappa MaxPower = -10),
 * while "IntermittentUnitBlock::replicate" to 2 throws std::logic_error,
 * the copies and the modules being the same fleet, and leaves the scale at
 * 1, and "IntermittentUnitBlock::get_resize_linearization" throws it, the
 * design making the derivative undefined; a line of a DCNetworkBlock with a
 * design Variable refuses "DCNetworkBlock::get_resize_linearization" with
 * std::logic_error. */

static void test_design_sizing_refusals( void )
{
 const auto resize = Block::get_method_fs< double >(
					     "IntermittentUnitBlock::resize" );
 const auto replicate = Block::get_method_fs< double >(
					  "IntermittentUnitBlock::replicate" );
 const auto get_iu = Block::get_query_fs< double & >(
			   "IntermittentUnitBlock::get_resize_linearization" );
 const auto get_dc = Block::get_method< Block::QueryType< Block::MF_dbl_msp ,
		      Block::c_Subset & , bool > >(
				  "DCNetworkBlock::get_resize_linearization" );
 if( ! ( resize && replicate && get_iu && get_dc ) ) {
  check( false , "sizing with a design: a name is not registered" );
  return;
  }

 auto g = new_group( "IU" , true );
 g.putAtt( "type" , "IntermittentUnitBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 put( g , "MaxPower" , T , { 10 , 10 } );
 put( g , "Gamma" , 0.5 );
 put( g , "InvestmentCost" , 1 );
 put( g , "MaxCapacityDesign" , 2 );
 std::unique_ptr< IntermittentUnitBlock > ib(
	    dynamic_cast< IntermittentUnitBlock * >( Block::new_Block( g ) ) );
 if( ib ) {
  ib->set_reserve_vars( 3 );
  generate_all( ib.get() );
  const auto & mx = ib->get_max_power_constraints();
  const auto & x = ib->get_const_design();
  std::invoke( *resize , ib.get() , 2.0 , eNoBlck , eNoBlck );
  check( ( ib->get_kappa() == 2 ) && ( mx.size() == 2 ) &&
	 close( row_coef( mx[ 1 ] , & x ) , -10 ) , "sizing with a design: "
	 "IntermittentUnitBlock::resize to 2 gives kappa " +
	 str( ib->get_kappa() ) + " and the design coefficient " +
	 str( mx.size() == 2 ? row_coef( mx[ 1 ] , & x ) : 0 ) +
	 " instead of -10" );
  check( throws_with< std::logic_error >( [ & ]() {
	  std::invoke( *replicate , ib.get() , 2.0 , eNoBlck , eNoBlck ); } ,
	  "MaxCapacityDesign" ) && ( ib->get_scale() == 1 ) ,
	 "sizing with a design: IntermittentUnitBlock::replicate to 2 of a "
	 "unit of up to 2 modules does not throw, or leaves the scale " +
	 str( ib->get_scale() ) );
  double d = 7;
  check( throws_with< std::logic_error >( [ & ]() {
	  std::invoke( *get_iu , ib.get() , d ); } , "design" ) ,
	 "sizing with a design: IntermittentUnitBlock::get_resize_"
	 "linearization answers " + str( d ) + " instead of throwing" );
  }
 else
  check( false , "sizing with a design: the IntermittentUnitBlock is not "
	 "read" );

 const auto gn = write_net( "DCNetworkBlock" , 2 , { { 0 , 1 , 0 , -5 , 5 } } ,
			    { 0 , 1 } );
 std::unique_ptr< DCNetworkBlock > nb(
		  dynamic_cast< DCNetworkBlock * >( Block::new_Block( gn ) ) );
 if( ! nb ) {
  check( false , "sizing with a design: the DCNetworkBlock is not read" );
  return;
  }
 std::vector< ColVariable > x( 1 );
 Subset which = { 0 };
 nb->set_design_variables( & x , & which );
 std::vector< double > d( 1 , 7 );
 check( throws_with< std::logic_error >( [ & ]() {
	 std::invoke( *get_dc , nb.get() , Block::MF_dbl_msp( d ) ,
		      Block::Subset{ 0 } , true ); } , "design variable" ) ,
	"sizing with a design: DCNetworkBlock::get_resize_linearization on a "
	"line with a design Variable answers " + str( d[ 0 ] ) +
	" instead of throwing" );
 }

/*--------------------------------------------------------------------------*/
/* The forms of the sizing names over a Range stop the range at the number of
 * units or of lines, and need a span as long as what is left of it: on
 * thermal_UC( 1 ), of one unit, and on write_UC_two_nodes(), of one line,
 * Range( 0 , Inf ) is answered with a span of 1, refused with
 * std::invalid_argument with an empty span, and a range past the end is
 * answered with an empty span, doing nothing. So for "UCBlock::replicate"
 * and "UCBlock::resize_unit" (the units), "UCBlock::resize_line" and
 * "DCNetworkBlock::resize" (the line), and for the getters
 * "UCBlock::get_replicate_linearization",
 * "UCBlock::get_resize_unit_linearization",
 * "UCBlock::get_resize_line_linearization" and
 * "DCNetworkBlock::get_resize_linearization". */

static void test_sizing_ranges_short_span( void )
{
 using Set = Block::FunctionType< Block::MF_dbl_sp , Block::Range >;
 using Qry = Block::QueryType< Block::MF_dbl_msp , Block::Range >;

 std::unique_ptr< UCBlock > one( thermal_UC( 1 ) );
 std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
		 Block::new_Block( write_UC_two_nodes( 1 , { 10 , 60 } ) ) ) );
 if( ! ( one && uc ) ) {
  check( false , "the Range forms: a UCBlock is not read" );
  return;
  }
 generate_all( one.get() );
 generate_all( uc.get() );
 const auto all = Range( 0 , Inf< Index >() );
 const auto past = Range( 5 , 9 );

 const auto setter = [ & ]( const std::string & name , Block * b ,
			    double value , auto && after ) {
  const auto f = Block::get_method< Set >( name );
  if( ! f ) {
   check( false , name + ": not registered over a Range" );
   return;
   }
  const std::vector< double > v = { value };
  bool done = true;
  try {
   std::invoke( *f , b , Block::MF_dbl_sp( v ) , all , eNoBlck , eNoBlck );
   std::invoke( *f , b , Block::MF_dbl_sp() , past , eNoBlck , eNoBlck );
   }
  catch( std::exception & e ) {
   check( false , name + ", a span of 1 for Range( 0 , Inf ), or an empty "
	  "one past the end: throws " + e.what() );
   done = false;
   }
  if( done )
   check( after() , name + ", Range( 0 , Inf ) with a span of 1: the value " +
	  str( value ) + " is not written" );
  check( throws_with< std::invalid_argument >( [ & ]() {
	  std::invoke( *f , b , Block::MF_dbl_sp() , all , eNoBlck ,
		       eNoBlck ); } , "span is shorter" ) ,
	 name + ", Range( 0 , Inf ) with an empty span: not refused" );
  };

 const auto getter = [ & ]( const std::string & name , Block * b ) {
  const auto q = Block::get_method< Qry >( name );
  if( ! q ) {
   check( false , name + ": not registered over a Range" );
   return;
   }
  std::vector< double > d( 1 , 7 );
  try {
   std::invoke( *q , b , Block::MF_dbl_msp( d ) , all );
   std::invoke( *q , b , Block::MF_dbl_msp() , past );
   }
  catch( std::exception & e ) {
   check( false , name + ", a span of 1 for Range( 0 , Inf ), or an empty "
	  "one past the end: throws " + e.what() );
   }
  check( throws_with< std::invalid_argument >( [ & ]() {
	  std::invoke( *q , b , Block::MF_dbl_msp() , all ); } ,
	  "span is shorter" ) ,
	 name + ", Range( 0 , Inf ) with an empty span: not refused" );
  };

 const auto tub = one->get_unit_block( 0 );
 setter( "UCBlock::replicate" , one.get() , 2 , [ & ]() {
  return( tub->get_scale() == 2 ); } );
 const auto net = static_cast< DCNetworkBlock * >(
					       uc->get_network_block( 0 ) );
 setter( "UCBlock::resize_line" , uc.get() , 2 , [ & ]() {
  return( net->get_kappa( 0 ) == 2 ); } );
 setter( "DCNetworkBlock::resize" , net , 0.5 , [ & ]() {
  return( net->get_kappa( 0 ) == 0.5 ); } );

 getter( "UCBlock::get_replicate_linearization" , one.get() );
 getter( "UCBlock::get_resize_line_linearization" , uc.get() );
 getter( "DCNetworkBlock::get_resize_linearization" , net );

 // the units of write_UC_two_nodes() are 4, the slack being the last: the
 // range stops at it
 const auto rsu = Block::get_method< Set >( "UCBlock::resize_unit" );
 const auto gru = Block::get_method< Qry >(
				    "UCBlock::get_resize_unit_linearization" );
 if( ! ( rsu && gru ) ) {
  check( false , "UCBlock::resize_unit or its getter: not registered over "
	 "a Range" );
  return;
  }
 const std::vector< double > k = { 2 , 3 };
 std::invoke( *rsu , uc.get() , Block::MF_dbl_sp( k ) , Range( 1 , 3 ) ,
	      eNoBlck , eNoBlck );
 check( ( uc->get_unit_block( 1 )->get_kappa() == 2 ) &&
	( uc->get_unit_block( 2 )->get_kappa() == 3 ) ,
	"UCBlock::resize_unit, Range( 1 , 3 ): the kappas are not 2 and 3" );
 check( throws_with< std::invalid_argument >( [ & ]() {
	 std::invoke( *rsu , uc.get() , Block::MF_dbl_sp( k.data() , 1 ) ,
		      Range( 1 , 3 ) , eNoBlck , eNoBlck ); } ,
	 "span is shorter" ) ,
	"UCBlock::resize_unit, Range( 1 , 3 ) with a span of 1: not refused" );
 check( throws_with< std::invalid_argument >( [ & ]() {
	 std::invoke( *gru , uc.get() , Block::MF_dbl_msp() ,
		      Range( 0 , 1 ) ); } ,
	 "span is shorter" ) ,
	"UCBlock::get_resize_unit_linearization, Range( 0 , 1 ) with an empty "
	"span: not refused" );
 }

/*--------------------------------------------------------------------------*/
/* A unit that cannot be sized in the middle of a Subset: the units before
 * it are sized all the same, and the rows and the bounds that carry their
 * size are rewritten before the exception goes on [see
 * UCBlock::resize_unit()]. On write_UC_two_nodes(), with the Subset
 * { 0 , 3 } whose unit 3 is the SlackUnitBlock, which neither resizes nor
 * replicates: "UCBlock::resize_unit" to 2 throws std::logic_error and
 * leaves the IntermittentUnitBlock 0 at kappa 2 with the upper bound 200 of
 * the injection at its node, and "UCBlock::replicate" to 2 throws it and
 * leaves the unit 0 with 2 copies, the upper bound 200 again and the
 * coefficient 1 of one copy in the node injection row, as after
 * "UCBlock::resize_unit", kappa not being there. */

static void test_sizing_subset_throws_midway( void )
{
 using Set = Block::FunctionType< Block::MF_dbl_sp , Block::Subset && ,
				  bool >;

 for( const std::string name : { "UCBlock::resize_unit" ,
				  "UCBlock::replicate" } ) {
  const bool copies = ( name == "UCBlock::replicate" );
  const auto f = Block::get_method< Set >( name );
  std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
		 Block::new_Block( write_UC_two_nodes( 1 , { 10 , 60 } ) ) ) );
  if( ! ( uc && f ) ) {
   check( false , name + ", a refusal midway: the UCBlock is not read, or "
	  "the name is not registered" );
   continue;
   }
  generate_all( uc.get() );
  const std::vector< double > v = { 2 , 2 };
  check( throws_with< std::logic_error >( [ & ]() {
	  std::invoke( *f , uc.get() , Block::MF_dbl_sp( v ) ,
		       Block::Subset{ 0 , 3 } , true , eNoBlck , eNoBlck ); } ,
	  "SlackUnitBlock" ) , name + ", a refusal midway: the slack in the "
	 "Subset { 0 , 3 } is sized instead of refusing" );

  const auto unit = uc->get_unit_block( 0 );
  const double size = copies ? unit->get_scale() : unit->get_kappa();
  const auto mx = uc->get_network_block( 0 )->get_max_node_injection( 0 );
  const auto & rows = uc->get_node_injection_constraints();
  const double coef = rows.empty() ? -1 :
		      coef_of( uc.get() , rows[ 0 ][ 0 ] , 0 );
  const double expected = 1;
  check( ( size == 2 ) && mx && ( mx[ 0 ] == 200 ) &&
	 close( coef , expected ) , name + ", a refusal midway: the unit 0 "
	 "before the slack has the size " + str( size ) + ", the upper "
	 "bound " + str( mx ? mx[ 0 ] : -1 ) + " of the injection at its node "
	 "and the coefficient " + str( coef ) + " in its node injection row "
	 "instead of 2 , 200 and " + str( expected ) );
  }
 }

/*--------------------------------------------------------------------------*/
/* The value that the :MILPSolver sname finds for the UCBlock of g with the
 * ACNetworkBlock in the formulation of the BlockConfig in the file form
 * (NaN if none is found); gap is the largest relative slack
 * ( w_s w_e - c^2 - s^2 ) / ( w_s w_e ) of the cones (9) of
 * ACNetworkBlock::generate_abstract_constraints() at the solution, 0 if
 * there is no line. */

static double ac_uc_value( const netCDF::NcGroup & g ,
                           const std::string & form ,
                           const std::string & sname ,
                           const std::string & what , double & gap )
{
 double v = std::nan( "" );
 gap = std::nan( "" );
 std::unique_ptr< UCBlock > uc;
 try {
  uc.reset( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  return( v );
  }
 check( uc != nullptr , what + ": the UCBlock is not read" );
 if( ! uc )
  return( v );
 auto bc = dynamic_cast< BlockConfig * >( read_test_cfg( form ) );
 check( bc , what + ": " + form + " is not read" );
 if( ! bc )
  return( v );
 auto ab = dynamic_cast< ACNetworkBlock * >( uc->get_network_block( 0 ) );
 check( ab , what + ": no ACNetworkBlock" );
 if( ! ab ) {
  delete bc;
  return( v );
  }
 bc->apply( ab );
 delete bc;

 auto slv = new_DP( sname );
 try {
  generate_all( uc.get() );
  uc->register_Solver( slv );
  const auto status = slv->compute();
  if( status == Solver::kOK ) {
   v = slv->get_var_value();
   slv->get_var_solution();
   gap = 0;
   auto c = ab->get_static_variable_v< ColVariable >(
                                                  "v_sum_product_voltages" );
   auto s = ab->get_static_variable_v< ColVariable >(
                                                 "v_diff_product_voltages" );
   auto w = ab->get_static_variable_v< ColVariable >( "v_sqrd_voltages" );
   const auto nd = static_cast< ACNetworkBlock::ACNetworkData * >(
                                                      ab->get_NetworkData() );
   const auto & lines = nd->get_DC_lines();
   const auto & st = nd->get_start_line();
   const auto & en = nd->get_end_line();
   for( Index i = 0 ; c && s && w && ( i < lines.size() ) ; ++i ) {
    const double ww = ( *w )[ st[ lines[ i ] ] ].get_value() *
                      ( *w )[ en[ lines[ i ] ] ].get_value();
    const double cc = ( *c )[ i ].get_value();
    const double ss = ( *s )[ i ].get_value();
    gap = std::max( gap , ( ww - cc * cc - ss * ss ) / ww );
    }
   }
  else
   if( status == Solver::kInfeasible )
    v = INF;
  uc->unregister_Solver( slv , true );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 return( v );
 }

/*--------------------------------------------------------------------------*/
/* The SOCP relaxation of the AC model (ACBCfg-SOCP.txt) and the one
 * strengthened by the envelopes of the trigonometric terms (ACBCfg-QC.txt),
 * on a UCBlock solved by a :MILPSolver that solves a convex QCP:
 *
 * - on two nodes and no line every node is an island, whose active and
 *   reactive demand its own units meet: the ThermalUnitBlock gives the 1 of
 *   node 0 at the cost of 1, the SlackUnitBlock the 2 of node 1 at the cost
 *   of 2000, and the value is 2001 in both formulations;
 *
 * - on a radial network (a line, and a chain of three nodes) the SOCP
 *   relaxation is exact: the cost increases with the losses, which decrease
 *   with c_l at fixed w, so that every cone is tight at the optimum and the
 *   two relaxations, which lie between the SOCP one and the AC model, have
 *   the same value;
 *
 * - on a meshed network (a triangle) the strengthened relaxation is a subset
 *   of the SOCP one, whose value is therefore not larger. */

static void test_ac_socp_and_strengthened( void )
{
 const auto sname = conic_solver();
 if( sname.empty() ) {
  std::cout << "AC SOCP and strengthened: no :MILPSolver solving a convex "
            << "QCP, skipped" << std::endl;
  return;
  }

 auto same = [ & ]( double a , double b ) {
  return( std::abs( a - b ) <= 1e-6 * std::max( 1.0 , std::abs( b ) ) );
  };
 double gap;

 // no line
 for( const std::string form : { "ACBCfg-SOCP.txt" , "ACBCfg-QC.txt" } ) {
  const std::string what = "AC no line, " + form;
  const double v = ac_uc_value( write_ac_uc( 2 , { } , { 1 , 2 } , 0 ) ,
                                form , sname , what , gap );
  check( same( v , 2001 ) , what + ": value " + str( v ) + ", not 2001" );
  }

 // radial networks
 const std::vector< std::pair< std::string ,
                    std::vector< std::pair< int , int > > > > radial = {
  { "a line" , { { 0 , 1 } } } ,
  { "a chain" , { { 0 , 1 } , { 1 , 2 } } } };
 for( const auto & [ name , lines ] : radial ) {
  const Index nodes = lines.size() + 1;
  std::vector< double > dem( nodes , 2 );
  dem[ 0 ] = 1;
  const auto g = write_ac_uc( nodes , lines , dem , 0.2 );
  const std::string what = "AC " + name;
  const double socp = ac_uc_value( g , "ACBCfg-SOCP.txt" , sname ,
                                   what + ", SOCP" , gap );
  check( std::isfinite( socp ) && ( gap <= 1e-4 ) ,
         what + ", SOCP: value " + str( socp ) + ", cone slack " +
         str( gap ) );
  double gap_qc;
  const double qc = ac_uc_value( g , "ACBCfg-QC.txt" , sname ,
                                 what + ", strengthened" , gap_qc );
  std::cout << what << ": SOCP " << socp << " (cone slack " << gap
            << "), strengthened " << qc << std::endl;
  check( same( socp , qc ) , what + ": SOCP value " + str( socp ) +
         ", strengthened " + str( qc ) );
  }

 // a meshed network
 {
  const auto g = write_ac_uc( 3 , { { 0 , 1 } , { 1 , 2 } , { 0 , 2 } } ,
                              { 1 , 3 , 4 } , 0.2 );
  const double socp = ac_uc_value( g , "ACBCfg-SOCP.txt" , sname ,
                                   "AC triangle, SOCP" , gap );
  const double qc = ac_uc_value( g , "ACBCfg-QC.txt" , sname ,
                                 "AC triangle, strengthened" , gap );
  std::cout << "AC triangle: SOCP " << socp << ", strengthened " << qc
            << std::endl;
  check( std::isfinite( socp ) && std::isfinite( qc ) &&
         ( socp <= qc + 1e-6 * std::max( 1.0 , std::abs( qc ) ) ) ,
         "AC triangle: SOCP value " + str( socp ) + ", strengthened " +
         str( qc ) );
  }
 }

/*--------------------------------------------------------------------------*/
/* The SUSD formulation has the ramp rows of the SU and SD formulations,
 * i.e., also those downwards on the powers p^h of the runs that start at h
 * and upwards on the powers of the runs that end at k, besides those over
 * several steps. Without them the continuous relaxation is weaker than the
 * DP one: over T = 4 with MinPower 10, MaxPower 100, StartUpLimit and
 * ShutDownLimit 40, both ramps 30 and the unit off since long, the half of
 * the run that starts at 0 and stays on to the end, aggregated with the
 * half that shuts down at 3, satisfies the other rows while the former
 * goes from 40 to 100 from 2 to 3, so that the relaxation is -90 instead
 * of -76, the integer optimum, which is also the value of the relaxation
 * of the DP formulation. The ramp groups are not empty in the SUSD
 * formulation, and with the unit on before the horizon (the rows at 0)
 * set_initial_power() updates them: the relaxation is then that of the
 * unit generated with the new initial power. */

static void test_thermal_SUSD_ramp_rows( void )
{
 auto make = []( double ip , int init ) {
  return( new_unit_gen( false , 4 ,
                        { { "MinPower" , { 10 , 10 , 10 , 10 } } ,
                          { "MaxPower" , { 100 , 100 , 100 , 100 } } ,
                          { "StartUpLimit" , { 40 , 40 , 40 , 40 } } ,
                          { "ShutDownLimit" , { 40 , 40 , 40 , 40 } } ,
                          { "DeltaRampUp" , { 30 , 30 , 30 , 30 } } ,
                          { "DeltaRampDown" , { 30 , 30 , 30 , 30 } } ,
                          { "QuadTerm" , { 0 , 0 , 0 , 0 } } ,
                          { "LinearTerm" , { -5 , -5 , 2 , -1 } } ,
                          { "ConstTerm" , { 68 , 68 , 68 , 68 } } ,
                          { "StartUpCost" , { 192 , 192 , 192 , 192 } } } ,
                        { { "InitialPower" , ip } } ,
                        { { "InitUpDownTime" , init } } ,
                        { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) );
  };

 // the integer optimum, every formulation and both DP Solvers
 check_all_forms( [ & ]() { return( make( 0 , -5 ) ); } , -76 ,
                  "SUSD ramp rows" );

 // the continuous relaxations of the SUSD and DP formulations
 for( const std::string form : { "TUBCfg-SUSD.txt" , "TUBCfg-DP.txt" } ) {
  auto tub = make( 0 , -5 );
  if( ! generate_from_file( tub , form ) ) {
   check( false , "SUSD ramp rows: cannot read " + form );
   delete tub;
   continue;
   }
  if( form == "TUBCfg-SUSD.txt" )
   for( const auto & g : { "RampUp_Const_Thermal" ,
                           "RampDown_Const_Thermal" } ) {
    auto rows = tub->get_static_constraint_v< FRowConstraint >( g );
    check( rows && ( ! rows->empty() ) ,
           std::string( "SUSD ramp rows: the group " ) + g + " is empty" );
    }
  const auto v = relaxation_value( tub );
  if( std::isnan( v ) )
   std::cout << "SUSD ramp rows, " << form << ": no relaxation value (no "
             << ":MILPSolver of LPRelaxBSCfg.txt?), skipped" << std::endl;
  else
   check( close( v , -76 ) , "SUSD ramp rows, " + form +
          ": the continuous relaxation is " + str( v ) +
          " instead of -76" );
  delete tub;
  }

 // on before the horizon at 40, then at 50 (above ShutDownLimit[ 0 ])
 auto tub = make( 40 , 5 );
 generate_from_file( tub , "TUBCfg-SUSD.txt" );
 std::vector< double > ip = { 50 };
 try {
  tub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
  auto ref = make( 50 , 5 );
  generate_from_file( ref , "TUBCfg-SUSD.txt" );
  const auto v = relaxation_value( tub );
  const auto r = relaxation_value( ref );
  check( ( std::isnan( v ) && std::isnan( r ) ) || close( v , r ) ,
         "SUSD ramp rows, initial power 40 -> 50: the relaxation is " +
         str( v ) + " instead of " + str( r ) );
  delete ref;
  }
 catch( std::exception & e ) {
  check( false , std::string( "SUSD ramp rows, set_initial_power( 50 ) "
                              "throws " ) + e.what() );
  }
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* The bound psi of the maximum power rows (27) of the pt, SU, SD and SUSD
 * formulations holds at every instant of a run, the first and the last one
 * included, where the start-up and shut-down limits alone were used. With
 * MinPower 10 and MaxPower 100 at every instant, in the cases
 *
 * - A: T = 2, StartUpLimit 40, ShutDownLimit 30, both ramps 10, minimum up
 *   and down times 1, on since 3 instants at 20: the run from before the
 *   horizon that the end of the horizon cuts is at most 20 + 2 * 10 = 40
 *   at 1, both as the arc ( 0 , T ) and as the arc ( 0 , T + 1 ), which
 *   describe the same schedule (the former had 100, the maximum power);
 *
 * - B: T = 3, StartUpLimit 50, ShutDownLimit 30, DeltaRampUp 40 and no
 *   DeltaRampDown, minimum up and down times 1, off since 4 instants;
 *
 * - C: T = 3, StartUpLimit = ShutDownLimit = 50, DeltaRampUp 10,
 *   DeltaRampDown 30, minimum up time 2, on since 3 instants at 20: the
 *   run from before the horizon that shuts down at 2 is at most
 *   20 + 2 * 10 = 40 at its last instant 1, below the shut-down limit;
 *
 * - E: T = 3, StartUpLimit 40, ShutDownLimit 30, no ramps, on since 2
 *   instants at 60; F: T = 3, StartUpLimit 30, ShutDownLimit 40, only
 *   DeltaRampDown 20, minimum up time 2, off since 1 instant;
 *
 * with the costs below, the continuous relaxation of every formulation but
 * the 3bin and T ones is the integer optimum, which also the MILP of every
 * formulation and both DP Solvers give; before, those of the pt and SU
 * formulations were -137 in A and -134 in C, those of the pt and SD ones
 * -108 in B. The values come from an independent model of the rows. In A,
 * set_initial_power() to 30 gives the relaxation of the unit generated with
 * 30. A NuclearUnitBlock keeps the rows, which its operating rules do not
 * make invalid: A and C as nuclear units (modulation ramps 5, a modulation
 * every 2 instants, C also with the bands 30 and 60 and modulations of at
 * most 2 instants) and random small nuclear units have the same MILP value
 * in every formulation as the NuclearUnitExtDPSolver, and as the brute
 * force without bands. */

static void test_thermal_psi_first_last( void )
{
 struct Case {
  std::string name; Index T; double su , sd , ru , rd; unsigned int up;
  int init; double ip; std::vector< double > lin , cnst , suc;
  double opt;
  };
 const std::vector< Case > cases = {
  { "A" , 2 , 40 , 30 , 10 , 10 , 1 , 3 , 20 , { -5 , -2 } , { 51 , 48 } ,
    { 8 , 151 } , -131 } ,
  { "B" , 3 , 50 , 30 , 40 , -1 , 1 , -4 , 0 , { 1 , -1 , -3 } ,
    { 52 , 72 , 81 } , { 102 , 64 , 177 } , -103 } ,
  { "C" , 3 , 50 , 50 , 10 , 30 , 2 , 3 , 20 , { -4 , -2 , 2 } ,
    { 18 , 52 , 80 } , { 61 , 147 , 151 } , -130 } ,
  { "E" , 3 , 40 , 30 , -1 , -1 , 1 , 2 , 60 , { 0 , 1 , -6 } ,
    { 80 , 46 , 51 } , { 126 , 57 , 195 } , -413 } ,
  { "F" , 3 , 30 , 40 , -1 , 20 , 2 , -1 , 0 , { -3 , -5 , -2 } ,
    { 86 , 16 , 80 } , { 92 , 110 , 18 } , -516 } };

 auto make = []( const Case & c , double ip ) {
  auto cst = [ & ]( double v ) { return( std::vector< double >( c.T , v ) ); };
  std::vector< std::pair< std::string , std::vector< double > > > vecs = {
   { "MinPower" , cst( 10 ) } , { "MaxPower" , cst( 100 ) } ,
   { "StartUpLimit" , cst( c.su ) } , { "ShutDownLimit" , cst( c.sd ) } ,
   { "QuadTerm" , cst( 0 ) } , { "LinearTerm" , c.lin } ,
   { "ConstTerm" , c.cnst } , { "StartUpCost" , c.suc } };
  if( c.ru >= 0 )
   vecs.push_back( { "DeltaRampUp" , cst( c.ru ) } );
  if( c.rd >= 0 )
   vecs.push_back( { "DeltaRampDown" , cst( c.rd ) } );
  std::vector< std::pair< std::string , double > > dbls;
  if( c.init > 0 )
   dbls.push_back( { "InitialPower" , ip } );
  return( new_unit_gen( false , c.T , vecs , dbls ,
                        { { "InitUpDownTime" , c.init } } ,
                        { { "MinUpTime" , c.up } , { "MinDownTime" , 1 } } ) );
  };

 const std::vector< std::string > forms = { "TUBCfg-pt.txt" ,
  "TUBCfg-DP.txt" , "TUBCfg-SU.txt" , "TUBCfg-SD.txt" , "TUBCfg-SUSD.txt" };

 for( const auto & c : cases ) {
  const auto who = "psi at the first and last instant, case " + c.name;

  // the integer optimum, every formulation and both DP Solvers
  check_all_forms( [ & ]() { return( make( c , c.ip ) ); } , c.opt , who );

  // the continuous relaxations
  for( const auto & form : forms ) {
   auto tub = make( c , c.ip );
   if( ! generate_from_file( tub , form ) ) {
    check( false , who + ": cannot read " + form );
    delete tub;
    continue;
    }
   const auto v = relaxation_value( tub );
   if( std::isnan( v ) )
    std::cout << who << ", " << form << ": no relaxation value (no "
              << ":MILPSolver of LPRelaxBSCfg.txt?), skipped" << std::endl;
   else
    check( close( v , c.opt ) , who + ", " + form + ": the continuous "
           "relaxation is " + str( v ) + " instead of " + str( c.opt ) );
   delete tub;
   }
  }

 // A and C as nuclear units, and random small nuclear units
 auto nuclear = []( const Case & c ) {
  TUData d;
  d.nuclear = true;
  d.T = c.T;
  d.minP = 10;
  d.maxP = 100;
  d.su = c.su;
  d.sd = c.sd;
  d.ru = c.ru;
  d.rd = c.rd;
  d.initUD = c.init;
  d.initP = c.ip;
  d.minUp = c.up;
  d.lin = c.lin;
  d.cnst = c.cnst;
  d.suc = c.suc;
  d.modT = 2;
  d.initMod = 2;
  d.mru = d.mrd = 5;
  return( d );
  };
 for( Index i : { 0 , 2 } ) {
  const auto d = nuclear( cases[ i ] );
  const auto who = "psi at the first and last instant, nuclear case " +
                   cases[ i ].name;
  const double bf = brute_force( d , std::vector< int >( d.T , -1 ) );
  check_all_forms( [ & ]() { return( new_TU( d ) ); } , bf , who );
  auto nb = [ & ]() { return( new_band_NU( d , 2 , { 30 , 60 } ) ); };
  auto nub = nb();
  const double v = nuclear_DP_value( nub );
  delete nub;
  check_all_forms( nb , v , who + " with bands" );
  }
 for( int i = 0 ; i < 30 ; ++i ) {
  TUData d;
  d.nuclear = true;
  d.T = rnd( 2 , 4 );
  d.minP = 10;
  d.maxP = 100;
  d.su = rnd( 2 , 8 ) * 10;
  d.sd = rnd( 2 , 8 ) * 10;
  d.ru = rnd( 1 , 5 ) * 10;
  d.rd = rnd( 1 , 5 ) * 10;
  d.minUp = rnd( 1 , 3 );
  d.minDown = rnd( 1 , 2 );
  d.initUD = rnd( 0 , 1 ) ? rnd( 1 , 4 ) : -rnd( 1 , 4 );
  d.initP = rnd( 1 , 10 ) * 10;
  d.modT = rnd( 2 , 4 );
  d.initMod = rnd( 1 , int( d.modT ) );
  d.mru = rnd( 0 , int( d.ru ) );
  d.mrd = rnd( 0 , int( d.rd ) );
  for( Index t = 0 ; t < d.T ; ++t ) {
   d.lin.push_back( rnd( -6 , 2 ) );
   d.cnst.push_back( rnd( 0 , 99 ) );
   d.suc.push_back( rnd( 0 , 199 ) );
   }
  const double bf = brute_force( d , std::vector< int >( d.T , -1 ) );
  check_all_forms( [ & ]() { return( new_TU( d ) ); } , bf ,
                   "psi at the first and last instant, random nuclear " +
                   describe( d ) , { 2 , 3 , 4 , 5 , 6 } );
  }

 // A: the row (27) of the pt formulation at the last instant caps every
 // run on at it by 40, the arcs ( 0 , T ) and ( 0 , T + 1 ) included
 {
  auto tub = make( cases[ 0 ] , 20 );
  generate_from_file( tub , "TUBCfg-pt.txt" );
  auto rows = tub->get_static_constraint_v< FRowConstraint >(
                                                  "MaxPower_Const_Thermal" );
  std::string got;
  bool ok = rows && ( rows->size() == 2 );
  if( ok )
   if( auto lf = dynamic_cast< const LinearFunction * >(
                                       ( *rows )[ 1 ].get_function() ) )
    for( Index k = 0 ; k < lf->get_num_active_var() ; ++k ) {
     const auto cf = lf->get_coefficient( k );
     got += " " + str( cf );
     if( ( cf != -1 ) && ( cf != 40 ) )
      ok = false;
     }
  check( ok , "psi at the last instant, case A: the row (27) at 1 has" +
         got + " instead of 40 for every run" );
  delete tub;
  }

 // A: set_initial_power() to 30, the relaxation of the unit generated
 // with 30, in the pt and SU formulations
 for( const std::string form : { "TUBCfg-pt.txt" , "TUBCfg-SU.txt" } ) {
  auto tub = make( cases[ 0 ] , 20 );
  auto ref = make( cases[ 0 ] , 30 );
  generate_from_file( tub , form );
  generate_from_file( ref , form );
  std::vector< double > ip = { 30 };
  try {
   tub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
   const auto v = relaxation_value( tub );
   const auto r = relaxation_value( ref );
   check( ( std::isnan( v ) && std::isnan( r ) ) || close( v , r ) ,
          "psi at the first and last instant, case A, " + form +
          ", initial power 20 -> 30: the relaxation is " + str( v ) +
          " instead of " + str( r ) );
   }
  catch( std::exception & e ) {
   check( false , "psi at the first and last instant, case A, " + form +
          ": set_initial_power( 30 ) throws " + e.what() );
   }
  delete ref;
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The bound psi of the rows (27) carries by the ramps every maximum power
 * met along a run, not only the start-up and shut-down limits. With
 * MinPower 10, MaxPower 100 and the availability changing in time, in the
 * cases
 *
 * - G: T = 6, availability 0.3, 0.3, 0.5, 0.8, 0.8, 0.8, StartUpLimit 30,
 *   30, 50, 59, 59, 59, ShutDownLimit 30, 30, 30, 50, 80, 80, DeltaRampUp
 *   9, DeltaRampDown 50, minimum up and down times 2, on since 1 instant at
 *   78: a run that is on at 1 has at most 30 there, hence at most 30 + 9
 *   at 2 and 30 + 2 * 9 at 3, below the start-up limit plus the ramps;
 *
 * - H: T = 6, availability 1, 1, 1, 0.3, 1, 0.5, StartUpLimit 19, 19, 19,
 *   19, 19, 19, ShutDownLimit 18, 18, 18, 18, 18, 18, DeltaRampUp 5,
 *   DeltaRampDown 26, minimum up time 4 and down time 1, on since 2
 *   instants at 72: the run from before the horizon goes through 30 at 3;
 *
 * with the costs below, the continuous relaxation of the pt, DP, SU, SD and
 * SUSD formulations is the integer optimum, which also the MILP of every
 * formulation and both DP Solvers give; with the start-up and shut-down
 * limits alone carried by the ramps, those of the pt and SU formulations
 * were -312.47 in G and -588.14 in H, and only the ramp rows over several
 * steps of the SUSD formulation, written in the SU one, reached the
 * optimum. Also, the unit generated with the availability 1 and then given
 * the availability of the case by set_availability() has the same
 * relaxation in the pt and SU formulations as the unit read with it. */

static void test_thermal_psi_propagation( void )
{
 struct Case {
  std::string name; std::vector< double > av , su , sd; double ru , rd;
  unsigned int up , down; int init; double ip;
  std::vector< double > lin , cnst , suc; double opt;
  };
 const std::vector< Case > cases = {
  { "G" , { 0.3 , 0.3 , 0.5 , 0.8 , 0.8 , 0.8 } ,
    { 30 , 30 , 50 , 59 , 59 , 59 } , { 30 , 30 , 30 , 50 , 80 , 80 } ,
    9 , 50 , 2 , 2 , 1 , 78 , { 1 , -6 , -5 , -1 , 1 , -3 } ,
    { 31 , 4 , 69 , 60 , 50 , 18 } , { 184 , 188 , 16 , 115 , 182 , 187 } ,
    -304 } ,
  { "H" , { 1 , 1 , 1 , 0.3 , 1 , 0.5 } , std::vector< double >( 6 , 19 ) ,
    std::vector< double >( 6 , 18 ) , 5 , 26 , 4 , 1 , 2 , 72 ,
    { -4 , -1 , -1 , -2 , -5 , -5 } , { 64 , 93 , 28 , 3 , 22 , 86 } ,
    { 192 , 131 , 58 , 186 , 38 , 91 } , -585 } };

 auto make = []( const Case & c , bool with_av ) {
  const Index T = c.av.size();
  auto cst = [ & ]( double v ) { return( std::vector< double >( T , v ) ); };
  std::vector< std::pair< std::string , std::vector< double > > > vecs = {
   { "MinPower" , cst( 10 ) } , { "MaxPower" , cst( 100 ) } ,
   { "StartUpLimit" , c.su } , { "ShutDownLimit" , c.sd } ,
   { "QuadTerm" , cst( 0 ) } , { "LinearTerm" , c.lin } ,
   { "ConstTerm" , c.cnst } , { "StartUpCost" , c.suc } ,
   { "DeltaRampUp" , cst( c.ru ) } , { "DeltaRampDown" , cst( c.rd ) } };
  if( with_av )
   vecs.push_back( { "Availability" , c.av } );
  return( new_unit_gen( false , T , vecs , { { "InitialPower" , c.ip } } ,
                        { { "InitUpDownTime" , c.init } } ,
                        { { "MinUpTime" , c.up } ,
                          { "MinDownTime" , c.down } } ) );
  };

 const std::vector< std::string > forms = { "TUBCfg-pt.txt" ,
  "TUBCfg-DP.txt" , "TUBCfg-SU.txt" , "TUBCfg-SD.txt" , "TUBCfg-SUSD.txt" };

 for( const auto & c : cases ) {
  const auto who = "psi through the maximum powers of a run, case " + c.name;

  // the integer optimum, every formulation and both DP Solvers
  check_all_forms( [ & ]() { return( make( c , true ) ); } , c.opt , who );

  // the continuous relaxations, of the unit read with the availability
  // and, for pt and SU, of the unit that is given it afterwards
  for( const auto & form : forms )
   for( bool later : { false , true } ) {
    if( later && ( form != "TUBCfg-pt.txt" ) && ( form != "TUBCfg-SU.txt" ) )
     continue;
    auto tub = make( c , ! later );
    if( ! generate_from_file( tub , form ) ) {
     check( false , who + ": cannot read " + form );
     delete tub;
     continue;
     }
    if( later )
     tub->set_availability( Block::MF_dbl_sp( c.av ) );
    const auto v = relaxation_value( tub );
    const auto what = who + ", " + form + ( later ? ", set_availability()"
                                                  : "" );
    if( std::isnan( v ) )
     std::cout << what << ": no relaxation value (no :MILPSolver of "
               << "LPRelaxBSCfg.txt?), skipped" << std::endl;
    else
     check( close( v , c.opt ) , what + ": the continuous relaxation is " +
            str( v ) + " instead of " + str( c.opt ) );
    delete tub;
    }
  }
 }

/*--------------------------------------------------------------------------*/
/* The arc of a run that no power satisfies is fixed to 0 in the pt, SU, SD
 * and SUSD formulations [see "ArcBound_Const_Thermal"]. Case I: T = 5,
 * MinPower 10, MaxPower 100, availability 1, 0.8, 1, 0.3, 0.8,
 * StartUpLimit 56, 56, 56, 30, 56, ShutDownLimit 94, 80, 80, 30, 30,
 * DeltaRampDown 15 and no DeltaRampUp, minimum up and down times 1, on
 * since 2 instants at 91: the run from before the horizon is at least 46 at
 * 2 and 31 at 3, above the shut-down limit 30 of 3 and the maximum power 30
 * of 3, so its arcs ( 0 , 3 ) to ( 0 , T + 1 ) are infeasible. With the
 * costs below the continuous relaxation of the SU, SD and SUSD formulations
 * is the integer optimum -181 (it was -266.11, -196 and -190.28, the LP
 * putting 0.93 on the arc ( 0 , T + 1 )), which also the MILP of every
 * formulation and both DP Solvers give. Then the unit read with the
 * availability 1 at 3 has 2 such arcs (the shut-down limits 30 of 3 and of
 * 4, which cap the power at 2 and at 3, make only ( 0 , 3 ) and ( 0 , 4 )
 * infeasible); set_availability() to 0.3 at 3 and back gives the boxes and
 * the relaxations of the units read with those data. */

static void test_thermal_infeasible_arcs( void )
{
 const std::vector< double > lin = { 0 , -3 , -5 , -2 , 1 } ,
  cnst = { 49 , 47 , 48 , 51 , 59 } , suc = { 189 , 126 , 106 , 43 , 169 };
 const std::vector< double > av_lo = { 1 , 0.8 , 1 , 0.3 , 0.8 } ,
  av_hi = { 1 , 0.8 , 1 , 1 , 0.8 };
 auto make = [ & ]( const std::vector< double > & av ) {
  auto cst = [ & ]( double v ) { return( std::vector< double >( 5 , v ) ); };
  return( new_unit_gen( false , 5 , {
   { "MinPower" , cst( 10 ) } , { "MaxPower" , cst( 100 ) } ,
   { "Availability" , av } ,
   { "StartUpLimit" , { 56 , 56 , 56 , 30 , 56 } } ,
   { "ShutDownLimit" , { 94 , 80 , 80 , 30 , 30 } } ,
   { "QuadTerm" , cst( 0 ) } , { "LinearTerm" , lin } ,
   { "ConstTerm" , cnst } , { "StartUpCost" , suc } ,
   { "DeltaRampDown" , cst( 15 ) } } , { { "InitialPower" , 91 } } ,
   { { "InitUpDownTime" , 2 } } ,
   { { "MinUpTime" , 1 } , { "MinDownTime" , 1 } } ) );
  };
 const std::string who = "infeasible arcs, case I";

 check_all_forms( [ & ]() { return( make( av_lo ) ); } , -181 , who );

 // the number of arcs with the bound 0, and the continuous relaxation
 auto zeros = []( ThermalUnitBlock * tub ) {
  auto boxes = tub->get_static_constraint_v< BoxConstraint >(
                                                  "ArcBound_Const_Thermal" );
  int n = 0;
  if( boxes )
   for( const auto & b : * boxes )
    n += ( b.get_rhs() == 0 );
  return( boxes ? n : -1 );
  };

 for( const auto & form : { "TUBCfg-pt.txt" , "TUBCfg-SU.txt" ,
                            "TUBCfg-SD.txt" , "TUBCfg-SUSD.txt" } ) {
  const auto what = who + ", " + form;
  // the unit read with each availability: boxes and relaxation
  double v_lo = std::nan( "" ) , v_hi = std::nan( "" );
  int z_lo = -2 , z_hi = -2;
  for( bool lo : { true , false } ) {
   auto tub = make( lo ? av_lo : av_hi );
   if( ! generate_from_file( tub , form ) ) {
    check( false , what + ": cannot read the configuration" );
    delete tub;
    continue;
    }
   ( lo ? z_lo : z_hi ) = zeros( tub );
   ( lo ? v_lo : v_hi ) = relaxation_value( tub );
   delete tub;
   }
  check( z_lo == 4 , what + ": " + std::to_string( z_lo ) + " arcs fixed "
         "to 0 instead of 4" );
  check( z_hi == 2 , what + ": " + std::to_string( z_hi ) + " arcs fixed "
         "to 0 instead of 2 with the availability 1 at 3" );
  if( std::isnan( v_lo ) ) {
   std::cout << what << ": no relaxation value (no :MILPSolver of "
             << "LPRelaxBSCfg.txt?), skipped" << std::endl;
   continue;
   }
  if( std::string( form ) != "TUBCfg-pt.txt" )
   check( close( v_lo , -181 ) , what + ": the continuous relaxation is " +
          str( v_lo ) + " instead of -181" );

  // the availability changed to 0.3 at 3 and back to 1
  auto tub = make( av_hi );
  generate_from_file( tub , form );
  tub->set_availability( Block::MF_dbl_sp( av_lo ) );
  check( zeros( tub ) == 4 , what + ": set_availability() to 0.3 leaves " +
         std::to_string( zeros( tub ) ) + " arcs fixed to 0" );
  double v = relaxation_value( tub );
  check( close( v , v_lo ) , what + ": after set_availability() to 0.3 the "
         "relaxation is " + str( v ) + " instead of " + str( v_lo ) );
  tub->set_availability( Block::MF_dbl_sp( av_hi ) );
  check( zeros( tub ) == 2 , what + ": set_availability() back to 1 "
         "leaves " + std::to_string( zeros( tub ) ) + " arcs fixed to 0" );
  v = relaxation_value( tub );
  check( close( v , v_hi ) , what + ": after set_availability() back to 1 "
         "the relaxation is " + str( v ) + " instead of " + str( v_hi ) );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/*------------- THE FORMULATIONS OF THE OPERATING RULES --------------------*/
/*--------------------------------------------------------------------------*/
/* The data of a NuclearUnitBlock for the tests of the formulations of its
 * operating rules: the bounds, the ramps, the limits and the data of the
 * rules are the same at every instant, the costs and the availability may
 * change with it. A stability ramp, or a deep threshold, that is negative
 * is not written (the default being no ramp, or no deep decrease), and so
 * is a daily limit that is negative or a datum that is 0 by default. */

struct NURules {
 Index T = 6;                    // time horizon
 double minP = 10;               // minimum power
 double maxP = 50;               // maximum power
 double ru = 10;                 // ramp-up
 double rd = 10;                 // ramp-down
 double su = 30;                 // start-up limit (< 0: not given)
 double sd = 30;                 // shut-down limit (< 0: not given)
 double initP = 30;              // initial power, if on before the horizon
 int initUD = 5;                 // initial up (> 0) or down (<= 0) time
 unsigned int minUp = 1;         // minimum up time
 unsigned int minDown = 1;       // minimum down time
 unsigned int modT = 2;          // ModulationTime
 unsigned int initMod = 2;       // InitModulation
 unsigned int L = 1;             // MaxModulationLength
 unsigned int Bv = 0;            // StabilityAfterStartUp
 unsigned int day = 0;           // DayLength
 int C = -1;                     // ModulationsPerDay
 int V = -1;                     // StartUpsPerDay
 int A = -1;                     // DeepDecreasesPerDay
 double mru = -1;                // ModulationDeltaRampUp
 double mrd = -1;                // ModulationDeltaRampDown
 std::vector< double > bands;    // PowerBands
 double downc = 0;               // DownModulationCost
 double thr = -1;                // DeepDecreaseThreshold
 double grad = 5;                // DeepDecreaseGradient
 double dcost = 0;               // DeepDecreaseCost
 double scost = 0;               // DownModulationStartCost
 unsigned int once = 0;          // DeepDecreaseCount
 int W = -1;                     // StartUpsPerWeek
 unsigned int week = 0;          // WeekLength
 std::vector< double > quad;     // QuadTerm
 std::vector< double > lin;      // LinearTerm
 std::vector< double > cnst;     // ConstTerm
 std::vector< double > suc;      // StartUpCost
 std::vector< double > av;       // Availability
 };

/*--------------------------------------------------------------------------*/
/// the NuclearUnitBlock with the data d

static NuclearUnitBlock * new_rules_NU( const NURules & d )
{
 auto cst = [ & ]( double v ) { return( std::vector< double >( d.T , v ) ); };
 std::vector< std::pair< std::string , std::vector< double > > > vecs = {
  { "MinPower" , cst( d.minP ) } , { "MaxPower" , cst( d.maxP ) } ,
  { "DeltaRampUp" , cst( d.ru ) } , { "DeltaRampDown" , cst( d.rd ) } };
 if( d.su >= 0 )
  vecs.push_back( { "StartUpLimit" , cst( d.su ) } );
 if( d.sd >= 0 )
  vecs.push_back( { "ShutDownLimit" , cst( d.sd ) } );
 auto opt = [ & ]( const char * n , const std::vector< double > & v ) {
  if( ! v.empty() )
   vecs.push_back( { n , v } );
  };
 opt( "QuadTerm" , d.quad );
 opt( "LinearTerm" , d.lin );
 opt( "ConstTerm" , d.cnst );
 opt( "StartUpCost" , d.suc );
 opt( "Availability" , d.av );
 if( d.mru >= 0 )
  vecs.push_back( { "ModulationDeltaRampUp" , cst( d.mru ) } );
 if( d.mrd >= 0 )
  vecs.push_back( { "ModulationDeltaRampDown" , cst( d.mrd ) } );
 if( d.downc > 0 )
  vecs.push_back( { "DownModulationCost" , cst( d.downc ) } );
 if( d.scost > 0 )
  vecs.push_back( { "DownModulationStartCost" , cst( d.scost ) } );
 if( d.thr >= 0 ) {
  vecs.push_back( { "DeepDecreaseThreshold" , cst( d.thr ) } );
  vecs.push_back( { "DeepDecreaseGradient" , cst( d.grad ) } );
  if( d.dcost > 0 )
   vecs.push_back( { "DeepDecreaseCost" , cst( d.dcost ) } );
  }
 std::vector< std::pair< std::string , double > > dbls;
 if( d.initUD > 0 )
  dbls.push_back( { "InitialPower" , d.initP } );
 std::vector< std::pair< std::string , unsigned int > > uints = {
  { "MinUpTime" , d.minUp } , { "MinDownTime" , d.minDown } ,
  { "ModulationTime" , d.modT } , { "InitModulation" , d.initMod } ,
  { "MaxModulationLength" , d.L } };
 if( d.Bv )
  uints.push_back( { "StabilityAfterStartUp" , d.Bv } );
 if( d.day )
  uints.push_back( { "DayLength" , d.day } );
 if( d.C >= 0 )
  uints.push_back( { "ModulationsPerDay" , unsigned( d.C ) } );
 if( d.V >= 0 )
  uints.push_back( { "StartUpsPerDay" , unsigned( d.V ) } );
 if( d.A >= 0 )
  uints.push_back( { "DeepDecreasesPerDay" , unsigned( d.A ) } );
 if( d.once && ( d.thr >= 0 ) )
  uints.push_back( { "DeepDecreaseCount" , d.once } );
 if( d.W >= 0 )
  uints.push_back( { "StartUpsPerWeek" , unsigned( d.W ) } );
 if( d.week )
  uints.push_back( { "WeekLength" , d.week } );
 auto tub = new_unit_gen( true , d.T , vecs , dbls ,
                          { { "InitUpDownTime" , d.initUD } } , uints ,
                          d.bands );
 auto nub = dynamic_cast< NuclearUnitBlock * >( tub );
 if( ! nub )
  throw( std::logic_error( "new_rules_NU: no NuclearUnitBlock built" ) );
 return( nub );
 }

/*--------------------------------------------------------------------------*/

static std::string describe( const NURules & d )
{
 std::ostringstream s;
 s << "T " << d.T << ", ramps " << d.ru << "/" << d.rd << ", limits "
   << d.su << "/" << d.sd << ", init " << d.initUD << " at " << d.initP
   << ", min up/down " << d.minUp << "/" << d.minDown << ", tauM "
   << d.modT << " (init " << d.initMod << "), L " << d.L << ", Bv " << d.Bv
   << ", day " << d.day << " C/V/A " << d.C << "/" << d.V << "/" << d.A
   << ", stab. ramps " << d.mru << "/" << d.mrd << ", down cost " << d.downc
   << ", start cost " << d.scost << ", week " << d.week << " W " << d.W;
 if( d.thr >= 0 )
  s << ", deep " << d.thr << "/" << d.grad << "/" << d.dcost << " count "
    << d.once;
 if( ! d.bands.empty() )
  s << ", bands " << d.bands[ 0 ] << "/" << d.bands[ 1 ];
 if( ! d.av.empty() )
  s << ", availability " << d.av[ 0 ] << "...";
 return( s.str() );
 }

/*--------------------------------------------------------------------------*/
/// random data of the rules, integer and with linear costs, with seed i
/// (the same data whichever tests run before)

static NURules random_rules( int i , bool basic )
{
 rg.seed( 20261009 + unsigned( i ) );
 NURules d;
 d.T = rnd( 4 , 7 );
 d.ru = rnd( 5 , 15 );
 d.rd = rnd( 5 , 15 );
 d.su = rnd( 10 , 50 );
 d.sd = rnd( 10 , 50 );
 d.initUD = rnd( 0 , 3 ) ? rnd( 1 , 6 ) : - rnd( 0 , 4 );
 d.initP = rnd( 10 , 50 );
 d.minUp = rnd( 1 , 3 );
 d.minDown = rnd( 1 , 3 );
 d.modT = rnd( 2 , 4 );
 d.initMod = rnd( 1 , int( d.modT ) );
 if( rnd( 0 , 1 ) ) {
  d.mru = rnd( 0 , 3 );
  d.mrd = rnd( 0 , 3 );
  }
 d.L = rnd( 1 , 4 );
 d.Bv = rnd( 0 , 1 ) ? rnd( 2 , 5 ) : 0;
 if( rnd( 0 , 1 ) ) {
  d.day = rnd( 2 , 4 );
  if( rnd( 0 , 1 ) )
   d.C = rnd( 0 , 2 );
  if( rnd( 0 , 1 ) )
   d.V = rnd( 0 , 1 );
  }
 if( ! basic ) {
  if( rnd( 0 , 1 ) )
   d.downc = rnd( 1 , 3 );
  if( rnd( 0 , 2 ) == 0 ) {
   // a gradient not below the stability ramp down, as F2 needs, and at
   // times not below the ramp down, where no decrease is deep
   d.thr = rnd( 15 , 40 );
   d.grad = rnd( std::max( int( d.mrd ) , 1 ) , int( d.rd ) + 2 );
   d.dcost = rnd( 0 , 5 );
   if( d.day && rnd( 0 , 1 ) )
    d.A = rnd( 0 , 1 );
   }
  if( rnd( 0 , 3 ) == 0 ) {
   d.bands = { double( rnd( 18 , 25 ) ) , double( rnd( 32 , 40 ) ) };
   if( rnd( 0 , 1 ) )
    d.initP = d.bands[ rnd( 0 , 1 ) ];   // on a breakpoint
   }
  if( rnd( 0 , 4 ) == 0 ) {
   d.av.assign( d.T , 1 );
   // not at 0 if the unit is on before the horizon, where the power has
   // to be reachable from the initial one
   d.av[ rnd( d.initUD > 0 ? 1 : 0 , int( d.T ) - 1 ) ] = rnd( 0 , 1 ) ? 0
                                                                     : 0.6;
   d.su = d.sd = -1;    // the default limits, which follow the availability
   }
  }
 d.lin.resize( d.T );
 d.cnst.resize( d.T );
 d.suc.resize( d.T );
 for( Index t = 0 ; t < d.T ; ++t ) {
  d.lin[ t ] = rnd( -3 , 3 );
  d.cnst[ t ] = rnd( -60 , 20 );
  d.suc[ t ] = rnd( 0 , 30 );
  }
 // the rules of the weeks, of the cost of a downward modulation and of the
 // deep decreases counted once per modulation, drawn last, so that the data
 // above are those of the same seed without them
 if( ! basic ) {
  if( rnd( 0 , 2 ) == 0 )
   d.scost = rnd( 1 , 4 );
  if( ( d.thr >= 0 ) && ( d.L > 1 ) && rnd( 0 , 1 ) )
   d.once = 1;
  if( d.day && ( rnd( 0 , 2 ) == 0 ) ) {
   d.W = rnd( 0 , 2 );
   if( rnd( 0 , 1 ) )
    d.week = d.day * unsigned( rnd( 1 , 2 ) );
   }
  }
 return( d );
 }

/*--------------------------------------------------------------------------*/
/// the first row of b, in any group of Constraint, that the values of the
/// Variable violate by more than tol (relatively), or the first Variable
/// out of its bounds, as "group: what", "" if there is none

static std::string violated_row( Block * b , double tol )
{
 std::string r;
 b->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
  Index i = 0;
  g.for_each( [ & ]( Constraint & c ) {
   auto rc = dynamic_cast< RowConstraint * >( & c );
   if( rc && r.empty() ) {
    rc->compute();
    if( rc->rel_viol() > tol )
     r = g.get_name() + "[ " + std::to_string( i ) + " ]: [ " +
         str( rc->get_lhs() ) + " , " + str( rc->get_rhs() ) +
         " ] violated by " + str( rc->abs_viol() );
    }
   ++i;
   } );
  } );
 if( ! r.empty() )
  return( r );
 b->for_each_variable_group( [ & ]( const BaseGroup & g ) {
  Index i = 0;
  g.for_each( [ & ]( Variable & v ) {
   auto cv = dynamic_cast< ColVariable * >( & v );
   if( cv && r.empty() && ( ! cv->is_feasible( tol ) ) )
    r = g.get_name() + "[ " + std::to_string( i ) + " ] = " +
        str( cv->get_value() );
   ++i;
   } );
  } );
 return( r );
 }

/*--------------------------------------------------------------------------*/
/// the schedule in the Variable of a NuclearUnitBlock: ( p , u , m , d , dd )
/// at each instant

static std::string schedule( NuclearUnitBlock * nub )
{
 std::ostringstream s;
 auto P = nub->get_active_power( 0 );
 auto U = nub->get_commitment( 0 );
 auto M = nub->get_modulation();
 auto D = nub->get_modulation_down();
 auto DD = nub->get_deep_decrease();
 for( Index t = 0 ; t < nub->get_time_horizon() ; ++t ) {
  s << "(" << P[ t ].get_value() << "," << U[ t ].get_value() << ","
    << M[ t ].get_value();
  if( D )
   s << "," << D[ t ].get_value();
  if( DD )
   s << "," << DD[ t ].get_value();
  s << ")";
  }
 return( s.str() );
 }

/*--------------------------------------------------------------------------*/
/// writes the schedule ( p , u , m , d , \delta ) of the Variable of from in
/// those of to, the indicators rounded and the output of an off instant 0 (a
/// Solver satisfies the rows to its own tolerance), and derives the others
/// [see NuclearUnitBlock::set_solution()]; the direction is not copied if
/// one of the two units has no Variable for it

static void copy_schedule( NuclearUnitBlock * from , NuclearUnitBlock * to )
{
 auto rnd01 = []( double x ) { return( x > 0.5 ? 1.0 : 0.0 ); };
 for( Index t = 0 ; t < from->get_time_horizon() ; ++t ) {
  const double u = rnd01( from->get_commitment( 0 )[ t ].get_value() );
  to->get_commitment( 0 )[ t ].set_value( u );
  to->get_active_power( 0 )[ t ].set_value(
                       u * from->get_active_power( 0 )[ t ].get_value() );
  to->get_modulation()[ t ].set_value(
                         rnd01( from->get_modulation()[ t ].get_value() ) );
  if( from->get_modulation_down() && to->get_modulation_down() )
   to->get_modulation_down()[ t ].set_value(
                       rnd01( from->get_modulation_down()[ t ].get_value() ) );
  if( from->get_deep_decrease() && to->get_deep_decrease() )
   to->get_deep_decrease()[ t ].set_value(
                       rnd01( from->get_deep_decrease()[ t ].get_value() ) );
  }
 to->set_solution();
 }

/*--------------------------------------------------------------------------*/
/// the formulations of the operating rules, each with the BlockConfig file
/// that selects it (the thermal part in the T formulation, unless the name
/// says DP, SU, SD, SUSD or pt; RU the bit RunRules, RC RunReach, BP
/// BandPersp, which writes nothing without the bands, and F3b is F2 with
/// the bit BandConfig, which is F2 without the bands; WC the bit TightCuts,
/// whose rows the :MILPSolver separates as lazy constraints; CS the bit
/// CoupledStab, CB the bit ContStartEnd and CP the bit CasePersp; F2A and
/// JZ the formulations of codes 8 and 9); F7 is apart

static const std::vector< std::pair< std::string , std::string > >
 NU_FORMS = { { "F1" , "TUBCfg-T.txt" } ,
              { "F1T" , "NUBCfg-T-TR-TM.txt" } ,
              { "F0" , "NUBCfg-T-F0.txt" } ,
              { "F2" , "NUBCfg-T-F2.txt" } ,
              { "F2-SS" , "NUBCfg-T-F2-SS.txt" } ,
              { "F2-DF1" , "NUBCfg-T-F2-DF1.txt" } ,
              { "F2-RR" , "NUBCfg-T-F2-RR.txt" } ,
              { "F2-WC" , "NUBCfg-T-F2-WC.txt" } ,
              { "F3a" , "NUBCfg-T-F3a.txt" } ,
              { "F3b" , "NUBCfg-T-F3b.txt" } ,
              { "F4" , "NUBCfg-T-F4.txt" } ,
              { "F5" , "NUBCfg-T-F5.txt" } ,
              { "F6" , "NUBCfg-T-F6.txt" } ,
              { "F2-DP" , "NUBCfg-DP-F2.txt" } ,
              { "F2-SU" , "NUBCfg-SU-F2.txt" } ,
              { "F2-SUSD" , "NUBCfg-SUSD-F2.txt" } ,
              { "F2-DP-RU" , "NUBCfg-DP-F2-RU.txt" } ,
              { "F2-SU-RU" , "NUBCfg-SU-F2-RU.txt" } ,
              { "F2-SD-RU" , "NUBCfg-SD-F2-RU.txt" } ,
              { "F2-SUSD-RU" , "NUBCfg-SUSD-F2-RU.txt" } ,
              { "F2-DP-RC" , "NUBCfg-DP-F2-RC.txt" } ,
              { "F2-SUSD-RC" , "NUBCfg-SUSD-F2-RC.txt" } ,
              { "F1-pt-RC" , "NUBCfg-pt-RC.txt" } ,
              { "F2-BP" , "NUBCfg-T-PC-F2-BP.txt" } ,
              { "F2-CS" , "NUBCfg-T-F2-CS.txt" } ,
              { "F0-CS" , "NUBCfg-T-F0-CS.txt" } ,
              { "F3a-CS" , "NUBCfg-T-F3a-CS.txt" } ,
              { "F2A-CS" , "NUBCfg-T-F2A-CS.txt" } ,
              { "F2-CB" , "NUBCfg-T-F2-CB.txt" } ,
              { "F2-CP" , "NUBCfg-T-PC-F2-CP.txt" } ,
              { "F2A" , "NUBCfg-T-F2A.txt" } ,
              { "JZ" , "NUBCfg-T-JZ.txt" } };

/// true if the tests print their statistics (option --stats)
static bool print_stats = false;

/*--------------------------------------------------------------------------*/
/// the value of NuclearUnitExtDPSolver: INF if infeasible, NaN if it
/// fails; every other nuclear DP Solver has to give the same

static double rules_DP_value( NuclearUnitBlock * nub )
{
 double v0 = std::nan( "" );
 for( const auto & sn : NUCLEAR_DP ) {
  auto slv = new_DP( sn );
  nub->register_Solver( slv );
  double v = std::nan( "" );
  try {
   const auto st = slv->compute();
   if( st == Solver::kOK )
    v = slv->get_ub();
   else
    if( st == Solver::kInfeasible )
     v = INF;
   }
  catch( std::exception & e ) {
   std::cout << sn << " throws " << e.what() << std::endl;
   }
  nub->unregister_Solver( slv , true );
  if( sn == NUCLEAR_DP.front() )
   v0 = v;
  else
   check( ( v == v0 ) || ( std::isnan( v ) && std::isnan( v0 ) ) ||
          close( v , v0 ) , sn + " gives " + str( v ) + " and " +
          NUCLEAR_DP.front() + " gives " + str( v0 ) );
  }
 return( v0 );
 }

/*--------------------------------------------------------------------------*/
/// the commitment of an optimal schedule of NuclearUnitExtDPSolver, empty if
/// it finds none

static std::vector< int > rules_DP_commitment( const NURules & d )
{
 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto slv = Solver::new_Solver( "NuclearUnitExtDPSolver" );
 nub->register_Solver( slv );
 std::vector< int > u;
 try {
  if( slv->compute() == Solver::kOK ) {
   slv->get_var_solution();
   for( Index t = 0 ; t < d.T ; ++t )
    u.push_back( nub->get_commitment( 0 )[ t ].get_value() > 0.5 ? 1 : 0 );
   }
  }
 catch( std::exception & e ) {
  std::cout << "NuclearUnitExtDPSolver throws " << e.what() << std::endl;
  }
 nub->unregister_Solver( slv , true );
 delete nub;
 return( u );
 }

/*--------------------------------------------------------------------------*/
/// the continuous relaxation of the unit of the data d in the formulation of
/// the BlockConfig file form with the commitment fixed to u: INF if u is not
/// a commitment of the unit (the relaxation is infeasible, or u contradicts
/// a commitment that the initial state fixes)

static double fixed_commitment_relaxation( const NURules & d ,
                                           const std::string & form ,
                                           const std::vector< int > & u )
{
 auto nub = new_rules_NU( d );
 generate_from_file( nub , form );
 auto U = nub->get_commitment( 0 );
 for( Index t = 0 ; t < d.T ; ++t ) {
  if( U[ t ].is_fixed() ) {
   if( ( U[ t ].get_value() > 0.5 ) != ( u[ t ] == 1 ) ) {
    delete nub;
    return( INF );
    }
   continue;
   }
  U[ t ].set_value( u[ t ] );
  U[ t ].is_fixed( true , eNoMod );
  }
 const double v = relaxation_value( nub );
 delete nub;
 return( v );
 }

/*--------------------------------------------------------------------------*/
/* The unit of the data d in the formulation of the BlockConfig file form,
 * solved by the Solver of LPCmpBSCfg-nuc.txt, i.e., the :MILPSolver and
 * NuclearUnitExtDPSolver: the :MILPSolver has to find the value dpv of the
 * dynamic program (INF if infeasible), and its schedule, written in a unit
 * of the same data in the default formulation, has to satisfy its rows
 * (i.e., the integer points of the formulation are schedules of the rules),
 * while the schedule of the dynamic program, written in the Variable of the
 * formulation, has to satisfy its rows and to cost dpv there. With a name
 * ending in "-WC" the :MILPSolver separates the rows of the unit as lazy
 * constraints [see LPCmpBSCfg-nuc-cuts.txt]. Returns false if the unit
 * cannot be generated in the formulation (the message is that of the
 * exception), true otherwise. */

static bool check_rules_form( const NURules & d , const std::string & form ,
                              double dpv , const std::string & what )
{
 const bool lazy = ( what.size() >= 3 ) &&
                   ( what.compare( what.size() - 3 , 3 , "-WC" ) == 0 );
 auto nub = new_rules_NU( d );
 try {
  if( ! generate_from_file( nub , form ) ) {
   check( false , what + ": " + form + " cannot be read" );
   delete nub;
   return( false );
   }
  }
 catch( std::logic_error & e ) {
  delete nub;
  return( false );
  }

 auto bsc = dynamic_cast< BlockSolverConfig * >( read_test_cfg(
                lazy ? "LPCmpBSCfg-nuc-cuts.txt" : "LPCmpBSCfg-nuc.txt" ) );
 for( const auto & s : bsc->get_SolverNames() )
  if( ! Solver::has_Solver( s ) ) {
   delete bsc;
   delete nub;
   return( true );
   }
 bsc->apply( nub );
 bsc->clear();
 auto slvs = nub->get_registered_solvers();
 auto milp = slvs.front();
 auto dp = slvs.back();
 SimpleConfiguration< double > tol( 1e-7 );
 // the schedule of the :MILPSolver satisfies its rows to its own
 // tolerance, an absolute one that the coefficients of the rows (powers of
 // some tens) multiply
 SimpleConfiguration< std::pair< double , int > > ltol( { 1e-4 , 0 } );

 const auto st = milp->compute();
 const double v = ( st == Solver::kOK ) ? milp->get_var_value() :
                  ( ( st == Solver::kInfeasible ) ? INF : std::nan( "" ) );
 check( close( v , dpv ) , what + ": the MILP gives " + str( v ) +
        " (status " + std::to_string( st ) + ") instead of " + str( dpv ) );
 if( st == Solver::kOK ) {
  milp->get_var_solution();
  check( nub->is_feasible( true , & ltol ) , what + ": the schedule of the "
         "MILP is not feasible for its own rows, " +
         violated_row( nub , 1e-4 ) + ", " + schedule( nub ) );
  auto twin = new_rules_NU( d );
  generate_from_file( twin , "TUBCfg-T.txt" );
  copy_schedule( nub , twin );
  check( twin->is_feasible( true , & ltol ) , what + ": the schedule of the "
         "MILP is not feasible for the default formulation, " +
         violated_row( twin , 1e-4 ) + ", " + schedule( twin ) );
  delete twin;
  }

 const auto sd = dp->compute();
 if( ( sd == Solver::kOK ) && ( dpv != INF ) ) {
  dp->get_var_solution();
  check( nub->is_feasible( true , & tol ) , what + ": the schedule of the "
         "DP is not feasible for the rows, " + violated_row( nub , 1e-7 ) +
         ", " + schedule( nub ) );
  auto obj = static_cast< FRealObjective * >( nub->get_objective() );
  obj->compute();
  check( close( obj->value() , dpv ) , what + ": the Objective values the "
         "schedule of the DP " + str( obj->value() ) + " instead of " +
         str( dpv ) );
  }

 bsc->apply( nub );
 delete bsc;
 delete nub;
 return( true );
 }

/*--------------------------------------------------------------------------*/
/// every formulation of the rules on the data d, against the DP; F7 too if
/// f7 (linear costs and small data only)

static void check_rules_forms( const NURules & d , const std::string & what ,
                               bool f7 )
{
 auto ref = new_rules_NU( d );
 generate_from_file( ref , "TUBCfg-T.txt" );
 const double dpv = rules_DP_value( ref );
 delete ref;
 check( ! std::isnan( dpv ) , what + ": the DP gives no value" );
 if( std::isnan( dpv ) )
  return;

 for( const auto & f : NU_FORMS ) {
  // the formulations by direction need the stability ramp down not to be
  // a deep decrease, else they refuse the data (F3a, F3b, F4 and all the
  // variants of F2 but F2-DF1)
  const bool f2 = ( f.first.compare( 0 , 2 , "F2" ) == 0 ) &&
                  ( f.first != "F2-DF1" );
  const bool refuse = ( d.thr >= 0 ) &&
                      NuclearRules::may_be_deep( d.mrd , d.grad ) &&
                      ( f2 || ( f.first.compare( 0 , 2 , "F3" ) == 0 ) ||
                        ( f.first == "F4" ) );
  const bool done = check_rules_form( d , f.second , dpv ,
                                      what + ", " + f.first );
  check( done != refuse , what + ", " + f.first + ": the data are " +
         ( refuse ? "accepted" : "refused" ) );
  }
 if( f7 )
  check_rules_form( d , "NUBCfg-T-F7.txt" , dpv , what + ", F7" );
 }

/*--------------------------------------------------------------------------*/
/// every formulation of the rules on the data d [see check_rules_forms()],
/// after checking that the DP finds the known optimum opt

static void check_rules_value( const NURules & d , double opt ,
                               const std::string & what )
{
 auto ref = new_rules_NU( d );
 generate_from_file( ref , "TUBCfg-T.txt" );
 const double dpv = rules_DP_value( ref );
 delete ref;
 check( close( dpv , opt ) , what + ": the DP gives " + str( dpv ) +
        " instead of " + str( opt ) );
 check_rules_forms( d , what , d.T <= 6 );
 }

/*--------------------------------------------------------------------------*/
/* The rules of NuclearUnitBlock added after the first ones, on cases whose
 * optimum is known, with every formulation against the DP:
 *
 * - a unit off before the horizon worth on at 0 and 2 only (-10 each, +20
 *   at 1 and 3), two days of two instants with a start-up each: two
 *   start-ups, -20, unless a week of the four instants allows one, -10,
 *   whether the week is given or is the default seven days;
 *
 * - the default week of seven days of one instant: a unit worth on at 0
 *   and at 7 only starts up twice with one start-up per week, -20;
 *
 * - a unit on at 50, worth a low output (cost 1 per MW, -100 per instant
 *   on), which a downward modulation of three steps of 15 brings to 5:
 *   outputs 35, 20, 5, 5, 65 - 400 = -335, plus three deep decreases (a
 *   decrease by more than 10 to below 40) of cost 5 each, -320, or one if
 *   they are counted once per modulation, -330;
 *
 * - a unit on at 50 whose output is worth 2 at instant 1 and costs 1
 *   elsewhere: a downward step at 0 and a modulation of two steps at 2, 3
 *   give 35 - 70 + 20 + 5 + 5 + 5 = 0, -600, while one modulation of
 *   three steps gives 15, -585; a cost of 20 per downward modulation makes
 *   the latter better, -565;
 *
 * - two deep decreases per day of four instants, the last three of which
 *   end with them: the unit of the third case, which cannot step at 0 and
 *   pays 100 for a start-up (else it would shut down at 0 and restart at
 *   5), steps down to 35, 20 and then 10 (a decrease of 10 is not deep),
 *   50 + 35 + 20 + 10 + 2 * 2 - 400 = -281, and not to 5 with a third deep
 *   decrease, -284; with the deep decreases counted once per modulation
 *   and no modulation, a stability ramp of 12 above the gradient makes the
 *   stable instants deep decreases: output worth 5 at 0 and costing 1
 *   elsewhere, 50, 38, 26 and then 16, -250 + 80 + 2 - 400 = -568, and not
 *   14 with a third deep decrease, -569. The last two are also checked
 *   against the enumeration of every schedule [see brute_force_rules()]. */

static double brute_force_rules( const NURules & d ,
                                 const std::vector< double > & cdn ,
                                 const std::vector< double > & cdd ,
                                 const std::vector< double > & csm );

static void check_new_rules_cases( void )
{
 NURules w;
 w.T = 4;
 w.initUD = -5;
 w.minP = 10;
 w.maxP = 50;
 w.su = w.sd = 50;
 w.mru = w.mrd = 0;
 w.lin.assign( w.T , 0 );
 w.cnst = { -10 , 20 , -10 , 20 };
 w.suc.assign( w.T , 0 );
 w.day = 2;
 w.V = 1;
 check_rules_value( w , -20 , "new rules, a start-up per day" );
 w.W = 1;
 w.week = 4;
 check_rules_value( w , -10 , "new rules, a start-up per week of 4" );
 w.week = 0;
 check_rules_value( w , -10 , "new rules, a start-up per default week" );

 NURules k = w;
 k.T = 9;
 k.day = 1;
 k.V = -1;
 k.W = 1;
 k.week = 0;
 k.cnst = { -10 , 20 , 20 , 20 , 20 , 20 , 20 , -10 , 20 };
 k.lin.assign( k.T , 0 );
 k.suc.assign( k.T , 0 );
 check_rules_value( k , -20 , "new rules, two default weeks" );

 NURules q;
 q.T = 4;
 q.initP = 50;
 q.minP = 5;
 q.maxP = 50;
 q.ru = q.rd = 15;
 q.su = q.sd = 50;
 q.mru = q.mrd = 0;
 q.L = 3;
 q.modT = 2;
 q.initMod = 2;
 q.thr = 40;
 q.grad = 10;
 q.dcost = 5;
 q.lin.assign( q.T , 1 );
 q.cnst.assign( q.T , -100 );
 check_rules_value( q , -320 , "new rules, deep decreases at each step" );
 q.once = 1;
 check_rules_value( q , -330 , "new rules, deep decreases once" );

 NURules m = q;
 m.T = 6;
 m.thr = -1;
 m.once = 0;
 m.lin = { 1 , -2 , 1 , 1 , 1 , 1 };
 m.cnst.assign( m.T , -100 );
 check_rules_value( m , -600 , "new rules, no cost per modulation" );
 m.scost = 20;
 check_rules_value( m , -565 , "new rules, a cost per modulation" );

 NURules a = q;
 a.once = 0;
 a.initMod = 1;
 a.dcost = 2;
 a.day = 4;
 a.A = 2;
 a.suc.assign( a.T , 100 );
 const std::vector< double > zero( a.T , 0 );
 double bf = brute_force_rules( a , zero , std::vector< double >( a.T , 2 ) ,
                                zero );
 check( close( bf , -281 ) , "new rules, two deep decreases per day: the "
        "enumeration gives " + str( bf ) );
 check_rules_value( a , -281 , "new rules, two deep decreases per day" );
 a.once = 1;
 a.C = 0;
 a.L = 2;
 a.mru = a.mrd = 12;
 a.dcost = 1;
 a.lin = { -5 , 1 , 1 , 1 };
 bf = brute_force_rules( a , zero , std::vector< double >( a.T , 1 ) ,
                         zero );
 check( close( bf , -568 ) , "new rules, two stable deep decreases per "
        "day: the enumeration gives " + str( bf ) );
 check_rules_value( a , -568 ,
                    "new rules, two stable deep decreases per day" );
 }

/*--------------------------------------------------------------------------*/
/* Every formulation of the operating rules (F0, F1, F1T, F2 and its
 * variants, F3a, F3b, F4, F5, F6 and, on the smallest data, F7) against
 * NuclearUnitExtDPSolver: the :MILPSolver has to find the optimum of the
 * dynamic program, its schedule has to be one of the rules (it satisfies the
 * rows of the default formulation) and the schedule of the dynamic program
 * has to satisfy the rows of the formulation [see check_rules_form()].
 * First the cases at the edges of the rules: a unit on and one off before
 * the horizon, the initial power on a breakpoint of the bands, a deep
 * decrease at instant 0, a modulation that the end of the horizon cuts, an
 * instant of availability 0, no stability ramp given and the daily limits
 * all binding; then random data, all of them integer with linear costs, so
 * that F7 describes the convex hull and has the optimum. */

static void test_nuclear_forms_DP( void )
{
 NURules a;
 a.T = 6;
 a.L = 3;
 a.modT = 3;
 a.initMod = 3;
 a.mru = a.mrd = 1;
 a.lin = { 2 , -2 , 3 , -1 , 2 , -3 };
 a.cnst.assign( a.T , -60 );
 check_rules_forms( a , "forms, on before" , true );

 NURules b = a;           // off before, a stability after the start-up
 b.initUD = -2;           // longer than the minimum up time
 b.minUp = 2;
 b.Bv = 4;
 b.suc.assign( b.T , 5 );
 b.lin = { 3 , -3 , -2 , 2 , -3 , 1 };
 check_rules_forms( b , "forms, off before, Bv > minUp" , true );
 b.Bv = 2;
 check_rules_forms( b , "forms, off before, Bv <= minUp" , true );

 NURules o = b;           // off before with the bands: the band of a
 o.bands = { 25 , 40 };   // start-up is free, that of a shut-down is left
 o.Bv = 1;
 o.minUp = 1;
 o.minDown = 1;
 o.lin = { -3 , 3 , 3 , -3 , -3 , 2 };
 o.cnst = { -60 , -60 , 30 , 30 , -60 , -60 };
 check_rules_forms( o , "forms, bands, off before" , true );

 NURules c = a;           // the initial power on a breakpoint
 c.bands = { 25 , 40 };
 c.initP = 25;
 c.L = 2;
 c.lin = { 2 , 2 , -3 , -3 , 1 , -2 };
 check_rules_forms( c , "forms, bands, initial power on a breakpoint" ,
                    true );
 c.initP = 40;
 c.lin = { -2 , -2 , 3 , 3 , -1 , 2 };
 check_rules_forms( c , "forms, bands, initial power on the upper one" ,
                    true );

 NURules e = a;           // a deep decrease at instant 0
 e.initP = 40;
 e.rd = 15;
 e.thr = 30;
 e.grad = 8;
 e.dcost = 1;
 e.downc = 1;
 e.lin = { 5 , 4 , -1 , -1 , 1 , -2 };
 check_rules_forms( e , "forms, deep decrease at 0" , true );

 NURules h = a;           // a modulation cut by the end of the horizon
 h.T = 4;
 h.L = 4;
 h.modT = 2;
 h.initMod = 2;
 h.ru = h.rd = 5;
 h.lin = { 1 , 1 , -3 , -5 };
 check_rules_forms( h , "forms, modulation cut by the horizon" , true );
 h.lin = { -1 , -1 , 3 , 5 };
 check_rules_forms( h , "forms, downward modulation cut by the horizon" ,
                    true );

 NURules v = a;           // availability 0 at an instant
 v.av = { 1 , 1 , 0 , 1 , 1 , 1 };
 v.su = v.sd = -1;
 check_rules_forms( v , "forms, availability 0 at 2" , true );

 NURules n = a;           // no stability ramp given
 n.mru = n.mrd = -1;
 check_rules_forms( n , "forms, no stability ramp" , true );

 NURules y = a;           // the daily limits, all binding
 y.day = 3;
 y.C = 1;
 y.V = 1;
 y.A = 1;
 y.thr = 35;
 y.grad = 4;
 y.minUp = y.minDown = 1;
 y.lin = { 3 , -3 , 3 , -3 , 3 , -3 };
 y.cnst = { -20 , 30 , -20 , 30 , -20 , 30 };
 check_rules_forms( y , "forms, daily limits" , true );

 // the rules of the weeks, of the cost of a downward modulation and of the
 // deep decreases counted once per modulation, on cases whose optimum is
 // known [see check_rules_value()]
 check_new_rules_cases();

 // the new rules with the bands, and with the unit off before the horizon
 NURules cb = c;          // bands, deep decreases once, a cost per modulation
 cb.initP = 40;
 cb.rd = 15;
 cb.thr = 30;
 cb.grad = 8;
 cb.dcost = 2;
 cb.downc = 1;
 cb.scost = 2;
 cb.once = 1;
 cb.lin = { 3 , 3 , -1 , 2 , 2 , -2 };
 check_rules_forms( cb , "forms, bands with the new rules" , true );
 NURules ob = o;          // off before, bands, a start-up per week of a day
 ob.rd = 15;
 ob.thr = 30;
 ob.grad = 8;
 ob.dcost = 2;
 ob.scost = 1;
 ob.once = 1;
 ob.L = 2;
 ob.day = 3;
 ob.W = 1;
 check_rules_forms( ob , "forms, off before, bands, the new rules" , true );

 // the stability ramp down larger than the deep gradient: the
 // formulations by direction refuse the data, the others solve them
 NURules g = e;
 g.mrd = 9;
 check_rules_forms( g , "forms, stability ramp beyond the deep gradient" ,
                    false );
 // beyond it by less than the tolerance of the rules, as after a round
 // trip through a file: the stable steps are not deep decreases, for the
 // DP and for every formulation
 g.mrd = g.grad + 1e-12;
 check_rules_forms( g , "forms, stability ramp at the deep gradient within "
                    "the tolerance" , false );

 for( int i = 0 ; i < 40 ; ++i ) {
  const auto d = random_rules( i , false );
  check_rules_forms( d , "forms, random " + std::to_string( i ) + " (" +
                     describe( d ) + ")" , d.T <= 5 );
  }
 }

/*--------------------------------------------------------------------------*/
/* The stability after a start-up longer than the minimum up time,
 * tau^v = 3 with tau^+ = tau^- = 1, of a unit off before the horizon: the
 * point u = ( 0 , 1/2 , 1 , 0 ), v_1 = v_2 = 1/2, m_2 = 1/2 satisfies the
 * rows m_t + v_h <= 1 of single instants, and violates the default row
 * (39') m_2 + w_0 <= u_{-1} = 0 [see NuclearUnitBlock]; with tau^v = 5,
 * u = ( 0 , 0 , 1/2 , 1 , 1 ), v_2 = v_3 = m_4 = 1/2 violates
 * m_4 + w_0 <= u_{-1}, while it satisfies the cliques of a tiling of the
 * windows of the start-ups by tau^+ + tau^- instants from t = 4. Then the
 * coupled rows of the stability after a modulation with B = 2 > tau^- = 1
 * [see CoupledStab], whose window of the ends is cut to tau^-: a unit that
 * steps up at 0 (a modulation that ends there), shuts down at 1 and starts
 * up again at 2 is optimal, -1400, in every formulation. */

static void test_nuclear_startup_stability_rows( void )
{
 // the point ( u , v , m ) on the unit d: the default rows cut it, those of
 // single instants do not
 auto cut = [ & ]( const NURules & d , const std::vector< double > & uu ,
                   const std::vector< double > & vv ,
                   const std::vector< double > & mm ,
                   const std::string & what ) {
  for( const std::string form : { "NUBCfg-T-F2.txt" ,
                                  "NUBCfg-T-F2-SS.txt" } ) {
   auto nub = new_rules_NU( d );
   generate_from_file( nub , form );
   nub->for_each_variable_group( [ & ]( const BaseGroup & g ) {
    g.for_each( [ & ]( Variable & v ) {
     if( auto cv = dynamic_cast< ColVariable * >( & v ) )
      cv->set_value( 0 );
     } );
    } );
   auto u = nub->get_commitment( 0 );
   auto v = nub->get_start_up();
   auto m = nub->get_modulation();
   for( Index t = 0 ; t < d.T ; ++t ) {
    u[ t ].set_value( uu[ t ] );
    v[ t ].set_value( vv[ t ] );
    m[ t ].set_value( mm[ t ] );
    }
   Index viol = 0;
   nub->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
    if( g.get_name() != "StartUpTurnOn_Nuclear" )
     return;
    g.for_each( [ & ]( Constraint & c ) {
     if( auto rc = dynamic_cast< RowConstraint * >( & c ) ) {
      rc->compute();
      if( rc->abs_viol() > 1e-9 )
       ++viol;
      }
     } );
    } );
   const bool single = ( form == "NUBCfg-T-F2-SS.txt" );
   check( ( viol > 0 ) != single , what + ", " + form + ": " +
          std::to_string( viol ) + " rows violated by the fractional "
          "point" );
   delete nub;
   }
  };

 NURules d;
 d.T = 4;
 d.initUD = -1;
 d.Bv = 3;
 cut( d , { 0 , 0.5 , 1 , 0 } , { 0 , 0.5 , 0.5 , 0 } , { 0 , 0 , 0.5 , 0 } ,
      "stability after a start-up" );
 d.T = 5;
 d.Bv = 5;
 cut( d , { 0 , 0 , 0.5 , 1 , 1 } , { 0 , 0 , 0.5 , 0.5 , 0 } ,
      { 0 , 0 , 0 , 0 , 0.5 } , "stability after a start-up, a sliding "
      "clique" );

 NURules c;
 c.T = 3;
 c.initP = 30;
 c.initUD = 5;
 c.modT = 3;
 c.initMod = 3;
 c.mru = c.mrd = 0;
 c.su = c.sd = 50;
 c.lin = { -10 , 0 , 0 };
 c.cnst = { 0 , 1000 , -1000 };
 check_rules_value( c , -1400 , "coupled stability, B > tau^-" );
 }

/*--------------------------------------------------------------------------*/
/* The chain of the continuous relaxations of the formulations, under the
 * basic rules (no band, no deep decrease) and for random linear costs: the
 * relaxation of F2 is at least as tight as those of F1 and F1T, those of
 * F3a and F4 are the same as that of F2, that of F5 is at least as tight as
 * that of F4 and that of F6 as that of F5, and F1T is at least as tight as
 * F1 when the stability ramps are 0; none is above the optimum of the
 * dynamic program, and that of F7, where it is built, is the optimum.
 * With T <= 6 the relaxation of F8 (F2-DP-RU) is also compared with the
 * minimum over all the commitments of the relaxation of F2 at a fixed
 * commitment: equal under the assumptions of Theorem F8 (no daily limit,
 * tau^- + max{ B^v , 1 } >= B), not above it otherwise; and F2 at the
 * optimal commitment is not above the optimum. */

static void test_nuclear_forms_LP_chain( void )
{
 std::vector< std::string > forms = { "F1" , "F1T" , "F2" , "F2-RR" ,
                                      "F3a" , "F4" , "F5" , "F6" ,
                                      "F2-DP" , "F2-SU" , "F2-SUSD" ,
                                      "F2-DP-RU" , "F2-SU-RU" , "F2-SD-RU" ,
                                      "F2-SUSD-RU" , "F2-DP-RC" ,
                                      "F2-SUSD-RC" , "F2-CS" , "F2-CB" ,
                                      "F2A" , "JZ" , "F0" };
 // the cases compared, those in which F7 is built, and those in which a
 // relaxation is strictly tighter than the one it is compared with (printed
 // with --stats)
 int compared = 0 , built7 = 0;
 std::map< std::string , int > strict;
 // the cases of Theorem F8 (no daily limit, tau^- + max{ B^v , 1 } >= B)
 // and the others, the latter with F8 strictly below the minimum over the
 // commitments of F2 at a fixed commitment; the cases without daily limits
 // and those in which F2 at the optimal commitment is below the optimum;
 // the cases in which F2 has a gap, and the share of it that the copies on
 // the runs close
 int f8_thm = 0 , f8_other = 0 , f8_below = 0 , fix_cases = 0 , fix_gap = 0;
 int gap_cases = 0;
 std::map< std::string , double > closed;
 // the gap of the relaxation of each formulation from the optimum,
 // relative to | optimum |, summed over the cases compared
 std::map< std::string , double > rgap;
 for( int i = 0 ; i < 40 ; ++i ) {
  auto d = random_rules( 1000 + i , true );
  const auto what = "LP chain, random " + std::to_string( i ) + " (" +
                    describe( d ) + ")";
  auto ref = new_rules_NU( d );
  generate_from_file( ref , "TUBCfg-T.txt" );
  const double opt = rules_DP_value( ref );
  delete ref;
  if( std::isnan( opt ) || ( opt == INF ) )
   continue;

  std::map< std::string , double > lp;
  for( const auto & f : NU_FORMS ) {
   if( std::find( forms.begin() , forms.end() , f.first ) == forms.end() )
    continue;
   auto nub = new_rules_NU( d );
   generate_from_file( nub , f.second );
   lp[ f.first ] = relaxation_value( nub );
   delete nub;
   }
  if( std::isnan( lp[ "F1" ] ) )
   return;  // no :MILPSolver of LPRelaxBSCfg.txt in the build

  const double tol = 1e-6 * std::max( 1.0 , std::abs( opt ) );
  auto le = [ & ]( const std::string & a , const std::string & b ) {
   check( lp[ a ] <= lp[ b ] + tol , what + ": the relaxation of " + a +
          " (" + str( lp[ a ] ) + ") is tighter than that of " + b + " (" +
          str( lp[ b ] ) + ")" );
   if( lp[ a ] < lp[ b ] - tol )
    ++strict[ b + " > " + a ];
   };
  ++compared;
  auto eq = [ & ]( const std::string & a , const std::string & b ) {
   check( std::abs( lp[ a ] - lp[ b ] ) <= tol , what + ": the relaxations "
          "of " + a + " and " + b + " differ (" + str( lp[ a ] ) + ", " +
          str( lp[ b ] ) + ")" );
   };
  le( "F1" , "F2" );
  le( "F1T" , "F2" );
  le( "F2" , "F2-RR" );
  eq( "F3a" , "F2" );
  eq( "F4" , "F2" );
  le( "F4" , "F5" );
  le( "F5" , "F6" );
  if( ( d.mru <= 0 ) && ( d.mrd <= 0 ) )
   le( "F1" , "F1T" );
  // the copies of F2 on the runs: each tightens its own base, the per-run
  // copies (whose relaxation is that of F2 at a fixed commitment,
  // convexified) every compact base and those of start-ups and shut-downs,
  // the caps of the runs by the reach of the rules their base
  for( const std::string x : { "DP" , "SU" , "SUSD" } )
   le( "F2-" + x , "F2-" + x + "-RU" );
  le( "F2" , "F2-DP-RU" );
  le( "F2-SU-RU" , "F2-SUSD-RU" );
  le( "F2-SD-RU" , "F2-SUSD-RU" );
  le( "F2-SUSD-RU" , "F2-DP-RU" );
  le( "F2-DP" , "F2-DP-RC" );
  le( "F2-SUSD" , "F2-SUSD-RC" );
  // the coupled rows of the stability and the automaton of the modulations
  // tighten F2, the continuous starts and ends do not change it, and JZ is
  // compared with F0 and F2 by counting only
  le( "F2" , "F2-CS" );
  le( "F2" , "F2A" );
  eq( "F2-CB" , "F2" );
  for( const std::string x : { "F0" , "F2" } ) {
   if( lp[ "JZ" ] > lp[ x ] + tol )
    ++strict[ "JZ > " + x ];
   if( lp[ x ] > lp[ "JZ" ] + tol )
    ++strict[ x + " > JZ" ];
   }
  for( const auto & f : forms )
   rgap[ f ] += ( opt - lp[ f ] ) / std::max( 1.0 , std::abs( opt ) );
  // the label graph and the copies on the runs are not comparable in
  // general: the two directions are only counted
  if( lp[ "F6" ] > lp[ "F2-DP-RU" ] + tol )
   ++strict[ "F6 > F2-DP-RU" ];
  if( lp[ "F2-DP-RU" ] > lp[ "F6" ] + tol )
   ++strict[ "F2-DP-RU > F6" ];
  for( const auto & f : forms )
   check( lp[ f ] <= opt + tol , what + ": the relaxation of " + f + " (" +
          str( lp[ f ] ) + ") is above the optimum " + str( opt ) );

  if( d.T <= 5 ) {
   auto nub = new_rules_NU( d );
   bool built = true;
   try {
    generate_from_file( nub , "NUBCfg-T-F7.txt" );
    }
   catch( std::logic_error & ) {
    built = false;
    }
   if( built ) {
    ++built7;
    const double v = relaxation_value( nub );
    check( std::abs( v - opt ) <= tol , what + ": the relaxation of F7 is " +
           str( v ) + " instead of the optimum " + str( opt ) );
    }
   delete nub;
   }

  // the share of the gap of F2 that the copies on the runs close
  if( opt - lp[ "F2" ] > tol ) {
   ++gap_cases;
   for( const std::string x : { "DP-RU" , "SU-RU" , "SD-RU" , "SUSD-RU" ,
                                "CS" } )
    closed[ x ] += ( lp[ "F2-" + x ] - lp[ "F2" ] ) / ( opt - lp[ "F2" ] );
   closed[ "A" ] += ( lp[ "F2A" ] - lp[ "F2" ] ) / ( opt - lp[ "F2" ] );
   }

  // Theorem F8: the relaxation of the copies on the runs of the DP
  // formulation against the minimum over all the commitments of the
  // relaxation of F2 at a fixed commitment, by enumeration
  if( d.T <= 6 ) {
   const bool daily = ( d.C >= 0 ) || ( d.V >= 0 ) || ( d.A >= 0 );
   const int B = int( d.modT ) - 1;
   const bool thm = ( ! daily ) &&
                    ( int( d.minDown ) + std::max( int( d.Bv ) , 1 ) >= B );
   double mn = INF;
   std::vector< int > u( d.T );
   for( unsigned c = 0 ; c < ( 1u << d.T ) ; ++c ) {
    for( Index t = 0 ; t < d.T ; ++t )
     u[ t ] = ( c >> t ) & 1;
    mn = std::min( mn , fixed_commitment_relaxation( d , "NUBCfg-T-F2.txt" ,
                                                     u ) );
    }
   const double f8 = lp[ "F2-DP-RU" ];
   if( thm ) {
    ++f8_thm;
    check( std::abs( f8 - mn ) <= tol , what + ": the relaxation of F8 (" +
           str( f8 ) + ") is not the minimum over the commitments of that "
           "of F2 at a fixed commitment (" + str( mn ) + ")" );
    }
   else {
    ++f8_other;
    check( f8 <= mn + tol , what + ": the relaxation of F8 (" + str( f8 ) +
           ") is above the minimum over the commitments of that of F2 at a "
           "fixed commitment (" + str( mn ) + ")" );
    if( f8 < mn - tol )
     ++f8_below;
    }

   // F2 at the optimal commitment, without the daily limits
   if( ! daily ) {
    const auto uo = rules_DP_commitment( d );
    if( uo.size() == d.T ) {
     ++fix_cases;
     const double v = fixed_commitment_relaxation( d , "NUBCfg-T-F2.txt" ,
                                                   uo );
     check( v <= opt + tol , what + ": the relaxation of F2 at the optimal "
            "commitment (" + str( v ) + ") is above the optimum " +
            str( opt ) );
     if( v < opt - tol )
      ++fix_gap;
     }
    }
   }
  }
 if( ! milp_solver().empty() )
  check( ( compared > 10 ) && ( built7 > 0 ) , "LP chain: only " +
         std::to_string( compared ) + " cases compared, F7 built in " +
         std::to_string( built7 ) );
 if( print_stats ) {
  std::cout << "LP chain: " << compared << " cases, F7 built in " << built7
            << "; strictly tighter:";
  for( const auto & kv : strict )
   std::cout << " " << kv.first << " " << kv.second;
  std::cout << std::endl;
  std::cout << "LP chain: F8 = min over the commitments on " << f8_thm
            << " cases of Theorem F8; strictly below on " << f8_below
            << " of the other " << f8_other << "; F2 at the optimal "
            << "commitment below the optimum on " << fix_gap << " of "
            << fix_cases << " without daily limits; share of the gap of F2 "
            << "closed on " << gap_cases << " cases:";
  for( const auto & kv : closed )
   std::cout << " " << kv.first << " " << ( gap_cases ? kv.second / gap_cases
                                                       : 0.0 );
  std::cout << std::endl;
  std::cout << "LP chain: mean gap from the optimum relative to |optimum|:";
  for( const auto & kv : rgap )
   std::cout << " " << kv.first << " " << ( compared ? kv.second / compared
                                                     : 0.0 );
  std::cout << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/* The perspective cuts on the bands (BandPersp): on random data with the
 * bands and a quadratic cost, the schedule of the dynamic program satisfies
 * the rows of the T formulation with the Perspective Cuts, F2 and the cuts on
 * the bands (with z_t = p_t^2 / u_t, see ThermalUnitBlock::set_solution()),
 * and the continuous relaxation with the cuts on the bands is at least as
 * tight as the one without them and not above the optimum of the dynamic
 * program, which the cuts of both underestimate; both relaxations have the
 * Perspective Cuts separated until none is violated [see
 * LPRelaxBSCfg-cuts.txt], so that the cuts on the bands are compared with
 * the whole perspective reformulation of the thermal part. */

static void test_nuclear_band_persp( void )
{
 int compared = 0 , tighter = 0;
 std::vector< double > share;   // the share of the gap closed, if any
 for( int i = 0 ; i < 20 ; ++i ) {
  auto d = random_rules( 2000 + i , true );
  d.bands = { double( rnd( 18 , 25 ) ) , double( rnd( 32 , 40 ) ) };
  d.quad.assign( d.T , 0 );
  for( Index t = 0 ; t < d.T ; ++t )
   d.quad[ t ] = 0.01 * rnd( 2 , 20 );
  const auto what = "band perspective, random " + std::to_string( i ) +
                    " (" + describe( d ) + ")";
  auto ref = new_rules_NU( d );
  generate_from_file( ref , "TUBCfg-T.txt" );
  const double opt = rules_DP_value( ref );
  delete ref;
  if( std::isnan( opt ) || ( opt == INF ) )
   continue;

  // the schedule of the dynamic program satisfies the cuts on the bands
  auto nub = new_rules_NU( d );
  generate_from_file( nub , "NUBCfg-T-PC-F2-BP.txt" );
  auto dp = Solver::new_Solver( "NuclearUnitExtDPSolver" );
  nub->register_Solver( dp );
  if( dp->compute() == Solver::kOK ) {
   dp->get_var_solution();
   SimpleConfiguration< double > tol( 1e-7 );
   check( nub->is_feasible( true , & tol ) , what + ": the schedule of the "
          "DP is not feasible, " + violated_row( nub , 1e-7 ) );
   }
  nub->unregister_Solver( dp , true );
  const double vb = relaxation_value( nub , "LPRelaxBSCfg-cuts.txt" );
  delete nub;

  nub = new_rules_NU( d );
  generate_from_file( nub , "NUBCfg-T-PC-F2.txt" );
  const double v = relaxation_value( nub , "LPRelaxBSCfg-cuts.txt" );
  delete nub;
  if( std::isnan( v ) || std::isnan( vb ) )
   return;  // no :MILPSolver of LPRelaxBSCfg.txt in the build

  const double tol = 1e-6 * std::max( 1.0 , std::abs( opt ) );
  ++compared;
  check( v <= vb + tol , what + ": the relaxation with the cuts on the "
         "bands (" + str( vb ) + ") is weaker than the one without (" +
         str( v ) + ")" );
  check( vb <= opt + tol , what + ": the relaxation with the cuts on the "
         "bands (" + str( vb ) + ") is above the optimum " + str( opt ) );
  if( vb > v + tol )
   ++tighter;
  if( opt - v > tol )
   share.push_back( ( vb - v ) / ( opt - v ) );
  }
 if( print_stats ) {
  std::sort( share.begin() , share.end() );
  std::cout << "band perspective: " << compared << " cases, tighter in "
            << tighter << "; median share of the gap closed on the "
            << share.size() << " with a gap "
            << ( share.empty() ? 0.0 : share[ share.size() / 2 ] )
            << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/* The perspective cuts on the cases of the move (CasePersp): on random data
 * with the deep decreases and a quadratic cost, the schedule of the dynamic
 * program satisfies the rows of the T formulation with the Perspective Cuts,
 * F2 and the cuts on the cases, and the continuous relaxation with them is
 * at least as tight as the one without them and not above the optimum, both
 * with the Perspective Cuts separated until none is violated [see
 * LPRelaxBSCfg-cuts.txt]. */

static void test_nuclear_case_persp( void )
{
 int compared = 0 , tighter = 0;
 std::vector< double > share;   // the share of the gap closed, if any
 for( int i = 0 ; i < 20 ; ++i ) {
  auto d = random_rules( 3000 + i , true );
  d.thr = rnd( 15 , 40 );
  d.grad = rnd( std::max( int( d.mrd ) , 1 ) , int( d.rd ) + 2 );
  d.dcost = rnd( 0 , 5 );
  d.quad.assign( d.T , 0 );
  for( Index t = 0 ; t < d.T ; ++t )
   d.quad[ t ] = 0.01 * rnd( 2 , 20 );
  const auto what = "case perspective, random " + std::to_string( i ) +
                    " (" + describe( d ) + ")";
  auto ref = new_rules_NU( d );
  generate_from_file( ref , "TUBCfg-T.txt" );
  const double opt = rules_DP_value( ref );
  delete ref;
  if( std::isnan( opt ) || ( opt == INF ) )
   continue;

  auto nub = new_rules_NU( d );
  generate_from_file( nub , "NUBCfg-T-PC-F2-CP.txt" );
  auto dp = Solver::new_Solver( "NuclearUnitExtDPSolver" );
  nub->register_Solver( dp );
  if( dp->compute() == Solver::kOK ) {
   dp->get_var_solution();
   SimpleConfiguration< double > tol( 1e-7 );
   check( nub->is_feasible( true , & tol ) , what + ": the schedule of the "
          "DP is not feasible, " + violated_row( nub , 1e-7 ) );
   }
  nub->unregister_Solver( dp , true );
  const double vc = relaxation_value( nub , "LPRelaxBSCfg-cuts.txt" );
  delete nub;

  nub = new_rules_NU( d );
  generate_from_file( nub , "NUBCfg-T-PC-F2.txt" );
  const double v = relaxation_value( nub , "LPRelaxBSCfg-cuts.txt" );
  delete nub;
  if( std::isnan( v ) || std::isnan( vc ) )
   return;  // no :MILPSolver of LPRelaxBSCfg.txt in the build

  const double tol = 1e-6 * std::max( 1.0 , std::abs( opt ) );
  ++compared;
  check( v <= vc + tol , what + ": the relaxation with the cuts on the "
         "cases (" + str( vc ) + ") is weaker than the one without (" +
         str( v ) + ")" );
  check( vc <= opt + tol , what + ": the relaxation with the cuts on the "
         "cases (" + str( vc ) + ") is above the optimum " + str( opt ) );
  if( vc > v + tol )
   ++tighter;
  if( opt - v > tol )
   share.push_back( ( vc - v ) / ( opt - v ) );
  }
 if( print_stats ) {
  std::sort( share.begin() , share.end() );
  std::cout << "case perspective: " << compared << " cases, tighter in "
            << tighter << "; median share of the gap closed on the "
            << share.size() << " with a gap "
            << ( share.empty() ? 0.0 : share[ share.size() / 2 ] )
            << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/* The move of F2 is locally ideal: over a single instant, with the case
 * indicators fixed to the fractional point kappa (stable 1/4, last upward
 * step 1/2, last downward step 1/4), the continuous relaxation lets the
 * move be any point of the interval sum_k kappa_k I_k, i.e., [ -5.75 ,
 * 10.5 ] with the stability ramps 2 (up) and 3 (down) and the full ramps
 * 20, so that the output from 30 is between 24.25 and 40.5; this holds in
 * F3a and F4 as well, which have the same relaxation. */

static void test_nuclear_forms_local_hull( void )
{
 for( const std::string form : { "NUBCfg-T-F2.txt" , "NUBCfg-T-F3a.txt" ,
                                 "NUBCfg-T-F4.txt" } )
  for( double sign : { 1.0 , -1.0 } ) {
   NURules d;
   d.T = 1;
   d.ru = d.rd = 20;
   d.su = d.sd = 50;
   d.L = 2;
   d.mru = 2;
   d.mrd = 3;
   d.lin = { sign };
   auto nub = new_rules_NU( d );
   generate_from_file( nub , form );
   auto fix = [ & ]( ColVariable * x , double val ) {
    if( ! x ) {
     check( false , "local hull, " + form + ": a Variable is missing" );
     return;
     }
    x->set_value( val );
    x->is_fixed( true , eNoMod );
    };
   fix( nub->get_commitment( 0 ) , 1 );
   fix( nub->get_modulation() , 0.75 );
   fix( nub->get_modulation_down() , 0.25 );
   if( form == "NUBCfg-T-F4.txt" ) {
    // the runs of one step: up, down, each ending, and the cut ones
    auto z = nub->get_static_variable_v< ColVariable >( "run_nuclear" );
    if( z && ( z->size() == 4 ) ) {   // ( up , k 1 ) , ( up , cut ) ,
     fix( & ( *z )[ 0 ] , 0.5 );      // ( down , k 1 ) , ( down , cut )
     fix( & ( *z )[ 1 ] , 0 );
     fix( & ( *z )[ 2 ] , 0.25 );
     fix( & ( *z )[ 3 ] , 0 );
     }
    else
     check( false , "local hull, F4: not the four runs of one step" );
    }
   else {
    auto fu = nub->get_static_variable_v< ColVariable >( "m_end_up_nuclear" );
    auto fd = nub->get_static_variable_v< ColVariable >( "m_end_dn_nuclear" );
    fix( fu ? & fu->front() : nullptr , 0.5 );
    fix( fd ? & fd->front() : nullptr , 0.25 );
    }
   const double v = relaxation_value( nub );
   const double expected = ( sign > 0 ) ? 24.25 : - 40.5;
   if( ! std::isnan( v ) )
    check( close( v , expected ) , "local hull, " + form + ": the output "
           "is " + str( sign * v ) + " instead of " + str( sign * expected ) );
   delete nub;
   }
 }

/*--------------------------------------------------------------------------*/
/* A negative cost of the operating rules is refused by the three setters
 * (Range and Subset), with std::logic_error and nothing changed, as in the
 * data that are loaded, while a negative coefficient of the Objective, as
 * the prices of a decomposition make it, is folded into the cost [see
 * NuclearUnitBlock::check_rule_costs()]. A unit loaded without one of the
 * costs refuses a nonzero value of it in the same way, and takes values all
 * 0 without changing anything. */

static void test_nuclear_rule_costs_negative( void )
{
 NURules d;
 d.T = 4;
 d.L = 2;
 d.thr = 25;
 d.downc = 1;
 d.dcost = 2;
 d.scost = 3;
 d.lin.assign( d.T , 1 );
 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );

 const std::vector< double > neg = { -1 };
 using Setter = void ( NuclearUnitBlock::* )( Block::MF_dbl_sp , Range ,
                                              ModParam , ModParam );
 using SSetter = void ( NuclearUnitBlock::* )( Block::MF_dbl_sp , Subset && ,
                                               bool , ModParam , ModParam );
 const Setter r0 = & NuclearUnitBlock::set_down_modulation_costs;
 const Setter r1 = & NuclearUnitBlock::set_deep_decrease_costs;
 const Setter r2 = & NuclearUnitBlock::set_down_modulation_start_costs;
 const SSetter s0 = & NuclearUnitBlock::set_down_modulation_costs;
 const SSetter s1 = & NuclearUnitBlock::set_deep_decrease_costs;
 const SSetter s2 = & NuclearUnitBlock::set_down_modulation_start_costs;
 const std::vector< std::tuple< std::string , Setter , SSetter ,
                    const std::vector< double > * > > setters = {
  { "set_down_modulation_costs" , r0 , s0 ,
    & nub->get_down_modulation_cost() } ,
  { "set_deep_decrease_costs" , r1 , s1 , & nub->get_deep_decrease_cost() } ,
  { "set_down_modulation_start_costs" , r2 , s2 ,
    & nub->get_down_modulation_start_cost() } };

 for( const auto & [ name , rs , ss , cost ] : setters ) {
  const auto before = *cost;
  auto refused = [ & ]( const std::function< void( void ) > & f ) {
   try {
    f();
    }
   catch( std::logic_error & e ) {
    return( std::string( e.what() ).find( "NuclearUnitBlock::" + name +
                                          ": " ) == 0 );
    }
   return( false );
   };
  check( refused( [ & ]() {
          ( nub->*rs )( Block::MF_dbl_sp( neg ) , Range( 1 , 2 ) , eNoBlck ,
                        eNoBlck ); } ) ,
         "negative rule costs: " + name + " on a Range" );
  check( refused( [ & ]() {
          ( nub->*ss )( Block::MF_dbl_sp( neg ) , Subset{ 2 } , true ,
                        eNoBlck , eNoBlck ); } ) ,
         "negative rule costs: " + name + " on a Subset" );
  // also when the caller changes the abstract representation itself
  check( refused( [ & ]() {
          ( nub->*rs )( Block::MF_dbl_sp( neg ) , Range( 1 , 2 ) , eModBlck ,
                        eDryRun ); } ) ,
         "negative rule costs: " + name + " on a Range under eDryRun" );
  check( refused( [ & ]() {
          ( nub->*ss )( Block::MF_dbl_sp( neg ) , Subset{ 2 } , true ,
                        eModBlck , eDryRun ); } ) ,
         "negative rule costs: " + name + " on a Subset under eDryRun" );
  check( *cost == before , "negative rule costs: " + name +
         " changes the costs" );
  }

 // a unit with no cost of the deep decreases
 {
  auto e = d;
  e.dcost = 0;
  auto nu0 = new_rules_NU( e );
  generate_from_file( nu0 , "TUBCfg-T.txt" );
  bool thrown = false;
  try {
   nu0->set_deep_decrease_costs( Block::MF_dbl_sp(
                                  std::vector< double >{ 2 } ) ,
                                 Range( 1 , 2 ) );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  bool zero = true;
  try {
   nu0->set_deep_decrease_costs( Block::MF_dbl_sp(
                                  std::vector< double >{ 0 , 0 } ) ,
                                 Subset{ 0 , 3 } , true );
   }
  catch( std::exception & ) {
   zero = false;
   }
  check( thrown && zero && nu0->get_deep_decrease_cost().empty() ,
         "rule costs: a unit without the cost of the deep decreases " +
         std::string( thrown ? "" : "takes a nonzero one" ) +
         ( zero ? "" : "refuses zero ones" ) );
  delete nu0;
  }

 // through the Objective, whose coefficient a decomposition may make
 // negative: the coefficient of s^-_1 is folded into the cost as it is
 auto of = static_cast< DQuadFunction * >(
           static_cast< FRealObjective * >( nub->get_objective() )->
                                                           get_function() );
 bool thrown = false;
 try {
  DQuadFunction::Vec_FunctionValue c = { -1 };
  Subset nms = { Index( of->is_active( nub->get_modulation_start_down() +
                                       1 ) ) };
  of->modify_linear_coefficients( std::move( c ) , std::move( nms ) ,
                                  true );
  }
 catch( std::exception & ) {
  thrown = true;
  }
 check( ( ! thrown ) && ( nub->get_down_modulation_start_cost()[ 1 ] == -1 ) ,
        "negative rule costs: the Objective does not fold a negative one" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The optimum of the unit of the data d over the integer outputs, with the
 * costs of the rules cdn (a downward step), cdd (a deep decrease) and csm
 * (the first step of a downward modulation) of any sign, by enumerating
 * every schedule ( u_t , p_t , m_t , d_t , delta_t ) and checking the rules
 * as the file comment of NuclearUnitRules.h states them, independently of
 * the labels of NuclearRules: a modulation is a run of consecutive steps in
 * one direction, at most L long, all of them but the last moving the output
 * by exactly the ramp, and no step comes in the ModulationTime - 1 instants
 * after its last one (the last one before the horizon being InitModulation
 * instants before 0), nor in the StabilityAfterStartUp instants that begin
 * with a start-up; a stable instant moves within the stability ramps; the
 * days limit the modulations (counted at their first step), the deep
 * decreases and the start-ups, the weeks the start-ups; a decrease is a deep
 * one if it exceeds the gradient to an output below the threshold, either of
 * the two at equality, where the window of the move allows a decrease
 * larger than the gradient (the closure of the model), and it is counted and
 * paid at each instant, or with DeepDecreaseCount 1 at the first deep step
 * of a downward modulation and at each deep stable instant. No bands, no
 * availability, linear costs; exact for integer data. Returns +INF if no
 * schedule is feasible. */

static double brute_force_rules( const NURules & d ,
                                 const std::vector< double > & cdn ,
                                 const std::vector< double > & cdd ,
                                 const std::vector< double > & csm )
{
 const int T = int( d.T );
 const int up = std::max( 1u , d.minUp );
 const int down = std::max( 1u , d.minDown );
 const int sru = int( std::min( d.ru , d.mru ) );
 const int srd = int( std::min( d.rd , d.mrd ) );
 const int ru = int( d.ru ) , rd = int( d.rd );
 const int day = d.day ? int( d.day ) : T;
 const int week = d.week ? int( d.week ) : ( d.day ? 7 * int( d.day ) : T );
 const bool deep = d.thr >= 0;

 // the state after the instant t - 1
 struct S {
  bool on;
  int p , run;      // the output, the instants in the current status
  int last;         // the last step before t
  bool step;        // t - 1 was a step
  int dir , len;    // its direction (+1 / -1) and the steps of its run
  bool exact;       // it moved the output by exactly the ramp
  bool had;         // its downward run has counted its deep decrease
  int start;        // the last start-up
  int nm , na , nv , nw;  // the counters of the day and of the week
  };
 double best = INF;

 std::function< void( int , const S & , double ) > go =
  [ & ]( int t , const S & s , double c ) {
  if( t == T ) {
   best = std::min( best , c );
   return;
   }
  S z = s;
  if( t && ( t % day == 0 ) )
   z.nm = z.na = z.nv = 0;
  if( t && ( t % week == 0 ) )
   z.nw = 0;

  // off at t
  if( ! s.on )
   go( t + 1 , [ & ] { S n = z; ++n.run; n.step = false; return( n ); }() ,
       c );
  else
   if( ( s.run >= up ) && ( s.p <= d.sd ) ) {
    S n = z;
    n.on = false;
    n.run = 1;
    n.step = false;
    go( t + 1 , n , c );
    }

  // on at t
  const double con = at( d.cnst , t );
  const double lin = at( d.lin , t );
  if( ! s.on ) {             // a start-up
   if( ( s.run < down ) || ( ( d.V >= 0 ) && ( z.nv >= d.V ) ) ||
       ( ( d.W >= 0 ) && ( z.nw >= d.W ) ) )
    return;
   for( int p = int( d.minP ) ; p <= std::min( int( d.maxP ) ,
                                               int( d.su ) ) ; ++p ) {
    S n = z;
    n.on = true;
    n.p = p;
    n.run = 1;
    n.step = false;
    n.start = t;
    ++n.nv;
    ++n.nw;
    go( t + 1 , n , c + con + lin * p + at( d.suc , t ) );
    }
   return;
   }

  // on at t - 1 and at t: the stable move and the steps, each with the
  // deep decreases it may have; wmax is the largest decrease of its window
  const auto move = [ & ]( int p , bool stp , int dir , bool exact ,
                           int wmax ) {
   if( ( p < int( d.minP ) ) || ( p > int( d.maxP ) ) )
    return;
   S n = z;
   n.p = p;
   ++n.run;
   double cc = c + con + lin * p;
   const bool first = stp && ! s.step;
   if( stp ) {
    if( first ) {
     ++n.nm;
     n.len = 1;
     n.had = false;
     }
    else
     ++n.len;
    n.dir = dir;
    n.exact = exact;
    n.last = t;
    if( dir < 0 )
     cc += cdn[ t ] + ( first ? csm[ t ] : 0.0 );
    }
   n.step = stp;
   // the deep decrease: none, or counted (and paid), or free in a downward
   // run that has had it
   const int dec = s.p - p;
   const bool strict = deep && ( dec > d.grad ) && ( p < d.thr );
   const bool closed = deep && ( wmax > d.grad ) && ( dec >= d.grad ) &&
                       ( p <= d.thr );
   const bool once = d.once && ( d.L > 1 ) && stp && ( dir < 0 );
   if( once && ( ! first ) && s.had ) {
    go( t + 1 , n , cc );
    return;
    }
   if( ! strict )
    go( t + 1 , n , cc );
   if( closed && ( ( d.A < 0 ) || ( z.na < d.A ) ) ) {
    S m = n;
    ++m.na;
    if( once )
     m.had = true;
    go( t + 1 , m , cc + cdd[ t ] );
    }
   };

  for( int p = s.p - srd ; p <= s.p + sru ; ++p )   // stable
   move( p , false , 0 , false , srd );
  // a step: one more of the run of t - 1, if that step moved the output by
  // the full ramp, or the first one of a modulation
  bool can = false;
  if( s.step )
   can = s.exact && ( s.len < int( d.L ) );
  else
   can = ( t - s.last >= int( d.modT ) ) &&
         ( t - s.start >= int( d.Bv ) ) && ( ( d.C < 0 ) || ( z.nm < d.C ) );
  if( ! can )
   return;
  if( ( ! s.step ) || ( s.dir > 0 ) )
   for( int p = s.p ; p <= s.p + ru ; ++p )
    move( p , true , 1 , p == s.p + ru , 0 );
  if( ( ! s.step ) || ( s.dir < 0 ) )
   for( int p = s.p - rd ; p <= s.p ; ++p )
    move( p , true , -1 , p == s.p - rd , rd );
  };

 S s0;
 s0.on = d.initUD > 0;
 s0.p = s0.on ? int( d.initP ) : 0;
 s0.run = std::abs( d.initUD );
 s0.last = - int( d.initMod );
 s0.step = false;
 s0.dir = 0;
 s0.len = 0;
 s0.exact = false;
 s0.had = false;
 s0.start = - int( d.T ) - int( d.Bv ) - 1;
 s0.nm = s0.na = s0.nv = s0.nw = 0;
 go( 0 , s0 , 0.0 );
 return( best );
 }

/*--------------------------------------------------------------------------*/
/// writes the costs of the rules cdn, cdd and csm of the unit nub in its
/// Objective, as a decomposition does, which may make them negative [see
/// NuclearUnitBlock::objective_tail_change()]

static void fold_rule_costs( NuclearUnitBlock * nub ,
                             const std::vector< double > & cdn ,
                             const std::vector< double > & cdd ,
                             const std::vector< double > & csm )
{
 auto of = static_cast< DQuadFunction * >(
           static_cast< FRealObjective * >( nub->get_objective() )->
                                                           get_function() );
 const auto put = [ & ]( ColVariable * v , const std::vector< double > & c ) {
  DQuadFunction::Vec_FunctionValue val( c.begin() , c.end() );
  Subset nms( c.size() );
  for( Index t = 0 ; t < c.size() ; ++t )
   nms[ t ] = of->is_active( v + t );
  of->modify_linear_coefficients( std::move( val ) , std::move( nms ) ,
                                  false );
  };
 put( nub->get_modulation_down() , cdn );
 put( nub->get_deep_decrease() , cdd );
 put( nub->get_modulation_start_down() , csm );
 }

/*--------------------------------------------------------------------------*/
/* The dynamic programs against the enumeration of every schedule [see
 * brute_force_rules()] with costs of the rules of any sign, which only a
 * decomposition gives, through the Objective: with DeepDecreaseCount 1 a
 * downward modulation that has had its deep decrease does not dominate one
 * that has not when a later deep decrease costs less than nothing [see
 * NuclearRules::label_dominance()]. Each unit is first solved with
 * nonnegative costs by all the nuclear DP Solvers, attached, then the
 * costs are changed in the Objective, which issues the Modification of the
 * costs that the Solvers receive (reloading the rules when a cost of a deep
 * decrease turns negative), and the unit is solved again: every Solver has
 * to give the value of the enumeration. The :MILPSolver has to give it too
 * on the formulations F1, F0, F2, F3a, F4, F5, F2A and JZ, with the costs
 * folded in the same way [see NuclearUnitBlock::check_rule_costs()]. */

static void check_signed_rule_costs( const NURules & d ,
                                     const std::vector< double > & cdn ,
                                     const std::vector< double > & cdd ,
                                     const std::vector< double > & csm ,
                                     const std::string & what )
{
 const double bf = brute_force_rules( d , cdn , cdd , csm );

 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 std::vector< Solver * > slv;
 for( const auto & sn : NUCLEAR_DP ) {
  slv.push_back( new_DP( sn ) );
  nub->register_Solver( slv.back() );
  }
 for( auto s : slv )   // with the costs of the data, nonnegative
  s->compute();
 fold_rule_costs( nub , cdn , cdd , csm );
 for( std::size_t k = 0 ; k < slv.size() ; ++k ) {
  double v = std::nan( "" );
  try {
   const auto st = slv[ k ]->compute();
   v = ( st == Solver::kOK ) ? slv[ k ]->get_ub()
                             : ( st == Solver::kInfeasible ? INF : v );
   }
  catch( std::exception & e ) {
   std::cout << NUCLEAR_DP[ k ] << " throws " << e.what() << std::endl;
   }
  check( ( v == bf ) || close( v , bf ) , what + ": " + NUCLEAR_DP[ k ] +
         " gives " + str( v ) + " instead of " + str( bf ) );
  }
 for( auto s : slv )
  nub->unregister_Solver( s , true );
 delete nub;

 const auto sname = milp_solver( false );
 if( sname.empty() )
  return;
 static const std::vector< std::string > forms = {
  "TUBCfg-T.txt" , "NUBCfg-T-F0.txt" , "NUBCfg-T-F2.txt" ,
  "NUBCfg-T-F3a.txt" , "NUBCfg-T-F4.txt" , "NUBCfg-T-F5.txt" ,
  "NUBCfg-T-F2A.txt" , "NUBCfg-T-JZ.txt" };
 // F2, F3a and F4 need a stability ramp down that is not a deep decrease
 const bool by_dir = ( d.mrd < 0 ) || ( d.mrd <= d.grad );
 for( const auto & form : forms ) {
  if( ( ! by_dir ) && ( form != "TUBCfg-T.txt" ) &&
      ( form != "NUBCfg-T-F0.txt" ) && ( form != "NUBCfg-T-JZ.txt" ) &&
      ( form != "NUBCfg-T-F5.txt" ) )
   continue;
  auto fub = new_rules_NU( d );
  generate_from_file( fub , form );
  fold_rule_costs( fub , cdn , cdd , csm );
  const double mv = milp_value( fub , sname );
  check( ( mv == bf ) || close( mv , bf ) , what + ", " + form + ": " +
         sname + " gives " + str( mv ) + " instead of " + str( bf ) );
  delete fub;
  }
 }

/*--------------------------------------------------------------------------*/
/* First a case whose optimum is known: a unit on at 20, worth on (-100 per
 * instant), a downward modulation of up to three steps of 4 at 0, 1, 2
 * (starting one at 1 or 2 costs 100), deep decreases below 16 by more than
 * 3 counted once per modulation, costing -1 at 0 and -10 at 1. The step
 * 20 -> 16 at 0 is on the boundary, deep or not: counting it there (-1)
 * frees the step 16 -> 12 at 1, while not counting it leaves the deep
 * decrease of 1, -10, which is the optimum, -310; a domination of the
 * modulation that has had its deep decrease over the one that has not
 * would give -301. The same unit with modulations of one step, where
 * DeepDecreaseCount 1 counts every deep decrease as 0 does. A unit with a
 * gradient of 0, off at 0, with MinPower 0 and a deep decrease worth 5 at
 * 1: a start-up at 1 at the output 0 does not decrease it, nor does an
 * upward step that leaves it unchanged, hence the optimum is 0 and not -5.
 * Then random data, with the gradient and MinPower 0 now and then. */

static void test_nuclear_signed_rule_costs( void )
{
 NURules k;
 k.T = 3;
 k.minP = 10;
 k.maxP = 20;
 k.ru = k.rd = 4;
 k.su = k.sd = 20;
 k.initUD = 5;
 k.initP = 20;
 k.modT = 2;
 k.initMod = 2;
 k.mru = k.mrd = 0;
 k.L = 3;
 k.thr = 16;
 k.grad = 3;
 k.once = 1;
 k.downc = k.dcost = k.scost = 1;
 k.lin.assign( k.T , 0 );
 k.cnst.assign( k.T , -100 );
 k.suc.assign( k.T , 0 );
 check( close( brute_force_rules( k , { 0 , 0 , 0 } , { -1 , -10 , 0 } ,
                                  { 0 , 100 , 100 } ) , -310 ) ,
        "signed rule costs, known: the enumeration" );
 check_signed_rule_costs( k , { 0 , 0 , 0 } , { -1 , -10 , 0 } ,
                          { 0 , 100 , 100 } , "signed rule costs, known" );
 NURules k1 = k;
 k1.L = 1;
 check_signed_rule_costs( k1 , { 0 , 0 , 0 } , { -1 , -10 , 0 } ,
                          { 0 , 100 , 100 } ,
                          "signed rule costs, one-step modulations" );

 NURules z;
 z.T = 2;
 z.minP = 0;
 z.maxP = 10;
 z.ru = z.rd = 5;
 z.su = z.sd = 10;
 z.initUD = -1;
 z.minDown = 2;
 z.modT = 2;
 z.initMod = 2;
 z.mru = z.mrd = 2;
 z.L = 2;
 z.thr = 8;
 z.grad = 0;
 z.once = 1;
 z.downc = z.dcost = z.scost = 1;
 z.lin.assign( z.T , 0 );
 z.cnst.assign( z.T , 0 );
 z.suc.assign( z.T , 0 );
 check( close( brute_force_rules( z , { 0 , 0 } , { 0 , -5 } , { 0 , 0 } ) ,
               0 ) , "signed rule costs, gradient 0: the enumeration" );
 check_signed_rule_costs( z , { 0 , 0 } , { 0 , -5 } , { 0 , 0 } ,
                          "signed rule costs, gradient 0" );
 z.once = 0;
 check_signed_rule_costs( z , { 0 , 0 } , { 0 , -5 } , { 0 , 0 } ,
                          "signed rule costs, gradient 0, every instant" );

 for( int i = 0 ; i < 60 ; ++i ) {
  rg.seed( 20261218 + unsigned( i ) );
  NURules d;
  d.T = rnd( 3 , 5 );
  d.minP = rnd( 0 , 3 ) ? 10 : 0;
  d.maxP = rnd( 16 , 20 );
  d.ru = rnd( 2 , 5 );
  d.rd = rnd( 2 , 5 );
  d.su = rnd( 12 , int( d.maxP ) );
  d.sd = rnd( 12 , int( d.maxP ) );
  d.initUD = rnd( 0 , 3 ) ? rnd( 1 , 3 ) : - rnd( 0 , 2 );
  d.initP = rnd( 10 , int( d.maxP ) );
  d.minUp = rnd( 1 , 2 );
  d.minDown = rnd( 1 , 2 );
  d.modT = rnd( 2 , 3 );
  d.initMod = rnd( 1 , int( d.modT ) );
  d.mru = rnd( 0 , 1 );
  d.mrd = rnd( 0 , 2 );
  d.L = rnd( 2 , 3 );
  d.Bv = rnd( 0 , 1 ) ? 2 : 0;
  if( rnd( 0 , 1 ) ) {
   d.day = 2;
   if( rnd( 0 , 1 ) )
    d.C = rnd( 1 , 2 );
   if( rnd( 0 , 1 ) )
    d.A = rnd( 1 , 2 );
   if( rnd( 0 , 1 ) )
    d.V = 1;
   }
  d.thr = rnd( 12 , 18 );
  d.grad = rnd( 0 , 3 ) ? rnd( std::max( int( d.mrd ) , 1 ) , int( d.rd ) + 1 )
                        : 0;
  d.once = ( i % 4 ) ? 1 : 0;
  // placeholders, so that the Objective has the three costs
  d.downc = d.dcost = d.scost = 1;
  d.lin.resize( d.T );
  d.cnst.resize( d.T );
  d.suc.resize( d.T );
  std::vector< double > cdn( d.T ) , cdd( d.T ) , csm( d.T );
  const bool neg = ( i % 3 ) != 0;
  for( Index t = 0 ; t < d.T ; ++t ) {
   d.lin[ t ] = rnd( -3 , 3 );
   d.cnst[ t ] = rnd( -40 , 10 );
   d.suc[ t ] = rnd( 0 , 20 );
   cdn[ t ] = neg ? rnd( -3 , 3 ) : rnd( 0 , 3 );
   cdd[ t ] = neg ? rnd( -8 , 4 ) : rnd( 0 , 6 );
   csm[ t ] = neg ? rnd( -4 , 4 ) : rnd( 0 , 4 );
   }
  check_signed_rule_costs( d , cdn , cdd , csm , "signed rule costs " +
                           std::to_string( i ) + " (" + describe( d ) +
                           ")" );
  }
 }

/*--------------------------------------------------------------------------*/
/* The fixings that the dynamic programs refuse: a deep decrease fixed to 1,
 * which their moves do not filter, and a fixed indicator of (29)-(31),
 * start or end of a modulation, which the labels do not read. */

static void test_nuclear_refused_fixings( void )
{
 NURules d;               // with the starts (a daily limit on the
 d.T = 4;                 // modulations) and the ends (the bands) of the
 d.L = 3;                 // modulations
 d.day = 2;
 d.C = 1;
 d.bands = { 25 , 40 };
 d.thr = 35;
 d.grad = 4;
 d.downc = d.dcost = d.scost = 1;
 d.lin.assign( d.T , 1 );
 d.cnst.assign( d.T , -60 );

 using Get = ColVariable * ( NuclearUnitBlock::* )( void );
 const std::vector< std::tuple< Get , double , std::string > > fixed = {
  { & NuclearUnitBlock::get_deep_decrease , 1 , "a deep decrease to 1" } ,
  { & NuclearUnitBlock::get_deep_drop , 0 , "a deep drop" } ,
  { & NuclearUnitBlock::get_deep_low , 0 , "a deep low" } ,
  { & NuclearUnitBlock::get_modulation_start , 0 , "a modulation start" } ,
  { & NuclearUnitBlock::get_modulation_end , 0 , "a modulation end" } };
 for( const auto & [ get , val , what ] : fixed )
  for( const auto & sn : NUCLEAR_DP ) {
   auto nub = new_rules_NU( d );
   generate_from_file( nub , "TUBCfg-T.txt" );
   auto x = ( nub->*get )();
   check( x , "refusals: " + what + " Variable are there" );
   if( x ) {
    x[ 2 ].set_value( val );
    x[ 2 ].is_fixed( true );
    auto slv = new_DP( sn );
    nub->register_Solver( slv );
    bool refused = false;
    try { slv->compute(); }
    catch( std::logic_error & ) { refused = true; }
    check( refused , "refusals: " + what + " fixed is refused by " + sn );
    nub->unregister_Solver( slv , true );
    }
   delete nub;
   }
 }

/*--------------------------------------------------------------------------*/
/* The minimum up and down times changed with the DP attached [see
 * ThermalUnitBlock::set_min_up_down_time()] space the start-ups that the
 * labels count: a unit off before the horizon, worth on at the even
 * instants (-10) and off at the odd ones (+20), with two start-ups a day
 * of 8 instants. With minimum times of 4 it stays off (0); with 1 it
 * starts up twice (-20), and not four times, as it would if the DP still
 * spaced the start-ups by 8 instants and took the limit as not binding. */

static void test_nuclear_min_up_down_rules( void )
{
 NURules d;
 d.T = 8;
 d.initUD = -5;
 d.minUp = d.minDown = 4;
 d.su = d.sd = 50;
 d.mru = d.mrd = 0;
 d.day = 8;
 d.V = 2;
 d.lin.assign( d.T , 0 );
 d.suc.assign( d.T , 0 );
 for( Index t = 0 ; t < d.T ; ++t )
  d.cnst.push_back( t % 2 ? 20 : -10 );

 for( const auto & sn : NUCLEAR_DP ) {
  auto nub = new_rules_NU( d );
  auto slv = new_DP( sn );
  nub->register_Solver( slv );
  const auto what = "min up/down times of the rules, " + sn;
  auto value = [ & ]() {
   return( ( slv->compute() == Solver::kOK ) ? slv->get_ub()
                                             : std::nan( "" ) );
   };
  double v = value();
  check( close( v , 0 ) , what + ": " + str( v ) + " instead of 0" );
  nub->set_min_up_down_time( 1 , 1 );
  v = value();
  check( close( v , -20 ) , what + ": " + str( v ) + " instead of -20" );
  nub->unregister_Solver( slv , true );
  delete nub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The data changed after the generation in each formulation of the rules:
 * MaxPower and Availability at an instant, InitialPower (in its band), the
 * stability ramps, the costs of the downward steps and of the deep
 * decreases and the linear term. The rows have then to be those of a unit
 * generated from the changed data, coefficient by coefficient, and the
 * :MILPSolver attached before the changes, as one attached afresh and the
 * dynamic program, has to find the optimum of the new data. F7, whose
 * outputs depend on the data, refuses a change of the maximum power and
 * one of the modulation ramp, leaving the data, the rows and the value of
 * the dynamic program as they were. */

static void test_nuclear_forms_setters( void )
{
 NURules d;
 d.T = 6;
 d.L = 2;
 d.modT = 2;
 d.initMod = 2;
 d.mru = d.mrd = 2;
 d.thr = 25;
 d.grad = 6;
 d.dcost = 1;
 d.downc = 1;
 d.scost = 1;
 d.once = 1;
 d.day = 3;
 d.C = 1;
 d.lin = { 3 , -2 , 4 , -3 , 2 , -1 };
 d.cnst.assign( d.T , -60 );

 std::vector< double > mp = { 40 } , avl = { 0.8 } , ip = { 32 } ,
                       mru = { 4 } , mrd = { 1 } , dc = { 2 } , ddc = { 3 } ,
                       sc = { 4 } , lin = { -4 };

 for( const auto & f : NU_FORMS ) {
  const auto what = "setters, " + f.first;
  auto nub = new_rules_NU( d );
  generate_from_file( nub , f.second );
  auto bsc = dynamic_cast< BlockSolverConfig * >(
                                      read_test_cfg( "LPCmpBSCfg-nuc.txt" ) );
  bool have = true;
  for( const auto & s : bsc->get_SolverNames() )
   have = have && Solver::has_Solver( s );
  if( have ) {
   bsc->apply( nub );
   bsc->clear();
   nub->get_registered_solvers().front()->compute();
   }
  // the DP Solvers attached before the changes, which they hear of
  std::vector< Solver * > dps;
  for( const auto & sn : NUCLEAR_DP ) {
   dps.push_back( new_DP( sn ) );
   nub->register_Solver( dps.back() );
   dps.back()->compute();
   }

  try {
   nub->set_maximum_power( Block::MF_dbl_sp( mp ) , Range( 2 , 3 ) );
   nub->set_availability( Block::MF_dbl_sp( avl ) , Range( 4 , 5 ) );
   nub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
   nub->set_modulation_ramp_up( Block::MF_dbl_sp( mru ) , Range( 1 , 2 ) );
   nub->set_modulation_ramp_down( Block::MF_dbl_sp( mrd ) , Range( 3 , 4 ) );
   nub->set_down_modulation_costs( Block::MF_dbl_sp( dc ) , Range( 0 , 1 ) );
   nub->set_deep_decrease_costs( Block::MF_dbl_sp( ddc ) , Range( 5 , 6 ) );
   nub->set_down_modulation_start_costs( Block::MF_dbl_sp( sc ) ,
                                         Subset{ 4 } , true );
   nub->set_linear_term( Block::MF_dbl_sp( lin ) , Range( 2 , 3 ) );
   // the cost of a downward modulation at 1 through the Objective, which
   // folds it into the datum [see NuclearUnitBlock::objective_tail_change()]
   if( auto x = nub->get_modulation_start_down() ) {
    auto of = static_cast< DQuadFunction * >( static_cast< FRealObjective * >(
                                    nub->get_objective() )->get_function() );
    DQuadFunction::Vec_FunctionValue c = { 5 };
    Subset nms = { Index( of->is_active( x + 1 ) ) };
    of->modify_linear_coefficients( std::move( c ) , std::move( nms ) ,
                                    true );
    }
   else
    nub->set_down_modulation_start_costs(
                    Block::MF_dbl_sp( std::vector< double >{ 5 } ) ,
                    Range( 1 , 2 ) );
   }
  catch( std::exception & e ) {
   check( false , what + ": a change throws " + e.what() );
   }

  // the unit of the new data, generated afresh
  auto ref = new_rules_NU( d );
  {
   std::vector< double > MP( d.T , d.maxP ) , AV( d.T , 1 ) ,
                         MRU( d.T , 2 ) , MRD( d.T , 2 ) , DC( d.T , 1 ) ,
                         DDC( d.T , 1 ) , SC( d.T , 1 );
   MP[ 2 ] = 40;
   AV[ 4 ] = 0.8;
   MRU[ 1 ] = 4;
   MRD[ 3 ] = 1;
   DC[ 0 ] = 2;
   DDC[ 5 ] = 3;
   SC[ 4 ] = 4;
   SC[ 1 ] = 5;
   ref->set_maximum_power( Block::MF_dbl_sp( MP ) , Range( 0 , d.T ) );
   ref->set_availability( Block::MF_dbl_sp( AV ) , Range( 0 , d.T ) );
   ref->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
   ref->set_modulation_ramp_up( Block::MF_dbl_sp( MRU ) , Range( 0 , d.T ) );
   ref->set_modulation_ramp_down( Block::MF_dbl_sp( MRD ) , Range( 0 , d.T ) );
   ref->set_down_modulation_costs( Block::MF_dbl_sp( DC ) , Range( 0 , d.T ) );
   ref->set_deep_decrease_costs( Block::MF_dbl_sp( DDC ) , Range( 0 , d.T ) );
   ref->set_down_modulation_start_costs( Block::MF_dbl_sp( SC ) ,
                                         Range( 0 , d.T ) );
   ref->set_linear_term( Block::MF_dbl_sp( lin ) , Range( 2 , 3 ) );
   }
  generate_from_file( ref , f.second );
  const auto diff = rows_differ( nub , ref );
  check( diff.empty() , what + ": the rows are not those of the new data, " +
         diff );
  const double dpv = rules_DP_value( ref );

  // the DP Solvers attached before the changes find the new optimum
  for( std::size_t k = 0 ; k < dps.size() ; ++k ) {
   const auto st = dps[ k ]->compute();
   check( ( st == Solver::kOK ) && close( dps[ k ]->get_ub() , dpv ) ,
          what + ": " + NUCLEAR_DP[ k ] + " attached before gives " +
          str( dps[ k ]->get_ub() ) + " instead of " + str( dpv ) );
   nub->unregister_Solver( dps[ k ] , true );
   }

  if( have ) {
   auto milp = nub->get_registered_solvers().front();
   const auto st = milp->compute();
   check( ( st == Solver::kOK ) && close( milp->get_var_value() , dpv ) ,
          what + ": the MILP attached before gives " +
          str( milp->get_var_value() ) + " instead of " + str( dpv ) );
   bsc->apply( nub );
   const auto sname = milp_solver();
   if( ! sname.empty() ) {
    const double v = milp_value( ref , sname );
    check( close( v , dpv ) , what + ": the MILP of the unit generated "
           "afresh gives " + str( v ) + " instead of " + str( dpv ) );
    }
   }
  check( close( rules_DP_value( nub ) , dpv ) , what + ": the DP of the "
         "changed unit differs from that of the new one" );
  delete bsc;
  delete ref;
  delete nub;
  }

 // F7 refuses the change, and keeps the data
 auto nub = new_rules_NU( d );
 bool built = true;
 try {
  generate_from_file( nub , "NUBCfg-T-F7.txt" );
  }
 catch( std::logic_error & ) {
  built = false;
  }
 if( built ) {
  bool thrown = false;
  try {
   nub->set_maximum_power( Block::MF_dbl_sp( mp ) , Range( 2 , 3 ) );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  check( thrown && ( nub->get_max_power()[ 2 ] == d.maxP ) ,
         "setters, F7: the change of the maximum power accepted, or the "
         "datum changed" );

  // and a change of the modulation ramp, which moves its outputs, leaving
  // the data, the rows and the value of the DP as they were
  auto ref = new_rules_NU( d );
  generate_from_file( ref , "NUBCfg-T-F7.txt" );
  const double v0 = rules_DP_value( ref );
  thrown = false;
  try {
   nub->set_modulation_ramp_up( Block::MF_dbl_sp( mru ) , Range( 1 , 2 ) );
   }
  catch( std::logic_error & ) {
   thrown = true;
   }
  const auto diff = rows_differ( nub , ref );
  check( thrown && ( nub->get_modulation_ramp_up()[ 1 ] == d.mru ) &&
         diff.empty() && close( rules_DP_value( nub ) , v0 ) ,
         "setters, F7: the change of the modulation ramp " +
         std::string( thrown ? "refused, but the datum, the rows or the "
                               "value of the DP changed " + diff
                             : "accepted" ) );
  delete ref;
  }
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* A compute() of NuclearUnitExtDPSolver that throws (a modulation fixed at
 * 0.5, which the dynamic program refuses) releases the mutex of the Solver:
 * another thread can take it, and the same Solver, the fixing removed,
 * solves the unit to the value of a fresh one. */

static void test_nuclear_DP_throw_releases_lock( void )
{
 NURules d;
 d.T = 6;
 d.L = 2;
 d.modT = 2;
 d.mru = d.mrd = 2;
 d.lin = { 3 , -2 , 4 , -3 , 2 , -1 };
 d.cnst.assign( d.T , -60 );

 auto ref = new_rules_NU( d );
 generate_from_file( ref , "TUBCfg-T.txt" );
 const double v0 = rules_DP_value( ref );
 delete ref;

 for( const auto & sn : NUCLEAR_DP ) {
  auto nub = new_rules_NU( d );
  generate_from_file( nub , "TUBCfg-T.txt" );
  auto slv = new_DP( sn );
  nub->register_Solver( slv );
  slv->compute();
  auto m = nub->get_modulation();
  m[ 2 ].set_value( 0.5 );
  m[ 2 ].is_fixed( true );

  bool thrown = false;
  try {
   slv->compute();
   }
  catch( std::exception & ) {
   thrown = true;
   }
  check( thrown , "DP throw, " + sn +
         ": a modulation fixed at 0.5 is accepted" );

  bool free = false;
  std::thread( [ & ]() {
   free = slv->try_lock();
   if( free )
    slv->unlock();
   } ).join();
  check( free , "DP throw, " + sn +
         ": the mutex of the Solver is still locked" );

  m[ 2 ].is_fixed( false );
  double v = std::nan( "" );
  try {
   if( slv->compute() == Solver::kOK )
    v = slv->get_ub();
   }
  catch( std::exception & e ) {
   check( false , "DP throw, " + sn + ": the second compute() throws " +
          e.what() );
   }
  check( close( v , v0 ) , "DP throw, " + sn +
         ": the second compute() gives " + str( v ) + " instead of " +
         str( v0 ) );

  nub->unregister_Solver( slv , true );
  delete nub;
  }
 }

/*--------------------------------------------------------------------------*/
/// a ThermalUnitDPSolver whose processing of the Modification throws once,
/// and which tells whether the spinlock of its queue is taken

class ThrowOnceDPSolver : public ThermalUnitDPSolver {
 public:
 bool f_throw = true;

 bool mod_locked( void ) { return( f_mod_lock.test() ); }

 void unlock_mod( void ) { f_mod_lock.clear(); }

 protected:
 bool guts_of_process_modifications( const p_Mod mod ) override {
  if( f_throw ) {
   f_throw = false;
   throw( std::runtime_error( "ThrowOnceDPSolver: thrown on purpose" ) );
   }
  return( ThermalUnitDPSolver::guts_of_process_modifications( mod ) );
  }
 };

/*--------------------------------------------------------------------------*/
/* A ThermalUnitDPSolver whose processing of a Modification throws releases
 * the spinlock of its queue of Modification, which a later Modification of
 * the Block would otherwise wait for forever, and keeps the queue: the
 * next compute() processes it and gives the value of a fresh Solver. */

static void test_DP_throw_releases_mod_lock( void )
{
 TUData d;
 d.T = 4;
 d.lin = { -10 , 5 , 5 , -10 };
 auto tub = new_TU( d );
 auto slv = new ThrowOnceDPSolver();
 tub->register_Solver( slv );
 slv->compute();
 const std::vector< double > lin = { -20 , 5 , 5 , -10 };
 tub->set_linear_term( Block::MF_dbl_sp( lin ) , Range( 0 , d.T ) );

 bool thrown = false;
 try {
  slv->compute();
  }
 catch( std::exception & ) {
  thrown = true;
  }
 check( thrown , "DP throw in the Modification: nothing thrown" );
 const bool locked = slv->mod_locked();
 check( ! locked , "DP throw in the Modification: the spinlock of the "
        "queue is still taken" );
 if( locked )
  slv->unlock_mod();

 d.lin = lin;
 auto ref = new_TU( d );
 auto rs = new_DP( "ThermalUnitDPSolver" );
 ref->register_Solver( rs );
 const double v0 = ( rs->compute() == Solver::kOK ) ? rs->get_ub() : INF;
 const double v = ( slv->compute() == Solver::kOK ) ? slv->get_ub() : INF;
 check( close( v , v0 ) , "DP throw in the Modification: the next "
        "compute() gives " + str( v ) + " instead of " + str( v0 ) );
 ref->unregister_Solver( rs , true );
 delete ref;
 tub->unregister_Solver( slv , true );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* A change of the cost of a downward modulation through the Objective of a
 * NuclearUnitBlock on a channel: the Modification of the cost that the
 * unit issues for its Solver goes in the GroupModification of the channel
 * with the change of the Objective, not on its own before it. */

static void test_nuclear_tail_change_channel( void )
{
 NURules d;
 d.T = 4;
 d.L = 2;
 d.modT = 2;
 d.mru = d.mrd = 2;
 d.downc = 1;
 d.lin = { 3 , -2 , 4 , -3 };
 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto fs = new FakeSolver();
 nub->register_Solver( fs );

 auto of = static_cast< DQuadFunction * >(
           static_cast< FRealObjective * >( nub->get_objective() )->
                                                           get_function() );
 const auto chnl = nub->open_channel();
 DQuadFunction::Vec_FunctionValue val( 1 , 2.0 );
 Subset nms( 1 , of->is_active( nub->get_modulation_down() ) );
 of->modify_linear_coefficients( std::move( val ) , std::move( nms ) , true ,
                                 Observer::make_par( eModBlck , chnl ) );
 nub->close_channel( chnl );

 Index loose = 0;
 Index grouped = 0;
 fs->lock_Modification_list();
 for( const auto & mod : fs->get_Modification_list() )
  if( std::dynamic_pointer_cast< NuclearUnitBlockMod >( mod ) )
   ++loose;
  else
   if( auto gm = std::dynamic_pointer_cast< GroupModification >( mod ) )
    for( const auto & sm : gm->sub_Modifications() )
     if( std::dynamic_pointer_cast< NuclearUnitBlockMod >( sm ) )
      ++grouped;
 fs->unlock_Modification_list();
 check( ( loose == 0 ) && ( grouped == 1 ) , "nuclear cost through the "
        "Objective on a channel: " + std::to_string( loose ) +
        " Modification of the cost outside the group and " +
        std::to_string( grouped ) + " in it, instead of 0 and 1" );
 check( nub->get_down_modulation_cost()[ 0 ] == 2 , "nuclear cost through "
        "the Objective on a channel: the cost is not changed" );

 nub->unregister_Solver( fs , true );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* NuclearUnitExtDPSolver after set_initial_power() (a NuclearUnitBlock has
 * both ramps, so the DP takes the new InitialPower without reloading its
 * data), up and down, with slow and with fast ramps: the value is that of
 * the DP of a fresh unit with the new InitialPower, and the schedule
 * satisfies its rows. */

static void test_nuclear_DP_initial_power_reload( void )
{
 NURules d;
 d.T = 6;
 d.L = 2;
 d.modT = 2;
 d.mru = d.mrd = 2;
 d.initP = 40;
 d.lin = { 3 , -2 , 4 , -3 , 2 , -1 };
 d.cnst.assign( d.T , -60 );

 struct Case { const char * name; double ru , rd , ip; };
 const std::vector< Case > cases = { { "up" , 10 , 10 , 47 } ,
                                     { "down" , 10 , 10 , 15 } ,
                                     { "slow ramps" , 3 , 3 , 22 } ,
                                     { "fast ramps" , 40 , 40 , 12 } };
 for( const auto & c : cases ) {
  const std::string what = std::string( "DP and InitialPower, " ) + c.name;
  d.ru = c.ru;
  d.rd = c.rd;
  NURules dn = d;
  dn.initP = c.ip;
  auto ref = new_rules_NU( dn );
  generate_from_file( ref , "TUBCfg-T.txt" );
  const double v0 = rules_DP_value( ref );
  delete ref;

  for( const auto & sn : NUCLEAR_DP ) {
   auto nub = new_rules_NU( d );
   generate_from_file( nub , "TUBCfg-T.txt" );
   auto slv = new_DP( sn );
   nub->register_Solver( slv );
   double v = std::nan( "" );
   try {
    slv->compute();
    std::vector< double > ip = { c.ip };
    nub->set_initial_power( Block::MF_dbl_sp( ip ) , Range( 0 , 1 ) );
    const auto st = slv->compute();
    if( st == Solver::kOK ) {
     v = slv->get_ub();
     slv->get_var_solution();
     SimpleConfiguration< double > tol( 1e-7 );
     check( nub->is_feasible( true , & tol ) , what + ", " + sn +
            ": the schedule is not feasible, " +
            violated_row( nub , 1e-7 ) );
     }
    else
     if( st == Solver::kInfeasible )
      v = INF;
    }
   catch( std::exception & e ) {
    check( false , what + ", " + sn + ": throws " + e.what() );
    }
   check( ( v == v0 ) || close( v , v0 ) , what + ", " + sn +
          ": the DP gives " + str( v ) + " instead of " + str( v0 ) );
   nub->unregister_Solver( slv , true );
   delete nub;
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The rows NoStartUpModulation_Nuclear forbid a modulation step at a
 * start-up instant, m_t + v_t <= 1: with every m_t and v_t at 1 each row is
 * violated, with either of the two at 0 none is. */

static void test_nuclear_no_start_up_modulation( void )
{
 NURules d;
 d.T = 6;
 d.initUD = -5;

 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto m = nub->get_modulation();
 auto v = nub->get_start_up();

 // the number of rows violated with m_t and v_t at the given values, and
 // the number of rows, in the group NoStartUpModulation_Nuclear
 auto violated = [ & ]( double mv , double vv , Index & n ) {
  for( Index t = 0 ; t < d.T ; ++t ) {
   m[ t ].set_value( mv );
   v[ t ].set_value( vv );
   }
  Index nv = 0;
  n = 0;
  nub->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
   if( g.get_name() != "NoStartUpModulation_Nuclear" )
    return;
   g.for_each( [ & ]( Constraint & c ) {
    if( auto rc = dynamic_cast< RowConstraint * >( & c ) ) {
     ++n;
     rc->compute();
     if( rc->abs_viol() > 1e-9 )
      ++nv;
     }
    } );
   } );
  return( nv );
  };

 Index n = 0;
 check( violated( 1 , 1 , n ) == n , "NoStartUpModulation: a step at a "
        "start-up instant is not forbidden" );
 check( n > 0 , "NoStartUpModulation: no row" );
 check( violated( 1 , 0 , n ) == 0 , "NoStartUpModulation: a step without "
        "a start-up is forbidden" );
 check( violated( 0 , 1 , n ) == 0 , "NoStartUpModulation: a start-up "
        "without a step is forbidden" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* NuclearUnitBlock::is_feasible() checks the part of ThermalUnitBlock with
 * the tolerance it is given: the schedule of NuclearUnitExtDPSolver, with
 * the output of an instant at the maximum power raised by 1e-9, is
 * feasible within 1e-7 and not within 1e-12. */

static void test_nuclear_is_feasible_tolerance( void )
{
 NURules d;
 d.T = 6;
 d.lin.assign( d.T , -5 );
 d.cnst.assign( d.T , -60 );

 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto slv = Solver::new_Solver( "NuclearUnitExtDPSolver" );
 nub->register_Solver( slv );
 try {
  check( slv->compute() == Solver::kOK , "is_feasible tolerance: the DP "
         "does not solve the unit" );
  slv->get_var_solution();
  }
 catch( std::exception & e ) {
  check( false , std::string( "is_feasible tolerance: the DP throws " ) +
         e.what() );
  }
 nub->unregister_Solver( slv , true );

 SimpleConfiguration< double > loose( 1e-7 );
 SimpleConfiguration< double > tight( 1e-12 );
 check( nub->is_feasible( true , & tight ) , "is_feasible tolerance: the "
        "schedule of the DP is not feasible, " + violated_row( nub , 1e-12 ) );

 auto P = nub->get_active_power( 0 );
 auto U = nub->get_commitment( 0 );
 Index t = 0;
 while( ( t < d.T ) && ( ( U[ t ].get_value() < 0.5 ) ||
                         ( std::abs( P[ t ].get_value() - d.maxP ) > 1e-9 ) ) )
  ++t;
 check( t < d.T , "is_feasible tolerance: no instant at the maximum power" );
 if( t < d.T ) {
  P[ t ].set_value( d.maxP + 1e-9 );
  check( nub->is_feasible( true , & loose ) , "is_feasible tolerance: a "
         "violation of 1e-9 is refused within 1e-7" );
  check( ! nub->is_feasible( true , & tight ) , "is_feasible tolerance: a "
         "violation of 1e-9 is accepted within 1e-12" );
  }
 delete nub;
 }


/*--------------------------------------------------------------------------*/
/* is_feasible() checks the BoxConstraint too: the schedule of the DP of a
 * unit on at the maximum power, which satisfies every row, violates the
 * BoxConstraint p_t <= P^mx_t of "ActivePowerBound_thermal" at an instant t
 * with p_t > 0 once its right-hand side is p_t / 2, and only it: the unit
 * is then not feasible. */

static void test_is_feasible_box_only( void )
{
 NURules d;
 d.T = 6;
 d.lin.assign( d.T , -5 );
 d.cnst.assign( d.T , -60 );
 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto slv = Solver::new_Solver( "NuclearUnitExtDPSolver" );
 nub->register_Solver( slv );
 try {
  check( slv->compute() == Solver::kOK , "box only: the DP does not solve "
         "the unit" );
  slv->get_var_solution();
  }
 catch( std::exception & e ) {
  check( false , std::string( "box only: the DP throws " ) + e.what() );
  }
 nub->unregister_Solver( slv , true );
 check( nub->is_feasible() , "box only: the schedule of the DP is not "
        "feasible, " + violated_row( nub , 1e-9 ) );

 BoxConstraint * box = nullptr;
 nub->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
  if( g.get_name() == "ActivePowerBound_thermal" )
   g.for_each( [ & ]( Constraint & c ) {
    auto bc = dynamic_cast< BoxConstraint * >( & c );
    if( ( ! box ) && bc && ( static_cast< ColVariable * >(
                              bc->get_active_var( 0 ) )->get_value() > 1 ) )
     box = bc;
    } );
  } );
 check( box != nullptr , "box only: no instant with the unit on" );
 if( box ) {
  box->set_rhs( static_cast< ColVariable * >( box->get_active_var( 0 ) )->
                get_value() / 2 , eNoMod );
  Index nbox = 0 , nrow = 0;
  nub->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
   g.for_each( [ & ]( Constraint & c ) {
    auto rc = dynamic_cast< RowConstraint * >( & c );
    if( ( ! rc ) || rc->is_relaxed() )
     return;
    rc->compute();
    if( rc->rel_viol() > 1e-9 )
     ++( dynamic_cast< BoxConstraint * >( rc ) ? nbox : nrow );
    } );
   } );
  check( ( nbox == 1 ) && ( nrow == 0 ) , "box only: " +
         std::to_string( nbox ) + " BoxConstraint and " +
         std::to_string( nrow ) + " other rows violated" );
  check( ! nub->is_feasible() , "box only: a schedule violating a "
         "BoxConstraint is feasible" );
  }
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* A cost of the starts of the downward modulations that the unit does not
 * have, given through the Objective that the BlockConfig of
 * NUBCfg-T-obj.txt asks for the terms of the rules: the unit with the
 * outputs worth 2 at instant 1 [see check_new_rules_cases()] is worth -600
 * with no such cost and -565 with 20. The cost stays absent until a
 * nonzero coefficient gives it; the nuclear DP Solvers, attached and solved
 * before, have to give -565 after it, the domination of the labels having
 * changed [see NuclearRules::label_dominance()], and so has the
 * :MILPSolver. A nonzero cost set by the setter is then accepted as well,
 * and so it is before generate_objective(), the Objective then having the
 * term. With modulations of one instant, a cost of the downward steps
 * given in the same way makes their direction matter, and a reward of the
 * deep decreases is given to a unit without their cost: the DP and the
 * :MILPSolver have to give the value of the enumeration of every schedule
 * [see brute_force_rules()]. */

static void test_nuclear_rule_cost_through_objective( void )
{
 NURules m;
 m.T = 6;
 m.initP = 50;
 m.minP = 5;
 m.maxP = 50;
 m.ru = m.rd = 15;
 m.su = m.sd = 50;
 m.mru = m.mrd = 0;
 m.L = 3;
 m.modT = 2;
 m.initMod = 2;
 m.lin = { 1 , -2 , 1 , 1 , 1 , 1 };
 m.cnst.assign( m.T , -100 );

 auto nub = new_rules_NU( m );
 generate_from_file( nub , "NUBCfg-T-obj.txt" );
 check( nub->get_down_modulation_start_cost().empty() &&
        nub->get_down_modulation_cost().empty() , "rule cost through the "
        "Objective: a cost the unit does not have is there after "
        "generate_objective()" );
 std::vector< Solver * > slv;
 for( const auto & sn : NUCLEAR_DP ) {
  slv.push_back( new_DP( sn ) );
  nub->register_Solver( slv.back() );
  }
 for( std::size_t k = 0 ; k < slv.size() ; ++k ) {
  const auto st = slv[ k ]->compute();
  check( ( st == Solver::kOK ) && close( slv[ k ]->get_ub() , -600 ) ,
         "rule cost through the Objective: " + NUCLEAR_DP[ k ] + " gives " +
         str( slv[ k ]->get_ub() ) + " instead of -600" );
  }

 auto of = static_cast< DQuadFunction * >(
  static_cast< FRealObjective * >( nub->get_objective() )->get_function() );
 auto S = nub->get_modulation_start_down();
 DQuadFunction::Vec_FunctionValue val( m.T , 20 );
 Subset nms( m.T );
 for( Index t = 0 ; t < m.T ; ++t )
  nms[ t ] = of->is_active( S + t );
 of->modify_linear_coefficients( std::move( val ) , std::move( nms ) ,
                                 false );
 check( nub->get_down_modulation_start_cost().size() == m.T ,
        "rule cost through the Objective: the cost is not given" );
 for( std::size_t k = 0 ; k < slv.size() ; ++k ) {
  double v = std::nan( "" );
  try {
   if( slv[ k ]->compute() == Solver::kOK )
    v = slv[ k ]->get_ub();
   }
  catch( std::exception & e ) {
   std::cout << NUCLEAR_DP[ k ] << " throws " << e.what() << std::endl;
   }
  check( close( v , -565 ) , "rule cost through the Objective: " +
         NUCLEAR_DP[ k ] + " gives " + str( v ) + " instead of -565" );
  }
 for( auto s : slv )
  nub->unregister_Solver( s , true );
 const auto sname = milp_solver( false );
 if( ! sname.empty() ) {
  const double mv = milp_value( nub , sname );
  check( close( mv , -565 ) , "rule cost through the Objective: " + sname +
         " gives " + str( mv ) + " instead of -565" );
  }
 delete nub;

 nub = new_rules_NU( m );
 generate_from_file( nub , "NUBCfg-T-obj.txt" );
 std::vector< double > c( m.T , 20 );
 bool thrown = false;
 try {
  nub->set_down_modulation_start_costs( Block::MF_dbl_sp( c ) );
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( ( ! thrown ) &&
        ( nub->get_down_modulation_start_cost().size() == m.T ) &&
        ( of = static_cast< DQuadFunction * >( static_cast< FRealObjective * >(
                nub->get_objective() )->get_function() ) ) &&
        ( of->get_linear_coefficient( of->is_active(
           nub->get_modulation_start_down() ) ) == 20 ) ,
        "rule cost through the Objective: the setter does not give the "
        "cost whose term is in the Objective" );
 delete nub;

 nub = new_rules_NU( m );
 generate_from_file( nub , "TUBCfg-T.txt" );
 thrown = false;
 try {
  nub->set_down_modulation_start_costs( Block::MF_dbl_sp( c ) );
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown && nub->get_down_modulation_start_cost().empty() ,
        "rule cost through the Objective: a cost whose term is not in the "
        "Objective is given" );
 delete nub;

 // the costs c given through the Objective to the Variable from x on, after
 // the nuclear DP Solvers, attached, have solved the unit: these, and then
 // the :MILPSolver, have to give the value v
 auto through_obj = [ & ]( const NURules & d , const std::string & cfg ,
                           ColVariable * ( NuclearUnitBlock::* x )( void ) ,
                           const std::vector< double > & c , double v ,
                           const std::string & what ) {
  auto b = new_rules_NU( d );
  generate_from_file( b , cfg );
  std::vector< Solver * > ss;
  for( const auto & sn : NUCLEAR_DP ) {
   ss.push_back( new_DP( sn ) );
   b->register_Solver( ss.back() );
   }
  for( auto s : ss )
   s->compute();
  auto f = static_cast< DQuadFunction * >(
   static_cast< FRealObjective * >( b->get_objective() )->get_function() );
  auto x0 = ( b->*x )();
  DQuadFunction::Vec_FunctionValue vc( c.begin() , c.end() );
  Subset nx( d.T );
  for( Index t = 0 ; t < d.T ; ++t )
   nx[ t ] = f->is_active( x0 + t );
  f->modify_linear_coefficients( std::move( vc ) , std::move( nx ) , false );
  for( std::size_t k = 0 ; k < ss.size() ; ++k ) {
   double dv = std::nan( "" );
   try {
    if( ss[ k ]->compute() == Solver::kOK )
     dv = ss[ k ]->get_ub();
    }
   catch( std::exception & e ) {
    std::cout << NUCLEAR_DP[ k ] << " throws " << e.what() << std::endl;
    }
   check( close( dv , v ) , what + ": " + NUCLEAR_DP[ k ] + " gives " +
          str( dv ) + " instead of " + str( v ) );
   }
  for( auto s : ss )
   b->unregister_Solver( s , true );
  const auto mn = milp_solver( false );
  if( ! mn.empty() ) {
   const double mv = milp_value( b , mn );
   check( close( mv , v ) , what + ": " + mn + " gives " + str( mv ) +
          " instead of " + str( v ) );
   }
  delete b;
  };

 // a nonzero cost given by the setter before generate_objective() gives the
 // term, also in the formulation that does not ask for it
 nub = new_rules_NU( m );
 thrown = false;
 try {
  nub->set_down_modulation_start_costs( Block::MF_dbl_sp( c ) );
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( ( ! thrown ) &&
        ( nub->get_down_modulation_start_cost().size() == m.T ) ,
        "rule cost before the Objective: the setter does not give the cost" );
 generate_from_file( nub , "TUBCfg-T.txt" );
 slv.clear();
 for( const auto & sn : NUCLEAR_DP ) {
  slv.push_back( new_DP( sn ) );
  nub->register_Solver( slv.back() );
  }
 for( std::size_t k = 0 ; k < slv.size() ; ++k ) {
  const auto st = slv[ k ]->compute();
  check( ( st == Solver::kOK ) && close( slv[ k ]->get_ub() , -565 ) ,
         "rule cost before the Objective: " + NUCLEAR_DP[ k ] + " gives " +
         str( slv[ k ]->get_ub() ) + " instead of -565" );
  }
 for( auto s : slv )
  nub->unregister_Solver( s , true );
 if( ! sname.empty() ) {
  const double mv = milp_value( nub , sname );
  check( close( mv , -565 ) , "rule cost before the Objective: " + sname +
         " gives " + str( mv ) + " instead of -565" );
  }
 delete nub;

 // the same unit with modulations of one instant, whose direction does not
 // matter until a cost of the downward steps is given through the
 // Objective: then it does, and the DP and the formulation have to give
 // the value of the enumeration of every schedule
 m.L = 1;
 const std::vector< double > cdn( m.T , 20 ) , none( m.T , 0 );
 through_obj( m , "NUBCfg-T-obj.txt" ,
              & NuclearUnitBlock::get_modulation_down , cdn ,
              brute_force_rules( m , cdn , none , none ) ,
              "rule cost through the Objective, one-instant modulations" );

 // a unit with deep decreases and no cost of them, which a reward of the
 // deep decreases given through the Objective changes
 NURules q = m;
 q.L = 3;
 q.thr = 30;
 q.grad = 8;
 const std::vector< double > cdd( m.T , -50 );
 const double bq = brute_force_rules( q , none , cdd , none );
 check( ! close( bq , brute_force_rules( q , none , none , none ) ) ,
        "deep cost through the Objective: the reward changes no optimum" );
 through_obj( q , "NUBCfg-T-obj.txt" , & NuclearUnitBlock::get_deep_decrease ,
              cdd , bq , "deep cost through the Objective" );
 }

/*--------------------------------------------------------------------------*/
/* A dynamic program refuses to run while the Objective of the unit has
 * Variable that the unit does not price, as a LagBFunction appends those of
 * a relaxed row, whether they came before or after the Solver was
 * registered, and runs again once they are removed. */

static void test_DP_unpriced_variables( void )
{
 NURules d;
 d.T = 6;
 d.lin.assign( d.T , -1 );
 d.cnst.assign( d.T , 0 );
 for( int before = 0 ; before < 2 ; ++before ) {
  const std::string what = std::string( "unpriced Variable " ) +
                           ( before ? "before" : "after" ) + " the Solver";
  ColVariable x;
  auto nub = new_rules_NU( d );
  generate_from_file( nub , "TUBCfg-T.txt" );
  auto of = static_cast< DQuadFunction * >(
   static_cast< FRealObjective * >( nub->get_objective() )->get_function() );
  const auto n = of->get_num_active_var();
  auto add = [ & ]() {
   DQuadFunction::v_coeff_triple a;
   a.push_back( std::make_tuple( & x , 1.0 , 0.0 ) );
   of->add_variables( std::move( a ) , eNoBlck );
   };
  auto slv = Solver::new_Solver( "NuclearUnitExtDPSolver" );
  if( before )
   add();
  nub->register_Solver( slv );
  if( ! before ) {
   check( slv->compute() == Solver::kOK , what + ": the DP does not solve "
          "the unit" );
   add();
   }
  for( int k = 0 ; k < 2 ; ++k ) {
   bool thrown = false;
   try {
    slv->compute();
    }
   catch( std::logic_error & ) {
    thrown = true;
    }
   check( thrown , what + ": the DP runs, " + std::to_string( k ) );
   }
  of->remove_variable( n , eNoBlck );
  int st = Solver::kError;
  try {
   st = slv->compute();
   }
  catch( std::exception & e ) {
   check( false , what + ": the DP throws " + e.what() +
          " after their removal" );
   }
  check( st == Solver::kOK , what + ": the DP does not run after their "
         "removal" );
  nub->unregister_Solver( slv , true );
  delete nub;
  }
 }

/*--------------------------------------------------------------------------*/
/* A change through the Objective that is refused changes nothing: on a
 * unit with a reference schedule, one Modification of the linear term of
 * the power at 0 and of the coefficient of the deviation at 0 (which has
 * to stay 1), and on a nuclear unit with a cost of its downward steps one
 * of the linear term at 0 and of a quadratic coefficient of the downward
 * step at 0, are refused by std::invalid_argument; the linear term of the
 * data is the one before, and so is every coefficient of the Objective. */

static void test_objective_refusal_first( void )
{
 for( int nuclear = 0 ; nuclear < 2 ; ++nuclear ) {
  const std::string what = nuclear ? "refused change, quadratic tail"
                                   : "refused change, deviation";
  ThermalUnitBlock * tub;
  ColVariable * bad;
  if( nuclear ) {
   NURules d;
   d.T = 4;
   d.L = 2;
   d.downc = 3;
   d.lin.assign( d.T , 1 );
   d.cnst.assign( d.T , 0 );
   auto nub = new_rules_NU( d );
   generate_from_file( nub , "TUBCfg-T.txt" );
   bad = nub->get_modulation_down();
   tub = nub;
   }
  else {
   TUData d;
   d.T = 3;
   d.lin.assign( d.T , 1 );
   auto g = new_group( "TU" , true );
   write_TU( g , d );
   put( g , "ReferenceSchedule" , g.getDim( "TimeHorizon" ) , { 2 , 3 , 4 } );
   tub = dynamic_cast< ThermalUnitBlock * >( Block::new_Block( g ) );
   generate_from_file( tub , "TUBCfg-T.txt" );
   bad = nullptr;
   }
  auto of = static_cast< DQuadFunction * >(
   static_cast< FRealObjective * >( tub->get_objective() )->get_function() );
  const auto n = of->get_num_active_var();
  if( ! bad )   // the deviation from the schedule at 0
   tub->for_each_variable_group( [ & ]( const BaseGroup & g ) {
    if( g.get_name() == "v_abs_refschd" )
     g.for_each( [ & ]( Variable & v ) {
      if( ! bad )
       bad = static_cast< ColVariable * >( & v );
      } );
    } );
  check( bad != nullptr , what + ": no Variable to change" );
  if( ! bad ) {
   delete tub;
   continue;
   }
  DQuadFunction::v_coeff lin( n ) , quad( n );
  for( Index i = 0 ; i < n ; ++i ) {
   lin[ i ] = of->get_linear_coefficient( i );
   quad[ i ] = of->get_quadratic_coefficient( i );
   }
  const auto lin0 = lin , quad0 = quad;
  const auto ip = of->is_active( & tub->get_active_power( 0 )[ 0 ] );
  const auto ib = of->is_active( bad );
  lin[ ip ] += 7;
  if( nuclear )
   quad[ ib ] = 1;
  else
   lin[ ib ] = 2;
  bool thrown = false;
  try {
   of->modify_terms( quad.cbegin() , lin.cbegin() , Range( 0 , n ) );
   }
  catch( std::invalid_argument & ) {
   thrown = true;
   }
  check( thrown , what + ": the change is taken" );
  check( tub->get_linear_term()[ 0 ] == lin0[ ip ] , what + ": the linear "
         "term of the data is changed to " +
         str( tub->get_linear_term()[ 0 ] ) );
  bool same = true;
  for( Index i = 0 ; i < n ; ++i )
   same = same && ( of->get_linear_coefficient( i ) == lin0[ i ] ) &&
          ( of->get_quadratic_coefficient( i ) == quad0[ i ] );
  check( same , what + ": the Objective keeps the refused coefficients" );
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* NuclearUnitExtDPSolver on a unit whose output does not change at a stable
 * instant, whose ramps and bounds are not multiples of each other and whose
 * price makes the maximum power optimal for part of the day: the steps of
 * exactly the ramp that reach the maximum power land there as states whose
 * domain is a sliver of a few units in the last place, of equal value up to
 * the rounding. The pruning has to keep one of them per label, or their
 * number grows at each step; with that, the DP keeps at most 1830 states at
 * an instant of this horizon (4085 if the slivers are kept), which the test
 * bounds by 2500, and the schedule has to satisfy the rows. */

static void test_nuclear_DP_sliver_states( void )
{
 NURules d;
 d.T = 228;
 d.minP = 112.05895998887428;
 d.maxP = 280.14739997218567;
 d.ru = 5.602947999443713;
 d.rd = 5.5159607239042874;
 d.su = 140.07369998609283;
 d.sd = 137.89671191385045;
 d.initP = d.minP;
 d.initUD = 140;
 d.minUp = 44;
 d.minDown = 36;
 d.modT = 4;
 d.initMod = 4;
 d.L = 8;
 d.Bv = 3;
 d.day = 96;
 d.C = 2;
 d.V = 1;
 d.A = 1;
 d.mru = d.mrd = 0;
 d.downc = 2;
 d.thr = 238.12528997635781;
 d.grad = 2.7579803619521437;
 d.dcost = 20;
 const double a = 0.001138267847206035;
 d.quad.assign( d.T , a );
 d.suc.assign( d.T , 1516.4476778544661 );
 // the price at which the optimal output of an instant is the maximum one
 // is - 2 a maxP: the price runs from half of it to 1.05 times it
 d.lin.resize( d.T );
 for( Index t = 0 ; t < d.T ; ++t )
  d.lin[ t ] = - 2 * a * d.maxP *
   ( 0.5 + 0.275 * ( 1 - std::cos( 2 * std::numbers::pi * t / 96.0 ) ) );

 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto slv = new NuclearUnitExtDPSolver();
 nub->register_Solver( slv );
 try {
  const auto st = slv->compute();
  check( st == Solver::kOK , "DP slivers: compute() returns " +
         std::to_string( st ) );
  if( st == Solver::kOK ) {
   slv->get_var_solution( nullptr );
   SimpleConfiguration< double > tol( 1e-7 );
   check( nub->is_feasible( true , & tol ) , "DP slivers: the schedule is "
          "not feasible, " + violated_row( nub , 1e-7 ) );
   }
  const auto peak = slv->get_dp_stats().peak;
  check( peak <= 2500 , "DP slivers: " + std::to_string( peak )
         + " states at an instant" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "DP slivers: throws " ) + e.what() );
  }
 nub->unregister_Solver( slv , true );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* NuclearUnitExtDPSolver on a unit off before the horizon whose output
 * crosses its range in 30 ramps, with modulations of up to 31 steps, at
 * prices at which every instant on costs more than 0: the optimal schedule
 * stays off, at the cost 0. Without the bounding the DP keeps thousands of
 * on-states at an instant, all of them more costly than the schedule that
 * stays off; with it, every on-state is removed as soon as it is built,
 * since its value plus the lower bound 0 on the cost of the instants that
 * follow exceeds that schedule. */

static void test_nuclear_DP_bounding( void )
{
 NURules d;
 d.T = 96;
 d.minP = 100;
 d.maxP = 400;
 d.ru = d.rd = 10;
 d.su = d.sd = 150;
 d.initUD = -100;
 d.minUp = 8;
 d.minDown = 8;
 d.modT = 4;
 d.initMod = 4;
 d.L = 31;
 d.day = 96;
 d.C = 2;
 d.mru = d.mrd = 0;
 d.downc = 2;
 d.quad.assign( d.T , 1e-4 );
 d.suc.assign( d.T , 1000 );
 d.lin.resize( d.T );
 for( Index t = 0 ; t < d.T ; ++t )
  d.lin[ t ] = 5 + 3 * std::sin( 2 * std::numbers::pi * t / 96.0 );

 auto nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto slv = new NuclearUnitExtDPSolver();
 nub->register_Solver( slv );
 try {
  const auto st = slv->compute();
  check( st == Solver::kOK , "DP bounding: compute() returns " +
         std::to_string( st ) );
  if( st == Solver::kOK ) {
   check( slv->get_var_value() == 0 , "DP bounding: the value is " +
          std::to_string( slv->get_var_value() ) + " instead of 0" );
   slv->get_var_solution( nullptr );
   SimpleConfiguration< double > tol( 1e-7 );
   check( nub->is_feasible( true , & tol ) , "DP bounding: the schedule is "
          "not feasible, " + violated_row( nub , 1e-7 ) );
   }
  const auto & z = slv->get_dp_stats();
  check( ( z.kept == 0 ) && ( z.bounded > 0 ) , "DP bounding: "
         + std::to_string( z.kept ) + " states kept, "
         + std::to_string( z.bounded ) + " bounded" );
  }
 catch( std::exception & e ) {
  check( false , std::string( "DP bounding: throws " ) + e.what() );
  }
 nub->unregister_Solver( slv , true );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The domination within dblDomEps [see ThermalUnitDPSolverBase]: (i) the
 * parameter by name, 0 by default, negative taken as 0; (ii) on random
 * units with the operating rules and on a unit of 96 instants with many
 * states, NuclearUnitExtDPSolver and NuclearUnitDPSolver with dblDomEps 20
 * (TUEDPCfg-eps.txt, NUDPCfg-eps.txt) give a feasible schedule whose value,
 * get_ub(), is not below the optimum of the exact NuclearUnitExtDPSolver,
 * while get_lb() is not above it and not below get_ub() - 20; at least
 * once a state is removed within the slack. */

static void test_nuclear_DP_dom_eps( void )
{
 for( const std::string sn : { "NuclearUnitExtDPSolver" ,
                               "NuclearUnitDPSolver" } ) {
  auto slv = Solver::new_Solver( sn );
  const auto i = slv->dbl_par_str2idx( "dblDomEps" );
  check( ( i == ThermalUnitDPSolverBase::dblDomEps ) &&
         ( slv->get_dflt_dbl_par( i ) == 0 ) &&
         ( slv->get_dbl_par( i ) == 0 ) &&
         ( slv->dbl_par_idx2str( i ) == "dblDomEps" ) ,
         "dblDomEps of " + sn + ": not the parameter by name" );
  slv->set_par( i , -1.0 );
  check( slv->get_dbl_par( i ) == 0 , "dblDomEps of " + sn + ": a "
         "negative value is not 0" );
  slv->set_par( i , 3.0 );
  check( slv->get_dbl_par( i ) == 3 , "dblDomEps of " + sn + ": not set" );
  delete slv;
  }

 unsigned long long within = 0;
 int compared = 0;
 auto run = [ & ]( const NURules & d , const std::string & what ) {
  auto nub = new_rules_NU( d );
  generate_from_file( nub , "TUBCfg-T.txt" );
  auto ex = new NuclearUnitExtDPSolver();
  nub->register_Solver( ex );
  if( ex->compute() != Solver::kOK ) {
   nub->unregister_Solver( ex , true );
   delete nub;
   return;
   }
  const double z = ex->get_ub();
  ++compared;
  for( const std::string sn : { "NuclearUnitExtDPSolver TUEDPCfg-eps.txt" ,
                                "NuclearUnitDPSolver NUDPCfg-eps.txt" } ) {
   auto slv = new_DP( sn );
   nub->register_Solver( slv );
   const auto st = slv->compute();
   const double tol = 1e-6 * std::max( 1.0 , std::abs( z ) );
   const double lb = slv->get_lb() , ub = slv->get_ub();
   check( ( st == Solver::kOK ) && ( lb <= z + tol ) && ( z <= ub + tol ) &&
          ( ub - lb <= 20 + tol ) && ( slv->get_var_value() == ub ) ,
          "dblDomEps, " + what + ", " + sn + ": [ " + str( lb ) + " , " +
          str( ub ) + " ] with the optimum " + str( z ) );
   if( st == Solver::kOK ) {
    slv->get_var_solution( nullptr );
    SimpleConfiguration< double > ftol( 1e-7 );
    check( nub->is_feasible( true , & ftol ) , "dblDomEps, " + what + ", " +
           sn + ": the schedule is not feasible, " +
           violated_row( nub , 1e-7 ) );
    }
   if( auto e = dynamic_cast< NuclearUnitExtDPSolver * >( slv ) )
    within += e->get_dp_stats().slack;
   nub->unregister_Solver( slv , true );
   }
  nub->unregister_Solver( ex , true );
  delete nub;
  };

 for( int i = 0 ; i < 80 ; ++i ) {
  const auto d = random_rules( 5000 + i , false );
  run( d , "random " + std::to_string( i ) + " (" + describe( d ) + ")" );
  }

 NURules d;
 d.T = 96;
 d.minP = 100;
 d.maxP = 400;
 d.ru = d.rd = 10;
 d.su = d.sd = 150;
 d.initUD = 10;
 d.initP = 300;
 d.minUp = 8;
 d.minDown = 8;
 d.modT = 4;
 d.initMod = 4;
 d.L = 3;
 d.day = 48;
 d.C = 2;
 d.mru = d.mrd = 2;
 d.downc = 2;
 d.quad.assign( d.T , 1e-3 );
 d.suc.assign( d.T , 1000 );
 d.lin.resize( d.T );
 for( Index t = 0 ; t < d.T ; ++t )
  d.lin[ t ] = -1 + 3 * std::sin( 2 * std::numbers::pi * t / 48.0 );
 run( d , "96 instants" );

 check( compared > 40 , "dblDomEps: only " + std::to_string( compared ) +
        " units compared" );
 check( within > 0 , "dblDomEps: no state removed within the slack" );
 }

/*--------------------------------------------------------------------------*/
/* NuclearUnitDPSolver, serial, with 1, 2 and 8 threads and with
 * intBoundPrune 1 and 2 [see NUCLEAR_DP],
 * against NuclearUnitExtDPSolver and the :MILPSolver. (i) Its parameters:
 * intParMinN by name, with default TUDPS_PAR_MIN_N, and intMaxThread, set
 * and read back. (ii) Random units with the operating rules (bands, deep
 * decreases, daily limits of the modulations, of the start-ups and of the
 * deep decreases, stability after a start-up, modulations of up to 3
 * steps, which the horizon may cut, stability ramps, initial lockout, on or
 * off before the horizon, quadratic costs, an outage) in the T
 * formulation: every Solver gives the value of NuclearUnitExtDPSolver and
 * of the :MILPSolver, its schedule satisfies the rows [see check_DP()], and
 * the schedules of the parallel variants are that of the serial one. (iii)
 * The Solvers attached to a unit with rewarded reserves and bands follow
 * the changes of the linear term, of the price of the reserve, of
 * InitialPower and of the availability, the commitment fixed on and off, a
 * modulation fixed to 1 and to 0 and freed: after each one the value of
 * each is that of new Solvers and of the :MILPSolver, and its Solution is
 * feasible. (iv) Before the generation, the Solvers attached follow a
 * change of InitUpDownTime. (v) Three copies of the unit [see
 * UnitBlock::replicate()] give the value of one copy. (vi) A unit on
 * before the horizon whose ramp-down from InitialPower cannot reach its
 * maximum power at 0, and which cannot shut down at 0, is infeasible. */

/// the schedule (output, commitment, modulation) that the DP Solver sn
/// writes in the Variable of the unit, empty if it does not solve it

static std::vector< double > nuclear_DP_schedule( NuclearUnitBlock * nub ,
                                                  const std::string & sn )
{
 std::vector< double > x;
 auto slv = new_DP( sn );
 nub->register_Solver( slv );
 try {
  if( slv->compute() == Solver::kOK ) {
   slv->get_var_solution();
   auto p = nub->get_active_power( 0 );
   auto u = nub->get_commitment( 0 );
   auto m = nub->get_modulation();
   for( Index t = 0 ; t < nub->get_time_horizon() ; ++t ) {
    x.push_back( p[ t ].get_value() );
    x.push_back( u[ t ].get_value() );
    x.push_back( m ? m[ t ].get_value() : 0.0 );
    }
   }
  }
 catch( std::exception & e ) {
  check( false , sn + ": the schedule throws " + e.what() );
  }
 nub->unregister_Solver( slv , true );
 return( x );
 }

static void test_nuclear_base_DP( void )
{
 // (i) the parameters- - - - - - - - - - - - - - - - - - - - - - - - - - -
 {
  auto slv = new_DP( "NuclearUnitDPSolver" );
  auto ext = new_DP( "NuclearUnitExtDPSolver" );
  check( slv && ext , "base DP: a nuclear DP Solver is not in the factory" );
  if( slv && ext ) {
   const auto i = slv->int_par_str2idx( "intParMinN" );
   check( ( i == NuclearUnitDPSolver::intParMinN ) &&
          ( slv->int_par_idx2str( i ) == "intParMinN" ) ,
          "base DP: intParMinN is not found by its name" );
   check( ( slv->get_dflt_int_par( i ) == TUDPS_PAR_MIN_N ) &&
          ( slv->get_int_par( i ) == TUDPS_PAR_MIN_N ) ,
          "base DP: intParMinN is not TUDPS_PAR_MIN_N by default" );
   check( slv->get_num_int_par() ==
          Solver::idx_type( NuclearUnitDPSolver::intLastAlgParTUDPS ) ,
          "base DP: not two int parameters more than a Solver" );
   check( ext->get_num_int_par() ==
          Solver::idx_type( NuclearUnitExtDPSolver::intLastAlgParTUEDPS ) ,
          "ext DP: not six int parameters more than a Solver" );
   // the parameters of the run-length DP: names, defaults, read back
   const std::vector< std::pair< std::string , int > > xp = {
    { "intWCtg" , 1 } , { "intWCtgMinStates" , 4 } ,
    { "intCBMinStates" , 0 } , { "intTrimDomination" , 0 } ,
    { "intBoundPrune" , 1 } , { "intDomination" , 1 } };
   for( const auto & [ name , dflt ] : xp ) {
    const auto k = ext->int_par_str2idx( name );
    check( ( k != Inf< Solver::idx_type >() ) &&
           ( ext->int_par_idx2str( k ) == name ) ,
           "ext DP: " + name + " is not found by its name" );
    if( k == Inf< Solver::idx_type >() )
     continue;
    check( ( ext->get_dflt_int_par( k ) == dflt ) &&
           ( ext->get_int_par( k ) == dflt ) ,
           "ext DP: " + name + " is not " + std::to_string( dflt ) +
           " by default" );
    ext->set_par( k , 1 - dflt );
    check( ext->get_int_par( k ) == 1 - dflt ,
           "ext DP: " + name + " is not read back" );
    ext->set_par( k , dflt );
    }
   check( slv->get_int_par( Solver::intMaxThread ) == 1 ,
          "base DP: intMaxThread is not 1 (serial) by default" );
   slv->set_par( i , 5 );
   slv->set_par( Solver::intMaxThread , 3 );
   check( ( slv->get_int_par( i ) == 5 ) &&
          ( slv->get_int_par( Solver::intMaxThread ) == 3 ) ,
          "base DP: intParMinN and intMaxThread are not read back" );
   const auto j = slv->str_par_str2idx( "strAStarScheme" );
   check( ( j == NuclearUnitDPSolver::strAStarScheme ) &&
          ( slv->str_par_idx2str( j ) == "strAStarScheme" ) ,
          "base DP: strAStarScheme is not found by its name" );
   check( ( slv->get_dflt_str_par( j ) == "batch" ) &&
          ( slv->get_str_par( j ) == "batch" ) ,
          "base DP: strAStarScheme is not batch by default" );
   check( slv->get_num_str_par() == ext->get_num_str_par() + 1 ,
          "base DP: not one string parameter more than the ext DP" );
   slv->set_par( j , std::string( "astar" ) );
   check( slv->get_str_par( j ) == "astar" ,
          "base DP: strAStarScheme is not read back" );
   // a name that is no search, and a search without the canonical path
   for( const std::string bad : { "IDAStar" , "spastar" } ) {
    bool thrown = false;
    try {
     slv->set_par( j , std::string( bad ) );
     }
    catch( std::invalid_argument & ) {
     thrown = true;
     }
    check( thrown && ( slv->get_str_par( j ) == "astar" ) ,
           "base DP: strAStarScheme " + bad + " is taken" );
    }
   }
  delete slv;
  delete ext;
  }

 // (ii) random units with the operating rules - - - - - - - - - - - - - - -
 int done = 0;
 for( int i = 0 ; i < 80 ; ++i ) {
  NURules d;
  d.T = rnd( 3 , 7 );
  d.ru = rnd( 1 , 4 ) * 5;
  d.rd = rnd( 1 , 4 ) * 5;
  d.su = rnd( 2 , 5 ) * 10;
  d.sd = rnd( 2 , 5 ) * 10;
  d.initUD = rnd( 0 , 1 ) ? rnd( 1 , 4 ) : - rnd( 0 , 4 );
  d.initP = rnd( 2 , 5 ) * 10;
  d.minUp = rnd( 1 , 3 );
  d.minDown = rnd( 1 , 3 );
  d.modT = rnd( 2 , 4 );
  d.initMod = rnd( 1 , int( d.modT ) );
  d.L = rnd( 1 , 3 );
  if( rnd( 0 , 1 ) )
   d.Bv = rnd( 1 , 3 );
  if( rnd( 0 , 1 ) ) {
   d.day = rnd( 2 , 4 );
   d.C = rnd( 0 , 2 );
   d.V = rnd( 0 , 2 );
   }
  if( rnd( 0 , 1 ) ) {
   d.mru = rnd( 0 , int( d.ru ) );
   d.mrd = rnd( 0 , int( d.rd ) );
   }
  if( rnd( 0 , 2 ) == 0 )
   d.bands = { 25 , 38 };
  if( rnd( 0 , 2 ) == 0 ) {
   d.thr = 30;
   d.dcost = rnd( 0 , 20 );
   if( d.day )
    d.A = rnd( 0 , 1 );
   }
  if( rnd( 0 , 1 ) )
   d.downc = rnd( 1 , 10 );
  for( Index t = 0 ; t < d.T ; ++t ) {
   d.lin.push_back( rnd( -8 , 4 ) );
   d.cnst.push_back( rnd( 0 , 99 ) );
   d.suc.push_back( rnd( 0 , 150 ) );
   }
  if( rnd( 0 , 1 ) )
   d.quad.assign( d.T , 0.01 * rnd( 0 , 4 ) );
  if( rnd( 0 , 4 ) == 0 ) {
   d.av.assign( d.T , 1 );
   d.av[ rnd( 0 , int( d.T ) - 1 ) ] = 0;
   }
  const auto what = "base DP, random rules " + std::to_string( i );

  NuclearUnitBlock * nub = nullptr;
  try {
   nub = new_rules_NU( d );
   generate_from_file( nub , "TUBCfg-T.txt" );
   }
  catch( std::exception & ) {   // data that NuclearUnitBlock refuses
   delete nub;
   continue;
   }
  const double v = rules_DP_value( nub );
  if( std::isnan( v ) ) {       // rules that the DP Solvers refuse
   delete nub;
   continue;
   }
  ++done;
  const auto ms = milp_solver( ! d.quad.empty() );
  if( ! ms.empty() ) {
   const auto vm = milp_value( nub , ms );
   check( ( vm == v ) || close( vm , v ) , what + ": " + ms + " gives " +
          str( vm ) + " and the DP " + str( v ) );
   }
  for( const auto & sn : NUCLEAR_DP )
   if( sn != NUCLEAR_DP.front() )
    check_DP( nub , sn , v , what );
  if( v < INF ) {
   // the parallel variants against the serial ones: the economic
   // dispatches on threads, and the batch A* on 8 threads against A*
   // each variant on threads against the serial one it parallelizes
   const std::string serial = "NuclearUnitDPSolver";
   const std::string serial2 = "NuclearUnitDPSolver NUDPCfg-b2.txt";
   const auto x0 = nuclear_DP_schedule( nub , serial );
   const auto x2 = nuclear_DP_schedule( nub , serial2 );
   for( const auto & [ sn , ref ] :
         std::vector< std::pair< std::string , std::string > >{
          { "NuclearUnitDPSolver NUDPCfg-1.txt" , serial } ,
          { "NuclearUnitDPSolver NUDPCfg-2.txt" , serial } ,
          { "NuclearUnitDPSolver NUDPCfg-8.txt" , serial } ,
          { "NuclearUnitDPSolver NUDPCfg-b2-8.txt" , serial2 } } ) {
    const auto & xr = ( ref == serial ) ? x0 : x2;
    const auto x = nuclear_DP_schedule( nub , sn );
    bool same = ( x.size() == xr.size() );
    for( std::size_t k = 0 ; same && ( k < x.size() ) ; ++k )
     same = std::abs( x[ k ] - xr[ k ] ) <= 1e-9;
    check( same , what + ", " + sn + ": the schedule is not that of " +
           ref );
    }
   }
  delete nub;
  }
 check( done >= 20 , "base DP: only " + std::to_string( done ) +
        " random units with the rules are solved" );

 // (iii) the Solvers attached follow the changes- - - - - - - - - - - - - -
 TUData d;
 d.nuclear = true;
 d.T = 6;
 d.minP = 2;
 d.maxP = 10;
 d.ru = d.rd = 4;
 d.su = d.sd = 8;
 d.initUD = 3;
 d.initP = 6;
 d.minUp = d.minDown = 2;
 d.modT = 3;
 d.initMod = 2;
 d.mru = d.mrd = 1;
 d.bands = { 4 , 7 };
 d.lin = { -3 , 2 , -4 , 1 , -2 , 3 };
 d.cnst.assign( d.T , 4 );
 d.suc.assign( d.T , 5 );
 d.prho.assign( d.T , 0.2 );
 d.prc.assign( d.T , -1 );
 const auto ms = milp_solver();
 SimpleConfiguration< double > tol( 1e-7 );
 {
  auto tub = new_TU( d );
  generate_all( tub );
  auto nub = static_cast< NuclearUnitBlock * >( tub );
  std::vector< Solver * > dps;
  for( const auto & sn : NUCLEAR_DP ) {
   dps.push_back( new_DP( sn ) );
   tub->register_Solver( dps.back() );
   }
  const auto resolve = [ & ]( const std::string & when ) {
   const auto what = "base DP, " + when;
   const double ref = nuclear_DP_value( nub );
   if( ! ms.empty() ) {
    const auto vm = milp_value( tub , ms );
    check( ( std::isnan( ref ) && ( vm == INF ) ) || close( vm , ref ) ,
           what + ": " + ms + " gives " + str( vm ) + " and the DP " +
           str( ref ) );
    }
   for( std::size_t i = 0 ; i < dps.size() ; ++i ) {
    int st = Solver::kError;
    try {
     st = dps[ i ]->compute();
     }
    catch( std::exception & e ) {
     check( false , what + ", " + NUCLEAR_DP[ i ] + ": throws " + e.what() );
     continue;
     }
    if( std::isnan( ref ) ) {
     check( st == Solver::kInfeasible , what + ", " + NUCLEAR_DP[ i ] +
            ": infeasible expected, status " + std::to_string( st ) );
     continue;
     }
    check( ( st == Solver::kOK ) && close( dps[ i ]->get_ub() , ref ) ,
           what + ", " + NUCLEAR_DP[ i ] + ": the warm value " +
           str( dps[ i ]->get_ub() ) + " instead of " + str( ref ) );
    if( st == Solver::kOK ) {
     auto sol = dps[ i ]->get_Solution();
     check( sol && tub->is_sol_feasible( sol , & tol ) ,
            what + ", " + NUCLEAR_DP[ i ] + ": the Solution is not "
            "feasible" );
     delete sol;
     }
    }
   };
  resolve( "at the start" );

  std::vector< double > val = { 3 , -5 , 2 };
  tub->set_linear_term( Block::MF_dbl_sp( val ) , Range( 1 , 4 ) );
  resolve( "linear term changed" );

  val.assign( d.T , -2.5 );
  tub->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( val ) ,
                                          Range( 0 , d.T ) );
  resolve( "reserve price changed" );

  // within the band of the initial output, (4,7], as the NuclearUnitBlock
  // does not let it move to another band after its rows are generated
  val = { 5 };
  tub->set_initial_power( Block::MF_dbl_sp( val ) , Range( 0 , 1 ) );
  resolve( "InitialPower changed" );

  // at least the start-up limit over the maximum power, which the
  // ThermalUnitBlock requires of the operational bounds
  val = { 0.8 };
  tub->set_availability( Block::MF_dbl_sp( val ) , Range( 2 , 3 ) );
  resolve( "availability changed" );

  auto u = tub->get_commitment( 0 );
  u[ 3 ].set_value( 0 );
  u[ 3 ].is_fixed( true );
  resolve( "commitment fixed off at 3" );
  u[ 3 ].is_fixed( false );
  u[ 4 ].set_value( 1 );
  u[ 4 ].is_fixed( true );
  resolve( "commitment fixed on at 4" );
  u[ 4 ].is_fixed( false );

  if( auto m = nub->get_modulation() ) {
   for( double mv : { 1.0 , 0.0 } ) {
    m[ 1 ].set_value( mv );
    m[ 1 ].is_fixed( true );
    resolve( "modulation fixed to " + str( mv ) + " at 1" );
    m[ 1 ].is_fixed( false );
    }
   resolve( "modulation freed" );
   }
  else
   check( false , "base DP: no modulation Variable" );

  for( auto s : dps )
   tub->unregister_Solver( s , true );
  delete tub;
  }

 // (iv) InitUpDownTime before the generation - - - - - - - - - - - - - - -
 {
  auto tub = new_TU( d );
  auto nub = static_cast< NuclearUnitBlock * >( tub );
  std::vector< Solver * > dps;
  for( const auto & sn : NUCLEAR_DP ) {
   dps.push_back( new_DP( sn ) );
   tub->register_Solver( dps.back() );
   dps.back()->compute();
   }
  std::vector< int > ud = { -3 };
  tub->set_init_updown_time( Block::MF_int_sp( ud ) , Range( 0 , 1 ) );
  const double ref = nuclear_DP_value( nub );
  for( std::size_t i = 0 ; i < dps.size() ; ++i ) {
   const auto st = dps[ i ]->compute();
   check( ( st == Solver::kOK ) && close( dps[ i ]->get_ub() , ref ) ,
          "base DP, InitUpDownTime changed, " + NUCLEAR_DP[ i ] +
          ": the warm value " + str( dps[ i ]->get_ub() ) + " instead of " +
          str( ref ) );
   }
  for( auto s : dps )
   tub->unregister_Solver( s , true );
  delete tub;
  }

 // (v) three copies- - - - - - - - - - - - - - - - - - - - - - - - - - - -
 {
  auto one = new_TU( d );
  const double v1 = nuclear_DP_value( static_cast< NuclearUnitBlock * >(
                                                                  one ) );
  delete one;
  auto tub = new_TU( d );
  tub->replicate( 3 );
  generate_all( tub );
  check_all_DP( tub , v1 , "base DP, three copies" );
  delete tub;
  }

 // (vi) the inverted domain at 0- - - - - - - - - - - - - - - - - - - - - -
 {
  TUData z;
  z.nuclear = true;
  z.T = 3;
  z.minP = 10;
  z.maxP = 50;
  z.ru = z.rd = 10;
  z.su = z.sd = 40;
  z.mru = z.mrd = 10;
  z.initP = 70;
  z.initUD = 5;
  z.lin = { -1 , -1 , -1 };
  auto tub = new_TU( z );
  for( const auto & sn : NUCLEAR_DP ) {
   auto slv = new_DP( sn );
   tub->register_Solver( slv );
   int st = Solver::kError;
   try {
    st = slv->compute();
    }
   catch( std::exception & ) {}   // the unit may be refused as data
   check( st != Solver::kOK , "base DP, inverted domain at 0, " + sn +
          ": status " + std::to_string( st ) );
   tub->unregister_Solver( slv , true );
   }
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------------ THE CONVERSION UNIT -----------------------------*/
/*--------------------------------------------------------------------------*/
/* The data of a ConversionUnitBlock as the tests write it: the data over
 * the instants and the generators (or rows, or ramps) are row-major
 * vectors of size T times the second dimension, an empty vector is not
 * written. */

struct CUData {
 Index T = 1;                     // time horizon
 Index G = 1;                     // generators
 Index M = 0;                     // operating rows
 Index K = 0;                     // ramp combinations, 0 = no RampMatrix
 std::vector< double > minP;      // [ T ][ G ]
 std::vector< double > maxP;      // [ T ][ G ]
 std::vector< double > A;         // [ M ][ G ]
 std::vector< double > lhs;       // [ T ][ M ]
 std::vector< double > rhs;       // [ T ][ M ]
 std::vector< double > rampM;     // [ K ][ G ]
 std::vector< double > rup;       // [ T ][ K or G ]
 std::vector< double > rdn;       // [ T ][ K or G ]
 std::vector< double > sul;       // StartUpLimit [ T ][ G ]
 std::vector< double > sdl;       // ShutDownLimit [ T ][ G ]
 std::vector< double > prho;      // [ T ][ G ]
 std::vector< double > prc;       // PrimarySpinningReserveCost [ T ][ G ]
 std::vector< double > D;         // [ G ][ G ]
 std::vector< double > lin;       // [ T ][ G ]
 std::vector< double > quad;      // [ T ][ G ]
 std::vector< double > cnst;      // [ T ]
 std::vector< double > suc;       // [ T ]
 std::vector< double > sdc;       // [ T ]
 std::vector< double > fc;        // FixedConsumption [ T ]
 std::vector< double > ihc;       // InertiaCommitment [ T ]
 std::vector< double > initP;     // [ G ]
 int initUD = -1;
 unsigned int minUp = 1;
 unsigned int minDown = 1;
 unsigned int cg = 0;             // CommitmentGenerator
 double scale = 1;
 Index ni = 0;                    // NumberIntervals, 0 = not written
 std::vector< unsigned long long > ci;  // ChangeIntervals [ ni ]
 Index An = 0;                    // first dimension of a [ An ][ M ][ G ]
                                  // OperatingMatrix, 0 = [ M ][ G ]
 std::vector< unsigned int > delay;  // Delay [ G ]
 std::vector< int > cyclic;       // CyclicDelay [ G ]
 std::vector< double > idp;       // InitialDelayedPower [ H ][ G ]
 unsigned int modules = 0;        // Modules, 0 = not written
 unsigned int initK = 0;          // InitialCommitment, 0 = not written
 double invCost = 0;              // InvestmentCost, 0 = not written
 double minX = 0;                 // MinCapacityDesign, 0 = not written
 double maxX = -1;                // MaxCapacityDesign, -1 = not written
 };

/*--------------------------------------------------------------------------*/
/// a vector of n copies of the values v (a row repeated over the instants)

static std::vector< double > rep( Index n , const std::vector< double > & v )
{
 std::vector< double > r;
 for( Index i = 0 ; i < n ; ++i )
  r.insert( r.end() , v.begin() , v.end() );
 return( r );
 }

/*--------------------------------------------------------------------------*/

static void write_CU( netCDF::NcGroup g , const CUData & d )
{
 g.putAtt( "type" , "ConversionUnitBlock" );
 auto TH = g.getDim( "TimeHorizon" );
 if( TH.isNull() )
  TH = g.addDim( "TimeHorizon" , d.T );
 auto NG = g.addDim( "NumberGenerators" , d.G );
 netCDF::NcDim NM , NK = NG , NI;
 if( d.M )
  NM = g.addDim( "NumberOperatingRows" , d.M );
 if( d.ni ) {
  NI = g.addDim( "NumberIntervals" , d.ni );
  g.addVar( "ChangeIntervals" , netCDF::NcUint64() , NI ).putVar(
                                                             d.ci.data() );
  }
 if( d.K )
  NK = g.addDim( "NumberRampRows" , d.K );

 auto opt = [ & ]( const std::string & n , const netCDF::NcDim & a ,
                   const netCDF::NcDim & b ,
                   const std::vector< double > & v ) {
  if( ! v.empty() )
   put( g , n , { a , b } , v );
  };
 auto opt_t = [ & ]( const std::string & n ,
                     const std::vector< double > & v ) {
  if( ! v.empty() )
   put( g , n , TH , v );
  };

 opt( "MinPower" , TH , NG , d.minP );
 opt( "MaxPower" , TH , NG , d.maxP );
 if( d.M ) {
  if( d.An ) {  // indexed over the instants too
   netCDF::NcDim N0 = ( d.An == d.T ) ? TH :
                      ( ( d.An == d.ni ) ? NI : g.addDim( "OneOrOther" ,
                                                          d.An ) );
   put( g , "OperatingMatrix" , { N0 , NM , NG } , d.A );
   }
  else
   opt( "OperatingMatrix" , NM , NG , d.A );
  opt( "OperatingLHS" , TH , NM , d.lhs );
  opt( "OperatingRHS" , TH , NM , d.rhs );
  }
 if( d.K )
  opt( "RampMatrix" , NK , NG , d.rampM );
 opt( "DeltaRampUp" , TH , NK , d.rup );
 opt( "DeltaRampDown" , TH , NK , d.rdn );
 opt( "StartUpLimit" , TH , NG , d.sul );
 opt( "ShutDownLimit" , TH , NG , d.sdl );
 opt( "PrimaryRho" , TH , NG , d.prho );
 opt( "ReserveDirection" , NG , NG , d.D );
 opt( "PrimarySpinningReserveCost" , TH , NG , d.prc );
 opt( "LinearTerm" , TH , NG , d.lin );
 opt( "QuadTerm" , TH , NG , d.quad );
 opt_t( "ConstTerm" , d.cnst );
 opt_t( "StartUpCost" , d.suc );
 opt_t( "ShutDownCost" , d.sdc );
 opt_t( "FixedConsumption" , d.fc );
 opt_t( "InertiaCommitment" , d.ihc );
 if( ! d.initP.empty() )
  put( g , "InitialPower" , NG , d.initP );
 put_int( g , "InitUpDownTime" , d.initUD );
 put_uint( g , "MinUpTime" , d.minUp );
 put_uint( g , "MinDownTime" , d.minDown );
 if( d.cg )
  put_uint( g , "CommitmentGenerator" , d.cg );
 if( d.scale != 1 )
  put( g , "Scale" , d.scale );
 if( d.modules )
  put_uint( g , "Modules" , d.modules );
 if( d.invCost != 0 ) {
  put( g , "InvestmentCost" , d.invCost );
  if( d.minX != 0 )
   put( g , "MinCapacityDesign" , d.minX );
  if( d.maxX != -1 )
   put( g , "MaxCapacityDesign" , d.maxX );
  }
 if( d.initK )
  put_uint( g , "InitialCommitment" , d.initK );
 if( ! d.delay.empty() )
  g.addVar( "Delay" , netCDF::NcUint() , NG ).putVar( d.delay.data() );
 if( ! d.cyclic.empty() )
  put_int( g , "CyclicDelay" , NG , d.cyclic );
 if( ! d.idp.empty() )
  put( g , "InitialDelayedPower" ,
       { g.addDim( "NumberDelayedInstants" , d.idp.size() / d.G ) , NG } ,
       d.idp );
 }

/*--------------------------------------------------------------------------*/
/// a ConversionUnitBlock with the data d, read from netCDF

static ConversionUnitBlock * new_CU( const CUData & d )
{
 auto g = new_group( "CU" , true );
 write_CU( g , d );
 auto cub = dynamic_cast< ConversionUnitBlock * >( Block::new_Block( g ) );
 if( ! cub )
  throw( std::logic_error( "new_CU: no ConversionUnitBlock built" ) );
 return( cub );
 }

/*--------------------------------------------------------------------------*/
/* The outputs given per generator: those of a ConversionUnitBlock, whose two
 * generators are on the electricity and on the heat, the second with
 * efficiency 0.9, through the netCDF group and back; given over three
 * generators, they are refused by UnitBlock::check_outputs(). */

static void test_carriers_conversion_outputs( void )
{
 for( const Index og : { 2 , 3 } ) {
  CUData d;
  d.G = 2;
  d.minP = { 0 , 0 };
  d.maxP = { 100 , 125 };
  d.lin = { 40 , 0 };
  d.initP = { 0 , 0 };
  auto g = new_group( "CUout" , true );
  write_CU( g , d );
  auto NO = g.addDim( "NumberOutputs" , 1 );
  auto OG = g.addDim( "OutputGenerators" , og );
  std::vector< const char * > carriers{ "electricity" , "heat" , "gas" };
  g.addVar( "OutputCarrier" , netCDF::NcString() , { OG , NO } ).putVar(
							     carriers.data() );
  put( g , "OutputEfficiency" , { g.addDim( "OutputTime" , 1 ) , OG , NO } ,
       { 1 , 0.9 , 1 } );
  auto cub = dynamic_cast< ConversionUnitBlock * >( Block::new_Block( g ) );
  bool refused = false;
  try {
   if( cub )
    cub->check_outputs();
   }
  catch( const std::exception & ) {
   refused = true;
   }
  if( og == 3 ) {
   check( refused , "carriers: outputs over three generators of a unit with "
	  "two are not refused" );
   delete cub;
   continue;
   }
  check( cub && ( ! refused ) &&
	 ( cub->get_output_carrier( 0 , 0 ) == "electricity" ) &&
	 ( cub->get_output_carrier( 1 , 0 ) == "heat" ) &&
	 close( cub->get_output_efficiency( 0 , 1 , 0 ) , 0.9 ) ,
	 "carriers: the outputs per generator are not read" );
  if( ! cub )
   continue;
  auto wg = new_group( "CUoutRT" );
  cub->serialize( wg );
  auto back = dynamic_cast< ConversionUnitBlock * >( Block::new_Block( wg ) );
  check( back && ( back->get_output_carrier( 1 , 0 ) == "heat" ) &&
	 close( back->get_output_efficiency( 0 , 1 , 0 ) , 0.9 ) &&
	 close( back->get_output_efficiency( 0 , 0 , 0 ) , 1 ) ,
	 "carriers: the outputs per generator are not written back" );
  delete back;
  delete cub;
  }

 }

/*--------------------------------------------------------------------------*/
/// the value that the first Solver of the BlockSolverConfig in the file
/// cfg finds on the Block b (with its abstract representation): NaN if the
/// Solver is not in the build or finds no value, INF if infeasible

static double cfg_value( Block * b , const std::string & cfg )
{
 auto bsc = dynamic_cast< BlockSolverConfig * >( read_test_cfg( cfg ) );
 if( ! bsc )
  return( std::nan( "" ) );
 for( const auto & s : bsc->get_SolverNames() )
  if( ! Solver::has_Solver( s ) ) {
   delete bsc;
   return( std::nan( "" ) );
   }
 bsc->apply( b );
 bsc->clear();
 double v = std::nan( "" );
 if( ! b->get_registered_solvers().empty() ) {
  auto slv = b->get_registered_solvers().front();
  try {
   const auto status = slv->compute();
   if( ( status == Solver::kOK ) || ( status == Solver::kStopTime ) )
    v = slv->get_var_value();
   else
    if( status == Solver::kInfeasible )
     v = INF;
   if( status == Solver::kOK )
    slv->get_var_solution();
   }
  catch( std::exception & e ) {
   std::cout << cfg << " throws " << e.what() << std::endl;
   }
  }
 bsc->apply( b );
 delete bsc;
 return( v );
 }

/// the optimum of the Block, by the :MILPSolver of ConvMILPBSCfg.txt
static double conv_milp( Block * b ) {
 return( cfg_value( b , "ConvMILPBSCfg.txt" ) );
 }

/// the continuous relaxation, by the :MILPSolver of LPRelaxBSCfg.txt
static double conv_lp( Block * b ) {
 return( cfg_value( b , "LPRelaxBSCfg.txt" ) );
 }

/*--------------------------------------------------------------------------*/
/* The multi-energy instances of the design study: an electric node 0 with
 * demand ( 60 , 120 , 150 , 60 ), a heat node 1 with demand ( 100 , 50 ,
 * 150 , 100 ), a peaker (100 per MWh, 0 to 300) on node 0, a boiler (60 per
 * MWh of heat, 0 to 300) on node 1, a lossless heat store of 100 MWh and
 * +-50 MW on node 1, and a line 1 -> 0 of efficiency 0 that dumps the heat.
 * The combined heat and power plant is either a ThermalUnitBlock on a
 * private node 2 whose output the hyperarcs of the network split into
 * electricity and heat (unit == false, the reference), or a
 * ConversionUnitBlock with its electricity on node 0 and its heat on node 1
 * (unit == true):
 *
 * - bp, back-pressure: heat = 1.25 electricity, electricity in [ 30 , 100 ];
 * - bpres, bp with a primary reserve of 5 on node 0 (and 2), PrimaryRho 0.1
 *   for the plant and 0.5 for the peaker, the heat following the
 *   electricity in the deployment;
 * - bppol, bp with a budget of 177 t of CO2 over all the nodes, 0.5 per MWh
 *   of electricity of the plant, 0.2 for the peaker and 0.25 per MWh of
 *   heat of the boiler;
 * - ec, extraction-condensing: Q = e + 0.15 h in [ 30 , 100 ], e >= 0.8 h,
 *   h <= 80, at 40 per unit of Q;
 * - vx, the polygon of ec as the convex combination of its vertices, one
 *   hyperarc each (unit == true gives ec).
 *
 * The plant costs 100 per instant on and 500 per start-up and is on before
 * the horizon; the optima, by hand and by an independent MILP, are 21700,
 * 21700, 22350, 28900 and 28900. */

static UCBlock * multi_energy_UC( const std::string & name , bool unit )
{
 const Index T = 4;
 const double cm = 0.8 , cv = 0.15 , HMX = 80;
 const std::vector< double > DE = { 60 , 120 , 150 , 60 };
 const std::vector< double > DH = { 100 , 50 , 150 , 100 };
 const bool res = ( name == "bpres" );
 const bool pol = ( name == "bppol" );
 const bool ec = ( name == "ec" ) || ( unit && ( name == "vx" ) );
 const bool vx = ( name == "vx" ) && ( ! unit );

 auto g = new_group( "ME" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 const Index nn = unit ? 2 : 3;
 auto ND = g.addDim( "NumberNodes" , nn );
 g.addDim( "NumberUnits" , 4 );
 const Index ng = unit ? 5 : 4;
 auto NG = g.addDim( "NumberElectricalGenerators" , ng );

 std::vector< double > dem( DE );
 dem.insert( dem.end() , DH.begin() , DH.end() );
 if( ! unit )
  dem.insert( dem.end() , T , 0 );
 put( g , "ActivePowerDemand" , { ND , TH } , dem );
 put_int( g , "GeneratorNode" , NG , unit ? std::vector< int >{ 0 , 1 , 0 ,
                                                                1 , 1 }
                                          : std::vector< int >{ 2 , 0 , 1 ,
                                                                1 } );

 // the lines: ( start , branches ( end , eta ) , min , max , cost )
 struct Line {
  int s;
  std::vector< std::pair< int , double > > br;
  double mn , mx , cost;
  };
 std::vector< Line > L;
 if( ! unit ) {
  if( ec ) {
   L.push_back( { 2 , { { 0 , 1.0 } } , 0 , 100 , 0 } );
   L.push_back( { 2 , { { 0 , cm / ( cm + cv ) } , { 1 , 1 / ( cm + cv ) } } ,
                  0 , ( cm + cv ) * HMX , 0 } );
   }
  else
   if( vx ) {
    const double hx = 30 / ( cm + cv );
    const std::vector< std::pair< double , double > > V = {
     { 30 , 0 } , { 100 , 0 } , { 100 - cv * HMX , HMX } ,
     { cm * HMX , HMX } , { cm * hx , hx } };
    for( const auto & [ p , h ] : V ) {
     Line l{ 2 , { { 0 , p } } , 0 , 1 , 40 * ( p + cv * h ) };
     if( h > 0 )
      l.br.push_back( { 1 , h } );
     L.push_back( l );
     }
    }
   else
    L.push_back( { 2 , { { 0 , 1.0 } , { 1 , 1.25 } } , 0 , 100 , 0 } );
  }
 L.push_back( { 1 , { { 0 , 0.0 } } , 0 , 1000 , 0 } );  // the heat dump

 auto NL = g.addDim( "NumberLines" , L.size() );
 std::vector< int > st , en , id;
 std::vector< double > eta , mn , mx , cost;
 for( Index i = 0 ; i < L.size() ; ++i ) {
  for( const auto & b : L[ i ].br ) {
   st.push_back( L[ i ].s );
   en.push_back( b.first );
   id.push_back( i );
   eta.push_back( b.second );
   }
  mn.push_back( L[ i ].mn );
  mx.push_back( L[ i ].mx );
  cost.push_back( L[ i ].cost );
  }
 if( unit ) {
  put_int( g , "StartLine" , NL , st );
  put_int( g , "EndLine" , NL , en );
  put( g , "Efficiency" , NL , eta );
  }
 else {
  auto NB = g.addDim( "NumberBranches" , st.size() );
  put_int( g , "StartLine" , NB , st );
  put_int( g , "EndLine" , NB , en );
  put_int( g , "HyperArcID" , NB , id );
  put( g , "Efficiency" , NB , eta );
  }
 put( g , "MinPowerFlow" , NL , mn );
 put( g , "MaxPowerFlow" , NL , mx );
 put( g , "NetworkCost" , NL , cost );

 if( res ) {
  g.addDim( "NumberPrimaryZones" , 1 );
  put_int( g , "PrimaryZones" , ND , unit ? std::vector< int >{ 0 , 1 }
                                          : std::vector< int >{ 0 , 1 , 0 } );
  put( g , "PrimaryDemand" , { g.getDim( "NumberPrimaryZones" ) , TH } ,
       std::vector< double >( T , 5 ) );
  }
 if( pol ) {
  auto NP = g.addDim( "NumberPollutants" , 1 );
  auto P1 = g.addDim( "PolOne" , 1 );
  put_int( g , "NumberPollutantZones" , NP , { 1 } );
  std::vector< int > pz( nn , 0 );
  g.addVar( "PollutantZones" , netCDF::NcInt() , { NP , ND } ).putVar(
                                                               pz.data() );
  put( g , "PollutantBudget" , P1 , { 177 } );
  put( g , "PollutantRho" , { P1 , NP , NG } ,
       unit ? std::vector< double >{ 0.5 , 0 , 0.2 , 0.25 , 0 }
            : std::vector< double >{ 0.5 , 0.2 , 0.25 , 0 } );
  }

 // a ThermalUnitBlock with the given data
 auto thermal = [ & ]( netCDF::NcGroup u , double pmin , double pmax ,
                       double lin , double cst , double suc , double prho ) {
  u.putAtt( "type" , "ThermalUnitBlock" );
  put( u , "MinPower" , pmin );
  put( u , "MaxPower" , pmax );
  put( u , "LinearTerm" , lin );
  put( u , "ConstTerm" , cst );
  put( u , "StartUpCost" , suc );
  put( u , "InitialPower" , pmin );
  put_int( u , "InitUpDownTime" , 5 );
  put_uint( u , "MinUpTime" , 1 );
  put_uint( u , "MinDownTime" , 1 );
  if( res && prho > 0 )
   put( u , "PrimaryRho" , prho );
  };

 auto u0 = g.addGroup( "UnitBlock_0" );
 if( ! unit ) {
  if( vx )
   thermal( u0 , 1 , 1 , 0 , 100 , 500 , 0 );
  else
   thermal( u0 , 30 , 100 , 40 , 100 , 500 , 0.1 );
  }
 else {
  CUData d;
  d.T = T;
  d.G = 2;
  d.cnst.assign( T , 100 );
  d.suc.assign( T , 500 );
  d.initUD = 5;
  if( ec ) {
   d.minP = rep( T , { 0 , 0 } );
   d.maxP = rep( T , { 100 , HMX } );
   d.M = 2;
   d.A = { 1 , cv , 1 , - cm };
   d.lhs = rep( T , { 30 , 0 } );
   d.rhs = rep( T , { 100 , INF } );
   d.lin = rep( T , { 40 , 40 * cv } );
   d.initP = { 30 , 0 };
   }
  else {
   d.minP = rep( T , { 30 , 37.5 } );
   d.maxP = rep( T , { 100 , 125 } );
   d.M = 1;
   d.A = { -1.25 , 1 };
   d.lhs = rep( T , { 0 } );
   d.rhs = rep( T , { 0 } );
   d.lin = rep( T , { 40 , 0 } );
   d.initP = { 30 , 37.5 };
   if( res ) {
    d.prho = rep( T , { 0.1 , 0 } );
    d.D = { 1 , 0 , 1.25 , 1 };
    }
   }
  write_CU( u0 , d );
  }

 thermal( g.addGroup( "UnitBlock_1" ) , 0 , 300 , 100 , 0 , 0 , 0.5 );
 thermal( g.addGroup( "UnitBlock_2" ) , 0 , 300 , 60 , 0 , 0 , 0 );

 auto u3 = g.addGroup( "UnitBlock_3" );
 u3.putAtt( "type" , "BatteryUnitBlock" );
 put( u3 , "MinPower" , -50.0 );
 put( u3 , "MaxPower" , 50.0 );
 put( u3 , "MaxStorage" , 100.0 );
 put( u3 , "MinStorage" , 0.0 );
 put( u3 , "InitialStorage" , 0.0 );

 auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
 if( ! uc )
  throw( std::logic_error( "multi_energy_UC: no UCBlock built" ) );
 return( uc );
 }

/*--------------------------------------------------------------------------*/
/* The multi-energy instances with the plant as a ConversionUnitBlock have
 * the optimum of the same instances with the plant written by hyperarcs,
 * which is also the known value: the conversion unit describes exactly
 * what the hyperarcs do, with no private node. With the reserve, the
 * deployment moves the heat with the electricity [see "ReserveDirection"],
 * as the hyperarc does. */

static void test_conversion_multi_energy( void )
{
 const std::vector< std::pair< std::string , double > > cases = {
  { "bp" , 21700 } , { "bpres" , 21700 } , { "bppol" , 22350 } ,
  { "ec" , 28900 } , { "vx" , 28900 } };

 for( const auto & [ name , known ] : cases ) {
  double v[ 2 ];
  for( int unit = 0 ; unit < 2 ; ++unit ) {
   auto uc = multi_energy_UC( name , unit );
   generate_all( uc );
   v[ unit ] = conv_milp( uc );
   delete uc;
   }
  if( std::isnan( v[ 0 ] ) ) {
   std::cout << "multi-energy " << name << ": no :MILPSolver of "
             << "ConvMILPBSCfg.txt, skipped" << std::endl;
   return;
   }
  check( close( v[ 0 ] , known ) , "multi-energy " + name + ": the "
         "hyperarc instance is worth " + str( v[ 0 ] ) + " instead of " +
         str( known ) );
  check( close( v[ 1 ] , v[ 0 ] ) , "multi-energy " + name + ": the "
         "conversion unit is worth " + str( v[ 1 ] ) + " instead of " +
         str( v[ 0 ] ) );
  }
 }

/*--------------------------------------------------------------------------*/
/* A meshed electric network (a triangle of lines with susceptance 5, the
 * line 0 - 2 limited to 40) plus a heat node 3 with no line, a
 * back-pressure plant with its electricity on node 0 and its heat
 * (1.25 times) on node 3, a peaker on node 2 (100 per MWh) and a boiler on
 * node 3 (60 per MWh), demands 100 on nodes 2 and 3 at both instants. The
 * plant is worth 100 + 75 - 40 per MWh of electricity, hence produces all
 * it can: by Kirchhoff's voltage law 2/3 of its output take the line 0 - 2,
 * which caps it at 60 (a transport model would give 80, the cap of the
 * heat demand), so that the optimum is 2 ( 40 60 + 100 40 + 60 25 ) =
 * 15800, in each of the three formulations of the DCNetworkBlock. */

static void test_conversion_meshed_heat( void )
{
 const Index T = 2;
 for( int wf = 0 ; wf < 3 ; ++wf ) {
  auto g = new_group( "MH" , true );
  g.putAtt( "type" , "UCBlock" );
  auto TH = g.addDim( "TimeHorizon" , T );
  auto ND = g.addDim( "NumberNodes" , 4 );
  g.addDim( "NumberUnits" , 3 );
  auto NG = g.addDim( "NumberElectricalGenerators" , 4 );
  put( g , "ActivePowerDemand" , { ND , TH } ,
       { 0 , 0 , 0 , 0 , 100 , 100 , 100 , 100 } );
  put_int( g , "GeneratorNode" , NG , { 0 , 3 , 2 , 3 } );
  auto NL = g.addDim( "NumberLines" , 3 );
  put_int( g , "StartLine" , NL , { 0 , 1 , 0 } );
  put_int( g , "EndLine" , NL , { 1 , 2 , 2 } );
  put( g , "LineSusceptance" , NL , { 5 , 5 , 5 } );
  put( g , "MinPowerFlow" , NL , { -1000 , -1000 , -40 } );
  put( g , "MaxPowerFlow" , NL , { 1000 , 1000 , 40 } );

  CUData d;
  d.T = T;
  d.G = 2;
  d.minP = rep( T , { 30 , 37.5 } );
  d.maxP = rep( T , { 100 , 125 } );
  d.M = 1;
  d.A = { -1.25 , 1 };
  d.lhs = rep( T , { 0 } );
  d.rhs = rep( T , { 0 } );
  d.lin = rep( T , { 40 , 0 } );
  d.initP = { 30 , 37.5 };
  d.initUD = 5;
  write_CU( g.addGroup( "UnitBlock_0" ) , d );
  for( Index i = 1 ; i < 3 ; ++i ) {
   auto u = g.addGroup( "UnitBlock_" + std::to_string( i ) );
   u.putAtt( "type" , "ThermalUnitBlock" );
   put( u , "MaxPower" , 300.0 );
   put( u , "LinearTerm" , i == 1 ? 100.0 : 60.0 );
   put_int( u , "InitUpDownTime" , 5 );
   }

  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  if( ! uc )
   throw( std::logic_error( "meshed heat: no UCBlock built" ) );
  for( auto nb : uc->get_network_blocks() ) {
   SimpleConfiguration< int > f( wf );
   nb->generate_abstract_variables( & f );
   }
  generate_all( uc );
  const double v = conv_milp( uc );
  delete uc;
  if( std::isnan( v ) ) {
   std::cout << "meshed heat: no :MILPSolver of ConvMILPBSCfg.txt, "
             << "skipped" << std::endl;
   return;
   }
  check( close( v , 15800 ) , "meshed heat, " + FORMULATION[ wf ] +
         ": optimum " + str( v ) + " instead of 15800" );
  }
 }

/*--------------------------------------------------------------------------*/
/* Four nodes and no line: an electric node 0 with demand 60, a heat node 1
 * with demand dh, an electric node 2 with demand 50 and a node 3 with
 * demand d3 and no unit. A back-pressure plant (heat = 1.25 electricity,
 * electricity in [ 30 , 100 ], 40 per MWh of electricity and 100 per
 * instant on, on before the horizon) has its electricity on node 0 and its
 * heat on node 1, the only coupling of the two; a peaker (100 per MWh) is
 * on node 0, a boiler (60 per MWh) on node 1 and a unit (20 per MWh) on
 * node 2. One instant. With no line every node is balanced by its own
 * units: the plant is worth 175 - 40 per MWh of electricity, hence runs as
 * far as both of its nodes take, i.e., at min( 60 , dh / 1.25 ), and is
 * off if dh < 37.5, since no line can take the heat away. The optima, by
 * hand and by an independent MILP:
 *
 * - dh = 100: 100 + 40 60 + 60 25 + 20 50 = 5000;
 * - dh = 50: the heat caps the plant at 40, 100 + 40 40 + 100 20 + 1000 =
 *   4700;
 * - dh = 30: the plant is off, 100 60 + 60 30 + 1000 = 8800;
 * - d3 = 10: infeasible, node 3 has no unit;
 *
 * in each formulation of the DCNetworkBlock, with ReferenceNode 0 and 3,
 * after the demand of node 1 is changed from 100 to 30 once the rows are
 * generated, and after the UCBlock is written and read back. */

static netCDF::NcGroup write_UC_islands( double dh , double d3 , Index ref )
{
 auto g = new_group( "IS" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 1 );
 auto ND = g.addDim( "NumberNodes" , 4 );
 g.addDim( "NumberLines" , 0 );  // an unlimited dimension, of size 0
 if( ref > 0 )
  g.addDim( "ReferenceNode" , ref );
 g.addDim( "NumberUnits" , 4 );
 auto NG = g.addDim( "NumberElectricalGenerators" , 5 );
 put( g , "ActivePowerDemand" , { ND , TH } , { 60 , dh , 50 , d3 } );
 put_int( g , "GeneratorNode" , NG , { 0 , 1 , 0 , 1 , 2 } );

 CUData d;
 d.G = 2;
 d.minP = { 30 , 37.5 };
 d.maxP = { 100 , 125 };
 d.M = 1;
 d.A = { -1.25 , 1 };
 d.lhs = { 0 };
 d.rhs = { 0 };
 d.lin = { 40 , 0 };
 d.cnst = { 100 };
 d.initP = { 30 , 37.5 };
 d.initUD = 5;
 write_CU( g.addGroup( "UnitBlock_0" ) , d );

 const std::vector< double > cost = { 100 , 60 , 20 };
 for( Index i = 1 ; i < 4 ; ++i ) {
  auto u = g.addGroup( "UnitBlock_" + std::to_string( i ) );
  u.putAtt( "type" , "ThermalUnitBlock" );
  put( u , "MaxPower" , 300.0 );
  put( u , "LinearTerm" , cost[ i - 1 ] );
  put_int( u , "InitUpDownTime" , 5 );
  }

 return( g );
 }

static void test_conversion_no_lines( void )
{
 // the optimum of the UCBlock with the networks in the formulation wf,
 // after the demand dh1 is given to node 1 if dh1 >= 0
 auto value = [ & ]( UCBlock * uc , int wf , double dh1 ) {
  for( auto nb : uc->get_network_blocks() ) {
   SimpleConfiguration< int > f( wf );
   nb->generate_abstract_variables( & f );
   }
  generate_all( uc );
  if( dh1 >= 0 ) {
   std::vector< double > dh = { dh1 };
   for( auto nb : uc->get_network_blocks() )
    nb->set_active_demand( Block::MF_dbl_sp( dh ) , Range( 1 , 2 ) , eNoBlck ,
                           eNoBlck );
   }
  return( conv_milp( uc ) );
  };

 struct Case {
  std::string what;
  double dh , d3;
  Index ref;
  double dh1;  // the demand of node 1 changed to, if >= 0
  double expected;
  };
 const std::vector< Case > cases = {
  { "heat 100" , 100 , 0 , 0 , -1 , 5000 } ,
  { "heat 100, ReferenceNode 3" , 100 , 0 , 3 , -1 , 5000 } ,
  { "heat 50" , 50 , 0 , 0 , -1 , 4700 } ,
  { "heat 30" , 30 , 0 , 0 , -1 , 8800 } ,
  { "heat 100 changed to 30" , 100 , 0 , 0 , 30 , 8800 } ,
  { "demand on the node with no unit" , 100 , 10 , 0 , -1 , INF } };

 for( const auto & c : cases )
  for( int wf = 0 ; wf < 3 ; ++wf ) {
   const auto what = "no line, " + c.what + ", " + FORMULATION[ wf ];
   try {
    std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
		     Block::new_Block( write_UC_islands( c.dh , c.d3 ,
							 c.ref ) ) ) );
    if( ! uc ) {
     check( false , what + ": the UCBlock is not built" );
     continue;
     }
    const double v = value( uc.get() , wf , c.dh1 );
    if( std::isnan( v ) ) {
     std::cout << "no line: no :MILPSolver of ConvMILPBSCfg.txt, skipped"
	       << std::endl;
     return;
     }
    check( ( v == c.expected ) || close( v , c.expected ) ,
	   what + ": optimum " + str( v ) + " instead of " +
	   str( c.expected ) );
    }
   catch( std::exception & e ) {
    check( false , what + ": throws " + e.what() );
    }
   }

 // written and read back: the same network, the same optimum, and the
 // Solution restores a feasible point
 auto b = round_trip( write_UC_islands( 100 , 0 , 3 ) , "no line, UCBlock" );
 std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >( b ) );
 if( ! uc ) {
  check( false , "no line, UCBlock: not read back" );
  delete b;
  return;
  }
 const std::string what = "no line, UCBlock read back";
 try {
  auto nb = dynamic_cast< DCNetworkBlock * >( uc->get_network_blocks()[ 0 ] );
  check( nb && ( nb->get_number_nodes() == 4 ) &&
	 ( nb->get_number_lines() == 0 ) , what + ": the network" );
  const double v = value( uc.get() , 2 , -1 );
  check( close( v , 5000 ) , what + ": optimum " + str( v ) +
	 " instead of 5000" );
  std::unique_ptr< Solution > sol( uc->get_Solution( nullptr , false ) );
  sol->write( uc.get() );
  check( uc->is_feasible() , what + ": the Solution is not feasible" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* A ConversionUnitBlock with one generator, no operating row and no limit
 * is a ThermalUnitBlock in the 3bin formulation whose start-up and
 * shut-down limits are the maximum power: the two have the same continuous
 * relaxation and the same optimum, on and off before the horizon, and the
 * relaxation is the optimum, since without ramps and limits the rows
 * describe the convex hull [see ConversionUnitBlock.h]. With the ramps
 * the optima are still the same, and the relaxations of the two are
 * reported. */

static void test_conversion_reduction_thermal( void )
{
 const Index T = 6;
 const std::vector< double > lin = { -10 , 30 , -20 , 50 , -30 , 10 };
 for( int ramps = 0 ; ramps < 2 ; ++ramps )
  for( int initUD : { -1 , 1 , 4 } ) {
   const std::string what = "reduction to thermal, initUD " +
    std::to_string( initUD ) + ( ramps ? ", ramps" : "" );
   std::vector< std::pair< std::string , std::vector< double > > > v = {
    { "MinPower" , std::vector< double >( T , 20 ) } ,
    { "MaxPower" , std::vector< double >( T , 100 ) } ,
    { "StartUpLimit" , std::vector< double >( T , 100 ) } ,
    { "ShutDownLimit" , std::vector< double >( T , 100 ) } ,
    { "LinearTerm" , lin } ,
    { "ConstTerm" , std::vector< double >( T , 40 ) } ,
    { "StartUpCost" , std::vector< double >( T , 150 ) } ,
    { "ShutDownCost" , std::vector< double >( T , 20 ) } };
   if( ramps ) {
    v.push_back( { "DeltaRampUp" , std::vector< double >( T , 30 ) } );
    v.push_back( { "DeltaRampDown" , std::vector< double >( T , 30 ) } );
    }
   auto tub = new_TU_vec( T , v , initUD , 50 , 3 , 2 );
   generate_all_wf( tub , 0 );

   CUData d;
   d.T = T;
   d.minP.assign( T , 20 );
   d.maxP.assign( T , 100 );
   d.lin = lin;
   d.cnst.assign( T , 40 );
   d.suc.assign( T , 150 );
   d.sdc.assign( T , 20 );
   if( ramps ) {
    d.rup.assign( T , 30 );
    d.rdn.assign( T , 30 );
    }
   d.initP = { 50 };
   d.initUD = initUD;
   d.minUp = 3;
   d.minDown = 2;
   auto cub = new_CU( d );
   generate_all( cub );

   const double mt = conv_milp( tub );
   const double mc = conv_milp( cub );
   const double lt = conv_lp( tub );
   const double lc = conv_lp( cub );
   delete tub;
   delete cub;
   if( std::isnan( mt ) || std::isnan( lt ) ) {
    std::cout << what << ": no :MILPSolver, skipped" << std::endl;
    return;
    }
   check( close( mc , mt ) , what + ": optimum " + str( mc ) +
          " instead of " + str( mt ) );
   if( ! ramps ) {
    check( close( lc , lt ) , what + ": relaxation " + str( lc ) +
           " instead of " + str( lt ) );
    check( close( lc , mc ) , what + ": relaxation " + str( lc ) +
           " below the optimum " + str( mc ) );
    }
   else
    std::cout << what << ": optimum " << mc << ", relaxation "
              << lc << " (ThermalUnitBlock 3bin " << lt << ")"
              << std::endl;
   }
 }

/*--------------------------------------------------------------------------*/
/* The continuous relaxation of a unit with two generators of opposite
 * signs (a fuel input and an output), two operating rows (a fuel curve
 * with two pieces), a reserve along a direction that moves the fuel with
 * the output, and prices that push the relaxation: without ramps and
 * limits it is the optimum, with them it may be below it, and it is
 * reported. */

static void test_conversion_hull( void )
{
 const Index T = 5;
 for( int extra = 0 ; extra < 3 ; ++extra ) {
  CUData d;
  d.T = T;
  d.G = 2;  // 0: the output, 1: the fuel (negative)
  d.minP = rep( T , { 20 , -300 } );
  d.maxP = rep( T , { 100 , 0 } );
  d.M = 2;  // fuel >= 2 out + 10 and fuel >= 3 out - 40 (fuel = - p1)
  d.A = { 2 , 1 , 3 , 1 };
  d.rhs = rep( T , { -10 , 40 } );
  // the output is sold, the fuel ( - p1 ) is bought at 15
  d.lin = { -45 , -15 , -10 , -15 , -50 , -15 , 5 , -15 , -60 , -15 };
  d.prc = rep( T , { -4 , 0 } );  // the reserve is rewarded
  d.cnst.assign( T , 30 );
  d.suc.assign( T , 120 );
  d.prho = rep( T , { 0.2 , 0 } );
  d.D = { 1 , 0 , -2.5 , 1 };
  d.initUD = -2;
  d.minUp = 2;
  d.minDown = 2;
  d.initP = { 0 , 0 };
  if( extra == 1 ) {  // a ramp on the output only
   d.K = 1;
   d.rampM = { 1 , 0 };
   d.rup.assign( T , 25 );
   d.rdn.assign( T , 25 );
   }
  if( extra == 2 )
   d.sul = rep( T , { 40 , 0 } );
  auto cub = new_CU( d );
  cub->set_reserve_vars( 1 );
  generate_all( cub );
  const double m = conv_milp( cub );
  const double l = conv_lp( cub );
  delete cub;
  if( std::isnan( m ) ) {
   std::cout << "hull: no :MILPSolver, skipped" << std::endl;
   return;
   }
  const std::string what = std::string( "hull, " ) +
   ( extra == 0 ? "no ramps" : extra == 1 ? "ramps" : "start-up limits" );
  check( l <= m + 1e-6 * std::max( 1.0 , std::abs( m ) ) , what +
         ": relaxation " + str( l ) + " above the optimum " + str( m ) );
  if( extra == 0 )
   check( close( l , m ) , what + ": relaxation " + str( l ) +
          " instead of the optimum " + str( m ) );
  else
   std::cout << what << ": optimum " << m << ", relaxation " << l
             << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/// the data of the unit of the setters test

static CUData setters_CU( void )
{
 const Index T = 4;
 CUData d;
 d.T = T;
 d.G = 2;
 d.minP = rep( T , { 10 , 0 } );
 d.maxP = rep( T , { 100 , 80 } );
 d.M = 1;
 d.A = { 1 , 0.5 };
 d.lhs = rep( T , { 20 } );
 d.rhs = rep( T , { 100 } );
 d.rup = rep( T , { 40 , 30 } );
 d.rdn = rep( T , { 40 , 30 } );
 d.prho = rep( T , { 0.2 , 0 } );
 d.lin = rep( T , { -30 , -10 } );
 d.cnst.assign( T , 20 );
 d.suc.assign( T , 50 );
 d.initP = { 40 , 20 };
 d.initUD = 2;
 d.minUp = 2;
 d.minDown = 1;
 return( d );
 }

/*--------------------------------------------------------------------------*/
/// whether the Objectives of the two units have the same coefficients

static bool same_objective( ConversionUnitBlock * a , ConversionUnitBlock * b )
{
 auto fa = static_cast< DQuadFunction * >( static_cast< FRealObjective * >(
                                   a->get_objective() )->get_function() );
 auto fb = static_cast< DQuadFunction * >( static_cast< FRealObjective * >(
                                   b->get_objective() )->get_function() );
 if( fa->get_num_active_var() != fb->get_num_active_var() )
  return( false );
 for( Index i = 0 ; i < fa->get_num_active_var() ; ++i )
  if( ( fa->get_linear_coefficient( i ) != fb->get_linear_coefficient( i ) )
      || ( fa->get_quadratic_coefficient( i ) !=
           fb->get_quadratic_coefficient( i ) ) )
   return( false );
 return( true );
 }

/*--------------------------------------------------------------------------*/
/* The setters of a ConversionUnitBlock after the generation of its
 * abstract representation: the maximum power of a generator on an
 * unordered Subset, the linear cost through the methods factory, the
 * right-hand side of an operating row over the entries [ m ][ t ], a
 * ramp, the initial powers, the initial up/down time, the costs of being
 * on, of a start-up and of the reserve, and the scale. The unit has then
 * the rows and the Objective of the unit read afresh from the changed data,
 * coefficient by coefficient, and its optimum; a FakeSolver receives one
 * ConversionUnitBlockMod per change. A change that would remove a row (a
 * finite side becoming infinite), a minimum above the maximum, a ramp of a
 * unit with no ramps and a reserve cost of a generator with no reserve are
 * refused, with the data left as they were. */

static void test_conversion_setters( void )
{
 auto d = setters_CU();
 auto a = new_CU( d );
 a->set_reserve_vars( 1 );
 generate_all( a );
 auto fs = new WeightFakeSolver();
 a->register_Solver( fs );
 fs->get_Modification_list().clear();

 std::vector< double > v;
 v = { 70 , 60 };  // MaxPower of generator 1 at 3 and 1
 a->set_maximum_power( Block::MF_dbl_sp( v ) , 1 , Subset{ 3 , 1 } , false ,
                       eModBlck ,
                       eModBlck );
 d.maxP[ 3 * 2 + 1 ] = 70;
 d.maxP[ 1 * 2 + 1 ] = 60;
 v = { -5 , 7 };  // through the methods factory, over the entries [ g ][ t ]
 auto mthd = Block::get_method_fs< Block::MF_dbl_sp , Range >(
                                      "ConversionUnitBlock::set_linear_term" );
 check( mthd != nullptr , "conversion setters: set_linear_term is not in "
        "the methods factory" );
 if( mthd )
  std::invoke( * mthd , a , Block::MF_dbl_sp( v ) , Range( 1 , 3 ) , eModBlck ,
               eModBlck );
 d.lin[ 1 * 2 ] = -5;
 d.lin[ 2 * 2 ] = 7;
 v = { 95 , 90 };  // over the entries [ m ][ t ], an unordered Subset
 a->set_operating_rhs( Block::MF_dbl_sp( v ) , Subset{ 1 , 0 } , false ,
                       eModBlck ,
                       eModBlck );
 d.rhs[ 0 ] = 90;
 d.rhs[ 1 ] = 95;
 v = { 25 };
 a->set_delta_ramp_up( Block::MF_dbl_sp( v ) , 1 , Range( 2 , 3 ) , eModBlck ,
                       eModBlck );
 d.rup[ 2 * 2 + 1 ] = 25;
 v = { 50 , 10 };
 a->set_initial_power( Block::MF_dbl_sp( v ) , Range( 0 , 2 ) , eModBlck ,
                       eModBlck );
 d.initP = { 50 , 10 };
 v = { 33 , 34 };
 a->set_const_term( Block::MF_dbl_sp( v ) , Subset{ 2 , 0 } , false ,
                    eModBlck ,
                    eModBlck );
 d.cnst[ 2 ] = 33;
 d.cnst[ 0 ] = 34;
 v = { 60 };
 a->set_startup_costs( Block::MF_dbl_sp( v ) , Range( 3 , 4 ) , eModBlck ,
                       eModBlck );
 d.suc[ 3 ] = 60;
 v = { -1 , -2 , -3 , -4 };
 a->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( v ) , 0 , Range( 0 ,
                                                                          4 ) ,
                                       eModBlck , eModBlck );
 std::vector< int > iv = { 1 };
 a->set_init_updown_time( Block::MF_int_sp( iv ) , Range( 0 , 1 ) , eModBlck ,
                          eModBlck );
 d.initUD = 1;
 a->replicate( 2.0 , eModBlck , eModBlck );
 d.scale = 2;

 int nmods = 0;
 for( const auto & m : received( fs ) )
  if( std::dynamic_pointer_cast< const ConversionUnitBlockMod >( m ) )
   ++nmods;
 check( nmods == 9 , "conversion setters: " + std::to_string( nmods ) +
        " ConversionUnitBlockMod received instead of 9" );
 int nw = 0;
 for( const auto & m : received( fs ) )
  if( std::dynamic_pointer_cast< const BlockWeightMod >( m ) )
   ++nw;
 check( nw == 1 , "conversion setters: the copies issue " +
        std::to_string( nw ) + " BlockWeightMod" );

 auto b = new_CU( d );
 b->set_reserve_vars( 1 );
 generate_all( b );
 // the reserve cost is not in the data written: set it on the fresh unit
 b->set_primary_spinning_reserve_cost( Block::MF_dbl_sp( v ) , 0 ,
                                      Range( 0 , 4 ) );
 const auto why = rows_differ( a , b );
 check( why.empty() , "conversion setters: the rows differ from those of "
        "the changed data, " + why );
 check( same_objective( a , b ) , "conversion setters: the Objective "
        "differs from that of the changed data" );
 check( a->get_init_up_down_time() == 1 ,
        "conversion setters: InitUpDownTime not changed" );

 const double va = conv_milp( a );
 const double vb = conv_milp( b );
 if( ! std::isnan( vb ) )
  check( close( va , vb ) , "conversion setters: optimum " + str( va ) +
         " instead of " + str( vb ) );

 // the refused changes
 auto refused = [ & ]( const std::function< void( void ) > & f ,
                       const std::string & what ) {
  bool thrown = false;
  try { f(); }
  catch( std::exception & ) { thrown = true; }
  check( thrown , "conversion setters: " + what + " is not refused" );
  };
 v = { INF };
 refused( [ & ]() { a->set_operating_rhs( Block::MF_dbl_sp( v ) , 0 ,
                                          Range( 1 , 2 ) ,
                                          eModBlck , eModBlck ); } ,
          "an infinite right-hand side" );
 check( a->get_operating_rhs( 1 , 0 ) == 95 , "conversion setters: a "
        "refused right-hand side changes the data" );
 v = { 200 };
 refused( [ & ]() { a->set_minimum_power( Block::MF_dbl_sp( v ) , 0 ,
                                          Range( 0 , 1 ) ,
                                          eModBlck , eModBlck ); } ,
          "a minimum power above the maximum" );
 check( a->get_min_power( 0 , 0 ) == 10 , "conversion setters: a refused "
        "minimum power changes the data" );
 v = { 1 };
 refused( [ & ]() { a->set_primary_spinning_reserve_cost(
                     Block::MF_dbl_sp( v ) , 1 , Range( 0 , 1 ) ); } ,
          "a reserve cost of a generator with no reserve" );
 check( rows_differ( a , b ).empty() , "conversion setters: a refused "
        "change changes the rows" );

 a->unregister_Solver( fs , true );
 delete a;
 delete b;

 auto e = setters_CU();
 e.rup.clear();
 e.rdn.clear();
 auto c = new_CU( e );
 generate_all( c );
 v = { 10 };
 refused( [ & ]() { c->set_delta_ramp_up( Block::MF_dbl_sp( v ) , 0 ,
                                          Range( 0 , 1 ) ,
                                          eModBlck , eModBlck ); } ,
          "a ramp of a unit with no ramps" );
 delete c;
 }

/*--------------------------------------------------------------------------*/
/* The edge cases of the data: a generator whose bounds are both 0, a unit
 * with no operating row (two outputs that share only the commitment, whose
 * optimum is that of the sum of the two), the commitment exposed by the
 * second generator only (the first has no commitment, fixed consumption
 * and inertia per unit of commitment), and the data refused when read: an
 * initial power outside the region of the instant 0 of a unit on before
 * the horizon, a reserve of a generator whose power changes sign, a
 * direction whose diagonal entry is not 1, a lower limit above the upper
 * one. A UCBlock with an inertia zone holding the nodes of both generators
 * builds its rows, which would hold the commitment twice if both exposed
 * it. */

static void test_conversion_edge_cases( void )
{
 const Index T = 3;
 {  // a generator fixed at 0 and no operating row
  CUData d;
  d.T = T;
  d.G = 3;
  d.minP = rep( T , { 10 , 0 , 0 } );
  d.maxP = rep( T , { 50 , 0 , 30 } );
  d.lin = rep( T , { -2 , -100 , -1 } );
  d.cnst.assign( T , 10 );
  d.initUD = -1;
  auto cub = new_CU( d );
  generate_all( cub );
  const double v = conv_milp( cub );
  if( ! std::isnan( v ) ) {
   // on at every instant: ( - 2 50 - 30 + 10 ) T
   check( close( v , -120.0 * T ) , "conversion edge: optimum " + str( v ) +
          " instead of " + str( -120.0 * T ) );
   check( std::abs( cub->get_active_power( 1 )[ 0 ].get_value() ) < 1e-9 ,
          "conversion edge: the generator fixed at 0 produces" );
   check( close( conv_lp( cub ) , v ) , "conversion edge: the relaxation "
          "is not the optimum" );
   }
  delete cub;
  }

 {  // the commitment of the second generator
  CUData d;
  d.T = T;
  d.G = 2;
  d.minP = rep( T , { 0 , 0 } );
  d.maxP = rep( T , { 10 , 10 } );
  d.cg = 1;
  d.fc.assign( T , 2 );
  d.ihc.assign( T , 5 );
  auto cub = new_CU( d );
  generate_all( cub );
  check( cub->get_commitment( 0 ) == nullptr , "conversion edge: the first "
         "generator exposes the commitment" );
  check( cub->get_commitment( 1 ) != nullptr , "conversion edge: the "
         "commitment generator does not expose the commitment" );
  check( ( cub->get_fixed_consumption( 0 ) == nullptr ) &&
         ( cub->get_fixed_consumption( 1 ) != nullptr ) &&
         ( cub->get_inertia_commitment( 0 ) == nullptr ) &&
         ( cub->get_inertia_commitment( 1 ) != nullptr ) ,
         "conversion edge: the data of the commitment are not of its "
         "generator only" );
  delete cub;
  }

 // the refused data
 auto refused = [ & ]( CUData d , const std::string & what ) {
  bool thrown = false;
  try { delete new_CU( d ); }
  catch( std::exception & ) { thrown = true; }
  check( thrown , "conversion edge: " + what + " is not refused" );
  };
 CUData d;
 d.T = T;
 d.G = 2;
 d.minP = rep( T , { 10 , 0 } );
 d.maxP = rep( T , { 50 , 40 } );
 d.M = 1;
 d.A = { -1 , 1 };
 d.lhs = rep( T , { 0 } );
 d.rhs = rep( T , { 0 } );
 d.initUD = 3;
 d.initP = { 20 , 20 };
 delete new_CU( d );  // in the region: accepted
 auto e = d;
 e.initP = { 20 , 25 };
 refused( e , "an initial power outside the region" );
 e = d;
 e.minP = rep( T , { -10 , 0 } );
 e.initP = { 0 , 0 };
 e.prho = rep( T , { 0.1 , 0 } );
 refused( e , "a reserve of a generator of either sign" );
 e = d;
 e.prho = rep( T , { 0.1 , 0 } );
 e.D = { 2 , 0 , 1 , 1 };
 refused( e , "a direction with a diagonal entry other than 1" );
 e = d;
 e.minP = rep( T , { 60 , 0 } );
 refused( e , "a minimum power above the maximum" );

 // the inertia zone over both nodes of the unit
 auto g = new_group( "IZ" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 auto ND = g.addDim( "NumberNodes" , 2 );
 g.addDim( "NumberUnits" , 1 );
 auto NG = g.addDim( "NumberElectricalGenerators" , 2 );
 auto NL = g.addDim( "NumberLines" , 1 );
 put_int( g , "StartLine" , NL , { 0 } );
 put_int( g , "EndLine" , NL , { 1 } );
 put( g , "MinPowerFlow" , NL , { 0 } );
 put( g , "MaxPowerFlow" , NL , { 0 } );
 put( g , "ActivePowerDemand" , { ND , TH } , { 10 , 10 , 10 , 5 , 5 , 5 } );
 put_int( g , "GeneratorNode" , NG , { 0 , 1 } );
 auto NI = g.addDim( "NumberInertiaZones" , 1 );
 put_int( g , "InertiaZones" , ND , { 0 , 0 } );
 put( g , "InertiaDemand" , { NI , TH } , { 1 , 1 , 1 } );
 CUData f;
 f.T = T;
 f.G = 2;
 f.minP = rep( T , { 0 , 0 } );
 f.maxP = rep( T , { 20 , 10 } );
 f.ihc.assign( T , 2 );
 auto u0 = g.addGroup( "UnitBlock_0" );
 write_CU( u0 , f );
 put( u0 , "InertiaPower" , { TH , u0.getDim( "NumberGenerators" ) } ,
      rep( T , { 0.1 , 0.2 } ) );
 try {
  auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
  generate_all( uc );
  const double v = conv_milp( uc );
  if( ! std::isnan( v ) )
   check( close( v , 0 ) , "conversion edge: the inertia zone instance is "
          "worth " + str( v ) + " instead of 0" );
  delete uc;
  }
 catch( std::exception & ex ) {
  check( false , std::string( "conversion edge: the inertia zone over "
                              "both nodes throws " ) + ex.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/* A ConversionUnitBlock with every datum is written, read back and written
 * again, the two groups coinciding; and the Solution of a solved unit,
 * written back after the Variable are changed, restores them, the start-up
 * and shut-down indicators included. */

static void test_conversion_round_trip( void )
{
 auto d = setters_CU();
 d.sul = rep( d.T , { 90 , 80 } );
 d.sdl = rep( d.T , { 95 , 80 } );
 d.D = { 1 , 0 , 0.5 , 1 };
 d.quad = rep( d.T , { 0.01 , 0 } );
 d.sdc.assign( d.T , 3 );
 d.fc.assign( d.T , 1 );
 d.ihc.assign( d.T , 4 );
 d.K = 1;
 d.rampM = { 1 , 0.5 };
 d.rup = std::vector< double >( d.T , 50 );
 d.rdn = std::vector< double >( d.T , 50 );
 d.cg = 1;
 d.scale = 3;
 auto g = new_group( "CU" , true );
 write_CU( g , d );
 auto b = round_trip( g , "conversion" );
 auto cub = dynamic_cast< ConversionUnitBlock * >( b );
 check( cub != nullptr , "conversion round trip: not read back" );
 if( ! cub ) {
  delete b;
  return;
  }
 check( ( cub->get_number_generators() == 2 ) &&
        ( cub->get_number_operating_rows() == 1 ) &&
        ( cub->get_number_ramp_rows() == 1 ) &&
        ( cub->get_ramp_coefficient( 0 , 1 ) == 0.5 ) &&
        ( cub->get_commitment_generator() == 1 ) &&
        ( cub->get_scale() == 3 ) && ( cub->get_max_power( 2 , 1 ) == 80 ) ,
        "conversion round trip: the data read back differ" );

 cub->set_reserve_vars( 1 );
 generate_all( cub );
 const double v = conv_milp( cub );
 if( ! std::isnan( v ) ) {
  auto sol = cub->get_Solution( nullptr , false );
  auto U = cub->get_unit_commitment();
  auto V = cub->get_start_up();
  auto P = cub->get_active_power( 0 );
  std::vector< double > u( d.T ) , s( d.T ) , p( d.T );
  for( Index t = 0 ; t < d.T ; ++t ) {
   u[ t ] = U[ t ].get_value();
   s[ t ] = V[ t ].get_value();
   p[ t ] = P[ t ].get_value();
   U[ t ].set_value( 0.5 );
   V[ t ].set_value( 0.5 );
   P[ t ].set_value( -1 );
   }
  sol->write( cub );
  bool same = true;
  for( Index t = 0 ; t < d.T ; ++t )
   same &= ( U[ t ].get_value() == u[ t ] ) &&
           ( V[ t ].get_value() == s[ t ] ) &&
           ( P[ t ].get_value() == p[ t ] );
  check( same , "conversion round trip: the Solution does not restore the "
         "Variable" );
  check( cub->is_feasible() , "conversion round trip: the restored "
         "solution is not feasible" );
  delete sol;
  }
 delete b;
 }

/*--------------------------------------------------------------------------*/
/* A heat pump over T = 4 instants: generator 0 is the electricity it draws,
 * in [ -10 , 0 ], at the price 5 (LinearTerm -5 on the nonpositive power),
 * generator 1 the heat it gives, in [ 0 , 40 ], sold at 2 (LinearTerm -2),
 * the operating row p_1 + COP_t p_0 = 0, 5 per instant on, no start-up
 * cost, minimum up and down times 1, off before the horizon. When on it
 * draws all it can, and is worth 5 + 50 - 20 COP_t, hence it is on exactly
 * when COP_t > 2.75. By hand:
 *
 * - COP 3 at every instant, written as [ M ][ G ], as [ T ][ M ][ G ] with
 *   the same values and as [ 1 ][ M ][ G ]: on at every instant, -20, and
 *   the three units have the same rows, coefficient by coefficient;
 * - COP ( 3 , 0 , 4 , 2 ) over the instants (the coefficient of p_0 is 0
 *   at the instant 1, where the row has one Variable less): on at 0 and 2,
 *   -5 - 25 = -30;
 * - NumberIntervals 2 with ChangeIntervals ( 1 , 3 ) and the matrix over the
 *   intervals, COP 3 then 4: -5 -5 -25 -25 = -60.
 *
 * Without ramps and limits the continuous relaxation is the optimum. The
 * unit with the matrix over the instants is written and read back, and a
 * first dimension of OperatingMatrix that is neither 1 nor NumberIntervals
 * nor TimeHorizon is refused. */

static CUData heat_pump_CU( const std::vector< double > & cop , Index An )
{
 const Index T = 4;
 CUData d;
 d.T = T;
 d.G = 2;
 d.minP = rep( T , { -10 , 0 } );
 d.maxP = rep( T , { 0 , 40 } );
 d.M = 1;
 d.An = An;
 for( auto c : cop ) {
  d.A.push_back( c );
  d.A.push_back( 1 );
  }
 d.lhs = rep( T , { 0 } );
 d.rhs = rep( T , { 0 } );
 d.lin = rep( T , { -5 , -2 } );
 d.cnst.assign( T , 5 );
 d.initUD = -1;
 return( d );
 }

static void test_conversion_varying_matrix( void )
{
 struct Case {
  std::string what;
  std::vector< double > cop;
  Index An , ni;
  std::vector< unsigned long long > ci;
  double expected;
  };
 const std::vector< Case > cases = {
  { "static" , { 3 } , 0 , 0 , {} , -20 } ,
  { "over the instants, constant" , { 3 , 3 , 3 , 3 } , 4 , 0 , {} , -20 } ,
  { "one instant for all" , { 3 } , 1 , 0 , {} , -20 } ,
  { "over the instants" , { 3 , 0 , 4 , 2 } , 4 , 0 , {} , -30 } ,
  { "over two intervals" , { 3 , 4 } , 2 , 2 , { 1 , 3 } , -60 } };

 ConversionUnitBlock * first = nullptr;
 for( const auto & c : cases ) {
  const auto what = "varying matrix, " + c.what;
  auto d = heat_pump_CU( c.cop , c.An );
  d.ni = c.ni;
  d.ci = c.ci;
  ConversionUnitBlock * cub = nullptr;
  try {
   cub = new_CU( d );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   continue;
   }
  generate_all( cub );
  if( c.expected == -20 ) {
   if( ! first )
    first = cub;
   else {
    const auto why = rows_differ( cub , first );
    check( why.empty() , what + ": the rows differ from the static ones, " +
           why );
    }
   }
  const double v = conv_milp( cub );
  if( std::isnan( v ) ) {
   std::cout << "varying matrix: no :MILPSolver, skipped" << std::endl;
   if( cub != first )
    delete cub;
   break;
   }
  check( close( v , c.expected ) , what + ": optimum " + str( v ) +
         " instead of " + str( c.expected ) );
  const double l = conv_lp( cub );
  check( close( l , v ) , what + ": relaxation " + str( l ) +
         " instead of the optimum " + str( v ) );
  if( cub != first )
   delete cub;
  }
 delete first;

 // written and read back
 auto g = new_group( "CU" , true );
 write_CU( g , heat_pump_CU( { 3 , 0 , 4 , 2 } , 4 ) );
 auto b = round_trip( g , "varying matrix" );
 auto cub = dynamic_cast< ConversionUnitBlock * >( b );
 check( cub && cub->has_varying_operating_matrix() &&
        ( cub->get_operating_coefficient( 0 , 0 , 2 ) == 4 ) &&
        ( cub->get_operating_coefficient( 0 , 0 , 1 ) == 0 ) ,
        "varying matrix: the matrix read back differs" );
 delete b;

 // a first dimension of the wrong size
 bool thrown = false;
 try { delete new_CU( heat_pump_CU( { 3 , 3 , 3 } , 3 ) ); }
 catch( std::exception & ) { thrown = true; }
 check( thrown , "varying matrix: a matrix over 3 of 4 instants is not "
        "refused" );
 }

/*--------------------------------------------------------------------------*/
/* A pipe with a delay over T = 5 instants and two nodes with no line: a
 * ConversionUnitBlock draws the power of node 0 (generator 0, in
 * [ -50 , 0 ]) and gives 0.9 times it to node 1 (generator 1, in
 * [ 0 , 50 ]), the operating row p_1 + 0.9 p_0 = 0 being of the instant of
 * operation, with no cost of its own and off before the horizon. Node 0
 * has a source at the prices ( 10 , 10 , 10 , 50 , 50 ), node 1 the demand
 * ( 5 , 5 , 30 , 30 , 5 ) and a boiler at 100. By hand, 1 MWh at node 1
 * costs the price of its instant of operation over 0.9:
 *
 * - no delay (also written as Delay 0, with the same rows as without it):
 *   ( 5 + 5 + 30 ) 10 / 0.9 + ( 30 + 5 ) 50 / 0.9 = 2388.89;
 * - delay 2, not cyclic, InitialDelayedPower 5 at the instants 0 and 1: the
 *   operation of 0, 1, 2 feeds the instants 2, 3, 4, ( 30 + 30 + 5 ) 10 / 0.9
 *   = 722.22, and the operation of 3 and 4 is delivered after the horizon;
 * - the same with no InitialDelayedPower: the boiler gives 5 + 5,
 *   722.22 + 1000 = 1722.22; and 722.22 again after the setter gives the
 *   powers 5 and 5 to the unit already generated;
 * - delay 2, cyclic: the operation of 3 and 4 feeds the instants 0 and 1,
 *   722.22 + ( 5 + 5 ) 50 / 0.9 = 1277.78;
 * - delay 7 > T, not cyclic, InitialDelayedPower 5 (one value for all the
 *   instants): node 1 receives 5 at every instant from the past, the boiler
 *   gives 25 + 25, 5000;
 * - delay 7, cyclic: as delay 2, 1277.78.
 *
 * The unit with the delay is written and read back, its Solution restores
 * the powers delivered after the horizon, and a reserve of a delayed
 * generator and an InitialDelayedPower over too few instants are refused. */

static CUData pipe_CU( unsigned int delay , int cyclic ,
                       const std::vector< double > & idp )
{
 const Index T = 5;
 CUData d;
 d.T = T;
 d.G = 2;
 d.minP = rep( T , { -50 , 0 } );
 d.maxP = rep( T , { 0 , 50 } );
 d.M = 1;
 d.A = { 0.9 , 1 };
 d.lhs = rep( T , { 0 } );
 d.rhs = rep( T , { 0 } );
 d.initUD = -1;
 d.delay = { 0 , delay };
 d.cyclic = { 0 , cyclic };
 d.idp = idp;
 return( d );
 }

static netCDF::NcGroup write_UC_pipe( const CUData & d )
{
 const Index T = 5;
 auto g = new_group( "PP" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 auto ND = g.addDim( "NumberNodes" , 2 );
 g.addDim( "NumberLines" , 0 );
 g.addDim( "NumberUnits" , 3 );
 auto NG = g.addDim( "NumberElectricalGenerators" , 4 );
 put( g , "ActivePowerDemand" , { ND , TH } ,
      { 0 , 0 , 0 , 0 , 0 , 5 , 5 , 30 , 30 , 5 } );
 put_int( g , "GeneratorNode" , NG , { 0 , 1 , 0 , 1 } );
 write_CU( g.addGroup( "UnitBlock_0" ) , d );
 for( Index i = 1 ; i < 3 ; ++i ) {
  auto u = g.addGroup( "UnitBlock_" + std::to_string( i ) );
  u.putAtt( "type" , "ThermalUnitBlock" );
  put( u , "MaxPower" , i == 1 ? 1000.0 : 300.0 );
  put( u , "LinearTerm" , TH ,
       i == 1 ? std::vector< double >{ 10 , 10 , 10 , 50 , 50 }
              : std::vector< double >( T , 100 ) );
  put_int( u , "InitUpDownTime" , 5 );
  }
 return( g );
 }

static void test_conversion_delays( void )
{
 struct Case {
  std::string what;
  unsigned int delay;
  int cyclic;
  std::vector< double > idp;
  double expected;
  };
 const std::vector< Case > cases = {
  { "no delay" , 0 , 0 , {} , 2388.888888889 } ,
  { "delay 2" , 2 , 0 , { 0 , 5 , 0 , 5 } , 722.222222222 } ,
  { "delay 2, nothing from the past" , 2 , 0 , {} , 1722.222222222 } ,
  { "delay 2, cyclic" , 2 , 1 , {} , 1277.777777778 } ,
  { "delay 7" , 7 , 0 , { 0 , 5 } , 5000 } ,
  { "delay 7, cyclic" , 7 , 1 , {} , 1277.777777778 } };

 for( const auto & c : cases ) {
  const auto what = "delays, " + c.what;
  try {
   std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
                Block::new_Block( write_UC_pipe( pipe_CU( c.delay , c.cyclic ,
                                                          c.idp ) ) ) ) );
   generate_all( uc.get() );
   const double v = conv_milp( uc.get() );
   if( std::isnan( v ) ) {
    std::cout << "delays: no :MILPSolver, skipped" << std::endl;
    return;
    }
   check( close( v , c.expected ) , what + ": optimum " + str( v ) +
          " instead of " + str( c.expected ) );

   if( c.what == "delay 2, nothing from the past" ) {
    // the powers from the past given after the generation
    auto cub = dynamic_cast< ConversionUnitBlock * >(
                                                uc->get_unit_block( 0 ) );
    std::vector< double > p = { 5 , 5 };
    cub->set_initial_delayed_power( Block::MF_dbl_sp( p ) , 1 , Range( 0 ,
                                                                       2 ) ,
                                    eModBlck , eModBlck );
    const double w = conv_milp( uc.get() );
    check( close( w , 722.222222222 ) , what + ", powers set after the "
           "generation: optimum " + str( w ) + " instead of 722.22" );
    }

   if( c.what == "delay 2" ) {
    // the Solution restores the powers delivered after the horizon
    auto cub = dynamic_cast< ConversionUnitBlock * >(
                                                uc->get_unit_block( 0 ) );
    check( cub->get_number_tail_powers( 1 ) == 2 , what + ": " +
           std::to_string( cub->get_number_tail_powers( 1 ) ) + " powers "
           "after the horizon instead of 2" );
    std::unique_ptr< Solution > sol( cub->get_Solution( nullptr , false ) );
    auto tp = cub->get_tail_power( 1 );
    std::vector< double > old = { tp[ 0 ].get_value() ,
                                  tp[ 1 ].get_value() };
    tp[ 0 ].set_value( 77 );
    tp[ 1 ].set_value( 77 );
    sol->write( cub );
    check( ( tp[ 0 ].get_value() == old[ 0 ] ) &&
           ( tp[ 1 ].get_value() == old[ 1 ] ) , what + ": the Solution "
           "does not restore the powers after the horizon" );
    check( uc->is_feasible() , what + ": the solution is not feasible" );
    }
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 // Delay 0 written is the same as no Delay
 {
  auto a = new_CU( pipe_CU( 0 , 0 , {} ) );
  auto e = pipe_CU( 0 , 0 , {} );
  e.delay.clear();
  e.cyclic.clear();
  auto b = new_CU( e );
  generate_all( a );
  generate_all( b );
  const auto why = rows_differ( a , b );
  check( why.empty() , "delays: Delay 0 gives other rows, " + why );
  delete a;
  delete b;
  }

 // written and read back
 auto g = new_group( "CU" , true );
 write_CU( g , pipe_CU( 2 , 0 , { 1 , 2 , 3 , 4 } ) );
 auto b = round_trip( g , "delays" );
 auto cub = dynamic_cast< ConversionUnitBlock * >( b );
 check( cub && ( cub->get_delay( 1 ) == 2 ) && ( ! cub->is_cyclic_delay( 1 ) )
        && ( cub->get_initial_delayed_power( 1 , 1 ) == 4 ) ,
        "delays: the data read back differ" );
 delete b;

 // the refused data
 auto refused = [ & ]( const CUData & d , const std::string & what ) {
  bool thrown = false;
  try { delete new_CU( d ); }
  catch( std::exception & ) { thrown = true; }
  check( thrown , "delays: " + what + " is not refused" );
  };
 auto e = pipe_CU( 2 , 0 , {} );
 e.minP = rep( 5 , { -50 , 0 } );
 e.prho = rep( 5 , { 0 , 0.1 } );
 refused( e , "a reserve of a delayed generator" );
 e = pipe_CU( 3 , 0 , { 0 , 1 , 0 , 1 } );  // two instants, three needed
 refused( e , "an InitialDelayedPower over too few instants" );
 }

/*--------------------------------------------------------------------------*/
/* An electric node 0 with the demand ( 40 , 90 , 140 , 60 , 30 , 120 ) and a
 * peaker at 200, a gas node 1 with a free source and no line, and a plant
 * of 3 identical modules, each with a fuel input (generator 0, in
 * [ -125 , -50 ], on node 1) and an output (generator 1, in [ 20 , 50 ], on
 * node 0) tied by p_1 + 0.4 p_0 = 0, the fuel at 4 per unit, 30
 * per instant on, 100 per start-up, minimum up time 3 and down time 2. The
 * plant is either one ConversionUnitBlock with Modules 3 or three
 * ConversionUnitBlock of one module each, in three cases: all off before the
 * horizon; two modules on for one instant before it at 30 each (the third
 * off since long, InitUpDownTime -10 for its copy), which then cannot shut
 * down before the instant 2; the latter with ramps of 20 on the output.
 * Without ramps the two models have the same optimum, the commitments of
 * the modules being exactly the sums of those of single modules; with ramps
 * the aggregated ramps are a relaxation of those of the single modules, and
 * the optimum of the plant of modules is at most that of the three units.
 * The optima of the three units, by an independent MILP, are 7560, 7360
 * and 7390; the continuous relaxations of the two models are reported.
 * With Modules 1 written the rows are those of the unit without it; Modules >
 * 1 with Scale != 1 or with FixedConsumption, and InitialCommitment > Modules
 * are refused; the unit
 * is written and read back. */

static CUData module_CU( Index N , int initUD , Index k , bool ramps )
{
 const Index T = 6;
 CUData d;
 d.T = T;
 d.G = 2;
 d.minP = rep( T , { -125 , 20 } );
 d.maxP = rep( T , { -50 , 50 } );
 d.M = 1;
 d.A = { 0.4 , 1 };
 d.lhs = rep( T , { 0 } );
 d.rhs = rep( T , { 0 } );
 d.lin = rep( T , { -4 , 0 } );
 d.cnst.assign( T , 30 );
 d.suc.assign( T , 100 );
 d.minUp = 3;
 d.minDown = 2;
 d.initUD = initUD;
 d.modules = N;
 d.initK = k;
 if( initUD > 0 )
  d.initP = { -75.0 * k , 30.0 * k };
 if( ramps ) {
  d.K = 1;
  d.rampM = { 0 , 1 };
  d.rup.assign( T , 20 );
  d.rdn.assign( T , 20 );
  }
 return( d );
 }

// the bus with the plant as one unit of N modules (copies == 1) or as N
// units of one module (copies == N), the first k of which on before
static UCBlock * modules_UC( Index N , Index copies , int initUD , Index k ,
                             bool ramps )
{
 const Index T = 6;
 auto g = new_group( "MO" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 auto ND = g.addDim( "NumberNodes" , 2 );
 g.addDim( "NumberLines" , 0 );
 g.addDim( "NumberUnits" , copies + 2 );
 auto NG = g.addDim( "NumberElectricalGenerators" , 2 * copies + 2 );
 put( g , "ActivePowerDemand" , { ND , TH } ,
      { 40 , 90 , 140 , 60 , 30 , 120 , 0 , 0 , 0 , 0 , 0 , 0 } );
 std::vector< int > gn;
 for( Index i = 0 ; i < copies ; ++i ) {
  gn.push_back( 1 );
  gn.push_back( 0 );
  }
 gn.push_back( 0 );
 gn.push_back( 1 );
 put_int( g , "GeneratorNode" , NG , gn );
 for( Index i = 0 ; i < copies ; ++i ) {
  auto d = ( copies == 1 ) ? module_CU( N , initUD , k , ramps )
   : module_CU( 1 , ( initUD > 0 ) && ( i < k ) ? initUD : -10 ,
                ( initUD > 0 ) && ( i < k ) ? 1 : 0 , ramps );
  if( copies > 1 )
   d.initK = 0;
  write_CU( g.addGroup( "UnitBlock_" + std::to_string( i ) ) , d );
  }
 auto u = g.addGroup( "UnitBlock_" + std::to_string( copies ) );
 u.putAtt( "type" , "ThermalUnitBlock" );
 put( u , "MaxPower" , 1000.0 );
 put( u , "LinearTerm" , 200.0 );
 put_int( u , "InitUpDownTime" , 5 );
 u = g.addGroup( "UnitBlock_" + std::to_string( copies + 1 ) );
 u.putAtt( "type" , "ThermalUnitBlock" );
 put( u , "MaxPower" , 10000.0 );
 put_int( u , "InitUpDownTime" , 5 );
 auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
 if( ! uc )
  throw( std::logic_error( "modules_UC: no UCBlock built" ) );
 return( uc );
 }

static void test_conversion_modules( void )
{
 struct Case {
  std::string what;
  int initUD;
  Index k;
  bool ramps;
  double expected;  // by an independent MILP
  };
 const std::vector< Case > cases = {
  { "off before" , -2 , 0 , false , 7560 } ,
  { "two on before" , 1 , 2 , false , 7360 } ,
  { "two on before, ramps" , 1 , 2 , true , 7390 } };

 for( const auto & c : cases ) {
  const auto what = "modules, " + c.what;
  try {
   std::unique_ptr< UCBlock > agg( modules_UC( 3 , 1 , c.initUD , c.k ,
                                               c.ramps ) );
   std::unique_ptr< UCBlock > rpl( modules_UC( 3 , 3 , c.initUD , c.k ,
                                               c.ramps ) );
   generate_all( agg.get() );
   generate_all( rpl.get() );
   const double va = conv_milp( agg.get() );
   const double vr = conv_milp( rpl.get() );
   if( std::isnan( va ) ) {
    std::cout << "modules: no :MILPSolver, skipped" << std::endl;
    return;
    }
   check( agg->is_feasible() , what + ": the solution is not feasible" );
   if( ! c.ramps ) {
    check( close( va , vr ) , what + ": optimum " + str( va ) + " instead "
           "of " + str( vr ) + " of three units" );
    check( close( va , c.expected ) , what + ": optimum " + str( va ) +
           " instead of " + str( c.expected ) );
    const double la = conv_lp( agg.get() );
    const double lr = conv_lp( rpl.get() );
    std::cout << what << ": optimum " << va << ", relaxation " << la
              << " (three units " << lr << ")" << std::endl;
    }
   else {
    check( va <= vr + 1e-6 * std::max( 1.0 , std::abs( vr ) ) , what +
           ": optimum " + str( va ) + " above " + str( vr ) + " of three "
           "units" );
    check( close( vr , c.expected ) , what + ": three units are worth " +
           str( vr ) + " instead of " + str( c.expected ) );
    std::cout << what << ": optimum " << va << ", three units " << vr
              << std::endl;
    }
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 // Modules 1 written is the same as no Modules
 {
  auto a = new_CU( module_CU( 1 , -2 , 0 , true ) );
  auto e = module_CU( 1 , -2 , 0 , true );
  e.modules = 0;  // not written
  auto b = new_CU( e );
  generate_all( a );
  generate_all( b );
  const auto why = rows_differ( a , b );
  check( why.empty() , "modules: Modules 1 gives other rows, " + why );
  check( a->get_design_ub() == 1 , "modules: one module, design ub not 1" );
  delete a;
  delete b;
  }

 // written and read back
 auto g = new_group( "CU" , true );
 write_CU( g , module_CU( 3 , 1 , 2 , true ) );
 auto b = round_trip( g , "modules" );
 auto cub = dynamic_cast< ConversionUnitBlock * >( b );
 check( cub && ( cub->get_number_modules() == 3 ) &&
        ( cub->get_initial_commitment() == 2 ) &&
        ( cub->get_design_ub() == 3 ) ,
        "modules: the data read back differ" );
 delete b;

 // the refused data
 auto refused = [ & ]( const CUData & d , const std::string & what ) {
  bool thrown = false;
  try { delete new_CU( d ); }
  catch( std::exception & ) { thrown = true; }
  check( thrown , "modules: " + what + " is not refused" );
  };
 auto e = module_CU( 3 , -2 , 0 , false );
 e.scale = 2;
 refused( e , "Modules > 1 with Scale != 1" );
 e = module_CU( 3 , -2 , 0 , false );
 e.fc.assign( 6 , 1 );
 refused( e , "Modules > 1 with FixedConsumption" );
 e = module_CU( 3 , 1 , 2 , false );
 e.initK = 4;
 refused( e , "InitialCommitment > Modules" );
 e = module_CU( 3 , 1 , 2 , false );
 e.initP = { -75 , 30 };  // the power of one module, two are on
 e.minP = rep( 6 , { -125 , 20 } );
 refused( e , "an InitialPower outside the region of the modules on" );
 }

/*--------------------------------------------------------------------------*/
/* The design of a ConversionUnitBlock, on the two nodes of
 * test_conversion_modules() (no ramps, off before the horizon, the module
 * of 20 to 50 of output, 30 per instant on, 100 per start-up, fuel at 4,
 * minimum up time 3 and down time 2), in the four modes:
 *
 * - (b) MaxCapacityDesign -3, InvestmentCost 150 per module: the number of
 *   modules built, each committed by itself; the same optimum as three
 *   units with a binary design each (MaxCapacityDesign -1, 150), with
 *   fewer Variable;
 * - (a) Modules 3 and MaxCapacityDesign -1, InvestmentCost 450: the three
 *   modules built together or not at all;
 * - (c) MaxCapacityDesign 150, the capacity of the output, with the data
 *   per unit of it (output in [ 0.4 , 1 ], fuel in [ -2.5 , -1 ]) and
 *   InvestmentCost 3 per unit: with the design fixed at 100 (both bounds)
 *   it is the unit of capacity 100 without design plus 300; with the
 *   design free it is checked against an independent MILP, and its
 *   continuous relaxation is reported against that of (b), the big-M rows
 *   being weak; with a zero cost set after the generation and no minimum
 *   power nor input it is worth the unit of capacity 150;
 * - (d) Scale 2 with MaxCapacityDesign -3 is refused, as is a continuous
 *   design with several modules, two modules on before the horizon at the
 *   power of one and a negative MaxCapacityDesign that is not an integer.
 *
 * The optima of (a), (b) and (c), by an independent MILP, are 8010, 8010
 * and 29055. The unit of (c) is written and read back, and its Solution
 * restores the design. */

// the unit of the design tests: per module (c == false) or per unit of
// capacity (c == true)
static CUData design_CU( bool c , double cost , double minX , double maxX )
{
 auto d = module_CU( 1 , -2 , 0 , false );
 if( c ) {
  d.minP = rep( 6 , { -2.5 , 0.4 } );
  d.maxP = rep( 6 , { -1 , 1 } );
  }
 d.invCost = cost;
 d.minX = minX;
 d.maxX = maxX;
 return( d );
 }

// the two nodes of modules_UC() with the units d[ 0 ], d[ 1 ], ...
static UCBlock * design_UC( const std::vector< CUData > & d )
{
 const Index T = 6;
 const Index n = d.size();
 auto g = new_group( "DE" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , T );
 auto ND = g.addDim( "NumberNodes" , 2 );
 g.addDim( "NumberLines" , 0 );
 g.addDim( "NumberUnits" , n + 2 );
 auto NG = g.addDim( "NumberElectricalGenerators" , 2 * n + 2 );
 put( g , "ActivePowerDemand" , { ND , TH } ,
      { 40 , 90 , 140 , 60 , 30 , 120 , 0 , 0 , 0 , 0 , 0 , 0 } );
 std::vector< int > gn;
 for( Index i = 0 ; i < n ; ++i ) {
  gn.push_back( 1 );
  gn.push_back( 0 );
  }
 gn.push_back( 0 );
 gn.push_back( 1 );
 put_int( g , "GeneratorNode" , NG , gn );
 for( Index i = 0 ; i < n ; ++i )
  write_CU( g.addGroup( "UnitBlock_" + std::to_string( i ) ) , d[ i ] );
 auto u = g.addGroup( "UnitBlock_" + std::to_string( n ) );
 u.putAtt( "type" , "ThermalUnitBlock" );
 put( u , "MaxPower" , 1000.0 );
 put( u , "LinearTerm" , 200.0 );
 put_int( u , "InitUpDownTime" , 5 );
 u = g.addGroup( "UnitBlock_" + std::to_string( n + 1 ) );
 u.putAtt( "type" , "ThermalUnitBlock" );
 put( u , "MaxPower" , 10000.0 );
 put_int( u , "InitUpDownTime" , 5 );
 auto uc = dynamic_cast< UCBlock * >( Block::new_Block( g ) );
 if( ! uc )
  throw( std::logic_error( "design_UC: no UCBlock built" ) );
 generate_all( uc );
 return( uc );
 }

static void test_conversion_design( void )
{
 const std::string w = "design, ";
 try {
  // (b) against three units with a binary design each
  std::unique_ptr< UCBlock > b( design_UC( { design_CU( false , 150 , 0 ,
                                                        -3 ) } ) );
  const auto one = design_CU( false , 150 , 0 , -1 );
  std::unique_ptr< UCBlock > r( design_UC( { one , one , one } ) );
  const double vb = conv_milp( b.get() );
  if( std::isnan( vb ) ) {
   std::cout << "design: no :MILPSolver, skipped" << std::endl;
   return;
   }
  const double vr = conv_milp( r.get() );
  check( close( vb , 8010.0 ) , w + "(b): optimum " + str( vb ) +
         " instead of " + str( 8010.0 ) );
  check( close( vr , vb ) , w + "three binary designs: optimum " +
         str( vr ) + " instead of " + str( vb ) );
  auto cb = dynamic_cast< ConversionUnitBlock * >( b->get_unit_block( 0 ) );
  check( cb->get_number_modules() == 3 , w + "(b): not 3 modules" );
  check( b->is_feasible() , w + "(b): the solution is not feasible" );
  const double xb = cb->get_design().get_value();
  const double lb = conv_lp( b.get() );
  const double lr = conv_lp( r.get() );
  std::cout << w << "(b): optimum " << vb << ", " << xb << " modules "
            << "built, relaxation " << lb << " (three binary designs " << lr
            << ")" << std::endl;

  // (a) the three modules together
  auto da = design_CU( false , 450 , 0 , -1 );
  da.modules = 3;
  std::unique_ptr< UCBlock > a( design_UC( { da } ) );
  const double va = conv_milp( a.get() );
  check( close( va , 8010.0 ) , w + "(a): optimum " + str( va ) +
         " instead of " + str( 8010.0 ) );

  // (c) fixed at 100 against the unit of capacity 100
  std::unique_ptr< UCBlock > cf( design_UC( { design_CU( true , 3 , 100 ,
                                                         100 ) } ) );
  auto d100 = module_CU( 1 , -2 , 0 , false );
  d100.minP = rep( 6 , { -250 , 40 } );
  d100.maxP = rep( 6 , { -100 , 100 } );
  std::unique_ptr< UCBlock > u100( design_UC( { d100 } ) );
  const double vcf = conv_milp( cf.get() );
  const double v100 = conv_milp( u100.get() );
  check( close( vcf , v100 + 300 ) , w + "(c) at 100: optimum " +
         str( vcf ) + " instead of " + str( v100 + 300 ) );

  // (c) free
  std::unique_ptr< UCBlock > c( design_UC( { design_CU( true , 3 , 0 ,
                                                        150 ) } ) );
  const double vc = conv_milp( c.get() );
  check( close( vc , 29055.0 ) , w + "(c): optimum " + str( vc ) +
         " instead of " + str( 29055.0 ) );
  check( c->is_feasible() , w + "(c): the solution is not feasible" );
  const double xc = dynamic_cast< ConversionUnitBlock * >(
                         c->get_unit_block( 0 ) )->get_design().get_value();
  const double lc = conv_lp( c.get() );
  std::cout << w << "(c): optimum " << vc << ", capacity " << xc
            << ", relaxation " << lc << std::endl;

  // (c) with a zero cost and no minimum power (nor minimum input): the
  // unit of capacity 150
  auto dz = design_CU( true , 3 , 0 , 150 );
  dz.minP = rep( 6 , { -2.5 , 0 } );
  dz.maxP = rep( 6 , { 0 , 1 } );
  std::unique_ptr< UCBlock > z( design_UC( { dz } ) );
  std::vector< double > zero = { 0 };
  dynamic_cast< ConversionUnitBlock * >( z->get_unit_block( 0 )
                    )->set_investment_cost( Block::MF_dbl_sp( zero ) ,
                                            Range( 0 , 1 ) ,
                                            eModBlck , eModBlck );
  auto d150 = module_CU( 1 , -2 , 0 , false );
  d150.minP = rep( 6 , { -375 , 0 } );
  d150.maxP = rep( 6 , { 0 , 150 } );
  std::unique_ptr< UCBlock > u150( design_UC( { d150 } ) );
  const double vz = conv_milp( z.get() );
  const double v150 = conv_milp( u150.get() );
  check( close( vz , v150 ) , w + "(c) at zero cost: optimum " + str( vz ) +
         " instead of " + str( v150 ) + " of the largest unit" );
  }
 catch( std::exception & e ) {
  check( false , w + "throws " + e.what() );
  }

 // written and read back, the Solution restores the design
 auto g = new_group( "CU" , true );
 write_CU( g , design_CU( true , 3 , 10 , 150 ) );
 auto b = round_trip( g , "design" );
 auto cub = dynamic_cast< ConversionUnitBlock * >( b );
 check( cub && ( cub->design_mode() == 'c' ) &&
        ( cub->get_max_capacity_design() == 150 ) &&
        ( cub->get_min_capacity_design() == 10 ) &&
        ( cub->get_investment_cost() == 3 ) &&
        ( cub->get_design_ub() == 150 ) ,
        "design: the data read back differ" );
 if( cub ) {
  generate_all( cub );
  cub->get_design().set_value( 42 );
  std::unique_ptr< Solution > sol( cub->get_Solution( nullptr , false ) );
  cub->get_design().set_value( 7 );
  sol->write( cub );
  check( cub->get_design().get_value() == 42 , "design: the Solution does "
         "not restore the design" );
  }
 delete b;

 // (d) and the refused data
 auto refused = [ & ]( const CUData & d , const std::string & what ) {
  bool thrown = false;
  try { delete new_CU( d ); }
  catch( std::exception & ) { thrown = true; }
  check( thrown , "design: " + what + " is not refused" );
  };
 auto e = design_CU( false , 150 , 0 , -3 );
 e.scale = 2;
 refused( e , "Scale 2 with MaxCapacityDesign -3" );
 e = design_CU( true , 3 , 0 , 150 );
 e.modules = 2;
 refused( e , "a continuous design with two modules" );
 e = design_CU( false , 150 , 0 , -3 );
 e.initUD = 2;
 e.initK = 2;
 e.initP = { -75 , 30 };
 refused( e , "two modules on before the horizon at the power of one" );
 e = design_CU( false , 150 , 0 , -2.5 );
 refused( e , "MaxCapacityDesign -2.5" );
 e = design_CU( false , 150 , 0 , -3 );
 e.modules = 2;
 refused( e , "Modules 2 with MaxCapacityDesign -3" );
 }

/*--------------------------------------------------------------------------*/
/* The bounds of the node injections given to the NetworkBlock follow every
 * change of the power range of a unit, whatever its class [see
 * UnitBlockMod::changes_power_range()]. In a UCBlock on two nodes and two
 * instants, with a ConversionUnitBlock (MinPower -20, MaxPower 100) and a
 * ThermalUnitBlock (MaxPower 200) at node 0, and an IntermittentUnitBlock
 * (MaxPower 50) and a BatteryUnitBlock (MinPower -4, MaxPower 5) at node 1,
 * the MaxPower and the MinPower of the ConversionUnitBlock, the MaxPower of
 * the ThermalUnitBlock, the MaxPower and the kappa of the
 * IntermittentUnitBlock, the kappa of the BatteryUnitBlock and the scale of
 * the ConversionUnitBlock are changed one at a time after the generation,
 * with a Solver attached and with none (the father keeps its data in step
 * anyway [see UnitBlock::issue_unit_mod()]), and the bounds are each time
 * those of the UCBlock read afresh from the changed data. */

struct PRData {
 std::vector< double > cuMin = { -20 , -20 };  // [ T ][ 1 ]
 std::vector< double > cuMax = { 100 , 100 };  // [ T ][ 1 ]
 double tuMax = 200;
 std::vector< double > iuMax = { 50 , 50 };
 double iuKappa = 1;
 double buKappa = 1;
 double cuScale = 1;
 };

/*--------------------------------------------------------------------------*/

static netCDF::NcGroup write_UC_power_range( const PRData & p )
{
 auto g = new_group( "PR" , true );
 g.putAtt( "type" , "UCBlock" );
 auto TH = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 4 );
 auto N = g.addDim( "NumberNodes" , 2 );
 auto L = g.addDim( "NumberLines" , 1 );
 auto G = g.addDim( "NumberElectricalGenerators" , 4 );
 put_int( g , "StartLine" , L , { 0 } );
 put_int( g , "EndLine" , L , { 1 } );
 put( g , "MinPowerFlow" , L , { -30 } );
 put( g , "MaxPowerFlow" , L , { 30 } );
 put( g , "ActivePowerDemand" , { N , TH } , { 50 , 50 , 20 , 20 } );
 put_int( g , "GeneratorNode" , G , { 0 , 0 , 1 , 1 } );

 CUData c;
 c.T = 2;
 c.minP = p.cuMin;
 c.maxP = p.cuMax;
 c.lin = { 40 , 40 };
 c.scale = p.cuScale;
 write_CU( g.addGroup( "UnitBlock_0" ) , c );

 TUData d;
 d.T = 2;
 d.minP = 20;
 d.maxP = p.tuMax;
 d.ru = d.rd = d.su = d.sd = 200;
 d.lin = { 60 , 60 };
 write_TU( g.addGroup( "UnitBlock_1" ) , d );

 auto u = g.addGroup( "UnitBlock_2" );
 u.putAtt( "type" , "IntermittentUnitBlock" );
 put( u , "MaxPower" , TH , p.iuMax );
 put( u , "ActivePowerCost" , 10.0 );
 put( u , "Kappa" , p.iuKappa );

 u = g.addGroup( "UnitBlock_3" );
 u.putAtt( "type" , "BatteryUnitBlock" );
 put( u , "MinStorage" , TH , { 0 , 0 } );
 put( u , "MaxStorage" , TH , { 10 , 10 } );
 put( u , "MaxPower" , TH , { 5 , 5 } );
 put( u , "MinPower" , TH , { -4 , -4 } );
 put( u , "Kappa" , p.buKappa );

 return( g );
 }

/*--------------------------------------------------------------------------*/

static void test_power_range_changes( void )
{
 auto run1 = [ & ]( const std::string & what , const PRData & p ,
                    const std::function< void( UCBlock * ) > & change ,
                    bool solver ) {
  auto a = dynamic_cast< UCBlock * >( Block::new_Block(
                                       write_UC_power_range( PRData() ) ) );
  auto b = dynamic_cast< UCBlock * >( Block::new_Block(
                                       write_UC_power_range( p ) ) );
  check( a && b , "power range, " + what + ": the UCBlock is not read" );
  if( a && b ) {
   generate_all( a );
   generate_all( b );
   auto fs = solver ? new WeightFakeSolver() : nullptr;
   if( fs )
    a->register_Solver( fs );
   change( a );
   for( Index n = 0 ; n < a->get_number_networks() ; ++n ) {
    const auto na = a->get_network_block( n );
    const auto nb = b->get_network_block( n );
    for( Index i = 0 ; i < na->get_number_intervals() ; ++i )
     for( Index k = 0 ; k < na->get_number_nodes() ; ++k ) {
      const double amn = na->get_min_node_injection( i )[ k ];
      const double amx = na->get_max_node_injection( i )[ k ];
      const double bmn = nb->get_min_node_injection( i )[ k ];
      const double bmx = nb->get_max_node_injection( i )[ k ];
      check( close( amn , bmn ) && close( amx , bmx ) ,
             "power range, " + what + ": network " + std::to_string( n ) +
             ", node " + std::to_string( k ) + " has [ " + str( amn ) +
             " , " + str( amx ) + " ] instead of [ " + str( bmn ) + " , " +
             str( bmx ) + " ]" );
      }
    }
   if( fs )
    a->unregister_Solver( fs , true );
   }
  delete a;
  delete b;
  };

 auto run = [ & ]( const std::string & what , const PRData & p ,
                   const std::function< void( UCBlock * ) > & change ) {
  run1( what + ", a Solver attached" , p , change , true );
  run1( what + ", no Solver" , p , change , false );
  };

 PRData p;
 p.cuMax = { 100 , 150 };
 run( "MaxPower of the ConversionUnitBlock" , p , []( UCBlock * uc ) {
  std::vector< double > v = { 150 };
  static_cast< ConversionUnitBlock * >( uc->get_unit_block( 0 ) )->
   set_maximum_power( Block::MF_dbl_sp( v ) , 0 , Range( 1 , 2 ) , eModBlck ,
                      eModBlck );
  } );

 p = PRData();
 p.cuMin = { -40 , -20 };
 run( "MinPower of the ConversionUnitBlock" , p , []( UCBlock * uc ) {
  std::vector< double > v = { -40 };
  static_cast< ConversionUnitBlock * >( uc->get_unit_block( 0 ) )->
   set_minimum_power( Block::MF_dbl_sp( v ) , 0 , Range( 0 , 1 ) , eModBlck ,
                      eModBlck );
  } );

 p = PRData();
 p.tuMax = 250;
 run( "MaxPower of the ThermalUnitBlock" , p , []( UCBlock * uc ) {
  std::vector< double > v = { 250 , 250 };
  static_cast< ThermalUnitBlock * >( uc->get_unit_block( 1 ) )->
   set_maximum_power( Block::MF_dbl_sp( v ) , Range( 0 , 2 ) , eModBlck ,
                      eModBlck );
  } );

 p = PRData();
 p.iuMax = { 50 , 80 };
 run( "MaxPower of the IntermittentUnitBlock" , p , []( UCBlock * uc ) {
  std::vector< double > v = { 80 };
  static_cast< IntermittentUnitBlock * >( uc->get_unit_block( 2 ) )->
   set_maximum_power( Block::MF_dbl_sp( v ) , Range( 1 , 2 ) , eModBlck ,
                      eModBlck );
  } );

 p = PRData();
 p.iuKappa = 2;
 run( "kappa of the IntermittentUnitBlock" , p , []( UCBlock * uc ) {
  static_cast< IntermittentUnitBlock * >( uc->get_unit_block( 2 ) )->
   set_kappa( 2 , eModBlck , eModBlck );
  } );

 p = PRData();
 p.buKappa = 3;
 run( "kappa of the BatteryUnitBlock" , p , []( UCBlock * uc ) {
  static_cast< BatteryUnitBlock * >( uc->get_unit_block( 3 ) )->
   set_kappa( 3 , eModBlck , eModBlck );
  } );

 p = PRData();
 p.cuScale = 2;
 run( "scale of the ConversionUnitBlock" , p , []( UCBlock * uc ) {
  uc->get_unit_block( 0 )->replicate( 2 , eModBlck , eModBlck );
  } );
 }

/*--------------------------------------------------------------------------*/
/* The design of test_conversion_design() in the cases that need the big-M
 * rows of the indicators or the initial state:
 *
 * - (c) with ramps of 0.3 per unit of capacity on the output, start-up and
 *   shut-down limits of 0.5 per unit on it, off before the horizon:
 *   38080 with capacity 75, and a continuous relaxation of 5444.13 or more
 *   (reported, the big-M rows being weak);
 * - the same on before the horizon for one instant (so on at 0 and 1),
 *   with the output at 25 and at 45: 37030 in both, the capacity of 75
 *   covering InitialPower;
 * - (c) without ramps on before the horizon with the output at 100: the
 *   capacity has to cover it, 33820 with capacity 100;
 * - (b) with 2 of the 3 modules on before the horizon at 30 each: 7810,
 *   as three units with a binary design each, two of them on before the
 *   horizon (and therefore built).
 *
 * The values are those of an independent MILP written as the extendable
 * and modular committable links of PyPSA (big-M equal to the largest
 * capacity), which for the output at 100 without the covering row gives
 * 28955 with capacity 75, below the power of the unit before the horizon. A
 * unit with a continuous design on before the horizon is written and read
 * back. Finally, the continuous relaxation of a unit of 2 modules is that
 * of one module with Scale 2, its rows being homogeneous in the Variable
 * and the commitment of the scaled unit times 2 ranging in [ 0 , 2 ] as
 * that of the modules, while the two optima differ (the modules of the
 * scaled unit are all on or all off): an InvestmentBlock, whose
 * linearization is that of the relaxation, sees the same function of an
 * integer number of modules in the two forms. */

static void test_conversion_design_ext( void )
{
 const std::string w = "design ext, ";
 auto ramps = []( CUData & d ) {
  d.K = 1;
  d.rampM = { 0 , 1 };
  d.rup.assign( 6 , 0.3 );
  d.rdn.assign( 6 , 0.3 );
  d.sul = rep( 6 , { -1 , 0.5 } );
  d.sdl = rep( 6 , { -1 , 0.5 } );
  };
 auto on_before = []( CUData & d , double y ) {
  d.initUD = 1;
  d.initP = { -2.5 * y , y };
  };
 struct Case {
  std::string what;
  bool r;
  double y0;  // the output before the horizon, < 0 if off
  double expected , x;
  };
 const std::vector< Case > cases = {
  { "(c) with ramps and limits" , true , -1 , 38080 , 75 } ,
  { "(c) with ramps, on at 25" , true , 25 , 37030 , 75 } ,
  { "(c) with ramps, on at 45" , true , 45 , 37030 , 75 } ,
  { "(c) on at 100" , false , 100 , 33820 , 100 } };

 for( const auto & c : cases ) {
  const auto what = w + c.what;
  try {
   auto d = design_CU( true , 3 , 0 , 150 );
   if( c.r )
    ramps( d );
   if( c.y0 >= 0 )
    on_before( d , c.y0 );
   std::unique_ptr< UCBlock > uc( design_UC( { d } ) );
   const double v = conv_milp( uc.get() );
   if( std::isnan( v ) ) {
    std::cout << "design ext: no :MILPSolver, skipped" << std::endl;
    return;
    }
   auto cub = dynamic_cast< ConversionUnitBlock * >( uc->get_unit_block( 0 ) );
   const double x = cub->get_design().get_value();
   check( close( v , c.expected ) , what + ": optimum " + str( v ) +
          " instead of " + str( c.expected ) );
   check( close( x , c.x ) , what + ": capacity " + str( x ) +
          " instead of " + str( c.x ) );
   check( uc->is_feasible() , what + ": the solution is not feasible" );
   if( c.what == "(c) with ramps and limits" ) {
    const double l = conv_lp( uc.get() );
    check( l <= v + 1e-6 * v , what + ": relaxation " + str( l ) +
           " above the optimum" );
    std::cout << what << ": optimum " << v << ", relaxation " << l
              << std::endl;
    }
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 // (b) with two modules on before the horizon, against three units
 try {
  auto db = design_CU( false , 150 , 0 , -3 );
  on_before( db , 60 );
  db.initK = 2;
  std::unique_ptr< UCBlock > b( design_UC( { db } ) );
  auto one = design_CU( false , 150 , 0 , -1 );
  auto on = one;
  on_before( on , 30 );
  std::unique_ptr< UCBlock > r( design_UC( { on , on , one } ) );
  const double vb = conv_milp( b.get() );
  const double vr = conv_milp( r.get() );
  if( ! std::isnan( vb ) ) {
   check( close( vb , 7810 ) , w + "(b) on before: optimum " + str( vb ) +
          " instead of 7810" );
   check( close( vr , vb ) , w + "three units, two on before: optimum " +
          str( vr ) + " instead of " + str( vb ) );
   auto cb = dynamic_cast< ConversionUnitBlock * >( b->get_unit_block( 0 ) );
   check( cb->get_design().get_value() >= 2 - 1e-9 , w + "(b) on before: "
          "fewer modules built than on before the horizon" );
   check( b->is_feasible() , w + "(b) on before: not feasible" );
   }
  }
 catch( std::exception & e ) {
  check( false , w + "(b) on before throws " + e.what() );
  }

 // 2 modules against Scale 2
 {
  auto dm = module_CU( 2 , -2 , 0 , false );
  auto ds = module_CU( 1 , -2 , 0 , false );
  ds.scale = 2;
  std::unique_ptr< UCBlock > um( design_UC( { dm } ) );
  std::unique_ptr< UCBlock > us( design_UC( { ds } ) );
  const double lm = conv_lp( um.get() ) , ls = conv_lp( us.get() );
  const double vm = conv_milp( um.get() ) , vs = conv_milp( us.get() );
  if( ! std::isnan( lm ) ) {
   check( close( lm , ls ) , w + "2 modules: relaxation " + str( lm ) +
          " instead of " + str( ls ) + " of Scale 2" );
   std::cout << w << "2 modules: relaxation " << lm << ", optimum " << vm
             << "; Scale 2: relaxation " << ls << ", optimum " << vs
             << std::endl;
   }
  }

 // written and read back
 auto d = design_CU( true , 3 , 0 , 150 );
 ramps( d );
 on_before( d , 45 );
 auto g = new_group( "CU" , true );
 write_CU( g , d );
 auto b = round_trip( g , "design ext" );
 auto cub = dynamic_cast< ConversionUnitBlock * >( b );
 check( cub && ( cub->design_mode() == 'c' ) &&
        ( cub->get_init_up_down_time() == 1 ) &&
        ( cub->get_number_ramp_rows() == 1 ) ,
        "design ext: the data read back differ" );
 delete b;
 }

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/* A unit or a network written to an image and read back, as the
 * InvestmentFunction does to simulate on a copy of an SDDPBlock: the image
 * of the copy has the content of the image of the Block, and each datum the
 * Block was read with is in it (the reference schedule, FixToMaximum, the
 * bounds of the reactive power, the constants of the lines). The images are
 * compared by their content, not byte by byte, since the bytes that the
 * netCDF-C and HDF5 libraries leave unwritten in an image (e.g., in its
 * padding [see NcMemFile]) need not be the same in two of them. */

static bool image_has( const netCDF::NcGroup & g , const std::string & name )
{
 if( ! g.getVar( name ).isNull() )
  return( true );
 for( const auto & sub : g.getGroups() )
  if( image_has( sub.second , name ) )
   return( true );
 return( false );
 }

static void round_trip( Block * b , const std::string & what ,
			const std::vector< std::string > & names )
{
 try {
  check( b != nullptr , what + ": the Block is not built" );
  if( ! b )
   return;
  std::vector< unsigned char > first , second;
  b->Block::serialize( first );
  std::unique_ptr< Block > c( Block::deserialize( first ) );
  check( c != nullptr , what + ": the image is not read back" );
  if( ! c )
   return;
  c->Block::serialize( second );
  NcMemFile f( first );
  NcMemFile f2( second );
  std::string why;
  // why is filled by same_group(), before the message is made
  const bool same = same_group( f , f2 , why );
  check( same , what + ": the image of the copy differs, " + why );
  for( const auto & n : names )
   check( image_has( f , n ) , what + ": " + n + " is not written" );
  }
 catch( std::exception & e ) {
  check( false , what + ": throws " + e.what() );
  }
 }

static void test_serialize_round_trip( void )
{
 const Index T = 3;
 const std::vector< double > sched = { 2 , 3 , 4 };

 {  // a ThermalUnitBlock
  TUData d;
  d.T = T;
  d.lin.assign( T , 1 );
  auto g = new_group( "TU" , true );
  write_TU( g , d );
  put( g , "ReferenceSchedule" , g.getDim( "TimeHorizon" ) , sched );
  put_int( g , "FixToMaximum" , 1 );
  std::unique_ptr< Block > b( Block::new_Block( g ) );
  round_trip( b.get() , "ThermalUnitBlock round trip" ,
	      { "ReferenceSchedule" , "FixToMaximum" } );
  }

 {  // a BatteryUnitBlock
  std::unique_ptr< Block > b( new_BU( T ,
	{ { "MinStorage" , { 0 , 0 , 0 } } ,
	  { "MaxStorage" , { 20 , 20 , 20 } } ,
	  { "MaxPower" , { 10 , 10 , 10 } } ,
	  { "MinPower" , { -10 , -10 , -10 } } ,
	  { "InitialStorage" , { 5 } } ,
	  { "MaxReactivePower" , { 4 , 4 , 4 } } ,
	  { "MinReactivePower" , { -4 , -4 , -4 } } ,
	  { "ReferenceSchedule" , sched } } ) );
  round_trip( b.get() , "BatteryUnitBlock round trip" ,
	      { "MaxReactivePower" , "MinReactivePower" ,
		"ReferenceSchedule" } );
  }

 {  // a HydroUnitBlock
  HUData d;
  d.T = T;
  d.start = { 0 };
  d.end = { 1 };
  d.maxF.assign( T , 10 );
  d.maxP.assign( T , 10 );
  d.lin = { 1 };
  d.maxV.assign( T , 100 );
  auto g = new_group( "HU" , true );
  write_HU( g , d );
  put( g , "MinReactivePower" ,
       { g.getDim( "TimeHorizon" ) , g.getDim( "NumberArcs" ) } ,
       { -1 , -1 , -1 } );
  put( g , "MaxReactivePower" ,
       { g.getDim( "TimeHorizon" ) , g.getDim( "NumberArcs" ) } ,
       { 1 , 1 , 1 } );
  put( g , "ReferenceSchedule" , g.getDim( "TimeHorizon" ) , sched );
  std::unique_ptr< Block > b( Block::new_Block( g ) );
  round_trip( b.get() , "HydroUnitBlock round trip" ,
	      { "MinReactivePower" , "MaxReactivePower" ,
		"ReferenceSchedule" } );
  }

 // an IntermittentUnitBlock and a SlackUnitBlock
 for( const std::string type : { "IntermittentUnitBlock" ,
				 "SlackUnitBlock" } ) {
  auto g = new_group( "U" , true );
  g.putAtt( "type" , type );
  auto TH = g.addDim( "TimeHorizon" , T );
  put( g , "MaxPower" , TH , { 10 , 10 , 10 } );
  put( g , "MaxReactivePower" , TH , { 4 , 4 , 4 } );
  put( g , "MinReactivePower" , TH , { -4 , -4 , -4 } );
  std::unique_ptr< Block > b( Block::new_Block( g ) );
  round_trip( b.get() , type + " round trip" ,
	      { "MaxReactivePower" , "MinReactivePower" } );
  }

 {  // a DCNetworkBlock whose second line has kappa 2
  std::unique_ptr< DCNetworkBlock > nb( dynamic_cast< DCNetworkBlock * >(
   Block::new_Block( write_net( "DCNetworkBlock" , 3 ,
				{ { 0 , 1 , 1 , -10 , 10 } ,
				  { 1 , 2 , 1 , -10 , 10 } } ,
				{ 0 , 0 , 5 } ) ) ) );
  std::vector< double > k = { 2 };
  nb->set_kappa( Block::MF_dbl_sp( k ) , Range( 1 , 2 ) );
  round_trip( nb.get() , "DCNetworkBlock round trip" , { "Kappa" } );
  }
 }

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/// a UCBlock of one node and one instant whose only unit is written by unit

static UCBlock * one_unit_UC( std::function< void( netCDF::NcGroup ) > unit )
{
 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto T = g.addDim( "TimeHorizon" , 1 );
 g.addDim( "NumberUnits" , 1 );
 put( g , "ActivePowerDemand" , { g.addDim( "NumberNodes" , 1 ) , T } ,
      { 3 } );
 unit( g.addGroup( "UnitBlock_0" ) );
 return( dynamic_cast< UCBlock * >( Block::new_Block( g ) ) );
 }

/*--------------------------------------------------------------------------*/
/// "UCBlock::has_design", read by name as a consumer that does not know the
/// class reads it: 1 with a unit having an investment cost, whichever cost
/// it is for a battery, and with a DesignNetworkBlock having a line to be
/// designed even at no cost, 0 otherwise

static void test_has_design( void )
{
 const auto has = Block::get_query_fs< double & >( "UCBlock::has_design" );
 if( ! has ) {
  check( false , "has_design: the name is not registered" );
  return;
  }

 auto answer = [ & ]( Block * b , const std::string & what ) {
  if( ! b ) {
   check( false , "has_design: " + what + " is not read" );
   return( -1.0 );
   }
  double d = -1;
  std::invoke( * has , b , d );
  delete b;
  return( d );
  };

 TUData d;
 d.lin = { 1 };
 check( answer( one_unit_UC( [ & ]( netCDF::NcGroup u ) {
                 write_TU( u , d ); } ) , "thermal" ) == 0 ,
        "has_design: a thermal unit with no investment cost" );

 check( answer( one_unit_UC( [ & ]( netCDF::NcGroup u ) {
                 write_TU( u , d );
                 put( u , "InvestmentCost" , 5 ); } ) ,
                "thermal, design" ) == 1 ,
        "has_design: a thermal unit with an investment cost" );

 check( answer( one_unit_UC( []( netCDF::NcGroup u ) {
                 u.putAtt( "type" , "IntermittentUnitBlock" );
                 put( u , "MaxPower" , 2 );
                 put( u , "InvestmentCost" , 5 );
                 put( u , "MaxCapacityDesign" , 1 ); } ) ,
                "intermittent, design" ) == 1 ,
        "has_design: an intermittent unit with an investment cost" );

 for( const std::string cost : { "" , "BatteryInvestmentCost" ,
                                 "ConverterInvestmentCost" } )
  check( answer( one_unit_UC( [ & ]( netCDF::NcGroup u ) {
                  const auto T = u.getDim( "TimeHorizon" ,
                                    netCDF::NcGroup::ParentsAndCurrent );
                  u.putAtt( "type" , "BatteryUnitBlock" );
                  put( u , "MinStorage" , T , { 0 } );
                  put( u , "MaxStorage" , T , { 10 } );
                  put( u , "MaxPower" , T , { 5 } );
                  if( ! cost.empty() ) {
                   const auto prefix = cost.substr( 0 , cost.find( "I" ) );
                   put( u , cost , 2 );
                   put( u , prefix + "MaxCapacityDesign" , 3 );
                   } } ) ,
                 "battery " + cost ) == ( cost.empty() ? 0 : 1 ) ,
         "has_design: a battery with " +
         ( cost.empty() ? std::string( "no investment cost" ) : cost ) );

 check( answer( Block::new_Block( write_UC_carriers( true ) ) ,
                "carriers" ) == 0 ,
        "has_design: a heat network with no DesignNetworkBlock" );

 check( answer( Block::new_Block( write_UC_carriers( true , false , true ) ) ,
                "carriers, design" ) == 1 ,
        "has_design: a DesignNetworkBlock with a line of no cost" );
 }

/*--------------------------------------------------------------------------*/
/* The copies of a unit and a design of more than one module are the same
 * fleet: replicate() refuses the two together, as deserialize() does, and
 * accepts copies with a design of one module. */

static void test_scale_design_guard( void )
{
 const Index T = 2;
 for( const double design : { -3.0 , 1.0 } ) {
  const std::string what = "scale with MaxCapacityDesign " + str( design );
  auto g = new_group( "IU" , true );
  g.putAtt( "type" , "IntermittentUnitBlock" );
  auto TH = g.addDim( "TimeHorizon" , T );
  put( g , "MaxPower" , TH , { 10 , 10 } );
  put( g , "InvestmentCost" , 1.0 );
  put( g , "MaxCapacityDesign" , design );
  std::unique_ptr< UnitBlock > u( dynamic_cast< UnitBlock * >(
						    Block::new_Block( g ) ) );
  bool refused = false;
  try {
   u->replicate( 2 );
   }
  catch( std::logic_error & ) { refused = true; }
  check( refused == ( std::abs( design ) > 1 ) ,
	 "IntermittentUnitBlock " + what + ( refused ? ": refused" :
					      ": accepted" ) );
  }

 std::string why;
 std::unique_ptr< BatteryUnitBlock > bu( new_BU( T ,
	{ { "MinStorage" , { 0 , 0 } } , { "MaxStorage" , { 20 , 20 } } ,
	  { "MaxPower" , { 10 , 10 } } , { "MinPower" , { -10 , -10 } } ,
	  { "BatteryInvestmentCost" , { 1 } } ,
	  { "BatteryMaxCapacityDesign" , { -3 } } } , & why ) );
 check( bu != nullptr , "BatteryUnitBlock with BatteryMaxCapacityDesign -3 "
	"not built: " + why );
 bool refused = false;
 std::string msg;
 try {
  if( bu )
   bu->replicate( 2 );
  }
 catch( std::logic_error & e ) { refused = true; }
 catch( std::exception & e ) { msg = e.what(); }
 check( ( ! bu ) || refused ,
	"BatteryUnitBlock scale with BatteryMaxCapacityDesign -3 accepted " +
	msg );
 }

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/* The balance rows of an ACNetworkBlock and of an ECNetworkBlock in the
 * father, asked by NetworkBlock::set_balance_in_father() before the
 * abstract representation is generated: the network has neither node
 * injections (the reactive ones of the AC included) nor their bounds nor
 * its balance rows, get_balance_constraint_coefficients() gives each node
 * injection as the other terms of its balance with their constant, the
 * demand, and a change of the demand calls the father back with the
 * interval and the node. That the values are those of the full model is
 * checked by batch-ac and batch-ec, which compare the two. */

static void test_balance_in_father_networks( void )
{
 // the group of the EC, written when it is read, since new_group() makes
 // a new file and the group of the previous one is no longer there
 auto ec_group = []() {
  auto g = new_group( "EC" , true );
  g.putAtt( "type" , "ECNetworkBlock" );
  auto I = g.addDim( "NumberIntervals" , 2 );
  auto N = g.addDim( "NumberNodes" , 2 );
  put( g , "BuyPrice" , I , { 3 , 4 } );
  put( g , "SellPrice" , I , { 1 , 1 } );
  put( g , "PeakTariff" , 2 );
  put( g , "ActiveDemand" , { I , N } , { 5 , 6 , 7 , 8 } );
  return( g );
  };

 for( const bool ac : { true , false } ) {
  const std::string what = std::string( "balance in the father, " ) +
			   ( ac ? "ACNetworkBlock" : "ECNetworkBlock" );
  try {
   std::unique_ptr< NetworkBlock > nb( dynamic_cast< NetworkBlock * >(
	      Block::new_Block( ac ? write_AC_line( { } ) : ec_group() ) ) );
   if( ! nb ) {
    check( false , what + ": not read" );
    continue;
    }
   std::vector< std::tuple< Index , Index , bool > > calls;
   nb->set_balance_in_father( [ & ]( Index i , Index n , bool r ) {
    calls.emplace_back( i , n , r );
    } );
   generate_all( nb.get() );

   check( nb->balance_in_father() , what + ": not accepted" );
   check( ( ! nb->get_node_injection( 0 ) ) &&
	  ( ! nb->get_reactive_node_injection( 0 ) ) &&
	  ( nb->get_node_injection_bounds().num_elements() == 0 ) ,
	  what + ": the node injections or their bounds are there" );
   const std::string rows = ac ? "AC_power_flow_injection"
			       : "Power_Balance_Const_Network";
   check( ! nb->get_static_constraint_v< FRowConstraint >( rows ) &&
	  ! nb->get_static_constraint< FRowConstraint , 2 >( rows ) ,
	  what + ": the balance rows are there" );
   if( ac )
    check( static_cast< ACNetworkBlock * >( nb.get()
		      )->get_reactive_node_injection_bounds().empty() ,
	   what + ": the bounds of the reactive injections are there" );

   // node 1 of the AC: W_11 and the two lines, line 0 ending there and
   // line 1 starting there, with coefficient 1 (the scaling factor is 1),
   // demand 2 and reactive demand 0.5; node 1 at interval 1 of the EC:
   // P^+ - P^-, demand 8
   std::vector< NetworkBlock::InjectionTerm > terms;
   double h = 0;
   bool ok = nb->get_balance_constraint_coefficients( ac ? 0 : 1 , 1 ,
						      false , terms , h );
   Index ones = 0;
   for( const auto & term : terms )
    ones += ( term.second == 1 );
   check( ok && ( terms.size() == ( ac ? 3 : 2 ) ) &&
	  ( ones == ( ac ? 2 : 1 ) ) && ( h == ( ac ? 2 : 8 ) ) ,
	  what + ": the active node injection of node 1 is not the other "
	  "terms of its balance and its demand" );
   ok = nb->get_balance_constraint_coefficients( 0 , 1 , true , terms , h );
   check( ac ? ( ok && ( terms.size() == 3 ) && ( h == 0.5 ) ) : ( ! ok ) ,
	  what + ": the reactive node injection of node 1" );

   std::vector< double > d = { 12 };
   nb->set_active_demand( Block::MF_dbl_sp( d ) ,
			  Subset( { ac ? Index( 2 ) : Index( 3 ) } ) , true ,
			  eModBlck , eModBlck );
   const auto want = ac ? std::make_tuple( Index( 0 ) , Index( 2 ) , false )
			: std::make_tuple( Index( 1 ) , Index( 1 ) , false );
   check( ( calls.size() == 1 ) && ( calls[ 0 ] == want ) ,
	  what + ": a change of the demand does not call the father back "
	  "with its interval and node" );
   ok = nb->get_balance_constraint_coefficients( ac ? 0 : 1 , ac ? 2 : 1 ,
						 false , terms , h );
   check( ok && ( h == 12 ) , what + ": the constant is not the new "
	  "demand" );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/* The balance rows of the network in UCBlock: a UCBlock of 3 nodes on a
 * cycle of lines with susceptance, the line 0-1 congested, slack units of
 * different costs at the nodes and a free intermittent unit, is solved as
 * an LP with the DCNetworkBlock in the KIRCHHOFF formulation, first with
 * its own node balances and then with the bit 0 of the
 * SimpleConfiguration< int > of UCBlock [see UCBCfg-balance.txt], which
 * puts them in the rows (1) of UCBlock. Then the network has no node
 * injection and no node balance, and the value, the duals of the rows (1)
 * (the prices of the nodes) and the node injections of the Solution of the
 * network are the same, also after a change of the demand of a node set on
 * the network. */

static void test_balance_in_father( void )
{
 const auto sname = milp_solver();
 if( sname.empty() ) {
  std::cout << "balance in UCBlock: no :MILPSolver, skipped" << std::endl;
  return;
  }
 std::unique_ptr< BlockConfig > bc( dynamic_cast< BlockConfig * >(
                                 read_test_cfg( "UCBCfg-balance.txt" ) ) );
 if( ! bc ) {
  check( false , "balance in UCBlock: UCBCfg-balance.txt is not read" );
  return;
  }

 auto g = new_group( "UC" , true );
 g.putAtt( "type" , "UCBlock" );
 auto T = g.addDim( "TimeHorizon" , 2 );
 g.addDim( "NumberUnits" , 4 );
 auto N = g.addDim( "NumberNodes" , 3 );
 auto L = g.addDim( "NumberLines" , 3 );
 auto G = g.addDim( "NumberElectricalGenerators" , 4 );
 put_int( g , "StartLine" , L , { 0 , 1 , 0 } );
 put_int( g , "EndLine" , L , { 1 , 2 , 2 } );
 put( g , "LineSusceptance" , L , { 1 , 1 , 1 } );
 put( g , "MinPowerFlow" , L , { -3 , -50 , -50 } );
 put( g , "MaxPowerFlow" , L , { 3 , 50 , 50 } );
 put( g , "ActivePowerDemand" , { N , T } , { 2 , 3 , 8 , 6 , 5 , 9 } );
 put_int( g , "GeneratorNode" , G , { 0 , 1 , 2 , 2 } );
 const std::vector< double > cost = { 10 , 30 , 1000 };
 for( Index u = 0 ; u < 3 ; ++u ) {
  auto ug = g.addGroup( "UnitBlock_" + std::to_string( u ) );
  ug.putAtt( "type" , "SlackUnitBlock" );
  put( ug , "MaxPower" , T , { 100 , 100 } );
  put( ug , "ActivePowerCost" , T , { cost[ u ] , cost[ u ] } );
  }
 auto ug = g.addGroup( "UnitBlock_3" );
 ug.putAtt( "type" , "IntermittentUnitBlock" );
 put( ug , "MaxPower" , T , { 4 , 2 } );

 struct Result {
  double value = std::numeric_limits< double >::quiet_NaN();
  double changed = std::numeric_limits< double >::quiet_NaN();
  std::vector< double > duals , injections;
  };

 auto solve = [ & ]( bool in_father , Result & r ) {
  std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
						 Block::new_Block( g ) ) );
  if( ! uc )
   return( std::string( "not read" ) );
  uc->generate_abstract_variables(
            in_father ? bc->f_static_variables_Configuration : nullptr );
  uc->generate_abstract_constraints();
  uc->generate_objective();

  auto net = uc->get_network_block( 0 );
  if( net->balance_in_father() != in_father )
   return( std::string( "balance_in_father() is " ) +
	   ( in_father ? "false" : "true" ) );
  if( in_father &&
      ( net->get_node_injection( 0 ) ||
	net->get_static_constraint_v< FRowConstraint >(
					       "KIRCHHOFF_node_balance" ) ) )
   return( std::string( "the network still has its node injections or "
			"its node balances" ) );

  auto slv = static_cast< CDASolver * >( attach_cfg( uc.get() , sname ) );
  // unregistered and deleted however the function ends
  std::unique_ptr< Solver , std::function< void( Solver * ) > > own( slv ,
   [ & ]( Solver * x ) { uc->unregister_Solver( x , true ); } );

  if( ( slv->compute( false ) != Solver::kOK ) ||
      ( ! slv->has_dual_solution() ) )
   return( std::string( "not solved" ) );
  slv->get_var_solution();
  slv->get_dual_solution();
  r.value = slv->get_var_value();
  const auto & rows = uc->get_node_injection_constraints();
  for( Index t = 0 ; t < 2 ; ++t )
   for( Index n = 0 ; n < 3 ; ++n )
    r.duals.push_back( rows[ t ][ n ].get_dual() );
  for( Index t = 0 ; t < 2 ; ++t ) {
   auto sol = static_cast< NetworkBlockSolution * >(
		    uc->get_network_block( t )->get_Solution( nullptr ) );
   for( Index n = 0 ; n < 3 ; ++n )
    r.injections.push_back( sol->get_node_injection()[ 0 ][ n ] );
   delete sol;
   }

  // the demand of node 2 at the first instant, set on the network
  std::vector< double > d = { 12 };
  net->set_active_demand( Block::MF_dbl_sp( d ) , Subset( { 2 } ) , true ,
			  eModBlck , eModBlck );
  if( slv->compute( false ) != Solver::kOK )
   return( std::string( "not solved after the change of the demand" ) );
  r.changed = slv->get_var_value();
  return( std::string() );
  };

 Result full , father;
 for( auto [ in_father , r ] : { std::pair< bool , Result * >( false ,
							       & full ) ,
				 std::pair< bool , Result * >( true ,
							       & father ) } ) {
  const auto what = std::string( "balance " ) +
		    ( in_father ? "in UCBlock" : "in the network" );
  try {
   const auto err = solve( in_father , *r );
   check( err.empty() , what + ": " + err );
   }
  catch( std::exception & e ) {
   check( false , what + ": throws " + e.what() );
   }
  }

 const std::string what = "balance in UCBlock";
 check( close( full.value , father.value ) , what + ": value " +
	str( father.value ) + " instead of " + str( full.value ) );
 check( close( full.changed , father.changed ) , what + ", demand changed "
	"on the network: value " + str( father.changed ) + " instead of " +
	str( full.changed ) );
 bool same = ( full.duals.size() == father.duals.size() ) &&
	     ( full.injections.size() == father.injections.size() );
 for( Index i = 0 ; same && ( i < full.duals.size() ) ; ++i )
  same = close( full.duals[ i ] , father.duals[ i ] );
 check( same , what + ": the duals of the rows (1) are not those of the "
	"full model" );
 same = full.injections.size() == father.injections.size();
 for( Index i = 0 ; same && ( i < full.injections.size() ) ; ++i )
  same = close( full.injections[ i ] , father.injections[ i ] );
 check( same , what + ": the node injections of the Solution are not those "
	"of the full model" );

 // the BlockConfig asks for it, and the Variable of the network are
 // generated before those of UCBlock, as a Solver attached to the network
 // does: the network still leaves its balance rows to UCBlock
 {
  std::unique_ptr< UCBlock > uc( dynamic_cast< UCBlock * >(
						 Block::new_Block( g ) ) );
  bc->apply( uc.get() );
  auto net = uc->get_network_block( 0 );
  net->generate_abstract_variables();
  uc->generate_abstract_variables();
  uc->generate_abstract_constraints();
  check( net->balance_in_father() && ( ! net->get_node_injection( 0 ) ) ,
	 what + ", network generated first: the network keeps its node "
	 "injections" );
  }
 }

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/* The start-up tiers: a start-up after d instants off costs the StartUpCost
 * of its instant plus the cost of the tier of d [see ThermalUnitBlock]. The
 * unit is wanted on at 0 and at 4 and costs 5 at the minimum power in
 * between; with the tiers ( 1 , 2 ) and ( 3 , 20 ), i.e., 2 for a hot start
 * after 1 or 2 instants off and 20 for a cold one after 3 or more, the best
 * of the instants 1 , 2 , 3 is to be on at one of them and to restart once
 * hot, 7, rather than to stay on (15) or to restart cold (20), and the
 * optimum is 2 - 100 + 7 - 100 = -191. Then a negative and a zero tier, a
 * unit cold before the horizon, a minimum down time 2 and a unit on before
 * the horizon, in every formulation (3bin and T with the matching variables
 * and with the indicators of SUTypes) and with every DP Solver, against the
 * brute force; so are a unit shut down at the beginning of 0 with
 * MinDownTime 0, a cold delay beyond the horizon (also with the unit cold
 * before it), one and four tiers, a
 * tier below the minimum down time, two equal last tiers and a nuclear
 * unit with the tiers. A change of a single coefficient of a tier through
 * the Objective is either refused, leaving the Objective and the costs as
 * they were, or followed by every Solver. Then, with the Solver attached,
 * the initial state and the costs of the tiers change by the setters (also
 * to two equal tiers and back) and through the Objective, where decreasing
 * costs are refused in the same way, and finally the data checks of
 * deserialize() and of the setter, and the refusal of the restricted DP
 * formulation. */

static void test_startup_tiers( void )
{
 TUData d;
 d.T = 5;
 d.minP = 1;
 d.maxP = d.ru = d.rd = d.su = d.sd = 10;
 d.initUD = -1;
 d.lin = { -10 , 5 , 5 , 5 , -10 };
 d.tierL = { 1 , 3 };
 d.tierK = { 2 , 20 };
 const std::vector< int > forms = { 0 , 1 , 2 , 3 , 4 , 5 , 6 ,
                                    ThermalUnitBlock::SUTypes ,
                                    1 | ThermalUnitBlock::SUTypes };
 const std::vector< int > free( d.T , -1 );

 auto run = [ & ]( double expected , const std::string & what ) {
  check( close( brute_force( d , free ) , expected ) ,
         what + ": the brute force gives " + str( brute_force( d , free ) ) +
         " instead of " + str( expected ) );
  check_all_forms( [ & ]() { return( new_TU( d ) ); } , expected , what ,
                   forms );
  };

 run( -191 , "start-up tiers, keeping warm" );

 // a last tier as dear as the one before, which the dynamic programs drop
 d.tierL = { 1 , 3 , 4 };
 d.tierK = { 2 , 20 , 20 };
 run( -191 , "start-up tiers, two equal last tiers" );
 d.tierL = { 1 , 3 };
 d.tierK = { 2 , 20 };

 // a hot start that pays back 5 out of a StartUpCost of 10, and a free
 // cold one: 5 at 0, then 10 by either a cold restart or a hot one after
 // an instant on
 d.suc.assign( d.T , 10 );
 d.tierK = { -5 , 0 };
 run( -185 , "start-up tiers, a negative and a zero tier" );
 d.suc.clear();
 d.tierK = { 2 , 20 };

 // off since 5 instants, the first start-up is cold
 d.initUD = -5;
 run( -173 , "start-up tiers, cold before the horizon" );

 // the minimum down time 2 leaves the restarts after 2 instants off
 d.initUD = -2;
 d.minDown = 2;
 run( -191 , "start-up tiers, minimum down time 2" );
 d.minDown = 1;

 // on before the horizon, no start-up at 0
 d.initUD = 3;
 d.initP = 5;
 run( -193 , "start-up tiers, on before the horizon" );
 d.initUD = -1;
 d.initP = 0;

 // shut down at the beginning of 0 with MinDownTime 0, which is taken as
 // 1: no start-up at 0, and the best is to restart hot at 1 or 2 and to
 // restart hot again at 4
 d.initUD = 0;
 d.minDown = 0;
 run( -91 , "start-up tiers, InitUpDownTime 0 and MinDownTime 0" );
 d.initUD = -1;
 d.minDown = 1;

 // the cold delay beyond the horizon: every start-up is hot
 d.tierL = { 1 , 9 };
 run( -196 , "start-up tiers, the cold delay beyond the horizon" );
 // but the first one, off since longer than that before the horizon
 d.initUD = -10;
 run( brute_force( d , free ) , "start-up tiers, the cold delay beyond the "
      "horizon, cold before it" );
 d.initUD = -1;

 // a single tier, i.e., every start-up costs 7 more
 d.tierL = { 1 };
 d.tierK = { 7 };
 run( -186 , "start-up tiers, a single tier" );

 // four tiers: hot at 0 after 1 instant off, then after 3 instants off
 d.tierL = { 1 , 2 , 3 , 4 };
 d.tierK = { 1 , 2 , 4 , 8 };
 run( -195 , "start-up tiers, four tiers" );

 // the minimum down time 3 skips the first tier, and the off runs of 3
 // and 4 instants are in the second one
 {
  auto e = d;
  e.T = 6;
  e.lin = { -10 , 5 , 5 , 5 , 5 , -10 };
  e.minDown = 3;
  e.initUD = -3;
  e.tierL = { 1 , 2 , 5 };
  e.tierK = { 1 , 3 , 9 };
  const std::vector< int > free6( e.T , -1 );
  check( close( brute_force( e , free6 ) , -194 ) ,
         "start-up tiers, a tier below the minimum down time: the brute "
         "force gives " + str( brute_force( e , free6 ) ) +
         " instead of -194" );
  check_all_forms( [ & ]() { return( new_TU( e ) ); } , -194 ,
                   "start-up tiers, a tier below the minimum down time" ,
                   forms );
  }
 d.tierL = { 1 , 3 };
 d.tierK = { 2 , 20 };

 // a nuclear unit, whose modulations are bound by the ramps 3, with the
 // tiers, in every formulation, against the brute force
 {
  auto e = d;
  e.nuclear = true;
  e.mru = e.mrd = 3;
  e.lin = { -10 , 5 , -5 , 5 , -10 };
  const std::vector< int > free5( e.T , -1 );
  const double bf = brute_force( e , free5 );
  check_all_forms( [ & ]() { return( new_TU( e ) ); } , bf ,
                   "start-up tiers, a nuclear unit" , forms );
  }

 // a change through the Objective of the coefficient of a single
 // Variable of the tiers, on a unit off since 2 instants, whose start-up
 // at 1 would be in the last tier: either it is refused, or every Solver
 // gives the same value after it (in 3bin and T the last tier is on the
 // start-up variables, and changing it there moved the tier for the
 // dynamic programs only)
 if( ! milp_solver().empty() ) {
  auto e = d;
  e.initUD = -2;
  e.lin = { -10 , 50 , 50 , 50 , -10 };
  for( int wf : forms ) {
   std::size_t n = 0;
   for( std::size_t i = 0 ; ( i == 0 ) || ( i < n ) ; ++i ) {
    auto tub = new_TU( e );
    generate_all_wf( tub , wf );
    const auto terms = tub->start_up_tier_objective( e.tierK );
    n = terms.size();
    if( i >= n ) {
     delete tub;
     break;
     }
    std::vector< Solver * > slv;
    slv.push_back( attach_cfg( tub , milp_solver() ) );
    for( const auto & sn : THERMAL_DP ) {
     slv.push_back( new_DP( sn ) );
     tub->register_Solver( slv.back() );
     }
    auto of = static_cast< DQuadFunction * >(
     static_cast< FRealObjective * >( tub->get_objective() )->
                                                         get_function() );
    DQuadFunction::Vec_FunctionValue val( 1 , terms[ i ].second + 5 );
    Subset idx( 1 , of->is_active( terms[ i ].first ) );
    bool refused = false;
    try {
     of->modify_linear_coefficients( std::move( val ) , std::move( idx ) ,
                                     true );
     }
    catch( std::invalid_argument & ) {
     refused = true;
     }
    if( refused )
     check( ( of->get_linear_coefficient( of->is_active( terms[ i ].first ) )
              == terms[ i ].second ) &&
            ( tub->get_start_up_tier_cost() == e.tierK ) ,
            "start-up tiers, one coefficient of a tier through the "
            "Objective, wf " + std::to_string( wf ) + ", Variable " +
            std::to_string( i ) + ": refused, but the Objective or the "
            "costs changed" );
    else {
     std::vector< double > v;
     for( auto s : slv )
      v.push_back( s->compute() == Solver::kOK ? s->get_ub() : INF );
     for( std::size_t k = 1 ; k < v.size() ; ++k )
      check( close( v[ k ] , v[ 0 ] ) ,
             "start-up tiers, one coefficient of a tier through the "
             "Objective, wf " + std::to_string( wf ) + ", Variable " +
             std::to_string( i ) + ": " + slv[ k ]->classname() +
             " gives " + str( v[ k ] ) + " and " + slv[ 0 ]->classname() +
             " " + str( v[ 0 ] ) );
     }
    for( auto s : slv )
     tub->unregister_Solver( s , true );
    delete tub;
    }
   }
  }

 // the changes with the Solver attached: InitUpDownTime -5 (cold start at
 // 0), back to -1, the tiers ( 2 , 3 ) by the setter, the cold restart
 // now cheaper than keeping warm (-195), and ( 1 , 3 ) through the
 // Objective (-196)
 const auto sname = milp_solver();
 for( int wf : forms ) {
  const auto what = "start-up tiers changed, wf " + std::to_string( wf );
  auto tub = new_TU( d );
  generate_all_wf( tub , wf );
  std::vector< Solver * > slv;
  if( ! sname.empty() )
   slv.push_back( attach_cfg( tub , sname ) );
  for( const auto & s : THERMAL_DP ) {
   slv.push_back( new_DP( s ) );
   tub->register_Solver( slv.back() );
   }

  auto solve = [ & ]( double expected , const std::string & step ) {
   for( auto s : slv ) {
    const auto status = s->compute();
    const double v = ( status == Solver::kOK ) ? s->get_ub() : INF;
    check( close( v , expected ) , what + ", " + step + ": " +
           s->classname() + " gives " + str( v ) + " instead of " +
           str( expected ) );
    }
   };

  solve( -191 , "as read" );
  const std::vector< int > cold( 1 , -5 );
  tub->set_init_updown_time( Block::MF_int_sp( cold ) , Range( 0 , 1 ) );
  solve( -173 , "InitUpDownTime -5" );
  const std::vector< int > hot( 1 , -1 );
  tub->set_init_updown_time( Block::MF_int_sp( hot ) , Range( 0 , 1 ) );
  // two equal tiers, i.e., one for the dynamic programs, and back
  const std::vector< double > k20 = { 20 , 20 } , k0 = { 2 , 20 };
  tub->set_startup_tier_costs( Block::MF_dbl_sp( k20 ) , Range( 0 , 2 ) );
  {
   auto e = d;
   e.tierK = k20;
   solve( brute_force( e , free ) , "tiers ( 20 , 20 ) by the setter" );
   }
  tub->set_startup_tier_costs( Block::MF_dbl_sp( k0 ) , Range( 0 , 2 ) );
  solve( -191 , "tiers ( 2 , 20 ) again by the setter" );
  const std::vector< double > k1 = { 2 , 3 };
  tub->set_startup_tier_costs( Block::MF_dbl_sp( k1 ) , Range( 0 , 2 ) );
  solve( -195 , "tiers ( 2 , 3 ) by the setter" );

  // the last tier, on the start-up variables in 3bin and T, is refused
  // there through the Objective
  const std::vector< double > k3 = { 1 , 4 };
  bool refused = false;
  try {
   tub->start_up_tier_objective( k3 );
   }
  catch( std::invalid_argument & ) {
   refused = true;
   }
  check( refused == ( ( wf & 7 ) <= 1 ) ,
         what + ": the cost of the last tier through the Objective " +
         ( refused ? "refused" : "accepted" ) );

  const std::vector< double > k2 = { 1 , 3 };
  auto of = static_cast< DQuadFunction * >(
   static_cast< FRealObjective * >( tub->get_objective() )->get_function() );
  Subset idx;
  std::vector< double > val;
  for( const auto & [ var , coef ] : tub->start_up_tier_objective( k2 ) ) {
   idx.push_back( of->is_active( var ) );
   val.push_back( coef );
   }
  of->modify_linear_coefficients( std::move( val ) , std::move( idx ) ,
                                  false );
  check( tub->get_start_up_tier_cost() == k2 ,
         what + ": the costs ( 1 , 3 ) through the Objective are not those "
         "of the unit" );
  solve( -196 , "tiers ( 1 , 3 ) through the Objective" );

  // ( 5 , 3 ) through the Objective decreases: refused before anything
  // changes, the Objective back to ( 1 , 3 )
  const std::vector< double > k4 = { 5 , 3 };
  idx.clear();
  val.clear();
  for( const auto & [ var , coef ] : tub->start_up_tier_objective( k4 ) ) {
   idx.push_back( of->is_active( var ) );
   val.push_back( coef );
   }
  refused = false;
  try {
   of->modify_linear_coefficients( std::move( val ) , std::move( idx ) ,
                                   false );
   }
  catch( std::invalid_argument & ) {
   refused = true;
   }
  bool same = tub->get_start_up_tier_cost() == k2;
  for( const auto & [ var , coef ] : tub->start_up_tier_objective( k2 ) )
   same = same && ( of->get_linear_coefficient( of->is_active( var ) ) ==
                    coef );
  check( refused && same , what + ": the decreasing costs ( 5 , 3 ) through "
         "the Objective " + ( refused ? "refused, but the Objective or the "
                              "costs changed" : "accepted" ) );
  solve( -196 , "decreasing tiers through the Objective refused" );

  for( auto s : slv )
   tub->unregister_Solver( s , true );
  delete tub;
  }

 // decreasing costs, delays not increasing or 0: refused by deserialize()
 // (the Block is then not built, see new_TU()), and decreasing costs by
 // the setter, which changes nothing
 auto refused = [ & ]( const std::string & what ) {
  bool thrown = false;
  try {
   delete new_TU( d );
   }
  catch( std::exception & ) {
   thrown = true;
   }
  check( thrown , "start-up tiers: " + what + " not refused" );
  };
 d.tierK = { 20 , 2 };
 refused( "decreasing costs" );
 d.tierK = { 2 , 20 };
 d.tierL = { 3 , 3 };
 refused( "equal delays" );
 d.tierL = { 0 , 3 };
 refused( "a delay 0" );
 d.tierL = { 1 , 3 };

 auto tub = new_TU( d );
 bool thrown = false;
 try {
  const std::vector< double > k = { 30 };
  tub->set_startup_tier_costs( Block::MF_dbl_sp( k ) , Range( 0 , 1 ) );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown && ( tub->get_start_up_tier_cost() == d.tierK ) ,
        "start-up tiers: a decreasing cost by the setter not refused, or the "
        "costs changed" );
 delete tub;

 // the restricted DP formulation, whose arcs join after the Objective is
 // written, does not take them
 tub = new_TU( d );
 thrown = false;
 try {
  generate_all_wf( tub , 3 | ThermalUnitBlock::DPRestr );
  }
 catch( std::invalid_argument & ) {
  thrown = true;
  }
 check( thrown , "start-up tiers: the restricted DP formulation not "
        "refused" );
 delete tub;
 }

/*--------------------------------------------------------------------------*/
/* The costs of the start-up tiers through the Objective, on the unit of
 * test_startup_tiers() in every formulation: the coefficients of the first
 * tier set to -3.3, which with the cold tier 20 on the start-up variables of
 * 3bin and T is the cost 16.7, whose difference with 20 is not -3.3 in
 * floating point, are taken, and every Solver gives the value of the brute
 * force; a change of the tiers that is refused, made with the linear term of
 * the power at 0 in the same Modification, leaves the Objective, that term
 * included, and the costs as they were. Then the Variable of the tiers of a
 * schedule whose commitment is integer up to 1e-5 are those of the integer
 * one, and a Solution keeps those of a fractional point. */

static void test_startup_tiers_objective( void )
{
 TUData d;
 d.T = 5;
 d.minP = 1;
 d.maxP = d.ru = d.rd = d.su = d.sd = 10;
 d.initUD = -1;
 d.lin = { -10 , 5 , 5 , 5 , -10 };
 d.tierL = { 1 , 3 };
 d.tierK = { 2 , 20 };
 const std::vector< int > forms = { 0 , 1 , 2 , 3 , 4 , 5 , 6 ,
                                    ThermalUnitBlock::SUTypes ,
                                    1 | ThermalUnitBlock::SUTypes };
 const std::vector< int > free( d.T , -1 );
 const auto sname = milp_solver();
 const std::vector< double > k = { 20 - 3.3 , 20 };
 auto e = d;
 e.tierK = k;
 const double bf = brute_force( e , free );

 for( int wf : forms ) {
  const auto what = "start-up tiers through the Objective, wf " +
                    std::to_string( wf );
  auto tub = new_TU( d );
  generate_all_wf( tub , wf );
  std::vector< Solver * > slv;
  if( ! sname.empty() )
   slv.push_back( attach_cfg( tub , sname ) );
  for( const auto & s : THERMAL_DP ) {
   slv.push_back( new_DP( s ) );
   tub->register_Solver( slv.back() );
   }
  auto of = static_cast< DQuadFunction * >(
   static_cast< FRealObjective * >( tub->get_objective() )->get_function() );

  // the first tier at -3.3 from the cold one, as a price would give it
  Subset idx;
  std::vector< double > val;
  for( const auto & [ var , coef ] : tub->start_up_tier_objective( k ) ) {
   idx.push_back( of->is_active( var ) );
   val.push_back( ( std::abs( coef + 3.3 ) < 1e-9 ) ? -3.3 : coef );
   }
  std::vector< std::pair< Index , double > > iv;
  for( Index i = 0 ; i < idx.size() ; ++i )
   iv.push_back( { idx[ i ] , val[ i ] } );
  std::sort( iv.begin() , iv.end() );
  idx.clear();
  val.clear();
  for( const auto & [ i , v ] : iv ) {
   idx.push_back( i );
   val.push_back( v );
   }
  bool refused = false;
  try {
   if( ! idx.empty() )
    of->modify_linear_coefficients( std::move( val ) , std::move( idx ) ,
                                    true );
   }
  catch( std::invalid_argument & ) {
   refused = true;
   }
  check( ! refused , what + ": the costs ( 16.7 , 20 ) refused" );
  if( ! refused ) {
   const auto kk = tub->get_start_up_tier_cost();
   check( close( kk[ 0 ] , k[ 0 ] ) && ( kk[ 1 ] == k[ 1 ] ) ,
          what + ": the costs ( 16.7 , 20 ) are not those of the unit" );
   for( auto s : slv ) {
    const auto status = s->compute();
    const double v = ( status == Solver::kOK ) ? s->get_ub() : INF;
    check( close( v , bf ) , what + ": " + s->classname() + " gives " +
           str( v ) + " instead of " + str( bf ) );
    }
   }

  // decreasing tiers and the linear term of p_0 in one Modification
  const auto k0 = tub->get_start_up_tier_cost();
  const std::vector< double > kd = { 25 , 20 };
  const Index ip = of->is_active( & tub->get_active_power( 0 )[ 0 ] );
  const double lp = of->get_linear_coefficient( ip );
  std::vector< std::pair< Index , double > > jv( 1 , { ip , lp + 7 } );
  for( const auto & [ var , coef ] : tub->start_up_tier_objective( kd ) )
   jv.push_back( { of->is_active( var ) , coef } );
  std::sort( jv.begin() , jv.end() );
  idx.clear();
  val.clear();
  for( const auto & [ i , v ] : jv ) {
   idx.push_back( i );
   val.push_back( v );
   }
  refused = false;
  try {
   of->modify_linear_coefficients( std::move( val ) , std::move( idx ) ,
                                   true );
   }
  catch( std::invalid_argument & ) {
   refused = true;
   }
  bool same = ( tub->get_start_up_tier_cost() == k0 ) &&
              ( of->get_linear_coefficient( ip ) == lp );
  for( const auto & [ var , coef ] : tub->start_up_tier_objective( k0 ) )
   same = same && ( of->get_linear_coefficient( of->is_active( var ) ) ==
                    coef );
  if( jv.size() > 1 )
   check( refused && same , what + ": decreasing costs with the linear "
          "term of the power " + ( refused ? "refused, but the Objective or "
                                   "the costs changed" : "accepted" ) );

  for( auto s : slv )
   tub->unregister_Solver( s , true );
  delete tub;
  }

 // the Variable of the tiers of the schedule on at 0 and at 2, with the
 // commitment exact and off by 1e-5 at most, and those of a fractional
 // point kept by a Solution
 for( int wf : forms ) {
  const auto what = "start-up tiers of a schedule, wf " +
                    std::to_string( wf );
  auto tub = new_TU( d );
  generate_all_wf( tub , wf );
  const auto terms = tub->start_up_tier_objective( d.tierK );
  if( terms.empty() ) {
   delete tub;
   continue;
   }
  auto U = tub->get_commitment( 0 );
  auto P = tub->get_active_power( 0 );
  const std::vector< double > u = { 1 , 0 , 1 , 0 , 0 };
  auto put = [ & ]( double eps ) {
   for( Index t = 0 ; t < d.T ; ++t ) {
    U[ t ].set_value( u[ t ] ? 1 - eps : eps );
    P[ t ].set_value( u[ t ] ? 5 : 0 );
    }
   for( const auto & tt : terms )
    tt.first->set_value( 0.25 );
   tub->set_solution();
   std::vector< double > x;
   for( const auto & tt : terms )
    x.push_back( tt.first->get_value() );
   return( x );
   };
  const auto exact = put( 0 );
  check( put( 9e-6 ) == exact , what + ": the commitment off by 9e-6 gives "
         "other Variable of the tiers" );

  put( 0.5 );   // fractional: the tiers are left as they are, 0.25
  auto sol = tub->get_Solution( nullptr , false );
  for( const auto & tt : terms )
   tt.first->set_value( 0 );
  sol->write( tub );
  bool kept = true;
  for( const auto & tt : terms )
   kept = kept && ( tt.first->get_value() == 0.25 );
  check( kept , what + ": a Solution of a fractional point does not keep "
         "the Variable of the tiers" );
  delete sol;
  delete tub;
  }
 }

/*--------------------------------------------------------------------------*/
/* The Objective of a NuclearUnitBlock with Variable that others append to
 * it, as a LagBFunction does with those of a relaxed row that are not
 * there: the BlockConfig of NUBCfg-T-obj.txt asks for the terms of the
 * costs of the rules, hence the unit with no cost of its downward steps has
 * them, with coefficient 0 and the cost absent; with a Variable appended
 * after them, a change of the coefficient of d_0 is the cost of the
 * downward step at 0, and a dynamic program refuses the appended Variable,
 * which it could not price. */

static void test_nuclear_objective_appended( void )
{
 NURules d;
 d.T = 6;
 d.L = 2;
 d.lin.assign( d.T , -1 );
 d.cnst.assign( d.T , 0 );
 d.suc.assign( d.T , 0 );
 ColVariable x;
 auto nub = new_rules_NU( d );
 generate_from_file( nub , "NUBCfg-T-obj.txt" );
 auto of = static_cast< DQuadFunction * >(
  static_cast< FRealObjective * >( nub->get_objective() )->get_function() );
 auto D = nub->get_modulation_down();
 const bool term = D && ( of->is_active( & D[ 0 ] ) <
                          of->get_num_active_var() );
 check( term && nub->get_down_modulation_cost().empty() ,
        "appended Variable: the Objective asked for the terms of the rules "
        "has none for the downward steps, or the cost is not absent" );
 if( term ) {
  DQuadFunction::v_coeff_triple a;
  a.push_back( std::make_tuple( & x , 1.0 , 0.0 ) );
  of->add_variables( std::move( a ) , eNoBlck );
  of->modify_linear_coefficient( of->is_active( & D[ 0 ] ) , 3 );
  check( ( nub->get_down_modulation_cost().size() == d.T ) &&
         ( nub->get_down_modulation_cost()[ 0 ] == 3 ) , "appended Variable: "
         "the coefficient of d_0 is not the cost of the downward step at "
         "0" );
  }
 delete nub;

 nub = new_rules_NU( d );
 generate_from_file( nub , "TUBCfg-T.txt" );
 auto slv = Solver::new_Solver( "NuclearUnitExtDPSolver" );
 nub->register_Solver( slv );
 of = static_cast< DQuadFunction * >(
  static_cast< FRealObjective * >( nub->get_objective() )->get_function() );
 DQuadFunction::v_coeff_triple a;
 a.push_back( std::make_tuple( & x , 1.0 , 0.0 ) );
 of->add_variables( std::move( a ) , eNoBlck );
 bool thrown = false;
 try {
  slv->compute();
  }
 catch( std::logic_error & ) {
  thrown = true;
  }
 check( thrown , "appended Variable: the dynamic program does not refuse "
        "it" );
 nub->unregister_Solver( slv , true );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The continuous relaxation of F2 is not below those of F0 and JZ, as F2
 * ties the output before a shut-down at 0 to the initial power as they do,
 * on the random data of the rules with all their options. */

static void test_nuclear_F2_dominates( void )
{
 int compared = 0;
 for( int i = 0 ; i < 160 ; ++i ) {
  auto d = random_rules( 4000 + i , false );
  std::map< std::string , double > lp;
  bool all = true;
  for( const auto & f : NU_FORMS ) {
   if( ( f.first != "F0" ) && ( f.first != "F2" ) && ( f.first != "JZ" ) )
    continue;
   auto nub = new_rules_NU( d );
   try {
    generate_from_file( nub , f.second );
    lp[ f.first ] = relaxation_value( nub );
    }
   catch( std::logic_error & ) {
    all = false;
    }
   delete nub;
   }
  if( ( ! all ) || std::isnan( lp[ "F2" ] ) || ( lp[ "F2" ] == INF ) )
   continue;
  ++compared;
  const double tol = 1e-6 * std::max( 1.0 , std::abs( lp[ "F2" ] ) );
  for( const std::string x : { "F0" , "JZ" } )
   check( lp[ x ] <= lp[ "F2" ] + tol , "F2 against " + x + ", random " +
          std::to_string( i ) + " (" + describe( d ) + "): the relaxation "
          "of F2 (" + str( lp[ "F2" ] ) + ") is below that of " + x + " (" +
          str( lp[ x ] ) + ")" );
  }
 if( ! milp_solver().empty() )
  check( compared > 50 , "F2 against F0 and JZ: only " +
         std::to_string( compared ) + " cases compared" );
 }

/*--------------------------------------------------------------------------*/
/* is_feasible() of a NuclearUnitBlock checks every group of rows: the
 * schedule on at 0 and at 2 of a unit off before the horizon, with no
 * modulation, satisfies the rows of the unit with at most 2 start-ups in a
 * week of 6 instants and not those of the unit with at most 1. Then F4 with
 * the deep decreases counted once has the starts of the downward
 * modulations, which its rows (31) read. */

static void test_nuclear_feasible_all_rows( void )
{
 NURules d;
 d.T = 6;
 d.initUD = -2;
 d.minUp = d.minDown = 1;
 d.day = 3;
 d.week = 6;
 d.lin.assign( d.T , 0 );
 d.cnst.assign( d.T , 0 );
 d.suc.assign( d.T , 0 );
 const std::vector< double > u = { 1 , 0 , 1 , 0 , 0 , 0 };
 SimpleConfiguration< double > tol( 1e-7 );
 for( int W : { 2 , 1 } ) {
  d.W = W;
  auto nub = new_rules_NU( d );
  generate_from_file( nub , "TUBCfg-T.txt" );
  for( Index t = 0 ; t < d.T ; ++t ) {
   nub->get_commitment( 0 )[ t ].set_value( u[ t ] );
   nub->get_active_power( 0 )[ t ].set_value( u[ t ] ? 30 : 0 );
   nub->get_modulation()[ t ].set_value( 0 );
   if( auto D = nub->get_modulation_down() )
    D[ t ].set_value( 0 );
   }
  nub->set_solution();
  const bool feas = nub->is_feasible( true , & tol );
  const std::string got = feas ? "feasible"
                                : "infeasible, " + violated_row( nub , 1e-7 );
  check( feas == ( W == 2 ) , "is_feasible, 2 start-ups in a week of at "
         "most " + std::to_string( W ) + ": " + got );
  delete nub;
  }

 NURules e;
 e.T = 6;
 e.L = 3;
 e.thr = 30;
 e.grad = 5;
 e.dcost = 1;
 e.once = 1;
 auto nub = new_rules_NU( e );
 generate_from_file( nub , "NUBCfg-T-F4.txt" );
 auto sd = nub->get_static_variable_v< ColVariable >( "m_start_dn_nuclear" );
 check( sd && ( sd->size() == e.T ) , "F4 with the deep decreases counted "
        "once: no starts of the downward modulations" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The rows (45) of the landing of a deep decrease of F2 take the threshold
 * within [ P^mn_t , P^mx_t ]: with the availability that brings P^mx_1 to 25,
 * below the threshold 30, the row of the upper side gives the cases of the
 * split a nonnegative coefficient, so that it is never weaker than the
 * upper bound of the box, and so does the lower side with the opposite
 * sign. */

static void test_nuclear_deep_landing_box( void )
{
 NURules d;
 d.T = 4;
 d.L = 2;
 d.thr = 30;
 d.grad = 5;
 d.dcost = 1;
 d.su = d.sd = 25;
 d.av = { 1 , 0.5 , 1 , 1 };
 auto nub = new_rules_NU( d );
 generate_from_file( nub , "NUBCfg-T-F2.txt" );
 const ColVariable * P = nub->get_active_power( 0 );
 const ColVariable * U = nub->get_commitment( 0 );
 const ColVariable * V = nub->get_start_up();
 auto thermal = [ & ]( const ColVariable * x ) {
  for( const ColVariable * b : { P , U , V } )
   if( b && ( x >= b ) && ( x < b + d.T ) )
    return( true );
  return( false );
  };
 Index n = 0;
 nub->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
  if( g.get_name() != "DeepLanding_Nuclear" )
   return;
  g.for_each( [ & ]( Constraint & c ) {
   auto rc = dynamic_cast< FRowConstraint * >( & c );
   if( ! rc )
    return;
   ++n;
   const bool upper = ( rc->get_lhs() == -INF );
   auto lf = static_cast< LinearFunction * >( rc->get_function() );
   for( const auto & [ x , coeff ] : lf->get_v_var() )
    if( ! thermal( static_cast< const ColVariable * >( x ) ) )
     check( upper ? ( coeff >= 0 ) : ( coeff <= 0 ) , "landing of the deep "
            "decrease: the threshold above P^mx_t gives a case of the "
            "split the coefficient " + str( coeff ) + " in the row of the " +
            ( upper ? "upper" : "lower" ) + " side" );
   } );
  } );
 check( n > 0 , "landing of the deep decrease: no row" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/
/* The stability after a start-up longer than the minimum up time goes back
 * to t - tau^v: with tau^+ = 1, tau^- = 3, tau^v = 3 and the unit off before
 * the horizon, the point u = ( 0 , 1/2 , 1/2 , 1/2 ), v_1 = 1/2, m_3 = 1/2
 * satisfies the turn-on rows (39) and the cliques of the start-ups on the
 * windows of tau^+ + tau^- instants, but not m_3 + w_1 <= u_0, in F2 and
 * in F1; and the output before the move is bounded by its cases: on
 * a unit on throughout, p_0 = P^mx with half a full step up and half a full
 * step down at 1 violates the row of the upper side. */

static void test_nuclear_stability_back_and_before( void )
{
 NURules d;
 d.T = 4;
 d.initUD = -5;
 d.minUp = 1;
 d.minDown = 3;
 d.Bv = 3;
 for( const std::string cfg : { "NUBCfg-T-F2.txt" , "TUBCfg-T.txt" } ) {
  auto nub = new_rules_NU( d );
  generate_from_file( nub , cfg );
  const std::vector< double > u = { 0 , 0.5 , 0.5 , 0.5 };
  auto U = nub->get_commitment( 0 );
  auto V = nub->get_start_up();
  auto W = nub->get_shut_down();
  auto M = nub->get_modulation();
  for( Index t = 0 ; t < d.T ; ++t ) {
   U[ t ].set_value( u[ t ] );
   V[ t ].set_value( t == 1 ? 0.5 : 0 );
   W[ t ].set_value( 0 );
   M[ t ].set_value( t == 3 ? 0.5 : 0 );
   }
  Index n = 0 , nv = 0;
  nub->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
   if( ( g.get_name() != "StartUpTurnOn_Nuclear" ) &&
       ( g.get_name() != "StartUpStabilityBack_Nuclear" ) )
    return;
   g.for_each( [ & ]( Constraint & c ) {
    if( auto rc = dynamic_cast< RowConstraint * >( & c ) ) {
     ++n;
     rc->compute();
     if( rc->abs_viol() > 1e-9 )
      ++nv;
     }
    } );
   } );
  check( ( n > 0 ) && ( nv > 0 ) , "stability after a start-up past the "
         "minimum up time (" + cfg + "): the point is not cut" );
  delete nub;
  }

 NURules e;
 e.T = 3;
 e.L = 2;
 auto nub = new_rules_NU( e );
 generate_from_file( nub , "NUBCfg-T-F2.txt" );
 auto P = nub->get_active_power( 0 );
 auto U = nub->get_commitment( 0 );
 auto M = nub->get_modulation();
 auto D = nub->get_modulation_down();
 for( Index t = 0 ; t < e.T ; ++t ) {
  U[ t ].set_value( 1 );
  P[ t ].set_value( e.maxP );
  M[ t ].set_value( t == 1 ? 1 : 0 );
  D[ t ].set_value( t == 1 ? 0.5 : 0 );
  }
 Index n = 0 , nv = 0;
 nub->for_each_constraint_group( [ & ]( const BaseGroup & g ) {
  if( g.get_name() != "ModulationBefore_Nuclear" )
   return;
  g.for_each( [ & ]( Constraint & c ) {
   if( auto rc = dynamic_cast< RowConstraint * >( & c ) ) {
    ++n;
    rc->compute();
    if( rc->abs_viol() > 1e-9 )
     ++nv;
    }
   } );
  } );
 check( ( n > 0 ) && ( nv > 0 ) , "the output before the move: the point "
        "is not cut" );
 delete nub;
 }

/*--------------------------------------------------------------------------*/

int main( int argc , char ** argv )
{
 // --stats: the tests of the formulations of the nuclear unit print their
 // statistics; --nuclear-forms: only those tests are run
 bool only_forms = false;
 for( int i = 1 ; i < argc ; ++i ) {
  const std::string a = argv[ i ];
  if( a == "--stats" )
   print_stats = true;
  if( a == "--nuclear-forms" )
   only_forms = true;
  }
 if( only_forms ) {
  try {
   test_nuclear_forms_DP();
   test_nuclear_forms_LP_chain();
   test_nuclear_forms_local_hull();
   test_nuclear_band_persp();
   test_nuclear_case_persp();
   test_nuclear_forms_setters();
   }
  catch( std::exception & e ) {
   std::cout << "uncaught exception: " << e.what() << std::endl;
   ++failures;
   }
  std::cout << ( failures ? std::to_string( failures ) +
                            " case(s) FAILED" : "All tests passed!!" )
            << std::endl;
  return( failures ? 1 : 0 );
  }

 // --power-limits: only the test of the power limits, with the options
 // that follow [see test_power_limits()]
 if( ( argc > 1 ) && ( std::string( argv[ 1 ] ) == "--power-limits" ) ) {
  try {
   failures = test_power_limits( UCBLOCK_TEST_DIR ,
                                 std::vector< std::string >( argv + 2 ,
                                                             argv + argc ) );
   }
  catch( std::exception & e ) {
   std::cout << "uncaught exception: " << e.what() << std::endl;
   ++failures;
   }
  std::cout << ( failures ? std::to_string( failures ) +
                            " case(s) FAILED" : "All tests passed!!" )
            << std::endl;
  return( failures ? 1 : 0 );
  }

 int ret = 0;
 try {
  test_DP_one_instant();
  test_DP_ramps();
  test_DP_boundary();
  test_DP_random_linear();
  test_DP_random_quadratic();
  test_DP_pool();
  test_DP_fixed();
  test_DP_design();
  test_DP_set_min_up_down();
  test_DP_clamped_min_up_down();
  test_DP_nuclear();
  test_DP_sliding_min_sliver();
  test_sol_feasible();
  test_thermal_3bin_max_power();
  test_thermal_data_checks();
  test_thermal_DP_one_instant_run();
  test_thermal_DP_restricted();
  test_thermal_initial_power_change();
  test_nuclear_band_horizon();
  test_nuclear_band_tolerance();
  test_nuclear_band_initial_power();
  test_nuclear_band_rule();
  test_thermal_reserve_cost();
  test_thermal_reserve_t0();
  test_thermal_DP_two_rewarded_reserves();
  test_thermal_DP_domain_and_shutdown();
  test_thermal_DP_availability();
  test_thermal_power_limits_change();
  test_thermal_reactive_bounds();
  test_thermal_short_horizon_min_up_down();
  test_startup_tiers();
  test_startup_tiers_objective();
  test_nuclear_feasible_all_rows();
  test_nuclear_F2_dominates();
  test_nuclear_objective_appended();
  test_thermal_SUSD_varying_bounds();
  test_thermal_zero_ramp();
  test_thermal_initial_power_no_ramps();
  test_thermal_shut_down_at_zero();
  test_thermal_initial_power_above_max();
  test_thermal_initial_power_above_max_change();
  test_thermal_unordered_subset();
  test_thermal_cost_order();
  test_thermal_DP_as_rows();
  test_thermal_solution_restore();
  test_nuclear_modulation_ramps_change();
  test_nuclear_DP_fixing_unlocks();
  test_thermal_update_rows_groups();
  test_thermal_init_updown_change();
  failures += test_power_limits( UCBLOCK_TEST_DIR , { } );

  test_RT_thermal();
  test_RT_hydro();
  test_RT_other_units();
  test_RT_networks();
  test_cycle_basis();
  test_net_components();
  test_net_HVDC_flow();
  test_net_DCDF_shared();
  test_net_reference();
  test_net_ptdf();
  test_net_demand_change();
  test_net_ac_optional_data();
  test_serialize_round_trip();
  test_scale_design_guard();
  test_net_OTS_cost();
  test_net_negative_cost();
  test_net_unpriced_cost();
  test_net_cost_flip();
  test_net_angles();
  test_net_cost_solution( -1 , -1 );
  test_net_cost_solution( -1 , 0 );
  test_net_cost_solution( 0 , 0 );
  test_net_dual_prices();
  test_balance_in_father();
  test_balance_in_father_networks();
  test_net_no_lines();
  test_net_hyperarc_susceptance();
  test_RT_UCBlock();

  test_setters_thermal( 1 );
  test_setters_thermal( 3 );
  test_setters_UCBlock();
  test_mod_changes();
  test_fix_mods();
  test_zero_copy_lower_bound();
  test_few_copies_minimum();
  test_zero_copy_no_modification();
  test_replicate_without_objective();
  test_zero_copy_unknown_solver();
  test_design_reactive_bounds_linearization();
  test_OTS_resize_by_name();
  test_line_resize_linearization_by_name();
  test_resize_unit_unchanged_bounds();
  test_injection_bounds_derivative();
  test_resize_line_by_name();
  test_OTS_resize_linearization_by_name();
  test_thermal_replicate_objective();
  test_replicate_linearization_zones();
  test_getters_refuse_without_rows();
  test_sizing_names_refuse();
  test_line_derivative_solved();
  test_battery_resize_injection_bounds();
  test_resize_unit_bounds_once();
  test_unit_resize_zero();
  test_line_resize_zero();
  test_design_sizing_refusals();
  test_sizing_ranges_short_span();
  test_sizing_subset_throws_midway();
  test_battery_resize_as_setters();
  test_unit_sizing_names();

  test_hydro_delays();
  test_hydro_initial_volume();
  test_hydro_cyclic();
  test_hydro_data_checks();
  test_hydro_spillage();
  test_hydro_inertia();
  test_hydro_system();
  test_hydro_system_solution();

  test_net_solution_formats();
  test_net_scalar_data();
  test_sol_scalars();
  test_design_solution_formats();
  test_UC_solution_formats();
  test_UC_solution_clone_sum();

  test_battery_storage_balance();
  test_battery_initial_storage_sign();
  test_battery_set_cost_unsorted();
  test_battery_data_checks();
  test_battery_converter();
  test_kappa_linearization_design();
  test_intermittent_design_reserve();
  test_design_fixed_to_one();
  test_battery_two_kappas();
 test_battery_converter_infinite();
 test_battery_reserve_infinite();
 test_battery_free_rows_resolve();
  test_battery_design_modules();
  test_battery_converter_modules();
  test_slack_unit();

  test_zones_UCBlock();
  test_slack_no_inertia_UCBlock();
  test_network_constants_UCBlock();
  test_dual_signs_UCBlock();
  test_carriers_UCBlock();
  test_R3_copy();
  test_carriers_conversion_outputs();
  test_node_injection_bounds();
  test_zone_rows_two_nodes();
  test_storage_infinite_bounds();
  test_ac_flow_group();
  test_ac_line_losses_virtual();
  test_design_missing_subnetworks();

  test_thermal_DP_cost_change();
  test_thermal_DP_extended_fixing();
  test_thermal_initial_power_refused();
  test_thermal_is_feasible_fix_to_max();
  test_nuclear_rule_costs_unordered();
  test_nuclear_rule_costs_negative();
  test_nuclear_deep_landing_box();
  test_nuclear_stability_back_and_before();
  test_nuclear_signed_rule_costs();
  test_nuclear_refused_fixings();
  test_nuclear_min_up_down_rules();
  test_reactive_injection_bounds_on();
  test_ac_no_angle_bounds();
  test_ac_angle_bounds_matpower();
  test_ac_angle_bounds_unbounded();
  test_ac_flow_check_no_names();
  test_ac_socp_and_strengthened();
  test_thermal_T_ramp_bound_rows();
  test_thermal_shut_down_limit_at_t0();
  test_thermal_psi_initial_run();
  test_thermal_SUSD_ramp_rows();
  test_thermal_psi_first_last();
  test_thermal_psi_propagation();
  test_thermal_infeasible_arcs();

  test_hydro_set_inflow_subset();
  test_hydro_initial_flow_absent();
  test_hydro_cost_without_datum();
  test_hydro_one_variable();
  test_hydro_volume_bound_alone();
  test_single_value_costs();
  test_battery_design_ub();
  test_battery_design_zero_max();
  test_battery_kappa_infinite_storage();
  test_battery_kappa_noise_duals();
  test_injection_bounds_infinite_store();
  test_infinite_bounds_elsewhere();
  test_design_infinite_refused();

  test_nuclear_forms_DP();
  test_nuclear_startup_stability_rows();
  test_nuclear_forms_LP_chain();
  test_nuclear_forms_local_hull();
  test_nuclear_band_persp();
  test_nuclear_case_persp();
  test_nuclear_forms_setters();
  test_nuclear_DP_throw_releases_lock();
  test_DP_throw_releases_mod_lock();
  test_nuclear_tail_change_channel();
  test_nuclear_DP_initial_power_reload();
  test_nuclear_no_start_up_modulation();
  test_nuclear_is_feasible_tolerance();
  test_is_feasible_box_only();
  test_nuclear_rule_cost_through_objective();
  test_DP_unpriced_variables();
  test_objective_refusal_first();
  test_nuclear_DP_sliver_states();
  test_nuclear_DP_bounding();
  test_nuclear_DP_dom_eps();
  test_nuclear_base_DP();

  test_conversion_reduction_thermal();
  test_conversion_hull();
  test_conversion_multi_energy();
  test_conversion_meshed_heat();
  test_conversion_no_lines();
  test_conversion_setters();
  test_conversion_edge_cases();
  test_conversion_round_trip();
  test_conversion_varying_matrix();
  test_conversion_delays();
  test_conversion_modules();
  test_conversion_design();
  test_power_range_changes();
  test_conversion_design_ext();
  test_has_design();
  }
 catch( std::exception & e ) {
  std::cout << "uncaught exception: " << e.what() << std::endl;
  ++failures;
  }

 if( NCID >= 0 )
  nc_close( NCID );

 if( failures ) {
  std::cout << failures << " check(s) FAILED" << std::endl;
  ret = 1;
  }
 else
  std::cout << "All tests passed!!" << std::endl;

 return( ret );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File test.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
