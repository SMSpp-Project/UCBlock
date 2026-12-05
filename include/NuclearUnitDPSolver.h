/*--------------------------------------------------------------------------*/
/*----------------------- File NuclearUnitDPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the NuclearUnitDPSolver class, a Solver of the single-unit
 * commitment problem of a NuclearUnitBlock by the dynamic program over the
 * on- and off-intervals of
 *
 *   A. Frangioni and C. Gentile, "Solving Nonlinear Single-Unit Commitment
 *   Problems with Ramping Constraints", Operations Research 54(4), 767-775,
 *   2006,
 *
 * i.e., that of ThermalUnitDPSolver, whose nodes and arc costs carry the
 * labels of the operating rules of NuclearUnitExtDPSolver.
 *
 * <b>The graph.</b> The model, the labels, their moves and their domination
 * are those of NuclearUnitExtDPSolver, and the transitions, the reserves
 * and the shut-down cap those of ThermalUnitExtDPSolver, whose notation we
 * use. The unit is off at the nodes \f$ ( t , o ) \f$, \f$ t \f$ being the
 * last instant of an off-interval and \f$ o \f$ the off-label entering
 * \f$ t + 1 \f$, and the length of the shortest path to \f$ ( t , o ) \f$
 * is \f$ c^{rdy}_t( o ) \f$ of (4) of ThermalUnitExtDPSolver. An
 * on-interval \f$ [ h , k ] \f$ entered with the off-label \f$ o \f$ and
 * left with the off-label \f$ o' \f$ is an arc from \f$ ( h - 1 , o ) \f$
 * that costs
 * \f[
 *   \mathrm{ED}_o( h , k , o' ) = c^{sd}_{k+1} + \min \{ \, \widetilde
 *     F^{h,\ell}_k( p ) \, : \, \varsigma_k( \ell ) = o' \, , \;
 *     P^{mn}_k \leq p \leq P^{sd}_{k+1} \, \} \, ,
 * \f]
 * where \f$ F^{h,\ell}_k \f$ ranges over the on-states at \f$ k \f$ of the
 * sweep from \f$ ( h , o ) \f$, i.e., of (1) of ThermalUnitExtDPSolver
 * applied from \f$ h \f$ to \f$ k \f$ to the restarts (2) at \f$ h \f$ out
 * of \f$ o \f$, with \f$ c^{rdy}_{h-1}( o ) \f$ replaced by 0, and it
 * exists for \f$ k - h + 1 \geq \tau^+ \f$. It leads to the shut-down value
 * \f$ \phi^{sd}_k( o' ) \f$, which is the least \f$ c^{rdy}_{h-1}( o ) +
 * \mathrm{ED}_o( h , k , o' ) \f$ over the arcs into it, and from there to
 * the off nodes by the idle instants of (4). The run that lasts to the end
 * of the horizon costs the least \f$ F^{h,\ell}_{T-1} \f$ with no shut-down
 * cap, and the run of the unit on before the horizon is the sweep from
 * \f$ 0 \f$ that starts from the initial state of ThermalUnitExtDPSolver,
 * the initial conditions being those of ThermalUnitExtDPSolver. The optimal
 * value is the shortest path to the end, (6) of ThermalUnitExtDPSolver.
 *
 * <b>Exactness.</b> A path is a sequence of on- and off-intervals, and each
 * on-interval entered with \f$ o \f$ and left with \f$ o' \f$ costs the
 * least cost of a schedule of \f$ h , \ldots , k \f$ that restarts at
 * \f$ h \f$ from \f$ o \f$, satisfies the rules and shuts down after
 * \f$ k \f$ with \f$ o' \f$, since a sweep is (1)-(2) of
 * ThermalUnitExtDPSolver with a single restart. Within a sweep all the
 * states have the same run-length, and the domination of
 * NuclearUnitExtDPSolver, the trimming included, applies to them: it may
 * remove the state through which the least cost to \f$ o' \f$ is reached,
 * but only in favour of one that reaches an off-label that dominates
 * \f$ o' \f$, so that the arcs change and the value of the shortest path
 * does not. The values of different sweeps, instead, do not contain the
 * cost of the schedule before \f$ h \f$, and they are not compared. Hence
 * the value is that of NuclearUnitExtDPSolver, with the same exceptions,
 * and the bounding of ThermalUnitExtDPSolver is not done. The schedule is
 * recovered by running again the sweeps of the arcs of the shortest path,
 * keeping their states, and walking them backwards as
 * ThermalUnitExtDPSolver does.
 *
 * <b>Parallelism.</b> The sweeps are independent of each other. With
 * intMaxThread different from 1 and a horizon of at least intParMinN
 * instants (the parameters of ThermalUnitDPSolver, with the same meaning),
 * the sweeps out of the off nodes that the labels can reach, the outputs and
 * the costs left out, are run first over the FastFlow workers, and the
 * shortest path then reads their values; otherwise each sweep is run when
 * the shortest path reaches its off node with a finite length. The value
 * and the schedule are the same in both cases.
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
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __NuclearUnitDPSolver
 #define __NuclearUnitDPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "NuclearUnitExtDPSolver.h"

// TUDPS_PARALLEL, TUDPS_PAR_MIN_N and the declaration of ff::ParallelFor
#include "ThermalUnitDPSolver.h"

#include <memory>
#include <tuple>

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS NuclearUnitDPSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/// dynamic programming Solver of a NuclearUnitBlock over its on-intervals
/** The NuclearUnitDPSolver is the NuclearUnitExtDPSolver whose recursion is
 * organized as the shortest path over the on- and off-intervals of
 * ThermalUnitDPSolver (cf. the file comment). */

class NuclearUnitDPSolver : public NuclearUnitExtDPSolver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 NuclearUnitDPSolver( void );  // defined in the .cpp (pimpl'd FastFlow)

 ~NuclearUnitDPSolver() override;  // defined in the .cpp (pimpl'd FastFlow)

/*--------------------------------------------------------------------------*/
/*---------------------------- PARAMETERS ----------------------------------*/
/*--------------------------------------------------------------------------*/

 /// extends Solver::int_par_type_S with the NuclearUnitDPSolver parameters
 enum int_par_type_NUDPS {
  intParMinN = intLastAlgPar , ///< min time horizon for the parallel sweeps
  /**< The sweeps are run in parallel (over the FastFlow workers set by
   * intMaxThread: 0 all the cores, 1 serial, k > 1 k workers) only when the
   * time horizon is at least intParMinN, as in ThermalUnitDPSolver; the
   * default is TUDPS_PAR_MIN_N, and 0 forces the parallel path on every
   * horizon. */
  intLastAlgParNUDPS ///< 1st allowed new int parameter for derived classes
  };

 using Solver::set_par;  // keep the other set_par() overloads visible

 /// honored parameters: intMaxThread (workers) and intParMinN (threshold)
 void set_par( idx_type par , int value ) override {
  if( par == intMaxThread ) {
   f_max_thread = value;
   return;
   }
  if( par == intParMinN ) {
   f_par_min_n = value;
   return;
   }
  NuclearUnitExtDPSolver::set_par( par , value );
  }

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  if( par == intMaxThread )
   return( f_max_thread );
  if( par == intParMinN )
   return( f_par_min_n );
  return( NuclearUnitExtDPSolver::get_int_par( par ) );
  }

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( NuclearUnitExtDPSolver::get_num_int_par() + intLastAlgParNUDPS -
          intLastAlgPar );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  if( par == intParMinN )
   return( TUDPS_PAR_MIN_N );
  return( NuclearUnitExtDPSolver::get_dflt_int_par( par ) );
  }

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  return( name == "intParMinN" ? intParMinN
                    : NuclearUnitExtDPSolver::int_par_str2idx( name ) );
  }

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string name = "intParMinN";
  return( idx == intParMinN ? name
                            : NuclearUnitExtDPSolver::int_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 /// the sweeps and the shortest path of the file comment
 void run_DP( void ) override;

 /// the schedule, out of the sweeps of the arcs of the shortest path
 void build_solution( void ) override;

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /// a sweep: the restart at h out of the off-label e, or the on-run of the
 /// unit on before the horizon if e is NO_LABEL (and h is 0)
 struct Sweep {
  Index h;
  Index e;
  };

 /// the values of a sweep: ( k , o' , ED ) for each shut-down after k
 /// with off-label o' (possibly more than one each), and the least value
 /// at T - 1; done is true once the sweep has been run
 struct SweepOut {
  std::vector< std::tuple< Index , Index , double > > sd;
  double end{ TUEDPINF };
  bool done{ false };
  };

 /// what run_sweep() reports for each state that may close at t: t, the
 /// off-label, the value with the shut-down cost, the run-length, the
 /// output and the link of the closing state
 using SweepFn = std::function< void( Index , Index , double , Index ,
                                      double , const OnLink & ) >;

 /// runs the sweep \p sw up to \p kend, reports to \p f the states that
 /// may close and returns the least value at T - 1 (+INF if \p kend is
 /// before it); if \p store its lists go in f_F[ t ], f_tau[ t ], f_on[ t ]
 /// and f_link[ t ]
 double run_sweep( const Sweep & sw , DPScratch & s , Index kend ,
                   bool store , const SweepFn & f );

 /// runs the sweep of index \p i into f_out[ i ]
 void solve_sweep( std::size_t i , DPScratch & s );

 /// the index of the sweep ( \p h , \p e ), added if it is not there
 std::size_t sweep_index( Index h , Index e );

 /// adds the sweeps that the labels can reach [see the file comment]
 void reachable_sweeps( Index e0 );

/*--------------------------------------------------------------------------*/

 std::vector< Sweep > f_sweeps;     ///< the sweeps of the last run
 std::vector< SweepOut > f_out;     ///< their values
 std::vector< int > f_sweep_id;     ///< the index of ( h , e ) in f_sweeps
 int f_init_id{ -1 };               ///< that of the on-run before 0

 /// the index of the sweep that gives v_shutdown[ k * E + e ], -1 if none
 std::vector< int > f_sd_src;

 double f_end_val{ TUEDPINF };      ///< the best run that ends on at T - 1
 int f_end_src{ -1 };               ///< its sweep

 int f_max_thread{ 0 };  ///< intMaxThread: 0 = all cores, 1 = serial
 int f_par_min_n{ TUDPS_PAR_MIN_N };  ///< intParMinN: min horizon for parallel

#if TUDPS_PARALLEL
 /// FastFlow parallel-for engine of the sweeps, created on first parallel
 /// use and reused, and the scratch of each worker
 std::unique_ptr< ff::ParallelFor > f_pf;
 std::vector< DPScratch > f_tscr;
#endif

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( NuclearUnitDPSolver ) )

/*--------------------------------------------------------------------------*/

};  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* NuclearUnitDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File NuclearUnitDPSolver.h ----------------------*/
/*--------------------------------------------------------------------------*/
