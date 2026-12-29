/*--------------------------------------------------------------------------*/
/*--------------------- File ThermalUnitDPSolverBase.h ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the ThermalUnitDPSolverBase class, the common base of the
 * two dynamic programming Solvers of the single-unit commitment problem of a
 * ThermalUnitBlock. These are ThermalUnitDPSolver, which enumerates the
 * on-intervals of the unit on an acyclic graph and prices each of them by an
 * economic dispatch, and ThermalUnitExtDPSolver, which carries one value
 * function per length of the current on-run (and per label, for a derived
 * unit).
 *
 * Both solve the problem given by the rows of ThermalUnitBlock [see
 * ThermalUnitBlock::generate_abstract_constraints()], which we recall in the
 * notation of that class. Over the instants \f$ t \in \mathcal{T} = \{ 0 ,
 * \ldots , T - 1 \} \f$, the commitment \f$ u_t \f$ obeys the minimum up and
 * down times \f$ \tau^+ \f$ and \f$ \tau^- \f$ from the initial state
 * (\f$ \tau_0 \f$, \f$ t_0 \f$, \f$ p_{-1} \f$). Also, the active power
 * \f$ p^{ac}_t \f$ of an on instant lies in \f$ [ P^{mn}_t , P^{mx}_t ] \f$,
 * it is at most \f$ P^{su}_t \f$ at a start-up at \f$ t \f$ and at most
 * \f$ P^{sd}_{t+1} \f$ when the unit is off at \f$ t + 1 \f$, and it moves
 * from \f$ t - 1 \f$ to \f$ t \f$ by at most \f$ \Delta^+_t \f$ upwards and
 * \f$ \Delta^-_t \f$ downwards while the unit stays on (the step from the
 * initial state into \f$ t = 0 \f$ is indexed by 0). The cost of an on
 * instant is
 * \f[
 *   f_t( p ) = a_t p^2 + b_t p + c_t \tag{1}
 * \f]
 * (QuadTerm, LinearTerm and ConstTerm, \f$ a_t \geq 0 \f$, while \f$ b_t \f$
 * may carry a Lagrangian price of any sign), a start-up at \f$ t \f$ costs
 * \f$ c^{su}_t \f$ and a shut-down at \f$ t \f$, i.e., the unit on at
 * \f$ t - 1 \f$ and off at \f$ t \f$, costs \f$ c^{sd}_t \f$. We use the
 * operational bounds of the rows of ThermalUnitBlock,
 * \f$ P^{mx}_t = \chi_t \hat P^{mx}_t \f$ and
 * \f$ P^{mn}_t = \hat P^{mn}_t \f$ (0 if \f$ \chi_t = 0 \f$), with the
 * availability \f$ \chi_t \f$ and the nominal MaxPower \f$ \hat P^{mx}_t \f$
 * and MinPower \f$ \hat P^{mn}_t \f$. When DeltaRampUp (DeltaRampDown) is not
 * given, ThermalUnitBlock has no ramp row of that kind, and
 * \f$ \Delta^+_t \f$ (\f$ \Delta^-_t \f$) is taken to be the largest of
 * InitialPower \f$ p_{-1} \f$ and of the \f$ \hat P^{mx}_t \f$ over the
 * horizon, which no move exceeds, also the one from \f$ p_{-1} \f$ to the
 * power at 0; hence, the moves and the reserves are free, as in the rows,
 * and a change of InitialPower makes the solvers compute it again. If
 * "FixToMaximum" is positive, the rows
 * \f$ p^{ac}_t \geq P^{mx}_t \f$ make the output of an on instant
 * \f$ P^{mx}_t \f$ and the unit on wherever \f$ P^{mx}_t > 0 \f$. In this
 * case the solvers take \f$ P^{mn}_t = P^{mx}_t \f$ and fix the unit on at
 * those instants [see force_on_fixed_to_maximum()]; this leaves the reserves
 * unchanged, since their room above the output is 0 in both cases.
 *
 * This class holds what the two solvers share, i.e., the data loaded from the
 * ThermalUnitBlock [see load_common_parameters()], the convex piecewise
 * quadratic functions of one variable in which the value functions are stored
 * (PieceQuad, PQFun) with the operations on them, and the model of the
 * spinning reserves. We now describe the latter. At an on instant \f$ t \f$
 * with active power \f$ p \f$ the primary and secondary reserves
 * \f$ p^{pr}_t \f$ and \f$ p^{sc}_t \f$ enter only the objective of the unit,
 * with the costs \f$ c^{pr}_t \f$ and \f$ c^{sc}_t \f$. A reserve exists only
 * if the unit has its Variable, i.e., if the enclosing UCBlock requires it
 * and the unit has the fraction [see
 * ThermalUnitBlock::has_primary_reserve()]; otherwise, its fraction and cost
 * are ignored, as the rows of ThermalUnitBlock have neither. Both reserves
 * are bounded by the fractions \f$ \rho^{pr}_t \f$ and \f$ \rho^{sc}_t \f$ of
 * \f$ p \f$ and, together, by a band \f$ H \f$; hence, their contribution to
 * the cost of the instant is the value of the linear program
 * \f[
 *   g_t( p , H ) = \min \{ \, c^{pr}_t r^{pr} + c^{sc}_t r^{sc} \, : \,
 *     0 \leq r^{pr} \leq \rho^{pr}_t p \, , \;
 *     0 \leq r^{sc} \leq \rho^{sc}_t p \, , \;
 *     r^{pr} + r^{sc} \leq H \, \} \tag{2}
 * \f]
 * (0 if \f$ H \leq 0 \f$, a value that the solvers never use; cf. (4) below).
 * This linear program is solved by filling the band with the reserve of the
 * most negative cost first, and then with the other one if its cost is
 * negative too. In particular, \f$ g_t \equiv 0 \f$ (and the reserves are 0)
 * when neither cost is negative, as it happens when the unit is solved alone
 * with nonnegative reserve costs. The band, in turn, is
 * \f[
 *   \mathcal{H}_t( p , q ) = \min \{ \, p - P^{mn}_t \, , \; K_t - p \, , \;
 *     \Delta^+_t - ( p - q ) \, , \; \Delta^-_t + ( p - q ) \, \}
 *   \tag{3}
 * \f]
 * where \f$ q \f$ is the active power at \f$ t - 1 \f$, and the last two
 * terms are present only if the unit is on at \f$ t - 1 \f$ and
 * \f$ t \geq 1 \f$. The cap \f$ K_t \f$ is \f$ P^{mx}_t \f$ at an instant
 * inside an on-run, \f$ P^{su}_t \f$ at the first instant of an on-run
 * started at \f$ t \f$, and the smaller of that value and
 * \f$ P^{sd}_{t+1} \f$ when the unit is off at \f$ t + 1 \f$. These are
 * exactly the rows of the reserves of ThermalUnitBlock (the room below the
 * output, the room above it with the start-up and shut-down limits, the
 * deliverability within the ramp left by the scheduled move, and the
 * fractions), solved for the reserves at a fixed schedule. At \f$ t = 0 \f$
 * with the unit on before the horizon, \f$ q \f$ is InitialPower
 * \f$ p_{-1} \f$, as in the deliverability rows of ThermalUnitBlock at 0;
 * hence, the two ramp terms of (3) are a floor and a cap of the power, and
 * the band is \f$ \min\{ p - \max\{ P^{mn}_0 , p_{-1} - \Delta^-_0 \} ,
 * \min\{ K_0 , p_{-1} + \Delta^+_0 \} - p \} \f$ [see
 * initial_reserve_discount()]. Finally, the costs \f$ c^{pr}_t \f$ and
 * \f$ c^{sc}_t \f$ are PrimarySpinningReserveCost and
 * SecondarySpinningReserveCost (0 when a vector is not given), as in
 * ThermalUnitBlock::generate_objective(). Its Configuration only determines
 * whether a reserve with cost 0 has a term in the Objective, which makes no
 * difference for the solvers.
 *
 * The transition of an on-run from \f$ t - 1 \f$ to \f$ t \f$ is
 * \f[
 *   G( p ) = \min \{ \, F( q ) + g_t( p , \mathcal{H}_t( p , q ) ) \, : \,
 *     p - \omega^+ \leq q \leq p + \omega^- \, \} \tag{4}
 * \f]
 * for a convex value function \f$ F \f$ of the power at \f$ t - 1 \f$ and a
 * window \f$ [ -\omega^- , \omega^+ ] \f$ of the move \f$ p - q \f$, with
 * \f$ \omega^\pm \leq \Delta^\pm_t \f$ and \f$ p \in [ P^{mn}_t , K_t ] \f$.
 * On this domain every term of (3) is nonnegative, and therefore
 * \f$ \mathcal{H}_t \geq 0 \f$ and the convention for \f$ H \leq 0 \f$ in (2)
 * never acts. Thus, \f$ ( q , p ) \mapsto g_t( p , \mathcal{H}_t( p , q )
 * ) \f$ is jointly convex there, since it is the value of the linear program
 * (2) whose right-hand side is affine in \f$ ( p , q ) \f$ (which the
 * convention would break across \f$ H = 0 \f$ when a cost is negative);
 * \f$ G \f$ is then convex and piecewise quadratic. This function is computed
 * exactly, piece by piece, by sliding_min() when no reserve cost is negative,
 * and otherwise by sliding_min_corr(), which gives the minimiser of (4) in
 * closed form. For a
 * thermal unit the window is the ramp \f$ [ -\Delta^-_t , \Delta^+_t ] \f$ of
 * the step, while for a derived unit it may be a narrower one (a
 * NuclearUnitBlock that does not modulate). However, the last two terms of
 * (3) keep the ramp of the step: a change of the output due to the reserve is
 * not a modulation.
 *
 * The values reported by the solvers are those of one copy of the unit,
 * whose number of copies is the weight that a Solver of a Block containing
 * it applies [see UnitBlock::replicate()]. The solvers find
 * the optimum of the model above, i.e., of the rows of ThermalUnitBlock, with
 * the following exceptions:
 *
 * - a unit with a ReferenceSchedule, whose Objective has a term these
 *   solvers do not represent, is refused by load_common_parameters();
 *
 * - a fixed Variable other than the commitment and the design (and those
 *   that ThermalUnitBlock fixes for the initial state) is refused by the
 *   load_fixings() of each solver.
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

#ifndef __ThermalUnitDPSolverBase
 #define __ThermalUnitDPSolverBase
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "Solver.h"

#include "ThermalUnitBlock.h"

#include <algorithm>

#include <typeinfo>

#include <cmath>
#include <functional>
#include <utility>
#include <vector>

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS ThermalUnitDPSolverBase -----------------------*/
/*--------------------------------------------------------------------------*/
/// common base of the two dynamic programming Solvers of a ThermalUnitBlock
/** Holds the data loaded from the ThermalUnitBlock, the convex piecewise
 * quadratic value functions with their operations and the model of the
 * spinning reserves, i.e., (2)-(4) of the file comment. Although it derives
 * from Solver, it is not a complete Solver: the structure of the dynamic
 * program and the interface of the Solver (compute(), get_var_solution(), and
 * so on) are those of ThermalUnitDPSolver and ThermalUnitExtDPSolver. */

class ThermalUnitDPSolverBase : public Solver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

 static constexpr auto TUEDPINF = Inf< double >();  ///< the INF value

 using Index = Block::Index;

 ThermalUnitDPSolverBase( void ) {}

 ~ThermalUnitDPSolverBase() override = default;

/*--------------------------------------------------------------------------*/
 /// sets the Block that the Solver has to solve
 /** The Block must be of the class block_class(), exactly, and the data are
  * loaded at once [see load_parameters()]. */
 void set_Block( Block * block ) override;

 /// writes the current solution in the Block
 /** Writes the schedule in the Variable of the ThermalUnitBlock, and 0 as
  * the reduced cost of each commitment \f$ u_t \f$ that has a place for
  * it [see write_reduced_cost()]; ThermalUnitDPSolver then writes there
  * the reduced costs of the free \f$ u_t \f$ that it knows [see
  * ThermalUnitDPSolver::get_var_solution()]. */
 void get_var_solution( Configuration * solc ) override;

/*--------------------------------------------------------------------------*/
 /// writes \p rc as the reduced cost of the binary ColVariable \p x
 /** The one place where the dynamic programs of the module store the
  * reduced cost of a binary ColVariable: the dual of the first
  * OneVarConstraint active on \p x whose interval contains \f$ [ 0 , 1 ]
  * \f$ (the ZOConstraint "Commitment_bound_Thermal" of a ThermalUnitBlock
  * whose BlockConfig asks for them, the BoxConstraint
  * "Commitment_Bound_Conversion" of a ConversionUnitBlock of one module)
  * becomes \f$ -rc \f$, as in the rule of RowConstraint for a
  * minimization, in which the dual of a lower bound that is active is not
  * positive. Returns false, writing nothing, if there is no such
  * OneVarConstraint. The Block must be lock()-ed by the caller. */
 static bool write_reduced_cost( ColVariable & x , double rc );

/*--------------------------------------------------------------------------*/
 /// returns the schedule the DP has found as a ThermalUnitBlockSolution
 /** Returns the schedule the dynamic programming has found as a
  * ThermalUnitBlockSolution [see ThermalUnitBlock.h], filled straight out of
  * the data structures of the Solver rather than by writing it in the
  * Variable of the ThermalUnitBlock and having it read back from there: no
  * abstract representation is therefore required to exist, and the
  * ThermalUnitBlock is not written into at all, hence it is not lock()-ed
  * and any number of Solver attached to it can produce their own Solution at
  * the same time.
  *
  * The active power, the commitment and the dimensioning variable are always
  * saved; the spinning reserves and the reactive power only if the unit has
  * them, which is the same rule get_var_solution() follows by only writing
  * the Variable that exist. */

 [[nodiscard]] Solution * get_Solution( Configuration * solc = nullptr )
  override;

/*--------------------------------------------------------------------------*/
 /// the Solution is filled from the data of the DP, not from the Variable

 [[nodiscard]] bool is_get_Solution_physical( void ) const override {
  return( true );
  }

/*--------------------------------------------------------------------------*/
 /// keeps the upper end of the estimate of the optimal value
 /** Keeps, of the estimate [ \p lo , \p up ] of the optimal value for the
  * next compute() [see ThinComputeInterface::set_value_estimate()], only
  * \p up, which replaces the one given before, if any, the problem being a
  * minimization; \p lo is neither read nor kept. The next compute() uses
  * it, if the derived Solver is asked to (intUseEstimate of
  * ThermalUnitDPSolver and of ThermalUnitExtDPSolver), and forgets it in
  * any case, as it does when a unit with a design variable ignores it. As
  * set_par(), it is not to be called while a compute() of the same Solver
  * is running. */

 void set_value_estimate( double lo = - Inf< double >() ,
                          double up = Inf< double >() ) override {
  f_est_up = up;
  }

/*--------------------------------------------------------------------------*/
 /// the compute() whose run the estimate has bounded [see
 /// set_value_estimate() and estimate_level()]

 [[nodiscard]] long get_num_estimate_limits( void ) const {
  return( f_num_est_limits );
  }

/*--------------------------------------------------------------------------*/
 /// the compute() that have run again without the estimate, which has left
 /// no schedule within it

 [[nodiscard]] long get_num_estimate_retries( void ) const {
  return( f_num_est_retries );
  }

/*--------------------------------------------------------------------------*/
 /// extends Solver::dbl_par_type_S with the parameter of the domination
 enum dbl_par_type_TUDPSB {
  dblDomEps = dblLastAlgPar ,  ///< the error the domination may make
  /**< 0 (default): the domination of the on-states with labels removes a
   * state only where another one is not larger, and the dynamic program is
   * exact. \f$ \varepsilon > 0 \f$: at each instant of the
   * \f$ T \f$ ones a state is also removed when another one is not larger
   * than it plus \f$ \varepsilon / T \f$ [see prune_states()], and the
   * value \f$ v \f$ of the schedule returned, which get_ub() gives, is at
   * most \f$ z^* + \varepsilon \f$, with \f$ z^* \f$ the optimum:
   * get_lb() gives \f$ v \f$ less, at each of the \f$ m \f$ instants at
   * which a state has been so removed (in ThermalUnitDPSolver by any of
   * its economic dispatches), the largest excess over it of a state that
   * removed one there, at least \f$ v - \varepsilon m / T \f$. compute()
   * still returns kOK, the error showing in get_ub() - get_lb() only,
   * which a LagBFunction takes as an inexact value [see
   * LagBFunction::get_lower_estimate()]. A negative value is 0, and a
   * change of the value asks for the run again. In ThermalUnitDPSolver it
   * acts on the states that carry labels, i.e., in its economic dispatches
   * with labels, and on the domination of the sweeps of different on nodes
   * [see ThermalUnitDPSolver::intSweepDom]. */
  dblDomAcc ,  ///< the share of the accuracy asked that the domination uses
  /**< 0 (default): the error of the domination is dblDomEps. \f$ \theta
   * > 0 \f$: it is the larger of dblDomEps and \f$ \theta \f$ times the
   * accuracy asked to the Solver, i.e., the larger of dblAbsAcc (if finite)
   * and of dblRelAcc times \f$ \max\{ | v | , 1 \} \f$, \f$ v \f$ being
   * the value of the last schedule (0 before the first one), as a
   * LagBFunction passes them on from the Solver of its dual [see
   * LagBFunction::set_par() and compute()]. Either accuracy is enough,
   * as in the :MILPSolver and in BranchAndXSolver, hence the larger of the
   * two; since the relative one is taken on the value of the last run and
   * not on get_lb() of this one, with \f$ \theta \leq 1 \f$ the gap
   * between get_ub() and get_lb() is the one asked only up to the change of
   * the value between the two runs. A negative value is 0, and a change of
   * the value, or of the accuracy when it is positive, asks for the run
   * again. */
  dblLastAlgParTUDPSB  ///< 1st allowed new double parameter for derived
                       ///< classes
  };

 using Solver::set_par;  // keep the others visible

 /// intLogVerb: 0 (default) writes nothing in the log, >= 1 the counters
 /// of each run of the dynamic program [see set_log()]
 void set_par( idx_type par , int value ) override {
  if( par == intLogVerb )
   f_log_verb = value;
  else
   Solver::set_par( par , value );
  }

 void set_par( idx_type par , double value ) override {
  // another error asks for the run again, the schedule found staying
  // feasible [see invalidate()]
  const double eps = dom_eps();
  switch( par ) {
   case( dblDomEps ): f_dom_eps = std::max( value , 0.0 ); break;
   case( dblDomAcc ): f_dom_acc = std::max( value , 0.0 ); break;
   case( dblRelAcc ): f_rel_acc = value; break;
   case( dblAbsAcc ): f_abs_acc = value; break;
   case( dblUpCutOff ): f_up_cut = value; return;
   default: Solver::set_par( par , value ); return;
   }
  if( f_Block && ( dom_eps() != eps ) )
   invalidate( eCosts );
  }

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  return( par == intLogVerb ? f_log_verb : Solver::get_int_par( par ) );
  }

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  switch( par ) {
   case( dblDomEps ): return( f_dom_eps );
   case( dblDomAcc ): return( f_dom_acc );
   case( dblRelAcc ): return( f_rel_acc );
   case( dblAbsAcc ): return( f_abs_acc );
   case( dblUpCutOff ): return( f_up_cut );
   }
  return( Solver::get_dbl_par( par ) );
  }

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( Solver::get_num_dbl_par() + dblLastAlgParTUDPSB - dblLastAlgPar );
  }

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  return( ( par == dblDomEps ) || ( par == dblDomAcc ) ? 0.0
          : Solver::get_dflt_dbl_par( par ) );
  }

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblDomEps" )
   return( dblDomEps );
  if( name == "dblDomAcc" )
   return( dblDomAcc );
  return( Solver::dbl_par_str2idx( name ) );
  }

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string names[] = { "dblDomEps" , "dblDomAcc" };
  if( ( idx >= dblDomEps ) && ( idx < dblLastAlgParTUDPSB ) )
   return( names[ idx - dblDomEps ] );
  return( Solver::dbl_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*------------------------- PROTECTED TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// one quadratic piece \f$ \alpha p^2 + \beta p + \gamma \f$ on an
 /// interval of the power \f$ p \f$
 /** The piece of a piecewise quadratic value function: the quadratic
  * \f$ \alpha p^2 + \beta p + \gamma \f$ on the interval
  * \f$ [ \mbox{left} , \mbox{right} ] \f$ of the power. Two consecutive
  * pieces of a PQFun share their common endpoint. */

 struct PieceQuad {
  double alfa;   ///< coefficient of \f$ p^2 \f$ (>= 0 for a convex piece)
  double beta;   ///< coefficient of \f$ p \f$
  double gamma;  ///< additive constant (absorbs accumulated path cost)
  double left;   ///< left endpoint of the piece (inclusive)
  double right;  ///< right endpoint of the piece (inclusive)
 };

 /// a convex piecewise quadratic function on the power axis
 /** Stored as a vector of PieceQuad sorted by their left endpoint, which
  * cover an interval of the power with no gap and no overlap but at the
  * shared endpoints; on it the function is
  *
  * - defined piece by piece, the right endpoint of each piece being the left
  *   endpoint of the next one;
  *
  * - continuous, the two pieces that share an endpoint having the same value
  *   there;
  *
  * - convex, each piece having \f$ \alpha \geq 0 \f$, with a derivative
  *   that is nondecreasing across the endpoints.
  *
  * The function is \f$ +\infty \f$ outside that interval, and the empty
  * vector is the function \f$ +\infty \f$ everywhere, i.e., a state of
  * the dynamic program that is infeasible or not reached. All the
  * operations below keep these properties. */

 using PQFun = std::vector< PieceQuad >;

/*--------------------------------------------------------------------------*/
 /// one on->on move out of an on-state, as returned by on_moves()
 /** The step from \f$ t - 1 \f$ to \f$ t \f$ of a unit that stays on:
  *
  * - lab : the label of the on-state the move lands in;
  *
  * - win_up, win_down : the window \f$ \omega^+_j \f$, \f$ \omega^-_j \f$ of
  *   the scheduled move, \f$ -\omega^-_j \leq p^{ac}_t - p^{ac}_{t-1} \leq
  *   \omega^+_j \f$; the ramp terms of the reserve band are always those of
  *   the ramp of the step, so that a window narrower than the ramp limits the
  *   move without limiting the reserve;
  *
  * - cost : a constant cost of the move;
  *
  * - lo, hi : the range \f$ [ p^{lo}_j , p^{hi}_j ] \f$ the power \f$ p^{ac}_t
  *   \f$ is restricted to, on top of \f$ [ P^{mn}_t , P^{mx}_t ] \f$;
  *
  * - tag : an integer that the DP records, for each on instant of the
  *   optimal schedule, as the move taken to reach it [see U_move], and
  *   that a derived solver uses to recover the Variable it has on top of
  *   those of the ThermalUnitBlock.
  *
  * A window may exclude 0 (the move must then go upwards, or downwards),
  * and it may be a single point, \f$ -\omega^-_j = \omega^+_j \f$: the move is
  * then
  * exactly \f$ \omega^+_j \f$, i.e., the value function is translated. */

 struct OnMove {
  Index lab;
  double win_up;
  double win_down;
  double cost;
  double lo;
  double hi;
  int tag;
 };

 /// releases the read lock of the Block b, if not nullptr, however the
 /// scope ends, a throw included
 struct ReadUnlock {
  Block * b;
  ~ReadUnlock() { if( b ) b->read_unlock(); }
 };

 /// releases the lock that the owner \p id holds on the Block \p b, if
 /// \p b is not nullptr, however the scope ends, a throw included
 struct WriteUnlock {
  Block * b;
  void * id;
  ~WriteUnlock() { if( b ) b->unlock( id ); }
 };

 /// the reusable storage of the operations on PQFun of one thread
 /** The Solver keeps one for the work it does itself [see f_scratch], and
  * each economic dispatch solver of ThermalUnitDPSolver one for the worker
  * that runs it; the buffers keep their capacity from one call to the
  * next. */
 struct Scratch {
  std::vector< PQFun > pool;  ///< spare PQFun [see pool_take()]
  PQFun raw;                  ///< of sliding_min()
  PQFun win;                  ///< of move_steps()
  std::vector< double > ms;   ///< the mesh of sliding_min_corr()
  std::vector< double > cut;  ///< the kinks of F in a cell of the mesh
  /// the data of the lines of the mesh that do not depend on F, the lines
  /// (slopes and intercepts) and all their crossings [see
  /// sliding_min_corr()], kept for the next mesh with the same data
  std::vector< double > mkey , mls , mlt , mcross;
 };

/*--------------------------------------------------------------------------*/
/*----------------------- PROTECTED METHODS --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// what a Modification changes [see invalidate()]
 enum change_kind {
  eCosts ,      ///< the costs of the power at each instant
  eFixedCosts , ///< the start-up, shut-down, constant and reactive costs
  eDesign ,     ///< the cost of building the unit [see design_value()]
  eHistory      ///< the last schedule may be infeasible (the initial
                ///< state, the fixings, the ramps of the rules)
  };

 /// the class of the Block the Solver is for, exactly [see set_Block()]
 virtual const std::type_info & block_class( void ) const {
  return( typeid( ThermalUnitBlock ) );
  }

 /// read all the parameters from the Block
 /** Loads the shared data via load_common_parameters() and then resets the
  * state of the DP; a derived solver loads its own data on top. */
 virtual void load_parameters( void ) = 0;

 /// what the DP has computed is invalid after a change of the kind \p what
 /** Called by guts_of_process_modifications() after it has read the new
  * data: each DP drops the stages that depend on them. With eDesign the
  * schedule found stays optimal, and only its value changes, which is
  * design_value() of f_raw_value. */
 virtual void invalidate( change_kind what ) = 0;

 /// process the queue of Modifications
 void process_modifications( void );

 /// process one Modification; returns true if a full reload is required
 /** Reads the data that the Modification changes and tells the DP [see
  * invalidate()]; virtual, so that a derived solver can intercept its own
  * Modifications. Variable added to or removed from the Objective of the
  * unit by others (e.g., by a LagBFunction) change no data, but the DP
  * having none to price them, process_modifications() throws
  * std::logic_error as long as the Objective has Variable other than
  * those of the unit [see ThermalUnitBlock::objective_size()], whenever
  * they were added. If they are Variable of the unit, such as its
  * reserves, the Configuration of its Objective puts them there with
  * coefficient 0 [see ThermalUnitBlock::generate_objective()], and the DP
  * prices them. */
 virtual bool guts_of_process_modifications( const p_Mod mod );

 /// read the fixed status of the Variable of the ThermalUnitBlock
 /** Reads which commitment (and design) Variable are fixed, translating the
  * commitment fixings into the nxt_off / nxt_on tables that the DP uses to
  * prune the incompatible arcs or states, the instants of forced_on()
  * included; throws std::logic_error if any Variable that the DP cannot
  * honor (active power, reserves, start-up, shut-down, reactive, or a
  * Variable of an extended formulation [see fixed_extended_variable()]) is
  * fixed. virtual, so that a derived solver can read the fixings of its own
  * Variable first. */
 virtual void load_fixings( void );

 /// read the data of a derived unit, at the end of
 /// load_common_parameters() and under its read lock, so that they and
 /// those of the thermal unit are one snapshot of the Block; nothing here
 virtual void load_extra_parameters( void ) {}

 /// read the fixed Variable of a derived unit, at the beginning of
 /// load_fixings() and under its read lock, before the commitment, whose
 /// fixings may need them [see forced_on()]; nothing here
 virtual void load_extra_fixings( void ) {}

 /// the tolerance within which a fixed value is taken as 0 or 1
 static constexpr double FixEps = 1e-9;

 /// throws std::logic_error, with the message beginning with the method
 /// \p who, if one of the \p n Variable from \p v is fixed and
 /// \p structural( t , value ) is false for it, i.e., if it is not one of
 /// the fixings of the initial conditions that the DP enforces anyway;
 /// \p name says what the Variable are
 template< class F >
 void refuse_fixed( const ColVariable * v , Index n , const char * who ,
                    const char * name , F && structural ) const {
  for( Index t = 0 ; v && ( t < n ) ; ++t )
   if( v[ t ].is_fixed() && ( ! structural( t , v[ t ].get_value() ) ) )
    throw( std::logic_error( classname() + "::" + who + ": fixed " + name +
                             " Variable not supported (yet)" ) );
  }

 /// true if the rules of a derived unit need it on at \p t
 /** E.g., because a Variable that implies the commitment is fixed to 1 at
  * \p t; load_fixings() then takes the commitment as fixed ON there. The
  * default false is that of a thermal unit. */
 virtual bool forced_on( Index t ) const { return( false ); }

 /// recovers the schedule the DP has found
 /** Writes the active power \p p, the commitment \p u, the reserves \p pr
  * and \p sr at the recovered schedule, the reactive power \p q, and
  * whether the unit is \p built, out of P and U and of the design. */
 void recover_schedule( std::vector< double > & p ,
                        std::vector< double > & u ,
                        std::vector< double > & pr ,
                        std::vector< double > & sr ,
                        std::vector< double > & q ,
                        bool & built ) const;

 /// load the data shared by both solvers from the ThermalUnitBlock
 /** Reads (under a read-lock) the scalar parameters, the power/ramp/cost
  * bounds, the reactive box, the spinning-reserve participation factors and
  * prices and the design cost into the protected fields below, and then
  * the data of a derived unit [see load_extra_parameters()]. Each
  * subclass' load_parameters() calls this and then initialises its own
  * DP-specific state. Requires f_Block to be a ThermalUnitBlock (checked in
  * set_Block). */
 void load_common_parameters( void );

 /// the value of the unit given the value \p v of its best schedule
 /** The best schedule of the active power and of the reserves has the
  * value \p v (TUEDPINF if there is none), found as if the unit existed.
  * The reactive power, if priced, is separable from it: \f$ q_t \f$ is the
  * end of its box \f$ [ Q^{mn}_t , Q^{mx}_t ] \f$ that minimises \f$ c_t
  * q_t \f$, and the sum \f$ Q^* \f$ of these minima is part of the cost
  * of the unit being there. Without the design variable the value is
  * \f$ v + Q^* \f$. With it, building costs design_cost on top, and the
  * unit is built (design_on true) iff \f$ v + Q^* + \f$ design_cost
  * \f$ \leq 0 \f$, or a fixing requires it (f_must_build), unless the
  * design variable is fixed to 0 (f_no_build) or \p v is TUEDPINF; a
  * unit not built has the value 0, or TUEDPINF if a fixing requires it
  * built. A unit with an investment cost is always off before the
  * horizon (ThermalUnitBlock forbids InitUpDownTime >= 0 with it), so that
  * it can always stay off; the same threshold works for an integer design
  * variable, but not for a continuous one. */
 double design_value( double v );

 /// the value \f$ Q^* \f$ of the reactive power [see design_value()]
 /** What design_value() adds to the value of the best schedule of a unit
  * built, 0 if the reactive power is not priced. */
 double reactive_value( void ) const;

 /// the penalties of the unit out of those of its schedules
 /** Given the least cost \f$ z^* \f$ of a schedule [see design_value()]
  * and, in \p d0 and \p d1 , the penalties \f$ \delta^s = z^s - z^* \geq
  * 0 \f$ of a fixing of a binary Variable of the schedules to \f$ s \f$,
  * \f$ z^s \f$ being the least cost of a schedule with it, replaces them
  * with those of the value of the unit, i.e., of design_value(). Without a
  * design variable the two are the same, \f$ Q^* \f$ being common to
  * all the schedules. With one, let \f$ W = z^* + Q^* + c^{inv} \f$ (the
  * value of the unit built) and \f$ \phi = \min\{ 0 , W \} \f$ (that of
  * the unit, the unit not built having value 0 and the Variable 0); then,
  * unless a fixing decides the design,
  * \f[
  *   p^1 = \delta^1 + W - \phi \; , \quad
  *   p^0 = \min\{ 0 , \delta^0 + W \} - \phi \; ,
  * \f]
  * as fixing the Variable to 1 forces the unit to be built, while with 0
  * the unit may also not be built. If a fixing forces the unit built
  * (f_must_build) they are the \f$ \delta^s \f$, and if the design
  * variable is fixed to 0 they are 0 and \f$ +\infty \f$. A lower bound
  * on \f$ \delta^s \f$ gives one on \f$ p^s \f$, both being
  * nondecreasing in it. */
 void unit_penalties( double zs , double & d0 , double & d1 ) const;

 /// the estimate of set_value_estimate() for this compute(), which it
 /// forgets: +INF if none
 double take_estimate( void ) {
  return( std::exchange( f_est_up , TUEDPINF ) );
  }

 /// the bound on the cost of the schedules out of the estimate \p v
 /** The upper end \p v of the estimate [see set_value_estimate()] is on
  * the value of the unit, which design_value() makes \f$ Q^* \f$ more
  * than the cost of the best schedule [see reactive_value()]; it is made
  * weaker by the accuracy of the Solver as in MILPSolver, i.e., by the
  * largest of \f$ 10^{-6} \f$ and dblRelAcc, both relative to
  * \f$ \max\{ 1 , | v | \} \f$, and of dblAbsAcc, if finite, the error
  * of the caller (e.g., of the master problem of a bundle) not being
  * known. Returns \f$ v - Q^* \f$ plus that margin, a bound on the cost
  * of an optimal schedule if the estimate is right, or +INF if \p v is
  * not finite or the unit has a design variable, whose value is not that
  * of a schedule [see design_value()]. */
 double estimate_level( double v ) const;

 /// the cost of the schedule \p sP , \p sU , with the tags \p sM of its
 /// moves, at the current costs, with its optimal reserves at the current
 /// prices [see reserve_band()]: that of each dynamic program for the same
 /// schedule, without \f$ Q^* \f$ [see design_value()]; f_rewarded is
 /// to be that of the current costs [see build_reserve_discounts()]
 double schedule_cost( const std::vector< double > & sP ,
                       const std::vector< bool > & sU ,
                       const std::vector< int > & sM ) const;

 /// the prices of a solve, out of which the drift is measured [see Drift]
 struct DriftPrices {
  std::vector< double > lin;   ///< linear_term
  std::vector< double > cp;    ///< primary_reserve_cost, 0 if none
  std::vector< double > cs;    ///< secondary_reserve_cost, 0 if none
  std::vector< double > quad;  ///< quad_term, which the drift does not take
  };

 /// the prices of now [see DriftPrices]
 void drift_prices( DriftPrices & th ) const;

 /// the change of the cost of the power from the prices of a solve to now
 /** For each instant t and role \f$ \tau \f$ of t in an on-run (inside it,
  * its first instant after a start-up, its last before a shut-down, both,
  * and the first, alone or also the last, of the run of a unit on before
  * the horizon), the least \f$ \delta^\tau_t \f$ and the largest
  * \f$ \bar\delta^\tau_t \f$ over the output \f$ p \f$ in the box of
  * the role, \f$ [ P^{mn}_t , \bar P^\tau_t ] \f$ (the start-up and
  * shut-down caps narrow \f$ \bar P^\tau_t \f$, the ramps from the
  * initial power both ends at 0), of the change of
  * \f$ b_t p + g_t( p , H ) \f$, \f$ g_t \f$ the reserves of (2) at the
  * changes of their costs and \f$ H = \min\{ p - P^{mn}_t , \bar
  * P^\tau_t - p \} \f$, a band that comprises that of (3). The change of
  * the optimal cost of the power of an on-run is then within the sums of
  * the two over its instants, its reserves being within its band at both
  * prices; the change of the quadratic term is not taken (the drift is
  * not made, see drift_build()). +INF where the box is empty. */
 struct Drift {
  /// least change by instant, for the roles inside, start, stop, both
  std::vector< double > q[ 4 ];
  std::vector< double > x[ 4 ];  ///< the largest one, likewise
  double qi = 0 , qis = 0;  ///< least change at 0 of the initial run,
                            ///< alone and also the last instant
  double xi = 0 , xis = 0;  ///< the largest one, likewise
  /// prefix sums over the instants inside a run of the least change, of
  /// its magnitude and of the largest change, with the empty boxes
  std::vector< double > P , A , X;
  std::vector< Index > Pinf;
  /// \f$ D = \sum_t \max_\tau \max\{ 0 , - \delta^\tau_t \} \f$,
  /// how much the drift may lower the cost of a schedule
  double D = 0;
  };

 /// the drift from the prices \p th to now [see Drift]; false, and \p d
 /// not made, if the horizon or the quadratic term have changed
 bool drift_build( const DriftPrices & th , Drift & d ) const;

 /// the least (\p upper false) or the largest change, by \p d, of the
 /// cost of the power of the on-run [ \p h , \p k ), that of the initial
 /// run if \p init, shut down at \p k if \p stop; \p mag is the sum of
 /// the magnitudes of the terms, for the rounding; +INF if a box is empty
 double drift_run( const Drift & d , Index h , Index k , bool init ,
                   bool stop , bool upper , double & mag ) const;

 /// the least cost of being on at \p t
 /** The minimum of \f$ f_t \f$ plus the constant \p c, the linear term
  * \p db and the reserve term \p disc (none if empty) over the
  * operational bounds of \p t, or over [ \p lo , \p hi ] if they are not
  * NaN, TUEDPINF if the box is empty; the function minimised is left in
  * \p G, and its minimiser in \p arg if not nullptr. */
 double least_on_cost( Index t , double c , const PQFun & disc ,
                       PQFun & G , double db = 0 ,
                       double lo = std::nan( "" ) ,
                       double hi = std::nan( "" ) ,
                       double * arg = nullptr ) const;

 /// the multipliers of the rows that couple the band with the ramps
 /** For \f$ t = 1 , \ldots , T - 1 \f$, \f$ \mu^u_t \f$ = u[ t ] and
  * \f$ \mu^d_t \f$ = d[ t ] are those of the two rows
  * \f[
  *   U_t : \; r_t + p_t - p_{t-1} \leq \Delta^+_t \, , \qquad
  *   D_t : \; r_t - p_t + p_{t-1} \leq \Delta^-_t
  * \f]
  * of an instant \f$ t \f$ inside an on-run, \f$ r_t = p^{pr}_t +
  * p^{sc}_t \f$, i.e., of the two ramp terms of the band (3), which with
  * \f$ r_t \geq 0 \f$ also give the ramps; both vectors have
  * \f$ T + 1 \f$ entries, those of 0 and \f$ T \f$ being 0 (the move
  * from InitialPower is kept as a box of the power at 0). */
 struct LagMu {
  std::vector< double > u;  ///< \f$ \mu^u \f$
  std::vector< double > d;  ///< \f$ \mu^d \f$
  };

 /// the minima by instant of the Lagrangian relaxation of a LagMu
 /** With the rows of LagMu moved into the cost with \f$ \mu \geq 0 \f$,
  * the cost of the power of an on-run separates by instant: the instant
  * \f$ t \f$ takes the terms of the row \f$ t \f$ in \f$ p_t \f$,
  * \f$ r_t \f$ and the constant, if it is not the first of the run, and
  * the term in \f$ p_t \f$ of the row \f$ t + 1 \f$, if it is not the
  * last, i.e.,
  * \f[
  *   q^\tau_t( \mu ) = \min\bigl\{ \, a_t p^2 + ( b_t + \beta^\tau_t ) p +
  *     g^{\gamma^\tau_t}_t\bigl( p , \min\{ p - P^{lo}_t , K^\tau_t - p
  *     \} \bigr) + \kappa^\tau_t \, : \, P^{lo}_t \leq p \leq
  *     \bar{P}^\tau_t \, \bigr\}
  * \f]
  * with \f$ \beta^\tau_t = ( \mu^u_t - \mu^d_t ) [ t \mbox{ not first}
  * ] - ( \mu^u_{t+1} - \mu^d_{t+1} ) [ t \mbox{ not last} ] \f$,
  * \f$ \gamma^\tau_t = ( \mu^u_t + \mu^d_t ) [ t \mbox{ not first} ]
  * \f$ added to both reserve costs of (2), \f$ \kappa^\tau_t = -(
  * \mu^u_t \Delta^+_t + \mu^d_t \Delta^-_t ) [ t \mbox{ not first} ]
  * \f$, and the box and the cap of the role \f$ \tau \f$ of
  * \f$ t \f$ as in Drift (inside, start, stop, both, and the first
  * instant of the run of a unit on before the horizon, alone or also the
  * last), the box never above the cap. Hence, by weak duality, for every
  * \f$ \mu \geq 0 \f$ the sum of the \f$ q^\tau_t( \mu ) \f$ over
  * the instants of an on-run, by their roles, is not larger than the cost
  * of its power [see lag_run()]; a single \f$ q^\tau_t( \mu ) \f$ is
  * not a bound on the cost of the instant \f$ t \f$ (it lacks the term in
  * \f$ p_{t-1} \f$ of the row \f$ t \f$), so the other bounds by
  * instant are those of \f$ \mu = 0 \f$. With \f$ \mu = 0 \f$ the role
  * inside is least_on_cost() with no shift, i.e., \f$ \underline{c}_t
  * \f$ of ThermalUnitDPSolver. With labels each minimum also has
  * \f$ \min\{ 0 , \underline{c}^{mv}_t \} \f$ [see min_move_cost()].
  * The minimisers of the power and of the total reserve are kept, for the
  * supergradient of the rows along a run. */
 struct LagMin {
  /// \f$ q^\tau_t( \mu ) \f$ by instant, for the roles inside, start,
  /// stop and both (+INF where the box is empty)
  std::vector< double > q[ 4 ];
  std::vector< double > p[ 4 ];  ///< the minimiser of the power
  std::vector< double > r[ 4 ];  ///< the total reserve at it
  double qi = 0 , qis = 0;       ///< at 0 of the initial run, alone and
                                 ///< also the last instant
  double pi = 0 , pis = 0 , ri = 0 , ris = 0;  ///< their minimisers
  /// prefix sums of the role inside, and the count of its empty boxes
  std::vector< double > P;
  std::vector< Index > Pinf;
  /// \f$ \eta_\mu \f$, the rounding of a minimum [see lag_minima()]
  double eta = 0;
  };

 /// the minima of LagMin at \p mu
 /** Fills \p out at the multipliers \p mu, with the minimum of the moves
  * if \p moves; if \p zero is not nullptr, it is \p out at
  * \f$ \mu = 0 \f$, whose minima are copied at the instants \f$ t \f$
  * with \f$ \mu_t = \mu_{t+1} = 0 \f$, the only ones that change being
  * those that the rows touch. \f$ \eta_\mu = 16 \epsilon ( 1 + \sigma +
  * \sum_t m_t ) \f$, with \p sigma the scale of the costs, \f$ m_t =
  * ( \mu^u_t + \mu^d_t ) ( \Delta^+_t + \Delta^-_t + 2 P_t ) +
  * ( \mu^u_{t+1} + \mu^d_{t+1} ) P_t \f$ and \f$ P_t \f$ the largest
  * absolute value of the bounds of the power, bounds the rounding of a
  * minimum, whose terms in \f$ \mu \f$ cancel. */
 void lag_minima( const LagMu & mu , bool moves , double sigma ,
                  LagMin & out , const LagMin * zero = nullptr ) const;

 /// the bound of LagMin on the cost of the power of the on-run [ \p h ,
 /// \p k ), that of the initial run if \p init, shut down at \p k if
 /// \p stop; +INF if a box is empty, 0 if \p k <= \p h
 static double lag_run( const LagMin & m , Index h , Index k , bool init ,
                        bool stop );

 /// the minimum of \p F + \p lin p over the domain of \p F, +INF if empty
 static double min_lin( const PQFun & F , double lin );

 /// an on-run of a schedule: the instants [ h , k ), of the run that
 /// continues from before the horizon if init, shut down at k if stop
 /// (else on to the end of the horizon), as lag_run() reads it
 struct LagRun {
  Index h;
  Index k;
  bool init;
  bool stop;
  };

 /// the oracle of lag_adagrad(): the value of a bound made of the minima of
 /// a LagMin, with, in its second argument, the on-runs of a schedule of
 /// the relaxation that attains it, in the order of the instants
 using LagOracle = std::function< double( const LagMin & ,
                                          std::vector< LagRun > & ) >;

 /// the projected supergradient ascent of AdaGrad of a Lagrangian bound
 /** Makes \p steps steps from \p mu, each with the minima of lag_minima()
  * at the current multipliers (with \p moves and \p sigma; those at
  * \f$ \mu = 0 \f$ are computed once and copied where the rows are not
  * touched) and the value that \p oracle gives of them: the supergradient
  * is the vector of the rows \f$ U_t \f$ and \f$ D_t \f$ of LagMu at the
  * minimisers by instant along the on-runs of the oracle, and the step of
  * each multiplier is 1 over the square root of the sum of the squares of
  * its components so far, projected on \f$ \mu \geq 0 \f$. It stops
  * after \p steps steps, at a value of +INF or at a supergradient of norm
  * 0, and leaves in \p mu the multipliers of the largest value found and
  * in \p best their minima. */
 void lag_adagrad( LagMu & mu , int steps , bool moves , double sigma ,
                   const LagOracle & oracle , LagMin & best ) const;

 /// the cost-to-go of the commitment with the minima by role of a LagMin
 /** The values of the backward dynamic program on the commitment in which
  * an instant \f$ s \f$ on costs \f$ q^\tau_s( \mu ) + c_s \f$ by its
  * role \f$ \tau \f$ in its run [see LagMin], \f$ c_s \f$ the constant
  * and reactive terms of being on, and an instant off 0, with the start-up
  * costs and their tiers, the shut-down costs, the minimum up and down
  * times and the fixings of the commitment; by weak duality, the value of a
  * schedule is not larger than the cost of the instants it covers of every
  * schedule with that commitment, the rows of the instants after the first
  * of each run being in the cost [see lag_ctg()]:
  *
  * - A[ s ], \f$ 1 \leq s < T \f$: the least cost of the instants
  *   \f$ s , \ldots , T - 1 \f$ of a schedule on at \f$ s \f$ that is not
  *   the first instant of its run and whose run may end at \f$ s \f$;
  *
  * - S[ s ]: the shut-down at \f$ s + 1 \f$, \f$ c^{sd}_{s+1} \f$ plus the
  *   least cost of the instants after \f$ s + \tau^- \f$ off, +INF where
  *   it is not allowed (\f$ s = T - 1 \f$ included);
  *
  * - ps and pinf: the prefix sums of \f$ q^{in}_s( \mu ) + c_s \f$, and the
  *   count of the instants that cannot be on inside a run;
  *
  * - root: the least cost of a schedule from the initial state, that of
  *   the relaxation of the rows of the whole horizon;
  *
  * - eta: \f$ \eta_\mu \f$ of the LagMin. */
 struct LagCtg {
  std::vector< double > A;
  std::vector< double > S;
  std::vector< double > ps;
  std::vector< Index > pinf;
  double root = 0;
  double eta = 0;
  };

 /// the LagCtg of \p m, and the on-runs of a schedule that attains its
 /// root in \p runs if it is not nullptr
 /** \f$ O( T L_r ) \f$, \f$ L_r \f$ the layers of the start-up tiers; the
  * minimum up time of the state before the horizon is kept from the
  * initial state, as the shut-down at 0 of a unit on before the horizon
  * and the tier of a start-up after the initial off run. */
 void lag_ctg( const LagMin & m , LagCtg & out ,
               std::vector< LagRun > * runs = nullptr ) const;

 /// the bound of the continuation of an on-state from a LagCtg
 /** The least cost by \p c of the instants after \p t of a schedule that is
  * on at \p t with run-length \p tau and on at \p t + 1, the run staying on
  * until it reaches the minimum up time, the row of \p t + 1 being in the
  * cost but for its term in \f$ p_t \f$; +INF if there is none or
  * \p t is the last instant. The shut-down at \p t + 1 is S[ \p t ] of
  * the LagCtg, if \p tau is not below the minimum up time. */
 double lag_continue( const LagCtg & c , Index t , Index tau ) const;

 /// t_init from init_up_down_time, min_up_time and min_down_time: the
 /// first instant at which the commitment is not fixed by the state
 /// before the horizon
 void compute_t_init( void );

 /// read the start-up tiers of the unit [see su_layer_cost]
 void load_start_up_tiers( void );

 /// the cost of the tier of a start-up after \p d instants off, with
 /// \p d at least the minimum down time [see su_layer_cost]
 double su_tier( Index d ) const {
  if( su_layer_cost.empty() )
   return( 0 );
  const Index mdt = std::max( min_down_time , Index( 1 ) );
  return( su_layer_cost[ std::min( d > mdt ? d - mdt : Index( 0 ) ,
                                   Index( su_layer_cost.size() - 1 ) ) ] );
  }

 /// the least cost of the tier of a start-up, 0 without tiers; that of the
 /// first layer, since ThermalUnitBlock has nondecreasing costs
 double least_su_tier( void ) const {
  return( su_layer_cost.empty() ? 0.0 : su_layer_cost.front() );
  }

 /// the largest absolute value of the cost of a layer, 0 with none: that of
 /// the first or of the last one, the costs being nondecreasing
 double max_abs_su_tier( void ) const {
  return( su_layer_cost.empty() ? 0.0
          : std::max( std::abs( su_layer_cost.front() ) ,
                      std::abs( su_layer_cost.back() ) ) );
  }

 /// the magnitude of the costs of a switch at \p t: the start-up cost, the
 /// largest cost of a tier [see max_abs_su_tier()] and the shut-down cost,
 /// in absolute value
 double switch_cost_scale( Index t ) const {
  return( ( startup_costs.empty() ? 0.0 : std::abs( startup_costs[ t ] ) ) +
          max_abs_su_tier() +
          ( shutdown_costs.empty() ? 0.0 : std::abs( shutdown_costs[ t ] ) ) );
  }

 /// the magnitude of the costs of the instant \p t that the rounding of the
 /// values of the states and of the bounds is measured on: the largest cost
 /// the power can give, \f$ ( |a_t| P + |b_t| ) P \f$ with \f$ P \f$ the
 /// largest absolute value of the operational bounds, plus
 /// switch_cost_scale()
 double cost_scale( Index t ) const {
  const double P = std::max( std::abs( double( min_power[ t ] ) ) ,
                             std::abs( double( max_power[ t ] ) ) );
  return( ( std::abs( quad_term[ t ] ) * P + std::abs( linear_term[ t ] ) ) *
          P + switch_cost_scale( t ) );
  }

 /// adds the instants at which "FixToMaximum" keeps the unit on
 /** If the unit is fixed to its maximum power [see
  * ThermalUnitBlock::is_fixed_to_maximum()], marks as fixed on, in the
  * tables of the fixings, every instant whose maximum power is positive;
  * each load_fixings() calls it after having read the fixed Variable. */
 void force_on_fixed_to_maximum( void );

 /// the name of a group of Variable of an extended formulation with a fixing
 /** Returns the name of the first group of Variable of the
  * ThermalUnitBlock, static or dynamic, that the solver does not read [see
  * reads_group()] and that has a fixed element, or the empty string if
  * there is none. The dynamic groups are those of the arcs of the
  * restricted DP formulation [see ThermalUnitBlock::DPRestr], so that a
  * fixed arc there is refused as one of the DP formulation is, and the
  * solvers never solve a problem other than that of the formulation.
  * ThermalUnitBlock fixes none of them, and
  * the solvers cannot honour such a fixing, which each load_fixings()
  * therefore refuses: a fixing of the commitment \f$ u_t \f$, which they
  * read, is the one that removes the arcs incompatible with it. */
 std::string fixed_extended_variable( void ) const;

 /// whether load_fixings() reads the group of Variable \p name
 /** True for the groups of the commitment, the design, the active and
  * reactive power, the reserves, the start-up and the shut-down; a solver
  * of a derived unit adds the groups whose fixings it reads itself. */
 virtual bool reads_group( const std::string & name ) const;

 /// expand a per-instant vector: an empty one is 0, a single value is
 /// repeated over the horizon
 void retrieve_term( std::vector< double > & out ,
                     const std::vector< double > & in ) const;

/*--------------------------------------------------------------------------*/
/*---------------------------- RESERVE MODEL -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// optimal reserves at instant t with active power p and cap \p cap
 /** Solves (2) at \p t with \f$ H = \min\{ p - \mbox{floor} ,
  * \mbox{cap} - p \} \f$, where \p floor is taken as \f$ P^{mn}_t \f$
  * when it is NaN, i.e., the band (3) without the ramp terms, writes the
  * optimal reserves in \p pr and \p sr and returns \f$ g_t( p , H ) \f$,
  * which is 0 unless some reserve cost is negative; \p shift is added to
  * both reserve costs [see LagMin]. */
 double reserve_alloc( Index t , double p , double & pr , double & sr ,
                       double cap , double floor = std::nan( "" ) ,
                       double shift = 0 ) const;

 /// packs a schedule into a ThermalUnitBlockSolution
 /** Packs the schedule the dynamic programming has found, i.e., the active
  * power \p p, the commitment \p u, the primary and secondary spinning
  * reserve \p pr and \p sr, the reactive power \p q and the value
  * \p design of the dimensioning variable, into a new
  * ThermalUnitBlockSolution [see ThermalUnitBlock.h]. Each of the parts is
  * only saved if the corresponding vector is nonempty, while the active
  * power and the commitment are always there; the Solution is filled
  * directly, so that the ThermalUnitBlock is not written into and no
  * Variable is required to exist. Ownership of the returned object is the
  * caller's. */

 Solution * pack_Solution( const std::vector< double > & p ,
                           const std::vector< double > & u ,
                           const std::vector< double > & pr ,
                           const std::vector< double > & sr ,
                           const std::vector< double > & q ,
                           double design ) const;

/*--------------------------------------------------------------------------*/
 /// true if the ThermalUnitBlock has reactive power data

 bool has_reactive_power( void ) const;

/*--------------------------------------------------------------------------*/
 /// the greedy optimal reserves of (2), with the costs given
 /** The reserves of costs \p cp and \p cs within the caps \p cap_p and
  * \p cap_s and the band \p H, the cheaper filled first, written in \p pr
  * and \p sr; returns their cost. */
 static double greedy_reserves( double cap_p , double cap_s , double cp ,
                                double cs , double H , double & pr ,
                                double & sr );

 /// optimal reserves at instant t with active power p and band \p H
 /** Solves (2) at \p t for the given band \p H, with \p shift added to
  * both reserve costs, writes the optimal reserves in \p pr and \p sr and
  * returns \f$ g_t( p , H ) \f$. */
 double reserve_alloc_band( Index t , double p , double H ,
                            double & pr , double & sr ,
                            double shift = 0 ) const;

 /// the reserve band of the on instant \p i of the schedule \p p , \p u
 /** The band \f$ H \f$ of (3) at the power \p p [ i ] of the schedule:
  * the room of the power below the cap of the role of \p i in its on-run
  * (\f$ P^{su}_i \f$ at a start-up, \f$ P^{sd}_{i+1} \f$ if it shuts down
  * at \p i + 1, \f$ P^{mx}_i \f$ otherwise) and above \f$ P^{mn}_i \f$,
  * narrowed by the ramps of the move from the power at \p i - 1, or from
  * InitialPower at 0, if the unit is on there; it is the band the DP
  * prices, hence that of the reserves of the schedule it recovers [see
  * recover_schedule()], and it is never negative. */
 double reserve_band( Index i , const std::vector< double > & p ,
                      const std::vector< bool > & u ) const;

 /// the reserve term of an instant with no ramp coupling, as a PQFun
 /** Returns the convex piecewise linear function
  * \f$ p \mapsto g_t( p , \min\{ p - P^{mn}_t , \mbox{cap} - p \} ) \f$
  * on \f$ [ P^{mn}_t , \mbox{cap} ] \f$, i.e., (2) with the band (3)
  * without the ramp terms and with \f$ K_t \f$ equal to \p cap, which is
  * what an instant with no on predecessor contributes (the first instant of
  * an on-run, and instant 0 of a unit on before the horizon). It is
  * nonpositive, and the empty PQFun, i.e., \f$ g_t \equiv 0 \f$, when no
  * reserve cost is negative. The cap \p cap is \f$ P^{mx}_t \f$,
  * \f$ P^{su}_t \f$ or the smaller of those and \f$ P^{sd}_{t+1} \f$ as
  * in (3); \p floor, if not NaN, takes the place of \f$ P^{mn}_t \f$, and
  * \p shift is added to both reserve costs [see LagMin]. */
 PQFun build_reserve_discount( Index t , double cap ,
                               double floor = std::nan( "" ) ,
                               double shift = 0 ) const;

 /// the reserve term of instant 0 of a unit on before the horizon
 /** Returns the function \f$ p \mapsto g_0( p , \mathcal{H}_0( p , p_{-1}
  * ) ) \f$ of (2) and (3) on its domain, where \f$ p_{-1} \f$ is InitialPower
  * and the cap \f$ K_0 \f$ is \p cap: with a fixed \f$ q = p_{-1} \f$ the
  * two ramp terms of (3) are a floor and a cap of the power, and the band is
  * \f$ \min\{ p - \max\{ P^{mn}_0 , p_{-1} - \Delta^-_0 \} ,
  * \min\{ K_0 , p_{-1} + \Delta^+_0 \} - p \}
  * \f$ [see build_reserve_discount()]. */
 PQFun initial_reserve_discount( double cap ) const;

 /// the reserve terms of the instants with no on predecessor, as PQFuns
 /** Computes eff_disc[ t ] and eff_disc_su[ t ], i.e.,
  * build_reserve_discount() at \p t with the cap \f$ P^{mx}_t \f$ and
  * \f$ P^{su}_t \f$, empty where no reserve cost is negative, and
  * f_rewarded, which says whether some reserve cost is negative anywhere.
  */
 void build_reserve_discounts( void );

 /// the data of the readout of the runs that close at \p k [see
 /// shut_read_start()]
 struct ShutCap {
  double lo;         ///< \f$ P^{mn}_k \f$
  double hi;         ///< the shut-down cap \f$ P^{sd}_{k+1} \f$
  bool cap_bites;    ///< the cap is below \f$ P^{mx}_k \f$, rewarded
  bool use_delta1;   ///< the cap is below \f$ P^{su}_k \f$, rewarded
  PQFun delta1;      ///< the reserve term under the cap less that of a
                     ///< start-up, for a run of one instant
  bool use_delta0;   ///< the cap bites at \f$ k = 0 \f$
  PQFun delta0;      ///< the same, for the run from before the horizon
  };

 /// prepares the readout of the runs that close at \p k < T - 1
 /** The unit is off at \p k + 1, hence its power at \p k is at most
  * \f$ P^{sd}_{k+1} \f$, which is also the cap \f$ K_k \f$ of the reserve
  * band (3) of instant \p k when a reserve is rewarded there. */
 void shut_cap( Index k , ShutCap & sc ) const;

 /// the minimum of \p G + \p d over [ \p lo , \p hi ], \p d being defined
 /// only there, with its minimiser
 static std::pair< double , double > read_capped( const PQFun & G ,
                                                  const PQFun & d ,
                                                  double lo , double hi );

 /// the readout of a run of one instant, the start-up at \p k
 /** Returns the minimum, and the minimiser, over \f$ [ P^{mn}_k ,
  * P^{sd}_{k+1} ] \f$ of the on-state \p F of the start-up at \p k, whose
  * band, priced under \f$ P^{su}_k \f$, is also capped by the shut-down cap:
  * the function \p sc.delta1 fixes it exactly, there being no transition. */
 std::pair< double , double > shut_read_start( const ShutCap & sc ,
                                               const PQFun & F ) const;

 /// the readout of the run from before the horizon that closes at 0
 /** As shut_read_start(), for the on-state at 0 of a unit on before the
  * horizon, the band being that of the move from InitialPower [see
  * initial_reserve_discount()]. */
 std::pair< double , double > shut_read_first( const ShutCap & sc ,
                                               const PQFun & F ) const;

 /// the readout of a run that closes at \p k >= 1 by a move
 /** The run reaches \p k by the move \p mv out of the on-state \p Fp at
  * \p k - 1, and \p Fk is the result (nullptr if it is not known). If the
  * cap bites, the closing transition is redone under it [see move_step()],
  * \p tmp as its scratch, unless the minimum of \p Fk over \f$ [ P^{mn}_k
  * , \min\{ P^{sd}_{k+1} , \bar{p} \} ] \f$, \f$ \bar{p} = ( P^{mn}_k +
  * P^{sd}_{k+1} ) / 2 \f$, is before the right end: where \f$ p \leq
  * \bar{p} \f$ the band \f$ \min\{ p - P^{mn}_k , K_k - p \} \f$ is
  * \f$ p - P^{mn}_k \f$ for both caps, hence the two transitions coincide
  * there, and a local minimum of the closing one, which is convex, is its
  * minimum. Otherwise, the readout of \p Fk. */
 std::pair< double , double > shut_read_moved( Scratch & scr ,
                                               const ShutCap & sc , Index k ,
                                               const PQFun * Fk ,
                                               const PQFun & Fp ,
                                               const OnMove & mv ,
                                               PQFun & tmp );

 /// the value \f$ g_t( p , H ) \f$ of (2), without the reserves
 /** Returns \f$ g_t( p , H ) \f$, which is 0 when \f$ H \leq 0 \f$ or
  * when no reserve cost is negative. */
 double reserve_reward( Index t , double p , double H ) const;

 /// the data of the closed form of (4) at an instant [see sliding_min_corr()]
 struct RampReward;

 /// the on-to-on transition (4) into instant t, reserves included
 /** Computes in \p out the function \f$ G \f$ of (4) on
  * \f$ [ \mbox{lo} , \mbox{hi} ] \f$, where the ramp terms of the band
  * (3) are those of \p ramp_up and \p ramp_down and the window of the move
  * is \f$ [ -\omega^- , \omega^+ ] \f$, \f$ \omega^+ \f$ being \p win_up and
  * \f$ \omega^- \f$ being \p win_down, with \f$ \omega^\pm \leq
  * \Delta^\pm_t \f$. When no reserve cost is negative at \p t this is the
  * plain sliding minimum [see sliding_min()].
  *
  * Otherwise, let \f$ c_1 \leq \ldots \leq c_J < 0 \f$ be the negative ones
  * among \f$ c^{pr}_t \f$ and \f$ c^{sc}_t \f$ (\f$ J \leq 2 \f$),
  * \f$ \rho^{(j)} \f$ the sum of the fractions of the first \f$ j \f$
  * reserves, \f$ w_j = c_j - c_{j+1} \leq 0 \f$ and \f$ w_J = c_J \f$, so
  * that the greedy solution of (2) gives \f$ g_t( p , H ) = \sum_j w_j
  * \min\{ \rho^{(j)} p , H \} \f$ for \f$ H \geq 0 \f$. With the capacity
  * band \f$ \beta( p ) = \min\{ p - P^{mn}_t , K_t - p \} \f$, let
  * \f$ a_j( p ) = \max\{ 0 , \min\{ \rho^{(j)} p , \beta( p ) \} \} \f$,
  * and let \f$ B( p , q ) = \min\{ \Delta^+_t - ( p - q ) , \Delta^-_t +
  * ( p - q ) \} \f$ be the ramp tent, which is nonnegative on the window
  * and whose peak \f$ \bar{B} = ( \Delta^+_t + \Delta^-_t ) / 2 \f$ is at
  * \f$ q = T( p ) = p - ( \Delta^+_t - \Delta^-_t ) / 2 \f$. Since
  * \f$ \min\{ a , B \} = a - ( a - B )_+ \f$ and \f$ ( a_j - B )_+ =
  * ( a_j - \bar{B} )_+ + \mbox{dist}( q , I_j( p ) ) \f$, with
  * \f[
  *   I_j( p ) = [ \, \min\{ p - \Delta^+_t + a_j( p ) , T( p ) \} \, , \,
  *                \max\{ p + \Delta^-_t - a_j( p ) , T( p ) \} \, ] \, ,
  * \f]
  * the function minimised in (4) is, on the window,
  * \f[
  *   F( q ) + \sum_j | w_j | \, \mbox{dist}( q , I_j( p ) ) +
  *   \sum_j \big( w_j a_j( p ) + | w_j | ( a_j( p ) - \bar{B} )_+ \big)
  *   \tag{5}
  * \f]
  * (where \f$ \beta( p ) < 0 \f$, all the \f$ a_j \f$ are 0 and (5) is
  * \f$ F( q ) \f$, as (2) is 0 there by its convention). The intervals are
  * nested, \f$ I_1( p ) \supseteq \ldots \supseteq I_J( p ) \f$, and on the
  * left (right) of \f$ I_j( p ) \f$ the terms \f$ j , \ldots , J \f$ of the
  * first sum have the slope \f$ -| c_j | \f$ (\f$ | c_j | \f$). Hence, with
  * \f$ \zeta( s ) \f$ the leftmost minimiser of \f$ F( q ) + s q \f$, which
  * does not depend on \f$ p \f$, a minimiser of (5) over all \f$ q \f$ is
  * obtained from \f$ x = \zeta( 0 ) \f$ by projecting \f$ x \f$, for
  * \f$ j = J , \ldots , 1 \f$, first onto \f$ I_j( p ) \f$ and then onto
  * \f$ [ \zeta( | c_j | ) , \zeta( - | c_j | ) ] \f$; the minimiser
  * \f$ q^*( p ) \f$ over the window is the projection of \f$ x \f$ onto
  * \f$ [ \max\{ p - \omega^+ , l_F \} , \min\{ p + \omega^- , r_F \} ] \f$,
  * with \f$ [ l_F , r_F ] \f$ the domain of \f$ F \f$, since (5) is convex
  * in \f$ q \f$.
  *
  * The ends of all these intervals are affine functions of \f$ p \f$ as
  * long as the affine function that gives each \f$ a_j \f$ is fixed. Hence,
  * between two consecutive crossings of the affine functions involved
  * (those that give \f$ a_j \f$, with each other, with 0 and with
  * \f$ \bar{B} \f$, and the lines that \f$ q^* \f$ may be on, i.e., the ends
  * of the window and of the domain of \f$ F \f$, \f$ T \f$, the
  * \f$ \zeta \f$ and the ends of \f$ I_j \f$ for each affine function that
  * may give \f$ a_j \f$), \f$ q^*( p ) = \sigma p + \theta \f$, and the
  * distances and the last sum of (5) are affine in \f$ p \f$; the line and
  * the side of each \f$ I_j \f$ are those of the projections at the
  * midpoint. Where \f$ q^* \f$ also stays in the same piece \f$ F_i \f$ of
  * \f$ F \f$, \f$ G( p ) = F_i( \sigma p + \theta ) + r_1 p + r_0 \f$, a
  * quadratic whose curvature is \f$ \sigma^2 \f$ times that of \f$ F_i \f$;
  * there the reward is \f$ \sum_j w_j \min\{ a_j( p ) , B( p , q^*( p ) )
  * \} \f$, each minimum being one affine form of \f$ a_j \f$ or of a side
  * of the tent, which is taken as such rather than through the terms of (5)
  * whose sum it is, so that the rounding of their cancellation does not
  * make two copies of a piece. These are the pieces of \f$ G \f$, the
  * consecutive cells with the same piece of \f$ F \f$, the same line of
  * \f$ q^* \f$ and the same reward being one piece, as are the consecutive
  * pieces that are the same quadratic, and \f$ G \f$ is exact up to the
  * rounding.
  * To keep it so, a piece on \f$ [ a , b ] \f$ with curvature \f$ \alpha
  * \f$ whose chord is closer to it than the rounding error of its
  * evaluation, i.e., \f$ \alpha ( b - a )^2 \leq 10^{-14} ( \alpha m^2 +
  * | \beta | m + | \gamma | ) \f$ with \f$ m = \max\{ | a | , | b | \}
  * \f$, is replaced by the chord, which keeps \f$ G \f$ convex: a line of
  * slope 2 maps a piece of \f$ F \f$ into one of half the width and 4
  * times the curvature, and repeated over the instants this would give
  * curvatures that PieceQuad cannot evaluate accurately. Note that
  * \f$ \sigma \in \{ 0 , 1 , 2 , 1 \pm \rho^{(j)} \} \f$, so that
  * \f$ q^* \f$ need not be monotone when \f$ \rho^{(j)} > 1 \f$. The cost
  * is \f$ O( | F | ) \f$ for the \f$ \zeta \f$, \f$ O( 1 ) \f$ for the
  * mesh, and \f$ O( \log | F | ) \f$ per piece of \f$ G \f$.
  *
  * @param F the value function at \f$ t - 1 \f$, convex
  * @param ramp_up \f$ \Delta^+_t \f$ in the ramp terms of (3)
  * @param ramp_down \f$ \Delta^-_t \f$ in the ramp terms of (3)
  * @param lo the lower end of the domain of \f$ G \f$
  * @param hi the upper end of the domain of \f$ G \f$
  * @param t the instant of the landing power
  * @param out the function \f$ G \f$ (cleared first)
  * @param acap the cap \f$ K_t \f$ of (3): \f$ P^{mx}_t \f$ if negative
  *        (an instant inside an on-run), the smaller of \f$ P^{mx}_t \f$
  *        and \f$ P^{sd}_{t+1} \f$ when the run closes at \p t
  * @param win_up \f$ \omega^+ \f$, \p ramp_up if NaN (the window of a thermal
  *        unit)
  * @param win_down \f$ \omega^- \f$, \p ramp_down if NaN; a derived unit whose
  *        scheduled move is narrower than the ramp passes a smaller window,
  *        the ramp terms of (3) staying those of the ramp */
 void sliding_min_corr( Scratch & scr , const PQFun & F ,
                        double ramp_up , double ramp_down ,
                        double lo , double hi , Index t , PQFun & out ,
                        double acap = -1.0 ,
                        double win_up = std::nan( "" ) ,
                        double win_down = std::nan( "" ) );

 /// the minimizer \f$ q \f$ of (4) at a fixed power \p p at t
 /** Returns the minimiser \f$ q^*( p ) \f$ of (4) at \p p of
  * sliding_min_corr(), with the same arguments, i.e., the power at
  * \f$ t - 1 \f$ of the schedule that the value \f$ G( p ) \f$ prices (the
  * projection of a minimiser of \p F onto the window when no reserve cost
  * is negative); the backward pass of the solvers uses it to recover the
  * schedule. */
 double reserve_corr_argmin( const PQFun & F , double ramp_up ,
                             double ramp_down , Index t , double p ,
                             double acap = -1.0 ,
                             double win_up = std::nan( "" ) ,
                             double win_down = std::nan( "" ) ) const;

 /// what reserve_corr_argmin() reads of a PQFun when no reserve is rewarded
 /** The ends of the domain of a PQFun and its first minimiser, piece by
  * piece [see dom_argmin()]: when no reserve cost is negative at \f$ t \f$
  * the minimiser of (4) only depends on them, and a solver may keep them in
  * place of the function for its backward pass. */
 struct DomArgmin {
  double left;    ///< the left end of the domain
  double right;   ///< the right end of the domain
  double argmin;  ///< the first minimiser
  };

 /// the DomArgmin of a nonempty PQFun
 static DomArgmin dom_argmin( const PQFun & F );

 /// whether some reserve cost is negative at \p t
 bool reserve_rewarded( Index t ) const {
  return( ( ( ! primary_reserve_cost.empty() ) &&
            ( primary_reserve_cost[ t ] < 0 ) ) ||
          ( ( ! secondary_reserve_cost.empty() ) &&
            ( secondary_reserve_cost[ t ] < 0 ) ) );
  }

 /// reserve_corr_argmin() from the DomArgmin of F, at an instant at which
 /// no reserve is rewarded [see reserve_rewarded()]
 static double reserve_corr_argmin( const DomArgmin & d , double ramp_up ,
                                    double ramp_down , double p ,
                                    double win_up = std::nan( "" ) ,
                                    double win_down = std::nan( "" ) );

/*--------------------------------------------------------------------------*/
/*---------------- PIECEWISE-QUADRATIC FUNCTION HELPERS --------------------*/
/*--------------------------------------------------------------------------*/

 /// evaluate a quadratic piece at p
 static double eval_piece( const PieceQuad & pc , double p ) {
  return( pc.alfa * p * p + pc.beta * p + pc.gamma );
 }

 /// a bound on the terms of F on its domain
 /** The largest \f$ | \alpha | m^2 + | \beta | m + | \gamma | \f$ over
  * the pieces of F, \f$ m \f$ the largest absolute value of an end of the
  * piece, 0 if F is empty: every term of a value of F, and of the pieces
  * that an operation on F computes from them, is not larger, so that the
  * rounding of the operation is at most a small multiple of the machine
  * epsilon times it. */
 static double coef_mag( const PQFun & F ) {
  double r = 0;
  for( const auto & pc : F ) {
   const double m = std::max( std::abs( pc.left ) , std::abs( pc.right ) );
   r = std::max( r , ( std::abs( pc.alfa ) * m + std::abs( pc.beta ) ) * m +
                     std::abs( pc.gamma ) );
   }
  return( r );
  }

 /// (re)builds reactive_delta from the current reactive price and boxes
 /** When the reactive box of the unit is gated by the commitment (the _on
  * bounds are given), being on earns, over the reward of the off box that
  * the constant of the reactive power prices, the increment
  * reactive_delta[ t ] = r_on - r_off at each on instant t, a constant that
  * the DP adds to the fixed cost of the instant; reactive_delta is always
  * sized to the horizon, and it is 0 when the box is not gated or the unit
  * has no reactive power. */
 void fill_reactive_delta( void );

 /// the value function at \p t of one move out of an on-state at \p t - 1
 /** Writes in \p out the value function at \p t of the unit that takes the
  * move \p mv out of an on-state at \p t - 1 whose value function is \p F:
  * the sliding minimum of \p F over the window of the move, with the ramp
  * terms of the reserve band those of the ramp of the step and \p acap its
  * cap [see sliding_min_corr()], restricted to [ \p lo , \p hi ] and to the
  * range of the move, plus \f$ f_t \f$ and the cost of the move. Returns
  * false, with \p out empty, if no power is feasible. */
 bool move_step( Scratch & scr , const PQFun & F , Index t ,
                 const OnMove & mv , double lo , double hi , double acap ,
                 PQFun & out );

 /// the value functions at \p t of all the moves out of an on-state
 /** As move_step() for each move of \p mv, the value function of the k-th
  * one being written in \p out[ k ], empty if no power is feasible; \p out
  * is resized to the number of moves, and its PQFun are taken from the pool
  * [see pool_take()]. Consecutive moves with the same window, which differ
  * only in their ranges (the parts of a split by the landing output), share
  * one minimisation over the hull of their ranges, restricted to the range
  * of each: the minimum at an output does not depend on the range. */
 void move_steps( Scratch & scr , const PQFun & F , Index t ,
                  const std::vector< OnMove > & mv , double lo , double hi ,
                  double acap , std::vector< PQFun > & out );

 /// evaluate a PQFun F at p; TUEDPINF outside the domain of F
 static double eval( const PQFun & F , double p );

 /// minimizer of a single quadratic piece on its interval
 static double argmin_piece( const PieceQuad & pc );

 /// minimum of a PQFun over [ lo , hi ] intersected with its domain
 /** Returns the pair (minimum, minimizer), and ( TUEDPINF , 0 ) if the
  * intersection is empty. */
 static std::pair< double , double > min_over(
  const PQFun & F , double lo , double hi );

 /// pointwise addition of the constant \p c to F
 static void shift_by( PQFun & F , double c );

 /// pointwise addition of \f$ \alpha p^2 + \beta p + \gamma \f$ to F
 /** Two consecutive pieces that the addition makes the same quadratic, to
  * the last bit, are merged into one. */
 static void add_quadratic( PQFun & F ,
                            double alfa , double beta , double gamma );

 /// restrict F to the domain [ lo , hi ] (in place)
 static void clamp_domain( PQFun & F , double lo , double hi );

 /// add a piecewise linear PQFun G to F on the domain of F, in place
 /** Pointwise sum \f$ F( p ) \leftarrow F( p ) + G( p ) \f$ on the domain
  * of F, whose pieces are split at the breakpoints of G; outside the domain
  * of G, G counts as 0. */
 static void add_pwq( PQFun & F , const PQFun & G );

 /// true if F1 is pointwise not smaller than F2, up to \p eps, on the whole
 /// domain of F1; false if the domain of F1 is not within that of F2
 static bool is_dominated_by( const PQFun & F1 , const PQFun & F2 ,
                              double eps = 1e-9 );

 /// the largest of \f$ F2 - F1 \f$ on the domain of F1, TUEDPINF if it is
 /// not within that of F2
 static double max_excess( const PQFun & F1 , const PQFun & F2 );

 /// take a spare PQFun from the pool of \p scr (empty, capacity
 /// retained) or a new one
 static PQFun pool_take( Scratch & scr ) {
  if( scr.pool.empty() )
   return( PQFun{} );
  PQFun f = std::move( scr.pool.back() );
  scr.pool.pop_back();
  f.clear();  // keeps capacity
  return( f );
  }

 /// the most PQFun the pool keeps, the others being freed
 static constexpr std::size_t POOL_MAX = std::size_t( 1 ) << 15;

 /// return a PQFun's storage to the pool of \p scr for later reuse
 /** The pool keeps at most POOL_MAX of them, so that it does not grow with
  * the buffers that a caller makes outside of it. */
 static void pool_give( Scratch & scr , PQFun & f ) {
  if( scr.pool.size() >= POOL_MAX ) {
   PQFun().swap( f );
   return;
   }
  f.clear();  // keeps capacity
  scr.pool.push_back( std::move( f ) );
  }

 /// the sliding minimum of a convex PQFun F over the window of a move
 /** Computes in \p out (cleared first) the function
  * \f[
  *   G( p ) = \min \{ \, F( q ) \, : \, p - \omega^+ \leq q \leq p + \omega^-
  *   \, \}
  * \f]
  * on \f$ [ \mbox{lo} , \mbox{hi} ] \f$, \f$ \omega^+ \f$ being \p ramp_up
  * and \f$ \omega^- \f$ being \p ramp_down, which is (4) with no reserve. With
  * \f$ p^* \f$ a minimizer of F, \f$ G \f$ is F shifted rightwards by
  * \f$ \omega^+ \f$ on the right of \f$ p^* \f$, leftwards by \f$ \omega^- \f$
  * on its left, and constant at \f$ F( p^* ) \f$ in between; a window that
  * does not contain 0 (a move that must go upwards, or downwards) is
  * reduced to one that does by a translation, and the window of a single
  * point is the translation of F. It uses the buffers of \p scr. */
 static void sliding_min( Scratch & scr , const PQFun & F ,
                          double ramp_up , double ramp_down ,
                          double lo , double hi , PQFun & out );

 /// the minimum of F + G on the intersection of their domains
 /** Returns the minimum of \f$ F + G \f$ on the intersection of the domains
  * of the two convex PQFun, \f$ + \infty \f$ if it is empty, and writes in
  * \p a and \p b the ends of the sublevel set \f$ \{ p : F( p ) + G( p )
  * \leq \mbox{lev} \} \f$, an interval since \f$ F + G \f$ is convex
  * (\p a \f$ > \f$ \p b if it is empty). The cost is
  * \f$ O( | F | + | G | ) \f$. */
 static double min_sum( const PQFun & F , const PQFun & G , double lev ,
                        double & a , double & b );

 /// the lower convex envelope of a convex PQFun and of a point, in place
 /** Replaces \p H with the largest convex function that is not larger than
  * \p H on its domain and than \p y0 at \p x0, on the hull of the domain
  * of \p H and of \p x0: the lines through the point that touch the graph
  * of \p H, and \p H beyond the points they touch (\p H itself if the point
  * is not below its graph). */
 static void hull_with_point( PQFun & H , double x0 , double y0 );

 /// the intervals of [ a , b ] where G + off is not larger than F
 /** The intervals of \f$ [ a , b ] \f$ (within the domains of both) where
  * \f$ G + o \leq F \f$, \f$ o \f$ being \p off, up to a tolerance, in
  * increasing order and merged when contiguous. On each segment on which
  * both are a single quadratic piece the difference is a quadratic, whose
  * sign changes at most at its two roots. */
 static void not_larger( const PQFun & F , const PQFun & G , double a ,
                         double b ,
                         std::vector< std::pair< double , double > > & out ,
                         double off = 0 );

/*--------------------------------------------------------------------------*/
 /// the scratch of prune_states(), one for each list being pruned at a time
 struct PruneScratch {
  std::vector< char > keep;   ///< whether each state is kept
  std::vector< Index > labs;  ///< the distinct labels of the list
  std::vector< std::size_t > lid , cand;
  std::vector< std::vector< std::size_t > > members;
  std::vector< signed char > ldom;
  std::vector< std::pair< double , double > > cover , rest;
  /// the states of each label group at the start, gidx[ gofs[ k ] ] ,
  /// ... , gidx[ gofs[ k + 1 ] - 1 ] those of the k-th one, sorted by
  /// the left end gleft of their domain, gpmax the running maximum of the
  /// right ends [see prune_states()]
  std::vector< std::size_t > gofs , gidx;
  std::vector< double > gleft , gpmax;
  /// the next position in gidx of a state that is kept, and the position
  /// of each state
  std::vector< std::size_t > gnxt , gpos;
  /// the groups whose label dominates that of the k-th one, dk[ dofs[ k ]
  /// ] , ... , dk[ dofs[ k + 1 ] - 1 ]
  std::vector< std::size_t > dofs , dk;
  /// the left and right ends of the domain of each state
  std::vector< double > dl , dr;
  /// whether each state may only be removed exactly [see prune_states()]
  std::vector< char > prot;
  };

 /// the answers of label_dominance() by the codes of the labels, kept from
 /// a call of prune_states() to the next until the data are loaded again
 /// [see label_dom_cache()]
 struct LabelDomCache {
  std::vector< signed char > table;  ///< NL x NL, -1 if not asked yet
  unsigned long epoch{ 0 };          ///< the loading it is valid for
  };

 /// the most labels whose answers of label_dominance() are kept, for the
 /// run in a LabelDomCache or for a call of prune_states(): a table of
 /// LDOM_MAX x LDOM_MAX bytes, which fits in the cache of a core;
 /// otherwise the answer is computed again, at the cost of two lookups of
 /// decoded labels and a few comparisons
 static constexpr Index LDOM_MAX = 512;

 /// \p c ready for the current loading of the data and \p NL labels, or
 /// nullptr (\p c emptied) if they are more than LDOM_MAX
 std::vector< signed char > * label_dom_cache( LabelDomCache & c ,
                                               Index NL ) const {
  if( NL > LDOM_MAX ) {
   std::vector< signed char >().swap( c.table );
   return( nullptr );
   }
  if( ( c.epoch != f_load_epoch ) ||
      ( c.table.size() != std::size_t( NL ) * NL ) ) {
   c.table.assign( std::size_t( NL ) * NL , -1 );
   c.epoch = f_load_epoch;
   }
  return( & c.table );
  }

 /// the counters of prune_states()
 struct PruneCount {
  unsigned long long pairs = 0;      ///< the states compared
  unsigned long long dominated = 0;  ///< the states removed
  unsigned long long trimmed = 0;    ///< the domains trimmed
  unsigned long long split = 0;      ///< the states added by the trimming
  unsigned long long slack = 0;      ///< the states removed within slack
  double excess = 0;                 ///< the most they cost, within slack
  };

 /// records in \p cnt the excess \p e of a removal within \p slack, which
 /// is at most \p slack
 static void add_excess( PruneCount & cnt , double e , double slack ) {
  cnt.excess = std::max( cnt.excess , std::min( std::max( e , 0.0 ) ,
                                                slack ) );
  }

 /// the domination of the on-states of an instant
 /** Marks in \p ws.keep the states of the list whose value functions are
  * \p F (in parallel with the data of the caller) that the domination keeps:
  * a state \f$ i \f$ is removed if a state \f$ j \f$ whose label is at least
  * as good [see label_dominance()], and which \p gate( j , i ) allows, is
  * not larger on the whole domain of \f$ i \f$ (up to \p domeps), or at the
  * point of a domain narrower than \f$ 10^{-9} \f$, its value function
  * being raised by \p off2 where label_dominance() is 2; if
  * trim_domination(),
  * \f$ i \f$ also loses the part of its domain where such a \f$ j \f$ is not
  * larger, what remains being one or two intervals, i.e., one or two states,
  * each with the restriction of the (convex) function of \f$ i \f$. The
  * argument is pointwise in the power, and the states so removed are
  * dominated downstream too. A state is only compared with the states whose
  * label dominates its own and whose domain meets its own: first with those
  * whose domain contains its own, the only ones that can remove it before
  * it is trimmed, and then, if it is kept, with all of them in increasing
  * order, for the trimming; a pair is not trimmed when the minimum of
  * \f$ j \f$ on the overlap exceeds the larger value of \f$ i \f$ at its
  * ends (up to a relative \f$ 10^{-9} \f$), which bounds \f$ i \f$ there
  * by convexity. The others change nothing. The states added by the
  * trimming are appended to \p F, and \p split( i , m ) appends the data of
  * the caller of the new state, a copy of \f$ i \f$ whose minimum and
  * minimiser are \p m; \p shrink( i , m ) is called when the domain of
  * \f$ i \f$ is trimmed. The label of state \f$ i \f$ is \p lab_of( i );
  * how a label dominates another one is asked once for each pair, the
  * answers being kept in \p gcache, by the codes of the labels (\p NL of
  * them), if it is not nullptr [see label_dom_cache()], and otherwise in
  * \p ws for the call, if there are at most LDOM_MAX of them. A pair
  * \f$ ( j , i ) \f$ for which \p settled( j , i ) is true is not compared:
  * the caller knows that \f$ j \f$ neither removes nor trims \f$ i \f$
  * (e.g., because their predecessors did not either, and the same function
  * has been added to both). The caller compacts its lists by \p ws.keep.
  *
  * With \p slack \f$ \sigma > 0 \f$ a state \f$ i \f$ is also removed
  * when no state removes it as above and some \f$ j \f$ is not larger than
  * \f$ i \f$ plus \f$ \sigma \f$ (on its domain, or at its point), and
  * \f$ j \f$ is then protected: a protected state is only removed as
  * above, and the state that removes it or trims it is protected in turn,
  * as are the states that its trimming adds. Hence the states removed
  * within \f$ \sigma \f$ (counted in \p cnt.slack, the largest excess
  * over one of them of the state that removes it in \p cnt.excess) cost
  * at most
  * \f$ \sigma \f$ at the instant: a schedule through a removed state
  * \f$ i \f$ has the same completions from the state that removes it,
  * whose value is not larger, from it to the next one and so on, and in this
  * chain of states, each alive when it removes the one before, one step at
  * most is within \f$ \sigma \f$, every step after it being from a
  * protected state, until a state that is kept. With \p slack 0 nothing of
  * this is done. */

 template< class LabOf , class Gate , class Split , class Shrink ,
           class Settled = bool ( * )( std::size_t , std::size_t ) >
 void prune_states( Scratch & scr , std::vector< PQFun > & F ,
                    LabOf lab_of , Gate gate ,
                    Split split , Shrink shrink , PruneScratch & ws ,
                    std::vector< signed char > * gcache , Index NL ,
                    double domeps , double off2 , double slack ,
                    PruneCount & cnt ,
                    Settled settled = []( std::size_t , std::size_t ) {
                     return( false ); } ) {
  const bool trim = trim_domination();
  ws.keep.assign( F.size() , 1 );
  auto & keep = ws.keep;
  // the protected states, if a state may be removed within the slack
  const bool eps = ( slack > 0 );
  if( eps )
   ws.prot.assign( F.size() , 0 );
  // j removes or trims i: j is protected if i is
  const auto inherit = [ & ]( std::size_t j , std::size_t i ) {
   if( eps && ws.prot[ i ] )
    ws.prot[ j ] = 1;
   };
  ws.labs.clear();
  for( std::size_t i = 0 ; i < F.size() ; ++i )
   ws.labs.push_back( lab_of( i ) );
  std::sort( ws.labs.begin() , ws.labs.end() );
  ws.labs.erase( std::unique( ws.labs.begin() , ws.labs.end() ) ,
                 ws.labs.end() );
  const std::size_t K = ws.labs.size();
  const auto lab_id = [ & ]( Index lab ) {
   return( std::size_t( std::lower_bound( ws.labs.begin() , ws.labs.end() ,
                                          lab ) - ws.labs.begin() ) );
   };
  // the answers are cached for the whole run, by the codes of the labels,
  // if there are not too many labels, and otherwise for the call, by their
  // indices (if there are not too many of them either)
  const bool glob = ( gcache != nullptr ) && ( ! gcache->empty() );
  const bool cache = glob || ( K <= LDOM_MAX );
  if( ! glob )
   ws.ldom.assign( cache ? K * K : 0 , -1 );
  if( ws.members.size() < K )
   ws.members.resize( K );
  for( std::size_t k = 0 ; k < K ; ++k )
   ws.members[ k ].clear();
  ws.lid.resize( F.size() );
  for( std::size_t i = 0 ; i < F.size() ; ++i ) {
   ws.lid[ i ] = lab_id( lab_of( i ) );
   ws.members[ ws.lid[ i ] ].push_back( i );
   }
  // the ends of the domains, in parallel with F
  const std::size_t n0 = F.size();
  ws.dl.resize( n0 );
  ws.dr.resize( n0 );
  for( std::size_t i = 0 ; i < n0 ; ++i ) {
   ws.dl[ i ] = F[ i ].front().left;
   ws.dr[ i ] = F[ i ].back().right;
   }
  // the states of each group sorted by the left end of their domain, with
  // the running maximum of the right ends: those whose domain meets [ c , d
  // ] are among the ones from the first whose running maximum reaches c to
  // the last whose left end is not beyond d, since the domains only shrink
  // below; the states that the trimming appends to a group are seen apart
  ws.gofs.assign( K + 1 , 0 );
  for( std::size_t k = 0 ; k < K ; ++k )
   ws.gofs[ k + 1 ] = ws.gofs[ k ] + ws.members[ k ].size();
  ws.gidx.resize( n0 );
  ws.gleft.resize( n0 );
  ws.gpmax.resize( n0 );
  for( std::size_t k = 0 ; k < K ; ++k ) {
   const auto b = ws.gidx.begin() + ws.gofs[ k ];
   std::copy( ws.members[ k ].begin() , ws.members[ k ].end() , b );
   std::sort( b , ws.gidx.begin() + ws.gofs[ k + 1 ] ,
              [ & ]( std::size_t x , std::size_t y ) {
               return( ws.dl[ x ] < ws.dl[ y ] );
               } );
   double mx = - TUEDPINF;
   for( std::size_t p = ws.gofs[ k ] ; p < ws.gofs[ k + 1 ] ; ++p ) {
    ws.gleft[ p ] = ws.dl[ ws.gidx[ p ] ];
    ws.gpmax[ p ] = mx = std::max( mx , ws.dr[ ws.gidx[ p ] ] );
    }
   }
  // the removed states are skipped in the order of the groups: gnxt[ p ]
  // leads from the position p in gidx to the next one of a state that is
  // still kept, gpos is the position of each state
  ws.gnxt.resize( n0 + 1 );
  ws.gpos.resize( n0 );
  for( std::size_t p = 0 ; p <= n0 ; ++p )
   ws.gnxt[ p ] = p;
  for( std::size_t p = 0 ; p < n0 ; ++p )
   ws.gpos[ ws.gidx[ p ] ] = p;
  const auto gfind = [ & ]( std::size_t p ) {
   std::size_t r = p;
   while( ws.gnxt[ r ] != r )
    r = ws.gnxt[ r ];
   while( ws.gnxt[ p ] != r ) {
    const std::size_t nx = ws.gnxt[ p ];
    ws.gnxt[ p ] = r;
    p = nx;
    }
   return( r );
   };
  const auto kill = [ & ]( std::size_t x ) {
   keep[ x ] = 0;
   if( x < n0 )
    ws.gnxt[ ws.gpos[ x ] ] = ws.gpos[ x ] + 1;
   };
  // how the label of kj dominates that of ki [see label_dominance()]
  const auto kind = [ & ]( std::size_t kj , std::size_t ki ) -> int {
   if( ! cache )
    return( label_dominance( ws.labs[ kj ] , ws.labs[ ki ] ) );
   signed char & d = glob ? ( *gcache )[ std::size_t( ws.labs[ kj ] ) * NL +
                                         ws.labs[ ki ] ]
                          : ws.ldom[ kj * K + ki ];
   if( d < 0 )
    d = static_cast< signed char >(
                       label_dominance( ws.labs[ kj ] , ws.labs[ ki ] ) );
   return( d );
   };
  // the domination 2 counts only with a finite offset
  const bool with2 = ( off2 < TUEDPINF );
  const auto ldom = [ & ]( std::size_t kj , std::size_t ki ) {
   const int k = kind( kj , ki );
   return( ( k == 1 ) || ( with2 && ( k == 2 ) ) );
   };
  // the candidates are those whose label dominates: their offset is 0 save
  // where the domination 2 has one, positive or negative, which is only then
  // looked up pair by pair
  const bool shift = with2 && ( off2 != 0 );
  const auto off_of = [ & ]( std::size_t j , std::size_t i ) {
   return( ( shift && ( kind( ws.lid[ j ] , ws.lid[ i ] ) == 2 ) ) ? off2
                                                                   : 0.0 );
   };
  // the groups whose label dominates that of each group, listed once for
  // the call if there are not too many groups
  const bool dlist = ( K <= 1024 );
  if( dlist ) {
   ws.dofs.assign( K + 1 , 0 );
   ws.dk.clear();
   for( std::size_t ki = 0 ; ki < K ; ++ki ) {
    for( std::size_t kj = 0 ; kj < K ; ++kj )
     if( ldom( kj , ki ) )
      ws.dk.push_back( kj );
    ws.dofs[ ki + 1 ] = ws.dk.size();
    }
   }
  // whether the domain of j contains that of i, which is_dominated_by()
  // requires up to its tolerance
  const auto contains = [ & ]( std::size_t j , std::size_t i ) {
   return( ( ws.dl[ j ] <= ws.dl[ i ] + 1e-12 ) &&
           ( ws.dr[ j ] >= ws.dr[ i ] - 1e-12 ) );
   };
  for( std::size_t i = 0 ; i < F.size() ; ++i ) {
   if( ! keep[ i ] ) continue;
   // a domain narrower than the parts that the trimming below drops is a
   // point, at which the values of the states are totally ordered: the
   // test of is_dominated_by() piece by piece would see the rounding of
   // the pieces of two equal functions (which shift by the ramps and are
   // clamped to the bounds, and hence land as slivers of different bits at
   // the same bound), find each one smaller somewhere and keep them all
   const double ci = ws.dl[ i ] , di = ws.dr[ i ];
   const bool point = ( di - ci <= 1e-9 );
   const double xi = 0.5 * ( ci + di );
   const double fi = point ? eval( F[ i ] , xi ) : 0.0;
   // the candidates: the states there are now whose label dominates that
   // of i and whose domain meets that of i (which can only shrink in the
   // loop), then those that the trimming of i adds at the end of the list
   ws.cand.clear();
   const auto meets = [ & ]( std::size_t j ) {
    return( keep[ j ] && ( j != i ) && ( ws.dr[ j ] >= ci - 1e-9 ) &&
            ( ws.dl[ j ] <= di + 1e-9 ) );
    };
   const auto collect = [ & ]( std::size_t k ) {
    const auto lb = ws.gleft.begin() , pb = ws.gpmax.begin();
    const std::size_t e = std::upper_bound( lb + ws.gofs[ k ] ,
                                            lb + ws.gofs[ k + 1 ] ,
                                            di + 1e-9 ) - lb;
    for( std::size_t p = gfind( std::lower_bound( pb + ws.gofs[ k ] ,
                                                  pb + e , ci - 1e-9 ) -
                                pb ) ;
         p < e ; p = gfind( p + 1 ) )
     if( meets( ws.gidx[ p ] ) )
      ws.cand.push_back( ws.gidx[ p ] );
    const auto & mk = ws.members[ k ];
    for( std::size_t q = ws.gofs[ k + 1 ] - ws.gofs[ k ] ; q < mk.size() ;
         ++q )
     if( meets( mk[ q ] ) )
      ws.cand.push_back( mk[ q ] );
    };
   if( dlist )
    for( std::size_t q = ws.dofs[ ws.lid[ i ] ] ;
         q < ws.dofs[ ws.lid[ i ] + 1 ] ; ++q )
     collect( ws.dk[ q ] );
   else
    for( std::size_t k = 0 ; k < K ; ++k )
     if( ldom( k , ws.lid[ i ] ) )
      collect( k );
   // first, whether a candidate removes i before any trimming, which does
   // not depend on their order; only those whose domain contains that of i
   // can. This is all the domination does without trimming
   if( ! point ) {
    // the first j that removes i within the slack, if none removes it
    std::size_t se = n0 + F.size();
    for( const std::size_t j : ws.cand ) {
     if( ( ! contains( j , i ) ) || ( ! gate( j , i ) ) || settled( j , i ) )
      continue;
     ++cnt.pairs;
     if( is_dominated_by( F[ i ] , F[ j ] , domeps - off_of( j , i ) ) ) {
      inherit( j , i );
      kill( i );
      ++cnt.dominated;
      break;
      }
     if( eps && ( se == n0 + F.size() ) && ( ! ws.prot[ i ] ) &&
         is_dominated_by( F[ i ] , F[ j ] ,
                          domeps + slack - off_of( j , i ) ) )
      se = j;
     }
    if( keep[ i ] && ( se < n0 + F.size() ) ) {
     ws.prot[ se ] = 1;
     add_excess( cnt , max_excess( F[ i ] , F[ se ] ) + off_of( se , i ) -
                       domeps , slack );
     kill( i );
     ++cnt.dominated;
     ++cnt.slack;
     }
    if( ( ! keep[ i ] ) || ( ! trim ) )
     continue;
    }
   // then the candidates in increasing order trim i, and remove it if what
   // is left of i is dominated; a candidate of the list has already been
   // compared with i as long as i is not trimmed
   std::sort( ws.cand.begin() , ws.cand.end() );
   const std::size_t n_old = F.size();
   bool cut = false;
   for( std::size_t c = 0 ; ; ++c ) {
    std::size_t j;
    if( c < ws.cand.size() )
     j = ws.cand[ c ];
    else {
     j = n_old + ( c - ws.cand.size() );
     if( j >= F.size() )
      break;
     if( ! ldom( ws.lid[ j ] , ws.lid[ i ] ) )
      continue;
     }
    if( j == i ) continue;
    if( ! keep[ j ] ) continue;
    if( ( ! gate( j , i ) ) || settled( j , i ) )
     continue;
    ++cnt.pairs;
    const double off = off_of( j , i );
    if( point ) {
     if( is_dominated_by( F[ i ] , F[ j ] , domeps - off ) ||
         ( eval( F[ j ] , xi ) + off <= fi ) ) {
      inherit( j , i );
      kill( i );
      ++cnt.dominated;
      break;
      }
     if( eps && ( ! ws.prot[ i ] ) &&
         ( is_dominated_by( F[ i ] , F[ j ] , domeps + slack - off ) ||
           ( eval( F[ j ] , xi ) + off <= fi + slack ) ) ) {
      ws.prot[ j ] = 1;
      add_excess( cnt , eval( F[ j ] , xi ) + off - fi , slack );
      kill( i );
      ++cnt.dominated;
      ++cnt.slack;
      break;
      }
     continue;
     }
    if( ( cut || ( j >= n_old ) ) && contains( j , i ) ) {
     if( is_dominated_by( F[ i ] , F[ j ] , domeps - off ) ) {
      inherit( j , i );
      kill( i );
      ++cnt.dominated;
      break;
      }
     if( eps && ( ! ws.prot[ i ] ) &&
         is_dominated_by( F[ i ] , F[ j ] , domeps + slack - off ) ) {
      ws.prot[ j ] = 1;
      add_excess( cnt , max_excess( F[ i ] , F[ j ] ) + off - domeps ,
                  slack );
      kill( i );
      ++cnt.dominated;
      ++cnt.slack;
      break;
      }
     }
    if( ! trim )
     continue;
    // the part of the domain of i where j is not larger
    const double li = ws.dl[ i ] , ri = ws.dr[ i ];
    const double oa = std::max( li , ws.dl[ j ] );
    const double ob = std::min( ri , ws.dr[ j ] );
    if( ob - oa <= 1e-9 )
     continue;
    // none if the minimum of j on the overlap exceeds the values of i at
    // its ends, the larger of which is the maximum of i there (i is convex)
    const double mi = std::max( eval( F[ i ] , oa ) , eval( F[ i ] , ob ) );
    if( min_over( F[ j ] , oa , ob ).first + off >
        mi + 1e-9 * std::max( 1.0 , std::abs( mi ) ) )
     continue;
    not_larger( F[ i ] , F[ j ] , oa , ob , ws.cover , off );
    if( ws.cover.empty() )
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
    ws.rest.clear();
    double from = li;
    for( const auto & iv : ws.cover ) {
     if( iv.first > from + narrow( from , iv.first ) )
      ws.rest.emplace_back( from , iv.first );
     from = std::max( from , iv.second );
     }
    if( ri > from + narrow( from , ri ) )
     ws.rest.emplace_back( from , ri );
    inherit( j , i );
    if( ws.rest.empty() ) {       // dominated on the whole domain
     kill( i );
     ++cnt.dominated;
     break;
     }
    ++cnt.trimmed;
    for( std::size_t k = 1 ; k < ws.rest.size() ; ++k ) {
     PQFun Fr = pool_take( scr );
     Fr = F[ i ];
     clamp_domain( Fr , ws.rest[ k ].first , ws.rest[ k ].second );
     if( Fr.empty() ) {
      pool_give( scr , Fr );
      continue;
      }
     const auto vp = min_over( Fr , ws.rest[ k ].first ,
                               ws.rest[ k ].second );
     ws.dl.push_back( Fr.front().left );
     ws.dr.push_back( Fr.back().right );
     F.push_back( std::move( Fr ) );
     split( i , vp );
     keep.push_back( 1 );
     if( eps )
      ws.prot.push_back( ws.prot[ i ] );
     ws.lid.push_back( ws.lid[ i ] );
     ws.members[ ws.lid[ i ] ].push_back( F.size() - 1 );
     ++cnt.split;
     }
    clamp_domain( F[ i ] , ws.rest[ 0 ].first , ws.rest[ 0 ].second );
    if( F[ i ].empty() ) {
     kill( i );
     break;
     }
    ws.dl[ i ] = F[ i ].front().left;
    ws.dr[ i ] = F[ i ].back().right;
    cut = true;
    shrink( i , min_over( F[ i ] , ws.rest[ 0 ].first ,
                          ws.rest[ 0 ].second ) );
    }
   }
  }

/*--------------------------------------------------------------------------*/
 /// the most pieces of a function of build_ramp_ctg()
 static constexpr std::size_t WCTG_PIECES = 64;

 /// a convex piecewise linear minorant of a convex PQFun, in place
 /** Replaces \p H with the maximum of its tangents at WCTG_PIECES + 1
  * points evenly spaced on its domain, which is convex and not larger than
  * \p H; the slope at a breakpoint is that of the piece on its right (on
  * its left at the right end of the domain). */
 static void tangent_minorant( PQFun & H );

 /// a convex majorant within \p tol of a convex PQFun, in place
 /** Replaces each longest run of two or more consecutive pieces of \p F
  * whose chord, the segment between the values of \p F at the ends of the
  * run, exceeds \p F by at most \p tol on the run with that chord, the
  * runs being taken greedily from the left; the result is convex,
  * continuous, not smaller than \p F and not larger than \p F + \p tol
  * on the same domain. Returns the number of pieces removed, 0 if \p F has
  * fewer than three or \p tol is not positive. */
 static std::size_t chord_majorant( PQFun & F , double tol );

 /// the cost-to-go of a relaxation that keeps the ramps
 /** Computes f_wctg and f_wctg_off, the cost-to-go of the relaxation of the
  * problem of the file comment that drops the minimum up and down times
  * and keeps the commitment, its start-up and shut-down costs, its fixings
  * and the ramps. Let
  * \f[
  *   h^{in}_s( p ) = f_s( p ) + c^{qd}_s + \min\{ 0 , \underline{c}^{mv}_s
  *     \} + g_s\bigl( p , \min\{ p - P^{mn}_s , P^{mx}_s - p , \bar{B}_s
  *     \} \bigr) \, , \quad \bar{B}_s = ( \Delta^+_s + \Delta^-_s ) / 2 \, ,
  * \f]
  * on \f$ [ P^{mn}_s , P^{mx}_s ] \f$, with \f$ c^{qd}_s \f$ the reactive
  * increment of being on [see fill_reactive_delta()] and
  * \f$ \underline{c}^{mv}_s \f$ min_move_cost(). It is not larger than the
  * cost of the instant \f$ s \f$ inside an on-run with power \f$ p \f$, the
  * cost of the move included, since the two ramp terms of the band (3) sum
  * to \f$ \Delta^+_s + \Delta^-_s \f$ and \f$ g_s \f$ is not increasing in
  * the band. Likewise, \f$ h^{su}_s( p ) = f_s( p ) + c^{qd}_s + g_s( p ,
  * \min\{ p - P^{mn}_s , P^{su}_s - p \} ) \f$ on \f$ [ P^{mn}_s , \min\{
  * P^{mx}_s , P^{su}_s \} ] \f$ is the cost of the first instant of an
  * on-run started at \f$ s \f$. Backwards from \f$ W^{on}_{T-1} \equiv 0
  * \f$ on \f$ [ P^{mn}_{T-1} , P^{mx}_{T-1} ] \f$ and \f$ W^{off}_{T-1} = 0
  * \f$, with \f$ s = t + 1 \f$,
  * \f{align*}{
  *   W^{off}_t( l ) &= \min\Bigl\{ \, W^{off}_s( \min\{ l + 1 , L_r - 1
  *     \} ) \, , \; c^{su}_s + \kappa_{s(\tau^- + l)} + \min_q \bigl(
  *     h^{su}_s( q ) + W^{on}_s( q ) \bigr) \, \Bigr\} \, , \\
  *   A_t( p ) &= \min\bigl\{ \, h^{in}_s( q ) + W^{on}_s( q ) \, : \,
  *     p - \Delta^-_s \leq q \leq p + \Delta^+_s \, \bigr\} \, , \\
  *   W^{on}_t &= \mbox{the lower convex envelope of } \min\bigl\{ A_t( p )
  *     \, , \; c^{sd}_s + W^{off}_k \mbox{ if } p \leq P^{sd}_s \bigr\}
  * \f}
  * with \f$ k = \min\{ t + \tau^- , T - 1 \} \f$ [see down_end()]: a unit
  * that shuts down at \f$ s \f$ stays off, at no cost, at
  * \f$ s , \ldots , k \f$, and \f$ W^{off}_k \f$ bounds what follows (the
  * term is absent if one of these instants is fixed on),
  * on \f$ [ P^{mn}_t , P^{mx}_t ] \f$, where the terms that the fixings
  * forbid are \f$ + \infty \f$, and so are \f$ W^{on}_t \f$ and
  * \f$ W^{off}_t \f$ if the commitment is fixed off, or on, at \f$ t \f$ (or
  * if the unit cannot be on at \f$ t \f$). By induction on \f$ t \f$,
  * \f$ W^{on}_t( p ) \f$ is not larger than the cost of the instants after
  * \f$ t \f$ of any schedule that is on at \f$ t \f$ with power \f$ p \f$,
  * and \f$ W^{off}_t( l ) \f$ than that of any schedule that is off at
  * \f$ t \f$ since \f$ \tau^- + l \f$ instants (and since fewer, for
  * \f$ L_r = 1 \f$, see below): the minima cover all the steps out of
  * \f$ t \f$ but for the minimum up time and the minimum down time of a
  * unit off at \f$ t \f$, and the envelope is not larger than the minimum.
  * Each \f$ W^{on}_t \f$ is convex, \f$ A_t \f$ being the sliding minimum
  * of a convex function [see sliding_min()], and the recursion costs one
  * sliding minimum per instant.
  *
  * If \p intervals is positive, \f$ A_t \f$ is replaced at each \f$ s \f$
  * at which a reserve is rewarded by a function that keeps the ramp terms of
  * the band. With \f$ B( d ) = \min\{ \Delta^+_s - d , \Delta^-_s + d \} \f$
  * and \f$ [ P^{mn}_t , P^{mx}_t ] \f$ split into \p intervals equal
  * intervals \f$ [ q_i , q_{i+1} ] \f$, let
  * \f[
  *   c_i = \min_p \Bigl( f_s( p ) + c^{qd}_s + \min\{ 0 ,
  *     \underline{c}^{mv}_s \} + W^{on}_s( p ) + g_s\bigl( p , \min\{ p -
  *     P^{mn}_s , P^{mx}_s - p , B_i( p ) \} \bigr) \Bigr) \, , \quad
  *   B_i( p ) = \max_{ q_i \leq q \leq q_{i+1} } B( p - q ) \, ,
  * \f]
  * over \f$ p \in [ q_i - \Delta^-_s , q_{i+1} + \Delta^+_s ] \f$. As
  * \f$ g_s \f$ is not increasing in the band, \f$ c_i \f$ is not larger
  * than the least cost of the instant \f$ s \f$ inside an on-run with
  * power \f$ p \f$ after the power \f$ q \f$ at \f$ t \f$, the band (3)
  * with its ramp terms, plus \f$ W^{on}_s( p ) \f$, for any \f$ q \in
  * [ q_i , q_{i+1} ] \f$; hence the lower convex envelope of the step
  * function equal to \f$ c_i \f$ on \f$ [ q_i , q_{i+1} ] \f$ may take
  * the place of \f$ A_t \f$, and it costs \f$ O( \mbox{intervals} ) \f$
  * minimisations per instant. Finally, a
  * \f$ W^{on}_t \f$ with more than WCTG_PIECES pieces is replaced by the
  * minorant of tangent_minorant(). The rounding of the values is bounded by
  * f_wctg_eps, a multiple of the machine epsilon times the sum, over the
  * instants, of the terms that the recursion combines there [see
  * coef_mag()]: the coefficients of the functions of the instant, not
  * their values, which may be much smaller than the terms whose rounding
  * they carry.
  *
  * If \p labels, the same recursion is done for each instant \f$ t \f$ and
  * label, i.e., with the rules of the labels of a derived unit [see the
  * labels of the states below], and it fills f_lwctg, f_lwctg_off and
  * f_lwctg_eps instead. With \f$ W^{on}_t( \ell ) \f$ the cost-to-go of a
  * unit on at \f$ t \f$ with the on-label \f$ \ell \f$ and \f$ W^{off}_t(
  * e ) \f$ that of a unit off at \f$ t \f$ with the off-label \f$ e \f$
  * entering \f$ t \f$, and \f$ e' \f$ = idle_label( \f$ t , e , 1 \f$ ),
  * \f{align*}{
  *   W^{off}_t( e ) &= \min\Bigl\{ \, W^{off}_s( e' ) \, , \; c^{su}_s +
  *     \min_{ ( \ell' , [ a , b ] ) } \min_{ q \in [ a , b ] } \bigl(
  *     h^{su}_s( q ) + W^{on}_s( \ell' )( q ) \bigr) \, \Bigr\} \, , \\
  *   A^m_t( p ) &= \min\bigl\{ \, h^{in}_s( q ) - \min\{ 0 ,
  *     \underline{c}^{mv}_s \} + c_m + W^{on}_s( \ell_m )( q ) \, : \, p -
  *     \omega^-_m \leq q \leq p + \omega^+_m \, , \; q \in [ p^{lo}_m ,
  *     p^{hi}_m ] \, \bigr\} \, , \\
  *   W^{on}_t( \ell ) &= \mbox{the lower convex envelope of } \min\bigl\{
  *     \, \min_m A^m_t( p ) \, , \; c^{sd}_s + W^{off}_k( e^k_\ell )
  *     \mbox{ if } p \leq P^{sd}_s \, \bigr\} \, ,
  * \f}
  * where the first minimum is over the labels and ranges of start_labels()
  * at \f$ s \f$ out of \f$ e' \f$, \f$ m \f$ runs over the moves of
  * on_moves() out of \f$ \ell \f$ into \f$ s \f$, with landing label
  * \f$ \ell_m \f$, window \f$ [ -\omega^-_m , \omega^+_m ] \f$, range
  * \f$ [ p^{lo}_m , p^{hi}_m ] \f$ and cost \f$ c_m \f$, and \f$ e_\ell
  * \f$ = shut_label( \f$ t , \ell \f$ ), \f$ e^k_\ell \f$ = idle_label(
  * \f$ s , e_\ell , k - s \f$ ) its label after the minimum down time,
  * the terms with NO_LABEL being absent. As each \f$ A^m_t \f$ is not
  * larger than the cost of the continuations by the move \f$ m \f$, and
  * the envelope than their
  * minimum, \f$ W^{on}_t( \ell )( p ) \f$ is not larger than the cost of
  * the instants after \f$ t \f$ of any schedule that the rules allow from
  * the on-state \f$ ( t , \ell , p ) \f$, and likewise for \f$ W^{off} \f$;
  * since every window is within the ramps of the step and every cost is at
  * least \f$ \min\{ 0 , \underline{c}^{mv}_s \} \f$, it is also not
  * smaller than \f$ W^{on}_t \f$ but where the envelope of the moves
  * takes the minorant of their tangents (with more than one move). With
  * intervals, the ramp terms of the band of the reserves are those of
  * \f$ A_t \f$ above for each move, over the window of the ramps. Only the
  * labels that the moves, the shut-downs, the idle instants and the restarts
  * reach from the initial state are computed, regardless of the power.
  *
  * The recursion stops at the instant \p t0, i.e., \f$ W_t \f$ is computed
  * for \f$ t \geq t_0 \f$ only (with the same values, those of an instant
  * depending only on the instants after it), the others being left empty:
  * it is for a caller that reads it from \p t0 on.
  *
  * Without \p layers every start-up pays the least tier,
  * \f$ \kappa_{s(\tau^-)} \f$ in place of \f$ \kappa_{s(\tau^- + l)} \f$,
  * i.e., \f$ L_r = 1 \f$: then \f$ W^{off}_t \f$ also bounds an off run
  * that began at \f$ t \f$. With \p layers \f$ W^{on}_t \f$ is larger,
  * while \f$ W^{off}_t \f$ bounds only the off runs of at least
  * \f$ \tau^- \f$ instants, which is what both dynamic programs read
  * (ThermalUnitDPSolver at the end of the minimum down time of its off
  * nodes).
  *
  * If \p mu is not nullptr (and not \p labels), the rows of LagMu are
  * moved into the cost of the steps from on to on with the multipliers
  * \p mu: the instant \f$ s \f$ takes \f$ b_s + \mu^u_s - \mu^d_s \f$,
  * the reserve costs plus \f$ \mu^u_s + \mu^d_s \f$ and the constant
  * \f$ - \mu^u_s \Delta^+_s - \mu^d_s \Delta^-_s \f$, the tent (or the
  * intervals) and the window of the ramps staying as constraints, and
  * \f$ ( \mu^d_s - \mu^u_s ) p \f$ is added to \f$ A_t \f$; the
  * start-ups and the shut-downs have no row. On the points of the step the
  * rows are not positive and imply the tent and the window, hence the step
  * is still not larger than the cost, and \f$ W^{on}_t \f$, \f$ W^{off}_t
  * \f$ bound the cost-to-go as above for every \f$ \mu \geq 0 \f$. The
  * result goes into f_wmu, f_wmu_off and f_wmu_eps, the rounding of the
  * terms in \f$ \mu \f$ included, and f_wctg is left as it is. */
 void build_ramp_ctg( int intervals , bool labels = false , Index t0 = 0 ,
                      bool layers = false , const LagMu * mu = nullptr );

 /// \f$ W^{on}_t( \ell ) \f$ of build_ramp_ctg() with the labels, empty
 /// if \p lab is not reachable at \p t [see f_lwctg]; only if it has been
 /// computed, i.e., f_lwidx is not empty
 const PQFun & label_ctg( Index t , Index lab ) const {
  static const PQFun none;
  const Index k = f_lwidx[ std::size_t( t ) * f_lwnl + lab ];
  return( k == NO_LABEL ? none : f_lwctg[ k ] );
  }

 /// the last instant of the minimum down time of a shut-down at t + 1
 /** The instant \f$ k = \min\{ t + \tau^- , T - 1 \} \f$ (with
  * \f$ \tau^- \f$ taken at least 1) up to which a unit that shuts down at
  * \f$ t + 1 \f$ stays off, or \f$ T \f$ if \p can_off( \f$ r \f$ ) is
  * false at an instant \f$ r \f$ of \f$ [ t + 1 , k ] \f$ [see
  * build_ramp_ctg()]. */
 template< class CanOff >
 Index down_end( Index t , const CanOff & can_off ) const {
  const Index n = time_horizon;
  const Index k = std::min( t + std::max( min_down_time , Index( 1 ) ) ,
                            n - 1 );
  for( Index r = t + 1 ; r <= k ; ++r )
   if( ! can_off( r ) )
    return( n );
  return( k );
  }

 /// the part of build_ramp_ctg() with the labels [see its comment]
 template< class CanOn , class CanOff , class Rew , class Cost , class Sum ,
           class Tent >
 void build_label_ctg( int intervals , const CanOn & can_on ,
                       const CanOff & can_off , const Rew & rewarded ,
                       const Cost & cost , const Sum & sum ,
                       const Tent & tent_step , Index t0 , bool layers );

/*--------------------------------------------------------------------------*/
/*------------------------- THE LABELS OF THE STATES -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name The labels of the states
 *
 * Each state of a DP of a ThermalUnitBlock carries a label, i.e., a small
 * integer recording the extra history that a derived unit needs to enforce
 * its own temporal constraints, on top of what the DP itself records (the
 * run length of an on-state, or the instant the current run started at). A
 * thermal unit needs none, and all its states have label 0; a nuclear unit
 * labels its states by its mode, by how long it is still locked out from
 * modulating, by the band of its output and by the counters of the day
 * [see NuclearUnitRules]. Each DP is the same for every unit: it only
 * asks the methods below which labels exist, which moves leave an
 * on-state, how a label evolves across the off-states and which label is
 * at least as good as another one. Every move is a sliding minimum over its
 * own window, so the value functions stay convex piecewise quadratic, and
 * the states with different labels are never merged: each keeps its own
 * function, and the domination pruning discards the redundant ones.
 *
 * The label of an on-state at \f$ t \f$ is the one after the decision
 * taken at \f$ t \f$, i.e., the one entering \f$ t + 1 \f$; the same holds
 * for the label of an off-state.
 *  @{ */

 /// true if the unit has rules on top of those of a thermal unit
 /** True if the methods below are those of a derived unit, i.e., if the
  * states carry labels and the moves out of them are not only the single
  * move of a thermal unit; ThermalUnitDPSolver then prices its on-runs by
  * the labelled economic dispatch [see ThermalUnitDPSolver]. The default
  * false is that of a thermal unit. */
 virtual bool has_labels( void ) const { return( false ); }

 /// the label that forbids a shut-down or a restart
 /** Returned by shut_label() when the unit cannot shut down after being on
  * with that label (e.g., in the middle of a modulation), and by
  * start_label() when it cannot restart with that off-label (e.g., when the
  * start-ups of the day are exhausted). */
 static constexpr Index NO_LABEL = Index( -1 );

 /// number of distinct labels of the on-states
 virtual Index on_labels( void ) const { return( 1 ); }

 /// number of distinct labels of the off-states
 virtual Index off_labels( void ) const { return( 1 ); }

 /// label of the state entering the time instant 0
 /** It is the label of the (on- or off-) state of the unit at the end of
  * the instant -1, the initial condition. */
 virtual Index init_label( void ) const { return( 0 ); }

 /// the moves out of an on-state with label \p lab at \p t - 1
 /** Appends to \p mv the moves the unit can take from an on-state with
  * label \p lab at \p t - 1 to an on-state at \p t (for \p t == 0 the
  * predecessor is the initial state, whose label is init_label()). The
  * default is the single move of a thermal unit, whose window is the ramp
  * \f$ [ -\Delta^-_t , \Delta^+_t ] \f$ of the step. */
 virtual void on_moves( Index t , Index lab ,
                        std::vector< OnMove > & mv ) const;

 /// label of the off-state of a unit shutting down after being on at \p t
 /** \p lab is the label of the on-state at \p t, the result the label of
  * the off-state at \p t + 1, or NO_LABEL if the shut-down is forbidden. */
 virtual Index shut_label( Index t , Index lab ) const { return( 0 ); }

 /// label of an off-state after \p k idle instants
 /** \p e is the label of the off-state entering \p t, the result the label
  * after the \p k idle instants \p t , ... , \p t + \p k - 1, i.e., the
  * one entering \p t + \p k. */
 virtual Index idle_label( Index t , Index e , Index k ) const {
  return( 0 );
  }

 /// label of the on-state of a unit restarting at \p t
 /** \p e is the label of the off-state entering \p t; NO_LABEL if the
  * restart is forbidden. */
 virtual Index start_label( Index t , Index e ) const { return( 0 ); }

/*--------------------------------------------------------------------------*/
 /// the labels of the on-states of a unit restarting at \p t
 /** Fills \p ls with the on-states that a unit restarting at \p t out of the
  * off-state with label \p e may land in: each entry is a label and the
  * range of the landing power that goes with it, and the ranges of two
  * entries only meet at their endpoints. The default is the single label of
  * start_label() over the whole range, which is what a unit whose rules do
  * not depend on the power it restarts at needs; a rule that does, such as
  * one whose labels say in which band of its range the output is, returns
  * one entry per band. */

 virtual void start_labels( Index t , Index e ,
                            std::vector< std::pair< Index ,
                                     std::pair< double , double > > > & ls )
  const {
  ls.clear();
  const Index lab = start_label( t , e );
  if( lab != NO_LABEL )
   ls.push_back( { lab , { - TUEDPINF , TUEDPINF } } );
  }

 /// true if label \p a is at least as good as label \p b for the future,
 /// i.e., if label_dominance( \p a , \p b ) is 1
 /** An on-state with label \p a can then take at least all the moves, the
  * start-ups after a shut-down and the shut-downs an on-state with label
  * \p b can, now and later, landing in labels that are again at least as
  * good, which is what allows the former to prune the latter when its value
  * function is pointwise not larger [see ThermalUnitExtDPSolver]. */
 bool label_dominates( Index a , Index b ) const {
  return( label_dominance( a , b ) == 1 );
  }

 /// how label \p a dominates label \p b: 0 not, 1 as label_dominates(),
 /// 2 up to the offset label_offset()
 /** 1 if label_dominates( a , b ), and 2 if an on-state with label \p a at
  * \f$ t \f$ does what one with label \p b does at the price of an extra
  * cost of label_offset( \f$ t \f$ ) at most, so that it prunes it where its
  * value function plus that offset is not larger [see prune_states()];
  * 0 otherwise. The default, with no labels, is 1. */
 virtual int label_dominance( Index a , Index b ) const { return( 1 ); }

 /// the offset of the domination 2 of label_dominance() among the states
 /// of the instant \p t, i.e., for the moves into \p t + 1
 virtual double label_offset( Index t ) const { return( 0 ); }

 /// true if the domination may also trim the domain of a state
 /** If true, an on-state loses the part of its domain where another one,
  * whose label and run-length allow it to prune it, is not larger (the
  * domination argument being pointwise in the power), which may split it
  * into two states. This matters when the domains of the value functions
  * are narrow and shifted with respect to each other, e.g., with moves at
  * the full ramp; for a thermal unit, whose value functions span the whole
  * reachable range, it is false unless the Solver says otherwise [see
  * ThermalUnitExtDPSolver::intTrimDomination]. */
 virtual bool trim_domination( void ) const { return( false ); }

 /// a lower bound on the cost of the moves into instant \p t
 /** Not larger than the cost of any move out of any label into \p t; the
  * bounding of the states of ThermalUnitExtDPSolver adds it when it is
  * negative. The default 0 is right for the moves of a thermal unit, whose
  * cost is 0, and for any derived unit whose moves cost at least 0. */
 virtual double min_move_cost( Index t ) const { return( 0 ); }

 /// true if an on-state with label \p lab at \p t can keep its output
 /** True if a unit in an on-state with label \p lab at \p t can stay on at
  * the same output at all the instants after \p t, as far as its rules go
  * (the bounds of the output, the commitment fixed off and the costs are
  * checked by the DP): the bounding of ThermalUnitExtDPSolver takes the cost
  * of this schedule as an upper bound of the optimal value. The default is
  * true, the window of the single move of a thermal unit containing 0. */
 virtual bool can_hold( Index t , Index lab ) const { return( true ); }

 /// the constant cost of the move with tag \p tag into instant \p t
 /** The cost that on_moves() gives, at the current data, to the move with
  * tag \p tag into \p t: the bounding uses it to price the schedule of the
  * previous run with the current costs [see ThermalUnitExtDPSolver]. The
  * default 0 is that of the single move of a thermal unit. */
 virtual double tag_cost( Index t , int tag ) const { return( 0 ); }

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 // ---- data loaded from the ThermalUnitBlock --------------------------- //

 Index time_horizon;          ///< time horizon
 double f_dom_eps = 0;        ///< dblDomEps
 double f_dom_acc = 0;        ///< dblDomAcc
 double f_rel_acc = 1e-6;     ///< dblRelAcc [see dblDomAcc]
 double f_abs_acc = Inf< double >();    ///< dblAbsAcc [see dblDomAcc]
 double f_up_cut = Inf< double >();     ///< dblUpCutOff
 /// the upper end of the estimate for the next compute(), +INF if none
 /// [see set_value_estimate()]
 double f_est_up = Inf< double >();
 long f_num_est_limits{ 0 };   ///< [see get_num_estimate_limits()]
 long f_num_est_retries{ 0 };  ///< [see get_num_estimate_retries()]
 int f_log_verb = 0;          ///< intLogVerb

 /// true if the counters of the run go in the log [see intLogVerb]
 [[nodiscard]] bool logging( void ) const {
  return( f_log && ( f_log_verb > 0 ) );
  }

 /// the error that the domination may make [see dblDomEps, dblDomAcc]
 double dom_eps( void ) const {
  if( f_dom_acc <= 0 )
   return( f_dom_eps );
  const double v = f_raw_value < TUEDPINF ? std::abs( f_raw_value ) : 0.0;
  double acc = std::max( f_rel_acc , 0.0 ) * std::max( v , 1.0 );
  if( std::isfinite( f_abs_acc ) )
   acc = std::max( acc , f_abs_acc );
  return( std::max( f_dom_eps , f_dom_acc * acc ) );
  }

 /// the error that the domination may make at each instant [see dblDomEps]
 double dom_slack( void ) const {
  const double eps = dom_eps();
  return( ( eps > 0 ) && ( time_horizon > 0 ) ? eps / time_horizon : 0.0 );
  }
 int init_up_down_time;       ///< initial up/down time (can be < 0)
 Index min_up_time;           ///< minimum up time
 Index min_down_time;         ///< minimum down time
 double initial_power;        ///< initial power
 Index t_init;                ///< first instant in which commitment is free

 std::vector< double > startup_costs;
 std::vector< double > shutdown_costs;   ///< empty if shutting down is free

 /// the cost of the tier of a start-up by the duration of its off run
 /** Entry \f$ l \f$ is \f$ \kappa_{s(\tau^- + l)} \f$ [see
  * ThermalUnitBlock], the last one that of any longer run too, i.e., of the
  * cold start \f$ L_S \f$, with \f$ \tau^- \f$ the minimum down time
  * (at least 1), or that of the longest off run of a start-up within the
  * horizon, \f$ T - 1 + \max\{ - \tau_0 , 0 \} \f$, if this is shorter.
  * If the unit is off since \f$ - \tau_0 \geq L_S > T \f$ instants, the
  * off run before the horizon is cold at every start-up and those within
  * it last at most \f$ T - 1 \f$ instants, so that the entries stop at
  * \f$ T - 1 \f$, followed by the one of the cold start. The trailing
  * entries equal to the last one are dropped (all of them but one with a
  * single tier); empty if the unit has no tiers. Its size \f$ L_r \f$ is
  * the number of off layers of ThermalUnitExtDPSolver. */
 std::vector< double > su_layer_cost;
 std::vector< double > delta_ramp_up;
 std::vector< double > delta_ramp_down;
 // whether the Block actually defines ramp limits (as opposed to defaulting
 // them to the largest of InitialPower and MaxPower, see
 // load_common_parameters()); the shut-down at 0 of a unit on before
 // the horizon is allowed iff InitialPower <= ShutDownLimit[ 0 ], whatever
 // the ramps, in both solvers as in every formulation
 bool has_ramp_up{ false };
 bool has_ramp_down{ false };
 std::vector< double > min_power;
 std::vector< double > max_power;
 std::vector< double > bound_on;
 std::vector< double > bound_down;

 std::vector< double > quad_term;
 std::vector< double > linear_term;
 std::vector< double > const_term;

 // -- reactive power --------------------------------------------------- //
 std::vector< double > reactive_linear_term;
 std::vector< double > reactive_min;
 std::vector< double > reactive_max;
 std::vector< double > reactive_min_on;
 std::vector< double > reactive_max_on;
 std::vector< double > reactive_delta;  ///< see fill_reactive_delta()

 // -- spinning reserve ------------------------------------------------- //
 // participation factors (caps in pr<=rho_p*p, sr<=rho_s*p) and objective
 // cost coefficients on the reserve variables; each empty if the
 // corresponding reserve is absent. The cost may be a Lagrangian price
 // (possibly negative, i.e. a reward), kept separate from the rho cap.
 std::vector< double > primary_rho;
 std::vector< double > secondary_rho;
 std::vector< double > primary_reserve_cost;
 std::vector< double > secondary_reserve_cost;

 // -- design (investment) --------------------------------------------- //
 bool   has_design{ false };  ///< true iff the unit has an investment cost
 double design_cost{ 0 };     ///< design variable objective coefficient
 /// the value of the best schedule last given to design_value()
 double f_raw_value{ TUEDPINF };
 bool   design_on{ false };   ///< the design decision computed by run_DP()

 // -- fixed Variable handling ----------------------------------------- //
 // the commitment (and design) Variable can be fixed, which run_DP() honors
 // by killing the ON states of the instants fixed OFF and the OFF states of
 // the instants fixed ON (see load_fixings()); this may make the problem
 // infeasible.
 std::vector< Index > nxt_off;  ///< first instant >= t fixed OFF (T if none)
 std::vector< Index > nxt_on;   ///< first instant >= t fixed ON (T if none)
 bool f_has_fixings{ false };   ///< true iff some commitment is fixed
 bool fixed_to_max{ false };    ///< "FixToMaximum" of the unit is positive
 bool f_must_build{ false };    ///< commitment fixed ON, or design fixed to 1
 bool f_no_build{ false };      ///< the design variable is fixed to 0
 /// the commitment fixed in the Block at the last load_fixings(), -1 at an
 /// instant where it is free and the value it is fixed to otherwise, the
 /// instants that only the rules of a derived unit or FixToMaximum force
 /// being free there; the same for the design variable in f_fix_design
 std::vector< signed char > f_fix_u;
 signed char f_fix_design{ -1 };  ///< [see f_fix_u]

 double eps{ 1e-10 };         ///< numerical tolerance

 /// the reserve terms of the instants with no on predecessor [see
 /// build_reserve_discounts()], and whether a reserve cost is negative
 std::vector< PQFun > eff_disc;
 std::vector< PQFun > eff_disc_su;  ///< the start-up variant of eff_disc
 bool f_rewarded{ false };

 /// the number of times the data have been loaded [see
 /// load_common_parameters()], which tells the caches of what depends on
 /// them, the labels included, whether they are still valid
 unsigned long f_load_epoch{ 0 };

 // -- the cost-to-go of build_ramp_ctg() ------------------------------- //
 /// \f$ W_t \f$ for each instant t (empty vector if not computed, empty
 /// PQFun if the relaxation has no completion at t)
 std::vector< PQFun > f_wctg;
 std::vector< double > f_wctg_off;  ///< the cost-to-go of an instant off
 /// bound on the rounding of the \f$ W_t \f$ [see build_ramp_ctg()]
 double f_wctg_eps{ 0 };

 /// the cost-to-go of build_ramp_ctg() with the multipliers of a LagMu,
 /// as f_wctg, f_wctg_off and f_wctg_eps (empty if not computed)
 std::vector< PQFun > f_wmu;
 std::vector< double > f_wmu_off;
 double f_wmu_eps{ 0 };

 /// the cost-to-go of build_ramp_ctg() with the labels: label_ctg( t , l )
 /// is \f$ W^{on}_t( l ) \f$, empty for the labels that are not reached or
 /// have no completion, kept in f_lwctg for the labels reachable at each
 /// instant only, f_lwidx[ t NL + l ] its position there (NO_LABEL if l is
 /// not reachable at t), NL = on_labels(); f_lwctg_off[ t E + e ] is
 /// \f$ W^{off}_t( e ) \f$, E = off_labels(), the label e entering t
 std::vector< PQFun > f_lwctg;
 std::vector< Index > f_lwidx;  ///< empty if not computed
 Index f_lwnl{ 1 };             ///< the NL of f_lwidx
 std::vector< double > f_lwctg_off;
 double f_lwctg_eps{ 0 };     ///< bound on their rounding

 // -- the recovered schedule ------------------------------------------ //
 // filled by the DP when it recovers the optimal schedule, and read by the
 // methods that write it into the Variable

 std::vector< double > P;     ///< the power of the optimal schedule
 std::vector< bool >   U;     ///< the commitment of the optimal schedule
 /// for each on instant of the optimal schedule, the label of the on-state
 /// and the tag of the move taken to reach it (-1 for a restart);
 /// meaningless where the unit is off
 std::vector< Index > U_lab;
 std::vector< int >   U_move;

 /// the scratch of the operations on PQFun that the Solver does itself,
 /// those of the workers of ThermalUnitDPSolver being in their economic
 /// dispatch solvers
 Scratch f_scratch;

/*--------------------------------------------------------------------------*/

 };  // end( class( ThermalUnitDPSolverBase ) )

/*--------------------------------------------------------------------------*/

};  // end( namespace SMSpp_di_unipi_it )

#endif  /* ThermalUnitDPSolverBase.h included */

/*--------------------------------------------------------------------------*/
/*--------------- End File ThermalUnitDPSolverBase.h -----------------------*/
/*--------------------------------------------------------------------------*/
