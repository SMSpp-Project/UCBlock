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
 * exactly by sliding_min() when no reserve cost is negative, and otherwise by
 * sliding_min_corr(). In this case the computation is exact except on the
 * parts of the domain that it covers by linear interpolation of exact values
 * of \f$ G \f$; these are secants of the convex \f$ G \f$, i.e., an
 * approximation from above within a tolerance of
 * \f$ 10^{-7} \max\{ 1 , | G | \} \f$ (or on intervals shorter than
 * \f$ 10^{-5} \f$) [see sliding_min_corr()]. For a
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
 *   load_fixings() of each solver;
 *
 * - the parts of (4) computed by interpolation, above.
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

#include <cmath>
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

/*--------------------------------------------------------------------------*/
/*----------------------- PROTECTED METHODS --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// load the data shared by both solvers from the ThermalUnitBlock
 /** Reads (under a read-lock) the scalar parameters, the power/ramp/cost
  * bounds, the reactive box, the spinning-reserve participation factors and
  * prices and the design cost into the protected fields below. Each
  * subclass' load_parameters() calls this and then initialises its own
  * DP-specific state. Requires f_Block to be a ThermalUnitBlock (checked in
  * set_Block). */
 void load_common_parameters( void );

 /// adds the instants at which "FixToMaximum" keeps the unit on
 /** If the unit is fixed to its maximum power [see
  * ThermalUnitBlock::is_fixed_to_maximum()], marks as fixed on, in the
  * tables of the fixings, every instant whose maximum power is positive;
  * each load_fixings() calls it after having read the fixed Variable. */
 void force_on_fixed_to_maximum( void );

 /// the name of a group of Variable of an extended formulation with a fixing
 /** Returns the name of the first group of static Variable of the
  * ThermalUnitBlock that the solver does not read [see reads_group()] and
  * that has a fixed element, or the empty string if there is none;
  * ThermalUnitBlock fixes none of them, and the solvers cannot honour such
  * a fixing, which each load_fixings() therefore refuses. */
 std::string fixed_extended_variable( void ) const;

 /// whether load_fixings() reads the group of static Variable \p name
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
  * which is 0 unless some reserve cost is negative. */
 double reserve_alloc( Index t , double p , double & pr , double & sr ,
                       double cap ,
                       double floor = std::nan( "" ) ) const;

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
 /// optimal reserves at instant t with active power p and band \p H
 /** Solves (2) at \p t for the given band \p H, writes the optimal
  * reserves in \p pr and \p sr and returns \f$ g_t( p , H ) \f$. */
 double reserve_alloc_band( Index t , double p , double H ,
                            double & pr , double & sr ) const;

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
  * in (3); \p floor, if not NaN, takes the place of \f$ P^{mn}_t \f$. */
 PQFun build_reserve_discount( Index t , double cap ,
                               double floor = std::nan( "" ) ) const;

 /// the reserve term of instant 0 of a unit on before the horizon
 /** Returns the function \f$ p \mapsto g_0( p , \mathcal{H}_0( p , p_{-1}
  * ) ) \f$ of (2) and (3) on its domain, where \f$ p_{-1} \f$ is InitialPower
  * and the cap \f$ K_0 \f$ is \p cap: with a fixed \f$ q = p_{-1} \f$ the
  * two ramp terms of (3) are a floor and a cap of the power, and the band is
  * \f$ \min\{ p - \max\{ P^{mn}_0 , p_{-1} - \Delta^-_0 \} ,
  * \min\{ K_0 , p_{-1} + \Delta^+_0 \} - p \}
  * \f$ [see build_reserve_discount()]. */
 PQFun initial_reserve_discount( double cap ) const;

 /// the value \f$ g_t( p , H ) \f$ of (2), without the reserves
 /** Returns \f$ g_t( p , H ) \f$, which is 0 when \f$ H \leq 0 \f$ or
  * when no reserve cost is negative; used by sliding_min_corr(). */
 double reserve_reward( Index t , double p , double H ) const;

 /// the on-to-on transition (4) into instant t, reserves included
 /** Computes in \p out the function \f$ G \f$ of (4) on
  * \f$ [ \mbox{lo} , \mbox{hi} ] \f$, where the ramp terms of the band
  * (3) are those of \p ramp_up and \p ramp_down and the window of the move
  * is \f$ [ -\omega^- , \omega^+ ] \f$, \f$ \omega^+ \f$ being \p win_up and
  * \f$ \omega^- \f$ being \p win_down. When no reserve cost is negative at
  * \p t this is the plain sliding minimum [see sliding_min()].
  *
  * Otherwise \f$ G \f$ is built exactly, piece by piece, on the following
  * grounds. Let \f$ \bar{\rho}_1 \f$ be the fraction \f$ \rho \f$ of the
  * reserve with the most negative cost and, if both costs are negative,
  * \f$ \bar{\rho}_2 = \rho^{pr}_t + \rho^{sc}_t \f$, so that
  * \f$ H \mapsto g_t( p , H ) \f$ in (2) is piecewise linear, with the
  * most negative cost as its slope on \f$ [ 0 , \bar{\rho}_1 p ] \f$, the
  * other cost on \f$ [ \bar{\rho}_1 p , \bar{\rho}_2 p ] \f$ (if it is
  * negative) and 0 beyond. For a
  * fixed \f$ p \f$ the function
  * \f$ \phi_p( q ) = F( q ) + g_t( p , \mathcal{H}_t( p , q ) ) \f$ is convex
  * on the window (see the file comment), and on every set of \f$ p \f$ where
  * the configuration of a minimizer \f$ q^*( p ) \f$ is fixed (the piece of
  * \f$ F \f$ holding it, the term of (3) that gives \f$ H \f$, the segment
  * of \f$ g_t \f$ and the active end of the window, if any) the optimality
  * condition \f$ 0 \in \partial \phi_p( q ) \f$ is affine in
  * \f$ ( p , q ) \f$. Hence \f$ q^* \f$ is either constant there (a kink of
  * \f$ F \f$, the stationary point of a quadratic piece of \f$ F \f$ plus a
  * slope of \f$ g_t \f$, an end of the domain of \f$ F \f$, or one of
  * \f$ \Delta^-_t + P^{mn}_t \f$ and \f$ K_t - \Delta^+_t \f$, where a ramp
  * term of (3) equals the band) or it runs on one of the lines
  * \f[
  *   q = p - \omega^+ \, , \;\; q = p + \omega^- \, , \;\;
  *   q = p - \tfrac{1}{2} ( \Delta^+_t - \Delta^-_t ) \, , \;\;
  *   q = 2 p - \Delta^+_t - P^{mn}_t \, , \;\;
  *   q = 2 p + \Delta^-_t - K_t \, , \;\;
  *   q = ( 1 \pm \bar{\rho}_m ) p \mp \Delta^\pm_t \tag{5}
  * \f]
  * (an end of the window, the peak of the two ramp terms of (3), a ramp
  * term equal to the band, a ramp term equal to \f$ \bar{\rho}_m p \f$,
  * \f$ m = 1 , 2 \f$, with \f$ \Delta^+_t \f$ for the upper sign and
  * \f$ \Delta^-_t \f$ for the lower one). On such a set
  * \f$ q^*( p ) = s p + c \f$, \f$ F \f$ is one quadratic and \f$ g_t \f$ is
  * affine in \f$ ( p , H ) \f$ with \f$ H \f$ affine in \f$ ( p , q ) \f$,
  * so that \f$ G( p ) = \phi_p( s p + c ) \f$ is a quadratic in \f$ p \f$
  * with curvature \f$ s^2 \f$ times that of the piece of \f$ F \f$; and
  * \f$ G \f$ is convex, being the minimum over \f$ q \f$ of a function
  * jointly convex in \f$ ( p , q ) \f$ on the convex set
  * \f$ p - \omega^+ \leq q \leq p + \omega^- \f$. The construction sweeps
  * \f$ p \f$ upwards: it computes \f$ q^* \f$ exactly at two points just right
  * of the current \f$ p \f$ and takes as the current set the line of (5)
  * through both points, or the constant \f$ q^* \f$ if the measured slope is
  * below \f$ 1 / 2 \f$ (a measured locus that matches no line is kept as it
  * is). Then it emits the quadratic piece up to the next point where the
  * configuration can change, and accepts it only if the optimality
  * conditions of \f$ q^* \f$ hold at both ends of it; since these
  * conditions are affine in \f$ p \f$ under a fixed configuration, they
  * then hold in between. A slope
  * below \f$ 1 / 2 \f$ is that of a constant only when every
  * \f$ \bar{\rho}_m \f$ is at most \f$ 1 / 2 \f$: the line
  * \f$ q = ( 1 - \bar{\rho}_m ) p + \Delta^-_t \f$ of a larger
  * \f$ \bar{\rho}_m \in ( 1 / 2 , 1 ) \f$ (e.g., with both reserves
  * rewarded and the ramp-down term of (3) binding) has a slope in
  * \f$ ( 0 , 1 / 2 ) \f$, and it is taken whenever it fits the two points
  * within the relative tolerance \f$ 10^{-6} \f$ and better than the
  * constant does. The lines of a \f$ \bar{\rho}_m \geq 1 \f$, whose slope
  * is not positive, are never tried, and need not be: if \f$ P^{mn}_t > 0
  * \f$ such a locus is never active, since \f$ \mathcal{H}_t \leq p -
  * P^{mn}_t < \bar{\rho}_m p \f$, i.e., the fraction never binds before the
  * band, and if \f$ P^{mn}_t = 0 \f$ and \f$ \bar{\rho}_m = 1 \f$ the line
  * \f$ q = \Delta^-_t \f$ is the constant \f$ \Delta^-_t + P^{mn}_t \f$
  * above, and the other one the line of the band term. Wherever no set is
  * identified, or the budget of steps of the sweep is spent, the rest of
  * the domain is covered by linear pieces that interpolate exact values of
  * \f$ G \f$, refined until the value at the midpoint is within
  * \f$ 10^{-7} \max\{ 1 , | G | \} \f$ of the secant (\f$ G \f$ at the
  * midpoint of the part covered) or the piece is shorter than
  * \f$ 10^{-5} \f$, within a budget of \f$ 2 \cdot 10^5 \f$ bisections that
  * the cases met so far never reach, so that the domain of \f$ G \f$, i.e.,
  * the set of reachable powers at \p t, is not cut short, and \f$ G \f$ is
  * approximated there from above (a secant of a convex function).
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
 void sliding_min_corr( const PQFun & F ,
                        double ramp_up , double ramp_down ,
                        double lo , double hi , Index t , PQFun & out ,
                        double acap = -1.0 ,
                        double win_up = std::nan( "" ) ,
                        double win_down = std::nan( "" ) );

 /// the minimizer \f$ q \f$ of (4) at a fixed power \p p at t
 /** Returns a \f$ q \f$ that attains the minimum in (4) at \p p, with the
  * same arguments as sliding_min_corr(), i.e., the power at \f$ t - 1 \f$
  * of the schedule the value \f$ G( p ) \f$ priced; the backward pass of
  * the solvers uses it to recover the schedule. */
 double reserve_corr_argmin( const PQFun & F , double ramp_up ,
                             double ramp_down , Index t , double p ,
                             double acap = -1.0 ,
                             double win_up = std::nan( "" ) ,
                             double win_down = std::nan( "" ) ) const;

/*--------------------------------------------------------------------------*/
/*---------------- PIECEWISE-QUADRATIC FUNCTION HELPERS --------------------*/
/*--------------------------------------------------------------------------*/

 /// evaluate a quadratic piece at p
 static double eval_piece( const PieceQuad & pc , double p ) {
  return( pc.alfa * p * p + pc.beta * p + pc.gamma );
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
 bool move_step( const PQFun & F , Index t , const OnMove & mv , double lo ,
                 double hi , double acap , PQFun & out );

 /// the value functions at \p t of all the moves out of an on-state
 /** As move_step() for each move of \p mv, the value function of the k-th
  * one being written in \p out[ k ], empty if no power is feasible; \p out
  * is resized to the number of moves, and its PQFun are taken from the pool
  * [see pool_take()]. Consecutive moves with the same window, which differ
  * only in their ranges (the parts of a split by the landing output), share
  * one minimisation over the hull of their ranges, restricted to the range
  * of each: the minimum at an output does not depend on the range. */
 void move_steps( const PQFun & F , Index t ,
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

 /// take a spare PQFun from the pool (empty, capacity retained) or a new one
 PQFun pool_take( void ) {
  if( m_pqpool.empty() )
   return( PQFun{} );
  PQFun f = std::move( m_pqpool.back() );
  m_pqpool.pop_back();
  f.clear();  // keeps capacity
  return( f );
  }

 /// return a PQFun's storage to the pool for later reuse
 void pool_give( PQFun & f ) {
  f.clear();  // keeps capacity
  m_pqpool.push_back( std::move( f ) );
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
  * point is the translation of F. It uses a scratch buffer of the object,
  * hence it is not static. */
 void sliding_min( const PQFun & F ,
                   double ramp_up , double ramp_down ,
                   double lo , double hi , PQFun & out );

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
 * [see NuclearUnitExtDPSolver]. Each DP is the same for every unit: it only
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

 /// true if label \p a is at least as good as label \p b for the future
 /** An on-state with label \p a can then take at least all the moves, the
  * start-ups after a shut-down and the shut-downs an on-state with label
  * \p b can, now and later, landing in labels that are again at least as
  * good, which is what allows the former to prune the latter when its value
  * function is pointwise not larger [see ThermalUnitExtDPSolver]. */
 virtual bool label_dominates( Index a , Index b ) const { return( true ); }

 /// true if the domination may also trim the domain of a state
 /** If true, an on-state loses the part of its domain where another one,
  * whose label and run-length allow it to prune it, is not larger (the
  * domination argument being pointwise in the power), which may split it
  * into two states. This matters when the domains of the value functions
  * are narrow and shifted with respect to each other, e.g., with moves at
  * the full ramp; for a thermal unit, whose value functions span the whole
  * reachable range, it is false. */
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
 int init_up_down_time;       ///< initial up/down time (can be < 0)
 Index min_up_time;           ///< minimum up time
 Index min_down_time;         ///< minimum down time
 double initial_power;        ///< initial power
 Index t_init;                ///< first instant in which commitment is free

 std::vector< double > startup_costs;
 std::vector< double > shutdown_costs;   ///< empty if shutting down is free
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

 double eps{ 1e-10 };         ///< numerical tolerance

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

 // -- reusable scratch for the PQ machinery --------------------------- //
 // static thread_local so the per-source sweeps of the parallel base
 // solver (parDP) can call sliding_min()/sliding_min_corr() concurrently
 // without racing on shared scratch; for the single-threaded run-length
 // solver the semantics are identical (one thread, storage merely recycled)
 static thread_local std::vector< PQFun > m_pqpool;  ///< spare PQFun storage
 static thread_local PQFun                m_raw;      ///< sliding_min scratch
 static thread_local PQFun                m_Fwin;  ///< shared by move_steps()

/*--------------------------------------------------------------------------*/

 };  // end( class( ThermalUnitDPSolverBase ) )

/*--------------------------------------------------------------------------*/

};  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*----------------- diagnostic profiling counters --------------------------*/
/*--------------------------------------------------------------------------*/
// Only compiled when TUEDPS_PROFILE > 0 (dev instrumentation, 0 in
// production). These counters are shared by the reserve machinery /
// sliding_min_corr() (ThermalUnitDPSolverBase.cpp) and compute()'s
// cumulative PROF print (ThermalUnitExtDPSolver.cpp), so they need a single
// storage across the two translation units; inline variables give exactly
// one definition. Each of those two .cpp #defines TUEDPS_PROFILE *before*
// including this header, so this block is compiled only there, and only
// when profiling is on.

#if defined( TUEDPS_PROFILE ) && TUEDPS_PROFILE
namespace SMSpp_di_unipi_it
{
 inline unsigned long g_smc = 0 , g_gmin = 0 , g_node = 0 ,
                      g_Fsum = 0 , g_Fmax = 0 , g_pieces = 0 ,
                      g_gmin_bite = 0 , g_smc_bite = 0 , g_fast = 0 ,
                      g_param_calls = 0 , g_param_bad = 0 , g_param_pcs = 0;
 inline double g_param_maxdev = 0 , g_param_ormaxdev = 0 , g_gmin_maxdev = 0;
}
#endif

#endif  /* ThermalUnitDPSolverBase.h included */

/*--------------------------------------------------------------------------*/
/*--------------- End File ThermalUnitDPSolverBase.h -----------------------*/
/*--------------------------------------------------------------------------*/
