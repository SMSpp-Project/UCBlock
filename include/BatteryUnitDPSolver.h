/*--------------------------------------------------------------------------*/
/*----------------------- File BatteryUnitDPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the BatteryUnitDPSolver class, that solves a
 * BatteryUnitBlock without the binary variables of the charge by a dynamic
 * programming on its storage level, whose value functions are convex
 * piecewise linear.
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

#ifndef __BatteryUnitDPSolver
 #define __BatteryUnitDPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <limits>

#include <unordered_map>

#include <tuple>

#include <utility>

#include <vector>

#include "Block.h"

#include "ColVariable.h"

#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS BatteryUnitDPSolver -----------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// dynamic programming Solver of a BatteryUnitBlock
/** BatteryUnitDPSolver solves a BatteryUnitBlock [see BatteryUnitBlock.h],
 * whose symbols we use, exactly, by a dynamic programming on the level
 * \f$ v_t \f$. It reads the problem from the abstract representation of the
 * Block, i.e., from its Variable, its Constraint and the LinearFunction of
 * its Objective, and not from the data; hence, it sees the prices that a
 * LagBFunction writes in the Objective, which the Block does not translate
 * into its data, and any change of a side of a row.
 *
 * \par The problem of an instant
 * With \f$ x_t \f$ the Variable of the instant \f$ t \f$ but the level
 * (the active power, the intake and the outtake if the power is split, the
 * reserves, the deviation from the reference schedule and the reactive
 * power), the balance (6) reads \f$ v_t = \rho^{st}_t v_{t-1} + \Delta_t +
 * \beta_t \f$, where \f$ \Delta_t = \rho^{in}_t p^-_t - \rho^{out}_t p^+_t
 * \f$ (\f$ - \rho^{out}_t p^{ac}_t \f$ without the split) is linear in
 * \f$ x_t \f$ and \f$ \beta_t \f$ is the right-hand side of the row
 * (\f$ V^0 - d^{ba}_0 \f$ at \f$ t = 0 \f$ if \f$ V^0 \geq 0 \f$,
 * \f$ - d^{ba}_t \f$ otherwise). Every other row involves the Variable of
 * one instant only, once the ramps (3) are excluded. Let \f$ X_t \f$ be the
 * polyhedron that the rows (1), (2), (4), (5), (9), (10), (11) and the
 * bounds of the Variable define on \f$ x_t \f$, and \f$ c_t \f$ the
 * coefficients of \f$ x_t \f$ in the Objective; then
 * \f[
 *   h_t( \Delta ) = \min \{ c_t x : x \in X_t \,,\, \Delta_t( x ) = \Delta \}
 * \f]
 * is the value function of an LP in \f$ \Delta \f$, hence convex and
 * piecewise linear. It is computed exactly: the epigraph of \f$ h_t \f$ is
 * the projection on \f$ ( \Delta , z ) \f$ of the epigraph of
 * \f$ c_t x \f$ on \f$ X_t \f$, i.e., the convex hull of the projections of
 * its vertices plus the projection of its recession cone. The reserves and
 * the deviation are minimized in closed form for each value of the active
 * power \f$ p \f$: with \f$ m( p ) = \min\{ \kappa P^{mx}_t - p ,
 * p - \kappa P^{mn}_t \} \f$ the room of (1) and (2), the reserves of
 * negative price fill \f$ m( p ) \f$ in the order of their price up to
 * their bounds (9), which gives a convex piecewise linear \f$ R( p ) \f$
 * since \f$ m \f$ is concave, and the deviation is
 * \f$ \max\{ p - \hat{p}_t , \hat{p}_t - p \} \f$. Thus the cost is a
 * convex piecewise linear function of \f$ ( p^+ , p^- ) \f$ (of \f$ p \f$
 * without the split), whose breakpoints lie on known lines, and the vertices
 * are the intersections of these lines with the bounds (5) and (10); there
 * are a few tens of them, and the hull is taken by sorting.
 *
 * \par The recursion
 * With \f$ L_t \f$ and \f$ U_t \f$ the bounds of the level, (7),
 * \f[
 *   F_t( v ) = \min_w \{ F_{t-1}( w ) + h_t( v - \rho^{st}_t w - \beta_t ) \}
 *   \qquad v \in [ L_t , U_t ] \,,
 * \f]
 * with \f$ F_{-1} \f$ the indicator of \f$ \{ 0 \} \f$ if \f$ V^0 \geq 0 \f$
 * (the initial level being in \f$ \beta_0 \f$), and the optimum is
 * \f$ \min_v F_{T-1}( v ) \f$. By induction every \f$ F_t \f$ is convex and
 * piecewise linear: \f$ w \mapsto F_{t-1}( w / \rho^{st}_t ) \f$ is, with its
 * breakpoints multiplied and its slopes divided by \f$ \rho^{st}_t > 0 \f$
 * (with \f$ \rho^{st}_t = 0 \f$ it is the minimum of \f$ F_{t-1} \f$ at
 * \f$ 0 \f$), the infimal convolution of two such functions is the one whose
 * epigraph is the Minkowski sum of theirs, i.e., the one whose slopes are
 * those of the two merged in nondecreasing order (the part of either outside
 * the slopes that both allow being dropped), and the translation by
 * \f$ \beta_t \f$ and the restriction to \f$ [ L_t , U_t ] \f$ keep the
 * property. Each step is linear in the number of pieces, which is
 * \f$ O( T ) \f$ at most, and the optimal levels are recovered backwards:
 * each piece of the infimal convolution comes from one of the two terms,
 * which is recorded, so that given \f$ v_t \f$ the piece that holds it, found
 * by bisection, gives the \f$ w \f$ that attains the minimum (on a piece of
 * the scaled \f$ F_{t-1} \f$ the point at the same distance from its start,
 * otherwise its start), and \f$ x_t \f$ is the minimizer of the problem of
 * the instant at \f$ \Delta_t = v_t - \rho^{st}_t w - \beta_t \f$, found in
 * the same way along the line \f$ \Delta_t( x ) = \Delta_t \f$. A price
 * \f$ c^v_t \f$ of the level in the Objective, as the one that a
 * LagBFunction writes for a relaxed row on the levels, adds \f$ c^v_t v \f$
 * to \f$ F_t \f$, which stays convex and piecewise linear. The
 * schedule is therefore an optimal solution of the LP of the unit, and
 * get_lb() and get_ub() both give its value.
 *
 * \par The cyclic level
 * If \f$ V^0 < 0 \f$ the row of \f$ t = 0 \f$ has
 * \f$ \rho^{st}_0 v_{T-1} \f$ in place of the initial level. Writing it as
 * \f$ v_0 = \rho^{st}_0 w + \Delta_0 + \beta_0 \f$ with a new variable
 * \f$ w \in [ L_{T-1} , U_{T-1} ] \f$ and the row \f$ w = v_{T-1} \f$, the
 * Lagrangian relaxation of the latter with multiplier \f$ \lambda \f$ is the
 * recursion above with \f$ F_{-1}( w ) = - \lambda w \f$ on
 * \f$ [ L_{T-1} , U_{T-1} ] \f$ and the optimum
 * \f$ \theta( \lambda ) = \min_v \{ F_{T-1}( v ) + \lambda v \} \f$. Since
 * the problem is an LP, \f$ \max_\lambda \theta( \lambda ) \f$ is its
 * optimum; \f$ \theta \f$ is concave and piecewise linear, and
 * \f$ v_{T-1} - w \f$ of the relaxed optimum is a supergradient of it. The
 * maximum is found by bracketing it between two multipliers with
 * supergradients of opposite signs and then by intersecting the two tangents:
 * each new multiplier either gives the value of the intersection, and it is
 * optimal, or it lies on a piece of \f$ \theta \f$ that neither tangent
 * belongs to, so that the method ends after at most as many steps as
 * \f$ \theta \f$ has pieces. At the end the two solutions whose tangents
 * meet there are both optimal for the relaxation at the optimal multiplier,
 * and their convex combination with \f$ v_{T-1} = w \f$ is an optimal
 * solution of the problem. If \f$ \rho^{st}_0 = 0 \f$ the level \f$ v_0 \f$
 * does not depend on \f$ v_{T-1} \f$ and no multiplier is needed. A cyclic
 * level with an infinite bound at \f$ T - 1 \f$ is refused.
 *
 * \par What is refused
 * The Solver is exact on the units it accepts, and compute() throws
 * std::logic_error, with a message saying why, on the others: those with
 * the binary variables \f$ u^{ch}_t \f$ of (8) (the value function of an
 * instant is then not convex), with the ramps (3) (the previous power
 * would join the state), with a design variable, with an Objective that
 * has other Variable than those of the unit or a Function other than a
 * LinearFunction, with an integer Variable, or with a row of another shape
 * than those of BatteryUnitBlock. A relaxed Constraint is ignored, and a
 * fixed Variable is bounded to its value.
 *
 * \par Modifications
 * A change of the coefficients of the Objective is cheap: the cost of each
 * instant is read again, the \f$ h_t \f$ of the instants whose cost changed
 * are computed again, and the recursion is resumed from the first of them
 * (from \f$ t = 0 \f$ with the cyclic level). Any other Modification of the
 * Block makes compute() read the unit again. */

class BatteryUnitDPSolver : public Solver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

 using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 BatteryUnitDPSolver( void ) : Solver() {}

 ~BatteryUnitDPSolver() override = default;

/*--------------------------------------------------------------------------*/
/*--------------------------- Solver INTERFACE -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// sets the Block, which must be a BatteryUnitBlock, exactly
 /** The unit is read by the next compute(), when its abstract representation
  * is surely there. */

 void set_Block( Block * block ) override;

/*--------------------------------------------------------------------------*/
 /// solves the unit
 /** Returns kOK with an optimal schedule, kInfeasible, kUnbounded, or, with
  * the cyclic level, kStopIter if intMaxIter steps of the multiplier have
  * not closed the gap (get_lb() and get_ub() then give it, and the schedule
  * of get_ub() is feasible). Throws std::logic_error on a unit that the
  * Solver does not solve exactly [see the class description]. */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] OFValue get_lb( void ) override { return( f_lb ); }

 [[nodiscard]] OFValue get_ub( void ) override { return( f_ub ); }

 [[nodiscard]] bool has_var_solution( void ) override { return( f_has_sol ); }

/*--------------------------------------------------------------------------*/
 /// true only at the first call after compute(), if there is a schedule
 /** The Solver has a single schedule, the optimal one, which the first call
  * asks for; get_ub() does not change. */

 [[nodiscard]] bool new_var_solution( void ) override;

/*--------------------------------------------------------------------------*/
 /// the penalties of the single fixings of the problem of the last compute()
 /** One entry for each binary Variable of the unit not fixed, of which the
  * units that the Solver accepts have none: \p pen is cleared, \p exact is
  * true and the result true, if the last compute() has found a schedule
  * [see ThermalUnitDPSolver::get_fixing_penalties()]. */

 virtual bool get_fixing_penalties(
  std::vector< std::tuple< ColVariable * , double , double > > & pen ,
  bool & exact ) const;

/*--------------------------------------------------------------------------*/
 /// writes the schedule in every Variable of the unit

 void get_var_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
/*-------------------------- PARAMETER HANDLING ----------------------------*/
/*--------------------------------------------------------------------------*/
/** The parameters that the Solver uses are intMaxIter, the largest number
 * of multipliers that the cyclic level may try (Inf< int >() by default,
 * i.e., until the method ends, which it does in finitely many steps), and
 * dblRelAcc, the relative gap \f$ ( \bar{z} - \underline{z} ) / \max\{ 1 ,
 * | \bar{z} | \} \f$ below which the cyclic level is declared optimal
 * (1e-12 by default, as the method is exact and this only absorbs the
 * rounding). */

 using Solver::set_par;  // keep the others visible

 void set_par( idx_type par , int value ) override {
  if( par == intMaxIter )
   f_max_iter = value;
  }

 void set_par( idx_type par , double value ) override {
  if( par == dblRelAcc )
   f_rel_acc = value;
  }

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  return( par == intMaxIter ? f_max_iter : Solver::get_int_par( par ) );
  }

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  return( par == dblRelAcc ? f_rel_acc : Solver::get_dbl_par( par ) );
  }

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  return( par == dblRelAcc ? 1e-12 : Solver::get_dflt_dbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE PART OF THE CLASS ---------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*----------------------------- PRIVATE TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// a convex piecewise linear function of one variable
 /** The breakpoints \f$ x_0 < \ldots < x_k \f$, the values \f$ f_i \f$
  * there and the slopes \f$ s_i \f$ between \f$ x_i \f$ and \f$ x_{i+1} \f$,
  * nondecreasing; before \f$ x_0 \f$ the slope is sl and after \f$ x_k \f$
  * it is sr, with sl \f$ = - \infty \f$ (sr \f$ = + \infty \f$) meaning
  * that the domain ends at \f$ x_0 \f$ (at \f$ x_k \f$). No breakpoint is
  * the function \f$ + \infty \f$ everywhere. */

 struct PLF {
  std::vector< double > x;  ///< the breakpoints
  std::vector< double > f;  ///< the values at the breakpoints
  std::vector< double > s;  ///< the slopes between the breakpoints
  double sl = - std::numeric_limits< double >::infinity();
  double sr = std::numeric_limits< double >::infinity();
  };

 /// where the pieces of an infimal convolution \f$ H = P \, \Box \, h
 /// \f$ come from: \f$ x_k = P.x_{i_k} + h.x_{j_k} \f$, the piece after
 /// \f$ x_k \f$ is one of P if \f$ i_{k+1} = i_k + 1 \f$ and one of h
 /// otherwise, and lP (rP) says that the slope before \f$ x_0 \f$ (after
 /// the last breakpoint) is the one of P
 struct Trace {
  std::vector< double > x;  ///< the breakpoints of H
  std::vector< std::pair< std::size_t , std::size_t > > ij;  ///< ( i , j )
  bool lP = false;
  bool rP = false;
  };

 /// the problem of one instant, read from the rows of the unit
 struct Inst {
  double plo , phi;    ///< bounds of the active power
  double lo12 , hi12;  ///< the sides of the rows (2) and (1)
  double alo , ahi;    ///< bounds of the outtake p^+
  double blo , bhi;    ///< bounds of the intake p^-
  double K;            ///< bound of p^+ + p^-, the converter (10)
  double rhi[ 2 ];     ///< bounds of the reserves (9)
  double u , l;        ///< the deviation is >= p - u and >= l - p (11)
  double dlo;          ///< lower bound of the deviation
  double qlo , qhi;    ///< bounds of the reactive power
  double vlo , vhi;    ///< bounds of the level (7)
  double rho;          ///< the coefficient of the previous level
  double beta;         ///< the right-hand side of the balance (6)
  double kp , ka , kb; ///< Delta = - ( kp p + ka p^+ + kb p^- )
  double cp , ca , cb , cr[ 2 ] , cd , cq , cv;  ///< prices of the Variable
  bool bal = false;    ///< the balance of the instant has been read
  bool def = false;    ///< the row (4) of the instant has been read
  };

 /// a schedule: one value per instant of each kind of Variable
 struct Sched {
  std::vector< double > v , p , a , b , r0 , r1 , d , q;
  double w = 0;        ///< the level before the horizon (cyclic level)
  double cost = 0;     ///< its value
  };

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 void process_modifications( void );

 void classify( const Modification * mod );

 void load( void );

 void read_costs( bool check );

 void build_h( Index t );

 // the value of the cost of the instant at the active power p, the reserves
 // and the deviation chosen optimally (+INF outside the domain)
 double G_val( const Inst & d , double p ) const;

 // the breakpoints of G_val and the ends of its domain
 void G_kinks( const Inst & d , std::vector< double > & k ) const;

 // the variables of the instant at the active power p, and the cost
 void fill_at( Index t , double pa , double pb , double pp , Sched & S )
  const;

 // the optimal x_t with Delta_t( x_t ) = D
 void recover_inst( Index t , double D , Sched & S ) const;

 // the recursion from t0 on, with the multiplier lambda of the cyclic
 // level; returns kOK, kInfeasible or kUnbounded
 int forward( Index t0 , double lambda );

 // the optimal levels and variables from F, with value val
 void backward( double lambda , Sched & S );

 int solve_cyclic( void );

 // operations on PLF
 static double eval( const PLF & F , double x );
 static double slope_at( const PLF & F , double x );
 static double dom_lo( const PLF & F );
 static double dom_hi( const PLF & F );
 static void push( PLF & F , double x , double v );
 static void scale( const PLF & F , double rho , PLF & G , bool & unb );
 static void clamp( PLF & F , double L , double U );
 static void infconv( const PLF & F , double rho , const PLF & G , PLF & H ,
                      bool & unb , Trace * tr = nullptr );
 static double minimum( const PLF & F , double & arg );
 static void hull( std::vector< std::pair< double , double > > & pts ,
                   const std::vector< std::pair< double , double > > & rays ,
                   PLF & H , bool & unb );
 double split_prev( Index t , double y , double lambda , double & w ) const;

/*--------------------------------------------------------------------------*/
/*----------------------------- PRIVATE FIELDS -----------------------------*/
/*--------------------------------------------------------------------------*/

 Index T = 0;
 bool f_split = false;      ///< the active power is split
 bool f_cyclic = false;     ///< the level is cyclic
 bool f_reload = true;      ///< the unit has to be read again
 bool f_reprice = false;    ///< the Objective has to be read again
 Index f_first = 0;         ///< the first instant whose F_t is not valid
 bool f_solved = false;     ///< the schedule is that of the data
 int f_status = kError;

 std::vector< Inst > v_inst;
 std::vector< PLF > v_h;    ///< h_t
 std::vector< bool > v_h_unb;  ///< h_t is unbounded below
 std::vector< PLF > v_F;    ///< F_t
 std::vector< Trace > v_tr; ///< the sources of the pieces of F_t
 double f_const = 0;        ///< constant of the Objective and of q
 double f_lambda = 0;       ///< the last multiplier of the cyclic level
 int f_q_bad = 0;           ///< 1: the reactive box empty, 2: unbounded

 std::vector< ColVariable * > v_var[ 8 ];  ///< Variable by kind
 std::unordered_map< const Variable * , std::pair< int , Index > > f_index;

 Sched f_sol;
 OFValue f_lb = - Inf< OFValue >();
 OFValue f_ub = Inf< OFValue >();
 bool f_has_sol = false;
 bool f_served = false;

 int f_max_iter = Inf< int >();
 double f_rel_acc = 1e-12;

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

};  // end( class( BatteryUnitDPSolver ) )

};  // end( namespace SMSpp_di_unipi_it )

#endif  /* BatteryUnitDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------ End File BatteryUnitDPSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
