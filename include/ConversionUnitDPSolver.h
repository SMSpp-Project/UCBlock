/*--------------------------------------------------------------------------*/
/*---------------------- File ConversionUnitDPSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the ConversionUnitDPSolver and ConversionUnitExtDPSolver
 * classes, two dynamic programming Solvers of the problem of a
 * ConversionUnitBlock whose ramps cannot bind. Both reduce the unit to a
 * single-power ThermalUnitBlock whose costs are those of the positions of
 * an instant in an on-run, and solve the latter with ThermalUnitDPSolver
 * (the interval graph and its searches) and with ThermalUnitExtDPSolver
 * (the states by run length), respectively.
 *
 * We use the notation of ConversionUnitBlock [see
 * ConversionUnitBlock::generate_abstract_constraints()]. Every row other
 * than the commitment rows (1)-(3) and the ramp rows (9) and (13), which
 * are discussed below, involves the continuous Variable of a single
 * instant of operation \f$ t \f$, i.e., the powers \f$ q_{t,g} \f$ and the
 * reserves \f$ p^{pr}_{t,g} \f$, \f$ p^{sc}_{t,g} \f$, which we collect in
 * the vector \f$ y_t \f$, and the commitment only through \f$ u_t \f$,
 * \f$ v_t \f$ and \f$ w_{t+1} \f$. An instant \f$ t \f$ at which the unit is
 * on has one of four positions \f$ \sigma \f$ in its on-run: inside it
 * (\f$ v_t = w_{t+1} = 0 \f$), at its start-up (\f$ v_t = 1 \f$,
 * \f$ w_{t+1} = 0 \f$), last before its shut-down (\f$ v_t = 0 \f$,
 * \f$ w_{t+1} = 1 \f$), or alone (\f$ v_t = w_{t+1} = 1 \f$). The rows of
 * \f$ t \f$ with \f$ u_t = 1 \f$ and \f$ v_t \f$, \f$ w_{t+1} \f$ fixed by
 * \f$ \sigma \f$ define the polytope \f$ \mathcal{Q}^\sigma_t \f$ of
 * \f$ y_t \f$, which does not depend on the costs, and the cost of the
 * instant is
 * \f[
 *   e^\sigma_t = \min \{ \, \pi_t^\top y + \alpha_t y_1^2 \, : \,
 *     y \in \mathcal{Q}^\sigma_t \, \} \tag{1}
 * \f]
 * (\f$ + \infty \f$ if the polytope is empty), with \f$ \pi_t \f$ the
 * coefficients of \f$ y_t \f$ in the Objective of the unit and
 * \f$ \alpha_t \f$ the quadratic one, allowed only for a unit with one
 * generator, one module and no reserve, for which \f$ y_t \f$ is the power
 * alone. The coefficients are read from the Objective, not from the data,
 * so that the prices that a LagBFunction puts there are those used. With
 * \f$ \alpha_t = 0 \f$ the minimum of (1) is at a vertex of the polytope:
 * the vertices of each distinct polytope are enumerated once, when the data
 * are loaded, and (1) is their minimum at the current prices; with
 * \f$ \alpha_t > 0 \f$ the polytope is an interval and (1) is the
 * projection of \f$ - \pi_t / ( 2 \alpha_t ) \f$ on it.
 *
 * The cost of an on-run \f$ i , \ldots , k \f$ is then \f$ \sum_{t = i}^k
 * ( c_t + e^{\sigma(t)}_t ) \f$ with \f$ c_t \f$ the coefficient of
 * \f$ u_t \f$, plus the start-up and shut-down costs \f$ c^{su}_i \f$ and
 * \f$ c^{sd}_{k+1} \f$ (the coefficients of \f$ v_i \f$ and \f$ w_{k+1} \f$).
 * With \f$ \delta_t = e^3_t - e^1_t - e^2_t + e^0_t \f$, this is the cost
 * of the run of the ThermalUnitBlock with the same commitment data (minimum
 * up and down times, initial state), power in \f$ [ 0 , 1 ] \f$, start-up
 * and shut-down limits 0, linear power cost \f$ \delta_t \f$, and
 * \f[
 *   c'_t = c_t + e^0_t - \delta_t \; , \quad
 *   c'^{su}_t = c^{su}_t + e^1_t - e^0_t + \delta_t \; , \quad
 *   c'^{sd}_{t+1} = c^{sd}_{t+1} + e^2_t - e^0_t + \delta_t \tag{2}
 * \f]
 * (\f$ \sigma = 0 , 1 , 2 , 3 \f$ the inside, the start-up, the last and
 * the alone position), provided that \f$ \delta_t \leq 0 \f$: the power
 * is 1 inside a run and 0 at its ends, so that an instant inside costs
 * \f$ c'_t + \delta_t \f$, and one alone \f$ c'_t + c'^{su}_t +
 * c'^{sd}_{t+1} \f$. Since \f$ \mathcal{Q}^1_t \f$ and
 * \f$ \mathcal{Q}^2_t \f$ are in \f$ \mathcal{Q}^0_t \f$,
 * \f$ \delta_t \leq 0 \f$ if \f$ \mathcal{Q}^3_t \f$ is one of them;
 * \f$ \delta_t \f$ is taken 0 if the minimum up time is at least 2, no
 * run having one instant then but at the end of the horizon. Where
 * \f$ \delta_t > 0 \f$ the proxy has linear cost 0 at \f$ t \f$, i.e.,
 * it charges a run of one instant at \f$ t \f$ \f$ \delta_t \f$ less
 * than it costs, and its optimum is a lower bound: then the Solver runs a
 * best-first branching whose nodes fix the commitment of the proxy, the
 * four children of a run of one instant at \f$ t \f$ being
 * \f$ u_t = 0 \f$, \f$ u_t = u_{t-1} = 1 \f$, \f$ u_t = u_{t+1} = 1 ,
 * u_{t-1} = 0 \f$ and the run itself, paid \f$ \delta_t \f$ on top
 * (\f$ \delta_t = + \infty \f$ if \f$ \mathcal{Q}^3_t \f$ is empty);
 * a node whose schedule has no run of one instant left unpaid at such a
 * \f$ t \f$ is solved exactly, and the search stops when the bound of the
 * best open node reaches the best schedule. This
 * ThermalUnitBlock is built by the Solver and solved by the inner Solver,
 * which therefore runs exactly its search on the costs (2), with all its
 * parameters; an instant
 * whose inside polytope is empty has its commitment fixed to 0 in it. The
 * schedule of the unit is the commitment of the inner Solver, with the
 * minimizer of (1) at each on instant for its position. A unit on before the
 * horizon whose InitialPower is outside the shut-down box at 0 cannot shut
 * down at 0, which the ThermalUnitBlock says with InitialPower 1.
 *
 * A ramp row (9) or (13) of the instant \f$ t \f$ reads \f$ a^\top y_t +
 * b^\top y_{t-1} + \gamma_u u_t + \gamma_v v_t + \gamma_w w_t \leq \beta
 * \f$ (or \f$ \geq \f$, which is the same with the signs changed), with
 * \f$ y_{-1} \f$ a constant in \f$ \beta \f$ if \f$ t = 0 \f$. The
 * Solvers drop it if it cannot bind, i.e., if
 * \f[
 *   \max \{ \, a^\top y + b^\top y' \, : \, y \in \mathcal{Y}^c_t \, ,
 *     \, y' \in \mathcal{Y}'^c_{t-1} \, \} + \gamma^c \leq \beta^c
 *   \tag{3}
 * \f]
 * for each transition \f$ c \f$ of one module from \f$ t - 1 \f$ to
 * \f$ t \f$: on at both (\f$ \gamma^c = \gamma_u \f$, \f$
 * \mathcal{Y}^c_t = \mathcal{Q}^0_t \cup \mathcal{Q}^2_t \f$, \f$
 * \mathcal{Y}'^c_{t-1} = \mathcal{Q}^0_{t-1} \cup \mathcal{Q}^1_{t-1}
 * \f$), a start-up (\f$ \gamma^c = \gamma_u + \gamma_v \f$, \f$
 * \mathcal{Y}^c_t = \mathcal{Q}^1_t \cup \mathcal{Q}^3_t \f$, \f$ y' = 0
 * \f$), a shut-down (\f$ \gamma^c = \gamma_w \f$, \f$ y = 0 \f$, \f$
 * \mathcal{Y}'^c_{t-1} = \mathcal{Q}^2_{t-1} \cup \mathcal{Q}^3_{t-1}
 * \f$) and off at both (\f$ \gamma^c = 0 \f$, \f$ y = y' = 0 \f$), a
 * transition with an empty union being impossible and skipped. For
 * \f$ t \geq 1 \f$, \f$ \beta^c = \beta \f$; for \f$ t = 0 \f$ the
 * module is either on before the horizon, and then \f$ \beta^c = \beta /
 * u_{-1} \f$ (the transitions on at both and, if \f$ w_0 \f$ is not
 * fixed to 0, a shut-down), or off, and then \f$ \beta^c = 0 \f$ (a
 * start-up and off at both). The maximum is that of the vertices of the
 * polytopes, and (3) is checked up to a relative tolerance of
 * \f$ 10^{-9} \f$.
 *
 * That (3) suffices is seen as follows. Let \f$ ( u , v , w , y ) \f$ be
 * a schedule of one module that satisfies every row but the ramps. At each
 * \f$ t \f$ the module makes one of the four transitions; if it is on at
 * \f$ t \f$, \f$ y_t \in \mathcal{Q}^\sigma_t \f$ with \f$ \sigma \f$
 * its position, which is a start-up or alone iff \f$ v_t = 1 \f$, and if
 * it is on at \f$ t - 1 \f$, \f$ y_{t-1} \in \mathcal{Q}^{\sigma'}_{t-1}
 * \f$ with \f$ \sigma' \f$ the last or alone iff \f$ w_t = 1 \f$; an off
 * instant has \f$ y = 0 \f$. Hence \f$ y_t \in \mathcal{Y}^c_t \f$,
 * \f$ y_{t-1} \in \mathcal{Y}'^c_{t-1} \f$ and the commitment terms are
 * \f$ \gamma^c \f$, so that by (3) the row holds. The rows without the
 * ramps thus have the same integer points as those with them, and the same
 * optimum. With \f$ N \f$ modules the schedule of the Solver is the sum of
 * \f$ N \f$ schedules of one module, each satisfying the row with
 * \f$ \beta^c \f$, and the sum of the \f$ \beta^c \f$ is \f$ \beta \f$:
 * a ramp row of \f$ t \geq 1 \f$ is homogeneous in the Variable of the unit
 * (\f$ \beta = 0 \f$), and at \f$ t = 0 \f$ \f$ \beta \f$ is the
 * combination of InitialPower, the power of the \f$ u_{-1} \f$ modules on
 * before the horizon, each of which has \f$ 1 / u_{-1} \f$ of it.
 * Conversely, if (3) fails, two vertices of the regions violate the row,
 * which then cuts a schedule of the rows without it, and the unit is
 * refused; (3) does not look at the commitment rows, so that a ramp that
 * could bind only at a transition that they forbid is refused as well. For
 * the ramp-up row (9) of one generator with the default limits, (3) says
 * that \f$ \Delta^+_{t,k} \f$ is at least the largest power at \f$ t \f$
 * minus the smallest at \f$ t - 1 \f$, the start-up and shut-down
 * transitions holding by the bounds; e.g., a ramp of the whole range of
 * the power in one instant cannot bind.
 *
 * A unit of \f$ N > 1 \f$ modules without start-up and shut-down limits,
 * i.e., with the four polytopes equal at every instant, is solved as two
 * classes of identical modules [see ConversionUnitBlock]: the
 * \f$ u_{-1} \f$ modules on before the horizon, with its initial state,
 * and the others, off since long enough to start; with
 * \f$ V^{on} \f$ and \f$ V^{off} \f$ the optima of one module of each
 * class, the optimum of the unit is \f$ u_{-1} V^{on} + ( N - u_{-1} )
 * V^{off} \f$, every row but the minimum down time being homogeneous in the
 * Variable of the unit (a unit off before the horizon has the single class
 * of its initial state). With a design \f$ x \f$ of kind (a) or (b) the
 * value is \f$ c^{inv} x \f$ plus that of the \f$ x \f$ modules built
 * (all of them, or none, in (a)), linear in \f$ x \f$, hence optimal at an
 * end of the domain of \f$ x \f$, i.e., its bounds in the Block, the larger
 * end at a tie.
 *
 * The Solvers refuse, with an exception whose message starts with the
 * method that throws, what they would not solve exactly: a ramp row that
 * can bind, i.e., that violates (3), a
 * design of kind (c), a quadratic cost with more than one generator, a
 * reserve or several modules, several modules with start-up or shut-down
 * limits (with \f$ N \f$ modules the rows bound \f$ y_t \f$ by a
 * combination of the counts of the modules in each position, a set that
 * in general strictly contains the Minkowski sum of the polytopes of the
 * modules, so that its minimum is not the sum of theirs), a start-up or
 * shut-down position
 * that is empty at an instant where the inside one is not, a fixed
 * Variable other than the commitment (with one module) and the design, a
 * Variable in the Objective that is not of the unit, and a polytope with
 * more than intMaxVertices vertices. The abstract representation of the
 * unit has to be there, since the polytopes are read from its rows.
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

#ifndef __ConversionUnitDPSolver
 #define __ConversionUnitDPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>
#include <map>
#include <tuple>
#include <unordered_map>
#include <vector>

#include "Block.h"

#include "Solver.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)

namespace SMSpp_di_unipi_it
{

 class ColVariable;       // forward declaration of ColVariable

 class ThermalUnitBlock;  // forward declaration of ThermalUnitBlock

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS ConversionUnitDPSolver -----------------------*/
/*--------------------------------------------------------------------------*/
/// the dynamic programming Solver of a ConversionUnitBlock without ramps
/// that bind
/** The ConversionUnitDPSolver solves the problem of a ConversionUnitBlock
 * whose ramps cannot bind [see (3) in the file comment] by the interval
 * graph of ThermalUnitDPSolver, run on the ThermalUnitBlock with the costs
 * (2) of the file comment. Its parameters
 * are those of the inner ThermalUnitDPSolver, to which they are passed on
 * (the search of intBoundPrune and strAStarScheme, intMaxThread, intMaxSol,
 * the accuracies), plus intMaxVertices; the pool of intMaxSol is that of
 * the inner Solver for a unit of one module without a design and with no
 * \f$ \delta_t > 0 \f$, and empty otherwise. The values are those of one
 * copy of the unit, and they are exact: get_lb() and get_ub() are those of
 * the inner Solver plus the constant of the Objective, the value of the
 * reserves and the powers included, with the error of its dblDomEps if
 * any (after a branching, get_lb() is the value found). After a
 * new_var_solution() that returns true, get_ub() and get_var_value() are
 * the value of the new schedule.
 *
 * A Modification of the coefficients of the Objective only reprices (1) and
 * changes the costs (2) that differ, which the inner Solver receives as a
 * change of the fixed costs; a change of the fixed status of a Variable
 * reads the fixings again; any other Modification loads the unit again,
 * the polytopes included. */

class ConversionUnitDPSolver : public Solver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

 using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: the inner Solver is a ThermalUnitDPSolver
 ConversionUnitDPSolver( void )
  : ConversionUnitDPSolver( "ThermalUnitDPSolver" ) {}

 ~ConversionUnitDPSolver() override;

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// sets the ConversionUnitBlock that the Solver has to solve
 /** The Block must be a ConversionUnitBlock, exactly; it is loaded at the
  * first compute(), when its abstract representation has to be there. */

 void set_Block( Block * block ) override;

 /// solves the problem of the unit
 int compute( bool changedvars = true ) override;

 /// the lower bound of the last compute()
 OFValue get_lb( void ) override { return( f_lb ); }

 /// the value of the current schedule [see new_var_solution()]
 OFValue get_ub( void ) override { return( f_val ); }

 /// the value of the current schedule
 OFValue get_var_value( void ) override { return( f_val ); }

 /// true if compute() has found a schedule
 bool has_var_solution( void ) override { return( f_has_sol ); }

 /// writes the current schedule in the Variable of the unit
 /** Writes the commitment, the start-up and shut-down indicators, the
  * powers of the instants of operation, the reserves, the powers delivered
  * from before the horizon (their InitialDelayedPower) and the design. */

 void get_var_solution( Configuration * solc = nullptr ) override;

 /// moves to the next schedule of the pool of the inner Solver
 /** For a unit of one module without a design, moves the inner Solver to
  * its next schedule [see ThermalUnitDPSolver::new_var_solution()], whose
  * value get_ub() and get_var_value() then give; false otherwise. */

 bool new_var_solution( void ) override;

 /// the penalties of the single fixings of the problem of the last compute()
 /** For a unit of one module without a design and with no run of one
  * instant left to the branching (\f$ \delta_t \leq 0 \f$ at every
  * \f$ t \f$), whose schedules cost what they cost in the
  * ThermalUnitBlock of the inner Solver plus a constant, the penalties of
  * the commitment \f$ u_t \f$ of the unit are those of the inner Solver
  * [see ThermalUnitDPSolver::get_fixing_penalties()], one entry for each
  * \f$ u_t \f$ not fixed in the unit: those whose commitment the Solver
  * fixes in the inner Block (an empty inside region, or the initial state)
  * get 0 for that value and \f$ +\infty \f$ for the other one. Returns
  * false, with \p pen untouched, otherwise, or if the inner Solver returns
  * false (it is not a ThermalUnitDPSolver, as in
  * ConversionUnitExtDPSolver, or it cannot). */
 virtual bool get_fixing_penalties(
  std::vector< std::tuple< ColVariable * , double , double > > & pen ,
  bool & exact ) const;

/*--------------------------------------------------------------------------*/
/*------------------------ PARAMETERS OF THE SOLVER ------------------------*/
/*--------------------------------------------------------------------------*/
/** @name The parameters
 *
 * The parameters are those of the inner Solver, with its indices, names
 * and defaults, followed by the int parameter
 *
 * - "intMaxVertices" (default 1000): the largest number of vertices of a
 *   polytope \f$ \mathcal{Q}^\sigma_t \f$ of the file comment; a unit with
 *   a larger one is refused when it is loaded. Its index is the number of
 *   int parameters of the inner Solver.
 *
 * dblUpCutOff is passed on, less the constant of the Objective, only for a
 * unit of one module without a design, the value of the inner Solver being
 * that of the unit only then.
 * @{ */

 void set_par( idx_type par , int value ) override;

 void set_par( idx_type par , double value ) override;

 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type get_num_int_par( void ) const override;

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override;

 [[nodiscard]] idx_type get_num_str_par( void ) const override;

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 /// constructor with the classname of the inner Solver
 explicit ConversionUnitDPSolver( const std::string & inner );

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE PART OF THE CLASS ---------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 /// what a Variable of the unit is
 struct VarRole {
  char kind;  ///< 'y' continuous of an instant, 'u', 'v', 'w', 'x' or 'h'
              ///< (a power delivered from before the horizon)
  Index t;    ///< the instant
  Index j;    ///< the position in y_t
  double val; ///< the value of a power delivered from before the horizon
  };

 /// a polytope of (1): its vertices, row after row
 struct Poly {
  Index nv = 0;               ///< the number of vertices, 0 if empty
  std::vector< double > V;    ///< nv x D coordinates
  };

 void load_unit( void );        ///< reads the rows, builds the polytopes
 void load_costs( void );       ///< reads the Objective
 void load_fixings( void );     ///< reads the fixed Variable
 void price( void );            ///< computes (1) and (2)
 void build_proxies( void );    ///< builds the ThermalUnitBlock(s)
 void delete_proxies( void );   ///< deletes them
 void push_costs( void );       ///< passes (2) on to the proxies
 /// fixes the commitment of the proxy k, with the fixings fix of a node
 bool push_fixings( Index k , const std::vector< int > & fix );

 /// solves the class k, by branching on the runs of one instant if needed
 int solve_class( Index k , bool changedvars , double & val , double & lb );

 void capture( Index k );      ///< the schedule of the proxy k
 bool process_modifications( void );  ///< true if anything changed
 int guts_of_process( const Modification * mod );  ///< 0 / 1 / 2 / 3

 /// enumerates the vertices of the polytope of the halfspaces H
 Index make_poly( Index D , const std::vector< double > & lb ,
                  const std::vector< double > & ub ,
                  const std::vector< double > & H );

 /// the number of modules of the two classes for the design x
 void classes_of( double x , double & nA , double & nB ) const;

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE FIELDS --------------------------------*/
/*--------------------------------------------------------------------------*/

 std::string f_inner_name;                    ///< classname of the inner
 std::array< Solver * , 2 > f_inner{};        ///< inner Solver per class
 std::array< ThermalUnitBlock * , 2 > f_proxy{};  ///< their Block
 std::array< std::array< std::vector< double > , 4 > , 2 > f_pushed;
                                              ///< the costs (2) passed on

 int f_max_vertices = 1000;                   ///< intMaxVertices
 double f_up_cut;                             ///< dblUpCutOff

 bool f_loaded = false;      ///< the unit has been loaded
 bool f_costs_ok = false;    ///< the Objective has been read
 bool f_fix_ok = false;      ///< the fixings have been read

 Index f_T = 0;              ///< time horizon
 Index f_N = 1;              ///< number of modules
 Index f_t0 = 0;             ///< first free instant
 Index f_minup = 1;          ///< minimum up time
 Index f_mindown = 1;        ///< minimum down time
 int f_tau0 = 0;             ///< initial up/down time
 Index f_init_on = 0;        ///< modules on before the horizon
 bool f_w0_forbidden = false;  ///< no shut-down at 0
 char f_design = 0;          ///< design mode
 double f_xlo = 0;           ///< bounds of the design
 double f_xhi = 0;
 int f_xfix = -1;            ///< fixed design, -1 if none
 bool f_quad = false;        ///< some power has a quadratic cost

 std::unordered_map< const void * , VarRole > f_role;  ///< by Variable
 std::vector< std::vector< ColVariable * > > f_loc;     ///< y_t
 std::vector< std::array< Index , 4 > > f_pid;          ///< polytopes
 std::vector< Poly > f_polys;                           ///< the polytopes
 std::map< std::vector< double > , Index > f_poly_of;   ///< by halfspaces
 std::map< std::vector< double > , Index > f_poly_byv;  ///< by vertices
 std::vector< ColVariable * > f_head;                   ///< heads
 ColVariable * f_x = nullptr;                           ///< design

 std::vector< std::vector< double > > f_pi;    ///< \pi_t
 std::vector< double > f_alpha;                ///< \alpha_t
 std::vector< double > f_cu , f_cv , f_cw;     ///< c_t, c^su_t, c^sd_t
 double f_cx = 0;                              ///< c^inv
 double f_const = 0;                           ///< constant of the value

 std::vector< std::array< double , 4 > > f_E;  ///< e^\sigma_t
 std::vector< std::array< double , 4 > > f_arg;  ///< argmin: vertex index,
                                                 ///< or the power if quad
 std::vector< int > f_fix;   ///< fixed commitment: -1 no, 0 off, 1 on
 std::array< std::vector< bool > , 2 > f_ourfix;  ///< fixed by the Solver
 std::vector< double > f_delta;  ///< delta_t > 0 of a run of one instant
 std::array< std::vector< char > , 2 > f_sched;  ///< the schedules

 int f_status = kError;      ///< of the last compute()
 bool f_has_sol = false;
 double f_lb;
 double f_val;
 double f_xsol = 0;          ///< the design of the schedule
 std::array< double , 2 > f_n{};  ///< the modules of the two classes
 bool f_pool = false;        ///< the pool of the inner Solver is used

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( ConversionUnitDPSolver ) )

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS ConversionUnitExtDPSolver ---------------------*/
/*--------------------------------------------------------------------------*/
/// the run-length dynamic programming Solver of a ConversionUnitBlock
/** The ConversionUnitExtDPSolver is the ConversionUnitDPSolver whose inner
 * Solver is a ThermalUnitExtDPSolver, i.e., which solves the
 * ThermalUnitBlock with the costs (2) of the file comment by its states
 * indexed by the length of the current on-run, with its domination, its
 * completion bound and its cut-off [see ThermalUnitExtDPSolver]; its
 * parameters are those of the inner Solver, plus intMaxVertices. */

class ConversionUnitExtDPSolver : public ConversionUnitDPSolver
{

 public:

 /// constructor: the inner Solver is a ThermalUnitExtDPSolver
 ConversionUnitExtDPSolver( void )
  : ConversionUnitDPSolver( "ThermalUnitExtDPSolver" ) {}

 ~ConversionUnitExtDPSolver() override = default;

 private:

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( ConversionUnitExtDPSolver ) )

}  // end( namespace SMSpp_di_unipi_it )

#endif  /* ConversionUnitDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File ConversionUnitDPSolver.h --------------------*/
/*--------------------------------------------------------------------------*/
