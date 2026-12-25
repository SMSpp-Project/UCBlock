/*--------------------------------------------------------------------------*/
/*------------------------- File ThermalUnitBlock.h ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class ThermalUnitBlock, which derives from UnitBlock
 * [see UnitBlock.h], in order to define a "reasonably standard" thermal unit
 * of a Unit Commitment Problem. A ThermalUnitBlock corresponds to a single
 * electrical generator.
 *
 * \author Tiziano Bacci \n
 *         Istituto di Analisi di Sistemi e Informatica "Antonio Ruberti" \n
 *         Consiglio Nazionale delle Ricerche \n
 *
 * \author Rafael Durbano Lobato \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Ali Ghezelsoflu \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Tiziano Bacci, Rafael Durbano Lobato,
 *                      Antonio Frangioni, Ali Ghezelsoflu, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __ThermalUnitBlock
 #define __ThermalUnitBlock
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <atomic>

#include <map>

#include <set>

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "OneVarConstraint.h"

#include "FRealObjective.h"

#include "DQuadFunction.h"

#include "UnitBlock.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS ThermalUnitBlock ---------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// implementation of the Block concept for a thermal unit
/** The ThermalUnitBlock class derives from UnitBlock and implements a
 * "reasonably standard" thermal unit of a Unit Commitment problem, i.e., one
 * electrical generator (a nuclear, coal, lignite, gas, combined cycle or oil
 * plant, as well as a plant burning biomass, whose pollutant factors in the
 * UCBlock are then zero). Its operation over the instants \f$ \mathcal{T} =
 * \{ 0 , \ldots , T - 1 \} \f$ is described by a binary commitment
 * \f$ u_t \f$, binary start-up and shut-down indicators \f$ v_t \f$ and
 * \f$ w_t \f$, the active power \f$ p^{ac}_t \geq 0 \f$ and, if the UCBlock
 * requires them, the primary and secondary spinning reserves
 * \f$ p^{pr}_t \geq 0 \f$ and \f$ p^{sc}_t \geq 0 \f$. Its rows are (i) the
 * minimum up and down times, with the initial state, (ii) the minimum and
 * maximum power, which depend on the availability and on the limits at the
 * start-up and at the shut-down, (iii) the ramp-up and ramp-down limits, (iv)
 * the bounds on the reserves, and (v) a separable convex quadratic cost. They
 * are given in generate_abstract_constraints() and generate_objective(), in
 * each of the seven formulations that generate_abstract_variables() selects.
 * These are also the rows that the dynamic programming Solvers
 * ThermalUnitDPSolver and ThermalUnitExtDPSolver solve exactly, with the
 * exceptions listed in ThermalUnitDPSolverBase.h (a ReferenceSchedule and
 * the fixings of Variable other than the commitment and the design, which
 * they refuse). How the unit is composed with the other
 * Blocks of a UCBlock (balance of the injections, reserve, inertia and
 * pollutant requirements, copies and design of the unit) is described in
 * \ref ucblock_model.
 *
 * The rows come from the literature, one family of formulations at a time.
 * The variables of the 3bin formulation and the logical row (1) are those of
 *
 *  L.L. Garver "Power Generation Scheduling by Integer Programming -
 *  Development of Theory" Transactions of the AIEE, Part III 81(3), 730 -
 *  734, 1962
 *
 * the minimum up and down time rows (2), (3) are those of
 *
 *  D. Rajan, S. Takriti "Minimum Up/Down Polytopes of the Unit Commitment
 *  Problem with Start-Up Costs" IBM Research Report RC23628, 2005
 *
 * the ramp rows (11) of the 3bin formulation are those of
 *
 *  J.M. Arroyo, A.J. Conejo "Optimal Response of a Thermal Unit to an
 *  Electricity Spot Market" IEEE Transactions on Power Systems 15(3), 1098 -
 *  1104, 2000
 *
 *  M. Carrion, J.M. Arroyo "A Computationally Efficient Mixed-Integer
 *  Linear Formulation for the Thermal Unit Commitment Problem" IEEE
 *  Transactions on Power Systems 21(3), 1371 - 1378, 2006
 *
 * the maximum power rows (20)-(23) are those of
 *
 *  G. Morales-Espana, J.M. Latorre, A. Ramos "Tight and Compact MILP
 *  Formulation for the Thermal Unit Commitment Problem" IEEE Transactions
 *  on Power Systems 28(4), 4897 - 4908, 2013
 *
 *  C. Gentile, G. Morales-Espana, A. Ramos "A Tight MIP Formulation of the
 *  Unit Commitment Problem with Start-Up and Shut-Down Constraints" EURO
 *  Journal on Computational Optimization 5(1-2), 177 - 201, 2017
 *
 * the ramp rows (12), (13) of the T formulation are those of
 *
 *  P. Damci-Kurt, S. Kucukyavuz, D. Rajan, A. Atamturk "A Polyhedral Study
 *  of Production Ramping" Mathematical Programming 158(1-2), 175 - 205, 2016
 *
 * its maximum power rows (24)-(26) are those of
 *
 *  J. Ostrowski, M.F. Anjos, A. Vannelli "Tight Mixed Integer Linear
 *  Programming Formulations for the Unit Commitment Problem" IEEE
 *  Transactions on Power Systems 27(1), 39 - 46, 2012
 *
 *  K. Pan, Y. Guan "A Polyhedral Study of the Integrated Minimum-Up/-Down
 *  Time and Ramping Polytope" arXiv:1604.02184, 2016
 *
 * and the T formulation as a whole is the one of
 *
 *  B. Knueven, J. Ostrowski, J.-P. Watson "On Mixed-Integer Programming
 *  Formulations for the Unit Commitment Problem" INFORMS Journal on
 *  Computing 32(4), 857 - 876, 2020, doi:10.1287/ijoc.2019.0944
 *
 * whose rows (38), (40), (41) are (24), (25), (26) with data constant in
 * time. The state-space graph of the runs on and off of the unit, on which
 * the dynamic programming Solvers work, is that of
 *
 *  A. Frangioni, C. Gentile "Solving Nonlinear Single-Unit Commitment
 *  Problems with Ramping Constraints" Operations Research 54(4), 767 - 775,
 *  2006
 *
 * and the pt, DP and SU formulations, which describe a schedule as a path
 * in it (with the rows (4)-(10), (14)-(16) and (27)), are those of
 *
 *  T. Bacci, A. Frangioni, C. Gentile, K. Tavlaridis-Gyparakis "New
 *  Mixed-Integer Nonlinear Programming Formulations for the Unit Commitment
 *  Problems with Ramping Constraints" Operations Research 72(5), 2153 -
 *  2167, 2024, doi:10.1287/opre.2023.2435
 *
 * while the SD and SUSD formulations, the symmetric counterpart of the SU
 * one and the combination of the two, are those of
 *
 *  T. Bacci, A. Frangioni, C. Gentile "Start-Up/Shut-Down MINLP
 *  Formulations for the Unit Commitment with Ramp Constraints" in Graphs
 *  and Combinatorial Optimization: from Theory to Applications, C. Gentile,
 *  G. Stecca, P. Ventura (eds.), AIRO Springer Series 5, 335 - 347, 2021,
 *  doi:10.1007/978-3-030-63072-0_26
 *
 * the SUSD one with, in addition, the ramp rows over several steps, which
 * extend the single-step ones of the paper. In the pt, SU, SD and SUSD
 * formulations the maximum power rows (27) cap every instant of a run, the
 * first and the last included, by the start-up and shut-down limits and by
 * every maximum power met along the run, each carried by the ramps, and
 * are thus stronger than those of the two papers [see
 * generate_abstract_constraints()]. Finally, the perspective cuts (33) are
 * those of
 *
 *  A. Frangioni, C. Gentile "Perspective Cuts for a Class of Convex 0-1
 *  Mixed Integer Programs" Mathematical Programming 106(2), 225 - 236, 2006
 *
 *  A. Frangioni, C. Gentile, F. Lacalandra "Tighter Approximated MILP
 *  Formulations for Unit Commitment Problems" IEEE Transactions on Power
 *  Systems 24(1), 105 - 113, 2009
 *
 * All the data of the unit are given per instant, and no length of the time
 * step appears in any row. Thus, a ramp is the largest change of the active
 * power between two consecutive instants (a gradient in MW/h times the length
 * of the step, in hours) and a minimum up or down time is a number of
 * instants (a duration in hours is rounded up to an integer number of
 * instants). In particular, a unit started at \f$ s \f$ satisfies a minimum
 * up time \f$ \tau^+ \f$ if it is on at \f$ s , \ldots , s + \tau^+ - 1 \f$.
 * Similarly, every cost is the cost of one instant: a cost per MWh, per hour
 * or per MW\f$ {}^2 \f$h is multiplied by the length of the step beforehand,
 * and the quadratic cost is \f$ a_t ( p^{ac}_t )^2 \f$, with no factor
 * \f$ 1/2 \f$. With a step of \f$ \Delta t \f$ hours, a linear cost
 * \f$ C_t \f$ per MWh, a fixed cost \f$ C^{fx}_t \f$ per hour on, a quadratic
 * cost \f$ \frac{1}{2} Q_t ( p^{ac}_t )^2 \f$ per hour and a start-up cost
 * \f$ C^{st}_t \f$ per start-up are therefore given as
 * \f[
 *   b_t = C_t \Delta t \; , \qquad c_t = C^{fx}_t \Delta t \; , \qquad
 *   a_t = \tfrac{1}{2} Q_t \Delta t \; , \qquad c^{su}_t = C^{st}_t \; ,
 * \f]
 * i.e., LinearTerm, ConstTerm, QuadTerm and StartUpCost (see deserialize()).
 * The fixed consumption \f$ P^{au}_t \f$ of an off unit enters only the
 * balance of the UCBlock, where the unit injects
 * \f$ p^{ac}_t - P^{au}_t ( 1 - u_t ) \f$, and no cost of the unit is charged
 * on it. In the same way, the inertia \f$ h^u_t u_t \f$ of the unit enters
 * only the inertia requirement of the UCBlock (see "InertiaCommitment" in
 * deserialize()).
 *
 * The cost of a start-up at \f$ t \f$ after \f$ d \f$ instants off is
 * \f$ c^{su}_t + \kappa_{s(d)} \f$, where the start-up tiers
 * \f$ ( L_s , \kappa_s ) \f$, \f$ s = 1 , \ldots , S \f$, of the unit
 * (none by default, see "StartUpTierDelay" in deserialize()) have increasing
 * delays \f$ L_1 < \ldots < L_S \f$ and nondecreasing costs, and
 * \f$ s(d) = \max\{ s : L_s \leq d \} \f$ (1 if \f$ d < L_1 \f$), the tier
 * \f$ S \f$ being the cold start. Any off-time-dependent cost of the
 * literature, such as \f$ a + b ( 1 - e^{-d / \theta} ) \f$, is a table of
 * tiers once sampled at the integer durations. In the pt, DP, SU, SD and SUSD
 * formulations the cost of the tier is on the arc \f$ y^{kh}_- \f$ of the
 * off run, which knows its duration; in the 3bin and T formulations it is
 * given by the matching variables \f$ \mu_{t' t} \geq 0 \f$ of a shut-down
 * at \f$ t' \f$ and a start-up at \f$ t \f$ with
 * \f$ \tau^- \leq t - t' < L_S \f$ of
 *
 *  B. Knueven, J. Ostrowski, J.-P. Watson "A novel matching formulation for
 *  startup costs in unit commitment" Mathematical Programming Computation
 *  12(2), 225 - 248, 2020
 *
 * with the rows \f$ \sum_{t'} \mu_{t' t} \leq v_t \f$ and
 * \f$ \sum_t \mu_{t' t} \leq w_{t'} \f$, the start-up variable paying
 * \f$ c^{su}_t + \kappa_S \f$ and \f$ \mu_{t' t} \f$ paying
 * \f$ \kappa_{s(t - t')} - \kappa_S \leq 0 \f$, or, with the bit SUTypes
 * of the formulation, by the start-up type indicators of
 *
 *  G. Morales-Espana, J. M. Latorre, A. Ramos "Tight and Compact MILP
 *  Formulation for the Thermal Unit Commitment Problem" IEEE Transactions on
 *  Power Systems 28(4), 4897 - 4908, 2013
 *
 * one variable \f$ \eta^s_t \geq 0 \f$ for each tier \f$ s < S \f$, with
 * \f$ \eta^s_t \leq \sum_{t - t' \in W_s} w_{t'} \f$ over the durations
 * \f$ W_s \f$ of the tier and \f$ \sum_s \eta^s_t \leq v_t \f$, fewer
 * variables and a weaker relaxation. Both are exact because the costs are
 * nondecreasing in the delay; the shut-down of a unit off before the horizon
 * is at \f$ \tau_0 \f$ (see "InitUpDownTime"). The relaxation does not
 * tell the time of a MILP solver: on a NuclearUnitBlock of 48 instants with
 * the default rows of its rules, T with the matching variables and no
 * Perspective Cuts took Gurobi over 100 seconds, against a few with
 * SUTypes or with PCuts.
 *
 * Several features of a thermal unit are not represented, and we list them
 * here once. (i) Only the separable convex quadratic function of
 * generate_objective() is available as the cost of the power: a cost given as
 * the maximum of affine functions, and a quadratic form coupling different
 * instants, are not supported. (ii) The cost of the tier of a start-up does
 * not depend on the instant of the start-up, and the delays of the tiers
 * cannot change once the unit is loaded. (iii) The spinning reserves are
 * continuous quantities bounded by a fraction of the active power and by
 * the ramps (cf. generate_abstract_constraints()). Hence, reserves offered
 * in fixed amounts in discrete reserve states, a secondary reserve that
 * requires the primary one, a minimum duration of a reserve once it is
 * offered, a change of the output forced by the start of a reserve, and
 * different reserve amounts in different power bands are not represented.
 * (iv) A limit on the number of start-ups, the modulation and stability
 * rules and the deep decreases are not rows of a ThermalUnitBlock; a thermal
 * unit subject to them (nuclear or not) is a NuclearUnitBlock (with
 * "DayLength" equal to the horizon for a limit over the whole horizon).
 * (v) A unit whose power is nonpositive, such as a synchronous condenser
 * that only consumes its rotating losses (and the energy of a start-up),
 * cannot be described, since MinPower, MaxPower, InitialPower and
 * \f$ p^{ac}_t \f$ are nonnegative. Yet, its inertia (but
 * not its consumption) can be described by a unit with MinPower = MaxPower =
 * 0, InertiaCommitment set to its contribution, ConstTerm set to its rotating
 * cost and StartUpCost to the cost of a start-up. Of course, this omits the
 * energy that the unit draws from the grid, both at the instants in which it
 * is on and at a start-up. (vi) A fictitious unit covering any imbalance at a
 * high cost is a SlackUnitBlock rather than a ThermalUnitBlock. */

class ThermalUnitBlock : public UnitBlock
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*----------------------------- CONSTANTS ----------------------------------*/

 /// mask for the bits 0 - 2 of AR, i.e., the formulation code
 static constexpr unsigned char FormMsk = 7;

 /// mask for the bit 3 (8) of AR, == 1 if the perspective cuts are used
 static constexpr unsigned char PCuts = 8;

 /// mask for the bit 4 (16) of AR, == 1 if v_t and w_t are continuous
 static constexpr unsigned char ZWCont = 16;

 /// bit 18 of the formulation int, that puts the reserves in the rows of
 /// the T formulation; it is not kept in AR, and the derived classes that
 /// read other bits of the same int leave it free [see NuclearUnitBlock]
 static constexpr int TRes = 262144;

 /// bit 23 of the formulation int, that gives the start-up tiers of the
 /// 3bin and T formulations by the start-up type indicators instead of the
 /// matching variables; it is not kept in AR, and the other formulations
 /// ignore it [see the class documentation]
 static constexpr int SUTypes = 1 << 23;

 /// bit 24 of the formulation int, that makes the DP formulation restricted
 /** The formulation begins with the arcs of two paths of the graph, that
  * of the minimum commitment and that of the unit always on, and
  * generate_dynamic_variables() adds those of the paths of the schedules
  * it is given, with their powers and their rows. The bit is not kept in
  * AR; it requires the DP formulation and a unit without start-up tiers
  * (and, in a NuclearUnitBlock, none of the rows of the runs, see
  * RunReach). NuclearUnitBlock reads the bits 5 - 17, 19 - 22 and 25 of
  * the same int, ThermalUnitBlock the bits 0 - 4, 18, 23 and 24 [see
  * FormBits and NuclearUnitBlock::NuclearFormBits, which a static_assert
  * keeps apart]. */
 static constexpr int DPRestr = 1 << 24;

 /// the bits of the formulation int that ThermalUnitBlock reads, which a
 /// derived class that reads others of the same int leaves free
 static constexpr int FormBits = FormMsk | PCuts | ZWCont | TRes | SUTypes |
                                 DPRestr;

 /// the "three binaries" (3bin) formulation is used
 static constexpr unsigned char tbinForm = 0;

 /// the T formulation is used
 static constexpr unsigned char TForm = 1;

 /// the p_t formulation is used
 static constexpr unsigned char ptForm = 2;

 /// the "dynamic programming" (DP) formulation is used
 static constexpr unsigned char DPForm = 3;

 /// the "start-up" (SU) formulation is used
 static constexpr unsigned char SUForm = 4;

 /// the "shut-down" (SD) formulation is used
 static constexpr unsigned char SDForm = 5;

 /// the "start-up shut-down" (SUSD) formulation is used
 static constexpr unsigned char SUSDForm = 6;

 /// the distance from 0 or 1 up to which a commitment is integer, the
 /// default integrality tolerance of a MILP solver [see set_path_solution()
 /// and set_tier_solution()]
 static constexpr double IntTol = 1e-5;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 * @{ */

 /// constructor, takes the father block
 /** Constructor of ThermalUnitBlock, taking possibly a pointer of its father
  * Block. */

 explicit ThermalUnitBlock( Block * f_block = nullptr )
  : UnitBlock( f_block ) {}

/*--------------------------------------------------------------------------*/
 /// destructor of ThermalUnitBlock

 virtual ~ThermalUnitBlock() override;

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 * @{ */

 /// extends Block::deserialize( netCDF::NcGroup )
 /** Extends Block::deserialize( netCDF::NcGroup ) to the specific format of
  * the ThermalUnitBlock. Besides the mandatory "type" attribute of any
  * :Block, the group must contain all the data required by the base
  * UnitBlock, as described in the comments to UnitBlock::deserialize(
  * netCDF::NcGroup ), to which we refer for the dimensions "TimeHorizon"
  * (\f$ T \f$), "NumberIntervals" and "ChangeIntervals".
  *
  * Every time-dependent datum below is a netCDF::NcDouble variable that is
  * either of size 1, and then it has the same value at every instant, or
  * indexed over "NumberIntervals" (or over "TimeHorizon" if
  * "NumberIntervals" is not given), and then its entry \f$ i \f$ is the
  * value at every instant \f$ t \f$ with ChangeIntervals[ \f$ i - 1 \f$ ]
  * \f$ < t \leq \f$ ChangeIntervals[ \f$ i \f$ ], with ChangeIntervals[
  * -1 ] = -1 and the last entry taken as \f$ T - 1 \f$ ("ChangeIntervals"
  * is not read if NumberIntervals \f$ \leq 1 \f$
  * or NumberIntervals \f$ \geq T \f$). Each such datum is expanded to one
  * value per instant when it is read, and we denote by the index \f$ t \f$
  * the value at the instant \f$ t \in \mathcal{T} \f$. All the data are
  * per instant (see the class documentation). The group contains:
  *
  * - The variable "MaxPower", the nominal maximum active power
  *   \f$ \hat P^{mx}_t \f$ of the unit. It is mandatory.
  *
  * - The variable "MinPower", the nominal minimum active power
  *   \f$ \hat P^{mn}_t \f$ of the unit when it is on, with
  *   \f$ 0 \leq \hat P^{mn}_t \leq \hat P^{mx}_t \f$. It is optional with
  *   default 0.
  *
  * - The variable "Availability", the availability \f$ \chi_t \in [ 0 , 1 ]
  *   \f$ of the unit (0 meaning, e.g., an outage or a maintenance). It is
  *   optional with default 1. The operational bounds of the active
  *   power, which are the ones all the rows use, are
  *   \f[
  *     P^{mx}_t = \chi_t \hat P^{mx}_t \; , \qquad
  *     P^{mn}_t = \hat P^{mn}_t \;\text{ if } \chi_t > 0 \; , \quad
  *     P^{mn}_t = 0 \;\text{ if } \chi_t = 0 \; ;
  *   \f]
  *   in particular, at an instant with \f$ \chi_t = 0 \f$ the unit may be
  *   on (if it cannot shut down, e.g.) with \f$ p^{ac}_t = 0 \f$, and it
  *   then pays \f$ c_t \f$ and gives its inertia \f$ h^u_t \f$.
  *
  * - The variables "DeltaRampUp" and "DeltaRampDown", the ramp-up limit
  *   \f$ \Delta^+_t \geq 0 \f$ and the ramp-down limit
  *   \f$ \Delta^-_t \geq 0 \f$, i.e., the largest increase and decrease of
  *   the active power from \f$ t - 1 \f$ to \f$ t \f$ (from InitialPower
  *   if \f$ t = 0 \f$); a ramp 0 keeps the power of an on unit constant.
  *   Each is optional: if it is not given there are no ramp rows of that
  *   kind (get_delta_ramp_up() and get_delta_ramp_down() then return an
  *   empty vector, and their versions for one instant \f$ t \f$ return
  *   \f$ \hat P^{mx}_t \f$; the dynamic programming Solvers take a
  *   ramp no move exceeds, see ThermalUnitDPSolverBase).
  *
  * - The variable "StartUpLimit", the start-up limit \f$ P^{su}_t \f$,
  *   i.e., the largest active power at the instant \f$ t \f$ when the unit
  *   starts up at \f$ t \f$, and the variable "ShutDownLimit", the
  *   shut-down limit \f$ P^{sd}_t \f$, i.e., the largest active power at
  *   the instant \f$ t - 1 \f$ when the unit shuts down at \f$ t \f$ (is on
  *   at \f$ t - 1 \f$ and off at \f$ t \f$). Both are optional, with
  *   default the minimum power of the instant they cap (\f$ P^{mn}_t \f$
  *   and \f$ P^{mn}_{t - 1} \f$, \f$ P^{mn}_0 \f$ for \f$ P^{sd}_0 \f$,
  *   which caps InitialPower: the unit starts up and shuts down at its
  *   minimum power), which follows the availability when it changes [see
  *   set_availability()], and each must lie between the bounds of the same
  *   instant: \f$ P^{su}_t \in [ P^{mn}_t , P^{mx}_t ] \f$ and
  *   \f$ P^{sd}_t \in [ P^{mn}_{t - 1} , P^{mx}_{t - 1} ] \f$
  *   (\f$ [ P^{mn}_0 , P^{mx}_0 ] \f$ at \f$ t = 0 \f$).
  *
  * - The variables "PrimaryRho" and "SecondaryRho", the largest fractions
  *   \f$ \rho^{pr}_t \f$ and \f$ \rho^{sc}_t \f$ of the active power that
  *   the unit can offer as primary and secondary spinning reserve. Each is
  *   optional; if it is not given, or it is zero at every instant, the unit
  *   offers no reserve of that kind and has no variable for it. Both are
  *   ignored if ignore_reserve() has been called.
  *
  * - The variables "PrimarySpinningReserveCost" and
  *   "SecondarySpinningReserveCost", the costs \f$ c^{pr}_t \f$ and
  *   \f$ c^{sc}_t \f$ of one unit of reserve (typically the opposite of a
  *   multiplier of the reserve requirement of the UCBlock, hence possibly
  *   negative; no sign is checked). Each is optional with default 0, the
  *   fractions \f$ \rho^{pr}_t \f$ and \f$ \rho^{sc}_t \f$ being no
  *   price; whether a reserve whose cost is 0 is in the Objective is
  *   decided by the Configuration of generate_objective().
  *
  * - The variables "QuadTerm", "LinearTerm" and "ConstTerm", the
  *   coefficients \f$ a_t \geq 0 \f$, \f$ b_t \f$ and \f$ c_t \f$ of the
  *   cost \f$ a_t ( p^{ac}_t )^2 + b_t p^{ac}_t + c_t u_t \f$ of the unit at
  *   the instant \f$ t \f$; each is optional with default 0.
  *
  * - The variable "StartUpCost", the cost \f$ c^{su}_t \f$ of a start-up
  *   at the instant \f$ t \f$, and the variable "ShutDownCost", the cost
  *   \f$ c^{sd}_t \f$ of a shut-down at \f$ t \f$; both are optional with
  *   default 0, and if "ShutDownCost" is absent or zero at every
  *   instant the Objective has no shut-down term.
  *
  * - The dimension "NumberStartUpTiers" \f$ S \f$ and the variables
  *   "StartUpTierDelay", of type netCDF::NcUint, and "StartUpTierCost",
  *   both indexed over it: the delays \f$ L_1 < \ldots < L_S \f$, in
  *   instants and with \f$ L_1 \geq 1 \f$, and the costs
  *   \f$ \kappa_1 \leq \ldots \leq \kappa_S \f$ of the start-up tiers, a
  *   start-up at \f$ t \f$ after \f$ d \f$ instants off costing
  *   \f$ c^{su}_t + \kappa_{s(d)} \f$ (see the class documentation); a cost
  *   may be negative or zero. They are optional: with no
  *   "NumberStartUpTiers" (or \f$ S = 0 \f$) the start-up cost is
  *   \f$ c^{su}_t \f$, and the two variables are required otherwise;
  *   std::invalid_argument is thrown if the delays are not increasing or the
  *   costs decrease. A unit off before the horizon has been off for
  *   \f$ - \tau_0 \f$ instants at 0 (see "InitUpDownTime"), so that the
  *   default \f$ \tau_0 = - \tau^- \f$ makes it a hot unit, and a cold one
  *   needs \f$ \tau_0 \leq - L_S \f$.
  *
  * - The variable "ReactiveLinearTerm", the coefficient \f$ b^q_t \f$ of
  *   the reactive power in the Objective (see set_reactive_linear_term());
  *   optional with default 0.
  *
  * - The scalar variable "InitialPower", the active power \f$ p_{-1} \f$
  *   of the unit at the instant \f$ -1 \f$, before the horizon; optional with
  *   default 0, and nonnegative. It is used only if the unit is
  *   on before the horizon (InitUpDownTime \f$ > 0 \f$), and then it is
  *   meant to lie in \f$ [ \hat P^{mn}_0 , \hat P^{mx}_0 ] \f$: a smaller
  *   value is raised to \f$ \hat P^{mn}_0 \f$ with a warning (also when
  *   \f$ \chi_0 = 0 \f$), and a larger one is kept, with a warning. With the
  *   ramps, generate_abstract_constraints() also requires
  *   \f$ p_{-1} + \Delta^+_0 \geq P^{mn}_0 \f$ and
  *   \f$ p_{-1} - \Delta^-_0 \leq P^{mx}_0 \f$.
  *
  * - The scalar variable "InitUpDownTime", of type netCDF::NcInt, the
  *   number \f$ \tau_0 \f$ of instants the unit has been on
  *   (\f$ \tau_0 > 0 \f$) or off (\f$ \tau_0 \leq 0 \f$, for
  *   \f$ - \tau_0 \f$ instants) before the instant 0; \f$ \tau_0 = 0 \f$
  *   means that the unit has shut down at the beginning of the instant 0.
  *   It is optional with default \f$ - \tau^- \f$ if InitialPower is
  *   0 and \f$ \tau^+ \f$ otherwise. A unit with a nonzero InvestmentCost
  *   must have \f$ \tau_0 < 0 \f$.
  *
  * - The scalar variables "MinUpTime" and "MinDownTime", of type
  *   netCDF::NcUint, the minimum up time \f$ \tau^+ \f$ and the minimum
  *   down time \f$ \tau^- \f$, i.e., the least number of consecutive
  *   instants the unit stays on after a start-up and off after a shut-down.
  *   Both are optional with default 1, and a value 0 is taken as 1
  *   (starting up and shutting down at the same instant never pays). The
  *   minimum up time is taken at most \f$ T + \max\{ 1 , \tau_0 \} \f$ if
  *   the unit is on before the horizon and at most \f$ T + 1 \f$ otherwise,
  *   the minimum down time at most \f$ T + \max\{ 1 , - \tau_0 \} \f$ if
  *   the unit is off before the horizon and at most \f$ T + 1 \f$
  *   otherwise: the bound already means that the unit never switches within
  *   the horizon, and a larger value means the same.
  *
  * - The variable "FixedConsumption", the power \f$ P^{au}_t \geq 0 \f$
  *   that the unit draws when it is off at the instant \f$ t \f$: the
  *   UCBlock counts the injection \f$ p^{ac}_t - P^{au}_t ( 1 - u_t ) \f$
  *   of the unit, and no cost of the unit is charged on it. Optional with
  *   default 0; a negative value is rejected.
  *
  * - The variable "InertiaCommitment", the inertia \f$ h^u_t \f$ that the
  *   unit gives when it is on at the instant \f$ t \f$, i.e., the
  *   coefficient of \f$ u_t \f$ in the inertia requirement of the UCBlock;
  *   optional with default 0. For a synchronous machine with inertia
  *   constant \f$ H \f$ (in s) and rated power \f$ \hat P^{mx}_t \f$ a
  *   usual value is \f$ h^u_t = 1.2 \, H \hat P^{mx}_t \f$, the factor
  *   1.2 converting the active into the apparent power under a constant
  *   phase angle (see \ref ucblock_model); the contribution does not
  *   depend on the availability of the unit nor on its active power.
  *
  * - The variables "MaxReactivePower", "MinReactivePower",
  *   "MaxReactivePowerOn" and "MinReactivePowerOn", used only when the
  *   UCBlock has the reactive power (an AC network): the reactive power
  *   \f$ q_t \f$ of the unit, negative when it is absorbed, satisfies
  *   \f$ Q^{mn}_t + Q^{mn,on}_t u_t \leq q_t \leq Q^{mx}_t +
  *   Q^{mx,on}_t u_t \f$ (see generate_abstract_constraints()). All are
  *   optional with default 0 (a vector that is zero at every instant
  *   is the same as an absent one). The variable "InitialReactivePower" is
  *   accepted and not read.
  *
  * - The variable "ReferenceSchedule", an active power \f$ \hat{p}_t \f$
  *   the unit is asked to follow; if it is given, the Objective has the
  *   term \f$ \sum_{ t \in \mathcal{T} } | p^{ac}_t - \hat{p}_t | \f$
  *   (see generate_objective()). Optional.
  *
  * - The scalar variable "FixToMaximum", of type netCDF::NcInt: if it is
  *   positive, the unit produces its operational maximum power at every
  *   instant, \f$ p^{ac}_t \geq P^{mx}_t \f$ (a negative value is taken as
  *   0). Optional with default 0.
  *
  * - The variables "MaxRampUpSteps" and "MaxRampDownSteps", the numbers
  *   \f$ J^\pm_t \f$ of ramp steps that the SUSD formulation bounds from
  *   each instant (see generate_abstract_constraints()), are computed by
  *   the ThermalUnitBlock (see compute_ramp_steps()) and cannot be given:
  *   the formulation reads \f$ T + 1 \f$ entries of them, one more than a
  *   datum indexed over the instants holds, hence a file that contains
  *   either of them is refused with an exception.
  *
  * - The scalar variable "InvestmentCost", the cost \f$ c^{inv} \f$ of
  *   building the unit: if it is nonzero, the unit has a binary design
  *   variable \f$ x \f$, it can be on only if it is built
  *   (\f$ u_t \leq x \f$), and the Objective has the term
  *   \f$ c^{inv} x \f$. Optional with default 0. A continuous
  *   design, "MaxCapacityDesign" or "MinCapacityDesign", is rejected with an
  *   exception, since it would multiply the binary commitment in the
  *   maximum power rows: a unit that may be built is described by
  *   "InvestmentCost", a fleet of identical modules committed together by
  *   "Scale", an integer number of modules committed independently by as
  *   many ThermalUnitBlock, each with "InvestmentCost".
  *
  * - The scalar variable "Capacity", the capacity the user may install,
  *   which is stored and returned by get_capacity() and is not used in any
  *   row. Optional with default 0.
  *
  * - The scalar variable "Scale", the number of copies \f$ \sigma \f$ of
  *   the unit (see UnitBlock::deserialize() and UnitBlock::replicate());
  *   optional with default 1. A unit with \f$ \sigma = N \f$ is a fleet of
  *   \f$ N \f$ identical modules, whose data (powers, ramps, limits, costs,
  *   InvestmentCost) are those of one module: \f$ \sigma \f$ is the weight
  *   of the Objective and of the Variable of the unit, which multiplies its
  *   Objective and its terms in the linking rows of the UCBlock (see \ref
  *   ucblock_model). The
  *   commitment, start-up and shut-down variables are those of one module
  *   and are shared by the \f$ N \f$ modules, which are therefore all on or
  *   all off at every instant.
  *
  * A ThermalUnitBlock has no capacity multiplier \f$ \kappa \f$:
  * get_kappa() returns 1, and a variable "Kappa" in the group is not read.
  */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/

 /// extends UnitBlock::expected_dims()

 std::vector< std::string > expected_dims( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// extends UnitBlock::expected_vars()

 std::vector< std::string > expected_vars( void ) const override;

/*--------------------------------------------------------------------------*/
 /// generate the abstract variables of the ThermalUnitBlock
 /** Generates the abstract Variable of the ThermalUnitBlock and decides
  * which formulation is its abstract representation. The formulation is
  * given by an int \f$ wf \f$, read from \p stvv or, if \p stvv is
  * nullptr, from f_BlockConfig->f_static_variables_Configuration (if
  * f_BlockConfig exists): \f$ wf \f$ is the f_value of that Configuration
  * if it is a SimpleConfiguration< int >, and \f$ wf = 1 \f$ (the T
  * formulation with binary start-up and shut-down variables and no
  * perspective cuts) otherwise, also when a non-null \p stvv is of another
  * type.
  * The int is coded bit-wise: \f$ wf \,\&\, 7 \f$ (FormMsk) chooses the
  * formulation, among
  *
  * - 0 (tbinForm), the "three binaries" (3bin) formulation,
  *
  * - 1 (TForm), the T formulation,
  *
  * - 2 (ptForm), the pt formulation,
  *
  * - 3 (DPForm), the "dynamic programming" (DP) formulation,
  *
  * - 4 (SUForm), the "start-up" (SU) formulation,
  *
  * - 5 (SDForm), the "shut-down" (SD) formulation,
  *
  * - 6 (SUSDForm), the "start-up shut-down" (SUSD) formulation,
  *
  * a value 7 being rejected with an exception; the bit 3 (8, PCuts) adds the
  * perspective reformulation of the quadratic cost, with its variables;
  * the bit 4 (16, ZWCont) declares the start-up and shut-down variables
  * continuous in \f$ [ 0 , 1 ] \f$ instead of binary, which does not change
  * the optimum (the rows force them to be integer when the commitment is)
  * but may change the behavior of a Solver; the bit 18 (262144, TRes), allowed
  * only with the T formulation (an exception is thrown otherwise), puts
  * the spinning reserves in the rows of the T formulation that bound the
  * active power, which tightens the continuous relaxation and does not
  * change the optimum; the bit 23 (8388608, SUTypes) gives the start-up tiers
  * of the 3bin and T formulations by the start-up type indicators instead
  * of the matching variables, and the other formulations ignore it; the
  * bit 24 (16777216, DPRestr), allowed only with the DP formulation and for a
  * unit without start-up tiers (an exception is thrown otherwise), makes
  * the DP formulation restricted: its arc variables \f$ y_\pm^{hk} \f$,
  * the powers \f$ p_t^{hk} \f$, with PCuts the \f$ z_t^{hk} \f$, and the
  * rows of each run are dynamic, only
  * the arcs of the path of the minimum commitment and of that of the unit
  * always on are there at first (those of runs that no power satisfies left
  * out, and a path by the first run out of the source that some power
  * satisfies added if none of theirs is, so that the restricted
  * formulation is feasible whenever the DP one is), and
  * generate_dynamic_variables() adds the others. A negative value, or a
  * bit that neither this class nor a derived one reads, is refused with an
  * exception [see form_bits()]. The rows of each formulation are given in
  * generate_abstract_constraints().
  *
  * Let \f$ \tau_0 \f$, \f$ \tau^+ \f$ and \f$ \tau^- \f$ be InitUpDownTime,
  * MinUpTime and MinDownTime (see deserialize()). The first instant
  * \f$ t_0 \f$ (init_t) at which the commitment is free is
  * \f[
  *   t_0 = \min\{ T , \max\{ 0 , \tau^+ - \tau_0 \} \}
  *   \;\text{ if } \tau_0 > 0 \; , \qquad
  *   t_0 = \min\{ T , \max\{ 0 , \tau^- + \tau_0 \} \}
  *   \;\text{ if } \tau_0 \leq 0 \; ,
  * \f]
  * i.e., the number of instants that the minimum up (down) time still
  * imposes to a unit that is on (off) before the horizon; in particular
  * \f$ \tau_0 = 0 \f$, a unit that has shut down at the beginning of the
  * instant 0, gives \f$ t_0 = \min\{ T , \tau^- \} \f$. We write
  * \f$ u_{-1} = 1 \f$ if \f$ \tau_0 > 0 \f$ and \f$ u_{-1} = 0 \f$
  * otherwise. The Variable of every formulation are
  *
  * - the binary commitment \f$ u_t \f$, \f$ t \in \mathcal{T} \f$
  *   ("u_thermal"), 1 if the unit is on at \f$ t \f$;
  *
  * - the active power \f$ p^{ac}_t \geq 0 \f$, \f$ t \in \mathcal{T} \f$
  *   ("p_thermal");
  *
  * - the start-up and shut-down indicators \f$ v_t \f$ ("v_thermal") and
  *   \f$ w_t \f$ ("w_thermal"), for \f$ t = t_0 , \ldots , T - 1 \f$ only
  *   (none if \f$ t_0 = T \f$), \f$ v_t = 1 \f$ if the unit is off at
  *   \f$ t - 1 \f$ and on at \f$ t \f$, \f$ w_t = 1 \f$ if it is on at
  *   \f$ t - 1 \f$ and off at \f$ t \f$; we take \f$ v_t = w_t = 0 \f$
  *   for \f$ t < t_0 \f$ wherever they appear in a row;
  *
  * - the primary reserve \f$ p^{pr}_t \geq 0 \f$ ("pr_thermal") if the
  *   UCBlock has a primary reserve requirement (bit 0 of the reserve_vars
  *   set by the UCBlock) and \f$ \rho^{pr} \neq 0 \f$, and the secondary
  *   reserve \f$ p^{sc}_t \geq 0 \f$ ("sc_thermal") under the same
  *   conditions with bit 1 and \f$ \rho^{sc} \f$; a reserve with no
  *   variable is zero;
  *
  * - the reactive power \f$ q_t \f$ ("q_thermal"), free in sign, its
  *   bounds being rows, if the UCBlock has the reactive power;
  *
  * - the binary design variable \f$ x \f$ ("x_thermal") if InvestmentCost
  *   is nonzero;
  *
  * - the variables \f$ a^{ref}_t \geq 0 \f$ ("v_abs_refschd") of the deviation
  *   \f$ | p^{ac}_t - \hat{p}_t | \f$ if a ReferenceSchedule is given;
  *
  * - with PCuts, the variables \f$ z_t \geq 0 \f$ ("z_thermal") that
  *   replace \f$ ( p^{ac}_t )^2 \f$ in the Objective.
  *
  * The state before the horizon fixes some of them: if \f$ \tau_0 > 0 \f$,
  * \f$ u_t = 1 \f$ for \f$ t < t_0 \f$ and \f$ v_t = 0 \f$ for
  * \f$ t_0 \leq t < \min\{ t_0 + \tau^- , T \} \f$, since a unit that
  * cannot shut down before \f$ t_0 \f$ cannot start up again before
  * \f$ t_0 + \tau^- \f$; if \f$ \tau_0 \leq 0 \f$,
  * \f$ u_t = p^{ac}_t = p^{pr}_t = p^{sc}_t = 0 \f$ for \f$ t < t_0 \f$ and
  * \f$ w_t = 0 \f$ for \f$ t_0 \leq t < \min\{ t_0 + \tau^+ , T \} \f$.
  *
  * The 3bin and T formulations have no other Variable. The pt, DP, SU, SD
  * and SUSD formulations describe a schedule as a path in a state-space
  * graph, whose arcs are the runs of the unit on and off. With the indices
  * of the code, which count the instants from 1, an on-arc \f$ (h,k) \f$
  * is a run of the unit at the instants \f$ t \f$ with
  * \f$ h \leq t + 1 \leq k \f$, i.e., started at the instant \f$ h - 1 \f$
  * (or before the horizon if \f$ h = 0 \f$) and shut down at the instant
  * \f$ k \f$ (beyond the horizon if \f$ k \geq T \f$, where the arc
  * \f$ ( h , T + 1 ) \f$ is a run that the end of the horizon cuts).
  * Symmetrically, an off-arc \f$ (k,h) \f$ is a period off at the instants
  * \f$ k , \ldots , h - 2 \f$ (to the end of the horizon if
  * \f$ h = T + 1 \f$, since the instant 0 if \f$ k = 0 \f$). The arcs are
  * those that respect the minimum up and down times and the state before
  * the horizon:
  *
  * - if \f$ \tau_0 > 0 \f$, the on-arcs \f$ ( 0 , k ) \f$ for
  *   \f$ k = t_0 , \ldots , T + 1 \f$ (the run in progress, with
  *   \f$ ( 0 , 0 ) \f$, a shut-down at 0, whenever \f$ t_0 = 0 \f$,
  *   whatever \f$ p_{-1} \f$, which a row fixes to 0 if
  *   \f$ p_{-1} > P^{sd}_0 \f$; see generate_abstract_constraints()), the
  *   off-arcs \f$ ( k , h ) \f$ for \f$ k = t_0 , \ldots , T \f$ and
  *   \f$ h = k + \tau^- + 1 , \ldots , T \f$, plus \f$ ( k , T + 1 ) \f$,
  *   and the on-arcs \f$ ( h , k ) \f$ for
  *   \f$ h = t_0 + \tau^- + 1 , \ldots , T \f$ and
  *   \f$ k = h + \tau^+ - 1 , \ldots , T \f$, plus \f$ ( h , T + 1 ) \f$;
  *
  * - if \f$ \tau_0 \leq 0 \f$, the off-arcs \f$ ( 0 , h ) \f$ for
  *   \f$ h = t_0 + 1 , \ldots , T + 1 \f$, the on-arcs \f$ ( h , k ) \f$
  *   for \f$ h = t_0 + 1 , \ldots , T \f$ and
  *   \f$ k = h + \tau^+ - 1 , \ldots , T \f$, plus \f$ ( h , T + 1 ) \f$,
  *   and the off-arcs \f$ ( k , h ) \f$ for
  *   \f$ k = t_0 + \tau^+ , \ldots , T \f$ and
  *   \f$ h = k + \tau^- + 1 , \ldots , T \f$, plus \f$ ( k , T + 1 ) \f$.
  *
  * A run that reaches the end of the horizon and lasts at least
  * \f$ \tau^+ \f$ instants is therefore represented both by the arc
  * \f$ ( h , T + 1 ) \f$ and by the arc \f$ ( h , T ) \f$ followed by the
  * off-arc \f$ ( T , T + 1 ) \f$, which describe the same schedule. The
  * Variable of these formulations are, besides those listed above,
  *
  * - the binary arc variables \f$ y^{hk}_+ \f$ ("y_plus_thermal") of the
  *   on-arcs and \f$ y^{kh}_- \f$ ("y_minus_thermal") of the off-arcs, in
  *   all five;
  *
  * - in the DP formulation, the power \f$ p^{hk}_t \geq 0 \f$
  *   ("p_h_k_thermal") of the run \f$ (h,k) \f$ at each of its instants,
  *   and with PCuts the variables \f$ z^{hk}_t \geq 0 \f$
  *   ("z_h_k_thermal");
  *
  * - in the SU and SUSD formulations, the power \f$ p^h_t \geq 0 \f$
  *   ("p_h_thermal") of the runs started at \f$ h - 1 \f$, for every
  *   start \f$ h \f$ of an on-arc and \f$ t \geq h - 1 \f$, and with PCuts
  *   the variables \f$ z^h_t \geq 0 \f$ ("z_h_thermal");
  *
  * - in the SD and SUSD formulations, the power
  *   \f$ \tilde{p}^k_t \geq 0 \f$ ("p_k_thermal") of the runs shut down at
  *   \f$ k \f$, for every end \f$ k \f$ of an on-arc and \f$ t \leq k - 1
  *   \f$, and with PCuts the variables \f$ \tilde{z}^k_t \geq 0
  *   \f$ ("z_k_thermal");
  *
  * - in the SUSD formulation with PCuts, the variables
  *   \f$ \vartheta_t \geq 0 \f$ ("teta_thermal"), \f$ t \in \mathcal{T} \f$,
  *   that replace \f$ ( p^{ac}_t )^2 \f$ in the Objective.
  *
  * If the unit has at least two start-up tiers and \f$ L_S > \tau^- \f$ (see
  * the class documentation), the 3bin and T formulations also have, for every
  * \f$ t \geq t_0 \f$, the matching variables \f$ \mu_{t' t} \geq 0 \f$
  * ("mu_su_thermal") of the shut-downs \f$ t' \geq t_0 \f$ with
  * \f$ \tau^- \leq t - t' < L_S \f$ and, if the unit is off before the
  * horizon, \f$ \mu_{\tau_0 t} \f$ for \f$ t < t_0 + L_S - \tau^- \f$ (which
  * covers every \f$ \tau_0 \f$ that set_init_updown_time() accepts), or,
  * with SUTypes, the indicators \f$ \eta^s_t \geq 0 \f$ ("eta_su_thermal")
  * of the tiers \f$ s < S \f$ with \f$ L_{s+1} > \tau^- \f$. */

 void generate_abstract_variables( Configuration * stvv = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// generate the static constraint of the ThermalUnitBlock
 /** Generates the abstract Constraint of the ThermalUnitBlock in the
  * formulation chosen by generate_abstract_variables(), whose notation we
  * use: \f$ t_0 \f$ is init_t, \f$ u_{-1} \f$ the state before the horizon,
  * \f$ p_{-1} \f$ InitialPower if \f$ \tau_0 > 0 \f$ and 0 otherwise,
  * \f$ P^{mn}_t \f$ and \f$ P^{mx}_t \f$ the operational bounds of the
  * active power, \f$ \Delta^\pm_t \f$ the ramps of the step from
  * \f$ t - 1 \f$ to \f$ t \f$, \f$ P^{su}_t \f$ the largest power at a
  * start-up at \f$ t \f$ and \f$ P^{sd}_t \f$ the largest power at
  * \f$ t - 1 \f$ before a shut-down at \f$ t \f$ (see deserialize()); the
  * variables \f$ v_t \f$ and \f$ w_t \f$ are 0 for \f$ t < t_0 \f$, and a
  * term in \f$ w_{t+1} \f$ is absent for \f$ t = T - 1 \f$. We also write
  * \f[
  *   \bar{P}^{sd}_t = \min\{ P^{sd}_{t+1} , P^{mx}_t \} \;\text{ for }
  *   t < T - 1 \; , \qquad \bar{P}^{sd}_{T-1} = P^{mx}_{T-1} \; ,
  * \f]
  * the largest power at \f$ t \f$ of a unit that is off at \f$ t + 1 \f$,
  * there being no shut-down limit beyond the horizon. Each group of rows is
  * given with the name under which it is added to the Block; a group whose
  * data are absent (e.g., the ramps) is not generated. If \p stcc (or,
  * if \p stcc is nullptr, f_BlockConfig->f_static_constraints_Configuration)
  * is a SimpleConfiguration< int > with a nonzero value, the bounds
  * \f$ 0 \leq u_t \leq 1 \f$ ("Commitment_bound_Thermal"),
  * \f$ 0 \leq v_t \leq 1 \f$ ("StartUp_binary_bound_Thermal") and
  * \f$ 0 \leq w_t \leq 1 \f$ ("ShoutDown_binary_bound_Thermal") are added
  * as explicit ZOConstraint as well.
  *
  * <b>Commitment, 3bin and T formulations.</b> The rows
  * \f{align*}{
  *   & u_t - u_{t-1} = v_t - w_t
  *     && t = t_0 , \ldots , T - 1 \tag{1} \\
  *   & \sum_{ s = \max\{ t_0 , t - \tau^+ + 1 \} }^{ t } v_s \leq u_t
  *     && t = t^+ , \ldots , T - 1 \tag{2} \\
  *   & \sum_{ s = \max\{ t_0 , t - \tau^- + 1 \} }^{ t } w_s \leq 1 - u_t
  *     && t = t^- , \ldots , T - 1 \tag{3}
  * \f}
  * ("StartUp_ShutDown_Variables_Const_Thermal",
  * "StartUp_Commitment_Const_Thermal",
  * "ShutDown_Commitment_Const_Thermal") hold, with \f$ u_{t_0 - 1} =
  * u_{-1} \f$ in (1) at \f$ t = t_0 \f$, where \f$ t^\pm = \min\{ t_0 +
  * \tau^\pm - 1 , T - 1 \} \f$ (there are no rows (1)-(3) if
  * \f$ t_0 = T \f$). Row (2) requires that a unit started in the last
  * \f$ \tau^+ \f$ instants is on: for binary variables it is equivalent to
  * the conditions \f$ u_t \geq v_s \f$ for each \f$ s \f$ of its window,
  * since it implies each of them and, conversely, two start-ups in a window
  * of \f$ \tau^+ \f$ instants require a shut-down between them, and at the
  * instant \f$ r \f$ of that shut-down the condition \f$ u_r \geq v_s \f$
  * of the first start-up \f$ s \f$ fails; row (3) is the same for the
  * shut-downs. Hence a full window (\f$ t \geq t_0 + \tau^+ - 1 \f$) is
  * written wherever it fits in the horizon, and the windows cut by
  * \f$ t_0 \f$ are not written then, since they are implied by the row at
  * \f$ t_0 + \tau^+ - 1 \f$, whose window contains theirs, and by the
  * fixings of generate_abstract_variables(), also in the continuous
  * relaxation: by (1), \f$ u_{t'} = u_t + \sum_{ t < s \leq t' } ( v_s -
  * w_s ) \f$ for \f$ t' = t_0 + \tau^+ - 1 \f$, and hence the full row at
  * \f$ t' \f$ and \f$ w \geq 0 \f$ give \f$ \sum_{ s \leq t } v_s \leq
  * u_t \f$. When the horizon is too short for a
  * full window, \f$ T < t_0 + \tau^+ \f$, the only row (2) is the one at
  * \f$ T - 1 \f$ with the window cut to \f$ [ t_0 , T - 1 ] \f$: a unit
  * that starts up in the horizon then stays on to its end, and it may not
  * shut down after fewer than \f$ \tau^+ \f$ instants as it could with no
  * row at all; the same for (3) when \f$ T < t_0 + \tau^- \f$. Row (1)
  * replaces the usual \f$ u_t - u_{t-1} \leq v_t \f$: the two describe the
  * same commitments, \f$ v_t = w_t = 1 \f$ being excluded by (2) and (3). If
  * \f$ \tau_0 > 0 \f$ and \f$ \tau_0 < \tau^+ \f$, the fixings \f$ u_t = 1
  * \f$, \f$ t < t_0 \f$, are also added as BoxConstraint
  * ("Commitment_fixed_to_one_Thermal").
  *
  * <b>Commitment, pt, DP, SU, SD and SUSD formulations.</b> The schedule is
  * a path from a source to a sink in the state-space graph described in
  * generate_abstract_variables(), whose nodes are the source, the starts
  * \f$ h \f$ of the on-arcs (OFF nodes), the ends \f$ k \f$ of the on-arcs
  * (ON nodes) and the sink \f$ T + 1 \f$; with the sums over the arcs of
  * the graph only, the rows ("Network_Const_Thermal") are
  * \f{align*}{
  *   & \sum_{ k } y^{0k}_+ = 1 \;\text{ if } \tau_0 > 0 \; , \qquad
  *     \sum_{ h } y^{0h}_- = 1 \;\text{ if } \tau_0 \leq 0 \; ,
  *     \tag{4} \\
  *   & \sum_{ k } y^{kh}_- = \sum_{ k } y^{hk}_+
  *     \qquad \text{for every OFF node } h \; , \tag{5} \\
  *   & \sum_{ h } y^{hk}_+ = \sum_{ h } y^{kh}_-
  *     \qquad \text{for every ON node } k \; , \tag{6} \\
  *   & \sum_{ h } y^{h,T+1}_+ + \sum_{ k } y^{k,T+1}_- = 1 \; , \tag{7}
  * \f}
  * and the variables of the 3bin formulation are linked to the arcs by
  * \f{align*}{
  *   & u_t = \sum_{ (h,k) \,:\, h \leq t + 1 \leq k } y^{hk}_+
  *     && t \in \mathcal{T} \; , \tag{8} \\
  *   & v_t = \sum_{ k \geq t + 1 } y^{t+1,k}_+ \; , \qquad
  *     w_t = \sum_{ h \leq t } y^{ht}_+
  *     && t = t_0 , \ldots , T - 1 \tag{9}
  * \f}
  * ("Eq_Commitment_Const_Thermal", "Eq_StartUp_Const_Thermal",
  * "Eq_ShutDown_Const_Thermal"); the arcs enforce the minimum up and down
  * times, and (1)-(3) are not written. The active power is linked to the
  * powers of the runs ("Eq_ActivePower_Const_Thermal") by
  * \f[
  *   p^{ac}_t = \sum_{ (h,k) \,:\, h \leq t + 1 \leq k } p^{hk}_t \;\;
  *   \text{(DP)} \; , \quad
  *   p^{ac}_t = \sum_{ h \leq t + 1 } p^h_t \;\; \text{(SU, SUSD)}
  *   \; , \quad
  *   p^{ac}_t = \sum_{ k \geq t + 1 } \tilde{p}^k_t \;\;
  *   \text{(SD, SUSD)} \tag{10}
  * \f]
  * for \f$ t \in \mathcal{T} \f$, the pt formulation writing its rows on
  * \f$ p^{ac}_t \f$ itself. Below, \f$ Y_t = \sum_{ (h,k) : h \leq t + 1
  * \leq k } y^{hk}_+ \f$ is the commitment at \f$ t \f$ in terms of the
  * arcs, \f$ Y^h_t = \sum_{ k \geq t + 1 } y^{hk}_+ \f$ that of the runs
  * started at \f$ h - 1 \f$ and \f$ \tilde{Y}^k_t = \sum_{ h \leq t + 1 }
  * y^{hk}_+ \f$ that of the runs shut down at \f$ k \f$.
  *
  * <b>Ramps</b> ("RampUp_Const_Thermal", "RampDown_Const_Thermal",
  * generated if DeltaRampUp, respectively DeltaRampDown, is given).
  *
  * - 3bin formulation, for \f$ t \in \mathcal{T} \f$:
  *   \f[
  *     p^{ac}_t - p^{ac}_{t-1} \leq \Delta^+_t u_{t-1} + P^{su}_t v_t
  *     \; , \qquad
  *     p^{ac}_{t-1} - p^{ac}_t \leq \Delta^-_t u_t + P^{sd}_t w_t \; ,
  *     \tag{11}
  *   \f]
  *   where at \f$ t = 0 \f$ the power and the commitment at \f$ t - 1 \f$
  *   are \f$ p_{-1} \f$ and \f$ u_{-1} \f$. For binary commitments and
  *   the default limits \f$ P^{su}_t = P^{sd}_t = P^{mn}_t \f$ these are
  *   \f$ p^{ac}_t \leq p^{ac}_{t-1} + \Delta^+_t u_{t-1} + P^{mn}_t
  *   ( 1 - u_{t-1} ) \f$ and \f$ p^{ac}_{t-1} \leq p^{ac}_t + \Delta^-_t
  *   u_t + P^{mn}_t ( 1 - u_t ) \f$, i.e., a unit starts up and shuts down
  *   at its minimum power.
  *
  * - T formulation, for \f$ t \in \mathcal{T} \f$:
  *   \f{align*}{
  *     p^{ac}_t - p^{ac}_{t-1} & \leq ( \Delta^+_t + P^{mn}_t ) u_t
  *       - P^{mn}_t u_{t-1} + ( P^{su}_t - P^{mn}_t - \Delta^+_t ) v_t
  *       - ( P^{mn}_{t-1} - P^{mn}_t ) w_t \; , \tag{12} \\
  *     p^{ac}_{t-1} - p^{ac}_t & \leq ( \Delta^-_t + P^{mn}_t ) u_{t-1}
  *       - P^{mn}_t u_t + ( P^{sd}_t - P^{mn}_t - \Delta^-_t ) w_t \; ,
  *       \tag{13}
  *   \f}
  *   with \f$ p_{-1} \f$ and \f$ u_{-1} \f$ at \f$ t = 0 \f$; the last term
  *   of (12), at \f$ t \geq \max\{ 1 , t_0 \} \f$, makes the row read
  *   \f$ p^{ac}_{t-1} \geq P^{mn}_{t-1} \f$ at a shut-down, and it is in
  *   the row also when the minimum power does not change from \f$ t - 1
  *   \f$ to \f$ t \f$, with coefficient 0, so that the Variable of the
  *   row do not depend on the data. For binary
  *   commitments (12) is \f$ p^{ac}_t - p^{ac}_{t-1} \leq \Delta^+_t \f$ on
  *   at \f$ t - 1 \f$ and \f$ t \f$, \f$ p^{ac}_t \leq P^{su}_t \f$ at a
  *   start-up, and the same holds for (13). At \f$ t = 0 \f$, for a unit
  *   on before the horizon, \f$ P^{sd}_0 \f$ is replaced in (13) by
  *   \f$ \min\{ P^{sd}_0 , p_{-1} \} \f$, which is valid since the output
  *   before a shut-down at 0 is \f$ p_{-1} \f$.
  *
  * - pt formulation, for \f$ t \geq 1 \f$:
  *   \f{align*}{
  *     p^{ac}_t - p^{ac}_{t-1} & \leq \Delta^+_t \sum_{ h \leq t < k }
  *       y^{hk}_+ - P^{mn}_{t-1} \sum_{ h \leq t } y^{ht}_+
  *       + P^{su}_t \sum_{ k \geq t + 1 } y^{t+1,k}_+ \; , \\
  *     p^{ac}_{t-1} - p^{ac}_t & \leq \Delta^-_t \sum_{ h \leq t < k }
  *       y^{hk}_+ + P^{sd}_t \sum_{ h \leq t } y^{ht}_+
  *       - P^{mn}_t \sum_{ k \geq t + 1 } y^{t+1,k}_+ \; , \tag{14}
  *   \f}
  *   and, if \f$ \tau_0 > 0 \f$, at \f$ t = 0 \f$
  *   \f$ ( p_{-1} - \Delta^-_0 ) \sum_{ k \geq 1 } y^{0k}_+ \leq
  *   p^{ac}_0 \leq ( p_{-1} + \Delta^+_0 ) \sum_{ k \geq 1 } y^{0k}_+ \f$.
  *
  * - DP formulation, for every run \f$ (h,k) \f$ on at \f$ t - 1 \f$ and
  *   \f$ t \geq 1 \f$ (\f$ h \leq t \f$, \f$ k \geq t + 1 \f$):
  *   \f[
  *     - \Delta^-_t y^{hk}_+ \leq p^{hk}_t - p^{hk}_{t-1} \leq
  *     \Delta^+_t y^{hk}_+ \; , \tag{15}
  *   \f]
  *   and, if \f$ \tau_0 > 0 \f$, at \f$ t = 0 \f$ for the runs \f$ (0,k) \f$
  *   \f$ ( p_{-1} - \Delta^-_0 ) y^{0k}_+ \leq p^{0k}_0 \leq
  *   ( p_{-1} + \Delta^+_0 ) y^{0k}_+ \f$.
  *
  * - SU formulation, for every start \f$ h \leq t \f$ and \f$ t \geq 1 \f$:
  *   \f{align*}{
  *     p^h_t - p^h_{t-1} & \leq \Delta^+_t Y^h_t - P^{mn}_{t-1} y^{ht}_+
  *       \; , \\
  *     p^h_{t-1} - p^h_t & \leq \Delta^-_t Y^h_t + P^{sd}_t y^{ht}_+
  *       \; , \tag{16}
  *   \f}
  *   and, if \f$ \tau_0 > 0 \f$, at \f$ t = 0 \f$
  *   \f$ ( p_{-1} - \Delta^-_0 ) Y^0_0 \leq p^0_0 \leq
  *   ( p_{-1} + \Delta^+_0 ) Y^0_0 \f$.
  *
  * - SD formulation, for every end \f$ k \geq t + 1 \f$ and \f$ t \geq 1
  *   \f$:
  *   \f{align*}{
  *     \tilde{p}^k_t - \tilde{p}^k_{t-1} & \leq \Delta^+_t \tilde{Y}^k_{t-1}
  *       + P^{su}_t y^{t+1,k}_+ \; , \\
  *     \tilde{p}^k_{t-1} - \tilde{p}^k_t & \leq \Delta^-_t
  *       \tilde{Y}^k_{t-1} - P^{mn}_t y^{t+1,k}_+ \; , \tag{17}
  *   \f}
  *   and, if \f$ \tau_0 > 0 \f$, at \f$ t = 0 \f$
  *   \f$ ( p_{-1} - \Delta^-_0 ) y^{0k}_+ \leq \tilde{p}^k_0 \leq
  *   ( p_{-1} + \Delta^+_0 ) y^{0k}_+ \f$.
  *
  * - SUSD formulation: the rows (16) downwards on \f$ p^h_t \f$ and the
  *   rows (17) upwards on \f$ \tilde{p}^k_t \f$, with their rows at
  *   \f$ t = 0 \f$ if \f$ \tau_0 > 0 \f$, and, in place of the rows (16)
  *   upwards and (17) downwards, the ramps over several steps: for every
  *   start \f$ h \f$, every \f$ t \geq h - 1 \f$ and
  *   \f$ j = 1 , \ldots , J^+_{t+1} \f$, and for every end \f$ k \f$, every
  *   \f$ t \leq k - 1 - j \f$ and \f$ j = 1 , \ldots , J^-_{t+1} \f$,
  *   \f{align*}{
  *     p^h_{t+j} - p^h_t & \leq \Bigl( \sum_{ r = t + 1 }^{ t + j }
  *       \Delta^+_r \Bigr) \sum_{ k \geq t + j + 1 } y^{hk}_+
  *       - P^{mn}_t \sum_{ k = t + 1 }^{ t + j } y^{hk}_+ \; , \\
  *     \tilde{p}^k_t - \tilde{p}^k_{t+j} & \leq \Bigl( \sum_{ r = t + 1
  *       }^{ t + j } \Delta^-_r \Bigr) \sum_{ h \leq t + 1 } y^{hk}_+
  *       - P^{mn}_{t+j} \sum_{ h = t + 2 }^{ t + j + 1 } y^{hk}_+ \; ,
  *       \tag{18}
  *   \f}
  *   ("RampUp_SUSD_Const_Thermal", "RampDown_SUSD_Const_Thermal", the
  *   groups "RampUp_Const_Thermal" and "RampDown_Const_Thermal" holding
  *   the rows (17) upwards and (16) downwards), where \f$ J^+_{t+1} \f$
  *   (MaxRampUpSteps) is the largest \f$ j \leq T - t - 1 \f$ with
  *   \f$ \sum_{ s = t + 1 }^{ t + j } \Delta^+_s \leq \max_{ s \geq t }
  *   P^{mx}_s - P^{mn}_t \f$, and
  *   \f$ J^-_{t+1} \f$ (MaxRampDownSteps) the largest one with
  *   \f$ \sum_{ s = t + 1 }^{ t + j } \Delta^-_s \leq P^{mx}_t -
  *   \min_{ s \geq t } P^{mn}_s \f$: beyond them the rows are implied by
  *   the bounds, since a run on at \f$ t \f$ and \f$ t + j \f$ has
  *   \f$ p^h_{t+j} - p^h_t \leq P^{mx}_{t+j} - P^{mn}_t \f$ (and a run that
  *   ends in between leaves the row \f$ - p^h_t \leq - P^{mn}_t \f$), also
  *   when the bounds change in time, e.g., at an instant with
  *   \f$ \chi_t = 0 \f$. If \f$ \tau_0 > 0 \f$ there are also the rows
  *   \f$ p^0_j \leq ( p_{-1} + \sum_{ s = 0 }^{ j } \Delta^+_s )
  *   \sum_{ k \geq j + 1 } y^{0k}_+ \f$ for \f$ j = 0 , \ldots , J^+_0 - 1
  *   \f$, where \f$ J^+_0 \f$ is one more than the last \f$ j \f$ at which
  *   the bound is at most \f$ P^{mx}_j \f$ (0 if there is none), and
  *   \f$ ( p_{-1} - \sum_{ s = 0 }^{ j } \Delta^-_s ) y^{0k}_+ \leq
  *   \tilde{p}^k_j \f$ for \f$ j = 0 , \ldots , J^-_0 - 1 \f$, with
  *   \f$ J^-_0 \f$ one more than the last \f$ j \f$ at which the bound is
  *   at least \f$ P^{mn}_j \f$; at the other instants the bound is not
  *   tighter than \f$ P^{mx}_j \f$, respectively \f$ P^{mn}_j \f$. With
  *   \f$ j = 1 \f$ the rows (18) are the rows (16) upwards and (17)
  *   downwards, and with \f$ j = 0 \f$ those at \f$ 0 \f$ are their rows
  *   at \f$ t = 0 \f$: thus, the SUSD formulation contains all the ramp
  *   rows of the SU and SD formulations, as in the paper cited in the
  *   class description, together with those over more than one
  *   step. Both families matter for the continuous relaxation: the powers
  *   \f$ p^h_t \f$ and \f$ \tilde{p}^k_t \f$ of a fractional point are
  *   linked by the active power alone [see (10)], so that the upward rows
  *   on \f$ p^h_t \f$ do not imply those on \f$ \tilde{p}^k_t \f$, nor
  *   the downward rows on \f$ \tilde{p}^k_t \f$ those on \f$ p^h_t \f$.
  *
  * <b>Shut-down at the instant 0.</b> A unit on before the horizon with
  * \f$ t_0 = 0 \f$ shuts down at 0 with the power \f$ p_{-1} \f$ at
  * \f$ -1 \f$, which, as the power before any shut-down, has to be at most
  * the shut-down limit: the shut-down at 0 is allowed only if
  * \f$ p_{-1} \leq P^{sd}_0 \f$, whatever the ramps, in every formulation
  * and in the dynamic programming Solver. In the 3bin and T formulations
  * the ramp-down row (11), respectively (13), at \f$ t = 0 \f$ says so if
  * DeltaRampDown is given, and otherwise the row
  * ("ShutDownZero_Const_Thermal")
  * \f[
  *   w_0 \leq [ \, p_{-1} \leq P^{sd}_0 \, ]
  * \f]
  * is there, where \f$ [ \cdot ] \f$ is 1 if the condition holds and 0
  * otherwise; in the pt, DP, SU, SD and SUSD formulations the same row is
  * written on \f$ y^{00}_+ \f$, the interval of the shut-down at 0,
  * whether or not the ramps are given. A unit that cannot shut down at 0
  * can at 1 if the ramp-down lets it reach \f$ P^{sd}_1 \f$ at 0, which
  * is always the case without DeltaRampDown.
  *
  * <b>Minimum power</b> ("MinPower_Const_Thermal"): for
  * \f$ t \in \mathcal{T} \f$,
  * \f[
  *   P^{mn}_t u_t \leq p^{ac}_t \;\text{ (3bin, T)} \; , \quad
  *   P^{mn}_t Y_t \leq p^{ac}_t \;\text{ (pt)} \; , \quad
  *   P^{mn}_t y^{hk}_+ \leq p^{hk}_t \;\text{ (DP)} \; , \quad
  *   P^{mn}_t Y^h_t \leq p^h_t \; , \quad
  *   P^{mn}_t \tilde{Y}^k_t \leq \tilde{p}^k_t \; , \tag{19}
  * \f]
  * the last two in the SU and SD formulations respectively, both in SUSD.
  *
  * <b>Maximum power</b> ("MaxPower_Const_Thermal").
  *
  * - 3bin formulation: \f$ p^{ac}_t \leq P^{mx}_t u_t \f$ for
  *   \f$ t < t_0 - 1 \f$, \f$ p^{ac}_{t_0-1} \leq P^{mx}_{t_0-1}
  *   u_{t_0-1} - ( P^{mx}_{t_0-1} - \bar{P}^{sd}_{t_0-1} ) w_{t_0} \f$ if
  *   \f$ 0 < t_0 < T \f$ (the shut-down at \f$ t_0 \f$ ends the run that the
  *   state before the horizon imposes), \f$ p^{ac}_{T-1} \leq P^{mx}_{T-1}
  *   u_{T-1} - ( P^{mx}_{T-1} - P^{su}_{T-1} ) v_{T-1} \f$ if
  *   \f$ T - 1 \geq t_0 \f$, and for \f$ t_0 \leq t < T - 1 \f$
  *   \f[
  *     p^{ac}_t \leq P^{mx}_t u_t - ( P^{mx}_t - \bar{P}^{sd}_t ) w_{t+1}
  *     - ( P^{mx}_t - P^{su}_t ) v_t \tag{20}
  *   \f]
  *   if \f$ \tau^+ \geq 2 \f$, while if \f$ \tau^+ = 1 \f$, when a run of
  *   one instant is possible, the two rows
  *   \f{align*}{
  *     p^{ac}_t & \leq P^{mx}_t u_t - ( P^{mx}_t - \bar{P}^{sd}_t ) w_{t+1}
  *       - ( \bar{P}^{sd}_t - \min\{ P^{su}_t , P^{mx}_t \} )^+ v_t
  *       \; , \\
  *     p^{ac}_t & \leq P^{mx}_t u_t - ( \min\{ P^{su}_t , P^{mx}_t \}
  *       - \bar{P}^{sd}_t )^+ w_{t+1} - ( P^{mx}_t - P^{su}_t ) v_t \tag{21}
  *   \f}
  *   (the same as (23) below) give the cap
  *   \f$ \min\{ P^{su}_t , \bar{P}^{sd}_t \} \f$ to such a run,
  *   \f$ P^{su}_t \f$ to a start-up, \f$ \bar{P}^{sd}_t \f$ to the last
  *   instant before a shut-down and \f$ P^{mx}_t \f$ otherwise.
  *
  * - T formulation: \f$ p^{ac}_t \leq P^{mx}_t u_t \f$ for
  *   \f$ t \in \mathcal{T} \f$, with the term
  *   \f$ - ( P^{mx}_{t_0-1} - \bar{P}^{sd}_{t_0-1} ) w_{t_0} \f$ at
  *   \f$ t = t_0 - 1 \f$ if \f$ 0 < t_0 < T \f$, as in the 3bin formulation,
  *   and for \f$ t = t_0 , \ldots , T - 1 \f$
  *   \f[
  *     p^{ac}_t \leq P^{mx}_t u_t - ( P^{mx}_t - P^{su}_t ) v_t
  *     - ( P^{mx}_t - \bar{P}^{sd}_t ) w_{t+1} \tag{22}
  *   \f]
  *   if \f$ \tau^+ \geq 2 \f$, while if \f$ \tau^+ = 1 \f$ the two rows
  *   \f{align*}{
  *     p^{ac}_t & \leq P^{mx}_t u_t - ( P^{mx}_t - P^{su}_t ) v_t
  *       - ( \min\{ P^{su}_t , P^{mx}_t \} - \bar{P}^{sd}_t )^+ w_{t+1}
  *       \; , \\
  *     p^{ac}_t & \leq P^{mx}_t u_t - ( P^{mx}_t - \bar{P}^{sd}_t ) w_{t+1}
  *       - ( \bar{P}^{sd}_t - \min\{ P^{su}_t , P^{mx}_t \} )^+ v_t
  *       \; , \tag{23}
  *   \f}
  *   the second with no term at all at \f$ t = T - 1 \f$, the terms
  *   \f$ ( \cdot )^+ \f$ being in the rows, with coefficient 0, also when
  *   they vanish. With the ramps,
  *   let \f$ \nu^+_t = \lfloor ( P^{mx}_t - P^{su}_t ) / \Delta^+_t \rfloor
  *   \f$ and \f$ \nu^-_t = \lfloor ( P^{mx}_t - P^{sd}_t ) / \Delta^-_t
  *   \rfloor \f$, the numbers of whole ramps between the limits and the
  *   maximum power (taken as \f$ T + \tau^+ \f$, larger than every bound
  *   they are compared with, if the ramp is 0 or the quotient is larger
  *   than that), \f$ K^d_t = \min\{ \tau^+ - 1 , T - t - 2 , \nu^-_t \} \f$
  *   and \f$ K^u_t = \min\{ \tau^+ - 2 - \max\{ 0 , K^d_t \} , \nu^+_t ,
  *   t - t_0 \} \f$, and let
  *   \f[
  *     \lambda^+_{t,s} = \Bigl( P^{mx}_t - P^{su}_{t-s} - \sum_{ r = t - s
  *       + 1 }^{ t } \Delta^+_r \Bigr)^+ , \qquad
  *     \lambda^-_{t,s} = \Bigl( P^{mx}_t - P^{sd}_{t+1+s} - \sum_{ r = t + 1
  *       }^{ t + s } \Delta^-_r \Bigr)^+ ;
  *   \f]
  *   then, for \f$ t = t_0 , \ldots , T - 1 \f$ and with the terms in
  *   \f$ v_{t-s} \f$ only for \f$ t - s \geq t_0 \f$ and those in
  *   \f$ w_{t+1+s} \f$ only for \f$ t + 1 + s \leq T - 1 \f$,
  *   \f{align*}{
  *     p^{ac}_t & \leq P^{mx}_t u_t - ( P^{mx}_t - \bar{P}^{sd}_t ) w_{t+1}
  *       - \sum_{ s = 0 }^{ \tau^+ - 2 } \lambda^+_{t,s} v_{t-s}
  *       \; , \tag{24} \\
  *     p^{ac}_t & \leq P^{mx}_t u_t - \sum_{ s = 0 }^{ \min\{ \tau^+ - 1 ,
  *       \nu^+_t \} } \lambda^+_{t,s} v_{t-s}
  *       \qquad \text{if } 2 \leq \tau^+ < \nu^+_t + 2 \; , \tag{25} \\
  *     p^{ac}_t & \leq P^{mx}_t u_t - \sum_{ s = 0 }^{ K^d_t }
  *       \lambda^-_{t,s} w_{t+1+s} - \sum_{ s = 0 }^{ K^u_t }
  *       \lambda^+_{t,s} v_{t-s}
  *       \qquad \text{if } K^d_t > 0 \; , \tag{26}
  *   \f}
  *   (24) and (25) if DeltaRampUp is given, (26) if both ramps are. The
  *   rows (24) have the terms in \f$ v_{t-s} \f$ for every
  *   \f$ s \leq \tau^+ - 2 \f$, those that cannot bind with coefficient 0
  *   (where \f$ \lambda^+_{t,s} \f$ vanishes), so that their Variable do
  *   not depend on the data; the
  *   rows (25) and (26), which exist only at the instants where the
  *   condition on \f$ \nu^+_t \f$, respectively \f$ K^d_t \f$, holds, are
  *   dynamic ("MaxPower5_Const_Thermal", "MaxPower6_Const_Thermal"),
  *   since a change of the data adds or removes some of them. A unit
  *   started at \f$ t - s \f$ reaches at most \f$ P^{su}_{t-s} + \sum_{
  *   r = t - s + 1 }^{ t } \Delta^+_r \f$ at \f$ t \f$, and one that
  *   shuts down at \f$ t + 1 + s \f$ at most \f$ P^{sd}_{t+1+s} + \sum_{
  *   r = t + 1 }^{ t + s } \Delta^-_r \f$, which are the bounds that
  *   \f$ \lambda^+_{t,s} \f$ and \f$ \lambda^-_{t,s} \f$ express; with
  *   data constant in time, (24), (25) and (26) are the rows (38), (40) and
  *   (41) of the T formulation of Knueven, Ostrowski and Watson (see the
  *   class description), whose (38) also contains (22). A
  *   row is valid because at most one of its terms in \f$ v \f$ and
  *   \f$ w \f$ can be 1 for an integer commitment: two start-ups (or two
  *   shut-downs) of a row are fewer than \f$ \tau^+ \f$ instants apart, and
  *   a start-up and a shut-down of a row would make a run of fewer than
  *   \f$ \tau^+ \f$ instants (\f$ K^u_t + K^d_t \leq \tau^+ - 2 \f$), both
  *   of which the rows (2) and (3) forbid.
  *
  * - DP formulation: \f$ p^{hk}_t \leq P y^{hk}_+ \f$ for every run
  *   \f$ (h,k) \f$ and instant \f$ t \f$ of it, where
  *   \f$ P = \min\{ P^{su}_t , \bar{P}^{sd}_t \} \f$ for a run of one
  *   instant (\f$ h = k = t + 1 \f$), \f$ P = P^{su}_t \f$ at its first
  *   instant (\f$ h = t + 1 < k \f$), \f$ P = \bar{P}^{sd}_t \f$ at its
  *   last one (\f$ h < t + 1 = k \f$), and \f$ P = P^{mx}_t \f$ otherwise.
  *
  * - pt, SU, SD and SUSD formulations: for every instant \f$ t \f$ of a
  *   run \f$ (h,k) \f$, i.e., \f$ h \leq t + 1 \leq k \f$, the first and
  *   the last one included, let
  *   \f[
  *     \psi^{hk}_t = \min\{ P^{mx}_t , \Xi^h_t , \Theta^k_t \} \; ,
  *   \f]
  *   where \f$ \Xi^h_t \f$ is the largest power at \f$ t \f$ that the
  *   start-up limit, the maximum powers of the instants from the start-up
  *   to \f$ t \f$ and the ramps up between them allow, and \f$ \Theta^k_t
  *   \f$ the same backwards from the shut-down:
  *   \f{align*}{
  *     & \Xi^h_{h-1} = \min\{ P^{su}_{h-1} , P^{mx}_{h-1} \} \; , \quad
  *       \Xi^h_t = \min\{ \Xi^h_{t-1} + \Delta^+_t , P^{mx}_t \}
  *       \;\text{ for } t \geq h \; , \\
  *     & \Theta^k_{k-1} = \min\{ P^{sd}_k , P^{mx}_{k-1} \} \; , \quad
  *       \Theta^k_t = \min\{ \Theta^k_{t+1} + \Delta^-_{t+1} , P^{mx}_t \}
  *       \;\text{ for } t < k - 1 \; ,
  *   \f}
  *   and, for the run from before the horizon, \f$ \Xi^0_{-1} = p_{-1} \f$
  *   and the same recursion for \f$ t \geq 0 \f$. Unrolled,
  *   \f$ \Xi^h_t = \min_{ h - 1 \leq s \leq t } \{ C_s + \sum_{ r = s + 1
  *   }^{ t } \Delta^+_r \} \f$ with \f$ C_{h-1} = \min\{ P^{su}_{h-1} ,
  *   P^{mx}_{h-1} \} \f$ and \f$ C_s = P^{mx}_s \f$ otherwise, and
  *   symmetrically for \f$ \Theta^k_t \f$: each maximum power met along the
  *   run, not only the limits at its ends, is carried by the ramps to the
  *   other instants of the run, which matters when the maximum power
  *   changes in time (e.g., with the availability); with constant data
  *   \f$ \psi^{hk}_t = \min\{ P^{mx} , P^{su} + \sum_{ r = h }^{ t }
  *   \Delta^+_r , P^{sd} + \sum_{ r = t + 1 }^{ k - 1 } \Delta^-_r \} \f$.
  *   Without DeltaRampUp, \f$ \Xi^h_t \f$ is there only at the first
  *   instant and \f$ \Xi^0_t \f$ is dropped (as it is if \f$ \tau_0 \leq 0
  *   \f$); without DeltaRampDown, \f$ \Theta^k_t \f$ is there only at the
  *   last instant; and \f$ \Theta^k_t \f$ is dropped if \f$ k \geq T \f$,
  *   there being no shut-down within the horizon (the run from before the
  *   horizon keeps it, as every other run). A schedule satisfies these caps
  *   by induction along its run: \f$ p_{h-1} \leq \Xi^h_{h-1} \f$ at the
  *   start-up, and \f$ p_t \leq p_{t-1} + \Delta^+_t \f$ and \f$ p_t \leq
  *   P^{mx}_t \f$ give \f$ p_t \leq \Xi^h_t \f$, and backwards for
  *   \f$ \Theta^k_t \f$. Then the pt formulation has, for
  *   \f$ t \in \mathcal{T} \f$,
  *   \f[
  *     p^{ac}_t \leq \sum_{ (h,k) \,:\, h \leq t + 1 \leq k }
  *     \psi^{hk}_t y^{hk}_+ \; , \tag{27}
  *   \f]
  *   the SU (and SUSD) formulation has \f$ p^h_t \leq \sum_{ k \geq t + 1 }
  *   \psi^{hk}_t y^{hk}_+ \f$ for every start \f$ h \leq t + 1 \f$, and the
  *   SD (and SUSD) formulation has \f$ \tilde{p}^k_t \leq \sum_{ h \leq t +
  *   1 } \psi^{hk}_t y^{hk}_+ \f$ for every end \f$ k \geq t + 1 \f$. If
  *   \f$ \psi^{hk}_t < P^{mn}_t \f$ the run cannot be on at \f$ t \f$, and
  *   the rows (27) and (19) together exclude it; this happens, e.g., when
  *   the minimum power rises after the start-up instant \f$ h \f$ faster
  *   than the ramp-up allows (the limits themselves cannot cause it, since
  *   deserialize() checks \f$ P^{su}_h \f$ against the bounds of \f$ h
  *   \f$ and \f$ P^{sd}_k \f$ against those of \f$ k - 1 \f$). Also,
  *   \f$ \psi^{hk}_t \f$ is at most \f$ P^{su}_t \f$ at the first instant of
  *   a run, at most \f$ \bar{P}^{sd}_t \f$ at its last one, and at most
  *   \f$ \min\{ P^{su}_t , \bar{P}^{sd}_t \} \f$ for a run of one instant
  *   (\f$ h = k = t + 1 \f$, which exists only if \f$ \tau^+ = 1 \f$). The
  *   rows of the papers cited in the class description, which cap the first
  *   and the last instant of a run by these limits alone, are therefore
  *   implied by (27), which is stronger
  *   at the first instant of a run that shuts down soon after it, at the
  *   last instant of a run that started shortly before, and at the instants
  *   near one where the maximum power drops; also, the arcs
  *   \f$ ( h , T ) \f$ and \f$ ( h , T + 1 ) \f$, which describe the same
  *   schedule, have the same coefficients in (27).
  *
  * <b>Arcs of the runs</b> ("ArcBound_Const_Thermal"), in the pt, SU, SD
  * and SUSD formulations: \f$ 0 \leq y^{hk}_+ \leq 1 \f$ for every on-arc,
  * and \f$ y^{hk}_+ \leq 0 \f$ if no power of the run \f$ (h,k) \f$
  * satisfies its rows in the DP formulation, i.e., if the intervals
  * \f{align*}{
  *   & [ \ell_{h-1} , \upsilon_{h-1} ] = [ P^{mn}_{h-1} , \min\{ P^{mx}_{h-1}
  *     , P^{su}_{h-1} \} ] \; , \\
  *   & [ \ell_t , \upsilon_t ] = [ \max\{ P^{mn}_t , \ell_{t-1} -
  *     \Delta^-_t \} , \min\{ P^{mx}_t , \upsilon_{t-1} + \Delta^+_t \} ]
  *     \qquad t = h , \ldots , k - 1 \; ,
  * \f}
  * with \f$ \upsilon_{k-1} \f$ also at most \f$ P^{sd}_k \f$ if \f$ k < T
  * \f$, and with \f$ \ell_{-1} = \upsilon_{-1} = p_{-1} \f$ for the run
  * from before the horizon (\f$ h = 0 \f$, starting from \f$ t = 0 \f$),
  * are not all nonempty (a term with a ramp is dropped if the ramp is not
  * given). On a chain of instants this forward propagation is exact: the
  * run has a feasible power if and only if no interval is empty, and these
  * are the runs whose economic dispatch is infeasible in the dynamic
  * programming Solvers and whose arc the DP formulation fixes to 0 through
  * its rows (15) and the bounds of \f$ p^{hk}_t \f$. In the aggregated
  * formulations such a run could otherwise carry a fractional flow, the
  * other runs that share its powers \f$ p^{ac}_t \f$, \f$ p^h_t \f$ or
  * \f$ \tilde{p}^k_t \f$ lending it their room; this happens, e.g., when a
  * low maximum power inside the run is below what the ramps let the run
  * from before the horizon reach. The boxes change with the data (an arc
  * that becomes feasible again has the bound 1 back), never in number.
  *
  * <b>Spinning reserves.</b> If the reserve variables exist, then
  * ("PrimaryRho_Const_Thermal", "SecondaryRho_Const_Thermal")
  * \f[
  *   p^{pr}_t \leq \rho^{pr}_t p^{ac}_t \; , \qquad
  *   p^{sc}_t \leq \rho^{sc}_t p^{ac}_t \qquad t \in \mathcal{T} \; ,
  *   \tag{28}
  * \f]
  * and, with \f$ r_t = p^{pr}_t + p^{sc}_t \f$ (the reserve that has no
  * variable being 0), for every formulation but T with TRes (see below)
  * ("Reserve_Const_Thermal")
  * \f{align*}{
  *   & P^{mn}_t u_t \leq p^{ac}_t - r_t
  *     && t \in \mathcal{T} \; , \tag{29} \\
  *   & p^{ac}_t + r_t \leq P^{mx}_t u_t + ( P^{su}_t - P^{mx}_t ) v_t \; ,
  *     \quad p^{ac}_t + r_t \leq P^{mx}_t u_t + ( P^{sd}_{t+1} - P^{mx}_t )
  *     w_{t+1}
  *     && t \in \mathcal{T} \; , \tag{30} \\
  *   & p^{ac}_t + r_t - p^{ac}_{t-1} \leq \Delta^+_t u_{t-1}
  *     + P^{mx}_t ( 1 - u_{t-1} )
  *     && t = 1 , \ldots , T - 1 \; , \tag{31} \\
  *   & p^{ac}_{t-1} - p^{ac}_t + r_t \leq \Delta^-_t u_t
  *     + P^{mx}_{t-1} ( 1 - u_t )
  *     && t = 1 , \ldots , T - 1 \; , \tag{32}
  * \f}
  * (31) if DeltaRampUp is given and (32) if DeltaRampDown is; if the unit
  * is on before the horizon (\f$ \tau_0 > 0 \f$) they are also written at
  * \f$ t = 0 \f$, with \f$ u_{-1} = 1 \f$ and the initial power
  * \f$ p_{-1} \f$ in place of \f$ p^{ac}_{-1} \f$ and of
  * \f$ P^{mx}_{-1} \f$, i.e.,
  * \f[
  *   p^{ac}_0 + r_0 \leq p_{-1} + \Delta^+_0 \; , \qquad
  *   p_{-1} - p^{ac}_0 + r_0 \leq \Delta^-_0 u_0 + p_{-1} ( 1 - u_0 )
  *   \; , \tag{31'}
  * \f]
  * the second of which a shut-down at 0 leaves slack. The rows (29)
  * and (30) keep the reserve within the band of the unit, the cap of (30)
  * being \f$ P^{su}_t \f$ at a start-up and \f$ \min\{ P^{sd}_{t+1} ,
  * P^{mx}_t \} = \bar{P}^{sd}_t \f$ at the last instant before a shut-down
  * (the first row capping at \f$ P^{mx}_t \f$ when \f$ v_t = 0 \f$); the rows
  * (31) and (32) make the reserve deliverable within the ramp left after the
  * move of the output, and bind only when the unit is on at \f$ t - 1 \f$ and
  * \f$ t \f$, so that no reserve is held at an instant where the output moves
  * by the full ramp, the instant 0 included when the output moves from the
  * initial power.
  * With the default start-up and shut-down limits and a constant minimum
  * power, (29) and (30) describe the same set as the plain band
  * \f$ P^{mn}_t u_t \leq p^{ac}_t - r_t \f$, \f$ p^{ac}_t + r_t \leq
  * P^{mx}_t u_t \f$ together with the maximum power rows (20)-(27), which
  * exist also without ramp data and already cap \f$ p^{ac}_t \f$ at
  * \f$ P^{su}_t = P^{mn}_t \f$ at a start-up and at \f$ \bar{P}^{sd}_t =
  * P^{mn}_t \f$ at the last instant on, hence force \f$ p^{ac}_t =
  * P^{mn}_t \f$ and \f$ r_t = 0 \f$ there; (31) and (32) are a restriction
  * that the plain band does not have. These rows use only \f$ u \f$, \f$ v
  * \f$, \f$ w \f$ and \f$ p^{ac} \f$, hence the reserve model is the same in
  * all the formulations, and it is the one the DP Solvers implement.
  *
  * <b>Reserves in the T formulation</b>, with TRes. The rows (12), (13),
  * (19) and (22)-(25) of the T formulation are written on
  * \f$ p^{ac}_t + r_t \f$ in place of \f$ p^{ac}_t \f$, except (19),
  * which is written on \f$ p^{ac}_t - r_t \f$, i.e.,
  * \f[
  *   p^{ac}_t + r_t - p^{ac}_{t-1} \leq \ldots \; \text{(12)} \; , \quad
  *   p^{ac}_{t-1} - p^{ac}_t + r_t \leq \ldots \; \text{(13)} \; , \quad
  *   P^{mn}_t u_t \leq p^{ac}_t - r_t \; \text{(19)} \; , \quad
  *   p^{ac}_t + r_t \leq \ldots \; \text{(22)-(25)} \; ,
  * \f]
  * with the same right-hand sides. These rows are valid for every integer
  * point that satisfies (28)-(32): with \f$ p^{ac}_t + r_t \f$ in place of
  * \f$ p^{ac}_t \f$, (12) is (31) when the unit is on at \f$ t - 1 \f$
  * and \f$ t \f$ and the cap \f$ P^{su}_t \f$ of (30) at a start-up,
  * (13) is (32) and, at a start-up, (29), and a unit started at
  * \f$ t - s \f$ has \f$ p^{ac}_t + r_t \leq p^{ac}_{t-1} + \Delta^+_t
  * \leq P^{su}_{t-s} + \sum_{ r = t - s + 1 }^{ t } \Delta^+_r \f$ by (31)
  * and (24) at \f$ t - 1 \f$, which is what (24) and (25) say of
  * \f$ p^{ac}_t + r_t \f$. The rows (26) are not changed: their terms in
  * \f$ w_{t+1+s} \f$, \f$ s \geq 1 \f$, bound the output at \f$ t \f$
  * by a shut-down that comes later, and nothing bounds \f$ r_t \f$ by the
  * output after \f$ t \f$. The rows (28) are still written, while (29)-(32)
  * are not, since the rows above imply them: (29) is (19), (30) is implied
  * by (22)-(25), and, as \f$ v_t \leq 1 - u_{t-1} \f$ and \f$ w_t \leq 1 -
  * u_t \f$, (12) and (13) have right-hand sides not larger than those of
  * (31) and (32) (at \f$ t = 0 \f$ thanks to the cap \f$ \min\{ P^{sd}_0 ,
  * p_{-1} \} \f$ of (13)).
  *
  * <b>Reserves in the DP formulation.</b> If the reserve variables exist,
  * every run \f$ (h,k) \f$ has at each instant \f$ t \f$ of it its own
  * reserves \f$ p^{pr,hk}_t \f$ and \f$ p^{sc,hk}_t \f$ ("pr_h_k_thermal",
  * "sc_h_k_thermal"), linked to those of the unit by
  * \f$ p^{pr}_t = \sum_{ (h,k) } p^{pr,hk}_t \f$ and \f$ p^{sc}_t =
  * \sum_{ (h,k) } p^{sc,hk}_t \f$ ("Eq_Reserve_Const_Thermal", the rows of
  * the primary reserve first), and bound by \f$ p^{pr,hk}_t \leq
  * \rho^{pr}_t p^{hk}_t \f$ and \f$ p^{sc,hk}_t \leq \rho^{sc}_t p^{hk}_t
  * \f$ ("PrimaryRho_DP_Thermal", "SecondaryRho_DP_Thermal"); with
  * \f$ r^{hk}_t = p^{pr,hk}_t + p^{sc,hk}_t \f$, the minimum power rows of
  * the runs are written on \f$ p^{hk}_t - r^{hk}_t \f$, and their maximum
  * power and ramp rows on \f$ p^{hk}_t + r^{hk}_t \f$, the power at
  * \f$ t - 1 \f$ of the ramp rows being left as it is. For a given run
  * these rows are (28)-(32) restricted to it, (31) and (32) at its first
  * instant being implied by (30) and by (29), respectively, since
  * \f$ P^{mx}_t \f$ and \f$ P^{mn}_t \f$ are nonnegative; hence the
  * integer points are the same, while the continuous relaxation is the
  * convex hull of the schedules, as without reserves. The rows (28)-(32),
  * which bind only \f$ p^{ac}_t \f$, \f$ u_t \f$, \f$ v_t \f$ and
  * \f$ w_t \f$, would leave a weaker relaxation, in which the reserve of
  * an instant is lent by a run other than the one that has the power; they
  * are still written, the rows of the runs implying them.
  *
  * <b>Perspective reformulation</b> ("Init_PC_Const_Thermal",
  * "Max_SUSD_PC_Const_Thermal", "Eq_PC_Const_Thermal"), with PCuts. For
  * \f$ P \in \{ P^{mn}_t , P^{mx}_t \} \f$ the two tangent cuts of the
  * perspective of \f$ ( p^{ac}_t )^2 \f$ at the bounds,
  * \f[
  *   z_t \geq 2 P p^{ac}_t - P^2 u_t \;\text{ (3bin, T)} \; , \quad
  *   z_t \geq 2 P p^{ac}_t - P^2 Y_t \;\text{ (pt)} \; , \quad
  *   z^{hk}_t \geq 2 P p^{hk}_t - P^2 y^{hk}_+ \;\text{ (DP)} \; ,
  *   \tag{33}
  * \f]
  * \f$ z^h_t \geq 2 P p^h_t - P^2 Y^h_t \f$ (SU, SUSD) and
  * \f$ \tilde{z}^k_t \geq 2 P \tilde{p}^k_t - P^2 \tilde{Y}^k_t \f$ (SD,
  * SUSD), hold for every \f$ t \f$ and run; the variables of the runs are
  * linked to \f$ z_t \f$ by \f$ z_t = \sum_{ (h,k) } z^{hk}_t \f$ (DP),
  * \f$ z_t = \sum_{ h } z^h_t \f$ (SU, SUSD) and
  * \f$ z_t = \sum_{ k } \tilde{z}^k_t \f$ (SD, SUSD), and in the SUSD
  * formulation \f$ \vartheta_t \geq \sum_{ h } z^h_t \f$ and
  * \f$ \vartheta_t \geq \sum_{ k } \tilde{z}^k_t \f$. The further cuts are
  * separated by generate_dynamic_constraints().
  *
  * <b>Other rows.</b> If InvestmentCost is nonzero,
  * \f$ u_t \leq x \f$ for \f$ t \in \mathcal{T} \f$
  * ("CommitmentDesign_Const_Thermal"). If FixToMaximum is positive,
  * \f$ p^{ac}_t \geq P^{mx}_t \f$ ("FixedGeneration"). If a
  * ReferenceSchedule \f$ \hat{p} \f$ is given,
  * \f$ p^{ac}_t - a^{ref}_t \leq \hat{p}_t \f$ and
  * \f$ - p^{ac}_t - a^{ref}_t \leq - \hat{p}_t \f$
  * ("Norm1_Reference_Schedule"). If the UCBlock has the reactive power,
  * an absent bound being 0 as for the getters and the DP Solvers,
  * \f$ Q^{mn}_t \leq q_t \leq Q^{mx}_t \f$ is added as
  * a BoxConstraint ("ReactivePowerBound_thermal") if neither
  * MaxReactivePowerOn nor MinReactivePowerOn is given and there is no
  * design variable, and otherwise the rows ("ReactivePowerMax_thermal",
  * "ReactivePowerMin_thermal")
  * \f[
  *   q_t \leq Q^{mx,on}_t u_t + Q^{mx}_t \xi \; , \qquad
  *   q_t \geq Q^{mn,on}_t u_t + Q^{mn}_t \xi \; ,
  * \f]
  * where \f$ \xi = x \f$ if the unit has a design variable (and the bound is
  * finite) and \f$ \xi = 1 \f$ otherwise. In every formulation,
  * \f$ 0 \leq p^{ac}_t \leq P^{mx}_t \f$ is added as a BoxConstraint
  * ("ActivePowerBound_thermal"): the rows that tie the power to the
  * commitment imply it, but a Solver that only reads the bounds of the
  * Variable (e.g., a BoxSolver bounding the Objective) needs it to see the
  * power bounded; is_feasible() checks it with the other rows.
  *
  * <b>Changes after the generation.</b> The rows are written by
  * build_rows(), from the data as they are, both here and when a setter
  * changes MaxPower, Availability, InitialPower or (within the values that
  * set_init_updown_time() accepts) InitUpDownTime after the generation
  * [see update_rows()]: the Variable do not depend on these data (the
  * interval \f$ ( 0 , 0 ) \f$ is there whatever \f$ p_{-1} \f$ and the
  * limits, see generate_abstract_variables()), nor do the Variable of a
  * static row, hence a change enters the coefficients and the sides of the
  * static rows, which get the new values, and the number of the dynamic
  * rows (18), (25) and (26), which are added and removed; the abstract
  * representation is then the one a fresh load of the changed data would
  * generate, apart from the order of the dynamic rows.
  *
  * <b>Start-up tiers.</b> With the matching variables of
  * generate_abstract_variables(), the 3bin and T formulations have the rows
  * \f[
  *   \sum_{ t' } \mu_{t' t} \leq v_t \; , \qquad
  *   \sum_{ t } \mu_{t' t} \leq w_{t'} \; , \qquad
  *   \sum_{ t } \mu_{\tau_0 t} \leq 1
  * \f]
  * ("StartUpTierOn_Const_Thermal" the first, "StartUpTierOff_Const_Thermal"
  * the others), and with the indicators the rows
  * \f[
  *   \sum_{ s } \eta^s_t \leq v_t \; , \qquad
  *   \eta^s_t \leq \sum_{ t - t' \in W_s } w_{t'} + [ t - \tau_0 \in W_s ]
  * \f]
  * in the same two groups, where \f$ W_s \f$ are the durations
  * \f$ d \geq \tau^- \f$ of the tier \f$ s \f$ and the last term is 1
  * only for a unit off before the horizon whose duration
  * \f$ t - \tau_0 \f$ is in \f$ W_s \f$; a change of InitUpDownTime
  * only changes these sides.
  *
  * Before the ramp rows are built, the method throws std::logic_error if the
  * unit is on before the horizon and DeltaRampUp is given with
  * \f$ p_{-1} + \Delta^+_0 < P^{mn}_0 \f$, or DeltaRampDown is given with
  * \f$ p_{-1} - \Delta^-_0 > P^{mx}_0 \f$ (also if a shut-down at 0 would
  * make the schedule feasible). */

 void generate_abstract_constraints( Configuration * stcc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// generate the dynamic constraint of the ThermalUnitBlock
 /** With PCuts (see generate_abstract_variables()), separates the
  * perspective cuts of the quadratic cost at the current values of the
  * Variable and adds the violated ones to the dynamic group "PC_cuts_Thermal";
  * otherwise it does nothing. Two parameters drive the separation: a
  * tolerance \f$ \varepsilon \f$ (1e-6 by default) below which the
  * commitment of a run is taken as 0, and a relative threshold
  * \f$ \delta \f$ (1e-7 by default) on the violation. They are read from
  * \p dycc if it is a SimpleConfiguration< double > (\f$ \delta \f$) or a
  * SimpleConfiguration< std::pair< double , double > > (\f$ \delta \f$,
  * \f$ \varepsilon \f$), and otherwise in the same way from
  * f_BlockConfig->f_dynamic_constraints_Configuration.
  *
  * Let \f$ ( \hat{p} , \hat{z} , \hat{y} ) \f$ be the current values of a
  * power, of its perspective variable and of its commitment, i.e.,
  * \f$ ( p^{ac}_t , z_t , u_t ) \f$ in the 3bin and T formulations,
  * \f$ ( p^{ac}_t , z_t , Y_t ) \f$ in the pt one,
  * \f$ ( p^{hk}_t , z^{hk}_t , y^{hk}_+ ) \f$ in the DP one,
  * \f$ ( p^h_t , z^h_t , Y^h_t ) \f$ in the SU and SUSD ones and
  * \f$ ( \tilde{p}^k_t , \tilde{z}^k_t , \tilde{Y}^k_t ) \f$ in the SD and
  * SUSD ones, in the notation of generate_abstract_constraints(). If
  * \f$ \hat{y} > \varepsilon \f$, \f$ \check{p} = \hat{p} / \hat{y} \f$ and
  * \f$ m = \max\{ 1 , \hat{z} + \check{p}^2 \hat{y} \} \f$ satisfy
  * \f$ \hat{p}^2 / \hat{y} - \hat{z} \geq \delta m \f$ (the violation of
  * the perspective constraint \f$ z \, y \geq p^2 \f$ at the point,
  * relative to its size, and absolute when the size is below 1), the
  * cut
  * \f[
  *   z \geq 2 \check{p} \, p - \check{p}^2 \, y \; ,
  * \f]
  * tangent to the perspective of \f$ p^2 \f$ at \f$ \check{p} \f$, is added
  * with the corresponding variables, the commitment \f$ y \f$ being the
  * sum of arc variables that defines \f$ Y_t \f$, \f$ Y^h_t \f$ or
  * \f$ \tilde{Y}^k_t \f$ in the formulations where it is one.
  *
  * The cut is not added if one on the same \f$ z \f$ with the same
  * \f$ \check{p} \f$, up to a relative \f$ 10^{-9} \f$, is in the group
  * already: each cut is a Constraint of the Block for good, and the Solver
  * that has given it to a solve and has seen it dropped is expected to give
  * it again by itself. */

 void generate_dynamic_constraints( Configuration * dycc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// adds the arcs of the path of the current schedule
 /** In the restricted DP formulation [see DPRestr], adds the arcs of the
  * path of the current commitment \f$ u \f$ that are not there yet, each
  * with its variable \f$ y_\pm^{hk} \f$, the powers \f$ p_t^{hk} \f$ of an
  * on-arc (and with PCuts its \f$ z_t^{hk} \f$) and their rows, and then
  * writes the path [see
  * set_path_solution()]; nothing is added if \f$ u \f$ is fractional or is
  * not a path of the graph. It does nothing in any other formulation.
  *
  * \p dyvv, or f_BlockConfig->f_dynamic_variables_Configuration if it is
  * nullptr, is either nullptr or a SimpleConfiguration< int >, whose only
  * value allowed is 0, the path of the schedule.
  *
  * Arcs are never removed: one whose run the data later make infeasible is
  * fixed to 0 by its rows [see update_rows()]. */

 void generate_dynamic_variables( Configuration * dyvv = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// generate the objective of the ThermalUnitBlock
 /** Generates the Objective of the ThermalUnitBlock, a DQuadFunction to be
  * minimized, which in the notation of generate_abstract_variables() is
  * \f{align*}{
  *   & \sum_{ t = t_0 }^{ T - 1 } ( c^{su}_t v_t
  *     + c^{sd}_t w_t ) + \sum_{ t \in \mathcal{T} } \bigl( a_t
  *     ( p^{ac}_t )^2 + b_t p^{ac}_t + c_t u_t \bigr) \\
  *   & + \sum_{ t \in \mathcal{T} } \bigl( c^{pr}_t p^{pr}_t
  *     + c^{sc}_t p^{sc}_t + a^{ref}_t + b^q_t q_t \bigr)
  *     + \kappa( y ) + c^{inv} x \; , \tag{34}
  * \f}
  * the cost of one copy of the unit (see UnitBlock::replicate()), where
  * \f$ a_t \f$, \f$ b_t \f$,
  * \f$ c_t \f$, \f$ c^{su}_t \f$, \f$ c^{sd}_t \f$, \f$ c^{pr}_t \f$,
  * \f$ c^{sc}_t \f$, \f$ b^q_t \f$ and \f$ c^{inv} \f$ are the data of
  * deserialize(), and every term whose variables do not exist is absent:
  * the shut-down term if ShutDownCost is absent or zero, the reserve terms
  * if the reserve variables do not exist, the term
  * \f$ a^{ref}_t \geq | p^{ac}_t - \hat{p}_t | \f$ (the variable
  * "v_abs_refschd", with coefficient 1) if there is no
  * ReferenceSchedule, the reactive term if the UCBlock has no reactive
  * power, and the investment term if InvestmentCost is zero. The costs
  * \f$ c^{pr}_t \f$ and \f$ c^{sc}_t \f$ are 0 when they are not given,
  * and the term of a reserve whose Variable exist is in the Objective if
  * its cost is nonzero at some instant or if the Configuration of the
  * Objective asks for it: \p objc, or, if it is not a
  * SimpleConfiguration< int >, the f_objective_Configuration of the
  * BlockConfig, whose value has bit 0 set for the primary reserve and bit
  * 1 for the secondary one (default 0). A term with cost 0 is there for a
  * Solver that changes the coefficients of the Objective, say a
  * LagrangianDualSolver pricing the reserve requirements of the UCBlock;
  * without it, set_primary_spinning_reserve_cost() and
  * set_secondary_spinning_reserve_cost() refuse a nonzero cost once the
  * Objective is generated, as set_shutdown_costs() does for a unit whose
  * Objective has no shut-down term.
  *
  * Each term is the cost of one instant (see the class documentation).
  * The term \f$ \kappa( y ) \f$ of the start-up tiers, absent without
  * them, is \f$ \sum \kappa_{s(h - 1 - k)} y^{kh}_- \f$ over the off-arcs
  * \f$ ( k , h ) \f$ with \f$ h \leq T \f$ in the pt, DP, SU, SD and SUSD
  * formulations (\f$ k \f$ read as \f$ \tau_0 \f$ for the off run of a
  * unit off before the horizon), and in the 3bin and T formulations
  * \f$ \sum_t \kappa_S v_t \f$ plus \f$ \sum ( \kappa_{s(t - t')} -
  * \kappa_S ) \mu_{t' t} \f$, or \f$ \sum ( \kappa_s - \kappa_S ) \eta^s_t
  * \f$ with SUTypes [see the class documentation]. Apart from it, all the
  * formulations have the same Objective, with one exception: with PCuts the
  * quadratic term \f$ a_t ( p^{ac}_t )^2 \f$ is replaced by \f$ a_t z_t \f$
  * in the 3bin, T and pt formulations, by
  * \f$ a_t \sum_{ (h,k) } z^{hk}_t \f$ in the DP one (\f$ a_t z_t \f$ in
  * the restricted DP one, \f$ z_t = \sum_{ (h,k) } z^{hk}_t \f$ being a
  * row, so that a new arc changes the rows and not the Objective),
  * \f$ a_t \sum_{ h } z^h_t \f$ in the SU one,
  * \f$ a_t \sum_{ k } \tilde{z}^k_t \f$ in the SD one and
  * \f$ a_t \vartheta_t \f$ in the SUSD one (see
  * generate_abstract_constraints()), the variables \f$ p^{ac}_t \f$ then
  * having no quadratic coefficient. The order of the Variable in the
  * DQuadFunction is that of (34): \f$ v \f$, \f$ w \f$ (if any),
  * \f$ p^{ac} \f$, \f$ u \f$, \f$ a^{ref} \f$ (if any), \f$ p^{pr} \f$,
  * \f$ p^{sc} \f$ (if any), the perspective variables (if any), \f$ q \f$
  * (if any), the Variable of \f$ \kappa( y ) \f$ but \f$ v \f$ (if any),
  * and \f$ x \f$ (if any) last. */

 void generate_objective( Configuration * objc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// ignore reserve netCDF variables when a ThermalUnitBlock is deserialized
 /** This function instructs the ThermalUnitBlock to ignore the reserve netCDF
  * variables, namely "PrimaryRho" and "SecondaryRho", when it is
  * deserialized.
  *
  * The setting is process-wide (it holds for every ThermalUnitBlock) and
  * cannot be undone; it is meant to be made once, before any
  * ThermalUnitBlock is deserialized. The flag is atomic, so calling this
  * while other threads deserialize ThermalUnitBlock is not a data race, but
  * whether those deserializations see the setting is then unspecified. */

 static void ignore_reserve( void ) {
  f_ignore_netcdf_vars.store( true , std::memory_order_relaxed );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------- Methods for checking the ThermalUnitBlock ----------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for checking solution information in the ThermalUnitBlock
 * @{ */

 /// returns true if the current solution is (approximately) feasible
 /** This function returns true if and only if the solution encoded in the
  * current value of the Variable of this ThermalUnitBlock is approximately
  * feasible within the given tolerance. That is, a solution is considered
  * feasible if and only if
  *
  * -# each ColVariable is feasible; and
  *
  * -# the violation of each Constraint of this ThermalUnitBlock is not
  *    greater than the tolerance.
  *
  * All the groups of Variable and of Constraint of the Block are checked,
  * those that a derived class adds included. Every Constraint of this
  * ThermalUnitBlock is a RowConstraint, a FRowConstraint or a BoxConstraint
  * (a ZOConstraint being checked on its Variable), and its violation is
  * given by either the relative (see RowConstraint::rel_viol())
  * or the absolute violation (see RowConstraint::abs_viol()), depending on
  * the Configuration that is provided.
  *
  * The tolerance and the type of violation can be provided by either \p fsbc
  * or f_BlockConfig->f_is_feasible_Configuration and they are determined as
  * follows:
  *
  * - If \p fsbc is not a nullptr and it is a pointer to a
  *   SimpleConfiguration< double >, then the tolerance is the value present
  *   in that SimpleConfiguration and the relative violation is considered.
  *
  * - If \p fsbc is not nullptr and it is a
  *   SimpleConfiguration< std::pair< double , int > >, then the tolerance is
  *   fsbc->f_value.first and the type of violation is determined by
  *   fsbc->f_value.second (any nonzero number for relative violation and
  *   zero for absolute violation);
  *
  * - Otherwise, if both f_BlockConfig and
  *   f_BlockConfig->f_is_feasible_Configuration are not nullptr and the
  *   latter is a pointer to either a SimpleConfiguration< double > or to a
  *   SimpleConfiguration< std::pair< double , int > >, then the values of the
  *   parameters are obtained analogously as above;
  *
  * - Otherwise, by default, the tolerance is Block::DefaultFeasTol and the
  *   relative violation is considered.
  *
  * This function considers only the abstract representation to
  * determine if the solution is feasible. So, the parameter \p useabstract is
  * ignored. If no abstract Variable has been generated, then this
  * function returns true. Moreover, if no abstract Constraint has been
  * generated, the solution is considered to be feasible with respect to the
  * set of Variable only. Notice also that, before checking if the solution
  * satisfies a Constraint, the Constraint is computed (Constraint::compute()).
  *
  * @param useabstract This parameter is ignored.
  *
  * @param fsbc The pointer to a Configuration that specifies the tolerance
  *             and the type of violation that must be considered. */

 bool is_feasible( bool useabstract = false ,
                   Configuration * fsbc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// returns true if the schedule in the Solution is feasible
 /** Returns true if the schedule that the given :UnitBlockSolution holds,
  * i.e. the commitment, the active power and the spinning reserves of the
  * unit, is feasible: the values are read out of it and checked against the
  * data of the unit, i.e. the operational bounds of the power, the ramps
  * with the limits of the start-up and of the shut-down, the minimum up and
  * down times and the state the unit comes from, so that the Variable of the
  * ThermalUnitBlock are neither needed nor touched
  * [see Block::is_sol_feasible()]. Those are the constraints of the unit for
  * an integral commitment, which is what the formulations of it encode; a
  * commitment that is not integral is therefore not declared feasible, as a
  * Solution that says it holds a direction is not, the feasible region of a
  * unit being bounded. A unit that carries something the schedule does not
  * answer for is left to the check of the base class
  * [see is_sol_feasible_physical()]. */

 bool is_sol_feasible( Solution * sol ,
		       Configuration * fsbc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// true if is_sol_feasible() reads the Solution and leaves the Variable be
 /** Returns true if is_sol_feasible() checks the schedule against the data of
  * the unit, which it does unless the unit carries something that the
  * schedule does not answer for: a dimensioning variable, the reactive
  * power, a reference schedule or a fixed Variable of a
  * formulation that the schedule only implies. In those cases the check goes
  * through the abstract representation, and therefore through the Variable,
  * as the base class does it. A :ThermalUnitBlock with constraints of its
  * own that the schedule does not answer for says so here. */

 [[nodiscard]] bool is_sol_feasible_physical( void ) const override;


/** @} ---------------------------------------------------------------------*/
/*--------- METHODS FOR READING THE DATA OF THE ThermalUnitBlock -----------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the data of the ThermalUnitBlock
 *
 * These methods allow to read data that must be common to (in principle) all
 * the kind of electrical generation units, i.e.:
 *
 * - fixed consumption when the unit is off;
 *
 * - the contribution to the inertia depending on the commitment status.
 * @{ */

 /// returns the initial power value
 double get_initial_power( void ) const { return( f_InitialPower ); }

 /// returns the init up and down time value
 int get_init_up_down_time( void ) const { return( f_InitUpDownTime ); }

 /// returns the minimum allowed up time value
 Index get_min_up_time( void ) const { return( f_MinUpTime ); }

 /// returns the minimum allowed down time value
 Index get_min_down_time( void ) const { return( f_MinDownTime ); }

 /// returns the investment cost
 double get_investment_cost( void ) const { return( f_InvestmentCost ); }

 /// true if the unit has a design Variable, i.e., a nonzero investment cost
 bool has_design( void ) const override { return( f_InvestmentCost != 0 ); }

 /// returns the current cost of the design (investment) variable
 /** Returns the current cost of the design (investment) variable, in the same
  * units as get_investment_cost(), those of one copy: i.e. the variable's
  * Objective coefficient. This equals f_InvestmentCost when
  * the Objective is in its "original" state, but it may differ if a dualizing
  * Solver has changed the coefficient (e.g. the non-anticipativity multiplier
  * in a nested Lagrangian); Solvers that consume the structural data (the DP
  * Solvers) must use this, rather than get_investment_cost(), as the actual
  * cost of building the unit. Returns 0 if the unit has no design variable,
  * and f_InvestmentCost if the Objective has not been generated yet. */
 double get_design_cost( void ) const;

 /// returns the installable capacity by the user
 double get_capacity( void ) const { return( f_Capacity ); }

/*--------------------------------------------------------------------------*/
 /// returns the vector of nominal minimum active power output
 /** This method returns (a const reference to) the vector containing the
  * nominal minimum active power output of the unit for all time steps. When
  * the unit is available, get_min_power()[ t ] gives the minimum active power
  * output of the unit at time t in { 0, ..., get_time_horizon() - 1}. */

 const std::vector< double > & get_min_power( void ) const {
  return( v_MinPower );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the minimum power of the \p generator at time \p t

 double get_min_power( Index t , Index generator = 0 ) const override {
  return( ( v_MinPower.size() > t ) ? v_MinPower[ t ] : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of nominal maximum active power output
 /** This method returns (a const reference to) the vector containing the
  * nominal maximum active power output of the unit for all time steps. When
  * the unit is available, get_max_power()[ t ] gives the maximum active power
  * output of the unit at time t in { 0 , ..., get_time_horizon() - 1 }. */

 const std::vector< double > & get_max_power( void ) const {
  return( v_MaxPower );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the maximum power of \p generator at time \p t

 double get_max_power( Index t , Index generator = 0 ) const override {
  return( ( v_MaxPower.size() > t ) ? v_MaxPower[ t ] : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the minimum reactive power of \p generator at time t

 double get_min_reactive_power( Index t , Index generator = 0 )
  const override {
  return( ( v_MinReactivePower.size() > t ) ? v_MinReactivePower[ t ] : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the maximum reactive power of \p generator at time t

 double get_max_reactive_power( Index t , Index generator = 0 )
  const override {
  return( ( v_MaxReactivePower.size() > t ) ? v_MaxReactivePower[ t ] : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the commitment-gated minimum reactive power coefficient
 /** The reactive power bound depends on the commitment \f$ u_t \f$:
  * \f[
  *   Q^{mn}_t + Q^{mn,on}_t u_t \leq q_t \leq Q^{mx}_t + Q^{mx,on}_t u_t \; ,
  * \f]
  * where get_min_reactive_power() and get_max_reactive_power() return
  * \f$ Q^{mn}_t \f$ and \f$ Q^{mx}_t \f$ (the bounds when the unit is
  * off) and this method returns \f$ Q^{mn,on}_t \f$. Zero (the default)
  * gives the plain box \f$ [ Q^{mn}_t , Q^{mx}_t ] \f$ (see
  * generate_abstract_constraints()). */

 double get_min_reactive_power_on( Index t , Index generator = 0 ) const {
  return( ( v_MinReactivePowerOn.size() > t ) ?
	  v_MinReactivePowerOn[ t ] : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the commitment-gated maximum reactive power coefficient
 /** The coefficient \f$ Q^{mx,on}_t \f$ of \f$ u_t \f$ in the reactive
  * bound; see get_min_reactive_power_on(). */

 double get_max_reactive_power_on( Index t , Index generator = 0 ) const {
  return( ( v_MaxReactivePowerOn.size() > t ) ?
	  v_MaxReactivePowerOn[ t ] : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the operational minimum active power output at the time t
 /** This method returns the operational minimum active power output of the
  * unit at time \p t. See get_availability() for the definition of
  * operational minimum power.
  *
  * @param t A time instant between 0 and get_time_horizon() - 1.
  *
  * @return The operational minimum active power output of the unit at the
  *         given time. */

 double get_operational_min_power( Index t ) const {
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_operational_min_power: "
			    "invalid time index " + std::to_string( t ) ) );
  return( compute_operational_min_power( v_MinPower[ t ] ,
                                         get_availability( t ) ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the operational maximum active power output at time \p t
 /** This method returns the operational maximum active power output of the
  * unit at time \p t. See get_availability() for the definition of
  * operational maximum power.
  *
  * @param t A time instant between 0 and get_time_horizon() - 1.
  *
  * @return The operational maximum active power output of the unit at the
  *         given time. */

 double get_operational_max_power( Index t ) const {
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_operational_max_power: "
			    "invalid time index " + std::to_string( t ) ) );
  return( compute_operational_max_power( v_MaxPower[ t ] ,
                                         get_availability( t ) ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the availability of the unit at all time instants
 /** This method returns (a const reference to) the vector containing the
  * availability of the unit at all time instants. For each t in { 0 , ... ,
  * get_time_horizon() - 1 }, get_availability()[ t ] is the availability of
  * the unit at time t, which is a number between 0 and 1. When the
  * availability of the unit is zero, the unit is not under operation (for
  * instance, due to an outage or maintenance). When the availability of the
  * unit is 1, it is fully available and operating at maximum capacity.
  *
  * The availability of the unit determines its operational minimum and
  * maximum active power output, i.e., the effective bounds on the active
  * power output under which the unit operates. For each t in {0, ...,
  * get_time_horizon() - 1}, the operational maximum and minimum power are
  * \f$ P^{mx}_t = \chi_t \, \mathrm{MaxPower}[ t ] \f$ and
  * \f$ P^{mn}_t = \mathrm{MinPower}[ t ] \f$ if \f$ \chi_t > 0 \f$,
  * \f$ P^{mn}_t = 0 \f$ if \f$ \chi_t = 0 \f$, where \f$ \chi_t \f$ is the
  * availability and MinPower[ t ], MaxPower[ t ] are the nominal bounds
  * returned by get_min_power() and get_max_power() (see deserialize()). */

 const std::vector< double > & get_availability( void ) const {
  return( v_Availability );
  }

/*--------------------------------------------------------------------------*/
 /// returns the availability of the unit at time \p t

 double get_availability( Index t ) const {
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_availability: invalid "
                            "time index " + std::to_string( t ) ) );
  if( v_Availability.empty() )
   return( 1.0 );
  return( v_Availability[ t ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of primary rho
 /** The returned vector contains the primary rho at each time; it is
  * empty if the datum is not given (or, for a rho, if it is zero at every
  * instant), and otherwise its size is get_time_horizon(). */

 const std::vector< double > & get_primary_rho( void ) const {
  return( v_PrimaryRho );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of secondary rho
 /** The returned vector contains the secondary rho at each time; it is
  * empty if the datum is not given (or, for a rho, if it is zero at every
  * instant), and otherwise its size is get_time_horizon(). */

 const std::vector< double > & get_secondary_rho( void ) const {
  return( v_SecondaryRho );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of primary spinning-reserve cost
 /** The cost \f$ c^{pr}_t \f$ of the primary reserve, which, unlike the
  * participation factor (get_primary_rho()), may be modified (e.g., by a
  * Lagrangian price). Empty if it is zero at every instant, which is its
  * default. */

 const std::vector< double > & get_primary_spinning_reserve_cost( void )
  const {
  return( v_PrimarySpinningReserveCost );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of secondary spinning-reserve cost
 /** The objective coefficient on the secondary spinning-reserve variables;
  * see get_primary_spinning_reserve_cost(). */

 const std::vector< double > & get_secondary_spinning_reserve_cost( void )
  const {
  return( v_SecondarySpinningReserveCost );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of delta ramp-up
 /** The returned vector contains the delta ramp-up at each time; it is
  * empty if the datum is not given (or, for a rho, if it is zero at every
  * instant), and otherwise its size is get_time_horizon(). */

 const std::vector< double > & get_delta_ramp_up( void ) const {
  return( v_DeltaRampUp );
  }

/*--------------------------------------------------------------------------*/
 /// returns the delta ramp-up at the time \p t
 /** This function return the delta ramp-up at time \p t, which is assumed
  * to be between 0 and get_time_horizon() - 1, i.e., the maximum increase
  * of the active power from t - 1 to t (from InitialPower if t == 0). */

 double get_delta_ramp_up( Index t ) const {
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_delta_ramp_up: invalid "
                            "time index " + std::to_string( t ) ) );
  if( v_DeltaRampUp.empty() )
   return( get_max_power( t ) );
  return( v_DeltaRampUp[ t ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of delta ramp-down
 /** The returned vector contains the delta ramp-down at each time; it is
  * empty if the datum is not given (or, for a rho, if it is zero at every
  * instant), and otherwise its size is get_time_horizon(). */

 const std::vector< double > & get_delta_ramp_down( void ) const {
  return( v_DeltaRampDown );
  }

/*--------------------------------------------------------------------------*/
 /// returns the delta ramp-down at the time \p t
 /** This function return the delta ramp-down at the time \p t, which is
  * assumed to be between 0 and get_time_horizon() - 1, i.e., the maximum
  * decrease of the active power from t - 1 to t (from InitialPower if
  * t == 0). */

 double get_delta_ramp_down( Index t ) const {
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_delta_ramp_down: invalid "
                            "time index " + std::to_string( t ) ) );
  if( v_DeltaRampDown.empty() )
   return( get_max_power( t ) );
  return( v_DeltaRampDown[ t ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the increase the ramp-up limits allow from \p from - 1 to \p to
 /** Returns \f$ \sum_{r = from}^{to} \Delta^+_r \f$, i.e., the
  * maximum increase of the active power over the steps from \p from - 1
  * (InitialPower if \p from == 0) to \p to, 0 if \p from > \p to. */

 double ramp_up_sum( Index from , Index to ) const {
  double sum = 0;
  for( Index t = from ; t <= to ; ++t )
   sum += get_delta_ramp_up( t );
  return( sum );
  }

/*--------------------------------------------------------------------------*/
 /// returns the decrease the ramp-down limits allow from \p from - 1 to \p to
 /** Returns \f$ \sum_{r = from}^{to} \Delta^-_r \f$, i.e., the
  * maximum decrease of the active power over the steps from \p from - 1
  * (InitialPower if \p from == 0) to \p to, 0 if \p from > \p to. */

 double ramp_down_sum( Index from , Index to ) const {
  double sum = 0;
  for( Index t = from ; t <= to ; ++t )
   sum += get_delta_ramp_down( t );
  return( sum );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of quadratic term
 /** Returns the coefficients \f$ a_t \f$ of the quadratic term of the cost,
  * of size get_time_horizon(), one value per instant (deserialize() expands
  * a datum given by intervals, and fills an absent one with zeros). */

 const std::vector< double > & get_quad_term( void ) const {
  return( v_QuadTerm );
  }

/*--------------------------------------------------------------------------*/
/// returns the coefficient of the quadratic term of the power cost function
/** This function returns the coefficient of the quadratic term of the
 * quadratic function that represents the cost of the power produced by the
 * unit at the time \p t.
 *
 * @param t A time instant between 0 and get_time_horizon() - 1.
 *
 * @return The coefficient of the quadratic term of the quadratic function
 *         that represents the cost of the power produced by the unit at the
 *         given time instant. */

 double get_quad_term( Index t ) const {
  if( v_QuadTerm.empty() )
   return( 0 );
  if( v_QuadTerm.size() == 1 )
   return( v_QuadTerm.front() );
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_quad_term: invalid "
                            "time index " + std::to_string( t ) ) );
  return( v_QuadTerm[ t ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of linear term
 /** Returns the coefficients \f$ b_t \f$ of the linear term of the cost,
  * of size get_time_horizon(), one value per instant (deserialize() expands
  * a datum given by intervals, and fills an absent one with zeros). */

 const std::vector< double > & get_linear_term( void ) const {
  return( v_LinearTerm );
 }

/*--------------------------------------------------------------------------*/
/// returns the coefficient of the linear term of the power cost function
/** This function returns the coefficient of the linear term of the quadratic
 * function that represents the cost of the power produced by the unit at the
 * time \p t.
 *
 * @param t A time instant between 0 and get_time_horizon() - 1.
 *
 * @return The coefficient of the linear term of the quadratic function that
 *         represents the cost of the power produced by the unit at the given
 *         time instant. */

 double get_linear_term( Index t ) const {
  if( v_LinearTerm.empty() )
   return( 0 );
  if( v_LinearTerm.size() == 1 )
   return( v_LinearTerm.front() );
  assert( v_LinearTerm.size() == f_time_horizon );
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_linear_term: invalid "
                            "time index " + std::to_string( t ) ) );
  return( v_LinearTerm[ t ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the (dualized) linear cost coefficient of the reactive power
 /** The reactive power variable q[t] has no cost in the unit's own objective,
  * but a Solver that dualizes a constraint involving it (e.g. a
  * LagrangianDualSolver dualizing the reactive-power node balance) injects a
  * linear coefficient on q[t] into the objective; set_reactive_linear_term()
  * mirrors it here. The vector follows the same empty/size-1/size-horizon
  * convention as get_linear_term(). */

 const std::vector< double > & get_reactive_linear_term( void ) const {
  return( v_ReactiveLinearTerm );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of constant term
 /** Returns the coefficients \f$ c_t \f$ of the commitment in the cost,
  * of size get_time_horizon(), one value per instant (deserialize() expands
  * a datum given by intervals, and fills an absent one with zeros). */

 const std::vector< double > & get_const_term( void ) const {
  return( v_ConstTerm );
  }

/*--------------------------------------------------------------------------*/
/// returns the constant term of the power cost function
/** This function returns the constant term of the function that represents
 * the cost of the power produced by the unit at the given time instant. This
 * is the fixed cost incurred when the unit is committed at time \p t.
 *
 * @param t A time instant between 0 and get_time_horizon() - 1.
 *
 * @return The fixed cost when the unit is committed at the given time
 *         instant. */

 double get_const_term( Index t ) const {
  if( v_ConstTerm.empty() )
   return( 0 );
  if( v_ConstTerm.size() == 1 )
   return( v_ConstTerm.front() );
  assert( v_ConstTerm.size() == f_time_horizon );
  if( t >= f_time_horizon )
   throw( std::logic_error( "ThermalUnitBlock::get_const_term: invalid "
                            "time index " + std::to_string( t ) ) );
  return( v_ConstTerm[ t ] );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of start-up costs
 /** Returns the start-up costs \f$ c^{su}_t \f$,
  * of size get_time_horizon(), one value per instant (deserialize() expands
  * a datum given by intervals, and fills an absent one with zeros). */

 const std::vector< double > & get_start_up_cost( void ) const {
  return( v_StartUpCost );
  }

/*--------------------------------------------------------------------------*/
 /// returns the delays \f$ L_s \f$ of the start-up tiers, empty if none

 const std::vector< Index > & get_start_up_tier_delay( void ) const {
  return( v_StartUpTierDelay );
  }

/*--------------------------------------------------------------------------*/
 /// returns the costs \f$ \kappa_s \f$ of the start-up tiers, empty if none

 const std::vector< double > & get_start_up_tier_cost( void ) const {
  return( v_StartUpTierCost );
  }

/*--------------------------------------------------------------------------*/
 /// the tier \f$ s(d) - 1 \f$, from 0, of a start-up after \p d instants
 /// off with the delays \p delay (0 if there are none)

 static Index start_up_tier( const std::vector< Index > & delay , Index d ) {
  return( Index( std::max( std::upper_bound( delay.begin() , delay.end() ,
                                             d ) - delay.begin() ,
                           std::ptrdiff_t( 1 ) ) - 1 ) );
  }

/*--------------------------------------------------------------------------*/
 /// the cost \f$ \kappa_{s(d)} \f$ of the tier of a start-up after \p d
 /// instants off, 0 if the unit has no tiers

 double start_up_tier_cost( Index d ) const {
  if( v_StartUpTierCost.empty() )
   return( 0 );
  return( v_StartUpTierCost[ start_up_tier( v_StartUpTierDelay , d ) ] );
  }

/*--------------------------------------------------------------------------*/
 /// the cost \f$ c^{su}_t + \kappa_{s(d)} \f$ of a start-up at \p t after
 /// \p d instants off

 double start_up_cost( Index t , Index d ) const {
  return( ( v_StartUpCost.empty() ? 0 : v_StartUpCost[ t ] ) +
          start_up_tier_cost( d ) );
  }

/*--------------------------------------------------------------------------*/
 /// the least cost of a start-up at \p t over the durations the minimum
 /// down time allows, i.e., \f$ c^{su}_t + \kappa_{s(\tau^-)} \f$, the
 /// costs of the tiers being nondecreasing

 double least_start_up_cost( Index t ) const {
  return( start_up_cost( t , f_MinDownTime ) );
  }

/*--------------------------------------------------------------------------*/
 /// the Variable of the Objective that pay the start-up tiers, each with the
 /// coefficient that the tier costs \p kappa give it
 /** Empty without tiers and before generate_objective(). These are the
  * coefficients that set_startup_tier_costs() writes for the costs \p kappa
  * (the arcs of the off runs, or the matching variables or the indicators,
  * see the class documentation), so that a change of the costs can also be
  * made through the Objective, all the Variable of a tier changing alike.
  * In 3bin and T the cost of the last tier is on the start-up variables,
  * whose coefficients a change through the Objective gives to StartUpCost:
  * there std::invalid_argument is thrown if the last cost in \p kappa is
  * not the current one, which only set_startup_tier_costs() can change.
  * A change through the Objective that set_startup_tier_costs() would
  * refuse (costs decreasing with the delay, a tier whose Variable get
  * different costs, the last tier in 3bin and T) is refused before
  * anything changes, and the Objective is given back the coefficients of
  * the physical representation, those of the other sections of the same
  * Modification included. In 3bin and T the result is empty also when no
  * start-up can be shorter than the cold delay (\f$ L_S \le \tau^- \f$)
  * and with a single tier, which leave no Variable of a tier, hence no
  * change through the Objective. */

 std::vector< std::pair< ColVariable * , double > > start_up_tier_objective(
                                  const std::vector< double > & kappa ) const;

/*--------------------------------------------------------------------------*/
 /// the number of Variable that generate_objective() puts in the Objective
 /** Those of the ThermalUnitBlock and those appended by a derived class
  * [see objective_tail()], 0 before generate_objective(); others (e.g., a
  * LagBFunction) may add more after them. */

 Index objective_size( void ) const {
  return( f_obj_ntub + objective_tail() );
  }

/*--------------------------------------------------------------------------*/
 /// returns the reference schedule of the unit, if it has one
 /** Returns the vector of the power the unit is asked to follow, empty if it
  * has none; the deviation from it is a term of the Objective [see
  * generate_objective()]. */

 const std::vector< double > & get_reference_schedule( void ) const {
  return( v_RefSchedule );
  }

/*--------------------------------------------------------------------------*/
 /// tells whether the unit produces its maximum power at every instant
 /** Returns true if "FixToMaximum" is positive [see deserialize()], i.e., if
  * the rows \f$ p^{ac}_t \geq P^{mx}_t \f$ ("FixedGeneration") are there
  * [see generate_abstract_constraints()]. */

 bool is_fixed_to_maximum( void ) const { return( f_fixToMax > 0 ); }

/*--------------------------------------------------------------------------*/
 /// returns the vector of shut-down costs
 /** The returned vector contains the shut-down cost \f$ c^{sd}_t \f$, empty
  * if the unit pays nothing to shut down and of get_time_horizon() elements
  * otherwise. The cost is paid at
  * the instant the unit goes off. */

 const std::vector< double > & get_shut_down_cost( void ) const {
  return( v_ShutDownCost );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of fixed consumption
 /** Returns a pointer to the fixed consumption \f$ P^{au}_t \f$ of the
  * unit when it is off (see deserialize()), one value per instant, or
  * nullptr if the unit has none. */

 const double * get_fixed_consumption( Index generator ) const override {
  if( v_FixedConsumption.empty() )
   return( nullptr );
  return( &( v_FixedConsumption.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of inertia commitment
 /** Returns a pointer to the inertia \f$ h^u_t \f$ the unit gives when it
  * is on (see deserialize()), one value per instant, or nullptr if the
  * unit gives none. */

 const double * get_inertia_commitment( Index generator ) const override {
  if( v_InertiaCommitment.empty() )
   return( nullptr );
  return( &( v_InertiaCommitment.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the start-up limit

 const std::vector< double > & get_start_up_limit( void ) const {
  return( v_StartUpLimit );
  }

/*--------------------------------------------------------------------------*/
 /// returns the shut-down limit

 const std::vector< double > & get_shut_down_limit( void ) const {
  return( v_ShutDownLimit );
  }

/*--------------------------------------------------------------------------*/

/**@} ----------------------------------------------------------------------*/
/*--------- METHODS FOR READING THE Variable OF THE ThermalUnitBlock -------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the Variable of the ThermalUnitBlock
 *
 * These methods allow to read the each group of Variable that any
 * ThermalUnitBlock in principle has (although some may not):
 *
 * - commitment variables;
 *
 * - active and reactive power variables;
 *
 * - primary spinning reserve variables;
 *
 * - secondary spinning reserve variables;
 *
 * - start up variables;
 *
 * - shut down variables.
 * @{ */

 /// returns the vector of commitment variables

 bool has_commitment( void ) const override { return( true ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ColVariable * get_commitment( Index generator ) override {
  if( v_commitment.empty() )
   return( nullptr );
  return( &( v_commitment.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of active_power variables

 ColVariable * get_active_power( Index generator ) override {
  if( v_active_power.empty() )
   return( nullptr );
  return( &( v_active_power.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of reactive power variables

 ColVariable * get_reactive_power( Index generator ) override {
  if( v_reactive_power.empty() )
   return( nullptr );
  return( &( v_reactive_power.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of primary_spinning_reserve variables

 /// the unit provides the reserve only if it has any to give
 /** The enclosing UCBlock asking for the reserve is not enough, the unit has
  * to have some to give: this is the very condition with which the Variable
  * are generated, said in terms of the data alone. */

 bool has_primary_reserve( void ) const override {
  return( ( reserve_vars & 1u ) && ( ! v_PrimaryRho.empty() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool has_secondary_reserve( void ) const override {
  return( ( reserve_vars & 2u ) && ( ! v_SecondaryRho.empty() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ColVariable * get_primary_spinning_reserve( Index generator ) override {
  if( v_primary_spinning_reserve.empty() )
   return( nullptr );
  return( &( v_primary_spinning_reserve.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of secondary_spinning_reserve variables
 ColVariable * get_secondary_spinning_reserve( Index generator ) override {
  if( v_secondary_spinning_reserve.empty() )
   return( nullptr );
  return( &( v_secondary_spinning_reserve.front() ) );
 }

/*--------------------------------------------------------------------------*/
 /// returns the vector of start_up variables, or nullptr if not defined
 ColVariable * get_start_up( void ) {
  if( v_start_up.empty() )
   return( nullptr );
  return( &( v_start_up.front() ) );
 }

/*--------------------------------------------------------------------------*/
 /// the number of Variable that pay the start-up tiers [see TierTerm]

 [[nodiscard]] Index get_number_tier_variables( void ) const {
  return( v_tier_terms.size() );
  }

 /// the \p i-th Variable that pays a start-up tier [see TierTerm]

 ColVariable * get_tier_variable( Index i ) const {
  return( v_tier_terms[ i ].var );
  }

/*--------------------------------------------------------------------------*/
 /// how many start-up (and shut-down) Variable this unit has
 /** The start-up and shut-down Variable are as many as the time instants in
  * which the unit can change state, which is fewer than the time horizon
  * whenever the initial state forces the first ones [see init_t]. */

 [[nodiscard]] Index get_number_start_up( void ) const {
  return( v_start_up.size() );
 }

/*--------------------------------------------------------------------------*/
 /// the start-up and shut-down indicators implied by a commitment profile
 /** Fills su and sd, both sized get_number_start_up(), with the indicators
  * that the given commitment profile implies: a start-up wherever the unit
  * goes off to on, a shut-down wherever it goes the other way, the first
  * instant being decided by the state the unit was in before the horizon.
  *
  * This is the same rule set_solution() applies to the Variable, in the
  * form a Solver filling a Solution needs: the indicators have to be saved
  * rather than derived later, because deriving them from a commitment that
  * is the average of several schedules gives the start-ups of the average,
  * which are fewer than the average of the start-ups. */

 void derive_start_up( const std::vector< double > & u ,
                       std::vector< double > & su ,
                       std::vector< double > & sd ) const;

/*--------------------------------------------------------------------------*/
 /// returns the vector of shut_down variables, or nullptr if not defined
 ColVariable * get_shut_down( void ) {
  if( v_shut_down.empty() )
   return( nullptr );
  return( &( v_shut_down.front() ) );
 }

/*--------------------------------------------------------------------------*/
 /// returns the shut_down variable for time t, or nullptr if not defined
 ColVariable * get_shut_down( Index t ) {
  if( v_shut_down.empty() || ( t < init_t ) )
   return( nullptr );
  return( &( v_shut_down[ t - init_t ] ) );
 }

/*--------------------------------------------------------------------------*/
 /// returns the design binary variable

 ColVariable & get_design( void ) { return( design ); }

/*--------------------------------------------------------------------------*/
 /// returns the const design binary variable

 const ColVariable & get_const_design( void ) const { return( design ); }

/*--------------------------------------------------------------------------*/
 /// returns the vector of commitment_plus variables (DP / SU / SD / pt /
 /// SUSD formulations), or nullptr if not defined, as in the restricted DP
 /// formulation, whose arc variables are dynamic [see get_dp_y()]

 ColVariable * get_commitment_plus( void ) {
  if( v_commitment_plus.empty() )
   return( nullptr );
  return( &( v_commitment_plus.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of the variables \f$ z_t \f$ of the perspective
 /// cuts, which every formulation with PCuts has, or nullptr

 ColVariable * get_cut( void ) {
  if( v_cut.empty() )
   return( nullptr );
  return( &( v_cut.front() ) );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of (h, k) index pairs of the y^+ commitment
 /// variables for the DP, pt, SU, SD and SUSD formulations

 const std::vector< std::pair< Index , Index > > & get_Y_plus( void ) const {
  return( v_Y_plus );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of (h, k) index pairs of the y^- commitment
 /// variables for the DP, pt, SU, SD and SUSD formulations

 const std::vector< std::pair< Index , Index > > & get_Y_minus( void ) const {
  return( v_Y_minus );
  }

/*--------------------------------------------------------------------------*/
 /// returns the variable y^+ of the \p i-th arc of get_Y_plus() in the DP
 /// formulation, restricted or not

 ColVariable * get_dp_y( Index i ) { return( v_dp_y[ i ] ); }

/*--------------------------------------------------------------------------*/
 /// returns the variable y^- of the \p i-th arc of get_Y_minus() in the DP
 /// formulation, restricted or not

 ColVariable * get_dp_ym( Index i ) { return( v_dp_ym[ i ] ); }

/*--------------------------------------------------------------------------*/
 /// returns true iff the DP formulation is restricted [see DPRestr]

 bool is_dp_restricted( void ) const { return( f_dp_restricted ); }

/*--------------------------------------------------------------------------*/
 /// returns the formulation code currently in use; the value is one of
 /// tbinForm, TForm, ptForm, DPForm, SUForm, SDForm, SUSDForm

 unsigned char get_formulation( void ) const { return( AR & FormMsk ); }

/*--------------------------------------------------------------------------*/
 /// returns true iff the formulation uses perspective cuts (PCuts bit)

 bool has_perspective_cuts( void ) const { return( AR & PCuts ); }

 /// returns true iff the reserves are in the rows of the T formulation
 bool has_reserves_in_T( void ) const { return( f_res_in_T ); }

/*--------------------------------------------------------------------------*/
 /// completes a schedule given by the commitment and the active power
 /** Given the commitment \f$ u_t \f$ and the active power \f$ p^{ac}_t \f$
  * already written in their Variable (and the reserves, if any), sets every
  * other Variable of the formulation consistently with them, so that the
  * point is feasible whenever the schedule is and costs what the schedule
  * costs:
  *
  * - the start-up and shut-down indicators \f$ v_t \f$ and \f$ w_t \f$,
  *   from the changes of \f$ u \f$ and the state \f$ u_{-1} \f$ before the
  *   horizon;
  *
  * - the deviation \f$ a^{ref}_t = | p^{ac}_t - \hat{p}_t | \f$ from the
  *   reference schedule, if any;
  *
  * - with PCuts, \f$ z_t = ( p^{ac}_t )^2 / u_t \f$ (0 if \f$ u_t = 0 \f$),
  *   the perspective of the square, which satisfies every cut (33) and
  *   gives \f$ a_t z_t = a_t ( p^{ac}_t )^2 \f$ for an integer commitment
  *   and, for a fractional one (a convex combination of schedules), at most
  *   the combination of their quadratic costs;
  *
  * - in the pt, DP, SU, SD and SUSD formulations, if the commitment is
  *   integer, the arc variables of the path of the schedule (1 on its runs
  *   on and off, the run that the end of the horizon cuts being the arc
  *   to \f$ T + 1 \f$, and 0 on the other arcs), the power of each run on
  *   its own Variable (\f$ p^{hk}_t \f$, \f$ p^h_t \f$, \f$ \tilde{p}^k_t
  *   \f$ equal to \f$ p^{ac}_t \f$ at the instants of the run and 0
  *   elsewhere) and, with PCuts, its square on the variables of the cuts of
  *   the run and on \f$ \vartheta_t \f$ [see set_path_solution()]; a
  *   fractional commitment does not identify a path, and these Variable
  *   are then left as they are.
  *
  * It is used by the Solvers of a ThermalUnitBlock that compute only
  * \f$ ( p^{ac} , u ) \f$, such as the dynamic programming ones, to write
  * a complete solution at the end of compute(), and by
  * ThermalUnitBlockSolution::write(), which then writes back the saved
  * start-up and shut-down indicators; hence a Solution saved and written
  * back gives a feasible point of the same value in every formulation,
  * except that with PCuts the value is that of the quadratic cost, which
  * is at least the one of the cuts that a :MILPSolver minimizes. A
  * schedule that has no path (e.g., a run shorter than the minimum up
  * time) leaves its arc variables all 0, and one that has a path the rows
  * forbid (e.g., a shut-down at 0 with \f$ p_{-1} > P^{sd}_0 \f$, see
  * generate_abstract_constraints()) is written as it is. */

 virtual void set_solution( void );

/** @} ---------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling Solution
 * @{ */

 /// returns a Solution storing the state of this ThermalUnitBlock
 /** This method must construct and return a (pointer to a) Solution object
  * representing the current "solution state" of this ThermalUnitBlock. This
  * is a ThermalUnitBlockSolution extending UnitBlockSolution with the
  * specific extra solution information of ThermalUnitBlock.
  *
  * The parameter for deciding which kind of Solution must be returned is a
  * single int value, coded bitwise:
  *
  * - the first four bits (bit 0 to bit 3) are "taken" by the base
  *   UnitBlock[Solution]
  *
  * This value is to be found as:
  *
  * - if solc is not nullptr and it is a SimpleConfiguration< int >, then it
  *   is solc->f_value;
  *
  * - otherwise, if f_BlockConfig is not nullptr,
  *   f_BlockConfig->f_solution_Configuration is not nullptr and it is a
  *   SimpleConfiguration< int >, then it is
  *   f_BlockConfig->f_solution_Configuration->f_value;
  *
  * - otherwise, it is 15 (save everything). */

 Solution * get_Solution( Configuration * solc = nullptr ,
                          bool emptys = true ) override;

/*--------------------------------------------------------------------------*/
 /// return the "appropriate" [Thermal]UnitBlockSolution

 UnitBlockSolution * new_Solution( void ) const override;

/** @} ---------------------------------------------------------------------*/
/*------------------ METHODS FOR SAVING THE ThermalUnitBlock ---------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for loading, printing & saving the ThermalUnitBlock
 * @{ */

/// extends Block::serialize( netCDF::NcGroup )
/** Extends Block::serialize( netCDF::NcGroup ) to the specific format of a
 * ThermalUnitBlock. See ThermalUnitBlock::deserialize( netCDF::NcGroup ) for
 * details of the format of the created netCDF group. */

 void serialize( netCDF::NcGroup & group ) const override;

/** @} ---------------------------------------------------------------------*/
/*-------------- METHODS FOR INITIALIZING THE ThermalUnitBlock -------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the data of the ThermalUnitBlock
 * @{ */

 void load( std::istream & input , char frmt = 0 ) override {
  throw( std::logic_error( "ThermalUnitBlock::load() not implemented yet" ) );
 }

/** @} ---------------------------------------------------------------------*/
/*------------------------ METHODS FOR CHANGING DATA -----------------------*/
/*--------------------------------------------------------------------------*/
 /** Methods for changing the data of the ThermalUnitBlock.
  * @{ */

 /** This method has to intercept any "abstract Modification" that
  * modifies the "abstract representation" of the ThermalUnitBlock, and
  * "translate" them into both changes of the actual data structures and
  * corresponding "physical Modification". These Modification are those
  * for which Modification::concerns_Block() is true.
  *
  *     THE IMPLEMENTATION OF THIS METHOD IS BOTH PARTIAL AND HORRIBLE,
  *     ONE SINGLE ABSTRACT MODIFICATION CAN GIVE RISE TO MANY MANY MANY
  *     PHYSICAL ONES, IT SHOULD BE COMPLETELY OVERHAULED!!! */

 void add_Modification( sp_Mod mod , ChnlName chnl = 0 ) override;

/*--------------------------------------------------------------------------*/
 /// update the availability of the unit
 /** This method updates the availability of the unit. The \p subset parameter
  * contains a list of time instants and \p values contains the availability of
  * the unit at those time instants. The availability of the unit at time
  * subset[ i ] is given by values[ i ] for each i in {0, ..., subset.size() -
  * 1}, also if \p subset is not ordered (\p ordered being false), and an
  * instant given more than once takes the last of its values.
  *
  * The new values are checked before anything changes, as deserialize()
  * checks the data [see check_power_limits()]: each has to be between 0
  * and 1, the operational bounds it gives have to satisfy \f$ P^{mn}_t
  * \leq P^{mx}_t \f$, and a StartUpLimit[ t ] or ShutDownLimit[ t + 1 ]
  * (also ShutDownLimit[ 0 ] at t = 0) given in the data has to lie between
  * them; std::logic_error is thrown otherwise. A StartUpLimit or
  * ShutDownLimit not given in the data is the operational minimum power of
  * the instant it caps, which it follows [see set_default_limits()], so
  * that a unit unavailable at t cannot start up at t, while it can still
  * shut down at t from the minimum power of t - 1; the numbers of ramp
  * steps of the SUSD formulation are computed again [see
  * compute_ramp_steps()].
  *
  * Once the Constraint are generated, and unless \p issueAMod is eDryRun,
  * the abstract representation of every formulation follows [see
  * update_rows()]: the coefficients and the sides of the rows in which the
  * operational bounds and the limits are (the ramps, the minimum and the
  * maximum power, the reserves, the Perspective Cuts at the bounds, the
  * box of the active power, FixToMaximum, the shut-down at 0 and, for a
  * NuclearUnitBlock, the rows of its operating rules that contain them)
  * change, and the rows (18), (25) and (26) of
  * generate_abstract_constraints() whose existence depends on the bounds
  * are added or removed, all the Modification in a single GroupModification
  * (nested in the channel of \p issueAMod, if any). If this cannot be done
  * (e.g., the new availability makes \f$ p_{-1} - \Delta^-_0 > P^{mx}_0
  * \f$, which generate_abstract_constraints() refuses), std::logic_error
  * is thrown and the data are restored as they were. The physical
  * Modification is issued last, according to \p issuePMod. */

 void set_availability( MF_dbl_sp values ,
                        Subset && subset ,
                        const bool ordered = false ,
                        ModParam issuePMod = eNoBlck ,
                        ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// update the availability of the unit
 /** This method updates the availability of the unit. The \p rng parameter
  * contains a range of time instants and \p values contains the availability
  * of the unit at those time instants. The availability of the unit at time
  * rng.first + i is given by values[ i ] for each i in {0, ..., ( std::min(
  * rng.second, get_time_horizon() ) - rng.first - 1 )}. The checks, the
  * default limits and the changes of the abstract representation are those of
  * the Subset version. */

 void set_availability( MF_dbl_sp values , Range rng = INFRange ,
                        ModParam issuePMod = eNoBlck ,
                        ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// update the maximum power of the unit
 /** Sets MaxPower[ t ] for the instants t in \p subset to the values in \p
  * values, in the order of \p subset also if it is not ordered (\p ordered
  * being false). The new values are checked before anything changes [see
  * check_power_limits()]: each has to be at least MinPower[ t ], and a
  * StartUpLimit[ t ] or ShutDownLimit[ t + 1 ] given in the data has to lie
  * between the operational bounds it gives; std::logic_error is thrown
  * otherwise. The
  * numbers of ramp steps of the SUSD formulation are computed again [see
  * compute_ramp_steps()], and once the Constraint are generated the abstract
  * representation of every formulation follows, as for the availability [see
  * set_availability()], the data being restored if it cannot. */

 void set_maximum_power( MF_dbl_sp values ,
                         Subset && subset ,
                         const bool ordered = false ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// update the maximum power of the unit
 /** As the Subset version, for the instants in \p rng. */

 void set_maximum_power( MF_dbl_sp values , Range rng = INFRange ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_startup_costs( MF_dbl_sp values ,
                         Subset && subset ,
                         const bool ordered = false ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_startup_costs( MF_dbl_sp values , Range rng = INFRange ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the costs of the start-up tiers in \p subset
 /** Sets \f$ \kappa_s \f$ for the tiers \f$ s \f$ (from 0) in \p subset to
  * the values from \p values on, which the costs of the other tiers keep:
  * std::invalid_argument is thrown, changing nothing, if a tier is not one
  * of the unit or if the costs would decrease with the delay. The delays
  * cannot change. Once the Objective is generated its coefficients follow,
  * those of the start-up variables included in the 3bin and T formulations,
  * which also pay the cost of the last tier (see the class documentation).
  * The same rules hold for the Range version. */

 void set_startup_tier_costs( MF_dbl_sp values ,
                              Subset && subset ,
                              const bool ordered = false ,
                              ModParam issuePMod = eNoBlck ,
                              ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_startup_tier_costs( MF_dbl_sp values , Range rng = INFRange ,
                              ModParam issuePMod = eNoBlck ,
                              ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the shut-down cost at the instants of \p subset
 /** Sets \f$ c^{sd}_t \f$ for \f$ t \in \f$ \p subset to the values from
  * \p values on; the instants before \f$ t_0 \f$, which have no shut-down
  * variable, cannot be in \p subset. Once the Objective is generated
  * without the shut-down term (ShutDownCost absent or zero, see
  * generate_objective()) only zero costs are accepted, and a nonzero one is
  * refused with std::logic_error before anything changes; otherwise the
  * coefficients of the Objective, \f$ c^{sd}_t \f$, follow. The same
  * rules hold for the Range version. */

 void set_shutdown_costs( MF_dbl_sp values ,
                          Subset && subset ,
                          const bool ordered = false ,
                          ModParam issuePMod = eNoBlck ,
                          ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_shutdown_costs( MF_dbl_sp values , Range rng = INFRange ,
                          ModParam issuePMod = eNoBlck ,
                          ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_const_term( MF_dbl_sp values ,
                      Subset && subset ,
                      const bool ordered = false ,
                      ModParam issuePMod = eNoBlck ,
                      ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_const_term( MF_dbl_sp values , Range rng = INFRange ,
                      ModParam issuePMod = eNoBlck ,
                      ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_linear_term( MF_dbl_sp values ,
                       Subset && subset ,
                       const bool ordered = false ,
                       ModParam issuePMod = eNoBlck ,
                       ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_linear_term( MF_dbl_sp values , Range rng = INFRange ,
                       ModParam issuePMod = eNoBlck ,
                       ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_quad_term( MF_dbl_sp values ,
                     Subset && subset ,
                     const bool ordered = false ,
                     ModParam issuePMod = eNoBlck ,
                     ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_quad_term( MF_dbl_sp values , Range rng = INFRange ,
                     ModParam issuePMod = eNoBlck ,
                     ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
/// set the linear cost coefficient of the reactive power variables
/** The reactive power variables q[t] carry no cost in the unit's own
 * objective, but they appear in the objective when a Solver dualizes a
 * constraint they belong to (e.g. the reactive-power node balance in a
 * LagrangianDualSolver): the dual term is a linear coefficient on q[t]. These
 * setters store that coefficient into v_ReactiveLinearTerm so that the DP
 * solvers can price q[t] over its [Qmin,Qmax] box; they are the reactive
 * counterpart of set_linear_term(). */

 void set_reactive_linear_term( MF_dbl_sp values ,
                                Subset && subset ,
                                const bool ordered = false ,
                                ModParam issuePMod = eNoBlck ,
                                ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_reactive_linear_term( MF_dbl_sp values , Range rng = INFRange ,
                                ModParam issuePMod = eNoBlck ,
                                ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the cost of the primary reserve at the instants of \p subset
 /** Sets \f$ c^{pr}_t \f$ for \f$ t \in \f$ \p subset to the values from
  * \p values on. Before the Variable are generated the cost is stored
  * whatever the reserve Variable will be (the enclosing UCBlock may ask for
  * them later, see UnitBlock::set_reserve_vars()); once they are generated,
  * a unit without primary reserve Variable ignores the call. Once the
  * Objective is generated without the primary reserve term [see
  * generate_objective()] only zero costs are accepted, and a nonzero one is
  * refused with std::logic_error before anything changes; otherwise the
  * coefficients of the Objective, \f$ c^{pr}_t \f$, follow. The same
  * rules hold for the Range version and for the secondary reserve. */

 void set_primary_spinning_reserve_cost( MF_dbl_sp values ,
                                         Subset && subset ,
                                         const bool ordered = false ,
                                         ModParam issuePMod = eNoBlck ,
                                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_primary_spinning_reserve_cost( MF_dbl_sp values ,
                                         Range rng = INFRange ,
                                         ModParam issuePMod = eNoBlck ,
                                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_secondary_spinning_reserve_cost( MF_dbl_sp values ,
                                           Subset && subset ,
                                           const bool ordered = false ,
                                           ModParam issuePMod = eNoBlck ,
                                           ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_secondary_spinning_reserve_cost( MF_dbl_sp values ,
                                           Range rng = INFRange ,
                                           ModParam issuePMod = eNoBlck ,
                                           ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the initial power
 /** If the given \p subset contains the 0 index, this function sets the
  * initial power. If the given \p subset does not contain the index 0, this
  * function does nothing. Since \p subset can have multiple zeros, only the
  * last one is considered, which means that the value for the initial power
  * will be that in \p values associated with this last zero, \p values
  * being at least as long as \p subset (std::invalid_argument is thrown if
  * it is shorter).
  *
  * The initial power enters the abstract representation only if the unit
  * is on before the horizon, and then the rows that contain it follow
  * [see update_initial_power_in_cnstrs()]: the ramp rows at 0 and the
  * deliverability rows of the reserves at 0 (31'), the row of the
  * shut-down at 0, which is allowed iff \f$ p_{-1} \leq P^{sd}_0 \f$,
  * and, in the pt, DP, SU, SD and SUSD formulations, the coefficients of
  * \f$ \psi \f$ and the ramp rows of several steps from the initial
  * power of the SUSD formulation, which are added or removed. If this
  * cannot be done (e.g., the new value makes \f$ p_{-1} + \Delta^+_0 <
  * P^{mn}_0 \f$, which generate_abstract_constraints() refuses, or it
  * moves the initial power of a NuclearUnitBlock to another band), the
  * method throws std::logic_error and leaves the initial power as it was.
  * The numbers of ramp steps from the initial power that the SUSD
  * formulation uses (MaxRampUpSteps[ 0 ], MaxRampDownSteps[ 0 ]) are
  * computed again. Before any change, the method throws std::logic_error
  * if the value is negative or if the unit is on before the horizon and
  * the value is below \f$ \hat P^{mn}_0 \f$, the two cases that
  * check_data_consistency() refuses (where deserialize() raises such a
  * value to \f$ \hat P^{mn}_0 \f$, the method does not), since with
  * \f$ p_{-1} < \hat P^{mn}_0 \f$ the formulations and the dynamic
  * programming Solvers would not agree on the shut-down at 0. */

 void set_initial_power( MF_dbl_sp values ,
                         Subset && subset ,
                         const bool ordered = false ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the initial power
 /** If the given Range \p rng contains 0, this function sets the initial
  * power to the first element of \p values, which cannot be empty
  * (std::invalid_argument is thrown if it is). If the given Range \p rng
  * does not contain the 0 index, this function does nothing.
  *
  * The initial power enters the abstract representation only if the unit
  * is on before the horizon, and then the rows that contain it follow
  * [see update_initial_power_in_cnstrs()]: the ramp rows at 0 and the
  * deliverability rows of the reserves at 0 (31'), the row of the
  * shut-down at 0, which is allowed iff \f$ p_{-1} \leq P^{sd}_0 \f$,
  * and, in the pt, DP, SU, SD and SUSD formulations, the coefficients of
  * \f$ \psi \f$ and the ramp rows of several steps from the initial
  * power of the SUSD formulation, which are added or removed. If this
  * cannot be done (e.g., the new value makes \f$ p_{-1} + \Delta^+_0 <
  * P^{mn}_0 \f$, which generate_abstract_constraints() refuses, or it
  * moves the initial power of a NuclearUnitBlock to another band), the
  * method throws std::logic_error and leaves the initial power as it was.
  * The numbers of ramp steps from the initial power that the SUSD
  * formulation uses (MaxRampUpSteps[ 0 ], MaxRampDownSteps[ 0 ]) are
  * computed again. Before any change, the method throws std::logic_error
  * if the value is negative or if the unit is on before the horizon and
  * the value is below \f$ \hat P^{mn}_0 \f$, the two cases that
  * check_data_consistency() refuses (where deserialize() raises such a
  * value to \f$ \hat P^{mn}_0 \f$, the method does not), since with
  * \f$ p_{-1} < \hat P^{mn}_0 \f$ the formulations and the dynamic
  * programming Solvers would not agree on the shut-down at 0. */

 void set_initial_power( MF_dbl_sp values , Range rng = INFRange ,
                         ModParam issuePMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the initial up/down time
 /** Sets InitUpDownTime \f$ \tau_0 \f$ to the value associated with the
  * index 0 of \p subset (the last one, if 0 appears more than once), and
  * does nothing if 0 is not in \p subset. The initial state enters the
  * abstract representation only through whether the unit is on before the
  * horizon, \f$ \tau_0 > 0 \f$, and through the first instant
  * \f$ t_0 \f$ at which it may switch [see first_free_instant()]: these
  * two decide which Variable exist (the start-up and shut-down Variable
  * of the instants \f$ t \geq t_0 \f$, the intervals of the pt, DP, SU, SD
  * and SUSD formulations) and which are fixed, and the rows are written
  * from them. Once the Variable are generated (and the abstract
  * representation is to be changed), the value can therefore change only
  * within the values that give the same state and the same \f$ t_0 \f$,
  * i.e., any two values not smaller than MinUpTime, or any two not larger
  * than -MinDownTime, and only if the bound that deserialize() puts on
  * MinUpTime and MinDownTime does not change. A unit kept on or off for
  * the whole horizon by a minimum time cut to that bound is therefore
  * refused, since the minimum time of the data is unknown. The rows,
  * written anew [see update_rows()], are then those of a unit read with
  * the new value, and only the dynamic programming Solvers see the
  * change. Any other value
  * would make Variable appear or disappear: the method then throws
  * std::logic_error and changes nothing. Generating those Variable always
  * and fixing them, as is done for the interval \f$ ( 0 , 0 ) \f$ of the
  * shut-down at 0, would change the model of every unit with
  * \f$ t_0 > 0 \f$ (by \f$ 2 t_0 \f$ start-up and shut-down Variable
  * fixed to 0, and by the intervals of the other initial state), which is
  * not done. The numbers of ramp steps from the initial power of the SUSD
  * formulation are computed again. Before the Variable are generated any
  * value is taken; the bounds on MinUpTime and MinDownTime computed by
  * deserialize() are not computed again. A dry run of \p issuePMod changes
  * nothing, one of \p issueAMod the data only. */

 void set_init_updown_time( MF_int_sp values ,
                            Subset && subset ,
                            const bool ordered = false ,
                            ModParam issuePMod = eNoBlck ,
                            ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the initial up/down time
 /** As the Subset version, the value being the one at the position
  * -rng.first of \p values if \p rng contains 0. */

 void set_init_updown_time( MF_int_sp values , Range rng = INFRange ,
                            ModParam issuePMod = eNoBlck ,
                            ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// sets the minimum up and down times, before the Variable are generated
 /** Sets the minimum up time and the minimum down time of the unit. Unlike
  * the other data, these two decide the structure of the model (how many
  * instants of the commitment the initial state fixes, and therefore how many
  * start-up and shut-down Variable there are), hence they can only be set
  * before the Variable are generated, and the method throws otherwise. Each
  * of them is taken between 1 and the time horizon plus the number of
  * instants the unit has been on (off) before it, or plus one if that is
  * smaller or the unit has been off (on), the bound saying that the unit,
  * being on (off) before the horizon, never switches within it [see
  * deserialize()]. The bound is that of the initial up/down time the unit
  * has when the method is called, which set_init_updown_time() does not
  * change afterwards. Under \p issuePMod eDryRun nothing changes [see
  * Observer::make_par()]. */

 void set_min_up_down_time( Index min_up_time , Index min_down_time ,
                            ModParam issuePMod = eNoBlck );

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED METHODS OF THE CLASS ---------------------*/
/*--------------------------------------------------------------------------*/
 /// maps a physical Modification of this ThermalUnitBlock to its copy
 /** Extends UnitBlock::map_forward_physical_Modification() to the
  * ThermalUnitBlockMod: each of the data that a setter changes is set on
  * \p R3B to its value in this ThermalUnitBlock, by the same setter, i.e.,
  * the MaxPower, the availability, the costs, the terms of the Objective
  * and the costs of the start-up tiers at the instants (or tiers) of
  * \p mod, and the InitialPower; an eSetInitUD sets on \p R3B the
  * minimum up and down times and then the InitUpDownTime, each only if it
  * differs. False is returned for eSetInvCost, which a change of the
  * abstract Objective issues (the design cost has no datum of its own),
  * and for eFixVars and eUnfixVars, which a VariableMod of the abstract
  * representation issues; the other types go to the base class. */

 bool map_forward_physical_Modification( UnitBlock * R3B , c_p_Mod mod ,
                                         ModParam issuePMod ,
                                         ModParam issueAMod ) override;

/*--------------------------------------------------------------------------*/
 /// a dynamic group of rows whose number depends on the data
 /** The rows that build_rows() writes with put_dyn_row(), each with the key
  * that identifies it among the rows of the group (the indices of the loops
  * that build it), in the same order as the rows. */
 struct DynRows {
  std::list< FRowConstraint > rows;          ///< the rows
  std::list< std::vector< int > > keys;      ///< the key of each row
  };

 /// computes the numbers of ramp steps of the SUSD formulation
 /** Fills v_MaxRampSteps and v_MaxRampDownSteps, i.e., \f$ J^+_t \f$ and
  * \f$ J^-_t \f$ of (18) in generate_abstract_constraints(), from the
  * operational bounds and the ramps, and then calls
  * compute_initial_ramp_steps() for the entries of the initial power; it is
  * called by deserialize() and whenever the availability or the maximum
  * power changes, before the rows are updated [see update_rows()]. */

 void compute_ramp_steps( void );

/*--------------------------------------------------------------------------*/
 /// checks the maximum power and the availability of an instant
 /** Throws std::logic_error, the message beginning with \p who, if the
  * availability \p availability is not between 0 and 1, if the maximum
  * power \p max_power is below MinPower[ \p t ], if the operational
  * minimum power that they give is above the operational maximum one, or
  * if StartUpLimit[ \p t ] or ShutDownLimit[ \p t + 1 ] (also
  * ShutDownLimit[ 0 ] if \p t is 0), i.e., the limits that cap the power
  * at \p t, given in the data are not between the two (a default one
  * follows them, see set_default_limits()). */

 void check_power_limits( const std::string & who , Index t ,
                          double max_power , double availability ) const;

/*--------------------------------------------------------------------------*/
 /// the default StartUpLimit and ShutDownLimit
 /** Sets StartUpLimit[ t ] to the operational minimum power at t and
  * ShutDownLimit[ t ], which caps the power at t - 1, to the operational
  * minimum power at t - 1 (at 0 for t = 0, where it caps InitialPower), at
  * every instant, if it is not given in the data; called by deserialize()
  * and whenever the availability changes. */

 void set_default_limits( void );

/*--------------------------------------------------------------------------*/
 /// what set_maximum_power() and set_availability() have in common
 /** Sets MaxPower (Availability if \p availability) at the instants \p ts
  * to the values from \p values on, after having checked them with
  * check_power_limits(); then sets the default limits and the numbers of
  * ramp steps, and changes the abstract representation with update_rows()
  * if the Constraint are generated, restoring the data if it throws. The
  * changes are made according to \p issuePMod and \p issueAMod as in the
  * setters, which issue the physical Modification. Returns false if
  * nothing changes, true otherwise. */

 bool guts_of_set_power_limits( const std::string & who , bool availability ,
                                const Subset & ts , MF_dbl_sp values ,
                                ModParam issuePMod , ModParam issueAMod );

/*--------------------------------------------------------------------------*/
 /// the first instant at which the unit may switch, if InitUpDownTime were
 /// \p init
 /** The instant \f$ t_0 \f$ of generate_abstract_variables() for
  * InitUpDownTime \p init and the minimum times of the unit:
  * MinUpTime - \p init if the unit is on before the horizon for less than
  * MinUpTime instants, MinDownTime + \p init if it is off for less than
  * MinDownTime instants, 0 otherwise, and at most the time horizon. */

 Index first_free_instant( int init ) const;

/*--------------------------------------------------------------------------*/
 /// what the two set_init_updown_time() have in common
 /** Sets InitUpDownTime to \p value, with \p issuePMod and \p issueAMod as
  * in set_init_updown_time() [see there]. */

 void guts_of_set_init_updown_time( int value , ModParam issuePMod ,
                                    ModParam issueAMod );

/*--------------------------------------------------------------------------*/
 /// writes the rows of the abstract representation from the current data
 /** Writes every row of the formulation, from the data as they are, through
  * size_rows(), put_row(), push_row(), put_dyn_row() and put_box(), and
  * registers the groups through add_rows() and add_dyn_rows(); the
  * ZOConstraints only if \p generate_ZOConstraints. Called with the rows
  * being generated by generate_abstract_constraints(), and with the rows
  * being compared by update_rows(), which then finds what differs from the
  * rows there are: the rows are written in one place only, and the update
  * equals a generation from the changed data. A derived class that has
  * rows of its own calls the method of the base class first and then
  * writes them with the same methods. */

 virtual void build_rows( bool generate_ZOConstraints );

/*--------------------------------------------------------------------------*/
 /// updates the rows of the abstract representation to the current data
 /** Writes the rows anew with build_rows() and compares them with those
  * that the abstract representation has: a static row whose coefficients
  * or sides differ gets the new ones, a dynamic row [see put_dyn_row()]
  * that is no longer there is removed and one that is new is added, all
  * the Modification being issued according to \p issueAMod in a single
  * GroupModification. A static row with other Variable than those it has, a
  * static group with another number of rows (also a group written by
  * size_rows() or push_row() to which no row would be written at all), or
  * a row of a dynamic group that the abstract representation does not
  * have, cannot be changed in place: the method then throws
  * std::logic_error before anything is changed, and so it does if
  * build_rows() throws, e.g., because the data violate a condition of the
  * generation. Nothing is done if the Constraint are not generated. */

 void update_rows( c_ModParam issueAMod );

/*--------------------------------------------------------------------------*/
 /// true if build_rows() is generating the rows, false if comparing them

 bool generating_rows( void ) const { return( f_row_cmp == nullptr ); }

/*--------------------------------------------------------------------------*/
 /// the number of rows of a static group: \p n
 /** Resizes \p rows to \p n when generating; when comparing, throws
  * std::logic_error if \p rows does not have \p n rows. */

 void size_rows( std::vector< FRowConstraint > & rows , Index n );

/*--------------------------------------------------------------------------*/
 /// records \p rows among the groups that update_rows() checks

 void register_row_group( std::vector< FRowConstraint > & rows );

/*--------------------------------------------------------------------------*/
 /// the row \p i of a static group: \p lhs <= \p vars <= \p rhs
 /** Sets the row when generating; when comparing, records the coefficients
  * and the sides that differ from those of the row, after having checked
  * that the row has the Variable of \p vars in the same order (and thrown
  * std::logic_error if not). */

 void put_row( std::vector< FRowConstraint > & rows , Index i ,
               LinearFunction::v_coeff_pair && vars , double lhs ,
               double rhs );

/*--------------------------------------------------------------------------*/
 /// the next row of a static group: as put_row(), at the end of \p rows
 /** Appends the row when generating; when comparing, it is put_row() of
  * the next row of \p rows, and the number of rows written for each group
  * has then to be the one the group has, also when it is none. */

 void push_row( std::vector< FRowConstraint > & rows ,
                LinearFunction::v_coeff_pair && vars , double lhs ,
                double rhs );

/*--------------------------------------------------------------------------*/
 /// the row with the given \p key of a dynamic group
 /** Appends the row to \p rows when generating; when comparing, the rows
  * written are matched with those there are by the key: the row of a key
  * that is in both is compared as by put_row() (and removed and added
  * anew if it has other Variable), the row of a key that is only there is
  * removed, and the row of a key that is new is added. */

 void put_dyn_row( DynRows & rows , std::vector< int > && key ,
                   LinearFunction::v_coeff_pair && vars , double lhs ,
                   double rhs );

/*--------------------------------------------------------------------------*/
 /// whether some power of the run ( h , k ) satisfies its bounds, its
 /// start-up and shut-down limits and its ramps [see build_rows()]

 bool run_feasible( Index h , Index k ) const;

/*--------------------------------------------------------------------------*/
 /// the cap on the last power \f$ p_t \f$ of a run that shuts down at
 /// \f$ t + 1 \f$
 /** The ShutDownLimit of the shut-down instant \f$ t + 1 \f$, none (the
  * operational maximum power) if \f$ t \f$ is the last instant, as in the
  * 3bin and T formulations and in the DP solvers. */

 double sd_cap( Index t ) const;

/*--------------------------------------------------------------------------*/
 /// the arc variable \f$ y_+^{hk} \f$ of the \p i-th run of v_Y_plus

 ColVariable * dp_y( Index i ) { return( v_dp_y[ i ] ); }

/*--------------------------------------------------------------------------*/
 /// the arc variable \f$ y_-^{hk} \f$ of the \p i-th off-run of v_Y_minus

 ColVariable * dp_ym( Index i ) { return( v_dp_ym[ i ] ); }

/*--------------------------------------------------------------------------*/
 /// the power variable \f$ p_t^{hk} \f$ of the \p j-th entry of v_P_h_k

 ColVariable * dp_p( Index j ) { return( v_dp_p[ j ] ); }

/*--------------------------------------------------------------------------*/
 /// the primary reserve \f$ p^{pr,hk}_t \f$ of the \p j-th entry of
 /// v_P_h_k, if the unit has it

 ColVariable * dp_pr( Index j ) { return( v_dp_pr[ j ] ); }

/*--------------------------------------------------------------------------*/
 /// the secondary reserve \f$ p^{sc,hk}_t \f$ of the \p j-th entry of
 /// v_P_h_k, if the unit has it

 ColVariable * dp_sr( Index j ) { return( v_dp_sr[ j ] ); }

/*--------------------------------------------------------------------------*/
 /// the variable \f$ z_t^{hk} \f$ of the \p j-th entry of v_Z_h_k

 ColVariable * dp_z( Index j ) { return( v_dp_z[ j ] ); }

/*--------------------------------------------------------------------------*/
 /// whether the variables of the perspective cuts in the Objective are
 /// those of the instants, \f$ z_t \f$, rather than those of the arcs
 /** True in the 3bin, T, pt and SUSD formulations and in the restricted DP
  * one, false in the DP, SU and SD ones [see generate_objective()]. */

 bool cut_by_time( void ) const {
  const auto form = AR & FormMsk;
  return( ( form == tbinForm ) || ( form == TForm ) || ( form == ptForm ) ||
          ( form == SUSDForm ) || ( ( form == DPForm ) && f_dp_restricted ) );
  }

/*--------------------------------------------------------------------------*/
 /// the position in v_P_h_k of the instant \p t of the \p i-th run of
 /// v_Y_plus, Inf< Index >() if the run is not on at \p t

 Index dp_pos( Index i , Index t ) const {
  const Index h = v_Y_plus[ i ].first;
  const Index t0 = h > 0 ? h - 1 : 0;
  if( t < t0 )
   return( Inf< Index >() );
  const Index j = v_arc_pstart[ i ] + ( t - t0 );
  return( j < v_arc_pstart[ i + 1 ] ? j : Inf< Index >() );
  }

/*--------------------------------------------------------------------------*/
 /// whether the \p j-th entry of v_P_h_k has a ramp row in the DP
 /// formulation: an instant of its run after the first one, or the
 /// instant 0 if the unit is on before the horizon

 bool dp_has_ramp_row( Index j ) const;

/*--------------------------------------------------------------------------*/
 /// the key { h , k , t } of the row of the instant \p t of the \p i-th
 /// run of v_Y_plus in a dynamic group of the restricted DP formulation

 std::vector< int > dp_key( Index i , Index t ) const {
  return( std::vector< int >{ int( v_Y_plus[ i ].first ) ,
                              int( v_Y_plus[ i ].second ) , int( t ) } );
  }

/*--------------------------------------------------------------------------*/
 /// the rows of the minimum power of the \p i-th run of v_Y_plus in the
 /// DP formulation, those of the positions of its instants in v_P_h_k
 /** In the restricted DP formulation the rows are in DPMinPower_Dyn, or in
  * \p dst if it is not nullptr; the same for the other dp_*_rows(). */

 void dp_min_power_rows( Index i , DynRows * dst = nullptr );

/*--------------------------------------------------------------------------*/
 /// the rows of the maximum power of the \p i-th run of v_Y_plus in the
 /// DP formulation, those of the positions of its instants in v_P_h_k

 void dp_max_power_rows( Index i , DynRows * dst = nullptr );

/*--------------------------------------------------------------------------*/
 /// the ramp-up (\p up) or ramp-down rows of the \p i-th run of v_Y_plus
 /// in the DP formulation, from the row \p r on, which is advanced
 /** One row for each instant with dp_has_ramp_row(), in increasing order of
  * the instant. */

 void dp_ramp_rows( Index i , bool up , Index & r ,
                    DynRows * dst = nullptr );

/*--------------------------------------------------------------------------*/
 /// appends to \p vars the reserves of the \p j-th entry of v_P_h_k, each
 /// with the coefficient \p c, if the unit has them

 void dp_add_res( LinearFunction::v_coeff_pair & vars , Index j ,
                  double c );

/*--------------------------------------------------------------------------*/
 /// the rows of the fractions of the reserves of the \p i-th run of
 /// v_Y_plus in the DP formulation, those of the positions of its instants
 /// in v_P_h_k
 /** In the restricted DP formulation the rows are in DPPrimaryRho_Dyn and
  * DPSecondaryRho_Dyn, or in \p dstp and \p dsts if they are not
  * nullptr. */

 void dp_rho_rows( Index i , DynRows * dstp = nullptr ,
                   DynRows * dsts = nullptr );

/*--------------------------------------------------------------------------*/
 /// keeps in v_Y_plus and v_Y_minus only the arcs of the restricted DP
 /// formulation at the start [see DPRestr], and fills m_on_arc, m_off_arc
 /// and v_arc_order

 void dp_initial_arcs( void );

/*--------------------------------------------------------------------------*/
 /// whether the on-arc (\p on) or off-arc ( \p h , \p k ) is in the graph
 /// of the DP formulation

 bool dp_arc_exists( bool on , Index h , Index k ) const;

/*--------------------------------------------------------------------------*/
 /// the rows of Network_Const of the \p i-th arc of v_Y_plus (\p on) or of
 /// v_Y_minus, with its coefficient in each

 std::vector< std::pair< Index , double > > dp_net_rows( bool on ,
                                                         Index i ) const;

/*--------------------------------------------------------------------------*/
 /// adds to the restricted DP formulation the on-arcs \p on and the
 /// off-arcs \p off, which must not be there
 /** The arcs join at the end of v_Y_plus and v_Y_minus, their Variable at
  * the end of the dynamic groups, their coefficients at the end of the
  * static rows and their rows at the end of the dynamic groups of rows, all
  * the Modification in one channel; \p issueAMod is as in update_rows(). */

 void dp_add_arcs( const std::vector< std::pair< Index , Index > > & on ,
                   const std::vector< std::pair< Index , Index > > & off ,
                   ModParam issueAMod = eModBlck );

/*--------------------------------------------------------------------------*/
 /// the two initial perspective cuts, at the minimum and at the maximum
 /// power, of each instant of the \p i-th run of v_Y_plus in the DP
 /// formulation, the rows 2 j and 2 j + 1 of the position j of the instant
 /// in v_P_h_k
 /** In the restricted DP formulation the rows are in DPInitPC_Dyn, or in
  * \p dst if it is not nullptr. */

 void dp_init_pc_rows( Index i , DynRows * dst = nullptr );

/*--------------------------------------------------------------------------*/
 /// the box \p lhs <= \p var <= \p rhs
 /** Sets the box when generating, records the sides that differ when
  * comparing. */

 void put_box( BoxConstraint & box , ColVariable * var , double lhs ,
               double rhs );

/*--------------------------------------------------------------------------*/
 /// registers a static group when generating, does nothing when comparing

 template< class C >
 void add_rows( C & rows , std::string && name ) {
  if( generating_rows() )
   add_static_constraint( rows , std::move( name ) );
  }

/*--------------------------------------------------------------------------*/
 /// registers a dynamic group when generating, does nothing when comparing

 void add_dyn_rows( DynRows & rows , std::string && name ) {
  if( generating_rows() ) {
   add_dynamic_constraint( rows.rows , std::move( name ) );
   f_dyn_groups.push_back( & rows );
   }
  }

/*--------------------------------------------------------------------------*/
 /// writes the path of the schedule in the path formulations
 /** Called by set_solution() in the pt, DP, SU, SD and SUSD formulations:
  * from the commitment \f$ u \f$ and the active power \f$ p^{ac} \f$, if
  * \f$ u \f$ is integer up to IntTol, sets to 1 the arc variables of the
  * runs of the schedule and to 0 the others, the power of each run to
  * \f$ p^{ac}_t \f$ on its Variable and to 0 on those of the other runs,
  * and the variables of the perspective cuts of a run to \f$ ( p^{ac}_t
  * )^2 \f$ (see set_solution()). */

 void set_path_solution( void );

/*--------------------------------------------------------------------------*/
 /// the on-arcs and the off-arcs of the path of the current commitment
 /** False, and nothing in \p on_arcs and \p off_arcs, if the commitment is
  * fractional [see set_path_solution()]. */

 bool solution_path( std::vector< std::pair< Index , Index > > & on_arcs ,
                     std::vector< std::pair< Index , Index > > & off_arcs );

/*--------------------------------------------------------------------------*/
 /// updates the constraints for the current initial power
 /** This function updates the abstract representation for the current
  * initial power, which it contains only if the unit is on before the
  * horizon: no Variable depends on it (the interval \f$ ( 0 , 0 ) \f$ of
  * the shut-down at 0 being there whatever its value), and the rows that
  * contain it, those of a derived class included, are written anew by
  * update_rows(), which throws std::logic_error, changing nothing, if
  * they cannot be updated in place. A derived class that has rows that
  * update_rows() cannot change (e.g., the bands at 0 of a
  * NuclearUnitBlock) checks them before calling it. */

 virtual void update_initial_power_in_cnstrs( c_ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// computes v_MaxRampSteps[ 0 ] and v_MaxRampDownSteps[ 0 ]
 /** The number of ramp steps from the initial power depends on it and on
  * the initial up/down time, hence it is computed again whenever either of
  * them changes. */

 void compute_initial_ramp_steps( void );

/*--------------------------------------------------------------------------*/
 /// throws if set_initial_power() may not give \p value [see there]

 void check_initial_power( double value ) const;

/*--------------------------------------------------------------------------*/
 /// number of Variable a derived class appends to the Objective
 /** generate_objective() puts the Variable of the ThermalUnitBlock in the
  * Objective in a fixed order, the design variable (if any) being the last;
  * a derived class may append further Variable of its own after it, and it
  * must then return their number here, so that the sections of the
  * ThermalUnitBlock are found at the same indices. A change of the
  * coefficients of those Variable via the abstract representation is
  * routed to objective_tail_change(). Variable appended later by others
  * (e.g., by a LagBFunction, those of a relaxed row that are not in the
  * Objective) come after them; they have no counterpart in the physical
  * representation, and a change of their coefficients is left to the
  * abstract one. */

 virtual Index objective_tail( void ) const { return( 0 ); }

/*--------------------------------------------------------------------------*/
 /// the bits of the formulation int that the class reads [see FormBits]
 /** generate_abstract_variables() refuses a formulation int that is
  * negative or has a bit outside these, which a derived class that reads
  * other bits of the same int extends. */

 virtual int form_bits( void ) const { return( FormBits ); }

/*--------------------------------------------------------------------------*/
 /// the index of the first Variable appended by a derived class
 /** The number of Variable that generate_objective() puts in the Objective,
  * fixed then [see objective_tail()]. */

 Index objective_tail_start( void ) const { return( f_obj_ntub ); }

/*--------------------------------------------------------------------------*/
 /// the terms of the Variable appended by a derived class
 /** The Variable of objective_tail() with their coefficients from the
  * physical representation, in their order; empty by default. */

 virtual DQuadFunction::v_coeff_triple objective_tail_terms( void ) {
  return( DQuadFunction::v_coeff_triple() );
  }

/*--------------------------------------------------------------------------*/
 /// handles a change of the coefficients of the appended Variable
 /** Called by handle_objective_change() when a change of the coefficients
  * of the Objective reaches the Variable appended by a derived class [see
  * objective_tail()], [ \p first , \p last ) being the positions, among
  * them, of the changed ones (a Subset change may not change all of those
  * in between), and \p par the ModParam of the physical Modification, on
  * the channel of the change; a quadratic coefficient of them has been
  * refused before anything changed. The default throws, as the
  * ThermalUnitBlock has no such Variable. */

 virtual void objective_tail_change( const DQuadFunction * qf , Index first ,
                                     Index last , ModParam par ) {
  throw( std::invalid_argument( "ThermalUnitBlock::add_Modification: the "
   "coefficients of the Variable appended to the Objective cannot change" ) );
  }

/*--------------------------------------------------------------------------*/
 /// the terms of the Objective of the ThermalUnitBlock
 /** Its Variable with their coefficients from the physical representation,
  * in the order of generate_objective(). */

 DQuadFunction::v_coeff_triple objective_terms( void );

/*--------------------------------------------------------------------------*/
 /// gives the Objective the coefficients of the physical representation
 /** Those of objective_terms() and objective_tail_terms(), with no
  * Modification, the coefficient of the design variable (which only the
  * Objective holds) excepted. */

 void restore_objective( void );

/*--------------------------------------------------------------------------*/
 /// the int of the Configuration of the Objective, 0 if there is none
 /** \p objc, or else the f_objective_Configuration of the BlockConfig, if
  * it is a SimpleConfiguration< int > [see generate_objective()]. */

 int objective_bits( Configuration * objc ) const;

/*--------------------------------------------------------------------------*/
 /// the index of the first reactive power Variable in the Objective
 /** The reactive power Variable are the last section of the Objective before
  * the Variable of the tiers and the design variable (if any) [see
  * generate_objective()]. */

 Index reactive_objective_start( void ) const {
  return( f_obj_ntub - ( ( f_InvestmentCost != 0 ) ? 1 : 0 ) -
          v_tier_terms.size() - f_time_horizon );
  }

/*--------------------------------------------------------------------------*/
 /// a Variable of the Objective that pays the cost of a start-up tier
 /** The arc \f$ y^{kh}_- \f$ of an off run in the pt, DP, SU, SD and SUSD
  * formulations, the matching variable \f$ \mu_{t' t} \f$ or the start-up
  * type indicator \f$ \eta^s_t \f$ in the 3bin and T ones [see the class
  * documentation]: \p off is the first off instant \f$ t' \f$, or the tier
  * \f$ s \f$ (from 0) of an indicator, \p on the instant of the start-up,
  * and \p pre is true for the off run of a unit off before the horizon,
  * whose first off instant is \f$ \tau_0 \f$, read when the coefficient
  * is computed [see tier_coef()]. */

 struct TierTerm {
  ColVariable * var;  ///< the Variable
  int off;            ///< the first off instant, or the tier
  Index on;           ///< the instant of the start-up
  bool pre;           ///< the off run starts before the horizon
  };

/*--------------------------------------------------------------------------*/
 /// the tier (from 0) whose cost \p tt pays

 Index tier_of( const TierTerm & tt ) const;

/*--------------------------------------------------------------------------*/
 /// the coefficient of \p tt in the Objective with the tier costs \p kappa

 double tier_coef( const TierTerm & tt ,
                   const std::vector< double > & kappa ) const {
  return( kappa[ tier_of( tt ) ] - su_fold( kappa ) );
  }

/*--------------------------------------------------------------------------*/
 /// the cost of the last tier with the costs \p kappa if the start-up
 /// variables pay it (3bin and T formulations with tiers), 0 otherwise

 double su_fold( const std::vector< double > & kappa ) const {
  return( f_su_fold ? kappa.back() : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// the index of the first Variable of v_tier_terms in the Objective
 /** They come after the reactive power Variable and before the design
  * variable (if any) [see generate_objective()]. */

 Index tier_objective_start( void ) const {
  return( f_obj_ntub - ( ( f_InvestmentCost != 0 ) ? 1 : 0 ) -
          v_tier_terms.size() );
  }

/*--------------------------------------------------------------------------*/
 /// throws std::invalid_argument if the tier costs \p kappa decrease

 void check_tier_costs( const std::vector< double > & kappa ,
                        const std::string & who ) const;

/*--------------------------------------------------------------------------*/
 /// gives the Objective the coefficients of the tier costs \p kappa
 /** Those of the Variable of v_tier_terms and, if \f$ \kappa_S \f$ is on
  * the start-up variables [see su_fold()], those of the latter, modifying
  * only the coefficients that change, in one Modification. */

 void update_objective_tiers( const std::vector< double > & kappa ,
                              c_ModParam issueAMod );

/*--------------------------------------------------------------------------*/
 /// maps a change of the coefficients of v_tier_terms back to the tiers
 /** [ \p first , \p last ) are the positions of the changed coefficients
  * among those of v_tier_terms: each gives the cost of its tier, which all
  * the Variable of the tier must then have, and the costs are returned.
  * Called before anything else of the change is processed: if the costs
  * would decrease with the delay, if a Variable of a tier has a cost
  * different from the others, or if in 3bin and T the cost of the last
  * tier changes, the Objective is given back the coefficients of the
  * current costs (with no Modification) and std::invalid_argument is
  * thrown. */

 std::vector< double > tier_objective_costs( const DQuadFunction * qf ,
                                             Index first , Index last );

/*--------------------------------------------------------------------------*/
 /// writes the start-up tiers of the schedule in their Variable
 /** Called by set_solution() in the 3bin and T formulations: from a
  * commitment integer up to IntTol, sets to 1 the matching variable of each
  * start-up whose last shut-down is less than \f$ L_S \f$ instants before
  * (or the indicator of its tier, if it is not the last one), and to 0 the
  * others. */

 void set_tier_solution( void );


/*--------------------------------------------------------------------------*/
 /// returns the operational minimum power
 /** This method computes the operational minimum power for the given nominal
  * minimum power and availability.
  *
  * @param nominal_min_power The nominal minimum power.
  *
  * @param availability A number between 0 and 1.
  *
  * @return The operational minimum power. */

 double compute_operational_min_power( double nominal_min_power ,
                                       double availability ) const {
  return( availability > 0.0 ? nominal_min_power : 0.0 );
 }

/*--------------------------------------------------------------------------*/
 /// returns the operational maximum power
 /** This method computes the operational maximum power for the given nominal
  * maximum power and availability.
  *
  * @param nominal_max_power The nominal maximum power.
  *
  * @param availability A number between 0 and 1.
  *
  * @return The operational maximum power. */

 double compute_operational_max_power( double nominal_max_power ,
                                       double availability ) const {
  return( nominal_max_power * availability );
 }

/*--------------------------------------------------------------------------*/
 /// updates the terms of the Objective associated with the start-up cost
 /** This method updates the terms of the Objective that are associated with
  * the start-up cost.
  *
  * @param subset A set of time instants at which the start-up costs must be
  *        updated.
  *
  * @param issueAMod controls how abstract Modification are issued. */

 void update_objective_start_up( const Subset & subset ,
                                 c_ModParam issueAMod ) const;

/*--------------------------------------------------------------------------*/
 /// updates the terms of the Objective associated with the active power cost
 /** This method updates the terms of the Objective that are associated with
  * the active power cost.
  *
  * @param subset A set of time instants at which the active power costs must
  *        be updated.
  *
  * @param issueAMod controls how abstract Modification are issued. */

 void update_objective_active_power( const Subset & subset ,
                                     c_ModParam issueAMod );

/*--------------------------------------------------------------------------*/
 /// updates the terms of the Objective associated with the fixed cost
 /** This method updates the terms of the Objective that are associated with
  * the fixed cost.
  *
  * @param subset A set of time instants at which the fixed costs must be
  *        updated.
  *
  * @param issueAMod controls how abstract Modification are issued. */

 void update_objective_commitment( const Subset & subset ,
                                   c_ModParam issueAMod ) const;

/*--------------------------------------------------------------------------*/
 /// updates the term of the Objective associated with the investment cost
 /** This method updates the coefficient of the design variable in the
  * Objective, i.e., the term \f$ c^{inv} x \f$, where \f$ c^{inv} \f$ is
  * the investment cost of one module and \f$ x \f$ the design variable.
  *
  * Besides changing the abstract representation (when issueAMod allows it), it
  * issues a eSetInvCost ThermalUnitBlockMod (when issuePMod allows it) so that
  * Solvers consuming the structural data (the DP Solvers) refresh their copy
  * of the design cost via get_design_cost().
  *
  * @param issuePMod controls how physical Modification are issued.
  *
  * @param issueAMod controls how abstract Modification are issued. */

 void update_objective_investment( ModParam issuePMod , ModParam issueAMod );

/*--------------------------------------------------------------------------*/
 /// verify whether the data in this ThermalUnitBlock is consistent
 /** This function checks whether the data in this ThermalUnitBlock is
  * consistent. The data is consistent if all the following conditions are met.
  *
  * - The minimum power is not greater than the maximum power.
  *
  * - The availability is between 0 and 1.
  *
  * - The delta ramp-up and ramp-down are nonnegative.
  *
  * - The quadratic term of the objective function is nonnegative.
  *
  * - The minimum power, FixedConsumption and InitialPower are nonnegative.
  *
  * - InvestmentCost is 0 unless InitUpDownTime is negative.
  *
  * - If the unit is on before the horizon, InitialPower is not below
  *   MinPower[ 0 ].
  *
  * - StartUpLimit[ t ] lies between the operational minimum and maximum
  *   power at t, ShutDownLimit[ t ] between those at t - 1 (at 0 for
  *   t = 0), the instant whose power it caps.
  *
  * If any of the above conditions is not met, std::logic_error is
  * thrown. */

 void check_data_consistency( void ) const;

/*--------------------------------------------------------------------------*/

 void guts_of_add_Modification( p_Mod mod , ChnlName chnl );

 void handle_objective_change( FunctionMod * mod , ChnlName chnl );

 /// returns the index, among the active Variable of the Objective, of the
 /// first perspective-cut variable (see the layout in generate_objective())

 Index cut_section_start( void ) const;

/*--------------------------------------------------------------------------*/
 /// the shift that the shut-down section adds to the later Objective sections
 /** The shut-down variables sit right after the start-up ones when the unit
  * pays anything to shut down [see generate_objective()], so every section
  * after them starts this much further on. */

 Index shut_down_offset( void ) const {
  return( f_shut_down_in_obj ? f_time_horizon - init_t : 0 );
  }

/*--------------------------------------------------------------------------*/
 /// the position in the Objective of the first primary (secondary) reserve
 /** The reserve sections follow the start-up, shut-down, active power,
  * commitment and schedule-deviation ones, the primary before the
  * secondary, each only if generate_objective() has put it there. */

 Index reserve_section_start( bool secondary ) const {
  return( 3 * f_time_horizon - init_t + shut_down_offset() +
          ( v_RefSchedule.empty() ? 0 : f_time_horizon ) +
          ( ( secondary && f_primary_in_obj ) ? f_time_horizon : 0 ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

/*---------------------------------- data ----------------------------------*/

 /// the vector of MinPower
 std::vector< double > v_MinPower;

 /// the vector of MaxPower
 std::vector< double > v_MaxPower;

 /// the vector of Availability
 std::vector< double > v_Availability;

 /// the vector of PrimaryRho
 /** Participation factor: the maximum fraction of active power that can be
  * used as primary reserve, used as the cap in the PrimaryRho_Const
  * constraints. Kept separate from the primary spinning-reserve cost
  * (v_PrimarySpinningReserveCost), the objective coefficient, which may be
  * changed (e.g. by a Lagrangian price) without altering this cap. */
 std::vector< double > v_PrimaryRho;

 /// the vector of SecondaryRho (participation factor / cap, see v_PrimaryRho)
 std::vector< double > v_SecondaryRho;

 /// primary spinning-reserve cost (objective coefficient on the primary
 /// reserve variables), empty if it is zero at every instant
 std::vector< double > v_PrimarySpinningReserveCost;

 /// secondary spinning-reserve cost (objective coefficient on the secondary
 /// reserve variables), empty if it is zero at every instant
 std::vector< double > v_SecondarySpinningReserveCost;

 /// the vector of RampUp
 std::vector< double > v_DeltaRampUp;

 /// the vector of RampDown
 std::vector< double > v_DeltaRampDown;

 /// the vector of QuadTerm
 std::vector< double > v_QuadTerm;

 /// the vector of LinearTerm
 std::vector< double > v_LinearTerm;

 /// dualized linear cost coefficient on the reactive power variables q[t]
 /// (zero in the unit's own objective; set by a dualizing Solver via
 /// set_reactive_linear_term()). Empty means "all zero".
 std::vector< double > v_ReactiveLinearTerm;

 /// the vector of ConstTerm
 std::vector< double > v_ConstTerm;

 /// the vector of StartUpCost
 std::vector< double > v_StartUpCost;

 /// the vector of ShutDownCost, empty if the unit pays nothing to shut down
 std::vector< double > v_ShutDownCost;

 /// the delays of the start-up tiers, empty if the unit has none
 std::vector< Index > v_StartUpTierDelay;

 /// the costs of the start-up tiers, as many as the delays
 std::vector< double > v_StartUpTierCost;

 /// true if the Objective has the shut-down variables
 /** The shut-down variables enter the Objective only if the unit pays
  * anything to shut down when generate_objective() runs; without them, a
  * nonzero shut-down cost set afterwards is refused [see
  * set_shutdown_costs()]. */
 bool f_shut_down_in_obj = false;

 /// true if the Objective has the primary reserve variables
 /** They enter it if, when generate_objective() runs, the Variable exist and
  * either the cost is nonzero at some instant or the Configuration of the
  * Objective asks for them [see generate_objective()]. */
 bool f_primary_in_obj = false;

 /// true if the Objective has the secondary reserve variables
 /** See f_primary_in_obj. */
 bool f_secondary_in_obj = false;

 /// the vector of fixed consumption of generator
 std::vector< double > v_FixedConsumption;

 /// the vector of inertia commitment of generator
 std::vector< double > v_InertiaCommitment;

 /// the vector of start-up limits
 std::vector< double > v_StartUpLimit;

 /// the vector of shut-down limits
 std::vector< double > v_ShutDownLimit;

 /// the vector of max ramps steps (SUSD formulation)
 /// entry t > 0 is the largest j <= T - t with the sum of DeltaRampUp over
 /// t, ..., t + j - 1 at most the largest operational maximum power at
 /// t - 1 or later minus the operational minimum power at t - 1; entry 0
 /// is one more than the last j at which InitialPower plus the ramps up to
 /// j is at most the operational maximum power at j (0 if there is none,
 /// -1 if the unit is off before the horizon)
 std::vector< int > v_MaxRampSteps;

 /// the vector of max ramps steps (SUSD formulation)
 /// as v_MaxRampSteps with DeltaRampDown, the smallest operational minimum
 /// power at t - 1 or later and the operational maximum power at t - 1;
 /// entry 0 is one more than the last j at which InitialPower minus the
 /// ramps down to j is at least the operational minimum power at j
 std::vector< int > v_MaxRampDownSteps;

 /// true once compute_ramp_steps() has filled v_MaxRampSteps (always, the
 /// data do not give it)
 bool f_derived_ramp_up_steps = false;

 /// true once compute_ramp_steps() has filled v_MaxRampDownSteps (always,
 /// the data do not give it)
 bool f_derived_ramp_down_steps = false;

 /// true if StartUpLimit is not in the data, and then it is the
 /// operational minimum power [see set_default_limits()]
 bool f_default_start_up_limit = false;

 /// true if ShutDownLimit is not in the data, and then it is the
 /// operational minimum power of the instant before [see
 /// set_default_limits()]
 bool f_default_shut_down_limit = false;

 struct RowCmp;

 /// what update_rows() collects while build_rows() compares the rows,
 /// nullptr while it generates them [see generating_rows()]
 RowCmp * f_row_cmp = nullptr;

 /// the static groups whose rows build_rows() writes with size_rows() or
 /// push_row() when the Constraint are generated [see update_rows()]
 std::vector< std::vector< FRowConstraint > * > f_row_groups;

 /// the dynamic groups [see put_dyn_row()] that add_dyn_rows() registers
 std::vector< DynRows * > f_dyn_groups;

 /// the vector of MinReactivePower
 std::vector< double > v_MinReactivePower;

 /// the vector of MaxReactivePower
 std::vector< double > v_MaxReactivePower;

 /// the vector of MinReactivePowerOn (commitment coefficient; empty = all 0)
 std::vector< double > v_MinReactivePowerOn;

 /// the vector of MaxReactivePowerOn (commitment coefficient; empty = all 0)
 std::vector< double > v_MaxReactivePowerOn;

 /// the reference Schedule to deviate minimally from if there
 std::vector< double > v_RefSchedule;

 /// the \f$ \check{p} \f$ of the cuts in PC_cuts, by their Variable \f$ z \f$
 /// [see generate_dynamic_constraints()]
 std::map< const ColVariable * , std::set< double > > PC_pbar;

 /// how many cuts of PC_cuts PC_pbar accounts for
 Index PC_pbar_size = 0;

 /// the vector of index of the variables \f$p_t^{hk}\f$ of the DP formulation.
 /// In particular, v_P_h_k.first = t, v_P_h_k.second.first = h,
 /// v_P_h_k.second.second = k
 std::vector< std::pair< Index , std::pair< Index , Index > > > v_P_h_k;

 /// the vector of index of the variables \f$z_t^{hk}\f$ of the DP formulation.
 /// In particular, v_Z_h_k.first = t, v_Z_h_k.second.first = h,
 /// v_Z_h_k.second.second = k
 std::vector< std::pair< Index , std::pair< Index , Index > > > v_Z_h_k;

 /// the vector of index of the variables \f$p_t^{h}\f$ of the SU formulation.
 /// In particular, v_P_h.first = t, v_P_h.second = h
 std::vector< std::pair< Index , Index > > v_P_h;

 /// the vector of index of the variables \f$z_t^{h}\f$ of the SU formulation.
 /// In particular, v_Z_h.first = t, v_Z_h.second = h
 std::vector< std::pair< Index , Index > > v_Z_h;

 /// the vector of index of the variables \f$\tilde p_t^{k}\f$ of the SD
 /// formulation. In particular, v_P_k.first = t, v_P_k.second = k
 std::vector< std::pair< Index , Index > > v_P_k;

 /// the vector of index of the variables \f$\tilde z_t^{k}\f$ of the SD
 /// formulation. In particular, v_Z_k.first = t, v_Z_k.second = k
 std::vector< std::pair< Index , Index > > v_Z_k;

 /// the vector of index of the ON nodes in the state-space graph
 std::vector< Index > v_nodes_plus;

  /// the vector of index of the OFF nodes in the state-space graph
 std::vector< Index > v_nodes_minus;

 /// the vector of index of the variables \f$y_+^{hk}\f$ of the DP, pt, SU,
 /// SD and SUSD formulations. In particular, v_Y_plus.first = h,
 /// v_Y_plus.second = k
 std::vector< std::pair< Index , Index > > v_Y_plus;

 /// the vector of index of the variables \f$y_-^{hk}\f$ of the DP, pt, SU,
 /// SD and SUSD formulations. In particular, v_Y_minus.first = h,
 /// v_Y_minus.second = k
 std::vector< std::pair< Index , Index > > v_Y_minus;

 /// the position in v_Y_plus of each on-arc of the restricted DP formulation
 std::map< std::pair< Index , Index > , Index > m_on_arc;

 /// the position in v_Y_minus of each off-arc of the restricted DP
 /// formulation
 std::map< std::pair< Index , Index > , Index > m_off_arc;

 /// the arcs of the restricted DP formulation in the order in which they
 /// have joined it, each as ( true , i ) for the i-th of v_Y_plus and as
 /// ( false , i ) for the i-th of v_Y_minus; it is the order of the arcs
 /// in the rows of Network_Const
 std::vector< std::pair< bool , Index > > v_arc_order;

 /// the position in v_P_h_k of the first instant of each run of v_Y_plus
 /** The entries of the run ( h , k ), i.e., its instants max( h - 1 , 0 ) ,
  * ... , min( k , T ) - 1, are v_arc_pstart[ i ] , ... ,
  * v_arc_pstart[ i + 1 ] - 1, in increasing order of the instant; those of
  * v_Z_h_k, when there are, are the same. The last entry is
  * v_P_h_k.size(). */
 std::vector< Index > v_arc_pstart;

 /// the position in v_Y_plus of the run of each entry of v_P_h_k
 std::vector< Index > v_P_arc;


 /// the investment cost
 double f_InvestmentCost{};

 /// last design cost for which a eSetInvCost Modification was issued
 /** Cache of the design-variable Objective coefficient for which the last
  * eSetInvCost ThermalUnitBlockMod was issued by
  * update_objective_investment().
  * A dualizing Solver rewrites the whole coefficient vector (design included)
  * at each of its iterations; issuing a eSetInvCost every time would reset the
  * cached state of the (DP) Solvers and, more importantly, force the dualizing
  * Bundle to invalidate the linearizations of this component at every
  * iteration (which prevents convergence). Hence eSetInvCost is issued only
  * when the design cost actually changed. Initialised in
  * generate_objective(). */
 double f_last_design_cost = std::numeric_limits< double >::quiet_NaN();

 /// the number of Variable that generate_objective() puts in the Objective
 Index f_obj_ntub = 0;

 /// the installable capacity by the user
 double f_Capacity{};

 // total MVA base of this machine
 double f_MBase{};

 /// the InitialPower value
 double f_InitialPower{};

 /// the InitUpDownTime value
 int f_InitUpDownTime{};

 /// the MinUpTime value
 Index f_MinUpTime = 1;

 /// the MinDownTime value
 Index f_MinDownTime = 1;

 /// variable denoting the time-steps unit is subjected to initial conditions
 Index init_t{};

 /// true if the reserves are in the rows of the T formulation (TRes)
 bool f_res_in_T = false;

 /// true if the DP formulation is restricted (DPRestr)
 bool f_dp_restricted = false;


 /// "FixToMaximum": if positive, p_t >= the operational maximum power
 int f_fixToMax = 0;

 /// true if the reserve netCDF variables must be ignored (ignore_reserve())
 inline static std::atomic< bool > f_ignore_netcdf_vars{ false };

/*-------------------------------- variables -------------------------------*/

 /// the design binary variable
 ColVariable design;

 /// the start-up binary variables
 std::vector< ColVariable > v_start_up;

 /// the shut-down binary variables
 std::vector< ColVariable > v_shut_down;

 /// the primary spinning reserve variables
 std::vector< ColVariable > v_primary_spinning_reserve;

 /// the secondary spinning reserve variables
 std::vector< ColVariable > v_secondary_spinning_reserve;

 /// the commitment binary variables, in all formulations
 std::vector< ColVariable > v_commitment;

 /// the y^+ arc variables of the pt, DP, SU, SD and SUSD formulations
 std::vector< ColVariable > v_commitment_plus;

 /// the y^- arc variables of the pt, DP, SU, SD and SUSD formulations
 std::vector< ColVariable > v_commitment_minus;

 /// the matching variables of the start-up tiers in the 3bin and T
 /// formulations, or the start-up type indicators with SUTypes
 std::vector< ColVariable > v_su_tier;

 /// the Variable of the Objective that pay the start-up tiers, in their
 /// order there [see TierTerm]: those of v_su_tier, or the arcs of
 /// v_commitment_minus of the off runs that end with a start-up
 std::vector< TierTerm > v_tier_terms;

 /// true if the start-up variables pay the cost of the last tier, i.e., in
 /// the 3bin and T formulations of a unit with tiers
 bool f_su_fold = false;

 /// true if v_su_tier are the start-up type indicators [see SUTypes]
 bool f_su_sti = false;

 /// the active power variables, in all formulations
 std::vector< ColVariable > v_active_power;

 /// the reactive power variables
 std::vector< ColVariable > v_reactive_power;

 /// the active power variables for DP model
 std::vector< ColVariable > v_active_power_h_k;

 /// the y^+ arc variables of the restricted DP formulation, dynamic
 std::list< ColVariable > l_dp_y;

 /// the y^- arc variables of the restricted DP formulation, dynamic
 std::list< ColVariable > l_dp_ym;

 /// the power variables of the restricted DP formulation, dynamic
 std::list< ColVariable > l_dp_p;

 /// the y^+ arc variables of the path formulations, those of
 /// v_commitment_plus or of l_dp_y, in the order of v_Y_plus
 std::vector< ColVariable * > v_dp_y;

 /// the y^- arc variables, as v_dp_y for v_Y_minus
 std::vector< ColVariable * > v_dp_ym;

 /// the power variables of the DP formulation, those of
 /// v_active_power_h_k or of l_dp_p, in the order of v_P_h_k
 std::vector< ColVariable * > v_dp_p;

 /// the primary reserves of the runs of the DP formulation
 std::vector< ColVariable > v_pr_h_k;

 /// the secondary reserves of the runs of the DP formulation
 std::vector< ColVariable > v_sr_h_k;

 /// the primary reserves of the runs of the restricted DP formulation
 std::list< ColVariable > l_dp_pr;

 /// the secondary reserves of the runs of the restricted DP formulation
 std::list< ColVariable > l_dp_sr;

 /// the primary reserves of the runs, those of v_pr_h_k or of l_dp_pr, in
 /// the order of v_P_h_k, empty if the unit has no primary reserve
 std::vector< ColVariable * > v_dp_pr;

 /// the secondary reserves of the runs, as v_dp_pr
 std::vector< ColVariable * > v_dp_sr;

 /// the active power variables for SU model
 std::vector< ColVariable > v_active_power_h;

 /// the active power variables for SD model
 std::vector< ColVariable > v_active_power_k;

 /// the perspective cuts variables, in all formulations with PCuts
 std::vector< ColVariable > v_cut;

 /// the perspective cuts variables for DP model
 std::vector< ColVariable > v_cut_h_k;

 /// the perspective cuts variables of the restricted DP formulation,
 /// dynamic
 std::list< ColVariable > l_dp_z;

 /// the perspective cuts variables of the DP formulation, those of
 /// v_cut_h_k or of l_dp_z, in the order of v_Z_h_k
 std::vector< ColVariable * > v_dp_z;

 /// the perspective cuts variables for SU model
 std::vector< ColVariable > v_cut_h;

 /// the perspective cuts variables for SD model
 std::vector< ColVariable > v_cut_k;

 /// the perspective cuts variables for SUSD model
 std::vector< ColVariable > v_cut_teta;

 /// the variables for deviation to reference schedule
 std::vector< ColVariable > v_abs_ref_schedule;

/*------------------------------- constraints ------------------------------*/

 /// the reference schedule constraints
 std::vector< FRowConstraint > Reference_Schedule_Const;

 /// the rows p_t >= the operational maximum power (FixToMaximum)
 std::vector< FRowConstraint > fixed_to_max_Power_Const;

 /// the commitment design constraints
 std::vector< FRowConstraint > CommitmentDesign_Const;

 /// the connection min up and down time constraints
 std::vector< FRowConstraint > StartUp_ShutDown_Variables_Const;

 /// the turn on min up and down time constraints
 std::vector< FRowConstraint > StartUp_Const;

 /// the rows of the start-up tiers that bound the matching variables (or
 /// the indicators) of a start-up by the start-up variable
 std::vector< FRowConstraint > SUTierOn_Const;

 /// the rows of the start-up tiers that bound the matching variables of a
 /// shut-down by the shut-down variable (or the indicator of a tier by the
 /// shut-downs of its durations)
 std::vector< FRowConstraint > SUTierOff_Const;

 /// the shut-down min up and down time constraints
 std::vector< FRowConstraint > ShutDown_Const;

 /// the RampUp time constraints
 std::vector< FRowConstraint > RampUp_Const;

 /// the RampDown time constraints
 std::vector< FRowConstraint > RampDown_Const;

 /// the minimum power rows (19)
 std::vector< FRowConstraint > MinPower_Const;

 /// the maximum power rows (20)-(27), the dynamic (25), (26) apart
 std::vector< FRowConstraint > MaxPower_Const;

 /// the PrimaryRho fraction constraints
 std::vector< FRowConstraint > PrimaryRho_Const;

 /// the SecondaryRho fraction constraints
 std::vector< FRowConstraint > SecondaryRho_Const;

 /// the spinning-reserve band (capacity + ramp-deliverability) constraints
 /** The same in all formulations: rows (29)-(32) of
  * generate_abstract_constraints(), built only when the unit offers a
  * reserve. */
 std::vector< FRowConstraint > Reserve_Const;

 /// the PrimaryRho fraction rows of the runs of the DP formulation
 std::vector< FRowConstraint > DPPrimaryRho_Const;

 /// the SecondaryRho fraction rows of the runs of the DP formulation
 std::vector< FRowConstraint > DPSecondaryRho_Const;

 /// the rows linking the reserves to those of the runs of the DP
 /// formulation, the primary ones first
 std::vector< FRowConstraint > Eq_Reserve_Const;

 /* Constraints connecting power variables of 3bin, T and pt
  * formulations with those of DP, SU, SD and SUSD formulations */
 std::vector< FRowConstraint > Eq_ActivePower_Const;

 /** Constraints connecting commitment variables of 3bin and T
  * formulations with those of pt, DP, SU, SD and SUSD formulations */
 std::vector< FRowConstraint > Eq_Commitment_Const;

 /** Constraints connecting start-up variables of 3bin and T
  * formulations with those of pt, DP, SU, SD and SUSD formulations */
 std::vector< FRowConstraint > Eq_StartUp_Const;

 /** Constraints connecting shut-down variables of 3bin and T
  * formulations with those of pt, DP, SU, SD and SUSD formulations */
 std::vector< FRowConstraint > Eq_ShutDown_Const;

 /// the network constraints of the pt, DP, SU, SD and SUSD formulations
 std::vector< FRowConstraint > Network_Const;

 /// the initial perspective cuts constraints
 std::vector< FRowConstraint > Init_PC_Const;

 /** Constraints connecting perspective cuts variables of 3bin, T and pt
  * formulations with those of DP, SU, SD and SUSD formulations */
 std::vector< FRowConstraint > Eq_PC_Const;

 /** Constraints connecting variables of the SUSD formulations with the
  * maximum of the perspective function of the SU and the SD formulations */
 std::vector< FRowConstraint > Max_SUSD_PC_Const;

 /// the perspective dynamic cuts constraints
 std::list< FRowConstraint > PC_cuts;

 /// the row w_0 (or y^{00}) <= [ InitialPower <= ShutDownLimit[ 0 ] ] of
 /// the shut-down at 0 [see build_rows()]
 std::vector< FRowConstraint > ShutDownZero_Const;

 /// the bound constraints 5 of the maximum power of the T formulation
 DynRows MaxPower5_Const;

 /// the bound constraints 6 of the maximum power of the T formulation
 DynRows MaxPower6_Const;

 /// the ramp-up rows of k steps of the SUSD formulation
 DynRows RampUpSUSD_Const;

 /// the ramp-down rows of k steps of the SUSD formulation
 DynRows RampDownSUSD_Const;

 /// the rows of the minimum power of the restricted DP formulation
 DynRows DPMinPower_Dyn;

 /// the rows of the maximum power of the restricted DP formulation
 DynRows DPMaxPower_Dyn;

 /// the ramp-up rows of the restricted DP formulation
 DynRows DPRampUp_Dyn;

 /// the ramp-down rows of the restricted DP formulation
 DynRows DPRampDown_Dyn;

 /// the PrimaryRho fraction rows of the restricted DP formulation
 DynRows DPPrimaryRho_Dyn;

 /// the SecondaryRho fraction rows of the restricted DP formulation
 DynRows DPSecondaryRho_Dyn;

 /// the initial perspective cuts of the restricted DP formulation
 DynRows DPInitPC_Dyn;

 /// the commitment bound constraints
 std::vector< ZOConstraint > Commitment_bound_Const;

 /// the start-up binary bound constraints
 std::vector< ZOConstraint > StartUp_Binary_bound_Const;

 /// the shut-down binary bound constraints
 std::vector< ZOConstraint > ShutDown_Binary_bound_Const;

 /// the commitment fixed to one BoxConstraints
 std::vector< BoxConstraint > Commitment_fixed_to_One_Const;

 /// the reactive power bound constraints (plain box; no commitment gating)
 std::vector< BoxConstraint > ReactivePower_Bound_Const;

 /// the active power bound constraints, 0 <= p[ t ] <= the operational
 /// maximum power: redundant with the rows of the commitment, but readable
 /// by a Solver that only reads the boxes (say, a BoxSolver)
 std::vector< BoxConstraint > ActivePower_Bound_Const;

 /// the boxes of the arcs of the runs (pt, SU, SD, SUSD formulations)
 std::vector< BoxConstraint > ArcBound_Const;

 /// the reactive power upper bound constraints (commitment-gated variant):
 /// q[t] - Qmax_on[t] u[t] <= Qmax_off[t]
 std::vector< FRowConstraint > ReactivePowerMax_Const;

 /// the reactive power lower bound constraints (commitment-gated variant):
 /// q[t] - Qmin_on[t] u[t] >= Qmin_off[t]
 std::vector< FRowConstraint > ReactivePowerMin_Const;

 //!! Q <= P
 //!! std::vector< FRowConstraint > Reactive_2_Active_Const;

 /// the objective function
 FRealObjective objective;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 static void static_initialization( void )
 {
  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_availability" ,
   & ThermalUnitBlock::set_availability );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_availability" ,
   & ThermalUnitBlock::set_availability );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_maximum_power" ,
   & ThermalUnitBlock::set_maximum_power );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_maximum_power" ,
   & ThermalUnitBlock::set_maximum_power );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_startup_costs" ,
   & ThermalUnitBlock::set_startup_costs );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_startup_costs" ,
   & ThermalUnitBlock::set_startup_costs );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_startup_tier_costs" ,
   & ThermalUnitBlock::set_startup_tier_costs );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_startup_tier_costs" ,
   & ThermalUnitBlock::set_startup_tier_costs );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_shutdown_costs" ,
   & ThermalUnitBlock::set_shutdown_costs );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_shutdown_costs" ,
   & ThermalUnitBlock::set_shutdown_costs );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_const_term" ,
   & ThermalUnitBlock::set_const_term );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_const_term" ,
   & ThermalUnitBlock::set_const_term );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_linear_term" ,
   & ThermalUnitBlock::set_linear_term );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_linear_term" ,
   & ThermalUnitBlock::set_linear_term );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_quad_term" ,
   & ThermalUnitBlock::set_quad_term );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_quad_term" ,
   & ThermalUnitBlock::set_quad_term );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_primary_spinning_reserve_cost" ,
   & ThermalUnitBlock::set_primary_spinning_reserve_cost );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_primary_spinning_reserve_cost" ,
   & ThermalUnitBlock::set_primary_spinning_reserve_cost );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_secondary_spinning_reserve_cost" ,
   & ThermalUnitBlock::set_secondary_spinning_reserve_cost );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_secondary_spinning_reserve_cost" ,
   & ThermalUnitBlock::set_secondary_spinning_reserve_cost );

  register_method< ThermalUnitBlock , MF_dbl_sp , Subset && , bool >(
   "ThermalUnitBlock::set_initial_power" ,
   & ThermalUnitBlock::set_initial_power );

  register_method< ThermalUnitBlock , MF_dbl_sp , Range >(
   "ThermalUnitBlock::set_initial_power" ,
   & ThermalUnitBlock::set_initial_power );

  register_method< ThermalUnitBlock , MF_int_sp , Subset && , bool >(
   "ThermalUnitBlock::set_init_updown_time" ,
   & ThermalUnitBlock::set_init_updown_time );

  register_method< ThermalUnitBlock , MF_int_sp , Range >(
   "ThermalUnitBlock::set_init_updown_time" ,
   & ThermalUnitBlock::set_init_updown_time );

  // replicate(), the way of sizing a Block it is [see UCBlock::replicate()]:
  // k identical copies of this unit, the k given as the one scalar a unit
  // has. There is no "resize": this class has no kappa

  register_method< ThermalUnitBlock , double >(
   "ThermalUnitBlock::replicate" , & ThermalUnitBlock::replicate );
 }

/*--------------------------------------------------------------------------*/

 };  // end( class( ThermalUnitBlock ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS ThermalUnitBlockMod ------------------------*/
/*--------------------------------------------------------------------------*/

/// derived class from Modification for modifications to a ThermalUnitBlock
class ThermalUnitBlockMod : public UnitBlockMod
{
 public:

 /// public enum for the types of ThermalUnitBlockMod
 enum TUB_mod_type
 {
  eSetMaxP = eUBModLastParam , ///< set max power values
  eSetInitP ,                  ///< set initial power values
  eSetInitUD ,                 ///< set initial up/down times
  eSetAv ,                     ///< set availability
  eSetSUC ,                    ///< set start-up costs
  eSetSDC ,                    ///< set shut-down costs
  eSetLinT ,                   ///< set linear term
  eSetQuadT ,                  ///< set quad term
  eSetConstT ,                 ///< set constant term
  eSetPrSpResCost ,            ///< set primary spinning reserve costs
  eSetSecSpResCost ,           ///< set secondary spinning reserve costs
  eSetReactiveLinT ,           ///< set reactive power linear term
  eSetInvCost ,                ///< set design (investment) cost
  eFixVars ,                   ///< some Variable was fixed
  eSetSUTC ,                   ///< set the costs of the start-up tiers
  eUnfixVars ,                 ///< some Variable was unfixed
  eTUBModLastParam   ///< first allowed parameter value for derived classes
  /**< Convenience value to easily allow derived classes to extend the set of
   * types of ThermalUnitBlockMod. */
  };

 /// what a Modification of the given type changes
 /** What a Modification of the given type changes of the model [see
  * Modification::ModConcern], which is what changes() says and what the
  * methods that issue it ask before issuing it [see Observer::issue_pmod()].
  * When it is not known for sure that a datum only enters the sides of the
  * Constraint, its change is said to be one of the Constraint. An eFixVars
  * or eUnfixVars whose VariableMod also changes other bits of the state of
  * the Variable says both directions [see Variable::state_changes()]. */

 static ModConcern changes_of( int type ) {
  switch( type ) {
   case( eSetMaxP ):
   case( eSetInitP ):
   case( eSetAv ):
    return( ePhysCns );
   case( eSetInitUD ):   // also the coefficients of the start-up tiers
    return( ePhysCns | ePhysVars | ePhysObj );
   case( eSetSUC ):
   case( eSetSDC ):
   case( eSetLinT ):
   case( eSetQuadT ):
   case( eSetConstT ):
   case( eSetPrSpResCost ):
   case( eSetSecSpResCost ):
   case( eSetReactiveLinT ):
   case( eSetInvCost ):
   case( eSetSUTC ):
    return( ePhysObj );
   case( eFixVars ):
    return( eModPhys | eModVarData | eRegnShrink );
   case( eUnfixVars ):
    return( eModPhys | eModVarData | eRegnGrow );
   default:
    return( UnitBlockMod::changes_of( type ) );
   }
  }

 /// whether the Modification changes the power range of the unit
 /** Of the types of this class, those of the MaxPower [see
  * UnitBlockMod::changes_power_range()]. */

 [[nodiscard]] bool changes_power_range( void ) const override {
  return( ( f_type == eSetMaxP ) ||
          UnitBlockMod::changes_power_range() );
  }

 /// constructor, takes the ThermalUnitBlock and the type
 ThermalUnitBlockMod( ThermalUnitBlock * const fblock , const int type )
  : UnitBlockMod( fblock , type ) {
  set_changes( changes_of( type ) );
  }

 /// destructor, does nothing
 virtual ~ThermalUnitBlockMod() override = default;

 /// returns the Block to which the Modification refers
 Block * get_Block( void ) const override { return( f_Block ); }

 protected:

 /// prints the ThermalUnitBlockMod
 void print( std::ostream & output ) const override {
  output << "ThermalUnitBlockMod[" << this << "]: ";
  switch( f_type ) {
   case( eSetMaxP ):
    output << "set max power values";
    break;
   case( eSetInitP ):
    output << "set initial power values";
    break;
   case( eSetInitUD ):
    output << "Set initial up/down times";
    break;
   case( eSetAv ):
    output << "Set availability";
    break;
   case( eSetSUC ):
    output << "Set start-up costs";
    break;
   case( eSetSDC ):
    output << "Set shut-down costs";
    break;
   case( eSetLinT ):
    output << "Set linear term";
    break;
   case( eSetQuadT ):
    output << "Set quad term";
    break;
   case( eSetConstT ):
    output << "Set constant term";
    break;
   case( eSetPrSpResCost ):
    output << "Set primary spinning reserve costs";
    break;
   case( eSetSecSpResCost ):
    output << "Set secondary spinning reserve costs";
    break;
   case( eSetReactiveLinT ):
    output << "Set reactive power linear term";
    break;
   case( eSetInvCost ):
    output << "Set design (investment) cost";
    break;
   case( eFixVars ):
    output << "Fixed some Variable";
    break;
   case( eUnfixVars ):
    output << "Unfixed some Variable";
    break;
   case( eSetSUTC ):
    output << "Set start-up tier costs";
    break;
   default:;
   }
  }
 };  // end( class( ThermalUnitBlockMod ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS ThermalUnitBlockRngdMod ----------------------*/
/*--------------------------------------------------------------------------*/

/// derived from ThermalUnitBlockMod for "ranged" modifications
class ThermalUnitBlockRngdMod : public ThermalUnitBlockMod
{
 public:

 /// constructor: takes the ThermalUnitBlock, the type, and the range
 ThermalUnitBlockRngdMod( ThermalUnitBlock * const fblock ,
                          const int type ,
                          Block::Range rng )
  : ThermalUnitBlockMod( fblock , type ) , f_rng( rng ) {}

 /// destructor, does nothing
 virtual ~ThermalUnitBlockRngdMod() override = default;

 /// accessor to the range
 Block::c_Range & rng( void ) const { return( f_rng ); }

 protected:

 /// prints the ThermalUnitBlockRngdMod
 void print( std::ostream & output ) const override {
  ThermalUnitBlockMod::print( output );
  output << "[ " << f_rng.first << ", " << f_rng.second << " )" << std::endl;
  }

 Block::Range f_rng;  ///< the range

 };  // end( class( ThermalUnitBlockRngdMod ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS ThermalUnitBlockSbstMod ---------------------*/
/*--------------------------------------------------------------------------*/

/// derived from ThermalUnitBlockMod for "subset" modifications
class ThermalUnitBlockSbstMod : public ThermalUnitBlockMod
{

 public:

 /// constructor: takes the ThermalUnitBlock, the type, and the subset
 ThermalUnitBlockSbstMod( ThermalUnitBlock * const fblock ,
                          const int type ,
                          Block::Subset && nms )
  : ThermalUnitBlockMod( fblock , type ) , f_nms( std::move( nms ) ) {}

 /// destructor, does nothing
 virtual ~ThermalUnitBlockSbstMod() override = default;

 /// accessor to the subset
 Block::c_Subset & nms( void ) const { return( f_nms ); }

 protected:

 /// prints the ThermalUnitBlockSbstMod
 void print( std::ostream & output ) const override {
  ThermalUnitBlockMod::print( output );
  output << "(# " << f_nms.size() << ")" << std::endl;
 }

 Block::Subset f_nms;  ///< the subset

 };  // end( class( ThermalUnitBlockSbstMod ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS ThermalUnitBlockSolution ---------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a [UnitBlock]Solution of a ThermalUnitBlock
/** The ThermalUnitBlockSolution class derives from UnitBlockSolution and
 * adds to the "standard" information stored in there (active power, possibly
 * commitment and primary/secondary reserve) the other information that is
 * typical of the ThermalUnitBlock, i.e.,
 *
 * - if defined, the value of the Thermal Design Variable */

class ThermalUnitBlockSolution : public UnitBlockSolution
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*----------------------------- CONSTANTS ----------------------------------*/

 static constexpr double dNaN = std::numeric_limits< double >::quiet_NaN();
 ///< convenience constexpr for "NaN", *not* to be used with ==

/*------------------------------- FRIENDS ----------------------------------*/

 friend ThermalUnitBlock;  ///< make ThermalUnitBlock friend

/*--------- CONSTRUCTING AND DESTRUCTING ThermalUnitBlockSolution ----------*/

 /// constructor, it has nothing to do
 explicit ThermalUnitBlockSolution( void ) : f_design( dNaN ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void deserialize( const netCDF::NcGroup & group ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ~ThermalUnitBlockSolution() override = default;
 ///< destructor: it is virtual, and empty

/*----- METHODS DESCRIBING THE BEHAVIOR OF A ThermalUnitBlockSolution ------*/

 void read( const Block * block ) override;

 void write( Block * block ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// serialize a ThermalUnitBlockSolution into a netCDF::NcGroup
 /** Serialize a ThermalUnitBlockSolution into a netCDF::NcGroup.
  * The format is the one of UnitBlockSolution
  * [cf. UnitBlockSolution::serialize()], plus:
  *
  * - The scalar variable "ThermalDesign", of type netCDF::NcDouble,
  *   that represent the value of the design variable; the variable is
  *   optional in that the thermal unit may not have any design
  *   variable. */

 void serialize( netCDF::NcGroup & group ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ThermalUnitBlockSolution * scale( double factor ) const override;

 void sum( const Solution * solution , double multiplier ) override;

/*----------- METHODS FOR READING AND WRITING THE SOLUTION -----------------*/

 /// returns the value of the dimensioning variable saved here

 [[nodiscard]] double get_design( void ) const { return( f_design ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the value of the dimensioning variable saved here
 /** Sets the value of the dimensioning variable saved in this
  * ThermalUnitBlockSolution, which is what a Solver filling the Solution out
  * of its own data structures uses [see set_active_power() and the like in
  * UnitBlockSolution]. */

 void set_design( double design ) { f_design = design; }

/*--------------------------------------------------------------------------*/
 /// the start-up indicators, one per time instant, empty if not saved
 /** The Objective pays the start-up through its own Variable, so a Solution
  * that does not carry it can only have it derived from the commitment when
  * it is written back. That is right for one schedule and wrong for a convex
  * combination of several: the start-ups of an averaged commitment are fewer
  * than the average of the start-ups, hence the combination would come out
  * cheaper than it is. Whoever fills a Solution that may be combined has to
  * set these. */

 [[nodiscard]] const std::vector< double > & get_start_up( void ) const {
  return( v_start_up );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// the shut-down indicators, one per time instant, empty if not saved

 [[nodiscard]] const std::vector< double > & get_shut_down( void ) const {
  return( v_shut_down );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// set the start-up indicators [see get_start_up()]

 void set_start_up( std::vector< double > && su ) {
  v_start_up = std::move( su );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// set the shut-down indicators [see get_start_up()]

 void set_shut_down( std::vector< double > && sd ) {
  v_shut_down = std::move( sd );
  }

 ThermalUnitBlockSolution * clone( bool empty = false ) const override;

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 void print( std::ostream & output ) const override {
  output << "ThermalUnitBlockSolution [" << this << "]: " << std::endl;
  }

 /// writes into \p TUB the start-up and shut-down indicators and the
 /// Variable of the tiers, where they are saved [see get_start_up()]
 void write_indicators( ThermalUnitBlock * TUB ) const;

 /// copies into \p sol what this Solution has on top of UnitBlockSolution,
 /// for the clone() of a derived class
 void guts_of_thermal_clone( ThermalUnitBlockSolution * sol ) const {
  sol->f_design = f_design;
  sol->v_start_up = v_start_up;
  sol->v_shut_down = v_shut_down;
  sol->v_su_tier = v_su_tier;
  }

 /// multiplies by \p factor what this Solution has on top of
 /// UnitBlockSolution, for the scale() of a derived class
 void guts_of_thermal_scale( double factor ) {
  if( ! std::isnan( f_design ) )
   f_design *= factor;
  for( auto * v : { & v_start_up , & v_shut_down , & v_su_tier } )
   for( auto & x : *v )
    x *= factor;
  }

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/

 private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/

 double f_design;    ///< the value of the dimensioning variable

 std::vector< double > v_start_up;   ///< the start-up indicators, if saved

 std::vector< double > v_shut_down;  ///< the shut-down indicators, if saved

 /// the Variable that pay the start-up tiers, if saved [see
 /// ThermalUnitBlock::get_tier_variable()]; not serialized
 std::vector< double > v_su_tier;

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( ThermalUnitBlockSolution ) )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 }  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif /* __ThermalUnitBlock */

/*--------------------------------------------------------------------------*/
/*------------------- End File ThermalUnitBlock.h --------------------------*/
/*--------------------------------------------------------------------------*/
