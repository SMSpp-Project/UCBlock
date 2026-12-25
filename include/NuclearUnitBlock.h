/*--------------------------------------------------------------------------*/
/*------------------------- File NuclearUnitBlock.h ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class NuclearUnitBlock, which derives from
 * ThermalUnitBlock [see ThermalUnitBlock.h] and therefore from UnitBlock
 * [see UnitBlock.h], in order to define a "nuclear unit", i.e., "a thermal
 * unit subject to modulation constraints".
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * Copyright &copy; by Antonio Frangioni, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __NuclearUnitBlock
 #define __NuclearUnitBlock
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "ThermalUnitBlock.h"

#include "NuclearRules.h"

#include <algorithm>

#include <deque>

#include <tuple>

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
/*--------------------------------------------------------------------------*/
/*----------------------- CLASS NuclearUnitBlock ---------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// implementation of the Block concept for a nuclear (thermal) unit
/** The NuclearUnitBlock class derives from ThermalUnitBlock (and therefore
 * from UnitBlock) and implements a "nuclear unit", i.e., a thermal unit (as
 * described in ThermalUnitBlock, whose Variable, Constraint and Objective it
 * keeps unchanged, together with the references given there for each of its
 * formulations) subject to further operating rules that limit the instants
 * in which its output can change, and how. Its composition with the other
 * units into the unit commitment problem is described in \ref ucblock_model.
 * We use the notation of ThermalUnitBlock: the instants are \f$ t \in
 * \mathcal{T} = \{ 0 , \ldots , T - 1 \} \f$, and \f$ p^{ac}_t \f$,
 * \f$ u_t \f$, \f$ v_t \f$ and \f$ w_t \f$ are the active power, the
 * commitment, the start-up and the shut-down at \f$ t \f$, with
 * \f$ v_t = w_t = 0 \f$ for \f$ t < t_0 \f$, where \f$ t_0 \f$ (init_t) is
 * the first instant at which the commitment is free. Also, \f$ u_{-1} = 1 \f$
 * if the unit is on before the horizon (InitUpDownTime \f$ > 0 \f$) and
 * \f$ u_{-1} = 0 \f$ otherwise, while \f$ p_{-1} \f$ is InitialPower if
 * \f$ u_{-1} = 1 \f$ and 0 otherwise. Finally, the ramps \f$ \Delta^+_t \f$
 * and \f$ \Delta^-_t \f$ (DeltaRampUp[ t ], DeltaRampDown[ t ]) bound the
 * change of the output from \f$ t - 1 \f$ to \f$ t \f$. Similarly,
 * \f$ P^{su}_t \f$ (StartUpLimit[ t ]) is the largest output at a start-up at
 * \f$ t \f$ and \f$ P^{sd}_t \f$ (ShutDownLimit[ t ]) the largest output at
 * \f$ t - 1 \f$ of a unit that shuts down at \f$ t \f$.
 *
 * The class relies on the following properties of the base class:
 *
 * - whatever formulation ThermalUnitBlock uses, it has the start-up and
 *   shut-down variables (\f$ v_t \f$ is v_start_up[ t - init_t ] and
 *   \f$ w_t \f$ is v_shut_down[ t - init_t ] for \f$ t \geq t_0 \f$). At the
 *   instants \f$ 0 \leq t < t_0 \f$ (if any) the commitment is instead fixed
 *   to the state of the unit before the horizon, as the minimum up and down
 *   times require;
 *
 * - variables_generated() and constraints_generated() return whether the
 *   (static) Variable and Constraint have been generated already;
 *
 * - the ramps are given, i.e., v_DeltaRampUp and v_DeltaRampDown are
 *   nonempty, which deserialize() checks.
 *
 * We state the rules on the instants in which the output moves. At an instant
 * \f$ t \f$ that is not a start-up, the output of an on unit is either stable
 * or it performs a modulation step. A stable output moves by at most the
 * stability ramps, i.e., \f$ - \Delta^{M-}_t \leq p^{ac}_t - p^{ac}_{t-1}
 * \leq \Delta^{M+}_t \f$ (ModulationDeltaRampDown, ModulationDeltaRampUp,
 * both 0 by default), while a modulation step (\f$ m_t = 1 \f$) is upwards or
 * downwards (\f$ d_t = 1 \f$ for a downward one). A modulation is a maximal
 * sequence of consecutive steps in the same direction, lasting at most
 * \f$ L^M \f$ (MaxModulationLength) instants; all its steps but the last move
 * the output by exactly the full ramp \f$ \Delta^+_t \f$ or
 * \f$ \Delta^-_t \f$, and the last one by at most as much in the same
 * direction. After the end of a modulation no step can happen in the
 * \f$ \tau^M - 1 \f$ instants that follow (\f$ \tau^M \f$ is ModulationTime),
 * and no modulation can start in the \f$ \tau^v \f$ (StabilityAfterStartUp)
 * instants that begin with a start-up. With PowerBands the range of the
 * output is split into three bands. A stable instant keeps the output in its
 * band, while a modulation crosses exactly one boundary of its band in its
 * direction, i.e., the steps that precede its last one keep the output in the
 * band of origin and the last one lands in the adjacent band. Hence, the
 * length of a modulation is fixed by the distance of the output from the
 * breakpoint it crosses (cf. "PowerBands" in deserialize()), and \f$ L^M \f$
 * is only a further cap. Also, no modulation starts upwards from the highest
 * band nor downwards from the lowest one, not even when the end of the
 * horizon cuts it. In each day of \f$ T^{day} \f$ (DayLength) instants at
 * most \f$ N^M \f$ (ModulationsPerDay) modulations can start, at most
 * \f$ N^{su} \f$ (StartUpsPerDay) start-ups and at most \f$ N^{dd} \f$
 * (DeepDecreasesPerDay) deep decreases can happen; a deep decrease is a
 * decrease of the output by more than \f$ \tilde\Delta_t \f$
 * (DeepDecreaseGradient) to an output below \f$ \tilde p_t \f$
 * (DeepDecreaseThreshold), counted at each instant at which it happens or,
 * with DeepDecreaseCount, once per downward modulation, at the first of
 * its instants at which it happens. In each week of \f$ T^{wk} \f$
 * (WeekLength) instants at most \f$ N^{sw} \f$ (StartUpsPerWeek) start-ups
 * can happen. A downward step costs \f$ c^-_t \f$ (DownModulationCost), a
 * downward modulation \f$ c^{s-}_t \f$ (DownModulationStartCost) at its
 * first step \f$ t \f$, and a deep decrease \f$ c^{dd}_t \f$
 * (DeepDecreaseCost). With the defaults (\f$ L^M = 1 \f$, no bands, no
 * stability after a start-up, no daily limit and no cost) every modulation is
 * a single instant in which the full ramp is allowed, and two of them are at
 * least \f$ \tau^M \f$ instants apart. These rows are written in
 * generate_abstract_constraints() and the costs in generate_objective(),
 * while NuclearUnitExtDPSolver solves the same model by dynamic programming,
 * with the exceptions stated in NuclearUnitExtDPSolver.h (a
 * ReferenceSchedule and a fixed auxiliary Variable of the operating rules,
 * which it refuses). Every row of the
 * operating rules uses the operational bounds \f$ P^{mn}_t \f$ and
 * \f$ P^{mx}_t \f$ of ThermalUnitBlock (i.e., those with the availability
 * \f$ \chi_t \f$), as the dynamic programming Solver does.
 *
 * A description by states, in which a modulation is a state lasting
 * \f$ \ell \f$ instants whose first instant leaves the output unchanged,
 * corresponds to the steps above as follows: such a state is a stable instant
 * followed by \f$ \ell - 1 \f$ modulation steps. Hence, a stability of
 * \f$ B \f$ instants after the end of a modulation state corresponds to
 * \f$ \tau^M = B + 2 \f$. Furthermore, a cost paid at every instant of a
 * downward modulation state corresponds to the cost \f$ c^-_t \f$ of the
 * downward steps plus that of the stable instant that precedes the first of
 * them, which is the cost \f$ c^{s-}_t \f$ of the modulation. Similarly, a
 * modulation is counted in the day of its first step rather than in that of
 * the stable instant before it. The longest modulation \f$ L^M \f$ is a
 * datum, and any value not smaller than \f$ \lfloor ( \max_t P^{mx}_t -
 * \min_t P^{mn}_t ) / \min_t \min\{ \Delta^+_t , \Delta^-_t \} \rfloor + 1
 * \f$ never binds: the \f$ L^M - 1 \f$ full ramps that precede the last step
 * of a longer modulation would move the output by more than the range it has
 * over the horizon. We remark that the range at a single instant is not
 * enough when the bounds change in time, since an output that follows a
 * decreasing maximum power may decrease by many full ramps. Note that the
 * same rules can also describe a thermal unit that is not nuclear (e.g., with
 * DayLength = 0, a limit on the start-ups over the whole horizon), which is
 * then a NuclearUnitBlock as well.
 *
 * The operating rules have several formulations, which the bits 8-11 of
 * the int Configuration that selects the formulation of
 * ThermalUnitBlock select [see generate_abstract_variables()]: the default
 * one (F1, which the bits TightRules, TightRamp and TightCuts strengthen
 * into F1T), the one by the indicators of the states of the modulations
 * (F0), the modulation-commitment one (F2), its variant with the ends of
 * the modulations projected out (F3a) and the one with the flow on the
 * automaton of the modulations with the counters of the day (F2A), the one
 * by the runs of the modulations (F4), the flows on the label graph of the
 * dynamic program without (F5) and with (F6) the counters of the day, and
 * with the output restricted to a finite set (F7), and the one of Jenkins et
 * al. (JZ), the published formulation of the same rules by big-M rows.
 * Each of them is written on top of any formulation of ThermalUnitBlock, of
 * which it only uses \f$ p^{ac}_t \f$, \f$ u_t \f$, \f$ v_t \f$ and \f$
 * w_t \f$, and all of them describe the same schedules (F7 with a cost that
 * is linear in the output, see there), so that the dynamic programming
 * Solvers, which share with F2A and F5-F7 the labels and the moves of
 * NuclearRules [see NuclearRules.h], are indifferent to the choice; they
 * differ in the strength of their continuous relaxation and in their size
 * [see generate_abstract_constraints()]. The modulation-commitment
 * formulation describes the steps as the status of a second unit, nested
 * inside the instants in which the real one stays on, whose minimum down
 * time is the stability and whose maximum up time is \f$ L^M \f$; hence its
 * rows are those of
 *
 *  L.L. Garver "Power Generation Scheduling by Integer Programming -
 *  Development of Theory" Transactions of the AIEE, Part III 81(3), 730 -
 *  734, 1962
 *
 *  D. Rajan, S. Takriti "Minimum Up/Down Polytopes of the Unit Commitment
 *  Problem with Start-Up Costs" IBM Research Report RC23628, 2005
 *
 *  M. Queyranne, L.A. Wolsey "Tight MIP Formulations for Bounded Up/Down
 *  Times and Interval-Dependent Start-Ups" Mathematical Programming
 *  164(1-2), 129 - 155, 2017
 *
 * written on the instants in which the unit stays on, in the spirit of the
 * state-transition variables of
 *
 *  S. Atakan, G. Lulli, S. Sen "A State Transition MIP Formulation for the
 *  Unit Commitment Problem" IEEE Transactions on Power Systems 33(1), 736 -
 *  748, 2018
 *
 * while its move gives each case its own continuous variable, which is the
 * disjunctive hull of
 *
 *  E. Balas "Disjunctive Programming: Properties of the Convex Hull of
 *  Feasible Points" Discrete Applied Mathematics 89(1-3), 3 - 44, 1998
 *
 * of the windows of the cases. The comparison of the formulations follows
 *
 *  B. Knueven, J. Ostrowski, J.-P. Watson "On Mixed-Integer Programming
 *  Formulations for the Unit Commitment Problem" INFORMS Journal on
 *  Computing 32(4), 857 - 876, 2020, doi:10.1287/ijoc.2019.0944
 *
 * the flows on the label graph are the path formulations of the dynamic
 * program, as those of
 *
 *  T. Bacci, A. Frangioni, C. Gentile, K. Tavlaridis-Gyparakis "New
 *  Mixed-Integer Nonlinear Programming Formulations for the Unit Commitment
 *  Problems with Ramping Constraints" Operations Research 72(5), 2153 -
 *  2167, 2024, doi:10.1287/opre.2023.2435
 *
 *  T. Bacci, A. Frangioni, C. Gentile "Lagrangian Methods and Dynamic
 *  Programming-Based MIP Formulations for the Unit Commitment Problem" in
 *  Optimization Essentials, F. Hamid (ed.), International Series in
 *  Operations Research & Management Science 353, 417 - 468, Springer, 2024,
 *  doi:10.1007/978-981-99-5491-9_14
 *
 * are for a thermal unit, and the restriction of the output to a finite set
 * that contains the outputs of all the vertices is that of
 *
 *  Y. Guan, K. Pan, K. Zhou "Polynomial Time Algorithms and Extended
 *  Formulations for Unit Commitment Problems" IISE Transactions 50(8), 735 -
 *  751, 2018, doi:10.1080/24725854.2017.1397303
 *
 * Finally, the reach rows [see ReachRows] carry to the rules
 * the caps of the output of a run by the ramps from its start-up and to its
 * shut-down of the SU and SD formulations of ThermalUnitBlock, i.e., of
 *
 *  T. Bacci, A. Frangioni, C. Gentile "Start-Up/Shut-Down MINLP
 *  Formulations for the Unit Commitment with Ramp Constraints" in Graphs
 *  and Combinatorial Optimization: from Theory to Applications, C. Gentile,
 *  G. Stecca, P. Ventura (eds.), AIRO Springer Series 5, 335 - 347, 2021,
 *  doi:10.1007/978-3-030-63072-0_26
 *
 * with the reach that the rules allow in place of the full ramps.
 *
 * A unit may shut down during the stability that follows a modulation or a
 * start-up, since the stability forbids only the modulation steps. Also, a
 * modulation ends at the latest at the instant before a shut-down, since
 * \f$ m_t \leq u_t \f$; with the bands its last step has then to land in the
 * adjacent band, and therefore the unit cannot shut down in the middle of a
 * modulation. The spinning reserves of the unit are those of
 * ThermalUnitBlock, i.e., continuous quantities bounded by a fraction of the
 * output and by the ramp left after the move of the output. In particular,
 * the start of a reserve does not allow the output of a stable instant to
 * move by more than the stability ramps, and no reserve can be held at a step
 * that moves the output by the full ramp.
 *
 * We do not represent the following features:
 *
 * - reserves offered in fixed amounts in discrete reserve states (no
 *   reserve, primary, primary and secondary, the maximum primary reserve of
 *   a nuclear unit), with a secondary reserve that requires the primary one,
 *   and the minimum number of instants a reserve has to last once started;
 *
 * - the changes of the output forced by the start of a reserve, by which a
 *   unit too close to its minimum (maximum) output to hold the reserve moves
 *   upwards (downwards) by at most the full ramp without this being a
 *   modulation;
 *
 * - the rules on the reserves during a modulation (a reserve equal to the
 *   smaller of its values at the start and at the end of the modulation, or a
 *   secondary reserve held only at the first instant of it, depending on the
 *   class of the unit); the only rule is then the one of the ramp left after
 *   the move of the output stated above;
 *
 * - the features that ThermalUnitBlock does not represent (synchronous
 *   condensers, polyhedral costs; see ThermalUnitBlock);
 *
 * - a modulation, a start-up or a deep decrease in progress at the beginning
 *   of the horizon: the unit is assumed not to be in the middle of a
 *   modulation at instant 0 and to have performed no modulation, start-up and
 *   deep decrease yet in the first day. Its only history is thus
 *   InitModulation, InitUpDownTime and InitialPower;
 *
 * - a stability after a start-up, or after a modulation, that also keeps the
 *   unit on, since the rows only forbid the modulation steps (the unit may
 *   shut down during either; see above).
 *
 * Finally, the class has the following limitations:
 *
 * - ModulationTime, InitModulation and the data of the operating rules
 *   other than the stability ramps and the three costs cannot be changed once
 *   the unit is loaded;
 *
 * - the costs of the downward modulation steps, of the deep decreases and
 *   of the downward modulations (DownModulationCost, DeepDecreaseCost and
 *   DownModulationStartCost) can be changed, from the physical
 *   representation [see set_down_modulation_costs()] or from the
 *   abstract one [see generate_objective()], only if the unit is loaded
 *   with a cost of that kind (even all 0), or the Configuration of the
 *   Objective asks for its term, or the cost is given before
 *   generate_objective() [see set_down_modulation_costs()];
 *
 * - the stability ramps can be changed only from the physical
 *   representation [see set_modulation_ramp_up()], since a change of the
 *   coefficients of the rows via the abstract representation is not
 *   supported (an exception is thrown);
 *
 * - the formulations F2, F3a, F4 and F2A need \f$ \Delta^{M-}_t \leq
 *   \tilde\Delta_t \f$ at every instant when the deep decreases exist (a
 *   stable instant is then never a deep decrease), unless the deep decreases
 *   are written by the rows of F1 [see DeepByF1Rows], and they
 *   throw std::logic_error otherwise; the flows F5 and F6 cannot follow a
 *   change of the data that changes the label graph (a stability ramp down
 *   that crosses the deep gradient, an initial power that moves to another
 *   band, a change of the initial up or down time), and F7, whose outputs
 *   depend on all the data of the output, no change of the data of the
 *   output at all: such a change is refused by std::logic_error, the data
 *   being restored. */


class NuclearUnitBlock : public ThermalUnitBlock
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*------------------------------- FRIENDS ----------------------------------*/

 friend class NuclearUnitBlockSolution;  ///< which completes the Variable

/*----------------------------- CONSTANTS ----------------------------------*/

 /// bit 5 (32) of the formulation int, == 1 if the tight rows
 /** The int Configuration that selects the formulation of the
  * ThermalUnitBlock [see ThermalUnitBlock::generate_abstract_variables()]
  * also selects, with this bit, the formulation of the operating rules: the
  * default (bit off) is the one described in
  * generate_abstract_constraints(), while with the bit on the stability,
  * the longest modulation, the stability after a start-up and the deep
  * decreases are described by the tight rows discussed there, i.e., the
  * rows (27) and (29) are replaced by their tight forms and the rows (16),
  * (17), (19) and (32) are added, (15) and (18) being kept; they have a
  * stronger continuous relaxation at the price of the (continuous) start
  * Variable and of \f$ O( n \tau^M ) \f$ rows. Both describe the same set of
  * schedules, hence the specialised Solver is indifferent to the choice. */

 static constexpr unsigned char TightRules = 32;

 /// bit 6 (64) of the formulation int, == 1 if the tight big-M
 /** With this bit the rows of the full ramp of a modulation use one
  * coefficient per case rather than one for all of them: see (12), (13) in
  * generate_abstract_constraints(). It is independent from TightRules, so
  * that
  * the two families can be used, and measured, separately. */

 static constexpr unsigned char TightRamp = 64;

 /// bit 7 (128) of the formulation int, == 1 if the tight rows of
 /// TightRules are separated rather than written
 /** The tight rows of TightRules are \f$ O( n \tau^M ) \f$, which at a long
  * horizon is a model several times larger than the default one; since they
  * are valid inequalities, and not part of the description of the schedules,
  * they can be left out and added only where they are violated, exactly as
  * the Perspective Cuts of the ThermalUnitBlock are [see
  * generate_dynamic_constraints()]. With this bit on (and TightRules on) the
  * three families written on the starts, (16), (17) and (19) of
  * generate_abstract_constraints(), are separated instead of being written;
  * the rows of the deep decreases, which are \f$ O( n ) \f$, stay where
  * they are. With F2, F3a, F3b and F2A the bit alone separates the rows of the
  * stability ("ModulationTurnOff_Nuclear") and of the longest modulation
  * ("ModulationLength_Nuclear"), which are \f$ O( n B ) \f$ and \f$ O( n
  * L^M ) \f$; these are needed to describe the schedules, hence the
  * :MILPSolver has to separate them also at its integer solutions, as lazy
  * constraints, and the continuous relaxation does not have them. A
  * :MILPSolver that does not separate the dynamic constraints (e.g.,
  * intCutSepPar 0) then solves a model in which the schedules may break the
  * stability and the longest modulation; F2A does not need them, its flow
  * implying both. */

 static constexpr unsigned char TightCuts = 128;

 /// the mask of the code of the formulation of the operating rules, the
 /// bits 8 - 11 (the codes 0 - 9 below, 256 k for the code k)
 static constexpr int RulesFormMsk = 15 << 8;

 /// the default formulation of the rules ("F1", with the bits above "F1T")
 static constexpr int F1Form = 0;

 /// the formulation by the state indicators of the modulations ("F0")
 static constexpr int F0Form = 1 << 8;

 /// the modulation-commitment formulation ("F2")
 static constexpr int F2Form = 2 << 8;

 /// F2 with the ends of the modulations projected out ("F3a")
 static constexpr int F3aForm = 3 << 8;

 /// the formulation by the runs of the modulations ("F4")
 static constexpr int F4Form = 4 << 8;

 /// the flow on the label graph without the counters of the day ("F5")
 static constexpr int F5Form = 5 << 8;

 /// the flow on the label graph ("F6")
 static constexpr int F6Form = 6 << 8;

 /// the flow on the label graph with the output discretized ("F7")
 static constexpr int F7Form = 7 << 8;

 /// F2 with the flow on the automaton of the modulations with the
 /// counters of the day ("F2A")
 static constexpr int F2AForm = 8 << 8;

 /// the formulation of the rules of Jenkins et al. ("JZ")
 static constexpr int JZForm = 9 << 8;

 /// true if \p form is a flow on the label graph (F5, F6, F7)
 static constexpr bool graph_form( int form ) {
  return( ( form == F5Form ) || ( form == F6Form ) || ( form == F7Form ) );
  }

 /// bit 12: the stability after a start-up by the rows of single instants
 /// instead of the turn-on rows (39) and (39') (F0, F2, F3a, F4, F2A, JZ)
 static constexpr int StartUpStabSingle = 1 << 12;

 /// bit 13: the deep decreases by the rows of the default formulation
 /// rather than by the split of the downward cases (F2, F3a, F4, F2A; F0
 /// and JZ have no other)
 static constexpr int DeepByF1Rows = 1 << 13;

 /// bit 14: the rows that bound the output by what the rules let it reach
 /// from a start-up and towards a shut-down (F0, F2, F3a, F4, F2A, JZ)
 static constexpr int ReachRows = 1 << 14;

 /// bit 15: the caps of the output of every run of the network formulations
 /// of the thermal part (pt, DP, SU, SD, SUSD) by what the rules let it
 /// reach from the start-up of the run and towards its shut-down
 static constexpr int RunReach = 1 << 15;

 /// bit 16: the rows of F2 written once more on each private output of the
 /// network formulations of the thermal part: on each run in DP, on the
 /// runs of each start-up in SU, on those of each shut-down in SD, on both
 /// in SUSD (F2 only)
 static constexpr int RunRules = 1 << 16;

 /// bit 17: the perspective cuts of the quadratic cost written on the bands
 /// of the output (with PCuts and the bands)
 static constexpr int BandPersp = 1 << 17;

 /// bit 19 (bit 18 being ThermalUnitBlock::TRes): the bands of the output
 /// by the configurations of the mode of each instant and of the band of
 /// its output, in place of the rows that keep and move the band ("F3b",
 /// with F2 only)
 static constexpr int BandConfig = 1 << 19;

 /// bit 20: the coupled rows of the stability after a modulation, on the
 /// commitment and the shut-downs (F0, F2, F3a, F2A)
 static constexpr int CoupledStab = 1 << 20;

 /// bit 21: the perspective cuts of the quadratic cost written on the
 /// ranges of the output of the cases of the move (with PCuts)
 static constexpr int CasePersp = 1 << 21;

 /// bit 22: the starts and the ends of the modulations continuous, save
 /// the ends at the horizon (F0, F2, F3a, F2A)
 static constexpr int ContStartEnd = 1 << 22;

 /// bit 25 (bits 23 and 24 being ThermalUnitBlock::SUTypes and DPRestr):
 /// the stability after a start-up by the turn-on rows (39) in place of
 /// the rows of each start-up, and the starts of the modulations bounded
 /// from above, \f$ s_t \leq m_t \f$ and \f$ s_t \leq 1 - m_{t-1} \f$
 /// (F1 only)
 static constexpr int F1Strong = 1 << 25;

 /// the bits of the formulation int that NuclearUnitBlock reads, none of
 /// which ThermalUnitBlock reads
 static constexpr int NuclearFormBits = TightRules | TightRamp | TightCuts |
  RulesFormMsk | StartUpStabSingle | DeepByF1Rows | ReachRows | RunReach |
  RunRules | BandPersp | BandConfig | CoupledStab | CasePersp |
  ContStartEnd | F1Strong;
 static_assert( ( NuclearFormBits & ThermalUnitBlock::FormBits ) == 0 ,
                "a bit of NuclearUnitBlock is read by ThermalUnitBlock" );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

 /// constructor, takes the father and the time horizon
 /** Constructor of NuclearUnitBlock, possibly taking a pointer of its
  * father Block (presumably, but not necessarily, a UCBlock). */

 explicit NuclearUnitBlock( Block * f_block = nullptr ) :
  ThermalUnitBlock( f_block ) , f_initial_modulation( 0 ) ,
  f_modulation_interval( 0 ) {}

/*--------------------------------------------------------------------------*/
 /// destructor of NuclearUnitBlock

 virtual ~NuclearUnitBlock() override;

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

/// Extends Block::deserialize( netCDF::NcGroup )
/** Extends Block::deserialize( netCDF::NcGroup ) to the specific format of
 * the NuclearUnitBlock, i.e., that of ThermalUnitBlock plus the data of the
 * operating rules, all of which are optional; the notation is that of the
 * class comment.
 *
 * - The scalar variable "ModulationTime" of type netCDF::NcUint, the
 *   number \f$ \tau^M \geq 2 \f$ that rules the instants between two
 *   modulations: if a modulation ends at \f$ t \f$, then no modulation
 *   step can happen at \f$ t + 1 , \ldots , t + \tau^M - 1 \f$, which for
 *   single-instant modulations (\f$ L^M = 1 \f$) means that at most one
 *   step happens in any \f$ \tau^M \f$ consecutive instants. A value
 *   smaller than 2 is rejected, since the rule would then be void and the
 *   unit is better described by a ThermalUnitBlock. If it is not provided,
 *   then \f$ \tau^M = 2 \f$. In a description by states with a stability of
 *   \f$ B \f$ instants after the end of a modulation state, the value is
 *   \f$ \tau^M = B + 2 \f$ (see the class comment).
 *
 * - The scalar variable "InitModulation" of type netCDF::NcUint, the
 *   number \f$ \tau^M_0 \geq 1 \f$ of instants before instant 0 at which the
 *   last modulation of the unit ended (at which the unit last modulated, if
 *   \f$ L^M = 1 \f$): \f$ \tau^M_0 = 1 \f$ means that it ended at instant
 *   -1, which is the latest possible, the history being written only for
 *   the instants before 0. Then \f$ m_t = 0 \f$ for \f$ 0 \leq t <
 *   \tau^M - \tau^M_0 \f$. If it is not provided, then \f$ \tau^M_0 = \tau^M
 *   \f$, i.e., the unit last modulated "long ago" (possibly never) and can
 *   modulate at instant 0, provided it is on.
 *
 * - The variable "ModulationDeltaRampUp" of type double, either of size 1
 *   or indexed over "NumberIntervals" (or over "TimeHorizon" if
 *   "NumberIntervals" is not provided), with the mapping of the data of
 *   ThermalUnitBlock: if it has size 1 the value is the same at every
 *   instant, otherwise ModulationDeltaRampUp[ i ] is the value at all the
 *   instants of the interval [ ChangeIntervals[ i - 1 ] ,
 *   ChangeIntervals[ i ] ], with ChangeIntervals[ - 1 ] = 0 (if
 *   NumberIntervals <= 1 or NumberIntervals >= TimeHorizon, then
 *   "ChangeIntervals" is not needed, and it is not read). It gives the
 *   stability ramp-up \f$ \Delta^{M+}_t \f$, i.e., the largest increase of
 *   the output from \f$ t - 1 \f$ to \f$ t \f$ of an on unit that does not
 *   perform a modulation step at \f$ t \f$ (a start-up is not a
 *   modulation, hence a modulation step needs the unit on at
 *   \f$ t - 1 \f$). It must be \f$ 0 \leq \Delta^{M+}_t \leq \Delta^+_t \f$;
 *   if it is not provided, then \f$ \Delta^{M+}_t = 0 \f$, i.e., the output
 *   can increase only by a modulation step.
 *
 * - The variable "ModulationDeltaRampDown", with the same shape and
 *   mapping, for the stability ramp-down \f$ \Delta^{M-}_t \f$, the largest
 *   decrease of the output from \f$ t - 1 \f$ to \f$ t \f$ without a
 *   modulation step; it must be \f$ 0 \leq \Delta^{M-}_t \leq \Delta^-_t
 *   \f$, and if it is not provided, then \f$ \Delta^{M-}_t = 0 \f$.
 *
 * - The scalar variable "MaxModulationLength" of type netCDF::NcUint, the
 *   largest number \f$ L^M \geq 1 \f$ of consecutive instants a modulation
 *   may last. If it is not provided, then \f$ L^M = 1 \f$, i.e., every
 *   modulation is a single instant.
 *
 * - The variable "PowerBands" of type netCDF::NcDouble and of size 2 (over
 *   the dimension "NumberPowerBands"), the two breakpoints \f$ P^b_1 < P^b_2
 *   \f$ (checked to be increasing) that split the output of the unit into
 *   the low band \f$ [ P^{mn}_t , P^b_1 ] \f$, the intermediate band
 *   \f$ [ P^b_1 , P^b_2 ] \f$ and the high band \f$ [ P^b_2 , P^{mx}_t ]
 *   \f$, with the operational bounds of ThermalUnitBlock (at an instant
 *   with \f$ \chi_t = 0 \f$, where the unit may be on at the output 0, the
 *   low band is \f$ \{ 0 \} \f$ and the other two are empty). If it is not
 *   provided, the output is not banded, which is the default. With the
 *   bands, a stable instant keeps the output in the band it is in, and a
 *   modulation crosses exactly one boundary of its band, in its own
 *   direction: the steps that precede the last one move the output by the
 *   full ramp and keep it in the band of origin, and the last step lands in
 *   the adjacent band. Hence, with a constant full ramp \f$ \Delta \f$, a
 *   modulation of \f$ k \f$ steps that starts from the output \f$ p \f$
 *   and crosses the breakpoint \f$ P^b \f$ has, with \f$ x = | p - P^b | /
 *   \Delta \f$, \f$ ( k - 1 ) \Delta \leq | p - P^b | \f$ (the full ramps
 *   before the last step stay in the band of origin) and \f$ k \Delta \geq
 *   | p - P^b | \f$ (the last step, of at most \f$ \Delta \f$, reaches the
 *   adjacent band), i.e., \f$ x \leq k \leq x + 1 \f$: it lasts
 *   \f$ \lceil x \rceil \f$ steps if \f$ x \f$ is not an integer, and
 *   \f$ x \f$ or \f$ x + 1 \f$ steps if it is, the last step of the longer
 *   one moving the output by 0 from \f$ P^b \f$, \f$ L^M \f$ being only a
 *   further cap. In particular, an output equal to a breakpoint
 *   (\f$ x = 0 \f$), in the band of which it is the boundary, can pass to
 *   the adjacent band by a single step that moves it by at most
 *   \f$ \Delta \f$, possibly by 0: such a step, which only changes the band,
 *   is a modulation, i.e., it pays \f$ c^-_t \f$ if downward, counts in
 *   \f$ N^M \f$ and starts the stability, in the rows as in the dynamic
 *   programming Solver. For example, with the bands \f$ [ 200 , 268 ] \f$,
 *   \f$ [ 268 , 382 ] \f$, \f$ [ 382 , 450 ] \f$ and \f$ \Delta = 30 \f$, a
 *   downward modulation from 300 is \f$ 300 \to 270 \f$ followed by a last
 *   step into \f$ [ 240 , 268 ] \f$. At the last instant of the horizon a
 *   modulation either ends there and lands, or is cut by the horizon, in
 *   which case it moves the output by the full ramp and keeps it in the
 *   band of origin, with at most \f$ L^M - 1 \f$ steps within the horizon
 *   [see generate_abstract_constraints()]. No row requires that it could
 *   land within \f$ L^M \f$ steps after the horizon, e.g., a downward
 *   modulation that starts five full ramps above the breakpoint with
 *   \f$ L^M = 3 \f$ is admitted if the horizon cuts it after one or two
 *   steps, while within the horizon it could not start. Only the
 *   modulations outwards from the extreme bands, which could never land,
 *   are excluded also there. The dynamic programming Solver admits the
 *   same modulations.
 *   When the reserves of the unit are given as fixed amounts
 *   \f$ R^{pr} \f$ (primary) and \f$ R^{sc} \f$ (secondary), the
 *   natural breakpoints are \f$ P^b_1 = \hat P^{mn} + R^{pr} + R^{sc} \f$
 *   and \f$ P^b_2 = \hat P^{mx} - R^{pr} - R^{sc} \f$, with the nominal
 *   bounds \f$ \hat P^{mn} \f$ and \f$ \hat P^{mx} \f$ (MinPower and
 *   MaxPower), i.e., \f$ P^b_1 \f$ is the lowest output below which the
 *   whole reserve fits (above the minimum output) and \f$ P^b_2 \f$ the
 *   highest one above which it fits (below the maximum output).
 *
 * - The scalar variable "StabilityAfterStartUp" of type netCDF::NcUint, the
 *   number \f$ \tau^v \geq 0 \f$ of instants, the start-up one comprised,
 *   in which a unit that has just started up cannot perform a modulation
 *   step. If it is not provided, then \f$ \tau^v = 0 \f$; the values 0 and
 *   1 both leave only the start-up instant, in which a step is impossible
 *   anyway, a start-up not being a modulation.
 *
 * - The scalar variables "ModulationsPerDay", "StartUpsPerDay" and
 *   "DeepDecreasesPerDay" of type netCDF::NcUint, the largest numbers
 *   \f$ N^M \f$, \f$ N^{su} \f$ and \f$ N^{dd} \f$ of modulations (counted
 *   at their first step), of start-ups and of deep decreases in each day.
 *   Each of them is optional; if it is not provided, the corresponding
 *   number is not limited.
 *
 * - The scalar variable "DayLength" of type netCDF::NcUint, the number
 *   \f$ T^{day} \f$ of instants of a day; the days are the disjoint
 *   intervals \f$ \{ k T^{day} , \ldots , \min\{ ( k + 1 ) T^{day} , T \} - 1
 *   \} \f$, \f$ k = 0 , 1 , \ldots \f$, the last one possibly shorter. If it
 *   is not provided (or it is 0), then the whole horizon is a single day.
 *
 * - The scalar variable "StartUpsPerWeek" of type netCDF::NcUint, the
 *   largest number \f$ N^{sw} \f$ of start-ups in each week, the start-ups
 *   being those at \f$ t \geq t_0 \f$ and none being counted before the
 *   horizon; if it is not provided, the number is not limited.
 *
 * - The scalar variable "WeekLength" of type netCDF::NcUint, the number
 *   \f$ T^{wk} \f$ of instants of a week, the weeks being the disjoint
 *   intervals \f$ \{ k T^{wk} , \ldots , \min\{ ( k + 1 ) T^{wk} , T \} - 1
 *   \} \f$, the last one possibly shorter, whose limits are independent of
 *   those of the days (\f$ T^{wk} \f$ need not be a multiple of \f$
 *   T^{day} \f$). If it is not provided (or it is 0), then \f$ T^{wk} = 7
 *   T^{day} \f$ if the days are given, and the whole horizon is a single
 *   week otherwise.
 *
 * - The variable "DownModulationCost" of type double, with the shape and
 *   the mapping of "ModulationDeltaRampUp", for the cost \f$ c^-_t \f$
 *   of a downward modulation step at \f$ t \f$ (nonnegative, save as a
 *   decomposition may have made it [see check_rule_costs()]). If it is
 *   not provided (or it is all 0), then there is no such cost.
 *
 * - The variable "DownModulationStartCost", with the same shape and
 *   mapping, for the cost \f$ c^{s-}_t \f$ of a downward modulation
 *   whose first step is at \f$ t \f$, paid once whatever the length of the
 *   modulation (also by one that the horizon cuts), on top of the costs
 *   \f$ c^-_t \f$ of its steps. If it is not provided (or it is all 0),
 *   then there is no such cost.
 *
 * - The variables "DeepDecreaseThreshold", "DeepDecreaseGradient" and
 *   "DeepDecreaseCost", with the same shape and mapping, for the threshold
 *   \f$ \tilde p_t \f$, the gradient \f$ \tilde\Delta_t \geq 0 \f$ and the
 *   cost \f$ c^{dd}_t \f$ of a deep decrease, which happens at an
 *   instant \f$ t \f$ at which the unit is on, with \f$ u_{t-1} = 1 \f$,
 *   when \f$ p^{ac}_{t-1} - p^{ac}_t > \tilde\Delta_t \f$ and \f$ p^{ac}_t <
 *   \tilde p_t \f$ (strict inequalities; with \f$ \tilde\Delta_t = 0 \f$ any
 *   decrease to below the threshold is one). A step on the boundary, with a
 *   decrease exactly equal to the gradient or an output exactly equal to the
 *   threshold, may be counted as a deep decrease or not: the model is the
 *   closure of the strict one, which has the same infimum and attains it,
 *   so that every step that is strictly deep is counted and paid, while a
 *   boundary step is counted only where that makes the schedule cheaper,
 *   i.e., never with "DeepDecreaseCount" 0, and with 1 where it is the
 *   deep decrease of its modulation, as the limit of strictly deep ones
 *   would be. Where the ramp \f$ \Delta^-_t \f$ does not exceed the
 *   gradient no step of an on unit is strictly deep, and none is counted.
 *   The deep decreases exist if and only if both
 *   "DeepDecreaseThreshold" and "DeepDecreaseGradient" are provided;
 *   "DeepDecreaseCost" is optional, the cost being 0 if it is not provided.
 *
 * - The scalar variable "DeepDecreaseCount" of type netCDF::NcUint, 0 or 1,
 *   which says what a deep decrease is, i.e., what \f$ N^{dd} \f$ counts
 *   and \f$ c^{dd}_t \f$ pays: with 0 (the default) every instant that
 *   satisfies the conditions above is one, consecutive instants included;
 *   with 1 a downward modulation has at most one, at the first of its
 *   instants that satisfies them, while a stable instant that satisfies them
 *   (possible only if \f$ \Delta^{M-}_t > \tilde\Delta_t \f$) is one by
 *   itself. The two agree when \f$ L^M = 1 \f$.
 *
 * The ramps "DeltaRampUp" and "DeltaRampDown" of ThermalUnitBlock, which
 * are optional there, are mandatory for a NuclearUnitBlock, and an
 * exception is thrown if they are not in the \p group. */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/

 /// extends UnitBlock::expected_dims(), not overridden by ThermalUnitBlock

 std::vector< std::string > expected_dims( void ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// extends ThermalUnitBlock::expected_vars()

 std::vector< std::string > expected_vars( void ) const override;

/*--------------------------------------------------------------------------*/
/// generate the abstract variables of the NuclearUnitBlock
/** Besides those of ThermalUnitBlock (which depend on the formulation, see
 * ThermalUnitBlock::generate_abstract_variables()), NuclearUnitBlock has
 * the binary variables \f$ m_t \f$, \f$ t \in \mathcal{T} \f$ (the group
 * "m_thermal"), which are 1 if the unit performs a modulation step at
 * \f$ t \f$. They are fixed to 0 at the instants \f$ 0 \leq t <
 * \min\{ \tau^M - \tau^M_0 , T \} \f$, in which the end of the last
 * modulation before the horizon forbids a step, and, if the unit is off
 * before the horizon, at the instants \f$ 0 \leq t < t_0 \f$, in which the
 * unit is held off. The following ones, all indexed over
 * \f$ \mathcal{T} \f$, exist only when the operating rules need them:
 *
 * - the binary variables \f$ d_t \f$ ("m_down_nuclear"), which are 1 if the
 *   modulation step at \f$ t \f$ is downwards (\f$ m_t - d_t \f$ being 1 for
 *   an upward one), and which exist if the direction of the modulation
 *   matters, i.e., if \f$ L^M > 1 \f$, or DownModulationCost is given, or
 *   the deep decreases exist, or the output is banded [see
 *   has_modulation_direction()]; they are fixed to 0 wherever \f$ m_t \f$
 *   is;
 *
 * - the variables \f$ s^M_t \in [ 0 , 1 ] \f$ ("m_start_nuclear"), which
 *   are at least 1 when a modulation starts at \f$ t \f$, and which exist if
 *   \f$ L^M > 1 \f$ and either the modulations per day are limited or the
 *   bit TightRules is on;
 *
 * - the binary variables \f$ b^k_t \f$, \f$ k = 1 , 2 , 3 \f$
 *   ("band_nuclear", stored as \f$ 3 T \f$ variables, the one of band
 *   \f$ k \f$ at \f$ t \f$ being in position \f$ ( k - 1 ) T + t \f$, the
 *   code numbering the bands 0, 1, 2), which are 1 if the output at
 *   \f$ t \f$ is in the low, intermediate or high band, and the variables
 *   \f$ e_t \in [ 0 , 1 ] \f$ ("m_end_nuclear"), which are 1 at the last
 *   step of a modulation; both exist if the output is banded [see
 *   get_power_bands()];
 *
 * - the binary variables \f$ \delta_t \f$, \f$ \delta'_t \f$ and
 *   \f$ \delta''_t \f$ ("deep_nuclear", "deep_drop_nuclear",
 *   "deep_low_nuclear"), which indicate a deep decrease at \f$ t \f$, a
 *   decrease of the output by more than the gradient and an output below
 *   the threshold, and which exist if the deep decreases exist; if the unit
 *   is off before the horizon the three are fixed to 0 at \f$ t = 0 \f$,
 *   where the unit has no on predecessor to decrease from;
 *
 * - the variables \f$ h_t \in [ 0 , 1 ] \f$ ("deep_done_nuclear"), which
 *   are 1 if the downward modulation in progress at \f$ t \f$ has had its
 *   deep decrease before \f$ t \f$, and which exist if a deep decrease is
 *   counted once per downward modulation and \f$ L^M > 1 \f$ [see
 *   deep_once()], save in F5, F6 and F7, whose labels say it; a row
 *   (68) sets \f$ h_0 \f$ to 0;
 *
 * - the variables \f$ s^-_t \in [ 0 , 1 ] \f$ ("m_start_dn_nuclear"), the
 *   starts of the downward modulations, which carry their cost [see
 *   generate_objective()] and exist if DownModulationStartCost is given
 *   (and in the formulations F0, F2, F3a, F2A and JZ anyway, where they are
 *   those listed below).
 *
 * The Configuration parameter is passed to the method of ThermalUnitBlock,
 * which is called first; the bits 0-4 of the same int Configuration select
 * the formulation of the thermal part [see ThermalUnitBlock], and the
 * others that of the operating rules [see generate_abstract_constraints()]:
 * the bits 8-11 (RulesFormMsk, \f$ 256 k \f$) the formulation, \f$ k = 0
 * \f$ the default one F1, 1 F0, 2 F2, 3 F3a, 4 F4, 5 F5, 6 F6, 7 F7, 8 F2A
 * and 9 JZ; with F1 the bits TightRules (32) and TightRamp (64) its tight
 * rows and, with TightRules, the bit TightCuts (128) their separation; with
 * F2, F3a and F2A the bit TightCuts the rows of the stability and of the
 * longest modulation separated rather than written; with F0, F2, F3a, F4,
 * F2A and JZ the bits StartUpStabSingle (4096), DeepByF1Rows (8192) and
 * ReachRows (16384); with every formulation of the rules, the bit RunReach
 * (32768) on the pt, DP, SU, SD and SUSD formulations of the thermal part;
 * the bit RunRules (65536) with F2 on the DP, SU, SD and SUSD ones; the bits
 * BandPersp (131072) and CasePersp (2097152) with the Perspective Cuts; the
 * bit BandConfig (524288, "F3b") with F2; the bit CoupledStab (1048576) with
 * F0, F2, F3a and F2A, and the bit ContStartEnd (4194304) with the same ones
 * and the rows of the stability written (not TightCuts); with F1 the bit
 * F1Strong (33554432). A code above 9,
 * or a bit set with a formulation it is not listed with here, throws
 * std::logic_error
 * (BandPersp and BandConfig write nothing if the output is not banded, and
 * DeepByF1Rows changes nothing in F0 and JZ, which have no other rows of the
 * deep decreases). In the
 * formulations other than the default one the variables \f$ d_t \f$ exist
 * also when the direction does not matter in F0, F2, F3a, F4, F2A and
 * JZ, whose rows are written by direction (\f$ m^+_t = m_t
 * - d_t \f$ and \f$ m^-_t = d_t \f$ being the upward and downward steps),
 * the variables \f$ s^M_t \f$, \f$ \delta'_t \f$ and \f$ \delta''_t \f$
 * do not exist (save the last two in F0 and with DeepByF1Rows, which write
 * the deep decreases by (29)-(31)), and the following ones are added:
 *
 * - in F0, F2, F3a, F2A and JZ, the binary starts \f$ s^+_t \f$, \f$
 *   s^-_t \f$ ("m_start_up_nuclear", "m_start_dn_nuclear") and ends \f$
 *   f^+_{t+1} \f$, \f$ f^-_{t+1} \f$ ("m_end_up_nuclear",
 *   "m_end_dn_nuclear") of the upward and downward modulations, \f$
 *   f^\pm_{t+1} \f$ being 1 if the last step of a modulation is at \f$ t
 *   \f$ (in F3a only \f$ f^\pm_T \f$, the others being projected out);
 *   with the bit ContStartEnd all of them but \f$ f^\pm_T \f$ are in \f$
 *   [ 0 , 1 ] \f$, since (34)-(36) make them integer at every point with
 *   the steps integer, which does not change the optimum but may change
 *   the behavior of a Solver;
 *
 * - in F2A, the flow \f$ y_a \geq 0 \f$ on each arc \f$ a \f$ of the
 *   automaton of the modulations ("mod_automaton_nuclear") [see
 *   generate_abstract_constraints()];
 *
 * - in F2, F3a, F4 and F2A, the move \f$ \sigma_t \f$ of a stable instant
 *   ("stable_move_nuclear"), the last upward and downward steps \f$
 *   \xi^\pm_t \geq 0 \f$ ("last_step_up_nuclear", "last_step_dn_nuclear")
 *   and, for \f$ t \geq t_0 \f$, the output at a start-up \f$ \pi^{su}_t
 *   \f$ and before a shut-down \f$ \pi^{sd}_t \f$
 *   ("start_up_power_nuclear", "shut_down_power_nuclear"), and, at the
 *   instants \f$ t \in \mathcal{S} \f$ in which a downward step may be a
 *   deep decrease, the binary \f$ g^h_t \f$, the \f$ \phi^d_t , \phi^n_t ,
 *   g^d_t , g^s_t \in [ 0 , 1 ] \f$, which (43) makes integer with it and
 *   with \f$ \delta_t \f$ (where a modulation counted once has had its
 *   deep decrease, \f$ h_t = 1 \f$ in (69), every point of (43)-(45) is a
 *   move of the step), and the continuous \f$ \xi^d_t \f$, \f$
 *   \xi^h_t \f$, \f$ \xi^s_t \f$ of the split of the
 *   downward cases (groups "full_deep_nuclear", "full_not_deep_nuclear",
 *   "last_deep_nuclear", "last_high_nuclear", "last_small_nuclear",
 *   "last_deep_step_nuclear", "last_high_step_nuclear" and
 *   "last_small_step_nuclear", one entry per instant of \f$ \mathcal{S}
 *   \f$);
 *
 * - in F4, a binary \f$ z_r \f$ ("run_nuclear") for each modulation \f$ r
 *   \f$ that may happen, i.e., each direction, first step \f$ a_r \f$ not
 *   before the first instant in which a step is not forbidden by the initial
 *   state, and number of steps \f$ k_r \leq L^M \f$ with \f$ e_r = a_r +
 *   k_r - 1 \leq T - 1 \f$, plus, for \f$ e_r = T - 1 \f$ and \f$ k_r
 *   \leq L^M - 1 \f$, the same modulation cut by the horizon;
 *
 * - with the bit BandConfig and the bands, the binary configurations \f$
 *   x^{\mu k}_t \f$ ("band_config_nuclear", in position \f$ ( 3 \mu + k )
 *   T + t \f$, \f$ \mu = 0 \f$ a stable instant or a start-up, 1 an upward
 *   step and 2 a downward one, \f$ k = 0 , 1 , 2 \f$ the band of the
 *   output), which is 1 if the unit is on at \f$ t \f$ in the mode \f$
 *   \mu \f$ with the output in the band \f$ k \f$, the changes of band at
 *   a last step \f$ y^{k\uparrow}_t \geq 0 \f$ from the band \f$ k = 0 , 1
 *   \f$ upwards ("band_up_nuclear", in position \f$ k T + t \f$) and \f$
 *   y^{k\downarrow}_t \geq 0 \f$ from the band \f$ k = 1 , 2 \f$
 *   downwards ("band_dn_nuclear", in position \f$ ( k - 1 ) T + t \f$),
 *   and, for \f$ t \geq t_0 \f$, the band of a start-up \f$ v^k_t \geq 0
 *   \f$ and of a shut-down \f$ w^k_t \geq 0 \f$ ("band_start_up_nuclear",
 *   "band_shut_down_nuclear", in position \f$ k ( T - t_0 ) + t - t_0
 *   \f$), which are integer at every integer point;
 *
 * - in F5, F6 and F7, a binary \f$ y_a \f$ ("arc_nuclear") for each arc
 *   \f$ a \f$ of the label graph [see generate_abstract_constraints()] and,
 *   in F5 and F6, the landing output \f$ p^a \geq 0 \f$ of each arc into
 *   an on-node ("arc_power_nuclear") and the departure output \f$ q^a \geq
 *   0 \f$ of each arc out of an on-node but the source
 *   ("arc_departure_nuclear"). These formulations throw std::logic_error if
 *   the unit has the design variable, and F7 if its graph exceeds its limits
 *   (it is meant for small instances);
 *
 * - with the bit RunRules, for each copy \f$ c \f$ of the rules [see
 *   generate_abstract_constraints()] and each instant \f$ t \f$ from the
 *   first instant on to the last one of its runs, the steps \f$ m^{c\pm}_t
 *   \f$, the starts \f$ s^{c\pm}_t \f$ and the ends \f$ f^{c\pm}_{t+1}
 *   \f$ in \f$ [ 0 , 1 ] \f$ ("cp_m_up_nuclear", "cp_m_dn_nuclear",
 *   "cp_s_up_nuclear", "cp_s_dn_nuclear", "cp_f_up_nuclear",
 *   "cp_f_dn_nuclear"), the move of a stable instant \f$ \sigma^c_t \f$
 *   ("cp_stable_move_nuclear"), the last steps \f$ \xi^{c\pm}_t \geq 0
 *   \f$ ("cp_last_up_nuclear", "cp_last_dn_nuclear") and the output at a
 *   start-up and before a shut-down of the runs of the copy, \f$
 *   \pi^{c,su}_t \f$, \f$ \pi^{c,sd}_t \geq 0 \f$
 *   ("cp_start_up_power_nuclear", "cp_shut_down_power_nuclear"), all in
 *   the order of the copies and, within a copy, of the instants (the steps
 *   are 0 where those of the unit are fixed to 0, since they sum to them).
 *   They need not be integer:
 *   with the arcs of the thermal part integer, only the copies of the runs
 *   of the schedule are nonzero, and they equal the variables of the
 *   unit. */

 void generate_abstract_variables( Configuration *stvv = nullptr ) override;

/*--------------------------------------------------------------------------*/
/// generate the static constraints of the NuclearUnitBlock
/** Besides those of ThermalUnitBlock (which depend on the formulation, see
 * ThermalUnitBlock::generate_abstract_constraints(), and are kept as they
 * are), this method generates the rows of the operating rules, in the
 * notation of the class comment; the name of the group of each row is given
 * in parentheses. The rows that are always there come first. For
 * \f$ t \in \mathcal{T} \f$ the two modulation ramps (groups
 * "Modulation_RampUp_Constraints_Nuclear" and
 * "Modulation_RampDown_Constraints_Nuclear") are
 * \f{align*}{
 *   p^{ac}_t - p^{ac}_{t-1} & \leq \Delta^{M+}_t u_{t-1}
 *     + ( \Delta^+_t - \Delta^{M+}_t ) m_t + P^{su}_t v_t , \tag{1} \\
 *   p^{ac}_{t-1} - p^{ac}_t & \leq \Delta^{M-}_t u_t
 *     + ( \Delta^-_t - \Delta^{M-}_t ) m_t + P^{sd}_t w_t , \tag{2}
 * \f}
 * which are replaced, when the direction of the modulation matters (i.e.,
 * when the variables \f$ d_t \f$ exist), by
 * \f{align*}{
 *   p^{ac}_t - p^{ac}_{t-1} & \leq \Delta^{M+}_t ( u_{t-1} - m_t )
 *     + \Delta^+_t ( m_t - d_t ) + P^{su}_t v_t , \tag{3} \\
 *   p^{ac}_{t-1} - p^{ac}_t & \leq \Delta^{M-}_t ( u_t - m_t )
 *     + \Delta^-_t d_t + P^{sd}_t w_t , \tag{4}
 * \f}
 * so that an upward step cannot decrease the output and a downward one
 * cannot increase it. At \f$ t = 0 \f$ the constants \f$ p_{-1} \f$
 * and \f$ u_{-1} \f$ are moved to the right-hand side, and the terms in
 * \f$ v_t \f$ and \f$ w_t \f$ are absent for \f$ t < t_0 \f$. For an on
 * unit that does not start up at \f$ t \f$ these rows give the window
 * \f$ [ - \Delta^{M-}_t , \Delta^{M+}_t ] \f$ of a stable instant and the
 * windows \f$ [ 0 , \Delta^+_t ] \f$ and \f$ [ - \Delta^-_t , 0 ] \f$ of an
 * upward and of a downward step (\f$ [ - \Delta^-_t , \Delta^+_t ] \f$ with
 * (1), (2)), while at a start-up they bound \f$ p^{ac}_t \f$ by
 * \f$ P^{su}_t \f$ and at a shut-down \f$ p^{ac}_{t-1} \f$ by
 * \f$ P^{sd}_t \f$, together with the rows of ThermalUnitBlock. In
 * particular a shut-down at 0 requires \f$ p_{-1} \leq P^{sd}_0 \f$ by (4)
 * (or (2)), the ramps being mandatory here, so that the formulations of
 * ThermalUnitBlock, which differ on this point only without DeltaRampDown,
 * and the dynamic programming Solver agree on it. Then, for
 * \f$ t = t_0 , \ldots , T - 1 \f$,
 * \f[
 *   m_t \leq u_t \tag{5}
 * \f]
 * ("NoDownModulation_Nuclear"), the unit modulating only when it is on, and
 * \f[
 *   m_t + v_t \leq 1 \tag{6}
 * \f]
 * ("NoStartUpModulation_Nuclear"), a start-up not being a modulation step;
 * for \f$ t < t_0 \f$ either \f$ u_t = 1 \f$, and (5) is void, or
 * \f$ u_t = m_t = 0 \f$, and \f$ v_t \f$ does not exist. If \f$ L^M = 1 \f$
 * the stability is the window
 * \f[
 *   \sum_{ h = \max\{ 0 , t - \tau^M + 1 \} }^{ t } m_h \leq 1 \tag{7}
 * \f]
 * ("ModulationConst_Nuclear"), written for \f$ t > \max\{ \tau^M -
 * \tau^M_0 , 0 \} \f$ (\f$ t > \max\{ \tau^M - \tau^M_0 , t_0 \} \f$ if the
 * unit is off before the horizon), the rows of the earlier instants being
 * implied by the variables fixed to 0 [see generate_abstract_variables()].
 *
 * The other rows exist only when the data ask for them. When the direction
 * matters, for \f$ t \in \mathcal{T} \f$,
 * \f[
 *   d_t \leq m_t \tag{8}
 * \f]
 * ("DownModulationLink_Nuclear"). When \f$ L^M > 1 \f$, the window (7) is
 * replaced by the following rows. For \f$ t = 0 , \ldots , T - 2 \f$ the
 * direction stays the same along a modulation,
 * \f[
 *   d_{t+1} - d_t \leq 1 - m_t , \qquad
 *   d_t - d_{t+1} \leq 1 - m_{t+1} \tag{9}
 * \f]
 * ("ModulationSameDirection_Nuclear"); for \f$ t \in \mathcal{T} \f$ every
 * step but the last of a modulation moves the output by the full ramp
 * ("Modulation_FullRampUp_Nuclear", "Modulation_FullRampDown_Nuclear"),
 * \f{align*}{
 *   p^{ac}_t - p^{ac}_{t-1} & \geq \Delta^+_t \hat m_{t+1}
 *     - M_t ( 1 - m_t + d_t ) , \tag{10} \\
 *   p^{ac}_{t-1} - p^{ac}_t & \geq \Delta^-_t \hat m_{t+1}
 *     - M'_t ( 1 - d_t ) , \tag{11}
 * \f}
 * where \f$ M_t = \Delta^+_t + \max\{ \Delta^-_t , P^{sd}_t \} \f$ and
 * \f$ M'_t = \Delta^-_t + \max\{ \Delta^+_t , P^{su}_t \} \f$ (the rows
 * (3), (4) bound the decrease of the output by \f$ \max\{ \Delta^-_t ,
 * P^{sd}_t \} \f$ and its increase by \f$ \max\{ \Delta^+_t , P^{su}_t \}
 * \f$), \f$ \hat m_{t+1} = m_{t+1} \f$ for \f$ t < T - 1 \f$, and at the
 * last instant \f$ \hat m_T = m_{T-1} - e_{T-1} \f$ if the output is
 * banded and \f$ \hat m_T = 0 \f$ otherwise (see (22) below). With the bit
 * TightRamp the two rows use one coefficient per case instead of a single
 * big-M,
 * \f{align*}{
 *   p^{ac}_t - p^{ac}_{t-1} & \geq \Delta^+_t \hat m_{t+1}
 *     - M^{1}_t ( 1 - m_t ) - M^{2}_t d_t - P^{sd}_t w_t , \tag{12} \\
 *   p^{ac}_{t-1} - p^{ac}_t & \geq \Delta^-_t \hat m_{t+1}
 *     - M^{3}_t ( 1 - d_t ) - M^{4}_t ( m_t - d_t ) - P^{su}_t v_t , \tag{13}
 * \f}
 * with \f$ M^{1}_t = \Delta^+_t + \Delta^{M-}_t \f$,
 * \f$ M^{2}_t = \Delta^+_t + \Delta^-_t \f$,
 * \f$ M^{3}_t = \Delta^-_t + \Delta^{M+}_t \f$ and
 * \f$ M^{4}_t = ( \Delta^+_t - \Delta^{M+}_t )^+ \f$ (a stable instant moves
 * the output down by at most the stability ramp, a downward step by the full
 * ramp, and only a shut-down brings it to 0 from as high as \f$ P^{sd}_t \f$);
 * the terms in \f$ w_t \f$ and \f$ v_t \f$ are there for \f$ t \geq t_0 \f$
 * only. Rows (12) and (13) describe the same integer points as (10), (11),
 * as one checks case by case (a stable instant, a continuing and a last step
 * in each direction, a start-up and a shut-down): in each case the row is the
 * full ramp where (10), (11) are, and otherwise its right-hand side is not
 * above the least change of the output that (3), (4) allow, and hence the
 * row is void. If the
 * variables \f$ s^M_t \f$ exist, they are linked to the starts by
 * \f[
 *   s^M_t \geq m_t - m_{t-1} \tag{14}
 * \f]
 * ("ModulationStartLink_Nuclear") for \f$ t \in \mathcal{T} \f$, with
 * \f$ m_{-1} = 0 \f$, the unit not being in the middle of a modulation at
 * the beginning of the horizon. The stability after a modulation is
 * \f[
 *   \sum_{ h = 2 }^{ K_t } m_{t+h} + ( K_t - 1 ) ( m_t - m_{t+1} )
 *   \leq K_t - 1 , \qquad K_t = \min\{ \tau^M - 1 , T - 1 - t \} ,
 *   \tag{15}
 * \f]
 * ("ModulationStability_Nuclear"), written for the \f$ t \f$ with
 * \f$ t + 2 < T \f$ and \f$ K_t \geq 2 \f$ (the other ones being void): a
 * modulation ending at \f$ t \f$ forbids the steps at \f$ t + 2 , \ldots ,
 * t + K_t \f$, the step at \f$ t + 1 \f$ being excluded by the end itself.
 * With the bit TightRules (and \f$ s^M_t \f$) two families on the starts are
 * added, which have a stronger continuous relaxation:
 * \f{align*}{
 *   \sum_{ h = t }^{ t + K - 1 } s^M_h & \leq 1 , \qquad
 *     K = \min\{ \tau^M , T - t \} \geq 2 , \tag{16} \\
 *   m_t - m_{t+1} + \sum_{ h = t + 1 }^{ t + K' } s^M_h & \leq 1 , \qquad
 *     K' = \min\{ \tau^M - 1 , T - 1 - t \} \geq 1 , \tag{17}
 * \f}
 * for \f$ t = 0 , \ldots , T - 2 \f$ ("ModulationStartsApart_Nuclear",
 * "ModulationEndStarts_Nuclear"), i.e., two starts are at least
 * \f$ \tau^M \f$ instants apart, and a modulation ending at \f$ t \f$
 * forbids the starts up to \f$ t + \tau^M - 1 \f$. The rows (16) do not
 * imply (15), since after a modulation of \f$ k \f$ instants the next
 * start comes at least \f$ k + \tau^M - 1 \f$ instants after the previous
 * one, while (17) with (14) does at the integer points (a step at
 * \f$ t + h \f$, \f$ 2 \leq h \leq K_t \f$, after an end at \f$ t \f$
 * needs a start between \f$ t + 2 \f$ and \f$ t + h \f$); (15) is kept
 * all the same, the rows (16), (17) only strengthening the relaxation. The
 * longest modulation is
 * \f[
 *   \sum_{ h = t }^{ t + L^M } m_h \leq L^M \tag{18}
 * \f]
 * ("ModulationMaxLength_Nuclear") for \f$ t = 0 , \ldots , T - 1 - L^M \f$,
 * plus, with the bit TightRules, the condition that each step belongs to a
 * modulation started in the last \f$ L^M \f$ instants,
 * \f[
 *   m_t \leq \sum_{ h = \max\{ 0 , t - L^M + 1 \} }^{ t } s^M_h \tag{19}
 * \f]
 * ("ModulationStepStarted_Nuclear") for \f$ t \in \mathcal{T} \f$. With the
 * bit TightCuts (and TightRules) the rows (16), (17) and (19) are not
 * written, but separated by generate_dynamic_constraints() when they are
 * violated, each at most once.
 *
 * If the output is banded, with \f$ P^b_1 < P^b_2 \f$ the two PowerBands
 * and \f$ P^{mn}_t \f$, \f$ P^{mx}_t \f$ the operational bounds of
 * ThermalUnitBlock, for \f$ t \in \mathcal{T} \f$ every on instant has one
 * band ("BandChoice_Nuclear"), and the output is in it ("BandPower_Nuclear"):
 * \f{align*}{
 *   & b^1_t + b^2_t + b^3_t = u_t , \tag{20} \\
 *   & P^{mn}_t b^1_t + P^b_1 b^2_t + P^b_2 b^3_t \leq p^{ac}_t
 *     \leq P^b_1 b^1_t + P^b_2 b^2_t + P^{mx}_t b^3_t ; \tag{21}
 * \f}
 * since the band changes only at the last step of a modulation (see (23)
 * below), the steps that precede it keep the output in the band of origin,
 * which fixes the length of the modulation as described for "PowerBands"
 * in deserialize().
 * The variables \f$ e_t \f$ are defined by ("ModulationEnd_Nuclear")
 * \f[
 *   e_t \leq m_t \; ( t \in \mathcal{T} ) , \quad
 *   e_t \leq 1 - m_{t+1} , \;\; e_t \geq m_t - m_{t+1} \; ( t < T - 1 ) ,
 *   \quad \sum_{ h = \max\{ 0 , T - L^M \} }^{ T - 1 } m_h - e_{T-1} \leq
 *   L^M - 1 . \tag{22}
 * \f]
 * Here \f$ e_t \f$ is the last step of a modulation, i.e.,
 * \f$ e_t = m_t ( 1 - m_{t+1} ) \f$ inside the horizon, while at the
 * last instant a modulation either ends (\f$ e_{T-1} = 1 \f$) and lands in
 * its band, or is cut by the horizon (\f$ e_{T-1} = 0 \f$), in which case it
 * keeps the output in the band of origin, its step at \f$ T - 1 \f$ is a
 * full ramp by
 * (10), (11) with \f$ \hat m_T = m_{T-1} - e_{T-1} \f$, and it may have only
 * \f$ L^M - 1 \f$ steps within the horizon, since it still owes its last
 * one; for \f$ L^M = 1 \f$ the last row says that a single-step modulation
 * always ends. For \f$ t = 1 , \ldots , T - 1 \f$ the band does not change
 * unless a modulation ends or the unit restarts ("BandKeep_Nuclear"), it
 * does change when a modulation ends, and only to an adjacent band
 * ("BandMove_Nuclear"), in the direction of the modulation, and no
 * modulation starts upwards from the highest band nor downwards from the
 * lowest one:
 * \f{align*}{
 *   & b^k_t - b^k_{t-1} \leq e_t + 1 - u_{t-1} , \quad
 *     b^k_{t-1} - b^k_t \leq e_t + 1 - u_t ,
 *     \qquad k = 1 , 2 , 3 , \tag{23} \\
 *   & b^k_t + b^k_{t-1} + e_t \leq 2 \;\; ( k = 1 , 2 , 3 ) , \quad
 *     b^1_t + b^3_{t-1} \leq 1 , \quad b^3_t + b^1_{t-1} \leq 1 ,
 *     \tag{24} \\
 *   & b^k_t + b^{k+1}_{t-1} \leq 1 + d_t , \quad
 *     b^{k+1}_t + b^k_{t-1} \leq 2 - d_t , \qquad k = 1 , 2 , \tag{25} \\
 *   & m_t - d_t + b^3_{t-1} \leq 1 , \quad d_t + b^1_{t-1} \leq 1 .
 *     \tag{26}
 * \f}
 * The rows (25) matter where the output lands on a breakpoint that both
 * bands contain. Within the horizon the rows (26) are implied by the others
 * at the integer points, since a modulation that leaves the extreme band
 * outwards could never land; they exclude the modulations that the horizon
 * cuts, which need not land, and which would otherwise move outwards from
 * the extreme band within it. At \f$ t = 0 \f$, if the unit is on before the
 * horizon, the rows (23)-(26) are written with \f$ u_{-1} = 1 \f$ and the
 * constant \f$ b^k_{-1} \f$ equal to 1 for the band \f$ k_0 \f$ of
 * \f$ p_{-1} \f$ and to 0 for the other two, \f$ k_0 \f$ being the
 * lowest band that contains \f$ p_{-1} \f$ (\f$ k_0 = 1 \f$ if
 * \f$ p_{-1} \leq P^b_1 \f$, \f$ k_0 = 2 \f$ if \f$ P^b_1 <
 * p_{-1} \leq P^b_2 \f$, \f$ k_0 = 3 \f$ otherwise), the rows that the
 * constants make void being dropped; if it is off, there is no row at
 * \f$ t = 0 \f$, the band of a start-up being free. Since \f$ k_0 \f$ is
 * the lowest band, an initial power equal to \f$ P^b_1 \f$ is in the low
 * band: at \f$ t = 0 \f$ the unit can neither start a downward modulation
 * nor raise its output above \f$ P^b_1 \f$ by a stable step, which a unit
 * at the same output labeled in the intermediate band at a later instant
 * could (and likewise at \f$ P^b_2 \f$); the dynamic programming Solver
 * labels the initial power in the same way.
 *
 * If \f$ \tau^v \geq 2 \f$, a unit that starts up at \f$ t \f$ cannot
 * perform a step before \f$ t + \tau^v \f$ ("StartUpStability_Nuclear"):
 * for \f$ t = t_0 , \ldots , T - 1 \f$ and \f$ h_t = \min\{ t + \tau^v , T
 * \} \f$,
 * \f[
 *   \sum_{ h = t }^{ h_t - 1 } m_h \leq ( h_t - t ) ( 1 - v_t ) , \tag{27}
 * \f]
 * replaced, with the bit TightRules, by the \f$ h_t - t - 1 \f$ rows
 * \f$ m_h + v_t \leq 1 \f$, \f$ h = t + 1 , \ldots , h_t - 1 \f$ (the term
 * \f$ h = t \f$ of (27) is there for uniformity, (6) already excluding a
 * step at the start-up instant). With the bit F1Strong, (27) is replaced by
 * the turn-on row (39) of each \f$ t \geq t_0 \f$ ("StartUpTurnOn_Nuclear"),
 * which with (39') describes the stability exactly with the turn-on and
 * turn-off rows of the commitment, \f$ T \f$ rows in place of up to
 * \f$ T ( \tau^v - 1 ) \f$, and (14) gets \f$ s^M_t \leq m_t \f$ and
 * \f$ s^M_t \leq 1 - m_{t-1} \f$, a start being a step that does not follow
 * one; the default F1 has neither.
 *
 * For each day \f$ \mathcal{D} \f$ (see "DayLength" in deserialize()), the
 * daily limits ("ModulationsPerDay_Nuclear", "StartUpsPerDay_Nuclear",
 * "DeepDecreasesPerDay_Nuclear") are, when the corresponding number is
 * given,
 * \f[
 *   \sum_{ t \in \mathcal{D} } m_t \leq N^M \; \text{ if } L^M = 1 , \quad
 *   \sum_{ t \in \mathcal{D} } s^M_t \leq N^M \; \text{ if } L^M > 1 ,
 *   \quad \sum_{ t \in \mathcal{D} , \, t \geq t_0 } v_t \leq N^{su} ,
 *   \quad \sum_{ t \in \mathcal{D} } \delta_t \leq N^{dd} , \tag{28}
 * \f]
 * the row of the start-ups being absent in a day that ends before
 * \f$ t_0 \f$. For each week \f$ \mathcal{W} \f$ (see "WeekLength" in
 * deserialize()), if \f$ N^{sw} \f$ is given ("StartUpsPerWeek_Nuclear"),
 * \f[
 *   \sum_{ t \in \mathcal{W} , \, t \geq t_0 } v_t \leq N^{sw} ,
 *   \tag{28'}
 * \f]
 * absent in a week that ends before \f$ t_0 \f$; it is written in every
 * formulation of the rules but F6 and F7, whose labels count the start-ups
 * of the week. If DownModulationStartCost is given, the starts of the
 * downward modulations are ("DownModulationStart_Nuclear")
 * \f[
 *   s^-_t \geq d_t - d_{t-1} , \quad s^-_t \leq d_t , \quad
 *   s^-_t \leq 1 - m_{t-1} , \quad
 *   d_t \leq \sum_{ h = t - L^M + 1 }^t s^-_h , \quad
 *   s^-_t \leq s^M_t , \tag{14'}
 * \f]
 * with \f$ d_{-1} = m_{-1} = 0 \f$ and \f$ s^-_h = 0 \f$ for \f$ h < 0
 * \f$, the last row where \f$ s^M_t \f$ exists: since \f$ \tau^M \geq 2
 * \f$, a maximal sequence of consecutive downward steps is one modulation,
 * and a step at \f$ t - 1 \f$ in either direction excludes a start at
 * \f$ t \f$ (the third row dominates \f$ s^-_t \leq 1 - d_{t-1} \f$),
 * hence \f$ s^-_t = d_t ( 1 - d_{t-1} ) \f$ is the start whatever the
 * sign of its cost, and a downward step belongs to a downward modulation
 * started in the last \f$ L^M \f$ instants. With \f$ L^M = 1 \f$ every
 * downward step is a modulation, and the rows are \f$ s^-_t = d_t \f$, the
 * same at the integer points and stronger in the continuous relaxation.
 *
 * If the deep decreases exist, for \f$ t = t^\delta , \ldots , T - 1 \f$,
 * where \f$ t^\delta = 0 \f$ if the unit is on before the horizon and
 * \f$ t^\delta = 1 \f$ otherwise (the instants with an on predecessor),
 * \f{align*}{
 *   p^{ac}_t & \geq \tilde p_t ( 1 - \delta''_t ) , \tag{29} \\
 *   p^{ac}_{t-1} - p^{ac}_t & \leq \tilde\Delta_t + G_t \delta'_t ,
 *     \qquad G_t = ( \max\{ \Delta^-_t , P^{sd}_t \} - \tilde\Delta_t )^+ ,
 *     \tag{30} \\
 *   \delta_t & \geq \delta'_t + \delta''_t + u_t - 2 \tag{31}
 * \f}
 * ("DeepLow_Nuclear", "DeepDrop_Nuclear", "DeepLink_Nuclear"), the decrease
 * of the output being at most \f$ \max\{ \Delta^-_t , P^{sd}_t \} \f$ by
 * (4). Hence \f$ \delta''_t = 1 \f$ whenever \f$ p^{ac}_t < \tilde p_t \f$,
 * \f$ \delta'_t = 1 \f$ whenever \f$ p^{ac}_{t-1} - p^{ac}_t >
 * \tilde\Delta_t \f$, and \f$ \delta_t = 1 \f$ whenever both hold and the
 * unit is on at \f$ t \f$ (a shut-down is not a deep decrease), while at
 * the boundary the rows leave the indicators free, which is the closure of
 * the deep decreases [see "DeepDecreaseThreshold" in deserialize()]: a
 * decrease exactly equal to the gradient, or to an output exactly equal to
 * the threshold, may be counted or not (with "DeepDecreaseCount" 0,
 * \f$ \delta_t \f$, which costs and is counted, is 0 there in an optimal
 * solution when its cost is positive; in general, the MILP and the dynamic
 * programming Solver both optimize over the closure). With the bit
 * TightRules (29) is replaced by
 * \f$ p^{ac}_t \geq \tilde p_t u_t - ( \tilde p_t - P^{mn}_t )^+
 * \delta''_t \f$, with the operational \f$ P^{mn}_t \f$, which an on unit
 * satisfies with \f$ \delta''_t = 1 \f$ as the default (29) does (also at
 * an instant with \f$ \chi_t = 0 \f$) and an off unit with any
 * \f$ \delta''_t \f$, and the rows
 * \f[
 *   \delta_t \leq d_t \tag{32}
 * \f]
 * ("DeepDownLink_Nuclear") are added at the instants \f$ t \geq t^\delta \f$
 * with \f$ \tilde\Delta_t \geq \Delta^{M-}_t \f$, where a deep decrease is
 * larger than what a stable instant allows, hence it is a downward step.
 *
 * If a deep decrease is counted once per downward modulation [see
 * deep_once()], \f$ \delta_t \f$ is the counted one, and the row (31)
 * gets \f$ + h_t \f$ on its left-hand side, so that the instant need not
 * count where the modulation has had its deep decrease; \f$ h_0 \leq 0 \f$
 * and, for \f$ t \geq 1 \f$ ("DeepOnce_Nuclear"),
 * \f[
 *   h_t \leq d_t , \quad h_t \leq d_{t-1} , \quad
 *   h_t \leq h_{t-1} + \delta_{t-1} , \quad
 *   h_t \leq \sum_{ k = t - L^M + 1 }^{ t - 1 } \delta_k , \tag{68}
 * \f]
 * i.e., the modulation in progress is downward at \f$ t \f$ and at \f$ t
 * - 1 \f$, which is then a step of the same modulation (the stability
 * forbids a step right after the end of one), and it has had its deep
 * decrease before \f$ t - 1 \f$ or at \f$ t - 1 \f$, hence in the last
 * \f$ L^M - 1 \f$ instants, since it has at most \f$ L^M \f$ steps and
 * contains \f$ t \f$. Without the last row the continuous relaxation may
 * carry the deep decrease of a modulation into the next one (e.g., a
 * modulation that ends at \f$ t \f$ and one that starts there, each with
 * half the weight); the last row is written for \f$ t \geq L^M \f$ (before,
 * the third one implies it), and with \f$ L^M = 2 \f$ it is \f$ h_t \leq
 * \delta_{t-1} \f$, which makes the third one redundant, and that is then
 * not written for \f$ t \geq 2 \f$. Where the starts \f$ s^-_t \f$ of the
 * downward modulations exist (in F1 if DownModulationStartCost is given,
 * and in F0, F2, F3a, F4, F2A and JZ), the first two rows are the single
 * \f$ h_t \leq d_t - s^-_t \f$, which implies both (by (14') or (34)) and
 * says that a modulation that has had its deep decrease did not start at
 * \f$ t \f$. Conversely, for \f$ t \geq 1 \f$ (in the same group)
 * \f[
 *   h_t \geq h_{t-1} + d_t - 1 , \quad
 *   h_t \geq \delta_{t-1} + d_{t-1} + d_t - 2 , \quad
 *   \delta_t + h_t \leq 1 , \tag{68'}
 * \f]
 * i.e., a modulation that continues at \f$ t \f$ and has had its deep
 * decrease does not count another one, so that \f$ h_t \f$ is the deep
 * decrease done and \f$ \delta_t \f$ the one counted whatever the sign of
 * its cost. In F2, F3a, F4 and F2A, whose split makes every deep decrease
 * a downward step (\f$ \delta_t \leq d_t \f$) and where the ends are
 * \f$ f^-_t = d_{t-1} - d_t + s^-_t \f$ (by the flow (34), by their
 * projection in F3a, by the runs in F4), with \f$ f^-_t + d_t \leq 1 \f$
 * by (36) (in F4 by the occupation of \f$ t \f$), these are the rows
 * \f[
 *   h_t \geq h_{t-1} + \delta_{t-1} - f^-_t , \quad
 *   \delta_t + h_t \leq d_t ,
 * \f]
 * valid since a modulation that has had its deep decrease and does not end
 * at \f$ t - 1 \f$ continues at \f$ t \f$, and not weaker: by (36) (in
 * F4 by the occupation of \f$ t \f$) \f$ s^-_t + d_{t-1} \leq 1 \f$,
 * whence the first implies the two rows
 * on \f$ h_t \f$ above, and the second implies \f$ \delta_t + h_t \leq 1
 * \f$. They replace (68') there, save with TightCuts, which separates
 * (36), and with DeepByF1Rows.
 *
 * With the rows (29)-(31), \f$ \delta_t \f$ is also bounded from above by
 * the conditions it stands for, at least at their boundary, for
 * \f$ t \geq t^\delta \f$ ("DeepBound_Nuclear")
 * \f[
 *   \delta_t \leq \kappa_t \delta'_t , \quad \delta_t \leq \delta''_t ,
 *   \quad p^{ac}_t \leq \tilde p_t \delta''_t + P^{mx}_t ( 1 - \delta''_t
 *   ) , \quad p^{ac}_{t-1} - p^{ac}_t \geq \tilde\Delta_t \delta'_t -
 *   M_t ( 1 - \delta'_t ) , \quad \delta_t + m_t - d_t + v_t \leq u_t ,
 *   \tag{70}
 * \f]
 * where \f$ M_t = \min\{ P^{mx}_t , \max\{ \Delta^+_t , P^{su}_t \} \}
 * \f$ bounds the increase of the output by (3) and (1), and \f$ \kappa_t =
 * 1 \f$ if \f$ \tilde\Delta_t < \Delta^-_t \f$ and 0 otherwise: where the
 * ramp down does not exceed the gradient no step of an on unit is strictly
 * deep, the closure of the deep decreases is empty [see deserialize()],
 * and the boundary of the rows (29)-(31) would let a step of exactly the
 * gradient be a deep decrease. The last row says that a deep decrease is
 * a move of an instant that stays on and is not an upward step (the term
 * \f$ v_t \f$ is absent for \f$ t < t_0 \f$), which the gradient does not
 * say when it is 0: a start-up, or an upward step, may leave the output
 * unchanged. For the same reason \f$ \delta_t \leq d_t \f$ where
 * \f$ \min\{ \Delta^-_t , \Delta^{M-}_t \} \leq \tilde\Delta_t \f$ (a
 * stable instant is not a deep decrease there), unless (32) is written
 * (elsewhere the row is \f$ \delta_t \leq d_t + 1 \f$, so that a change of
 * the ramps only changes its right-hand side). In the split of the
 * downward cases of F2, F3a, F4 and F2A the row
 * \f$ \delta_t = \phi^d_t + g^d_t \f$ of (43) becomes \f$ \phi^d_t + g^d_t
 * - h_t \leq \delta_t \leq \phi^d_t + g^d_t \f$ (69), with the rows (68)
 * and (68'). Hence, \f$ \delta_t \f$ is the deep decrease of the move,
 * and every formulation of the rules is exact for costs of the rules of
 * any sign, whether a deep decrease is counted at every instant or once
 * per downward modulation.
 *
 * The rows above are the default formulation F1 of the operating rules,
 * F1T with the bits TightRules, TightRamp and TightCuts, which concern it
 * only, save TightCuts with F2, F3a, F3b and F2A [see TightCuts]. The other
 * formulations replace all of them but the rows (20), (21), (23)-(26) of
 * the bands and, in F0 and with the bit DeepByF1Rows, the rows (29)-(31)
 * of the deep decreases and their daily limit; the variables are
 * those of generate_abstract_variables(). Let \f$ m^+_t = m_t - d_t \f$ and
 * \f$ m^-_t = d_t \f$ be the upward and downward steps, \f$ \tilde u_t = u_t
 * - v_t \f$ (\f$ u_t \f$ for \f$ t < t_0 \f$) the indicator of an instant in
 * which the unit stays on, \f$ B = \tau^M - 1 \f$ the stability, \f$ \tau^+
 * \f$ the minimum up time and \f$ f^\pm_h \f$, \f$ h = 1 , \ldots , T \f$,
 * the end of a modulation whose last step is at \f$ h - 1 \f$, with \f$
 * m^\pm_{-1} = f^\pm_0 = 0 \f$ (the instants in which the initial state
 * forbids a step having \f$ m_t \f$ fixed to 0). The modulation-commitment
 * formulation F2 has, for \f$ t \in \mathcal{T} \f$ and each direction
 * \f$ \pm \f$, the flow of the starts and of the ends of the steps
 * ("ModulationFlow_Nuclear"), the starts and the ends within the steps
 * ("ModulationStartEnd_Nuclear"), the turn-off row of the stability, for
 * \f$ t \geq 1 \f$ ("ModulationTurnOff_Nuclear"), the longest modulation
 * ("ModulationLength_Nuclear", the second row for a modulation that the
 * horizon cuts) and the steps only within the instants
 * in which the unit stays on ("ModulationOn_Nuclear"):
 * \f{align*}{
 *   & m^\pm_t - m^\pm_{t-1} = s^\pm_t - f^\pm_t , \tag{34} \\
 *   & s^\pm_t \leq m^\pm_t , \quad f^\pm_{t+1} \leq m^\pm_t , \tag{35} \\
 *   & \sum_{ h = \max\{ 1 , t - B + 1 \} }^{ t } ( f^+_h + f^-_h ) + m_t
 *     \leq 1 , \tag{36} \\
 *   & m^\pm_t \leq \sum_{ h = \max\{ 0 , t - L^M + 1 \} }^{ t } s^\pm_h ,
 *     \quad m^\pm_{T-1} - f^\pm_T \leq
 *     \sum_{ h = \max\{ 0 , T - L^M + 1 \} }^{ T - 1 } s^\pm_h , \tag{37} \\
 *   & m_t \leq \tilde u_t , \quad d_t \leq m_t . \tag{38}
 * \f}
 * If \f$ \tau^v \geq 2 \f$, the stability after a start-up is, for
 * \f$ t \geq t_0 \f$ ("StartUpTurnOn_Nuclear"),
 * \f[
 *   \sum_{ h = \max\{ t_0 , t - \min\{ \tau^v , \tau^+ \} + 1 \} }^{ t }
 *   v_h + m_t \leq u_t \tag{39}
 * \f]
 * (the unit is on throughout the last \f$ \tau^+ \f$ instants after a
 * start-up), and, if \f$ \tau^v > \tau^+ \f$,
 * \f[
 *   m_t + \sum_{ k = j + 1 }^{ \min\{ t , j + \tau^+ \} } w_k \leq u_j ,
 *   \quad j = \max\{ t - \tau^v , -1 \} , \ldots , t - \tau^+ - 1
 *   \tag{39'}
 * \f]
 * (\f$ w_k = 0 \f$ for \f$ k < t_0 \f$): a step at \f$ t \f$ means the
 * unit on throughout \f$ [ t - \tau^v , t ] \f$, hence on at \f$ j \f$
 * with no shut-down after it, and otherwise the \f$ \tau^+ \f$ instants
 * after \f$ j \f$ hold at most one shut-down, which needs a start-up at
 * \f$ j \f$ at the latest, hence the unit on at \f$ j \f$. In the
 * cumulative start-ups and shut-downs (39') reads \f$ m_t \leq u_{-1} +
 * V_j - W_{\min\{ t , j + \tau^+ \}} \f$, the form of (39) extended to
 * the whole window of \f$ \tau^v \f$ instants, and with (39) and \f$ m_t
 * \leq \tilde u_t \f$ it describes the stability after a start-up
 * exactly with the turn-on and turn-off rows of the commitment, hence
 * implies the cliques \f$ m_t + \sum_{ h \in W } v_h \leq 1 \f$ on the
 * windows \f$ W \f$ of \f$ \tau^+ + \tau^- \f$ instants, which are not
 * written. F1 writes (39') as well ("StartUpStabilityBack_Nuclear"). With
 * the bit StartUpStabSingle the rows are instead
 * \f$ m_t + v_h \leq 1 \f$ for \f$ \max\{ t_0 , t - \tau^v + 1 \} \leq h < t
 * \f$, which (39) and (39') imply. The rows of (35) and (38) that other
 * rows imply are not written: \f$ s^\pm_t \leq m^\pm_t \f$ but in F3a (by (34)
 * and the end at \f$ t \f$), \f$ m_t \leq \tilde u_t \f$ where (39) is
 * written without StartUpStabSingle (its term \f$ h = t \f$), and
 * \f$ d_t \leq m_t \f$ in F0, F2, F2A and JZ (by (34) and (35), which keep
 * \f$ m^+_t \geq s^+_t \geq 0 \f$). The daily limits are those of (28) on
 * the starts
 * \f$ s^+_t + s^-_t \f$ and on the start-ups. The move is exact
 * ("ModulationMove_Nuclear"), each case having its own variable, whose
 * window bounds it ("ModulationCases_Nuclear"):
 * \f{align*}{
 *   & p^{ac}_t - p^{ac}_{t-1} = \sigma_t + \Delta^+_t ( m^+_t - f^+_{t+1} )
 *     + \xi^+_t - \Delta^-_t ( m^-_t - f^-_{t+1} ) - \xi^-_t + \pi^{su}_t -
 *     \pi^{sd}_t , \tag{40} \\
 *   & - \Delta^{M-}_t ( \tilde u_t - m_t ) \leq \sigma_t \leq
 *     \Delta^{M+}_t ( \tilde u_t - m_t ) , \quad
 *     \xi^\pm_t \leq \Delta^\pm_t f^\pm_{t+1} , \tag{41} \\
 *   & P^{mn}_t v_t \leq \pi^{su}_t \leq \min\{ P^{su}_t , P^{mx}_t \}
 *     v_t , \quad
 *     P^{mn}_{t-1} w_t \leq \pi^{sd}_t \leq \min\{ P^{sd}_t , P^{mx}_{t-1}
 *     \} w_t , \tag{42}
 * \f}
 * with \f$ P^{mn}_{-1} = P^{mx}_{-1} = p_{-1} \f$, the variables of the
 * start-up and of the shut-down being there for \f$ t \geq t_0 \f$ only.
 * When the deep
 * decreases exist, at the instants \f$ t \in \mathcal{S} \f$ with an on
 * predecessor and \f$ \tilde\Delta_t < \Delta^-_t \f$ a full downward step
 * is deep (\f$ \phi^d_t \f$) or not (\f$ \phi^n_t \f$), and a last one is
 * deep (\f$ g^d_t \f$), large with the output not below the threshold
 * (\f$ g^h_t \f$) or small (\f$ g^s_t \f$) ("DeepSplit_Nuclear",
 * "DeepStep_Nuclear"):
 * \f{align*}{
 *   & \phi^d_t + \phi^n_t = m^-_t - f^-_{t+1} , \quad
 *     g^d_t + g^h_t + g^s_t = f^-_{t+1} , \quad
 *     \delta_t = \phi^d_t + g^d_t , \tag{43} \\
 *   & \xi^-_t = \xi^d_t + \xi^h_t + \xi^s_t , \quad
 *     \xi^s_t \leq \tilde\Delta_t g^s_t , \quad
 *     \tilde\Delta_t g^x_t \leq \xi^x_t \leq \Delta^-_t g^x_t
 *     \;\; ( x = d , h ) , \tag{44}
 * \f}
 * while \f$ \delta_t = 0 \f$ at the other instants and the daily limit of
 * (28) holds on \f$ \delta_t \f$. The output after and before the move is
 * bounded by the cases of \f$ t \f$ ("ModulationAfter_Nuclear",
 * "ModulationBefore_Nuclear"):
 * \f{align*}{
 *   & \sum_k \max\{ \alpha_k , P^{mn}_{t-1} + a_k \} \kappa^k_t \leq
 *     p^{ac}_t \leq
 *     \sum_k \min\{ \beta_k , P^{mx}_{t-1} + b_k \} \kappa^k_t ,
 *     \tag{45} \\
 *   & \sum_k \max\{ P^{mn}_{t-1} , \alpha_k - b_k \} \kappa^k_t \leq
 *     p^{ac}_{t-1} \leq
 *     \sum_k \min\{ P^{mx}_{t-1} , \beta_k - a_k \} \kappa^k_t ,
 *     \tag{45'}
 * \f}
 * where \f$ \kappa^k_t \f$ is the indicator of the case \f$ k \f$ (the
 * stable instant \f$ \tilde u_t - m_t \f$, the full and the last steps of
 * (40) and (43), the start-up \f$ v_t \f$, the shut-down \f$ w_t \f$ and
 * the off case), \f$ [ \alpha_k , \beta_k ] \f$ the range of
 * \f$ p^{ac}_t \f$ in it and \f$ [ a_k , b_k ] \f$ the window of the
 * move: \f$ [ P^{mn}_t , P^{mx}_t ] \f$ but at a start-up, \f$ [ P^{mn}_t ,
 * \min\{ P^{su}_t , P^{mx}_t \} ] \f$ with \f$ p^{ac}_{t-1} = 0 \f$, and
 * at a deep decrease (\f$ \phi^d_t \f$, \f$ g^d_t \f$), \f$ [ P^{mn}_t ,
 * \min\{ \tilde p_t , P^{mx}_t \} ] \f$, and at a downward step that is
 * not one (\f$ \phi^n_t \f$, \f$ g^h_t \f$), \f$ [ \max\{ \tilde p_t ,
 * P^{mn}_t \} , P^{mx}_t ] \f$, the threshold taken on the side that
 * tightens each row; \f$ p^{ac}_t = 0 \f$ at the shut-down and off, with
 * \f$ [ P^{mn}_{t-1} , \min\{ P^{sd}_t , P^{mx}_{t-1} \} ] \f$ in place
 * of the sums of (45') at the
 * shut-down and \f$ p^{ac}_{t-1} = 0 \f$ off. In each case the pair
 * \f$ ( p^{ac}_{t-1} , p^{ac}_t ) \f$ ranges over a polygon whose edges
 * are normal to \f$ \pm e_1 \f$, \f$ \pm e_2 \f$ and \f$ \pm ( e_2 - e_1 )
 * \f$, so that its sum with the others, weighted by \f$ \kappa_t \f$, is
 * described by the six support functions: by the lemma of Balas, (40),
 * (41), (45) and (45') describe the convex hull of the disjunction of the
 * cases in \f$ ( p^{ac}_{t-1} , p^{ac}_t , \kappa_t ) \f$, but where a ramp
 * exceeds the span of the outputs, which would need the windows of (41)
 * tightened by the ranges, and where the range of a case is empty (e.g.,
 * that of \f$ \phi^n_t \f$ and \f$ g^h_t \f$ if \f$ \tilde p_t >
 * P^{mx}_t \f$), whose indicator the relaxation may then make positive;
 * (45) dominates the box \f$ P^{mn}_t u_t \leq p^{ac}_t \leq P^{su}_t v_t
 * + P^{mx}_t ( u_t - v_t ) \f$, and so it takes the place of its last
 * row. This needs \f$ \Delta^{M-}_t \leq
 * \tilde\Delta_t \f$, i.e., a stable instant is never a deep decrease, and
 * std::logic_error is thrown otherwise. With the bands, the end of a
 * modulation is \f$ e_t = f^+_{t+1} + f^-_{t+1} \f$
 * ("ModulationEndDef_Nuclear"), and the rows (20), (21), (23), (24), (26)
 * follow, with (25) by the direction of the last step
 * ("BandDirection_Nuclear")
 * \f[
 *   b^k_t + b^{k+1}_{t-1} \leq 1 + f^-_{t+1} , \quad
 *   b^{k+1}_t + b^k_{t-1} \leq 1 + f^+_{t+1} , \qquad k = 1 , 2 ,
 * \f]
 * which imply (25), since \f$ f^-_{t+1} \leq d_t \f$ and \f$ f^+_{t+1}
 * \leq m_t - d_t \f$, the band moving down only at a last downward step
 * and up only at a last upward one.
 * F3a is F2 with \f$ f^\pm_h = m^\pm_{h-1} - m^\pm_h + s^\pm_h \f$ for
 * \f$ h < T \f$, which makes (34) an identity and turns (35) into
 * \f$ s^\pm_t \leq m^\pm_t \f$, \f$ m^\pm_{t-1} - m^\pm_t + s^\pm_t \geq 0
 * \f$ and \f$ f^\pm_T \leq m^\pm_{T-1} \f$. F0 has the rows (34)-(39) and
 * the daily limits of F2, the deep decreases by (29)-(31), and the move
 * linear in the indicators of the states ("ModulationMoveSource_Nuclear")
 * \f{align*}{
 *   p^{ac}_t - p^{ac}_{t-1} & \geq \Delta^+_t ( m^+_t - f^+_{t+1} ) -
 *     \Delta^-_t m^-_t - \Delta^{M-}_t ( \tilde u_t - m_t ) -
 *     P^{mx}_{t-1} w_t , \\
 *   p^{ac}_t - p^{ac}_{t-1} & \leq \Delta^+_t m^+_t -
 *     \Delta^-_t ( m^-_t - f^-_{t+1} ) + \Delta^{M+}_t ( \tilde u_t - m_t )
 *     + P^{mx}_t v_t , \tag{46}
 * \f}
 * with \f$ P^{mx}_{-1} = p_{-1} \f$; the source formulation has no
 * stability ramp, and the terms in \f$ \Delta^{M\pm}_t \f$ make it valid
 * with them. F4 writes the steps by the modulations
 * ("RunModulation_Nuclear") and their occupation of the instants
 * ("RunOccupation_Nuclear"):
 * \f[
 *   m_t = \sum_{ r : a_r \leq t \leq e_r } z_r , \quad
 *   d_t = \sum_{ r \text{ down} : a_r \leq t \leq e_r } z_r , \quad
 *   \sum_{ r : a_r \leq t \leq e_r + B } z_r \leq 1 , \tag{47}
 * \f]
 * with \f$ s^\pm_t \f$ the sum of the \f$ z_r \f$ of the modulations in the
 * direction that start at \f$ t \f$ and \f$ f^\pm_{t+1} \f$ that of those
 * that are not cut and end at \f$ t \f$, in the rows (38)-(45) and in the
 * daily limits; the variable \f$ s^-_t \f$ that carries the cost of the
 * downward modulations is that sum ("RunStartDown_Nuclear"). With the bit
 * ReachRows, F0, F2, F3a and F4 also have, for \f$ t \in \mathcal{T} \f$
 * ("ModulationReach_Nuclear"),
 * \f{align*}{
 *   p^{ac}_t & \leq P^{mx}_t u_t - \sum_{ h = \max\{ t_0 , t - \tau^+ + 1 \}
 *     }^{ t } ( P^{mx}_t - \psi^{su}_{h,t} ) v_h , \\
 *   p^{ac}_t & \leq P^{mx}_t u_t - \sum_{ k = \max\{ t_0 , t + 1 \} }^{
 *     \min\{ T - 1 , t + \tau^+ \} } ( P^{mx}_t - \psi^{sd}_{t,k} ) w_k ,
 *     \tag{48}
 * \f}
 * where \f$ \psi^{su}_{h,t} = \min\{ P^{mx}_t , P^{su}_h + R^+_{h,t} \} \f$,
 * \f$ \psi^{sd}_{t,k} = \min\{ P^{mx}_t , P^{sd}_k + R^-_{t,k-1} \} \f$, and
 * \f$ R^+_{h,t} \f$ (\f$ R^-_{t,k-1} \f$) is the largest increase
 * (decrease) of the output from \f$ h \f$ to \f$ t \f$ (from \f$ t \f$ to
 * \f$ k - 1 \f$) that the stability ramps and the modulations of at most
 * \f$ L^M \f$ full ramps, \f$ B \f$ stable instants apart, allow, no step
 * being taken in the \f$ \tau^v \f$ instants that begin with a start-up:
 * a window of \f$ \tau^+ \f$ instants holds at most one start-up (shut-down),
 * and the unit is on from it to \f$ t \f$ (from \f$ t \f$ to it).
 *
 * The flows F5, F6 and F7 are written on the label graph of NuclearRules,
 * whose on-nodes are \f$ ( t , \tau , \ell ) \f$, the run length \f$ \tau
 * \f$ capped at \f$ \tau^+ \f$ and \f$ \ell \f$ the label after \f$ t \f$,
 * and whose off-nodes are \f$ ( t , \kappa , e ) \f$, the off time capped at
 * the minimum down time; the source is the state before the horizon, and
 * the arcs are the moves of NuclearRules::on_moves(), the restarts (past the
 * minimum down time, one per band of the landing output), the shut-downs
 * (past the minimum up time, from a stable label) and the idle instants,
 * those that reach no node at \f$ T - 1 \f$ being pruned. The labels of F5
 * and F6 count the steps of a modulation up to \f$ \min\{ L^M , T + 1 \}
 * \f$ also where \f$ L^M \f$ cannot bind [see NuclearRules::len_binds()],
 * since in the relaxation the outputs of the nodes are averaged and a flow
 * could run along a longer modulation; those of F7, whose paths are
 * schedules, do not. The labels of F5
 * have no counter of the day and of the week, whose limits are then the
 * rows (28') and (28) on the
 * flows of the arcs that start a modulation, on the start-ups and on the
 * deep decreases. With \f$ y_a \f$ the flow on the arc \f$ a \f$, F5 and F6
 * have one unit of flow out of the source, conserved at every node not at
 * \f$ T - 1 \f$ ("LabelFlow_Nuclear"), the natural variables as flows
 * ("LabelIndicators_Nuclear": \f$ u_t \f$ the flow into the on-nodes at
 * \f$ t \f$, \f$ v_t \f$, \f$ w_t \f$ that on the restarts and shut-downs,
 * \f$ m_t \f$, \f$ d_t \f$, \f$ \delta_t \f$ that on the moves with a step,
 * a downward one, a deep decrease, \f$ s^-_t \f$ that on the moves that
 * start a downward modulation, \f$ b^k_t \f$ that into the on-nodes of
 * band \f$ k \f$ and \f$ e_t \f$ that on the moves that end a modulation),
 * and the output carried by the arcs ("LabelPower_Nuclear",
 * "LabelArcPower_Nuclear", "LabelNodePower_Nuclear"):
 * \f{align*}{
 *   & p^{ac}_t = \sum_{ a \text{ into an on-node at } t } p^a , \quad
 *     \sum_{ a \text{ into } N } p^a = \sum_{ a \text{ out of } N } q^a ,
 *     \tag{49} \\
 *   & - w^-_a y_a \leq p^a - q^a \leq w^+_a y_a , \quad
 *     \alpha_a y_a \leq p^a \leq \beta_a y_a , \quad
 *     P^{mn}_{t-1} y_a \leq q^a \leq P^{mx}_{t-1} y_a , \tag{50}
 * \f}
 * the second row of (49) at each on-node \f$ N \f$ not at \f$ T - 1 \f$,
 * where \f$ [ - w^-_a , w^+_a ] \f$ is the window of the move and
 * \f$ [ \alpha_a , \beta_a ] \f$ its range intersected with
 * \f$ [ P^{mn}_t , P^{mx}_t ] \f$ (with \f$ [ P^{mn}_t , \min\{ P^{su}_t ,
 * P^{mx}_t \} ] \f$ for a restart, which has no \f$ q^a \f$), \f$ q^a
 * \leq P^{sd}_t y_a \f$ on a shut-down, and \f$ q^a = p_{-1} y_a \f$ on
 * the arcs out of the source.
 * F7 restricts the output at \f$ t \f$ to the finite set \f$ Q_t \f$ of the
 * anchors of the instants (\f$ P^{mn} \f$, \f$ P^{mx} \f$, \f$ P^{su} \f$,
 * \f$ P^{sd} \f$, \f$ \tilde p \f$, the breakpoints of the bands, \f$ p_{-1}
 * \f$) moved by the ends of the windows of the moves forwards and backwards
 * within the bounds, its on-nodes being \f$ ( t , \tau , \ell , q ) \f$ with
 * \f$ q \in Q_t \f$ and its arcs those that the windows and the ranges
 * allow between two outputs; it has no output on the arcs, \f$ p^{ac}_t \f$
 * being \f$ \sum_a q_a y_a \f$ over the arcs into the on-nodes at \f$ t \f$,
 * \f$ q_a \f$ the output of the head. Its continuous relaxation describes
 * the convex hull of the schedules, hence it has the optimum when the cost
 * is linear in the output; with a quadratic cost it may only be an upper
 * bound, an optimal output need not be in \f$ Q_t \f$.
 *
 * The bits RunReach, RunRules and BandPersp add rows to any of the above.
 * Let \f$ y_r \f$ be the arc of the run \f$ r = ( h , k ) \f$ of the
 * network formulations of ThermalUnitBlock, which is on at \f$ h - 1 ,
 * \ldots , k - 1 \f$, starts up at \f$ s_r = h - 1 \f$ (or is in progress
 * before the horizon, \f$ h = 0 \f$) and shuts down at \f$ k \f$ if
 * \f$ k \leq T - 1 \f$, and let \f$ q_r \f$ be the first instant at which
 * it may take a step, i.e., \f$ s_r + \max\{ \tau^v , 1 \} \f$, or the end
 * of the lockout before the horizon for \f$ h = 0 \f$. With the bit RunReach
 * every instant \f$ t \f$ of every run is capped
 * ("RunReach_Nuclear") by
 * \f[
 *   \psi^N_{r,t} = \min\Bigl\{ P^{mx}_t , P^{su}_{s_r} + R^+_{s_r,t} ,
 *     P^{sd}_k + R^-_{t,k-1}( q_r ) , \min_{ s_r \leq s < t } ( P^{mx}_s +
 *     \hat{R}^+_{s,t} ) , \min_{ t < s \leq k - 1 } ( P^{mx}_s +
 *     R^-_{t,s}( q_r ) )
 *     \Bigr\} , \tag{51}
 * \f]
 * where \f$ R^+_{s,t} \f$ is the largest increase of the output from
 * \f$ s \f$ to \f$ t \f$ that the rules allow from a start-up at \f$ s \f$
 * (from \f$ p_{-1} \f$ and the lockout before the horizon if \f$ h = 0
 * \f$, the term being dropped if the unit is off before it), and \f$
 * R^-_{t,k-1}( q ) \f$ the largest decrease from \f$ t \f$ to \f$ k - 1
 * \f$ with no step before \f$ q \f$, the term being dropped if \f$ k \geq T
 * \f$ (the reach of (48), computed by rules_reach_all()); in the last two
 * terms, which carry every maximum power met along the run to the other
 * instants of it, \f$ \hat{R}^+_{s,t} \f$ is the largest increase from
 * an on-state at \f$ s \f$ with any label, i.e., from a stable one with no
 * lockout (a modulation in progress, or a lockout, allowing no more), and
 * \f$ k - 1 \f$ is read as \f$ T - 1 \f$ if \f$ k \geq T \f$. The caps are
 * written on the private output of each network formulation, i.e.,
 * \f$ p^{ac}_t \leq \sum_r \psi^N_{r,t} y_r \f$ over the runs on at
 * \f$ t \f$ (pt), \f$ p^{hk}_t \leq \psi^N_{(h,k),t} y^{hk}_+ \f$ (DP),
 * \f$ p^h_t \leq \sum_k \psi^N_{(h,k),t} y^{hk}_+ \f$ (SU, SUSD) and
 * \f$ \tilde p^k_t \leq \sum_h \psi^N_{(h,k),t} y^{hk}_+ \f$ (SD, SUSD),
 * every term in the rows also where it cannot bind. A run of a schedule
 * reaches at \f$ t \f$ at most what the rules let it reach from its
 * start-up and towards its shut-down, hence the rows are valid; they
 * imply the caps \f$ \psi \f$ (27) of ThermalUnitBlock, with the full
 * ramps in place of the rules, and, summed over the runs, the rows (48).
 *
 * With the bit RunRules (F2 only) the rows of F2 are written once more on
 * each private output of the network formulation of the thermal part: on
 * each run \f$ r \f$ with its output \f$ p^{hk}_t \f$ (DP), on the runs of
 * each start-up with \f$ p^h_t \f$ (SU), on those of each shut-down with
 * \f$ \tilde p^k_t \f$ (SD), on both sets in SUSD. For a copy \f$ c \f$,
 * a set \f$ \mathcal{R}_c \f$ of runs with the output \f$ P^c_t \f$, let
 * \f$ U^c_t \f$, \f$ V^c_t \f$, \f$ W^c_t \f$, \f$ \tilde U^c_t =
 * U^c_t - V^c_t \f$ and \f$ Y^c \f$ be the sums of the \f$ y_r \f$ of its
 * runs on at \f$ t \f$, starting up at \f$ t \f$, shutting down at \f$ t
 * \f$, on at \f$ t - 1 \f$ and \f$ t \f$, and of all of them, and \f$ I^c
 * \f$ that of its run in progress before the horizon; its instants are
 * \f$ a_c , \ldots , b_c \f$, from the first instant on to the last one of
 * its runs. Then, for \f$ d \in \{ + , - \} \f$ and \f$ t = a_c , \ldots
 * , b_c \f$ ("CopyFlow_Nuclear", "CopyStartEnd_Nuclear",
 * "CopyTurnOff_Nuclear", "CopyLength_Nuclear", "CopyOn_Nuclear"),
 * \f{align*}{
 *   & m^{cd}_t - m^{cd}_{t-1} = s^{cd}_t - f^{cd}_t , \quad
 *     s^{cd}_t \leq m^{cd}_t , \quad f^{cd}_{t+1} \leq m^{cd}_t , \quad
 *     m^{c+}_t + m^{c-}_t + \sum_{ h = \max\{ a_c + 1 , t - B + 1 \} }^{ t
 *     } ( f^{c+}_h + f^{c-}_h ) \leq Y^c , \\
 *   & m^{cd}_t \leq \sum_{ h = \max\{ a_c , t - L^M + 1 \} }^{ t }
 *     s^{cd}_h , \quad m^{c+}_t + m^{c-}_t + \sum_{ r \in \mathcal{R}_c :
 *     s_r < t < s_r + \tau^v , t < k_r } y_r \leq \tilde U^c_t ,
 *     \tag{52}
 * \f}
 * with \f$ m^{cd}_{a_c - 1} = f^{cd}_{a_c} = 0 \f$, together with
 * \f$ m^{cd}_{T-1} - f^{cd}_T \leq \sum_{ h = \max\{ a_c , T - L^M + 1 \}
 * }^{ T - 1 } s^{cd}_h \f$ if \f$ b_c = T - 1 \f$, and \f$ f^{cd}_{b_c +
 * 1} = m^{cd}_{b_c} \f$ otherwise (every run on at \f$ b_c \f$ then shuts
 * down at \f$ b_c + 1 \f$); the exact move of the output of the copy
 * ("CopyMove_Nuclear", "CopyCases_Nuclear")
 * \f{align*}{
 *   & P^c_t - P^c_{t-1} - p_{-1} [ t = 0 ] I^c = \sigma^c_t + \Delta^+_t (
 *     m^{c+}_t - f^{c+}_{t+1} ) + \xi^{c+}_t - \Delta^-_t ( m^{c-}_t -
 *     f^{c-}_{t+1} ) - \xi^{c-}_t + \pi^{c,su}_t - \pi^{c,sd}_t , \\
 *   & - \Delta^{M-}_t ( \tilde U^c_t - m^{c+}_t - m^{c-}_t ) \leq
 *     \sigma^c_t \leq \Delta^{M+}_t ( \tilde U^c_t - m^{c+}_t - m^{c-}_t )
 *     , \quad 0 \leq \xi^{cd}_t \leq \Delta^d_t f^{cd}_{t+1} , \\
 *   & P^{mn}_t V^c_t \leq \pi^{c,su}_t \leq P^{su}_t V^c_t , \quad
 *     P^{mn}_{t-1} W^c_t \leq \pi^{c,sd}_t \leq P^{sd}_t W^c_t \tag{53}
 * \f}
 * with \f$ P^c_{a_c - 1} = 0 \f$ (and \f$ \pi^{c,sd}_0 = p_{-1} W^c_0 \f$),
 * and the rows (45) and (45') on \f$ ( P^c_{t-1} , P^c_t ) \f$ with the
 * cases of the copy, those of F2 without the split of the deep decreases
 * (\f$ P^c_{-1} = p_{-1} I^c \f$; "CopyBefore_Nuclear",
 * "CopyAfter_Nuclear"); and the steps, the starts and the ends of the unit
 * are the sums of those of the copies of each set ("CopyLink_Nuclear")
 * \f[
 *   m_t - d_t = \sum_c m^{c+}_t , \quad d_t = \sum_c m^{c-}_t , \quad
 *   s^\pm_t = \sum_c s^{c\pm}_t , \quad f^\pm_{t+1} = \sum_c f^{c\pm}_{t+1}
 *   . \tag{54}
 * \f]
 * At an integer point only the copies of the runs of the schedule (of
 * their start-ups, of their shut-downs) are nonzero, and on them (52)-(54)
 * are the rows of F2; hence the rows are valid. The daily limits, the deep
 * decreases and the bands stay on the variables of the unit. With the
 * copies on the runs (DP) the continuous relaxation is, in the natural
 * variables, the convex hull of the union over the commitments of the
 * relaxation of F2 at a fixed commitment, under the basic rules and if a
 * stability does not outlast an off period (\f$ \tau^- + \max\{ \tau^v ,
 * 1 \} \geq B \f$): the arcs form a path polytope, and each copy shares its
 * arc only. The copies on the start-ups (shut-downs) are the sums of those
 * on their runs, hence weaker; SUSD has both.
 *
 * With the bit BandPersp and the bands, for \f$ t \in \mathcal{T} \f$ and
 * \f$ P \in \{
 * P^{mn}_t , P^b_1 , P^b_2 , P^{mx}_t \} \f$ ("BandPerspective_Nuclear"),
 * \f[
 *   z_t \geq 2 P p^{ac}_t - \sum_{ k = 1 }^3 ( 2 P x^k - ( x^k )^2 ) b^k_t
 *   , \tag{55}
 * \f]
 * where \f$ z_t \f$ is the variable of the Perspective Cuts of
 * ThermalUnitBlock and \f$ x^k \f$ the point of the band \f$ k \f$ nearest
 * to \f$ P \f$: since \f$ p^2 \geq 2 P p - ( 2 P x^k - ( x^k )^2 ) \f$ for
 * every \f$ p \f$ in the band \f$ k \f$, the row holds at every schedule,
 * and it is the cut (33) of ThermalUnitBlock, \f$ z_t \geq 2 P p^{ac}_t -
 * P^2 u_t \f$, with a smaller coefficient on the bands that do not contain
 * \f$ P \f$. The rows (55) for every \f$ P \f$ describe the convex hull of
 * the disjunction of the epigraphs of the square over the three bands; only
 * the four values above are written.
 *
 * With the bit BandConfig (F3b) and the bands, the rows (20) and (21) are
 * written, the bands being linked to the ends of the modulations by
 * \f$ e_t = f^+_{t+1} + f^-_{t+1} \f$ ("ModulationEndDef_Nuclear"), while
 * the rows (23)-(25) are not: for \f$ t \in \mathcal{T} \f$, with \f$ \mu
 * = S , U , D \f$ for 0, 1, 2 and the bands numbered 1, 2, 3, the modes
 * ("BandConfigMode_Nuclear") and the bands ("BandConfigBand_Nuclear") of
 * the configurations are
 * \f{align*}{
 *   & \sum_k x^{Sk}_t = u_t - m_t , \quad \sum_k x^{Uk}_t = m^+_t , \quad
 *     \sum_k x^{Dk}_t = m^-_t , \tag{56} \\
 *   & b^k_t = x^{Sk}_t + x^{Uk}_t + x^{Dk}_t , \qquad k = 1 , 2 , 3 ,
 *     \tag{57}
 * \f}
 * a step that does not end its modulation keeps the output in the band it
 * leaves, and the last one lands in the adjacent band
 * ("BandConfigExt_Nuclear"),
 * \f[
 *   x^{U1}_t \leq m^+_t - f^+_{t+1} , \quad x^{U3}_t \leq f^+_{t+1} ,
 *   \quad x^{D3}_t \leq m^-_t - f^-_{t+1} , \quad x^{D1}_t \leq f^-_{t+1}
 *   , \tag{58}
 * \f]
 * the changes of band sum to the last steps, the start-ups and the
 * shut-downs ("BandConfigSum_Nuclear"),
 * \f[
 *   y^{1\uparrow}_t + y^{2\uparrow}_t = f^+_{t+1} , \quad
 *   y^{2\downarrow}_t + y^{3\downarrow}_t = f^-_{t+1} , \quad
 *   \sum_k v^k_t = v_t , \quad \sum_k w^k_t = w_t , \tag{59}
 * \f]
 * the last two for \f$ t \geq t_0 \f$, and each band is a flow in time
 * ("BandConfigFlow_Nuclear"),
 * \f[
 *   b^k_t - b^k_{t-1} = y^{(k-1)\uparrow}_t + y^{(k+1)\downarrow}_t
 *   - y^{k\uparrow}_t - y^{k\downarrow}_t + v^k_t - w^k_t , \qquad
 *   k = 1 , 2 , 3 , \tag{60}
 * \f]
 * the variables that do not exist being 0, and \f$ b^k_{-1} \f$ the
 * constant indicator of the lowest band that contains \f$ p_{-1} \f$ if
 * the unit is on before the horizon, 0 otherwise. At an integer point the
 * configurations give the band of each on instant, which does not change
 * but at the last step of a modulation, at a start-up (where it is free)
 * and at a shut-down, and the last step moves it by one band in the
 * direction of the modulation; also the continuous variables are then
 * integer.
 *
 * With the bit CoupledStab (F0, F2, F3a, F2A) the stability is also
 * written, for \f$ t \geq 1 \f$, as ("ModulationCoupled_Nuclear")
 * \f{align*}{
 *   & \sum_{ h = \max\{ 1 , t - B + 1 \} }^{ t } ( f^+_h + f^-_h ) + m_t
 *     \leq u_{t-1} + \sum_{ h = \max\{ 0 , t - B + 1 \} }^{ t - 1 } w_h ,
 *     \tag{61} \\
 *   & \sum_{ h = \max\{ 1 , t - B' + 1 \} }^{ t } ( f^+_h + f^-_h ) + m_t
 *     + \sum_{ h = \max\{ t_0 , t - \beta + 1 \} }^{ t } v_h \leq 1 ,
 *     \tag{62}
 * \f}
 * with \f$ B' = \min\{ B , \tau^- \} \f$ and \f$ \beta =
 * \min\{ \max\{ \tau^v , 1 \} , \tau^+ + \tau^- \} \f$ (the minimum times
 * taken at least 1), a window that holds at most one start-up. At an
 * integer point at most one term of the left-hand side of (61) is 1 by
 * (36); an end \f$ f^\pm_h = 1 \f$ has the unit on at \f$ h - 1 \geq t
 * - B \f$, hence on at \f$ t - 1 \f$ unless it shut down in between, and
 * \f$ m_t = 1 \f$ has it on at \f$ t - 1 \f$. In (62) a start-up at
 * \f$ h' \geq t - \beta + 1 \f$ before the end \f$ f^\pm_h \f$ would need a
 * step at \f$ h - 1 \geq h' + \max\{ \tau^v , 1 \} \f$, i.e., \f$ h > t
 * \f$ (also if the unit shut down in between), and one
 * after it a shut-down at \f$ k \geq h \f$ and \f$ h' \geq k + \tau^-
 * \geq t - B' + 1 + \tau^- > t \f$; with the window of the ends of
 * \f$ B > \tau^- \f$ instants the row is not valid. Neither row is
 * implied by F2, and (61) cuts the fractional point with
 * \f$ u = ( 1/2 , 1/2 , 1 ) \f$ and \f$ f_2 = m_2 = 1/2 \f$ on three
 * instants; at a fixed integer commitment (61) is implied by F2.
 *
 * F2A is F2 with the flow on the automaton of the modulations, the label
 * graph [see build_label_graph()] of the rules of automaton_rules(): its
 * nodes are \f$ ( t , \ell ) \f$, \f$ \ell \f$ the label of
 * NuclearRules after \f$ t \f$ with the mode (stable, upward or downward
 * modulation), the lockout or the steps, and the counter of the
 * modulations of the day, whatever the commitment, and its arcs the moves
 * of NuclearRules::on_moves() between them. With \f$ y_a \geq 0 \f$ the
 * flow on the arc \f$ a \f$ ("mod_automaton_nuclear"), one unit leaves
 * the source and is conserved at every node not at \f$ T - 1 \f$
 * ("AutomatonFlow_Nuclear"), and ("AutomatonLink_Nuclear")
 * \f[
 *   m^\pm_t = \sum_{ a \in S^\pm_t } y_a , \quad
 *   s^\pm_t = \sum_{ a \in S^\pm_t : a \text{ starts} } y_a , \quad
 *   f^\pm_{t+1} = \sum_{ a \in S^\pm_t : a \text{ ends} } y_a , \tag{63}
 * \f]
 * \f$ S^\pm_t \f$ being the arcs of the steps at \f$ t \f$ in the
 * direction. At a fixed integer commitment (38) and (39) only delete arcs,
 * hence the projection of the flow on \f$ ( m^\pm , s^\pm , f^\pm ) \f$
 * is the convex hull of the sequences of steps by direction with the
 * daily limits (a network matrix); it has no run length of the unit and
 * no output, hence it is much smaller than F6.
 *
 * JZ is the formulation of
 *
 *  J.D. Jenkins, Z. Zhou, R. Ponciroli, R.B. Vilim, F. Ganda, F. de
 *  Sisternes, A. Botterud "The Benefits of Nuclear Flexibility in Power
 *  System Operations with Renewable Energy" Applied Energy 222, 872 - 884,
 *  2018, doi:10.1016/j.apenergy.2018.03.002
 *
 * (as transcribed in S. Choudhury, M.R. Davidson, G.R. Tynan
 * "Physics-Informed Unit Commitment Framework for Nuclear Reactors" IEEE
 * Access 14, 33744 - 33755, 2026, doi:10.1109/ACCESS.2026.3669505), whose
 * binaries of the ramp up, the ramp down and the stable state, summing to
 * the commitment, are here \f$ m^+_t \f$, \f$ m^-_t \f$ and \f$ \tilde
 * u_t - m_t \f$, with the threshold of a ramp \f$ \delta = 0 \f$ (a step
 * may move the output by any amount in its window). Its rows are the move
 * by big-M ("JZMove_Nuclear")
 * \f{align*}{
 *   & p^{ac}_t - p^{ac}_{t-1} \leq \Delta^+_t m^+_t + \Delta^{M+}_t (
 *     \tilde u_t - m_t ) + P^{mx}_t v_t , \quad
 *     p^{ac}_{t-1} - p^{ac}_t \leq \Delta^-_t m^-_t + \Delta^{M-}_t (
 *     \tilde u_t - m_t ) + P^{mx}_{t-1} w_t , \\
 *   & p^{ac}_t - p^{ac}_{t-1} \geq - P^{mx}_{t-1} ( 1 - m^+_t ) , \quad
 *     p^{ac}_{t-1} - p^{ac}_t \geq - P^{mx}_t ( 1 - m^-_t ) , \tag{64}
 * \f}
 * and the stable period after a ramp, \f$ st_{t+k} \geq rd_t - rd_{t+1}
 * \f$ there, which forces the unit on, written as the stability of the
 * rules ("JZStability_Nuclear")
 * \f[
 *   m_{t+k} + m^\pm_t - m^\pm_{t+1} \leq 1 , \qquad k = 1 , \ldots ,
 *   B , \; t + k \leq T - 1 , \tag{65}
 * \f]
 * for both directions. The rules that it does not express are written by
 * the closest rows: the full ramp of the steps that do not end their
 * modulation by big-M rows in the same style (in "JZMove_Nuclear"),
 * \f{align*}{
 *   p^{ac}_t - p^{ac}_{t-1} & \geq \Delta^+_t - ( \Delta^+_t +
 *     P^{mx}_{t-1} ) ( 1 - m^+_t + f^+_{t+1} ) , \\
 *   p^{ac}_{t-1} - p^{ac}_t & \geq \Delta^-_t - ( \Delta^-_t + P^{mx}_t )
 *     ( 1 - m^-_t + f^-_{t+1} ) , \tag{66}
 * \f}
 * and, as in F0, the starts and the ends (34), (35), (37), the turn-off
 * row (36) for \f$ B = 1 \f$ only (which ties the ends to the steps), the
 * steps within the instants in which the unit stays on (38), the stability
 * after a start-up (39), the daily limits, the deep decreases by
 * (29)-(31) and the bands; hence JZ describes the same schedules as the
 * other formulations.
 *
 * With the bit CasePersp and the Perspective Cuts, for \f$ t \in
 * \mathcal{T} \f$ and \f$ P \f$ in the endpoints \f$ P^{mn}_t \f$, \f$
 * P^{mx}_t \f$, \f$ P^{su}_t \f$ (\f$ t \geq t_0 \f$) and \f$ \tilde
 * p_t \f$ (\f$ t \in \mathcal{S} \f$) of the ranges of the output of
 * the cases ("CasePerspective_Nuclear"),
 * \f[
 *   z_t \geq 2 P p^{ac}_t - g_{[ P^{mn}_t , P^{su}_t ]}( P ) v_t -
 *   g_{[ P^{mn}_t , \tilde p_t ]}( P ) D_t - g_{[ \tilde p_t , P^{mx}_t
 *   ]}( P ) H_t - g_{[ P^{mn}_t , P^{mx}_t ]}( P ) ( u_t - v_t - D_t - H_t
 *   ) , \tag{67}
 * \f]
 * where \f$ g_I( P ) = 2 P x - x^2 \f$, \f$ x \f$ the point of \f$ I
 * \f$ nearest to \f$ P \f$, \f$ D_t = \phi^d_t + g^d_t \f$ and \f$ H_t =
 * \phi^n_t + g^h_t \f$ the deep decreases and the large decreases that
 * are not deep of the split of the downward cases (0 where there is no
 * split, e.g., in F1, F0, JZ and the flows). As for (55), since \f$ p^2
 * \geq 2 P p - g_I( P ) \f$ for \f$ p \in I \f$ and the indicators sum
 * to \f$ u_t \f$, the rows are valid at every point whose split is
 * integral; with DeepDecreaseCount 1 the split may be fractional where
 * \f$ h_t = 1 \f$, and such a point may be cut, but every schedule has an
 * integral split of the same cost, so the formulation stays exact. The
 * rows imply the cut (33) of ThermalUnitBlock at the same \f$ P \f$, and
 * for every \f$ P \f$ they describe the convex hull of the disjunction of
 * the epigraphs of the square over the ranges of the cases.
 *
 * The rows are written by build_rows(), after those of ThermalUnitBlock,
 * and the Configuration parameter is that of
 * ThermalUnitBlock::generate_abstract_constraints(). */

 void generate_abstract_constraints( Configuration * stcc = nullptr )
  override {
  ThermalUnitBlock::generate_abstract_constraints( stcc );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// generate the Objective of the NuclearUnitBlock
/** The Objective is that of ThermalUnitBlock [see
 * ThermalUnitBlock::generate_objective()], plus the costs of the downward
 * modulation steps and of the deep decreases, all of one copy of the unit
 * as the others (see UnitBlock::replicate()):
 * \f[
 *   \sum_{ t \in \mathcal{T} } ( c^-_t d_t + c^{dd}_t \delta_t +
 *   c^{s-}_t s^-_t ) , \tag{33}
 * \f]
 * each of the three sums being there only if the corresponding cost is
 * given (and the variables exist), \f$ s^-_t \f$ being the start of a
 * downward modulation [see generate_abstract_variables()]; with no cost,
 * a sum whose variables exist is there with coefficients 0 if the int of
 * the Configuration of the Objective [see ThermalUnitBlock::objective_bits()]
 * has bit 2 (the downward steps), 3 (the deep decreases) or 4 (the starts
 * of the downward modulations), as bits 0 and 1 do for the reserves, so
 * that a decomposition whose linking rows have these variables finds
 * their coefficients there; the cost stays absent in the data, and in
 * serialize(), until a nonzero coefficient gives it. The corresponding
 * Variable are appended after all those of the ThermalUnitBlock [see
 * ThermalUnitBlock::objective_tail()], in this order. Their coefficients
 * are changed by set_down_modulation_costs(), set_deep_decrease_costs()
 * and set_down_modulation_start_costs(), or via the abstract
 * representation, in which case the new linear coefficients become the
 * costs of the physical representation [see objective_tail_change()]; a
 * quadratic term on these Variable is refused with std::invalid_argument.
 */

 void generate_objective( Configuration * objc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*--------------- Methods for checking the NuclearUnitBlock ----------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for checking solution information in the NuclearUnitBlock
 *  @{ */

 /// false: the schedule does not answer for the modulation
 /** Returns false, so that ThermalUnitBlock::is_sol_feasible() leaves the
  * check to the base class, which goes through the Variable and hence through
  * is_feasible(): the schedule of a thermal unit says nothing of the
  * modulation of a nuclear one, nor of the constraints it is in. */

 [[nodiscard]] bool is_sol_feasible_physical( void ) const override {
  return( false );
  }


/** @} ---------------------------------------------------------------------*/
/*--------- METHODS FOR READING THE DATA OF THE NuclearUnitBlock -----------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the data of the NuclearUnitBlock
 * @{ */

 /// the operating rules of the unit, as NuclearRules [see there]
 /** Returns the data of the operating rules, with the counters of the day
  * only if \p counters, the sizes of the labels being set on the
  * operational bounds of the output and on the ramps of the unit [see
  * NuclearRules::finalize()]. It is the one source of the rules for
  * the formulations on the label graph and for the dynamic programming
  * Solvers of the unit [see NuclearUnitRules], which set the sizes again
  * on their own bounds and ramps. */

 NuclearRules rules_of( bool counters = true ) const;

 /// returns the initial modulation value
 double get_initial_modulation( void ) const {
  return( f_initial_modulation );
  }

 /// returns the minimum allowed modulation interval
 Index get_modulation_interval( void ) const {
  return( f_modulation_interval );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of modulation delta ramp-up
 /** The returned vector contains the modulation delta ramp-up at each time.
  * The size of the vector is always get_time_horizon(). */

 const std::vector< double > & get_modulation_ramp_up( void ) const {
  return( v_modulation_ramp_up );
  }

/*--------------------------------------------------------------------------*/
 /// returns the vector of modulation delta ramp-down
 /** The returned vector contains the modulation delta ramp-down at each
  * time. The size of the vector is always get_time_horizon(). */

 const std::vector< double > & get_modulation_ramp_down( void ) const {
  return( v_modulation_ramp_down );
  }

/*--------------------------------------------------------------------------*/
 /// returns the two breakpoints of the bands of the output, if any
 /** Returns the two breakpoints that split the output of the unit into
  * three bands, an empty vector if the output is not banded. */

 const std::vector< double > & get_power_bands( void ) const {
  return( v_power_bands );
  }

/*--------------------------------------------------------------------------*/
 /// true if the output of the unit is split into bands
 bool has_power_bands( void ) const { return( ! v_power_bands.empty() ); }

/*--------------------------------------------------------------------------*/
 /// returns the instants of stability that follow a start-up ( >= 0 )
 /** Returns the number of instants, the start-up one comprised, in which a
  * unit that has just started up cannot begin a modulation; 0 (the default)
  * leaves only the start-up instant, in which a modulation is impossible
  * anyway [see (27) in generate_abstract_constraints()]. */

 Index get_stability_after_start_up( void ) const {
  return( f_stability_after_start );
  }

/*--------------------------------------------------------------------------*/
 /// returns the maximum number of instants of a modulation ( >= 1 )
 Index get_max_modulation_length( void ) const {
  return( f_max_modulation_length );
  }

 /// returns the maximum number of modulations per day, -1 if unlimited
 int get_modulations_per_day( void ) const {
  return( f_modulations_per_day );
  }

 /// returns the maximum number of start-ups per day, -1 if unlimited
 int get_start_ups_per_day( void ) const { return( f_start_ups_per_day ); }

 /// returns the maximum number of deep decreases per day, -1 if unlimited
 int get_deep_decreases_per_day( void ) const {
  return( f_deep_decreases_per_day );
  }

 /// returns the number of instants of a day, 0 if the horizon is one day
 Index get_day_length( void ) const { return( f_day_length ); }

 /// returns the day of the time instant t
 Index get_day( Index t ) const {
  return( f_day_length ? t / f_day_length : 0 );
  }

 /// returns the maximum number of start-ups per week, -1 if unlimited
 int get_start_ups_per_week( void ) const { return( f_start_ups_per_week ); }

 /// returns the number of instants of a week, 0 if the horizon is one week
 /** The WeekLength of the data or, if it is not given, seven days if the
  * days are given, and otherwise 0, the whole horizon being one week. */
 Index get_week_length( void ) const {
  return( f_week_length ? f_week_length : 7 * f_day_length );
  }

 /// returns the week of the time instant t
 Index get_week( Index t ) const {
  const Index wl = get_week_length();
  return( wl ? t / wl : 0 );
  }

 /// true if the deep decreases of a downward modulation are counted once
 /** True if DeepDecreaseCount is 1, i.e., if a downward modulation counts
  * (and pays) at most one deep decrease, at its first instant that meets
  * the conditions, and false if every such instant is a deep decrease. */
 bool deep_decrease_per_modulation( void ) const {
  return( f_deep_decrease_count == 1 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the cost of the downward modulation steps
 /** The returned vector is either empty, meaning that the cost is 0, or of
  * size get_time_horizon(). */

 const std::vector< double > & get_down_modulation_cost( void ) const {
  return( v_down_modulation_cost );
  }

 /// returns the deep-decrease threshold
 /** The returned vector is either empty, meaning that there are no deep
  * decreases, or of size get_time_horizon(), and so is that of
  * get_deep_decrease_gradient(). */

 const std::vector< double > & get_deep_decrease_threshold( void ) const {
  return( v_deep_threshold );
  }

 /// returns the deep-decrease gradient [see get_deep_decrease_threshold()]
 const std::vector< double > & get_deep_decrease_gradient( void ) const {
  return( v_deep_gradient );
  }

 /// returns the cost of a deep decrease, empty if it is 0
 const std::vector< double > & get_deep_decrease_cost( void ) const {
  return( v_deep_cost );
  }

 /// returns the cost of a downward modulation, paid at its first step
 /** The returned vector is either empty, meaning that the cost is 0, or of
  * size get_time_horizon(). */
 const std::vector< double > & get_down_modulation_start_cost( void ) const {
  return( v_down_mod_start_cost );
  }

 /// true if a deep decrease is counted once per downward modulation and the
 /// modulations may last more than one instant, which needs the Variable
 /// \f$ h_t \f$ [see generate_abstract_variables()]
 bool deep_once( void ) const {
  return( has_deep_decrease() && deep_decrease_per_modulation() &&
          ( f_max_modulation_length > 1 ) );
  }

 /// true if the unit has deep decreases
 bool has_deep_decrease( void ) const { return( ! v_deep_threshold.empty() ); }

 /// true if the direction of a modulation step matters
 /** That is, if the modulations may last more than one instant, or the
  * downward steps or modulations have a cost, or the unit has deep
  * decreases, or the output
  * is banded, a modulation moving the band in its own direction; the
  * variables d[ t ] exist exactly in this case. */

 bool has_modulation_direction( void ) const {
  return( ( f_max_modulation_length > 1 ) ||
          ( ! v_down_modulation_cost.empty() ) ||
          ( ! v_down_mod_start_cost.empty() ) || has_deep_decrease() ||
          has_power_bands() );
  }

/** @} ---------------------------------------------------------------------*/
/*--------- METHODS FOR READING THE Variable OF THE NuclearUnitBlock -------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the Variable of the NuclearUnitBlock
 * @{ */

 /// returns the vector of modulation variables

 ColVariable * get_modulation( void ) {
  if( v_modulation.empty() )
   return( nullptr );
  return( &( v_modulation.front() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// like get_modulation(), but returns a const * so that it can be const

 const ColVariable * get_const_modulation( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_modulation() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the vector of downward modulation variables, if any
 ColVariable * get_modulation_down( void ) {
  if( v_modulation_down.empty() )
   return( nullptr );
  return( &( v_modulation_down.front() ) );
  }

 /// like get_modulation_down(), but const
 const ColVariable * get_const_modulation_down( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_modulation_down() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the vector of deep-decrease variables, if any
 ColVariable * get_deep_decrease( void ) {
  if( v_deep.empty() )
   return( nullptr );
  return( &( v_deep.front() ) );
  }

 /// like get_deep_decrease(), but const
 const ColVariable * get_const_deep_decrease( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_deep_decrease() );
  }

 /// returns the vector of the Variable "decrease by more than the gradient"
 ColVariable * get_deep_drop( void ) {
  return( v_deep_drop.empty() ? nullptr : &( v_deep_drop.front() ) );
  }

 /// like get_deep_drop(), but const
 const ColVariable * get_const_deep_drop( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_deep_drop() );
  }

 /// returns the vector of the Variable "output below the threshold"
 ColVariable * get_deep_low( void ) {
  return( v_deep_low.empty() ? nullptr : &( v_deep_low.front() ) );
  }

 /// like get_deep_low(), but const
 const ColVariable * get_const_deep_low( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_deep_low() );
  }

 /// returns the vector of the modulation start Variable, if any
 ColVariable * get_modulation_start( void ) {
  return( v_modulation_start.empty() ? nullptr
                                     : &( v_modulation_start.front() ) );
  }

 /// like get_modulation_start(), but const
 const ColVariable * get_const_modulation_start( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_modulation_start() );
  }

 /// returns the vector of the starts of the downward modulations, if any
 /** The Variable \f$ s^-_t \f$ that carry the cost of the downward
  * modulations [see generate_objective()], or those of the formulation of
  * the rules that has them [see generate_abstract_variables()]. */
 ColVariable * get_modulation_start_down( void ) {
  return( v_mod_start_dn.empty() ? nullptr : &( v_mod_start_dn.front() ) );
  }

 /// like get_modulation_start_down(), but const
 const ColVariable * get_const_modulation_start_down( void ) const {
  return( const_cast< NuclearUnitBlock * >( this
                                          )->get_modulation_start_down() );
  }

 /// returns the vector of the modulation end Variable, if any
 ColVariable * get_modulation_end( void ) {
  return( v_modulation_end.empty() ? nullptr
                                   : &( v_modulation_end.front() ) );
  }

 /// like get_modulation_end(), but const
 const ColVariable * get_const_modulation_end( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_modulation_end() );
  }

 /// returns the band Variable, band k at t in position k T + t, if any
 ColVariable * get_band( void ) {
  return( v_band.empty() ? nullptr : &( v_band.front() ) );
  }

 /// like get_band(), but const
 const ColVariable * get_const_band( void ) const {
  return( const_cast< NuclearUnitBlock * >( this )->get_band() );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------ METHODS FOR SAVING THE NuclearUnitBlock ---------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for loading, printing & saving the NuclearUnitBlock
 *  @{ */

/// Extends Block::serialize( netCDF::NcGroup )
/** Extends Block::serialize( netCDF::NcGroup ) to the specific format of a
 * NuclearUnitBlock (extending that of ThermalUnitBlock). See
 * NuclearUnitBlock::deserialize( netCDF::NcGroup ) (and therefore
 * ThermalUnitBlock::deserialize( netCDF::NcGroup )) for
 * details of the format of the created netCDF group. */

 void serialize( netCDF::NcGroup & group ) const override;

/** @} ---------------------------------------------------------------------*/
/*-------------- METHODS FOR INITIALIZING THE NuclearUnitBlock -------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the data of the NuclearUnitBlock
 *  @{ */

 void load( std::istream & input , char frmt = 0 ) override {
  throw( std::logic_error( "NuclearUnitBlock::load() not implemented yet" ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------------ METHODS FOR CHANGING DATA -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for changing the data of the NuclearUnitBlock
 *  @{ */

 // the changes of the coefficients of the Objective reach
 // objective_tail_change() through ThermalUnitBlock::add_Modification(),
 // hence no add_Modification() of its own

/*--------------------------------------------------------------------------*/
 /// changes the modulation ramp up at a subset of the instants
 /** Sets the modulation ramp up \f$ \Delta^{M+}_t \f$ at the instant subset[ i
  * ] to values[ i ], for i = 0, ..., subset.size() - 1, \p values being at
  * least as long as \p subset (std::invalid_argument is thrown if it is
  * shorter); if \p ordered is false the instants are sorted together with
  * their values, an instant given more than once taking its last value. Each
  * new value has to be between 0 and DeltaRampUp at its instant, otherwise
  * std::logic_error is thrown and nothing changes. If the Constraint are
  * generated, every row is written anew from the changed data and those that
  * differ change [see ThermalUnitBlock::update_rows()], i.e., (1) or (3) and,
  * with TightRamp, (13); if this cannot be done in place, the data are
  * restored and std::logic_error is thrown. A dry run of \p issuePMod changes
  * nothing, one of \p issueAMod the data only. */

 void set_modulation_ramp_up( MF_dbl_sp values ,
			      Subset && subset , bool ordered = false ,
			      ModParam issuePMod = eNoBlck ,
			      ModParam issueAMod = eNoBlck ) {
  set_modulation_ramp( std::move( values ) , std::move( subset ) , ordered ,
                       true , issuePMod , issueAMod );
  }

/*--------------------------------------------------------------------------*/
 /// changes the modulation ramp up at the instants of a Range
 /** Sets the modulation ramp up \f$ \Delta^{M+}_t \f$ at the instant rng.first
  * + i to values[ i ], for i = 0, ..., std::min( rng.second ,
  * get_time_horizon() ) - rng.first - 1, \p values being at least as long as
  * that (std::invalid_argument is thrown if it is shorter). Each new value has
  * to be between 0 and DeltaRampUp at its instant, otherwise std::logic_error
  * is thrown and nothing changes. If the Constraint are generated, every row
  * is written anew from the changed data and those that differ change [see
  * ThermalUnitBlock::update_rows()], i.e., (1) or (3) and, with TightRamp,
  * (13); if this cannot be done in place, the data are restored and
  * std::logic_error is thrown. A dry run of \p issuePMod changes nothing, one
  * of \p issueAMod the data only. */

 void set_modulation_ramp_up( MF_dbl_sp values , Range rng = INFRange ,
			      ModParam issuePMod = eNoBlck ,
			      ModParam issueAMod = eNoBlck ) {
  set_modulation_ramp( std::move( values ) , rng , true , issuePMod ,
                       issueAMod );
  }

/*--------------------------------------------------------------------------*/
 /// changes the modulation ramp down at a subset of the instants
 /** Sets the modulation ramp down \f$ \Delta^{M-}_t \f$ at the instant subset[
  * i ] to values[ i ], for i = 0, ..., subset.size() - 1, \p values being at
  * least as long as \p subset (std::invalid_argument is thrown if it is
  * shorter); if \p ordered is false the instants are sorted together with
  * their values, an instant given more than once taking its last value. Each
  * new value has to be between 0 and DeltaRampDown at its instant, otherwise
  * std::logic_error is thrown and nothing changes. If the Constraint are
  * generated, every row is written anew from the changed data and those that
  * differ change [see ThermalUnitBlock::update_rows()], i.e., (2) or (4) and,
  * with TightRamp, (12); if this cannot be done in place, the data are
  * restored and std::logic_error is thrown. With TightRules the ramp also
  * decides at which instants the rows (32) exist (those where the
  * deep-decrease gradient is larger than it): a change that adds or removes
  * some of them is refused in the same way. A dry run of \p issuePMod changes
  * nothing, one of \p issueAMod the data only. */

 void set_modulation_ramp_down( MF_dbl_sp values ,
				Subset && subset , bool ordered = false ,
				ModParam issuePMod = eNoBlck ,
				ModParam issueAMod = eNoBlck ) {
  set_modulation_ramp( std::move( values ) , std::move( subset ) , ordered ,
                       false , issuePMod , issueAMod );
  }

/*--------------------------------------------------------------------------*/
 /// changes the modulation ramp down at the instants of a Range
 /** Sets the modulation ramp down \f$ \Delta^{M-}_t \f$ at the instant
  * rng.first + i to values[ i ], for i = 0, ..., std::min( rng.second ,
  * get_time_horizon() ) - rng.first - 1, \p values being at least as long as
  * that (std::invalid_argument is thrown if it is shorter). Each new value has
  * to be between 0 and DeltaRampDown at its instant, otherwise
  * std::logic_error is thrown and nothing changes. If the Constraint are
  * generated, every row is written anew from the changed data and those that
  * differ change [see ThermalUnitBlock::update_rows()], i.e., (2) or (4) and,
  * with TightRamp, (12); if this cannot be done in place, the data are
  * restored and std::logic_error is thrown. With TightRules the ramp also
  * decides at which instants the rows (32) exist (those where the
  * deep-decrease gradient is larger than it): a change that adds or removes
  * some of them is refused in the same way. A dry run of \p issuePMod changes
  * nothing, one of \p issueAMod the data only. */

 void set_modulation_ramp_down( MF_dbl_sp values , Range rng = INFRange ,
				ModParam issuePMod = eNoBlck ,
				ModParam issueAMod = eNoBlck ) {
  set_modulation_ramp( std::move( values ) , rng , false , issuePMod ,
                       issueAMod );
  }

/*--------------------------------------------------------------------------*/
 /// changes the cost of a downward modulation step
 /** Changes the cost the unit pays for a downward modulation step at each
  * instant of \p subset, or of \p rng in the Range version, which follows
  * the same rules. The Objective has the corresponding term if the unit
  * is loaded with a DownModulationCost (even all 0) or if its Configuration
  * asks for it [see generate_objective()]: in the latter case the cost is
  * absent (get_down_modulation_cost() is empty) until a nonzero value
  * gives it, 0 at the other instants. Before generate_objective() a
  * nonzero value gives the cost, and so the term, provided that the
  * Variable \f$ d_t \f$ exist or are not generated yet. Otherwise,
  * without the term, the cost can only stay 0, as for
  * set_shutdown_costs(), hence a nonzero value throws std::logic_error and
  * changes nothing, while values all 0 change nothing. Each new value has
  * to be nonnegative, otherwise std::invalid_argument (a std::logic_error)
  * is thrown and nothing changes [see check_rule_costs()], whatever
  * \p issueAMod is; a change of the coefficient through the Objective [see
  * objective_tail_change()] is folded in whatever its sign. */

 void set_down_modulation_costs( MF_dbl_sp values ,
                                 Subset && subset ,
                                 const bool ordered = false ,
                                 ModParam issuePMod = eNoBlck ,
                                 ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_down_modulation_costs( MF_dbl_sp values , Range rng = INFRange ,
                                 ModParam issuePMod = eNoBlck ,
                                 ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// changes the cost of a deep decrease
 /** Changes the cost the unit pays for a deep decrease at each instant of
  * \p subset (or of \p rng), with the same proviso of
  * set_down_modulation_costs() and the same refusal of a negative value. */

 void set_deep_decrease_costs( MF_dbl_sp values ,
                               Subset && subset ,
                               const bool ordered = false ,
                               ModParam issuePMod = eNoBlck ,
                               ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_deep_decrease_costs( MF_dbl_sp values , Range rng = INFRange ,
                               ModParam issuePMod = eNoBlck ,
                               ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// changes the cost of a downward modulation
 /** Changes the cost the unit pays once per downward modulation, at its
  * first step, at each instant of \p subset, with the same proviso of
  * set_down_modulation_costs() and the same refusal of a negative value. */

 void set_down_modulation_start_costs( MF_dbl_sp values ,
                                       Subset && subset ,
                                       const bool ordered = false ,
                                       ModParam issuePMod = eNoBlck ,
                                       ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/

 void set_down_modulation_start_costs( MF_dbl_sp values ,
                                       Range rng = INFRange ,
                                       ModParam issuePMod = eNoBlck ,
                                       ModParam issueAMod = eNoBlck );

/*--------------------------------------------------------------------------*/
 /// derive the auxiliary Variable of the operating rules
 /** Extends ThermalUnitBlock::set_solution(): once the active power, the
  * commitment, the modulation steps \f$ m_t \f$, their directions
  * \f$ d_t \f$ and the deep decreases \f$ \delta_t \f$ are set,
  * computes the Variable that follow from them: the starts \f$ s^M_t \f$
  * of the modulations, the two indicators \f$ \delta'_t \f$ and
  * \f$ \delta''_t \f$ of the deep decreases (both 1 where
  * \f$ \delta_t = 1 \f$, each 1 where its condition holds otherwise,
  * save the one nearer to its boundary where both hold at an on instant)
  * and, with the bands, the ends \f$ e_t \f$ and the bands \f$ b^k_t
  * \f$, so that a Solution that carries \f$ ( p^{ac} , u , m , d , \delta
  * ) \f$ restores a consistent state of the whole abstract representation
  * [see NuclearUnitBlockSolution::write()]. \f$ \delta_t \f$ is taken as
  * it is, being a decision (it has a cost) rather than a function of the
  * output. Inside the
  * horizon \f$ e_t = m_t ( 1 - m_{t+1} ) \f$, while \f$ e_{T-1} \f$ is 1
  * if the step at \f$ T - 1 \f$ is not a full ramp (or the last
  * \f$ L^M \f$ instants are all steps) and is otherwise decided together
  * with the bands; these are found by a sweep over the instants that keeps,
  * for each band, a sequence of bands that contain the outputs, change only
  * where a modulation ends, to the adjacent band in its direction, and
  * start no modulation outwards from an extreme band, i.e., the rows
  * (20)-(26). If no such sequence exists, which happens only for a schedule
  * that is not feasible, each on instant gets the lowest band that contains
  * its output, so that the rows the schedule breaks are the ones that say
  * why. In the formulations of the rules other than the default one, the
  * direction of a step where it does not matter is set by the sign of its
  * move, and the variables of the formulation follow: the starts and the
  * ends of the modulations (the end at \f$ T - 1 \f$ as \f$ e_{T-1} \f$
  * above), the variable of the case of each instant in the move and the
  * split of the downward cases (F2, F3a, F4), the modulations of F4, and
  * the path of the schedule in the label graph, with its output on the
  * arcs (F5, F6, F7; all the flows are 0 if the schedule is not a path of
  * the graph, e.g., an output of F7 that is not in \f$ Q_t \f$). */

 void set_solution( void ) override;

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*------------------- PROTECTED METHODS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 /// maps a physical Modification of this NuclearUnitBlock to its copy
 /** Extends ThermalUnitBlock::map_forward_physical_Modification() to the
  * NuclearUnitBlockMod: the modulation ramps (eSetModDP and eSetModDM)
  * and the costs of the rules (eSetModCost, eSetDeepCost and
  * eSetModStartCost) at the instants of \p mod are set on \p R3B to their
  * values in this NuclearUnitBlock, by the same setter; the other types go
  * to ThermalUnitBlock. */

 bool map_forward_physical_Modification( UnitBlock * R3B , c_p_Mod mod ,
                                         ModParam issuePMod ,
                                         ModParam issueAMod ) override;

/*--------------------------------------------------------------------------*/
 /// verify whether the data in this NuclearUnitBlock is consistent
 /** This function checks whether the data in this NuclearUnitBlock is
  * consistent, i.e., that
  *
  * - the ramps \f$ \Delta^+_t \f$ and \f$ \Delta^-_t \f$ (DeltaRampUp and
  *   DeltaRampDown), which are optional in ThermalUnitBlock, are given;
  *
  * - ModulationTime is at least 2 and InitModulation at least 1;
  *
  * - for each \f$ t \f$ the stability ramps do not exceed the ramps of
  *   ThermalUnitBlock, i.e., \f$ 0 \leq \Delta^{M+}_t \leq \Delta^+_t \f$
  *   and \f$ 0 \leq \Delta^{M-}_t \leq \Delta^-_t \f$;
  *
  * - MaxModulationLength is at least 1;
  *
  * - DeepDecreaseGradient, if given, is nonnegative, and
  *   DeepDecreaseCount is 0 or 1 (DownModulationCost,
  *   DownModulationStartCost and DeepDecreaseCost may have any sign [see
  *   check_rule_costs()]).
  *
  * If any of the above conditions is not met, an exception is thrown. The
  * two PowerBands, if given, are checked to be increasing (and to be two)
  * by deserialize(). */

 void check_data_consistency( void ) const;

 /// updates the rows that contain the initial power [see
 /// ThermalUnitBlock::set_initial_power()]
 /** Called by ThermalUnitBlock::set_initial_power() once the abstract
  * representation exists, this method calls the one of ThermalUnitBlock,
  * which writes all the rows anew [see build_rows()], and so updates,
  * besides the rows of ThermalUnitBlock, the rows of the operating rules
  * whose constants contain \f$ p_{-1} \f$, i.e., the rows (1)-(4),
  * (10)-(13) and (30) of generate_abstract_constraints() at \f$ t = 0 \f$
  * and, in the formulations of the rules other than F1, the bound of the
  * shut-down output at 0.
  * If the output is banded and the unit is on before the horizon, the rows
  * (23)-(26) at \f$ t = 0 \f$ depend on the band \f$ k_0 \f$ of the
  * initial power, which decides which rows exist: a new initial power in
  * the same band needs no change of them, while one in another band cannot
  * be handled, and std::logic_error is thrown before anything is changed,
  * after which set_initial_power() restores the previous InitialPower, so
  * that the physical representation is unchanged. The changes of MaxPower
  * and Availability reach the rows of the operating rules that contain the
  * operational bounds and the limits (the modulation ramps (1)-(4), the
  * full ramps (10)-(13), the band powers (21) and the deep decreases
  * (29)-(30)) through build_rows() in the same way [see
  * ThermalUnitBlock::set_maximum_power()]. */

 void update_initial_power_in_cnstrs( c_ModParam issueAMod = eNoBlck )
  override;

 /// writes the rows of the ThermalUnitBlock and those of the nuclear unit
 /** Calls ThermalUnitBlock::build_rows() and then writes the rows (1)-(32)
  * of generate_abstract_constraints() with the same methods, so that they
  * are generated by generate_abstract_constraints() and compared by
  * ThermalUnitBlock::update_rows() alike [see
  * ThermalUnitBlock::build_rows()]. */

 void build_rows( bool generate_ZOConstraints ) override;

 /// generate the constraints of the operating rules
 /** Generates the rows (8)-(32) of generate_abstract_constraints(), i.e.,
  * those that the model with single-instant modulations does not have: the
  * direction of a modulation, the modulations lasting more than one instant,
  * the bands, the stability after a start-up, the daily limits and the deep
  * decreases, each group only when the data ask for it, and in the form
  * selected by the bits TightRules, TightRamp and TightCuts. Both forms of
  * each group describe the same schedules and differ in their continuous
  * relaxation only. */

 void generate_operating_rules( void );

 /// the rows of the bands of the output, (20)-(26)
 /** Writes the rows (20)-(26) of generate_abstract_constraints(), and,
  * if \p end_link, the rows (22) that define the ends \f$ e_t \f$ of the
  * modulations from \f$ m_t \f$; the formulations of the rules other than
  * the default one define \f$ e_t \f$ by the ends of their modulations
  * instead, and write (25) by the direction of the last step [see
  * build_compact_rows()]. If not \p keep_move only the rows (20) and (21)
  * are written, the band being kept and moved by the configurations of F3b
  * [see BandConfig]. */

 void build_band_rows( bool end_link , bool keep_move = true );

 /// the rows (29)-(32) of the deep decreases and their daily limit
 void build_deep_rows_f1( const std::vector< std::pair< Index , Index > > &
                          days );

 /// throws std::logic_error if a bit of the formulation \p wf of the rules
 /// needs a formulation that \p wf does not select [see
 /// generate_abstract_variables()]
 static void check_form_bits( int wf );

 /// the days, as [ first , past-the-end ) intervals of instants
 std::vector< std::pair< Index , Index > > day_ranges( void ) const;

 /// the weeks, as [ first , past-the-end ) intervals of instants
 std::vector< std::pair< Index , Index > > week_ranges( void ) const;

 /// the periods of \p len instants (the whole horizon if \p len is 0), as
 /// [ first , past-the-end ) intervals of instants
 std::vector< std::pair< Index , Index > > periods( Index len ) const;

 /// the rows (68), (68') of the deep decrease done in a downward
 /// modulation [see deep_once()]
 void build_deep_once_rows( void );

 /// the rows (70), which bound the deep decreases from above with the
 /// indicators of (29)-(31)
 void build_deep_bound_rows( void );

 /// the weekly limits on the start-ups of the rules that have no labels
 /// of them, as rows on \f$ v_t \f$ in StartUpsPerWeekConst
 void build_week_rows( void );

 /// the variables of the formulations of the rules but the default one
 void generate_form_variables( void );

 /// the rows of the formulations of the rules but the default one
 void build_form_rows( void );

 /// the rows of F0, F2, F3a, F4, F2A and JZ
 void build_compact_rows( void );

 /// the rows of F5, F6 and F7
 void build_graph_rows( void );

 /// the copies of the rules on the runs of the thermal part [see RunRules],
 /// and their Variable
 void generate_copy_variables( void );

 /// the rows of the bits RunReach, RunRules, BandPersp and CasePersp
 void build_run_rows( void );

 /// the Variable of the copies of the rules from a schedule [see
 /// set_form_solution()]
 void set_copy_solution( void );

 /// the largest moves of the output that the rules allow from \p s0 to
 /// every later instant, upwards if \p upw and downwards otherwise, from a
 /// stable state at \p s0 whose next \p lk0 instants can have no step (the
 /// full and the stability ramps, the stability and the longest modulation;
 /// not the daily limits, nor the bands, which can only make them smaller):
 /// the entry \p j is the one to \p s0 + \p j, j = 0 , ... , \p len (to
 /// T - 1 if \p len < 0 or the horizon ends before)
 std::vector< double > rules_reach_all( int s0 , int lk0 , bool upw ,
                                        int len = -1 ) const;

 /// the next group of rows of the formulations of the rules but the default
 /// one: a new one while the rows are generated, the same one again while
 /// they are compared [see ThermalUnitBlock::update_rows()]
 std::vector< FRowConstraint > & form_group( void );

 /// the rows of a group, each as its terms and its two sides, before they
 /// are written [see add_form_rows()]
 using StagedRows = std::vector< std::tuple< LinearFunction::v_coeff_pair ,
                                             double , double > >;

 /// writes \p rows in the next group of rows [see form_group()] and
 /// registers it with \p name, if it has any row: the group is sized
 /// before the rows are written, so that no row moves
 void add_form_rows( StagedRows && rows , std::string && name );

/*--------------------------------------------------------------------------*/
 /// a node of the label graph of F5, F6 and F7
 /** The node of an on-state ( \p on ) or of an off-state at \p t, with the
  * run-length (or the off time) \p tau, capped at the minimum up (down)
  * time, and the label \p lab of NuclearRules; \p q is the index of the
  * output in \f$ Q_t \f$ in F7, -1 otherwise. The source is the node at
  * \p t = -1, the state before the horizon. */
 struct LGNode {
  int t;
  bool on;
  Index tau;
  Index lab;
  int q;
  };

 /// an arc of the label graph of F5, F6 and F7
 /** From the node \p from at \p t - 1 to the node \p to at \p t:
  * \p kind is 0 for a move, 1 for a restart, 2 for a shut-down and 3 for an
  * idle instant; for a move, \p tag is that of NuclearRules::on_moves(),
  * \p start and \p ends say whether it starts and ends a modulation, and
  * [ - \p wdn , \p wup ] is its window; [ \p lo , \p hi ] is the range
  * of the landing power that the rules give (the band of a restart),
  * \p band the band of the landing label, and \p pland and \p pdep are
  * the positions of the landing and departure power of the arc in F5 and
  * F6, -1 if there is none. */
 struct LGArc {
  Index from;
  Index to;
  char kind;
  Index t;
  int tag;
  bool start;
  bool ends;
  Index band;
  double wup;
  double wdn;
  double lo;
  double hi;
  int pland;
  int pdep;
  };

 /// builds the label graph of F5, F6 or F7 from the current data
 /** Fills \p nodes and \p arcs with the graph of the formulation of the
  * rules, pruned of the nodes that reach no node at the last instant, and,
  * for F7, \p Q with the outputs \f$ Q_t \f$; throws std::logic_error if
  * the graph is larger than the limit of the formulation. With \p
  * automaton, the graph is instead the automaton of the modulations of
  * F2A [see automaton_rules()]: its nodes are the on-nodes of the labels
  * only, with no run length, and its arcs the moves, whatever the
  * commitment. */
 void build_label_graph( std::vector< LGNode > & nodes ,
                         std::vector< LGArc > & arcs ,
                         std::vector< std::vector< double > > & Q ,
                         bool automaton = false ) const;

 /// the rules of the automaton of the modulations of F2A
 /** Those of rules_of() with only the counter of the modulations of the
  * day, by direction, without the deep decreases, the bands and the
  * stability after a start-up, and with the steps always counted up to
  * \f$ \min\{ L^M , T + 1 \} \f$: they only depend on the data that
  * cannot change once the unit is loaded, hence so does the automaton. */
 NuclearRules automaton_rules( void ) const;

 /// the values of the auxiliary Variable of the formulation of the rules
 /** Called by set_solution(): from the active power, the commitment, the
  * modulation steps and their directions, the deep decreases and the bands,
  * sets the Variable of the formulation of the rules [see
  * set_solution()]. */
 void set_form_solution( void );

 /// the path of the label graph of a schedule, empty if there is none
 std::vector< Index > label_graph_path( void ) const;

 /// separate the tight rows of the operating rules
 /** Adds the tight rows of TightRules that the current values of the
  * Variable violate, as the ThermalUnitBlock does with the Perspective Cuts
  * (whose separation this method calls first). Only the three families
  * written on the start Variable are separated, each row at most once, and
  * only if the bits TightRules and TightCuts are both on; with TightCuts off
  * they are written by generate_operating_rules() and this method has
  * nothing of its own to do. With F2, F3a, F3b and F2A and the bit
  * TightCuts it separates instead the rows of the stability and of the
  * longest modulation that the current values violate, each at most once;
  * since these rows describe the schedules, the :MILPSolver has to call it
  * also at its integer solutions. */

 void generate_dynamic_constraints( Configuration * dycc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// the number of Variable appended to the Objective [see generate_objective]
 Index objective_tail( void ) const override { return( f_obj_ntail ); }

 /// the bits of the formulation int that ThermalUnitBlock and this class
 /// read
 int form_bits( void ) const override {
  return( FormBits | NuclearFormBits );
  }

 /// the Variable appended to the Objective with the costs of the rules
 DQuadFunction::v_coeff_triple objective_tail_terms( void ) override;

 /// folds a change of the appended coefficients into the costs they come
 /// from [see set_down_modulation_costs()], whatever their sign [see
 /// check_rule_costs()], issuing their Modification by \p par; a quadratic
 /// term has been refused by ThermalUnitBlock::handle_objective_change()
 void objective_tail_change( const DQuadFunction * qf , Index first ,
                             Index last , ModParam par ) override;

/*--------------------------------------------------------------------------*/
 /// changes one of the three costs of the operating rules
 /** The common guts of set_down_modulation_costs(),
  * set_deep_decrease_costs() and set_down_modulation_start_costs(): \p cost
  * is the vector of the costs, \p pos the position at which its
  * coefficients start in the tail of the Objective (f_obj_ntail if the
  * unit has no such term), \p type the type of the Modification to issue
  * and \p who the name of the public setter, which the messages of the
  * exceptions begin with. A negative value is refused [see
  * check_rule_costs()] before anything changes, unless \p from_objective
  * says that it comes from the Objective [see objective_tail_change()]. */

 void guts_of_set_rule_costs( MF_dbl_sp values , Range rng ,
                              std::vector< double > & cost , Index pos ,
                              int type , ModParam issuePMod ,
                              ModParam issueAMod , const std::string & who ,
                              bool from_objective = false );

/*--------------------------------------------------------------------------*/
 /// changes the modulation ramp up (\p up) or down at a subset of the
 /// instants [see set_modulation_ramp_up(), set_modulation_ramp_down()]
 void set_modulation_ramp( MF_dbl_sp values , Subset && subset ,
                           bool ordered , bool up , ModParam issuePMod ,
                           ModParam issueAMod );

 /// the same at the instants of a Range
 void set_modulation_ramp( MF_dbl_sp values , Range rng , bool up ,
                           ModParam issuePMod , ModParam issueAMod );

 /// what the four setters of the modulation ramps share, on the sorted
 /// instants \p ts and their \p values: the check, the change of the data
 /// and of the rows, and whether the physical Modification, whose name
 /// \p fn the messages begin with, is to be issued
 bool guts_of_set_modulation_ramp( MF_dbl_sp values , const Subset & ts ,
                                   bool up , const std::string & fn ,
                                   ModParam issuePMod , ModParam issueAMod );

/*--------------------------------------------------------------------------*/
 /// what the two guts_of_set_rule_costs() share, on the sorted instants
 /// \p ts and their \p values: the checks, the change of the data and of
 /// the Objective (by \p rng if it is not nullptr, by \p ts otherwise),
 /// and whether the physical Modification is to be issued
 bool guts_of_rule_costs( MF_dbl_sp values , const Subset & ts ,
                          const Range * rng , std::vector< double > & cost ,
                          Index pos , int type , ModParam issuePMod ,
                          ModParam issueAMod , const std::string & who ,
                          bool from_objective );

/*--------------------------------------------------------------------------*/
 /// changes one of the three costs at the instants of a Subset
 /** The Subset version of guts_of_set_rule_costs(), with the same
  * parameters. */

 void guts_of_set_rule_costs( MF_dbl_sp values , Subset && subset ,
                              bool ordered , std::vector< double > & cost ,
                              Index pos , int type , ModParam issuePMod ,
                              ModParam issueAMod , const std::string & who ,
                              bool from_objective = false );

/*--------------------------------------------------------------------------*/
 /// throws std::invalid_argument, a std::logic_error, with the message
 /// beginning with \p who if one of the first \p n \p values is negative
 /** The costs of the operating rules given to the setters are
  * nonnegative. A coefficient changed in the Objective is not checked [see
  * objective_tail_change()]: a decomposition (a Lagrangian dual, a
  * proximal heuristic) writes the prices of its linking rows there, which
  * may make it negative, and so it is in the data that serialize() writes
  * and check_data_consistency() accepts. The dynamic programs pay it only
  * at the moves,
  * and so do the rows of every formulation [see (70) in
  * generate_abstract_constraints()]. */

 static void check_rule_costs( MF_dbl_sp values , Index n ,
                               const std::string & who );

 /// for a cost of the rules of kind \p type that the unit does not have:
 /// true if the first \p n \p values are all 0, which changes nothing;
 /// false if the Objective has the term [see generate_objective()], at
 /// the position \p pos of its tail, or if it is not generated yet and
 /// the Variable of the term exist or are not generated yet, the cost
 /// being then given; std::logic_error, beginning with \p who, otherwise,
 /// the cost having to stay 0

 bool absent_rule_cost( MF_dbl_sp values , Index n , Index pos , int type ,
                        const std::string & who ) const;

 /// the position of the costs of the downward steps in the tail of the
 /// Objective, f_obj_ntail if the unit has no such term
 Index mod_cost_pos( void ) const;

 /// the position of the costs of the deep decreases in the tail of the
 /// Objective, f_obj_ntail if the unit has no such term
 Index deep_cost_pos( void ) const;

 /// the position of the costs of the downward modulations in the tail of
 /// the Objective, f_obj_ntail if the unit has no such term
 Index start_cost_pos( void ) const;

 /// calls \p f on each static Variable of the rules that a
 /// NuclearUnitBlockSolution does not save by name (i.e., but
 /// \f$ m_t \f$, \f$ d_t \f$, \f$ \delta_t \f$, \f$ \delta'_t \f$ and
 /// \f$ \delta''_t \f$), group by group in the order they were generated
 /// [see add_rule_group()]
 template< class F >
 void for_each_rule_variable( F f ) const {
  for( const auto i : v_rule_groups )
   if( auto g = get_static_variable_v< ColVariable >( i ) )
    for( auto & x : *g )
     f( x );
  }

 /// adds the group \p v of static Variable of the rules, named \p name,
 /// which a NuclearUnitBlockSolution saves with the others of
 /// for_each_rule_variable()
 void add_rule_group( std::vector< ColVariable > & v , std::string name ) {
  v_rule_groups.push_back( get_number_static_variables() );
  add_static_variable( v , std::move( name ) );
  }

 /// the band of InitialPower, 0, 1 or 2 here (1, 2 and 3 in the text),
 /// the lowest one at a breakpoint [see NuclearRules::band_of()]
 Index initial_band( void ) const {
  return( NuclearRules::band_of( v_power_bands , f_InitialPower ) );
  }

 /// the first instant that may have a deep decrease, 0 for a unit on
 /// before the horizon and 1 otherwise
 Index first_deep_instant( void ) const {
  return( ( f_InitUpDownTime > 0 ) ? 0 : 1 );
  }

 /// the power of the unit at instant -1: InitialPower if the unit is on
 /// before the horizon, 0 if it is off (InitialPower is then ignored)
 double power_before( void ) const {
  return( ( f_InitUpDownTime > 0 ) ? f_InitialPower : 0 );
  }

 /// the big-M of the full ramp up at t: D+_t + max{ D-_t , SD_t }
 double full_ramp_up_M( Index t ) const {
  return( v_DeltaRampUp[ t ] +
          std::max( v_DeltaRampDown[ t ] , v_ShutDownLimit[ t ] ) );
  }

 /// the big-M of the full ramp down at t: D-_t + max{ D+_t , SU_t }
 double full_ramp_down_M( Index t ) const {
  return( v_DeltaRampDown[ t ] +
          std::max( v_DeltaRampUp[ t ] , v_StartUpLimit[ t ] ) );
  }

 /// the constant of the row of the full ramp up at t, whichever its form
 /** The constant that the row of the full ramp up at t carries, which is
  * full_ramp_up_M() with the default form and the (smaller) one of the
  * stable instant, \f$ \Delta^+_t + \Delta^{M-}_t \f$, with TightRamp
  * [see (10) and (12) in generate_abstract_constraints()]. */

 double full_ramp_up_const( Index t ) const {
  return( f_tight_ramp ? v_DeltaRampUp[ t ] + v_modulation_ramp_down[ t ]
                       : full_ramp_up_M( t ) );
  }

 /// the constant of the row of the full ramp down at t, whichever its form
 double full_ramp_down_const( Index t ) const {
  return( f_tight_ramp ? v_DeltaRampDown[ t ] + v_modulation_ramp_up[ t ]
                       : full_ramp_down_M( t ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

//-------------------------------- data -------------------------------------

 /// the vector of modulation delta ramp up
 std::vector< double > v_modulation_ramp_up;

 /// the vector of modulation delta ramp down
 std::vector< double > v_modulation_ramp_down;

 /// the initial modulation value
 int f_initial_modulation;

 /// the minimum allowed modulation interval
 int f_modulation_interval;

 /// the maximum number of instants of a modulation
 Index f_max_modulation_length{ 1 };

 /// the instants of stability that follow a start-up
 Index f_stability_after_start{};

 /// the two breakpoints of the bands of the output, empty if not banded
 std::vector< double > v_power_bands;

 /// the maximum number of modulations per day, -1 if unlimited
 int f_modulations_per_day{ -1 };

 /// the maximum number of start-ups per day, -1 if unlimited
 int f_start_ups_per_day{ -1 };

 /// the maximum number of deep decreases per day, -1 if unlimited
 int f_deep_decreases_per_day{ -1 };

 /// the number of instants of a day, 0 if the horizon is a single day
 Index f_day_length{ 0 };

 /// the maximum number of start-ups per week, -1 if unlimited
 int f_start_ups_per_week{ -1 };

 /// the WeekLength of the data, 0 if not given [see get_week_length()]
 Index f_week_length{ 0 };

 /// DeepDecreaseCount: 0 every instant, 1 once per downward modulation
 int f_deep_decrease_count{ 0 };

 /// the cost of a downward modulation (empty if 0)
 std::vector< double > v_down_mod_start_cost;

 /// the cost of the downward modulation steps (empty if 0)
 std::vector< double > v_down_modulation_cost;

 /// the deep-decrease threshold (empty if there are no deep decreases)
 std::vector< double > v_deep_threshold;

 /// the deep-decrease gradient (empty if there are no deep decreases)
 std::vector< double > v_deep_gradient;

 /// the cost of a deep decrease (empty if 0)
 std::vector< double > v_deep_cost;

 /// the number of Variable appended to the Objective
 Index f_obj_ntail = 0;

 /// true if the Objective has the term of the costs of the downward steps
 /// [see generate_objective()]
 bool f_mod_cost_in_obj = false;

 /// true if the Objective has the term of the costs of the deep decreases
 bool f_deep_cost_in_obj = false;

 /// true if the Objective has the term of the costs of the starts of the
 /// downward modulations
 bool f_start_cost_in_obj = false;

 /// true if the operating rules use their tight rows [see TightRules]
 bool f_tight_rules = false;

 /// true if the full ramp uses its tight big-M [see TightRamp]
 bool f_tight_ramp = false;

 /// true if the tight rows are separated rather than written [see TightCuts]
 bool f_tight_cuts = false;

 /// which of the tight rows have been separated already, three per instant
 std::vector< char > v_cut_done;

 /// true if the rows of F2 on the stability and on the longest modulation
 /// are separated rather than written [see TightCuts]
 bool f_window_cuts = false;

 /// the rows of F2 on the stability and on the longest modulation, with
 /// the bit TightCuts: the coefficients and the right-hand side of each
 /// (all are <= rows), and whether it has been separated already
 std::vector< std::pair< LinearFunction::v_coeff_pair , double > >
                                                          v_window_rows;
 std::vector< char > v_window_done;

 /// the formulation of the operating rules [see RulesFormMsk]
 int f_rules_form = F1Form;

 /// true if the stability after a start-up is written by the rows of single
 /// instants [see StartUpStabSingle]
 bool f_stab_single = false;

 /// true if the deep decreases are written by the rows of the default
 /// formulation [see DeepByF1Rows]
 bool f_deep_f1 = false;

 /// true if the reach rows are written [see ReachRows]
 bool f_reach = false;

 /// true if the runs of the network formulations are capped by the reach
 /// of the rules [see RunReach]
 bool f_run_reach = false;

 /// true if the rows of F2 are copied on the private outputs of the network
 /// formulations [see RunRules]
 bool f_run_rules = false;

 /// true if the perspective cuts are written on the bands [see
 /// BandPersp]
 bool f_band_persp = false;

 /// true if the bands are written by configurations [see
 /// BandConfig]
 bool f_band_config = false;

 /// true if the coupled rows of the stability are written [see
 /// CoupledStab]
 bool f_coupled_stab = false;

 /// true if the perspective cuts are written on the cases of the move [see
 /// CasePersp]
 bool f_case_persp = false;

 /// true if the starts and the ends are continuous [see
 /// ContStartEnd]
 bool f_cont_se = false;

 /// true if F1 has the rows of F1Strong [see there]
 bool f_f1_strong = false;

 /// the indices of the groups of static Variable of the rules that a
 /// NuclearUnitBlockSolution does not save by name [see add_rule_group()]
 std::vector< Index > v_rule_groups;

 /// a copy of the rules [see RunRules]: the positions in
 /// v_Y_plus of its runs, its first and last instant \p a and \p b (the
 /// first instant on and the last instant on of its runs), its family
 /// (0 the runs, or the start-ups, 1 the shut-downs) and the position
 /// \p v0 of its instant \p a in the Variable of the copies, which have
 /// one entry per instant a , ... , b of each copy
 struct RunCopy {
  std::vector< Index > runs;
  Index a;
  Index b;
  int fam;
  Index v0;
  };

 /// the copies of the rules [see RunRules]
 std::vector< RunCopy > v_copies;

 /// the instants at which F2, F3a and F4 split the downward cases for the
 /// deep decreases
 std::vector< Index > v_split_t;

 /// a modulation of F4: its direction (1 downwards), its first step, its
 /// number of steps and whether the horizon cuts it
 struct ModRun {
  int dn;
  Index a;
  Index k;
  bool cut;
  };

 /// the modulations of F4, one per Variable of v_run
 std::vector< ModRun > v_runs;

 /// the nodes of the label graph of F5, F6 and F7
 std::vector< LGNode > v_lg_nodes;

 /// the arcs of the label graph of F5, F6 and F7
 std::vector< LGArc > v_lg_arcs;

 /// the outputs \f$ Q_t \f$ of F7
 std::vector< std::vector< double > > v_lg_q;

 /// the nodes of the automaton of the modulations of F2A
 std::vector< LGNode > v_ma_nodes;

 /// the arcs of the automaton of the modulations of F2A
 std::vector< LGArc > v_ma_arcs;

 /// the position of the next group of rows in v_form_rows while the rows
 /// are compared [see form_group()]
 Index f_form_group = 0;

//----------------------------- Variable ------------------------------------

 /// the modulation (binary) variables
 std::vector< ColVariable > v_modulation;

 /// the downward modulation (binary) variables, if the direction matters
 std::vector< ColVariable > v_modulation_down;

 /// the modulation start ( [ 0 , 1 ] ) variables, if needed
 std::vector< ColVariable > v_modulation_start;

 /// the band of the output, three binaries per instant, if banded
 std::vector< ColVariable > v_band;

 /// the end of a modulation, one ( [ 0 , 1 ] ) variable per instant, if
 /// the bands need it
 std::vector< ColVariable > v_modulation_end;

 /// the deep-decrease (binary) variables, and the two auxiliary ones
 std::vector< ColVariable > v_deep;
 std::vector< ColVariable > v_deep_drop;
 std::vector< ColVariable > v_deep_low;

 /// the variables \f$ h_t \in [ 0 , 1 ] \f$, 1 if the downward modulation
 /// in progress at \f$ t \f$ has had its deep decrease before \f$ t \f$
 /// [see deep_once()]
 std::vector< ColVariable > v_deep_done;

 /// the starts \f$ s^+_t \f$, \f$ s^-_t \f$ of the upward and downward
 /// modulations (F0, F2, F3a, F2A, JZ), and \f$ s^-_t \f$ alone in the
 /// other formulations if the downward modulations have a cost
 std::vector< ColVariable > v_mod_start_up;
 std::vector< ColVariable > v_mod_start_dn;

 /// the ends \f$ f^+_{t+1} \f$, \f$ f^-_{t+1} \f$ of the upward and
 /// downward modulations whose last step is at \f$ t \f$, in position
 /// \f$ t \f$ (F0, F2), only \f$ f^\pm_T \f$ in F3a
 std::vector< ColVariable > v_mod_end_up;
 std::vector< ColVariable > v_mod_end_dn;

 /// the move \f$ \sigma_t \f$ of a stable instant, the last steps
 /// \f$ \xi^\pm_t \f$, the output at a start-up \f$ \pi^{su}_t \f$
 /// and before a shut-down \f$ \pi^{sd}_t \f$ (F2, F3a, F4; the last
 /// two for \f$ t \geq t_0 \f$, in position \f$ t - t_0 \f$)
 std::vector< ColVariable > v_stable_move;
 std::vector< ColVariable > v_last_up;
 std::vector< ColVariable > v_last_dn;
 std::vector< ColVariable > v_start_power;
 std::vector< ColVariable > v_stop_power;

 /// the split of the downward cases for the deep decreases at the instants
 /// of v_split_t: \f$ \phi^d \f$, \f$ \phi^n \f$, \f$ g^d \f$,
 /// \f$ g^h \f$, \f$ g^s \f$ and \f$ \xi^d \f$, \f$ \xi^h \f$,
 /// \f$ \xi^s \f$ (F2, F3a, F4)
 std::vector< ColVariable > v_full_deep;
 std::vector< ColVariable > v_full_nodeep;
 std::vector< ColVariable > v_last_deep;
 std::vector< ColVariable > v_last_high;
 std::vector< ColVariable > v_last_small;
 std::vector< ColVariable > v_xi_deep;
 std::vector< ColVariable > v_xi_high;
 std::vector< ColVariable > v_xi_small;

 /// the modulations \f$ z_r \f$ of F4 [see v_runs]
 std::vector< ColVariable > v_run;

 /// the configurations \f$ x^{\mu k}_t \f$ of F3b, in position
 /// \f$ ( 3 \mu + k ) T + t \f$, the changes of band at a last step
 /// upwards from the band \f$ k = 0 , 1 \f$ (position \f$ k T + t \f$)
 /// and downwards from the band \f$ k = 1 , 2 \f$ (position \f$ ( k - 1 )
 /// T + t \f$), and the band of a start-up and of a shut-down at \f$ t
 /// \geq t_0 \f$ (position \f$ k ( T - t_0 ) + t - t_0 \f$) [see
 /// BandConfig]
 std::vector< ColVariable > v_band_cfg;
 std::vector< ColVariable > v_band_up;
 std::vector< ColVariable > v_band_dn;
 std::vector< ColVariable > v_band_su;
 std::vector< ColVariable > v_band_sd;

 /// the Variable of the copies of the rules [see RunRules],
 /// one per instant of each copy [see RunCopy]: the steps, the starts and
 /// the ends (in position t the end \f$ f_{t+1} \f$) upwards and
 /// downwards, the move of a stable instant, the last steps, the output at
 /// a start-up and before a shut-down of the runs of the copy (0 where the
 /// copy has none)
 std::vector< ColVariable > v_cp_mod_up;
 std::vector< ColVariable > v_cp_mod_dn;
 std::vector< ColVariable > v_cp_start_up;
 std::vector< ColVariable > v_cp_start_dn;
 std::vector< ColVariable > v_cp_end_up;
 std::vector< ColVariable > v_cp_end_dn;
 std::vector< ColVariable > v_cp_stable;
 std::vector< ColVariable > v_cp_last_up;
 std::vector< ColVariable > v_cp_last_dn;
 std::vector< ColVariable > v_cp_start_power;
 std::vector< ColVariable > v_cp_stop_power;

 /// the flows \f$ y_a \f$ on the arcs of the label graph (F5, F6, F7), the
 /// landing and the departure power of the arcs (F5, F6)
 std::vector< ColVariable > v_arc;
 std::vector< ColVariable > v_arc_land;
 std::vector< ColVariable > v_arc_dep;

 /// the flows on the arcs of the automaton of the modulations (F2A)
 std::vector< ColVariable > v_ma_flow;

//---------------------------- Constraint -----------------------------------

 /// the Modulation RampUp time constraints
 std::vector< FRowConstraint > Modulation_RampUp_Constraints;

 /// the Modulation RampDown time constraints
 std::vector< FRowConstraint > Modulation_RampDown_Constraints;

 /// the NoDownModulation constraints
 std::vector< FRowConstraint > NoDownModulation;

 /// the NoStartUpModulation constraints
 std::vector< FRowConstraint > NoStartUpModulation;

 /// the Modulation constraints constraints proper
 std::vector< FRowConstraint > ModulationConst;

 /// d_t <= m_t, if the direction matters
 std::vector< FRowConstraint > DownModulationLink;

 /// the same direction along a modulation, if L^M > 1
 std::vector< FRowConstraint > ModulationSameDirection;

 /// the full ramp up / down but at the last step of a modulation, if L^M > 1
 std::vector< FRowConstraint > Modulation_FullRampUp;
 std::vector< FRowConstraint > Modulation_FullRampDown;

 /// the stability after a modulation, if L^M > 1
 std::vector< FRowConstraint > ModulationStability;

 /// with the tight rules, at most one start in any tau^M instants
 std::vector< FRowConstraint > ModulationStartsApart;

 /// with the tight rules, no start in the tau^M - 1 instants after the end
 /// of a modulation
 std::vector< FRowConstraint > ModulationEndStarts;

 /// the stability after a start-up, if there is any:
 /// StartUpStability[ t ] has the rows of a start-up at t
 std::vector< std::vector< FRowConstraint > > StartUpStability;

 /// the stability after a start-up past the minimum up time, if
 /// tau^v > tau^+ (in F1)
 std::vector< FRowConstraint > StartUpStabilityBack;

 /// the maximum length of a modulation, if L^M > 1
 std::vector< FRowConstraint > ModulationMaxLength;

 /// with the tight rules, each step belongs to a modulation started in the
 /// last L^M instants
 std::vector< FRowConstraint > ModulationStepStarted;

 /// s^M_t >= m_t - m_{t-1}, if needed
 std::vector< FRowConstraint > ModulationStartLink;

 /// the daily limits on the modulations, the start-ups and the deep
 /// decreases, one per day
 std::vector< FRowConstraint > ModulationsPerDayConst;
 std::vector< FRowConstraint > StartUpsPerDayConst;
 std::vector< FRowConstraint > DeepDecreasesPerDayConst;

 /// the weekly limits on the start-ups, one per week
 std::vector< FRowConstraint > StartUpsPerWeekConst;

 /// the start of a downward modulation, s^-_t >= d_t - d_{t-1} (F1)
 std::vector< FRowConstraint > DownModStartLink;

 /// the deep decrease done in the downward modulation, (68) and (68')
 std::vector< FRowConstraint > DeepOnceConst;

 /// the deep decreases bounded from above, (70)
 std::vector< FRowConstraint > DeepBoundConst;

 /// the definition of the deep decreases
 std::vector< FRowConstraint > DeepLowConst;
 std::vector< FRowConstraint > DeepDropConst;
 std::vector< FRowConstraint > DeepLinkConst;

 /// a deep decrease is a downward modulation step, with the tight rows
 std::vector< FRowConstraint > DeepDownLink;

 /// the bands of the output: one band per on instant, the output in it,
 /// the band unchanged but at the end of a modulation, and the end of a
 /// modulation moving it to the adjacent one
 std::vector< FRowConstraint > BandChoice;
 std::vector< FRowConstraint > BandPower;
 /// (the last three have the rows of instant t in their entry [ t ])
 std::vector< std::vector< FRowConstraint > > BandKeep;
 std::vector< std::vector< FRowConstraint > > BandMove;
 std::vector< std::vector< FRowConstraint > > ModulationEndLink;

 /// the tight rows that have been separated, or the rows of F2 on the
 /// stability and on the longest modulation [see TightCuts]
 std::list< FRowConstraint > Nuclear_cuts;

 /// the groups of rows of the formulations of the rules other than the
 /// default one, in the order in which they are written
 std::deque< std::vector< FRowConstraint > > v_form_rows;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

private:

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/
 /// register the methods in the methods factory

 static void static_initialization( void )
 {
  register_method< NuclearUnitBlock , MF_dbl_sp , Subset && , bool >(
   "NuclearUnitBlock::set_modulation_ramp_up" ,
   & NuclearUnitBlock::set_modulation_ramp_up );

  register_method< NuclearUnitBlock , MF_dbl_sp , Range >(
   "NuclearUnitBlock::set_modulation_ramp_up" ,
   & NuclearUnitBlock::set_modulation_ramp_up );

  register_method< NuclearUnitBlock , MF_dbl_sp , Subset && , bool >(
   "NuclearUnitBlock::set_modulation_ramp_down" ,
   & NuclearUnitBlock::set_modulation_ramp_down );

  register_method< NuclearUnitBlock , MF_dbl_sp , Range >(
   "NuclearUnitBlock::set_modulation_ramp_down" ,
   & NuclearUnitBlock::set_modulation_ramp_down );

  register_method< NuclearUnitBlock , MF_dbl_sp , Subset && , bool >(
   "NuclearUnitBlock::set_down_modulation_costs" ,
   & NuclearUnitBlock::set_down_modulation_costs );

  register_method< NuclearUnitBlock , MF_dbl_sp , Range >(
   "NuclearUnitBlock::set_down_modulation_costs" ,
   & NuclearUnitBlock::set_down_modulation_costs );

  register_method< NuclearUnitBlock , MF_dbl_sp , Subset && , bool >(
   "NuclearUnitBlock::set_deep_decrease_costs" ,
   & NuclearUnitBlock::set_deep_decrease_costs );

  register_method< NuclearUnitBlock , MF_dbl_sp , Range >(
   "NuclearUnitBlock::set_deep_decrease_costs" ,
   & NuclearUnitBlock::set_deep_decrease_costs );

  register_method< NuclearUnitBlock , MF_dbl_sp , Subset && , bool >(
   "NuclearUnitBlock::set_down_modulation_start_costs" ,
   & NuclearUnitBlock::set_down_modulation_start_costs );

  register_method< NuclearUnitBlock , MF_dbl_sp , Range >(
   "NuclearUnitBlock::set_down_modulation_start_costs" ,
   & NuclearUnitBlock::set_down_modulation_start_costs );

  // k identical copies of this unit, as for ThermalUnitBlock [see
  // ThermalUnitBlock::static_initialization()], under a name of its own,
  // since a consumer looks the name up by the exact class of the Block

  register_method< NuclearUnitBlock , double >(
   "NuclearUnitBlock::replicate" , & NuclearUnitBlock::replicate );
 }

/*--------------------------------------------------------------------------*/
/*--------------------- Methods for handling Solution ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling Solution
 *  @{ */

 /// extends ThermalUnitBlock::get_Solution() with the modulation
 /** Extends ThermalUnitBlock::get_Solution() to also save the modulation
  * indicators and, where they exist, the downward ones and the three
  * deep-decrease indicators, which go with the commitment (bit 1 of the
  * Configuration, i.e., wsol & 2) since they are the same kind of
  * information. */

 Solution * get_Solution( Configuration * solc = nullptr ,
                          bool emptys = true ) override;

/*--------------------------------------------------------------------------*/
 /// return the "appropriate" NuclearUnitBlockSolution

 UnitBlockSolution * new_Solution( void ) const override;

/** @} ---------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

};  // end( class( NuclearUnitBlock ) )

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS NuclearUnitBlockMod ------------------------*/
/*--------------------------------------------------------------------------*/

/// Derived class from Modification for modifications to a NuclearUnitBlock
class NuclearUnitBlockMod : public ThermalUnitBlockMod {

 public:

 /// Public enum for the types of NuclearUnitBlockMod
 enum NUB_mod_type {
  eSetModDP = eTUBModLastParam , ///< set modulation delta ramp up
  eSetModDM ,                     ///< set modulation delta ramp down
  eSetModCost ,                   ///< set the cost of a downward step
  eSetDeepCost ,                  ///< set the cost of a deep decrease
  eSetModStartCost ,              ///< set the cost of a downward modulation
  eNUBModLastParam  ///< first allowed parameter value for derived classes
  /**< Convenience value to easily allow derived classes to extend the set of
   * types of NuclearUnitBlockMod. */
  };

 /// what a Modification of the given type changes
 /** What a Modification of the given type changes of the model [see
  * Modification::ModConcern], which is what changes() says and what the
  * methods that issue it ask before issuing it [see Observer::issue_pmod()].
  * When it is not known for sure that a datum only enters the sides of the
  * Constraint, its change is said to be one of the Constraint. */

 static ModConcern changes_of( int type ) {
  switch( type ) {
   case( eSetModDP ):
   case( eSetModDM ):
    return( ePhysCns );
   case( eSetModCost ):
   case( eSetDeepCost ):
   case( eSetModStartCost ):
    return( ePhysObj );
   default:
    return( ThermalUnitBlockMod::changes_of( type ) );
   }
  }

 /// Constructor, takes the NuclearUnitBlock and the type
 NuclearUnitBlockMod( NuclearUnitBlock * fblock , int type )
  : ThermalUnitBlockMod( fblock , type ) {
  set_changes( changes_of( type ) );
  }

 /// Destructor, does nothing
 virtual ~NuclearUnitBlockMod() override = default;

 /// prints the NuclearUnitBlockMod: the types of ThermalUnitBlockMod as
 /// ThermalUnitBlockMod::print() does, the others here
 void print( std::ostream & output ) const override {
  if( f_type < eTUBModLastParam ) {
   ThermalUnitBlockMod::print( output );
   return;
   }
  output << "NuclearUnitBlockMod[" << this << "]: ";
  switch( f_type ) {
   case( eSetModDP ):
    output << "set modulation delta ramp up";
    break;
   case( eSetModDM ):
    output << "set modulation delta ramp down";
    break;
   case( eSetModCost ):
    output << "set the cost of a downward step";
    break;
   case( eSetDeepCost ):
    output << "set the cost of a deep decrease";
    break;
   case( eSetModStartCost ):
    output << "set the cost of a downward modulation";
    break;
   default:;
   }
  }
 }; // end( class( NuclearUnitBlockMod ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS NuclearUnitBlockRngdMod ----------------------*/
/*--------------------------------------------------------------------------*/
/// derived from NuclearUnitBlockMod for "ranged" changes in a nuclear unit

class NuclearUnitBlockRngdMod : public NuclearUnitBlockMod {

 public:

 /// constructor: takes the NuclearUnitBlock, the type, and the range
 NuclearUnitBlockRngdMod( NuclearUnitBlock * fblock , int type ,
                          Block::Range rng )
  : NuclearUnitBlockMod( fblock , type ) , f_rng( rng ) {}

 /// destructor, does nothing
 virtual ~NuclearUnitBlockRngdMod() override = default;

 /// accessor to the range
 Block::c_Range & rng( void ) const { return( f_rng ); }

 protected:

 /// prints the NuclearUnitBlockRngdMod
 void print( std::ostream & output ) const override {
  NuclearUnitBlockMod::print( output );
  output << "[ " << f_rng.first << ", " << f_rng.second << " )" << std::endl;
  }

 Block::Range f_rng;  ///< the range

 };  // end( class( NuclearUnitBlockRngdMod ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS NuclearUnitBlockSbstMod ---------------------*/
/*--------------------------------------------------------------------------*/
/// derived from NuclearUnitBlockMod for "subset" changes in a nuclear unit

class NuclearUnitBlockSbstMod : public NuclearUnitBlockMod {

 public:

 /// constructor: takes the NuclearUnitBlock, the type, and the subset
 NuclearUnitBlockSbstMod( NuclearUnitBlock * fblock , int type ,
                          Block::Subset && nms )
  : NuclearUnitBlockMod( fblock , type ) , f_nms( std::move( nms ) ) {}

 /// destructor, does nothing
 virtual ~NuclearUnitBlockSbstMod() override = default;

 /// accessor to the subset
 Block::c_Subset & nms( void ) const { return( f_nms ); }

 protected:

 /// prints the NuclearUnitBlockSbstMod
 void print( std::ostream &output ) const override {
  NuclearUnitBlockMod::print( output );
  output << "(# " << f_nms.size() << ")" << std::endl;
  }

 Block::Subset f_nms;  ///< the subset

 };  // end( class( NuclearUnitBlockSbstMod ) )

/*--------------------------------------------------------------------------*/
/*------------------ CLASS NuclearUnitBlockSolution ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a solution of a NuclearUnitBlock
/** The NuclearUnitBlockSolution class derives from ThermalUnitBlockSolution
 * and adds the solution information that a nuclear unit has and a thermal
 * one does not, i.e., the modulation indicators \f$ m_t \f$, the
 * downward ones \f$ d_t \f$ (if the direction matters) and the
 * three deep-decrease indicators (if there are deep decreases); the other
 * variables of the operating rules are derived from them [see
 * NuclearUnitBlock::set_solution()]. */

class NuclearUnitBlockSolution : public ThermalUnitBlockSolution
{
/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*------------------------------- FRIENDS ----------------------------------*/

 friend NuclearUnitBlock;  ///< make NuclearUnitBlock friend

/*--------- CONSTRUCTING AND DESTRUCTING NuclearUnitBlockSolution ----------*/

 /// constructor, it has nothing to do
 explicit NuclearUnitBlockSolution( void ) : ThermalUnitBlockSolution() {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void deserialize( const netCDF::NcGroup & group ) override final;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ~NuclearUnitBlockSolution() override = default;
 ///< destructor: it is virtual, and empty

/*----- METHODS DESCRIBING THE BEHAVIOR OF A NuclearUnitBlockSolution ------*/

 /// reads the Solution from the Variable of \p block
 /** Reads what ThermalUnitBlockSolution::read() does, the indicators
  * above and, as for the start-ups of the base class [see
  * ThermalUnitBlockSolution::get_start_up()], all the other Variable of
  * the rules (\f$ s^-_t \f$, \f$ h_t \f$, the bands, those of the
  * formulations other than the default one): write() derives them from
  * the indicators only where they are not saved, which is exact for one
  * schedule and not for a convex combination of several, whose rows
  * would then be violated and whose cost would not be that of the
  * combination. */

 void read( const Block * block ) override final;

 void write( Block * block ) override final;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// serialize a NuclearUnitBlockSolution into a netCDF::NcGroup
 /** Serialize a NuclearUnitBlockSolution into a netCDF::NcGroup. The format
  * is the one of ThermalUnitBlockSolution [cf.
  * ThermalUnitBlockSolution::serialize()], plus:
  *
  * - The variable "Modulation", of type netCDF::NcDouble and indexed over
  *   "TimeHorizon", holding the modulation indicators \f$ m_t \f$;
  *
  * - the variable "ModulationDown", with the same type and dimension,
  *   holding the downward indicators \f$ d_t \f$;
  *
  * - the variables "DeepDecrease", "DeepDrop" and "DeepLow", with the same
  *   type and dimension, holding \f$ \delta_t \f$, \f$ \delta'_t \f$ and
  *   \f$ \delta''_t \f$.
  *
  * Each of them is optional, and it is written only if it is saved [see
  * NuclearUnitBlock::get_Solution()]. The other Variable of the rules,
  * which the Solution also saves [see read()], are not serialized. */

 void serialize( netCDF::NcGroup & group ) const override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 NuclearUnitBlockSolution * scale( double factor ) const override;

 void sum( const Solution * solution , double multiplier ) override;

 NuclearUnitBlockSolution * clone( bool empty = false ) const override;

/*----------- METHODS FOR READING AND WRITING THE SOLUTION -----------------*/

 /// returns the deep-decrease indicators saved in this Solution
 /** Returns the deep-decrease indicators saved in this Solution, an empty
  * vector if they are not saved [see NuclearUnitBlock::get_Solution()]. */

 [[nodiscard]] const std::vector< double > & get_deep_decrease( void ) const {
  return( v_deep );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the deep-decrease indicators saved in this Solution
 /** Sets the deep-decrease indicators \f$ \delta_t \f$ saved in this
  * Solution, as set_modulation() does for \f$ m_t \f$; the two
  * indicators \f$ \delta'_t \f$ and \f$ \delta''_t \f$ are then
  * derived by write() [see NuclearUnitBlock::set_solution()]. */

 void set_deep_decrease( std::vector< double > && dd ) {
  v_deep = std::move( dd );
  }

/*--------------------------------------------------------------------------*/
 /// returns the modulation indicators saved in this Solution
 /** Returns the modulation indicators saved in this Solution, an empty
  * vector if they are not saved. */

 [[nodiscard]] const std::vector< double > & get_modulation( void ) const {
  return( v_modulation );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the modulation indicators saved in this Solution
 /** Sets the modulation indicators saved in this Solution, which is what a
  * Solver filling the Solution out of its own data structures uses [see
  * set_active_power() and the like in UnitBlockSolution]. */

 void set_modulation( std::vector< double > && m ) {
  v_modulation = std::move( m );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the downward modulation indicators saved in this Solution
 /** Returns the downward modulation indicators saved in this Solution, an
  * empty vector if they are not saved (in particular, if the direction of
  * the modulation does not matter for the NuclearUnitBlock). */

 [[nodiscard]] const std::vector< double > & get_modulation_down( void )
  const { return( v_modulation_down ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the downward modulation indicators saved in this Solution
 void set_modulation_down( std::vector< double > && d ) {
  v_modulation_down = std::move( d );
  }

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 void print( std::ostream & output ) const override {
  output << "NuclearUnitBlockSolution [" << this << "]: " << std::endl;
  }

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/

 private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/

 std::vector< double > v_modulation;  ///< the modulation indicators

 /// the downward modulation indicators, if the direction matters
 std::vector< double > v_modulation_down;

 /// the deep-decrease indicators, and the two auxiliary ones
 std::vector< double > v_deep;
 std::vector< double > v_deep_drop;
 std::vector< double > v_deep_low;

 /// the other Variable of the rules, in the order of
 /// NuclearUnitBlock::for_each_rule_variable(), if saved; not serialized
 std::vector< double > v_rules;

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( NuclearUnitBlockSolution ) )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif /* __NuclearUnitBlock */

/*--------------------------------------------------------------------------*/
/*------------------- End File NuclearUnitBlock.h --------------------------*/
/*--------------------------------------------------------------------------*/
