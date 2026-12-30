/*--------------------------------------------------------------------------*/
/*----------------------- File ThermalUnitDPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the ThermalUnitDPSolver class, that solves the
 * ThermalUnitBlock, comprised its spinning-reserve variables, using a
 * Dynamic Programming algorithm, that of
 *
 *   A. Frangioni and C. Gentile, "Solving Nonlinear Single-Unit Commitment
 *   Problems with Ramping Constraints", Operations Research 54(4), 767-775,
 *   2006,
 *
 * extended to the spinning reserves, the reactive power and the design
 * variable.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Claudio Gentile \n
 *         Istituto di Analisi di Sistemi e Informatica "Antonio Ruberti" \n
 *         Consiglio Nazionale delle Ricerche \n
 *
 * \author Niccolo' Iardella \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Claudio Gentile, Niccolo' Iardella,
 *                      Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __ThermalUnitDPSolver
 #define __ThermalUnitDPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <deque>

#include <mutex>

#include <memory>

#include <tuple>

#include "Solver.h"

#include "ThermalUnitBlock.h"

#include "ThermalUnitDPSolverBase.h"

/* The (independent) per-ON-node Economic Dispatch solves in compute_EDPs()
 * and lazy_path(), and the expansions of the parallel best-first searches
 * of intBoundPrune = 2, can be run in parallel on the pool of threads that
 * the solver owns; the number of its threads is controlled at run time by
 * the intMaxThread parameter (1, the default, = serial; k > 1 = k threads,
 * the caller included, at most the number of cores; 0 = one per core, see
 * ThinComputeInterface::max_thread()). */

#ifndef TUDPS_PAR_MIN_N
 #define TUDPS_PAR_MIN_N 768
#endif
/* Default time horizon below which compute_EDPs() stays serial even with
 * intMaxThread != 1: the thread-dispatch overhead is not amortised on short
 * horizons (benchmarks on 8 cores put the serial/parallel break-even around
 * 600 time steps, so this is set conservatively above it). It is only the
 * default of the run-time intParMinN parameter (see below); set intParMinN in
 * the ComputeConfig to override it per solver instance (0 forces the parallel
 * path on every horizon), or override this compile-time default with
 * -DTUDPS_PAR_MIN_N=<n>. */

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS ThermalUnitDPSolver ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// dynamic programming Solver of a ThermalUnitBlock over its on-intervals
/** The ThermalUnitDPSolver solves the single-unit commitment problem of a
 * ThermalUnitBlock, i.e., the problem of ThermalUnitDPSolverBase (cf. the
 * comment of ThermalUnitDPSolverBase.h for the model, the notation and the
 * reserves). We formulate it as a shortest path on an acyclic graph whose
 * arcs are the on-intervals and the off-intervals of the unit, and we price
 * each on-interval by the economic dispatch of the unit while it is on. The
 * graph has a source \f$ s \f$, a destination \f$ d \f$ and, for each instant
 * \f$ i \in \mathcal{T} \f$, an on node \f$ ( i , 1 ) \f$ (the unit starts up
 * at \f$ i \f$) and an off node \f$ ( i , 0 ) \f$ (the unit shuts down at
 * \f$ i \f$, i.e., it is on at \f$ i - 1 \f$ and off at \f$ i \f$):
 * \verbatim
 *        (0,1)  (1,1)  (2,1)  ...  (T-1,1)
 *   s                                        d
 *        (0,0)  (1,0)  (2,0)  ...  (T-1,0)
 * \endverbatim
 * With \f$ \tau^+ \f$ and \f$ \tau^- \f$ at least 1, the arcs are the
 * following.
 *
 * - From \f$ ( i , 1 ) \f$ to \f$ ( j , 0 ) \f$ for
 *   \f$ i + \tau^+ \leq j \leq T - 1 \f$: the unit is on at
 *   \f$ i , \ldots , j - 1 \f$ and off at \f$ j \f$; the cost is
 *   \f[
 *     \mathrm{ED}( i , j - 1 ) + \sum_{ t = i }^{ j - 1 } c_t + c^{sd}_j .
 *     \tag{1}
 *   \f]
 *
 * - From \f$ ( i , 1 ) \f$ to \f$ d \f$: the unit is on from \f$ i \f$ to
 *   the end of the horizon, and the cost is
 *   \f$ \mathrm{ED}( i , T - 1 ) + \sum_{ t = i }^{ T - 1 } c_t \f$.
 *
 * - From \f$ ( i , 0 ) \f$ to \f$ ( j , 1 ) \f$ for
 *   \f$ i + \tau^- \leq j \leq T - 1 \f$: the unit is off at
 *   \f$ i , \ldots , j - 1 \f$ and starts up at \f$ j \f$, at the cost
 *   \f$ c^{su}_j + \kappa_{s(j - i)} \f$ of the start-up after
 *   \f$ j - i \f$ instants off (\f$ \kappa = 0 \f$ without start-up tiers,
 *   see ThermalUnitBlock).
 *
 * - From \f$ ( i , 0 ) \f$ to \f$ d \f$, at no cost: the unit stays off to
 *   the end of the horizon.
 *
 * - From \f$ s \f$, if the unit is off before the horizon
 *   (\f$ \tau_0 \leq 0 \f$), to \f$ ( j , 1 ) \f$ for
 *   \f$ t_0 \leq j \leq T - 1 \f$, at the cost
 *   \f$ c^{su}_j + \kappa_{s(j - \tau_0)} \f$, and to
 *   \f$ d \f$ at no cost. Here \f$ t_0 = \min\{ T , \max\{ 0 , \tau^- +
 *   \tau_0 \} \} \f$ is the first instant at which the unit may start up.
 *
 * - From \f$ s \f$, if the unit is on before the horizon
 *   (\f$ \tau_0 > 0 \f$), to \f$ ( j , 0 ) \f$ for \f$ \max\{ t_0 , t^{sd}_0
 *   \} \leq j \leq T - 1 \f$, with the cost (1) for \f$ i = 0 \f$, and to
 *   \f$ d \f$ with the cost of the arc from an on node to \f$ d \f$ for
 *   \f$ i = 0 \f$. Here \f$ t_0 = \min\{ T , \max\{ 0 , \tau^+ - \tau_0 \}
 *   \} \f$, and \f$ t^{sd}_0 \f$ is the least \f$ k \f$ such that
 *   \f$ p_{-1} - \sum_{ r = 0 }^{ k - 1 } \Delta^-_r \f$ is below
 *   \f$ P^{sd}_k \f$ (plus a tolerance), i.e., the first instant at which the
 *   unit can be off after ramping down from InitialPower. For
 *   \f$ j \geq 1 \f$ this is only a pruning, since the descent is enforced by
 *   the economic dispatch of the arc, which has
 *   \f$ p^{ac}_{j-1} \leq P^{sd}_j \f$ (cf. (2)). For \f$ j = 0 \f$, instead,
 *   it is the only condition, because the arc to \f$ ( 0 , 0 ) \f$ (i.e., the
 *   shut-down of the unit at instant 0 at the cost \f$ c^{sd}_0 \f$) has an
 *   empty dispatch; this arc exists if \f$ \tau_0 \geq \tau^+ \f$ and
 *   \f$ p_{-1} \leq P^{sd}_0 \f$, whether or not DeltaRampDown is given, as
 *   in all the formulations of ThermalUnitBlock (see
 *   ThermalUnitBlock::generate_abstract_constraints()). Without DeltaRampDown
 *   the descent is not computed, and the unit can be off at 1 if it cannot at
 *   0.
 *
 * An arc whose interval contains an instant at which the commitment Variable
 * is fixed to the opposite state does not exist [see load_fixings()], and
 * therefore the fixings are honored. In (1), \f$ \mathrm{ED}( i , k ) \f$ is
 * the optimal value of the economic dispatch of the run
 * \f$ i , \ldots , k \f$,
 * \f[
 *   \mathrm{ED}( i , k ) = \min \Bigl\{ \, \sum_{ t = i }^{ k } \bigl(
 *     a_t ( p^{ac}_t )^2 + b_t p^{ac}_t + g_t( p^{ac}_t , \mathcal{H}_t(
 *     p^{ac}_t , p^{ac}_{t-1} ) ) \bigr) \, : \,
 *     p^{ac}_t \in [ P^{mn}_t , P^{mx}_t ] \;\, ( t = i , \ldots , k ) ,
 *     \;\, -\Delta^-_t \leq p^{ac}_t - p^{ac}_{t-1} \leq \Delta^+_t \;\,
 *     ( t = i + 1 , \ldots , k ) \, \Bigr\} \tag{2}
 * \f]
 * with \f$ g_t \f$ and \f$ \mathcal{H}_t \f$ those of ThermalUnitDPSolverBase
 * (at \f$ t = i \f$ the band has no ramp terms, save for the run of the unit
 * on before the horizon, which has \f$ p^{ac}_{-1} = p_{-1} \f$; see below).
 * In addition, \f$ p^{ac}_i \leq P^{su}_i \f$ if \f$ ( i , 1 ) \f$ is a
 * start-up, \f$ -\Delta^-_0 \leq p^{ac}_0 - p_{-1} \leq \Delta^+_0 \f$ if the
 * run is the one of the unit on before the horizon, and
 * \f$ p^{ac}_k \leq P^{sd}_{k+1} \f$ if the unit is off at
 * \f$ k + 1 \leq T - 1 \f$ (the run that lasts to the end of the horizon has
 * no such row). It is solved for all \f$ k \f$ at once by the forward
 * recursion on the convex piecewise quadratic functions \f$ z_{i,k} \f$ of
 * the power at \f$ k \f$,
 * \f{align*}{
 *   z_{i,i}( p ) &= a_i p^2 + b_i p + g_i( p , \min\{ p - P^{mn}_i ,
 *     K_i - p \} ) \, , \\
 *   z_{i,k}( p ) &= a_k p^2 + b_k p + \min \bigl\{ \, z_{i,k-1}( q ) +
 *     g_k( p , \mathcal{H}_k( p , q ) ) \, : \, p - \Delta^+_k \leq q \leq
 *     p + \Delta^-_k \, \bigr\} \, , \quad k > i \, ,
 * \f}
 * on the domain of the bounds above. For the run of the unit on before the
 * horizon one has instead \f$ z_{0,0}( p ) = a_0 p^2 + b_0 p + g_0( p ,
 * \mathcal{H}_0( p , p_{-1} ) ) \f$, since the reserve of instant 0 is
 * bounded by the ramp left after the move from InitialPower. Then,
 * \f$ \mathrm{ED}( i , k ) = \min_p z_{i,k}( p ) \f$, where for
 * \f$ k < T - 1 \f$ the minimum is over \f$ p \leq P^{sd}_{k+1} \f$ and the
 * cap \f$ K_k \f$ of the reserve band of instant \f$ k \f$ is lowered to
 * \f$ P^{sd}_{k+1} \f$ (the last step of the recursion is redone with it when
 * it matters [see ThermalUnitDPSolverBase], i.e., when a reserve cost is
 * negative at \f$ k \f$ and \f$ P^{sd}_{k+1} < P^{mx}_k \f$). This is not
 * needed when the minimum of \f$ z_{i,k} \f$ over \f$ [ P^{mn}_k , \min\{
 * P^{sd}_{k+1} , \bar{p} \} ] \f$, with \f$ \bar{p} = ( P^{mn}_k +
 * P^{sd}_{k+1} ) / 2 \f$, is attained before the right end of the interval,
 * or if \f$ P^{sd}_{k+1} \leq \bar{p} \f$. In fact, the band
 * \f$ \min\{ p - P^{mn}_k , K_k - p \} \f$ is \f$ p - P^{mn}_k \f$ for
 * both caps where \f$ p \leq \bar{p} \f$, hence there the two functions
 * coincide, and a local minimum of the convex function redone with the
 * lower cap is its minimum. When no reserve cost is negative
 * \f$ g \equiv 0 \f$, and the recursion is the plain sliding minimum of the
 * quadratic costs. The labels of the shortest path are then computed in the
 * topological order \f$ s , ( 0 , 1 ) , ( 0 , 0 ) , ( 1 , 1 ) , \ldots ,
 * d \f$ by \f$ \Lambda( s ) = 0 \f$ and \f$ \Lambda( v ) = \min \{ \Lambda( w
 * ) + \mbox{cost}( w , v ) \} \f$ over the arcs into \f$ v \f$. Finally, the
 * schedule is recovered from the predecessors and from the minimizers of the
 * recursion, and the reserves are those of (2) of ThermalUnitDPSolverBase at
 * the recovered schedule.
 *
 * The arcs enumerate exactly the commitments that satisfy the minimum up and
 * down times from the initial state and the fixings. In fact, an on-arc that
 * ends within the horizon lasts at least \f$ \tau^+ \f$ instants, and one
 * that reaches \f$ d \f$ may be shorter; these are the commitments that the
 * rows (2) of ThermalUnitBlock allow (a run shorter than \f$ \tau^+ \f$ that
 * ends within the horizon violates the row at its last instant, or at
 * \f$ T - 1 \f$), and the same holds for the off-arcs and the rows (3). Since
 * the economic dispatch of each on-interval is solved exactly over the
 * continuous power (no discretization is involved), the value is the optimal
 * value of the rows of ThermalUnitBlock, with the exceptions stated in
 * ThermalUnitDPSolverBase.h (a ReferenceSchedule and the fixed Variable other
 * than the commitment and the design, which are refused). The reactive
 * power, when the unit
 * has it, is separable and is added as a constant, while its
 * commitment-dependent part is added to \f$ c_t \f$. If the unit has an
 * InvestmentCost, the problem above is the one of the unit built, and the
 * unit is built if its value plus the current coefficient of the design
 * variable is not positive (or if a fixing forces it); the value is then
 * multiplied by the scale factor. Note that the economic dispatches of the
 * different on nodes are independent, and hence they are solved in parallel
 * when intMaxThread != 1 and the horizon is long enough [see intParMinN].
 *
 * <b>Labels.</b> For a derived unit whose states carry labels [see
 * ThermalUnitDPSolverBase::has_labels()], e.g., the rules of a
 * NuclearUnitBlock [see NuclearUnitRules], the nodes are split by label.
 * With \f$ E \f$ = off_labels(), there is an off node \f$ ( k , e ) \f$
 * for each instant \f$ k \f$ and off label \f$ e \f$, the label of the
 * off-state entering \f$ k \f$ (the off node of a thermal unit being
 * \f$ ( k , 0 ) \f$, \f$ E = 1 \f$), and an on node \f$ ( h , \ell ,
 * [ p^{lo} , p^{hi} ] ) \f$ for each instant \f$ h \f$, label \f$ \ell
 * \f$ of the on-state of the start-up and range of the start-up power
 * that a start-up at \f$ h \f$ may land in [see
 * ThermalUnitDPSolverBase::start_labels()]. The arcs out of the off node
 * \f$ ( k , e ) \f$ are those of a thermal unit into the on nodes at
 * \f$ j \geq k + \tau^- \f$ whose label and range are those of a start-up
 * out of the off label \f$ e' \f$ entering \f$ j \f$ after the idle
 * instants \f$ k , \ldots , j - 1 \f$ [see
 * ThermalUnitDPSolverBase::idle_label()], and into \f$ d \f$; the source
 * of a unit off before the horizon is the off node of the label
 * \f$ e_0 \f$ = shut_label( 0 , init_label() ). The arcs out of an on node
 * at \f$ h \f$ are those into the off nodes \f$ ( k + 1 , e ) \f$, for
 * \f$ k \geq h + \tau^+ - 1 \f$ and the off labels \f$ e \f$ into which
 * an on-state at \f$ k \f$ reached from \f$ \ell \f$ by the moves [see
 * ThermalUnitDPSolverBase::on_moves()] may shut down [see
 * ThermalUnitDPSolverBase::shut_label()], regardless of the power, and into
 * \f$ d \f$; the source of a unit on before the horizon is the on node of
 * init_label() at 0, whose runs start from InitialPower by the moves out of
 * it, and whose empty run goes into \f$ ( 0 , e_0 ) \f$. Only the nodes
 * that the arcs reach are built. The cost of the arc into \f$ ( k + 1 , e
 * ) \f$ is the shut-down cost plus the least cost of a run from the on
 * node to an on-state at \f$ k \f$ that shuts down into \f$ e \f$, which
 * the labelled economic dispatch computes for all \f$ k \f$ and \f$ e \f$
 * at once by the on-states of the run, each with its label and its value
 * function [see LabelledEDSolver]; the moves being sliding minima over
 * their windows, these are convex piecewise quadratic, and the cost is
 * exact. Hence the shortest path is the optimum of the rows of the derived
 * unit, which the labels encode. The arcs of a unit with labels are not
 * stored, as their number grows faster than \f$ T^2 \f$ with the exits of
 * the labels: those of an on node are made when the node is expanded, out
 * of the costs of its sweep (one arc per finite cost, the others never
 * lowering a label) [see EDSolver::finite()], and those of an off node out
 * of a table of the on nodes of the start-ups at \f$ j \f$ out of the off
 * label \f$ e' \f$, for each \f$ ( j , e' ) \f$ that some off node reaches,
 * which build_graph() fills; build_graph() makes the nodes only, by the
 * on-states of the labels of all the runs at once rather than by the arcs
 * of each node [see reach_by_labels()], and the fixed part of the cost of
 * an arc is computed when the arc is made. As many on nodes may not be
 * reached by any path, the economic dispatches of an on node are solved
 * when the shortest path scans it, and only if it is reached and not
 * dominated (see below); the labels of the on nodes of an instant being
 * final when the first of them is scanned, those of an instant are solved
 * by the workers at once, if there are more than one, before they are
 * scanned, which gives the same path as one worker.
 *
 * Moreover, an on node \f$ v = ( h , \ell , [ p^{lo} , p^{hi} ] ) \f$ is
 * not expanded when another on node \f$ w = ( h , \ell' , [ q^{lo} ,
 * q^{hi} ] ) \f$ of the same instant has a label \f$ \ell' \f$ at least as
 * good as \f$ \ell \f$ [see ThermalUnitDPSolverBase::label_dominates()],
 * a range \f$ [ q^{lo} , q^{hi} ] \supseteq [ p^{lo} , p^{hi} ] \f$ and
 * \f$ \Lambda( w ) \leq \Lambda( v ) \f$ (of two nodes that satisfy this
 * both ways, the first one built is kept) [see dominated()]. In fact, the
 * runs from \f$ v \f$ and \f$ w \f$ start at \f$ h \f$ in an on-state of
 * run-length 1 whose value function is \f$ \Lambda \f$ plus the cost of
 * the instant \f$ h \f$ on the range, the latter being the same function,
 * and hence the start-up state of \f$ v \f$ is dominated by that of
 * \f$ w \f$ as in the domination of the states [see
 * ThermalUnitDPSolverBase::prune_states()]: every schedule through \f$ v
 * \f$ has one through \f$ w \f$ that costs no more, and the value is
 * unchanged. All the labels of the on nodes of \f$ h \f$ being final when
 * the first of them is scanned in the topological order, the test is made
 * then, whatever the workers. The best-first searches of intBoundPrune = 2
 * that drop the dominated nodes ("astar" and "batch" of strAStarScheme)
 * make it when they take the node from their queue, against the nodes
 * \f$ w \f$ already reached with \f$ \Lambda( w ) \leq \Lambda( v ) \f$
 * and not dropped themselves, which keeps the value as the instant grows
 * along every arc; the others expand the dominated nodes too, which only
 * costs their economic dispatches.
 *
 * The bounds of intBoundPrune are valid with labels as well. The rules of
 * the labels only restrict the schedules of the thermal unit and add the
 * costs of the moves, which are at least min_move_cost() at each instant
 * [see ThermalUnitDPSolverBase::min_move_cost()]: the economic dispatch of
 * an on-run \f$ i , \ldots , k \f$ of a labelled on node, which comprises
 * the fixed costs and the costs of the moves, is at least \f$ \sum_{ t =
 * i }^{ k } ( \underline{c}_t + c_t + \min\{ 0 , \underline{c}^{mv}_t \}
 * ) \f$, with \f$ \underline{c}^{mv}_t \f$ = min_move_cost( t ), which is
 * then the bound of the arc in place of that of a thermal unit; the
 * cost-to-go \f$ W \f$ of ThermalUnitDPSolverBase::build_ramp_ctg() is that
 * of a relaxation whose moves have the windows of the ramps, which contain
 * those of every move [see ThermalUnitDPSolverBase::OnMove], and whose
 * instants cost \f$ \min\{ 0 , \underline{c}^{mv}_t \} \f$ for the move,
 * hence a relaxation of the rules too, whose value is not larger than the
 * cost of any continuation of an off node or of an on node of any label
 * (the minimum over the start-up powers of all the ranges being at most
 * that over the range of the node). Hence \f$ h \f$ is consistent with the
 * labels too, and the search by bounds gives the value of intBoundPrune =
 * 0. Moreover, with labels \f$ h( ( k , e ) ) \f$ is also raised to
 * \f$ W^{off}_r( e_r ) \f$, \f$ e_r \f$ the label of \f$ e \f$ after
 * the idle instants \f$ k , \ldots , r - 1 \f$, and \f$ h( v ) \f$ of an
 * on node \f$ ( h , \ell , [ p^{lo} , p^{hi} ] ) \f$ to the least cost of
 * its start-up on its range
 * plus \f$ W^{on}_h( \ell ) \f$, the cost-to-go of the relaxation of
 * ThermalUnitDPSolverBase::build_ramp_ctg() that keeps the rules of the
 * labels, which is consistent for the same reason as \f$ W \f$. The
 * economic dispatch with labels is stopped by the bound as the one without
 * [see EDSolver::set_bound()], by the least value of its states, the bound
 * of the rest of the run taking the least \f$ h \f$ of the off nodes of
 * all the labels.
 *
 * <b>Complexity.</b> The graph has \f$ O( T ) \f$ nodes and \f$ O( T^2 )
 * \f$ arcs, and the shortest path costs \f$ O( T^2 ) \f$. Without the
 * reserves, the value function of the economic dispatch of the on-interval
 * from \f$ h \f$ to \f$ k \f$ is convex and piecewise quadratic with at
 * most \f$ 2( k - h ) \f$ breakpoints, since each step of the sliding
 * minimum adds at most 2 of them; hence the step from \f$ k \f$ to \f$ k +
 * 1 \f$ costs \f$ O( k - h ) \f$, the sweep of the on node \f$ h \f$
 * costs \f$ O( T^2 ) \f$, and the \f$ T \f$ sweeps cost \f$ O( T^3 )
 * \f$, which dominates. With intBoundPrune nonzero the sweeps of the nodes
 * that cannot be on an optimal path are skipped or stopped, which does not
 * change the worst case; the best-first search of intBoundPrune = 2 adds
 * a priority queue of the nodes, i.e., \f$ O( \log T ) \f$ per node
 * taken, which is small with respect to the sweeps. As for the memory,
 * the arcs take \f$ O( T^2 ) \f$ (nothing with labels, whose nodes take
 * \f$ O( T E ) \f$ plus the on nodes, and the table of the start-ups
 * \f$ O( T E ) \f$ plus its on nodes), while the sweeps, which are
 * independent, are done one at a time by a single solver of the economic
 * dispatches (one per worker when they run in parallel) whose buffers take
 * \f$ O( T ) \f$; the sweeps of the
 * on-runs of the optimal path are done again, once, up to the end of each
 * run, keeping the value functions (or the states) of its instants, to
 * recover its dispatch, which costs \f$ O( T^2 ) \f$ more. The
 * best-first search keeps its queue and its table of the nodes reached,
 * \f$ O( T ) \f$.
 *
 * <b>Bounding.</b> If intBoundPrune is nonzero the graph is searched as in a
 * branch-and-bound: the economic dispatches of the nodes that cannot be on
 * an optimal path are not solved, or are stopped. The scheme is the
 * bounding of a dynamic program by a lower bound and an incumbent of Morin
 * and Marsten (Operations Research 24(4), 1976); the bounds below, the
 * stopping rule of the economic dispatches and the proof that the result
 * is that of intBoundPrune = 0 are specific to the graph of Frangioni and
 * Gentile (2006), and the best-first search that uses them is A* with
 * \f$ h \f$ as its heuristic. Let
 * \f[
 *   \underline{c}_t = \min\bigl\{ \, a_t p^2 + b_t p + g_t( p , \min\{ p -
 *     P^{mn}_t , P^{mx}_t - p \} ) \, : \, P^{mn}_t \leq p \leq P^{mx}_t
 *     \, \bigr\}
 * \f]
 * (\f$ +\infty \f$ if \f$ P^{mn}_t > P^{mx}_t \f$), which is a lower bound
 * on the energy and reserve terms of the instant \f$ t \f$ in any economic
 * dispatch, since the reward of the reserves is not positive and not
 * increasing in the band, which the ramps and the start-up and shut-down
 * caps only narrow. Then \f$ \mathrm{ED}( i , k ) \geq \sum_{ t = i }^{ k }
 * \underline{c}_t \f$, and giving each arc out of an on node, whose on-run
 * is \f$ i , \ldots , k \f$, the cost \f$ \underline{\mbox{cost}}( v , w ) \f$
 * obtained by replacing \f$ \mathrm{ED}( i , k ) \f$ with that sum in its
 * cost, and each other arc its own cost, one has \f$ \underline{\mbox{cost}}(
 * v , w ) \leq \mbox{cost}( v , w ) \f$. Let \f$ h( v ) \f$ be the cost of the
 * shortest path from \f$ v \f$ to \f$ d \f$ with the costs
 * \f$ \underline{\mbox{cost}} \f$, which costs one scan of the arcs
 * backwards in the topological order; it accounts for the start-up and
 * shut-down costs and for the minimum up and down times, but not for the
 * ramps. Then \f$ h \f$ is consistent, i.e., \f$ h( v ) \leq
 * \underline{\mbox{cost}}( v , w ) + h( w ) \leq \mbox{cost}( v , w ) + h( w )
 * \f$ for every arc, and hence admissible, i.e., \f$ \Lambda( v ) + h( v ) \f$
 * is a lower bound on the cost of any path from \f$ s \f$ to \f$ d \f$
 * through \f$ v \f$ whose part up to \f$ v \f$ costs \f$ \Lambda( v ) \f$. Let
 * \f$ U \f$ be the label of \f$ d \f$, i.e., the cost of the best schedule
 * found so far: the arc \f$ ( s , d ) \f$ gives the first one (the unit off,
 * or on, to the end of the horizon), and each scan of an arc into \f$ d \f$
 * another one. A node with \f$ \Lambda( v ) + h( v ) >
 * U + \epsilon \f$ is not expanded, i.e., neither its economic dispatch is
 * solved nor its arcs are scanned; here \f$ \epsilon = 10^{-9} ( 1 + | U | +
 * \sigma ) \f$, where \f$ \sigma \f$ is the sum over the instants of the
 * absolute values of the costs (the largest that the power can give,
 * \f$ \underline{c}_t \f$, the fixed cost, the start-up and the shut-down
 * cost), which covers the rounding. Moreover, the recursion of the economic
 * dispatch of an expanded on node \f$ v \f$ at \f$ i \f$ is stopped after the
 * first instant \f$ k \f$ at which
 * \f[
 *   \Lambda( v ) + \min_p z_{i,k}( p ) + \sum_{ t = i }^{ k } c_t + R_k > U
 *     + \epsilon \, , \quad R_{T-1} = 0 \, , \quad R_{k-1} = \min\bigl\{ \,
 *     c^{sd}_k + h( ( k , 0 ) ) \, , \, \underline{c}_k + c_k + R_k \,
 *     \bigr\} \, ,
 * \f]
 * and the arcs of the runs that last beyond \f$ k \f$ are given an infinite
 * cost. In fact, \f$ R_k \f$ is a lower bound on the cost of the instants
 * after \f$ k \f$ for a unit that is on at \f$ k \f$, whether it shuts down
 * at some \f$ k' > k \f$ or it stays on to the end, and \f$ \min_p
 * z_{i,k'}( p ) \geq \min_p z_{i,k}( p ) + \sum_{ t = k + 1 }^{ k' }
 * \underline{c}_t \f$, hence any such run costs at least the left-hand
 * side.
 *
 * Without labels, \f$ h \f$ costs \f$ O( T \log T ) \f$ instead of the
 * scan of the \f$ O( T^2 ) \f$ arcs. With \f$ C_t \f$ and \f$ L_t \f$ the
 * sums of the \f$ c_r \f$ and of the \f$ \underline{c}_r \f$ for
 * \f$ r < t \f$, the bound of the arc from \f$ ( i , 1 ) \f$ to
 * \f$ ( k , 0 ) \f$ is \f$ g_k - C_i - L_i \f$ with \f$ g_k = C_k + L_k
 * + c^{sd}_k \f$, finite for the \f$ k \f$ up to the first empty box
 * after \f$ i \f$, and that of the arc from \f$ ( k , 0 ) \f$ to
 * \f$ ( j , 1 ) \f$ with \f$ j \geq k + \tau^- + n_\kappa - 1 \f$
 * (\f$ n_\kappa \f$ the number of tiers, 1 without) is \f$ c^{su}_j \f$
 * plus the last tier, a term of \f$ j \f$ alone. Hence
 * \f$ h \f$ goes backwards by two segment trees on the instants, which
 * hold \f$ g_k + h( ( k , 0 ) ) \f$ and the cost of the arc into
 * \f$ ( j , 1 ) \f$ with the last tier plus \f$ h( ( j , 1 ) ) \f$ as
 * soon as they are known, and give the least value in a range of instants
 * in \f$ O( \log T ) \f$; the other arcs, i.e., the start-ups with a
 * lower tier, the arcs into \f$ d \f$ and those of \f$ s \f$, are
 * scanned. The values are those of the scan of the arcs, bit for bit. The
 * least value of the arcs into the on nodes is that of the scan, since the
 * tree holds the same sums. The sums of \f$ g_k \f$ are in another order
 * than in the scan, which sums the \f$ c_r \f$ from \f$ i \f$; by the
 * bound on the rounding of a sum of at most \f$ 2 T + 4 \f$ terms, the
 * two differ by less than \f$ \delta / 2 \f$ with \f$ \delta = 8 ( T +
 * 8 ) \varepsilon ( \sigma_h + H ) \f$,
 * \f$ \varepsilon \f$ the machine epsilon, \f$ \sigma_h \f$ the sum of
 * the \f$ | c_t | \f$, of the finite \f$ | \underline{c}_t | \f$ and of
 * the \f$ | c^{sd}_t | \f$ and \f$ H \f$ the largest \f$ | h | \f$ of
 * the off nodes, hence the tree only gives the arcs whose \f$ g_k + h( (
 * k , 0 ) ) \f$ is within \f$ \delta \f$ of the least one, which comprise
 * all those of the least bound, and their bounds are computed as in the
 * scan. The distances with the arcs of intBoundLag alone go in the same
 * way, the bound of the run being \f$ q^1_i - P_{i+1} + P_{k-1} +
 * q^2_{k-1} \f$ for \f$ k \geq i + 2 \f$ [see lag_run()]; the bounds
 * of intReuse and of bit 0 of intBoundLag, the maxima of two bounds of
 * this form, and the arcs of a unit with labels, whose heads depend on
 * the labels, are scanned.
 *
 * The bounds above do not see the ramps, which make them weak for a unit
 * that is on most of the time with slow ramps and rewarded reserves. Hence
 * they are strengthened by the cost-to-go \f$ W^{on}_t \f$, \f$ W^{off}_t
 * \f$ of the relaxation of ThermalUnitDPSolverBase::build_ramp_ctg(), which
 * keeps the ramps, the start-up and shut-down costs, the tiers of the
 * start-ups by the off layers and the minimum down time of a shut-down and
 * drops the minimum up time, with the intervals of intWCtgIntervals for
 * the ramp terms of the band of the reserves (by default \f$ \lfloor T / 8
 * \rfloor \f$, none if they would be fewer than 16), unless
 * intWCtgIntervals asks for no \f$ W \f$, which leaves \f$ h \f$ and the
 * stops above as they are. The arcs out of the
 * off node \f$ ( k , 0 ) \f$ reach the on nodes at \f$ j \geq k + \tau^-
 * \f$ only, hence every completion
 * of the node is off at \f$ k , \ldots , r = \min\{ k + \tau^- - 1 ,
 * T - 1 \} \f$ and ready to start after \f$ r \f$, with the tier of its
 * whole off run; as \f$ W^{off}_r \f$ of the layer 0 is not larger than
 * the cost of the instants after \f$ r \f$ of such a schedule,
 * \f$ h( ( k , 0 ) ) \f$ is replaced by its maximum with \f$ W^{off}_r
 * \f$, and \f$ h( ( i , 1 ) ) \f$ by its maximum with
 * \f[
 *   \min\bigl\{ \, a_i p^2 + b_i p + c_i + g_i( p , \min\{ p - P^{mn}_i ,
 *     P^{su}_i - p \} ) + W^{on}_i( p ) \, : \, P^{mn}_i \leq p \leq
 *     \min\{ P^{mx}_i , P^{su}_i \} \, \bigr\} \, ,
 * \f]
 * which is still consistent: \f$ W \f$ is the value function of a dynamic
 * program over a relaxation, hence it is not larger than the cost of an arc
 * plus its value at the head of the arc, and the maximum of two consistent
 * functions is consistent. Likewise, the recursion of an expanded on node
 * is also stopped after the first \f$ k \f$ at which
 * \f$ \Lambda( v ) + \min_p ( z_{i,k}( p ) + W^{on}_k( p ) ) + \sum_{ t = i
 * }^{ k } c_t > U + \epsilon \f$, since \f$ W^{on}_k( p ) \f$ is not
 * larger than the cost of any continuation of the run from the power
 * \f$ p \f$ at \f$ k \f$, a shut-down included (the values of
 * \f$ W \f$ are lowered by a bound on their rounding). The cost of
 * \f$ W \f$ is that of one sliding minimum per instant, or of one
 * minimisation per interval and instant, which is small with respect to
 * that of the economic dispatches it saves.
 *
 * The nodes are expanded in the topological order of min_path() if
 * intBoundPrune is 1, which makes the search a branch-and-bound on the
 * acyclic graph, and by a best-first search in the order of
 * \f$ \Lambda( v ) + h( v ) \f$ if it is 2, the one that strAStarScheme
 * names, which expands every node of \f$ \Lambda( v ) + h( v ) \leq U +
 * \epsilon \f$ and stops when the nodes left all exceed it, \f$ U \f$
 * being the best label of \f$ d \f$ generated so far; the economic
 * dispatches of an on node are solved when the node is expanded, stopped
 * by the budget \f$ U + \epsilon - \Lambda( v ) \f$ of the moment, and
 * those of a node expanded again with a budget not larger are not solved
 * again (with labels, whose arcs are not stored, they are solved again
 * with the budget of the previous expansion, which gives the same costs).
 * A* ("astar") expands one node at a time; the batch A* ("batch",
 * the default) takes at each step the 8 nodes of least bound and expands
 * them at once on the pool of threads of the Solver, with as many threads
 * as intMaxThread asks for, the caller included, when the time horizon is
 * at least intParMinN (A* otherwise), and its nodes, its economic
 * dispatches and its result are the same whatever the threads; the hash
 * distributed A* ("hda") and the farm ("farm") expand the nodes on the
 * same threads, in an order that may change from one run to the next, and
 * the farm by synchronous rounds ("kbfs") in the same order at every run,
 * all with the same result; all of them lower \f$ U \f$ as soon as
 * they generate \f$ d \f$ by a cheaper path, and none expands a node on
 * two threads at once.
 *
 * The result is that of intBoundPrune = 0, the schedule included. A node on
 * an optimal path has \f$ \Lambda( v ) + h( v ) \leq z^* \leq U \f$, where
 * \f$ z^* \f$ is the optimal value, and the same holds for the instants of
 * the economic dispatches of the arcs of an optimal path; hence neither is
 * pruned. Moreover, a node that gives its label to a node of an optimal path
 * is on an optimal path itself, and therefore the labels of those nodes, and
 * the arcs that the ties choose, are those of the full graph: with
 * intBoundPrune = 1 the order of the scans is the same, and with
 * intBoundPrune = 2 the costs are compared exactly, as in min_path(), and
 * of two paths of the same cost into a node the one from the tail that
 * comes first in the topological order is kept, whatever the order of the
 * expansions, which gives the predecessor that the topological order
 * keeps. The label of a node already expanded may still decrease by the
 * rounding (\f$ h \f$ is consistent in exact arithmetic only), and the
 * node is then expanded again. The labels of the path are then summed
 * again along it, as in min_path() (with labels, out of the sweep of each
 * on node of the path again, with the budget of its last expansion). With
 * intBoundPrune = 1 the economic
 * dispatches are solved one at a time, as their order depends on the
 * labels, and intMaxThread is not used.
 *
 * <b>Incumbents.</b> The search by bounds may start with an upper bound
 * \f$ U' \f$ on the cost of the optimal path, the least of those that
 * intUseCutOff, intUseEstimate and intIncumbent ask for: dblUpCutOff, the
 * upper end of the estimate of set_value_estimate() made weaker by the
 * accuracy [see ThermalUnitDPSolverBase::estimate_level()], and the cost
 * at the current data of the schedule of the last run [see
 * ThermalUnitDPSolverBase::schedule_cost()], all less \f$ Q^* \f$ [see
 * ThermalUnitDPSolverBase::reactive_value()], the value of the Solver
 * being that of the path plus \f$ Q^* \f$. With intBoundPrune = 1 the
 * level is then \f$ \min\{ U , U' \} + \epsilon \f$, \f$ \epsilon \f$
 * being that of \f$ \min\{ U , U' \} \f$, and with intBoundPrune = 2
 * the search is given \f$ U' + \epsilon + M T \f$ as the upper bound of
 * its exhaustive termination [see SearchDomain in the .cpp], with which
 * it returns the best path if it is cheaper. If the optimum \f$ z^* \f$
 * is at most \f$ U' + \epsilon \f$, the nodes and the instants of an
 * optimal path are not pruned, as above, and the value and the schedule
 * are those of intBoundPrune = 0. Otherwise the search may end with no
 * path, or with one of cost above \f$ U' + \epsilon \f$, and what
 * follows depends on where \f$ U' \f$ comes from: from dblUpCutOff,
 * compute() returns kCutOff, as ThermalUnitExtDPSolver does; from the
 * estimate, which was then wrong (or right but for the accuracy), the
 * search is made again without it [see get_num_estimate_retries()]; from
 * a schedule, whose cost is at least \f$ z^* \f$, which only the rounding
 * can make, the search is made again without it. */

class ThermalUnitDPSolver : public ThermalUnitDPSolverBase
{

 // its inner Solver gives the reduced costs of its unit of one module
 // [see commitment_reduced_costs()]
 friend class ConversionUnitDPSolver;

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*------------------------------ PUBLIC TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/

 static constexpr auto TUDPINF = Inf< double >();  ///< the INF value

 using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and destructor
 * @{ */

 ThermalUnitDPSolver( void );  // defined in the .cpp (pimpl'd pool)

 ~ThermalUnitDPSolver() override;  // defined in the .cpp (pimpl'd pool)

/** @} ---------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public methods derived from base classes
 * @{ */

 /// solves the constructed problem
 int compute( bool changedvars = true ) override;

 /// tells whether a solution is available
 bool has_var_solution( void ) override { return( f_end.pred ); }

 /// returns a valid lower bound on the optimal objective function value
 /** The value of the path, less the error that the domination within
  * dblDomEps of the economic dispatches with labels, or of the sweeps of
  * intSweepDom, may have made: the sum over the instants of the largest
  * excess, at most \f$ \varepsilon / T \f$, over a state of the one that
  * has removed it within the slack there in the last run, which solves
  * them all again, the runs of a path being disjoint [see
  * ThermalUnitDPSolverBase::dblDomEps]; the value itself if no state has
  * been so removed. dblUpCutOff, less the same error, if the run has
  * stopped there [see intUseCutOff]. */
 OFValue get_lb( void ) override;

 /// returns the value of the schedule that get_var_solution() writes
 /** The optimal value after compute(), that of the schedule of the pool
  * after a new_var_solution() that returned true [see Solver::get_ub()]. */
 OFValue get_ub( void ) override {
  return( f_pool_sols > 1 ? f_pool_val : f_end.lab );
  }

 /// returns the value of the current solution, if any
 OFValue get_var_value( void ) override { return( get_ub() ); }

 /// returns the number of calls to compute() so far
 /** Each line of the log [see Solver::strLogFileName] carries it, so that
  * the lines of a solve can be matched with the caller (e.g., with the
  * iteration of a Lagrangian dual whose component is solved twice in the
  * same iteration). */
 long get_elapsed_calls( void ) const override { return( f_ncalls ); }

 /// moves to the next schedule of the pool of the eps-optimal ones
 /** After compute(), the optimal schedule is the first of a pool of at most
  * intMaxSol (default 1, i.e., no other) schedules. The others are found by
  * a backward pass on the graph, which gives for each arc ( u , v ) its
  * reduced cost \f$ \lambda_u + c_{uv} + \beta_v - z^* \f$, with
  * \f$ \lambda \f$ the labels of the shortest path, \f$ \beta \f$ the
  * least costs from a node to the destination and \f$ z^* \f$ the optimal
  * value: the reduced cost is how much worse than the optimal schedule the
  * best schedule through the arc is. Each call moves to the best schedule
  * through the arc of least reduced cost that no schedule of the pool uses
  * yet, as long as its value \f$ v \f$ satisfies
  * \f$ v - z^* \leq \f$ dblAAccSol and \f$ v - z^* \leq \f$ dblRAccSol
  * \f$ \cdot \max\{ |v| , |z^*| , 1 \} \f$ (both Inf by default), so that
  * the pool holds the arcs of the eps-optimal schedules, which a master
  * problem built on the arcs, as the restricted DP formulation of
  * ThermalUnitBlock, may need besides the optimal one. The schedule is
  * written by get_var_solution() and its value is given by get_var_value()
  * and get_ub(), as Solver asks, while get_lb() stays at the optimal value;
  * the next compute() goes back to the optimal schedule. The pool needs the
  * labels of every node, hence it is empty with intBoundPrune nonzero, for
  * a unit whose states carry labels and for a unit with a design decision.
  * The backward pass costs as much as the shortest path, i.e.,
  * \f$ O( T^2 ) \f$ arcs without any economic dispatch, and each schedule
  * as its recovery. */
 bool new_var_solution( void ) override;

 /// writes the schedule, and the reduced costs of the commitment
 /** Writes the schedule as ThermalUnitDPSolverBase::get_var_solution()
  * does and then, for each commitment \f$ u_t \f$ that has a place for it
  * [see ThermalUnitDPSolverBase::write_reduced_cost()], i.e., if the
  * BlockConfig of the ThermalUnitBlock asks for the ZOConstraint
  * "Commitment_bound_Thermal" (f_static_constraints_Configuration a
  * SimpleConfiguration< int > with a nonzero value), its reduced cost in
  * the problem of the last compute(), with its Objective, i.e., the prices
  * that a LagBFunction has written there, and its fixings. With
  * \f$ z^* \f$ the optimal value and \f$ p^s_t \geq 0 \f$ by how much the
  * least cost of a schedule with \f$ u_t = s \f$ exceeds it
  * (\f$ +\infty \f$ if no schedule has that value), the reduced cost is
  * \f$ rc_t = p^1_t - p^0_t \f$, one of the two being 0, and the dual of
  * the ZOConstraint is \f$ - rc_t \f$, as MILPSolver writes it; a reader
  * gets back \f$ p^1_t = \max\{ 0 , rc_t \} \f$ and \f$ p^0_t = \max\{ 0 ,
  * - rc_t \} \f$, which needs neither \f$ z^* \f$ nor \f$ u^*_t \f$.
  *
  * The contract is that \f$ | rc_t | \f$ is always a valid lower bound on
  * by how much the optimal value of that problem gets worse when \f$ u_t
  * \f$ alone is fixed to the value it does not have in the optimal
  * schedule, exact in the cases below; 0 is the weakest such bound, and it
  * is what is written when nothing is known, so that no indicator of
  * exactness is needed for the bound to be used. Hence a fixing by the
  * bound \f$ L( \lambda ) + | rc_t | \f$ is valid with \f$ L( \lambda ) \f$
  * of the same \f$ \lambda \f$ as the last compute(), i.e., the value of
  * the Lagrangian function at the point where the unit has been solved
  * last, not at another one. A \f$ u_t \f$ fixed in the Block gets 0, and
  * a value that the rules, "FixToMaximum" or the initial state exclude
  * gets \f$ +\infty \f$; only the \f$ u_t \f$ are written, not the
  * start-up and shut-down Variable nor the design variable. The
  * Modification that arrive after the last compute() change nothing until
  * the next one, and after new_var_solution() the reduced costs are still
  * those of the optimal schedule.
  *
  * Each arc \f$ ( v , w ) \f$ of the graph covers the instants
  * \f$ [ h( v ) , h( w ) ) \f$ with the unit on if \f$ v \f$ is an on
  * node (or the source of a unit on before the horizon) and off otherwise,
  * and the arcs of each path cover every instant exactly once. Hence the
  * schedules with \f$ u_t = s \f$ are the paths through one of the arcs of
  * state \f$ s \f$ covering \f$ t \f$, and with \f$ \lambda \f$ the least
  * cost from the source, \f$ \beta \f$ that to the destination and
  * \f$ z^* = \beta( s ) \f$,
  * \f[
  *   p^s_t = \min\bigl\{ \, \lambda( v ) + c_{vw} + \beta( w ) \, :
  *     \, ( v , w ) \mbox{ of state } s \, , \; h( v ) \leq t < h( w )
  *     \, \bigr\} - z^* \, ,
  * \f]
  * the reduced cost of new_var_solution() minimized over the arcs that
  * cover \f$ t \f$: one backward pass on the arcs and a sweep of
  * \f$ O( T ) \f$ for each node, i.e., \f$ O( T^2 ) \f$ with no economic
  * dispatch, done only if some \f$ u_t \f$ has a place. The design
  * variable, if any, enters as the choice between the unit built and not
  * built [see ThermalUnitDPSolverBase::unit_penalties()].
  *
  * What is written, Solver by Solver:
  * - ThermalUnitDPSolver after a compute() with intBoundPrune 0: the exact
  *   values;
  * - ThermalUnitDPSolver after a search by bounds (intBoundPrune 1 or 2,
  *   also with intIncumbent, intUseEstimate, intReuse, intBoundLag and any
  *   intWCtgIntervals and intSweepDom): lower bounds, as the economic
  *   dispatches of some on nodes have not been solved, or have been
  *   stopped by the budget [see EDSolver::set_bound()] or by the domination
  *   of intSweepDom before the last instant of the run, an infinite cost
  *   being then not known rather than infeasible; the cost of such an arc
  *   is replaced by the largest of its bound of the class comment (its
  *   fixed part plus \f$ \sum_t \underline{c}_t \f$ over its on-run), of
  *   the bound \f$ \ell_\mu \f$ of the run if bit 0 of intBoundLag has
  *   acted, and of \f$ h( v ) - h( w ) \f$ of the search, \f$ h \f$ being
  *   consistent, which carries the bounds of the runs kept by intReuse;
  *   \f$ \beta( v ) \f$ is raised to \f$ h( v ) \f$ and \f$ z^* \f$ is the
  *   optimal value of the search, hence each \f$ p^s_t \f$ is not above
  *   the true one;
  * - ThermalUnitDPSolver after a run stopped at the cutoff [see
  *   intUseCutOff], whose optimal value is not known, on a unit with labels
  *   (e.g., NuclearUnitDPSolver), whose arcs are not stored, and after a
  *   lazy path: 0;
  * - ThermalUnitExtDPSolver: 0 [see ThermalUnitDPSolverBase];
  * - BatteryUnitDPSolver: nothing, the units it accepts having no free
  *   binary Variable;
  * - ConversionUnitDPSolver: on a unit of one module with no design and no
  *   run of one instant left to the branching, those of its inner
  *   ThermalUnitDPSolver, exact or bounds as there, in the BoxConstraint
  *   "Commitment_Bound_Conversion"; nothing otherwise. */
 void get_var_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/

 /// extends Solver::int_par_type_S with the ThermalUnitDPSolver parameters
 enum int_par_type_TUDPS {
  intParMinN = intLastAlgPar , ///< min time horizon for the parallel DP path
  /**< The per-ON-node Economic Dispatch sweep in compute_EDPs() is run in
   * parallel (over the threads of the pool set by intMaxThread) only when the
   * time horizon is at least intParMinN; below it the thread-dispatch
   * overhead is not amortised and the solver stays serial. Defaults to the
   * compile-time TUDPS_PAR_MIN_N; set it to 0 to force the parallel path on
   * every horizon. */
  intBoundPrune ,  ///< the search of the graph by bounds
  /**< 0 (default) solves the economic dispatch of every on node and runs the
   * shortest path in topological order; 1 searches the graph in topological
   * order, skipping the nodes that the bound of the class comment proves
   * useless and stopping the economic dispatches likewise; 2 (as any other
   * value) does the same in the order of the bound, i.e., by the best-first
   * search of strAStarScheme. The value and the schedule are those of 0
   * (with labels, the value, the dominated on nodes making ties go
   * otherwise; see the class comment). The parameter of the same name of
   * ThermalUnitExtDPSolver means another thing: there it is whether the
   * states are removed by bounds at all, 1 (yes) by default, there being no
   * order of search to choose [see ThermalUnitExtDPSolver::intBoundPrune];
   * hence the same value in a BlockSolverConfig that attaches both Solvers
   * does not do the same in the two, and the default differs (0 here). A
   * new value asks for the run again at the next compute(). */
  intUseCutOff ,   ///< whether dblUpCutOff bounds the search
  /**< 0 (default): dblUpCutOff is not used. 1: with intBoundPrune nonzero,
   * a finite dblUpCutOff \f$ c \f$ bounds the search as an incumbent of
   * value \f$ c \f$ with no schedule would [see the class comment], on a
   * unit with no design variable; if no schedule of value at most \f$ c \f$
   * is found, compute() returns kCutOff, get_lb() is \f$ c \f$ (the optimum
   * is not smaller, up to the error of dblDomEps), get_ub() the value of
   * the schedule found, if any, and the solution is that schedule, if any,
   * as in ThermalUnitExtDPSolver. A change of the value, or of dblUpCutOff
   * when it is 1, asks for the run again. */
  intUseEstimate , ///< whether the estimate bounds the search
  /**< 0 (default): the estimate of set_value_estimate() is not used. 1:
   * with intBoundPrune nonzero, its upper end, less \f$ Q^* \f$ and made
   * weaker by the accuracy of the Solver [see
   * ThermalUnitDPSolverBase::estimate_level()], bounds the search [see the
   * class comment], on a unit with no design variable; if the search finds
   * no schedule within it, the search is made again without it [see
   * get_num_estimate_retries()]. The value and the schedule are those of 0
   * (with labels, the value). */
  intIncumbent ,   ///< the schedules that bound the search
  /**< A bit mask, 0 by default, of the schedules whose cost bounds the
   * search with intBoundPrune nonzero [see the class comment], on a unit
   * with no labels and no design variable: bit 0 is the schedule of the
   * last run, which is kept until the graph is made again (a change of the
   * initial state or of the fixings, or a reload of the data), and whose
   * cost at the current costs is computed again at each run [see
   * ThermalUnitDPSolverBase::schedule_cost()]; bit 1 is the best path of
   * the graph whose arcs cost what the last run has found of them, only
   * where it has found it exactly, raised by the largest change of their
   * cost since then [see intReuse], an upper bound on the cost of a
   * schedule without a schedule, which asks for intReuse nonzero. The cost
   * of a schedule being at least the optimum, the value and the schedule
   * are those of 0. */
  intReuse ,       ///< the runs whose costs of the arcs are kept
  /**< 0 (default) none; K > 0, with intBoundPrune nonzero on a unit with no
   * labels and no design variable, the costs of the power of the arcs of the
   * on nodes found exactly by the last K runs, at their prices, kept until
   * the graph is made again or the quadratic term changes, with \f$ h \f$ of
   * the class comment of each of these runs. The bound of an arc
   * \f$ ( v , w ) \f$ of an on node is then also the cost kept, or where
   * it is not known \f$ h( v ) - h( w ) \f$ of that run less the fixed
   * part of the arc (\f$ h \f$ being consistent, and until the fixed costs
   * change), for each run kept, plus the least change of the cost of its
   * power from the prices of that run to the current ones over the box of
   * the output of each instant [see ThermalUnitDPSolverBase::Drift], lowered
   * by the rounding; the fixed part of the arc is exact. The bound is valid,
   * the path of the search is that of intBoundPrune 0 (the costs of the
   * search by strAStarScheme are shifted as without the runs kept, so that
   * the ties within the rounding go the same way), and the run expands fewer
   * nodes and solves fewer economic dispatches, the more so the smaller the
   * change of the prices. The cost is a double per arc of an on node and per
   * node, per run kept, about 1.8 MB for a unit over a week (168 instants)
   * and 35 MB over a month. */
  intWCtgIntervals , ///< the intervals of the band in the cost-to-go W
  /**< The number of the intervals into which the cost-to-go \f$ W \f$ of
   * the class comment (and the one per label of a unit with labels) splits
   * the range of the power at each instant at which a reserve is rewarded,
   * so as to keep the ramp terms of the band of the reserves [see
   * ThermalUnitDPSolverBase::build_ramp_ctg()]: 0 (default) \f$ K =
   * \lfloor T / 8 \rfloor \f$ intervals if \f$ K \geq 16 \f$, i.e., from
   * \f$ T = 128 \f$ on, and none below, where the band is bounded by the
   * fixed tent \f$ ( \Delta^+_s + \Delta^-_s ) / 2 \f$; K > 0, K
   * intervals at every horizon; -1, the fixed tent at every horizon; a
   * value below -1, no \f$ W \f$ at all, i.e., \f$ h \f$ is the
   * shortest path of the class comment alone (with the bounds of intReuse
   * and of bit 0 of intBoundLag, if any) and no economic dispatch is
   * stopped by \f$ W^{on} \f$, nor by the \f$ W_\mu \f$ of bit 1 of
   * intBoundLag, which is built only with \f$ W \f$ (the stop of bit 2
   * of intBoundLag and that by \f$ R_k \f$ stay). With intBoundPrune 0
   * it is not used, \f$ W \f$ being built only by the search by bounds.
   * Every choice gives a valid and consistent \f$ h \f$ (the shortest
   * path alone is one), hence the value and the schedule are those of
   * intBoundPrune 0, and only the work changes: K intervals cost
   * \f$ O( K ) \f$ minimisations per rewarded instant in the building of
   * \f$ W \f$, against one sliding minimum with the fixed tent and none
   * with no \f$ W \f$, and the larger K the closer \f$ W \f$ is to the
   * cost-to-go with the band (with few intervals it may be lower than with
   * the fixed tent, neither of the two dominating the other). The line of
   * the log [see Solver::strLogFileName] of a search by bounds gives the
   * seconds of the building of \f$ W \f$ (bounds W time) apart from those
   * of all the bounds (bounds time). A change of the value does not ask
   * for the run again. */
  intBoundLag ,    ///< the Lagrangian bounds of the search
  /**< A bit mask, 0 by default, of the uses, with intBoundPrune nonzero,
   * of the multipliers \f$ \mu \geq 0 \f$ of the rows \f$ r_t + p_t -
   * p_{t-1} \leq \Delta^+_t \f$ and \f$ r_t - p_t + p_{t-1} \leq
   * \Delta^-_t \f$ of the instants inside an on-run, one pair per instant
   * shared by all the arcs [see ThermalUnitDPSolverBase::LagMu]. With the
   * rows moved into the cost the power of an on-run separates by instant,
   * and the sum of the minima by instant and role \f$ q^\tau_t( \mu ) \f$
   * of ThermalUnitDPSolverBase::LagMin over the run, by weak duality, is a
   * lower bound \f$ \ell_\mu( v , w ) \f$ on its cost for every
   * \f$ \mu \geq 0 \f$, made of prefix sums. Bit 0 (value 1): the bound
   * of an arc of an on node of the class comment is also \f$ \ell_\mu( v ,
   * w ) \f$ plus the fixed part of the arc, lowered by \f$ 3 \eta_\mu ( k
   * - i + 1 ) \f$ for the run \f$ i , \ldots , k \f$, \f$ \eta_\mu \f$
   * the rounding of a minimum [see
   * ThermalUnitDPSolverBase::lag_minima()]; the maximum of two lower
   * bounds of an arc is one, hence \f$ h \f$ stays consistent. Bit 1
   * (value 2): \f$ h \f$ also takes the cost-to-go \f$ W_\mu \f$ of
   * ThermalUnitDPSolverBase::build_ramp_ctg() with the same \f$ \mu \f$,
   * as it takes \f$ W \f$, and the economic dispatches are stopped by
   * it as by \f$ W \f$ (not with labels, nor without \f$ W \f$ [see
   * intWCtgIntervals]). Bit 2 (value 4): the economic
   * dispatch of an expanded on node \f$ v \f$ at \f$ i \f$ is also
   * stopped after the first \f$ k \f$ at which
   * \f[
   *   \Lambda( v ) + \min_p \bigl( z_{i,k}( p ) + ( \mu^d_{k+1} -
   *     \mu^u_{k+1} ) p \bigr) + \sum_{ t = i }^{ k } c_t + H^{in}_{k+1}
   *     > U + \epsilon + 3 \eta_\mu ( T + 1 ) + \epsilon_W \, ,
   * \f]
   * \f$ \epsilon_W \f$ the rounding of \f$ W \f$, with \f$ H^{in}_{T-1}
   * = q^{in}_{T-1} + c_{T-1} \f$ and \f$ H^{in}_t = c_t + \min\{
   * q^{st}_t + c^{sd}_{t+1} + \min_e h( ( t + 1 , e ) ) \, , \;
   * q^{in}_t + H^{in}_{t+1} \} \f$, the least cost by \f$ \mu \f$ of
   * being on at \f$ t \f$ inside a run (the row \f$ t \f$ in the cost,
   * its term in \f$ p_{t-1} \f$ moved to \f$ z \f$), shutting down at
   * any instant: no continuation of the run beyond \f$ k \f$ costs less
   * than the left-hand side, by the same weak duality. The bounds by
   * instant of the class comment, \f$ R_k \f$ and the bounds of intReuse
   * stay those of \f$ \mu = 0 \f$, since a single \f$ q^\tau_t( \mu )
   * \f$ is not a bound on the cost of an instant. The multipliers are a
   * state of the Solver, kept from one run to the next until the graph is
   * made again or the quadratic term changes (0 at first): each run makes
   * intBoundLagSteps steps of the projected supergradient ascent of
   * AdaGrad on the bound of \f$ s \f$ with the arcs \f$ \ell_\mu \f$
   * alone, whose supergradient is the vector of the rows at the minimisers
   * by instant along its shortest path, and keeps the best multipliers
   * found. Every \f$ \mu \f$ gives valid bounds, hence the value and
   * the schedule are those of intBoundPrune 0, and only the work changes:
   * each step costs \f$ O( T ) \f$ minima by instant, only at the
   * instants that \f$ \mu \ne 0 \f$ touches, and a pass on the arcs,
   * \f$ W_\mu \f$ as much as \f$ W \f$, and the stop of bit 2 one
   * minimum of a function of the sweep per instant; the line of the log
   * of a search by bounds gives the seconds of the ascent (bounds LAG
   * time), those of \f$ W_\mu \f$ being in those of \f$ W \f$ [see
   * intWCtgIntervals]. A change of the value does not ask for the run
   * again. */
  intBoundLagSteps , ///< the steps of the ascent of intBoundLag
  /**< The number \f$ m \geq 0 \f$ of the steps of the supergradient ascent
   * of the multipliers of intBoundLag in each run, from those of the run
   * before; 10 by default, with \f$ m = 0 \f$ the multipliers stay those
   * of the last run that has moved them (0 at first). A change of the
   * value does not ask for the run again. */
  intSweepDom ,    ///< the domination of the sweeps of different on nodes
  /**< 0 (default) none; 1, with intBoundPrune nonzero on a unit with no
   * labels, the sweep of an expanded on node \f$ i \f$ is also stopped
   * after the first \f$ k \f$ at which the state of another sweep at
   * \f$ k \f$ dominates its own, as ThermalUnitExtDPSolver removes its
   * states [see ThermalUnitDPSolverBase::prune_states()]. The state of
   * the sweep of \f$ i \f$ at \f$ k \f$ is \f$ g_{i,k}( p ) = \Lambda( i
   * ) - f_i + z_{i,k}( p ) \f$, with \f$ f_i = \sum_{ t < i } c_t \f$,
   * so that \f$ g_{i,k}( p ) + \sum_{ t \leq k } c_t \f$ is the cost of
   * the path to \f$ ( i , 1 ) \f$ and of the run on up to \f$ k \f$ with
   * the power \f$ p \f$ there; the sweep stops, after it has read
   * \f$ \mathrm{ED}( i , k ) \f$, if a state \f$ g_{w,k} \f$ registered
   * by the sweep of another on node \f$ w \f$ of the same search has
   * \f$ \mathrm{dom}\, g_{i,k} \subseteq \mathrm{dom}\, g_{w,k} \f$ and
   * \f[
   *   g_{w,k}( p ) \leq g_{i,k}( p ) - \delta + \varepsilon / T
   *   \quad \forall p \in \mathrm{dom}\, g_{i,k} \, ,
   * \f]
   * and if every shut-down that the run of \f$ i \f$ may make after
   * \f$ k \f$ is one that the run of \f$ w \f$ may make, i.e., \f$ w
   * \leq i \f$, or \f$ k + 1 \geq w + \tau^+ \f$ (the run of \f$ w \f$ is
   * \f$ \tau^+ \f$ long at \f$ k \f$), the source of a unit on before
   * the horizon counting as an on node whose first shut-down is the
   * first instant at which it may be off; the arcs of the runs of
   * \f$ i \f$ that end after \f$ k \f$ get an infinite cost, which is not
   * taken as a proof of infeasibility by the costs kept of intReuse. Here
   * \f$ \varepsilon \f$ is dblDomEps [see ThermalUnitDPSolverBase] and
   * \f$ \delta = 2 \cdot 10^{-9} ( 1 + \sigma + M T ) \f$, \f$ \sigma \f$
   * the scale of the class comment and \f$ M \f$ that of the search of
   * strAStarScheme (0 with intBoundPrune 1), at least the gap within
   * which the search takes two costs as equal. In fact, every
   * continuation of the run of \f$ i \f$ from \f$ ( k , p ) \f$ (on with
   * the ramps from \f$ p \f$, then off at some \f$ j > k \f$ with the
   * shut-down limit, then any path from \f$ ( j , 0 ) \f$) depends only
   * on \f$ k \f$, on \f$ p \f$ and on the shut-downs that the minimum up
   * time allows, the reserve of an instant depending only on the power
   * there and at the instant before; a state is registered at \f$ k \f$
   * only before the first instant fixed off after the start of its run,
   * where the sweep then stops, so that the arcs of \f$ i \f$ and
   * \f$ w \f$ after \f$ k \f$ go into the same off nodes; hence the same
   * continuation of \f$ w \f$ costs at least \f$ \delta - \varepsilon / T
   * \f$ less. If the sweep of \f$ w \f$ has stopped at some \f$ k' > k
   * \f$, by the budget or by \f$ W \f$, every continuation of \f$ w \f$
   * beyond \f$ k' \f$ costs more than \f$ U + \epsilon \f$, and so does
   * every one of \f$ i \f$, \f$ U \f$ not growing within a search; if it
   * has stopped by the domination of a third sweep, the instants of the
   * stops grow along the chain, which ends. Each sweep registers its
   * state at each instant before its stop, and the states are emptied at
   * every search (also at those made again without an incumbent [see
   * the class comment]), each being the cost of a path of the graph;
   * the label \f$ \Lambda( i ) \f$ of a node expanded by the best-first
   * search is the least cost of the paths into it that the expansions so
   * far have generated. A sweep stopped by the domination is made again
   * when the node is expanded again with a smaller \f$ \Lambda( i ) \f$,
   * whatever its budget, and the arcs that a sweep made again finds
   * infinite keep the cost that an earlier sweep of the same search has
   * found. Therefore, with \f$ \varepsilon = 0 \f$, no path that is
   * optimal, nor one whose cost is within \f$ \delta \f$ of the optimum,
   * loses an arc, and the value and the schedule are those of
   * intBoundPrune 0; with \f$ \varepsilon > 0 \f$ the value is within
   * \f$ \varepsilon \f$ of it, and get_lb() subtracts the error as with
   * labels. It acts only when the search expands one node at a time
   * (intBoundPrune 1, or strAStarScheme "astar", which the others are with
   * one worker), so that the result is the same whatever the threads,
   * and neither in the full pass of intBoundPrune 0, which the pool of
   * new_var_solution() and the penalties of the fixings need whole, nor
   * in the recovery of the schedule. The states cost a PQFun per instant
   * of each sweep, about 1.5 MB for 1000 instants of 30 pieces; the line
   * of the log of a search by bounds then ends with the sweeps stopped by
   * the domination. A change of the value does not ask for the run
   * again. */
  intLastAlgParTUDPS ///< 1st allowed new int parameter for derived classes
  };

 /// extends Solver::str_par_type_S with the ThermalUnitDPSolver parameters
 enum str_par_type_TUDPS {
  strAStarScheme = strLastAlgPar ,  ///< the best-first search of
                                    ///< intBoundPrune = 2
  /**< The search of intBoundPrune = 2 [see the class comment], by its name:
   * "astar" is the A* of P.E. Hart, N.J. Nilsson, B. Raphael, "A formal
   * basis for the heuristic determination of minimum cost paths", IEEE
   * Transactions on Systems Science and Cybernetics 4(2), 100-107, 1968,
   * doi:10.1109/TSSC.1968.300136, which expands one node at a time, with
   * the heuristic h of the class comment; "batch" (the default)
   * is the batch A*, which takes at each step the nodes of least bound up
   * to a fixed number and expands them at once on the pool of threads of
   * the Solver, with the result and the counters of the search whatever the
   * threads; "hda" is the hash distributed A* of A. Kishimoto, A.
   * Fukunaga, A. Botea, "Scalable, parallel best-first search for optimal
   * sequential planning", ICAPS 2009, 201-208,
   * doi:10.1609/icaps.v19i1.13350, each node expanded by the thread that
   * its hash assigns it to; "farm" is a master that hands the nodes to the
   * other threads, which expand them, and "kbfs" the same by synchronous
   * rounds, i.e., the K-best-first search of A. Felner, S. Kraus, R.E.
   * Korf, "KBFS: K-best-first search", Annals of Mathematics and Artificial
   * Intelligence 39(1-2), 19-39, 2003, doi:10.1023/A:1024452529781, with K
   * the number of the nodes handed out in a round. The threads are those
   * of intMaxThread, the caller included (the master among them), and with
   * intMaxThread 1, or a time horizon below intParMinN, the search is A*.
   * The value and the schedule are the same for all; "hda" and "farm" may
   * expand different nodes from one run to the next, and only "astar" and
   * "batch" drop the dominated on nodes of a unit with labels [see
   * dominated()]. The name of another search makes set_par() throw
   * std::invalid_argument. */
  strLastAlgParTUDPS  ///< 1st allowed new string parameter for derived
                      ///< classes
  };

 using ThermalUnitDPSolverBase::set_par;  // keep the others visible
 using ThermalUnitDPSolverBase::get_int_par;
 using ThermalUnitDPSolverBase::get_dbl_par;
 using ThermalUnitDPSolverBase::get_str_par;

 /// honored parameters: intMaxThread (workers), intParMinN (threshold),
 /// intBoundPrune (the search by bounds), intUseCutOff, intUseEstimate,
 /// intIncumbent, intReuse, intWCtgIntervals, intBoundLag,
 /// intBoundLagSteps, intSweepDom and intMaxSol [see new_var_solution()]
 void set_par( idx_type par , int value ) override {
  switch( par ) {
   case( intUseCutOff ):
    // another use of the cutoff asks for the run again
    if( f_use_cut != ( value != 0 ) ) {
     f_use_cut = ( value != 0 );
     if( f_Block )
      invalidate( eCosts );
     }
    return;
   case( intUseEstimate ): f_use_est = ( value != 0 ); return;
   case( intIncumbent ): f_incumbent = value; return;
   case( intReuse ):
    f_reuse = std::max( value , 0 );
    if( f_arch.size() > std::size_t( f_reuse ) )
     f_arch.resize( f_reuse );
    return;
   case( intWCtgIntervals ): f_wctg_intervals = value; return;
   case( intBoundLag ): f_bound_lag = value; return;
   case( intBoundLagSteps ): f_lag_steps = std::max( value , 0 ); return;
   case( intSweepDom ): f_sweep_dom = value; return;
   }
  if( par == intMaxThread ) {
   f_max_thread = value;
   return;
   }
  if( par == intMaxSol ) {
   f_max_sol = value;
   return;
   }
  if( par == intParMinN ) {
   f_par_min_n = value;
   return;
   }
  if( par == intBoundPrune ) {
   // another search asks for the run again, as intUseCutOff
   if( ( f_bound_prune != value ) && f_Block )
    invalidate( eCosts );
   f_bound_prune = value;
   return;
   }
  ThermalUnitDPSolverBase::set_par( par , value );
  }

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  switch( par ) {
   case( intUseCutOff ): return( f_use_cut ? 1 : 0 );
   case( intUseEstimate ): return( f_use_est ? 1 : 0 );
   case( intIncumbent ): return( f_incumbent );
   case( intReuse ): return( f_reuse );
   case( intWCtgIntervals ): return( f_wctg_intervals );
   case( intBoundLag ): return( f_bound_lag );
   case( intBoundLagSteps ): return( f_lag_steps );
   case( intSweepDom ): return( f_sweep_dom );
   }
  if( par == intMaxThread )
   return( f_max_thread );
  if( par == intMaxSol )
   return( f_max_sol );
  if( par == intParMinN )
   return( f_par_min_n );
  if( par == intBoundPrune )
   return( f_bound_prune );
  return( ThermalUnitDPSolverBase::get_int_par( par ) );
  }

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( Solver::get_num_int_par() + intLastAlgParTUDPS - intLastAlgPar );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  if( ( par == intBoundPrune ) || ( par == intUseCutOff ) ||
      ( par == intUseEstimate ) || ( par == intIncumbent ) ||
      ( par == intReuse ) || ( par == intWCtgIntervals ) ||
      ( par == intBoundLag ) || ( par == intSweepDom ) )
   return( 0 );
  if( par == intBoundLagSteps )
   return( 10 );
  return( par == intParMinN ? TUDPS_PAR_MIN_N
                            : Solver::get_dflt_int_par( par ) );
  }

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intBoundPrune" )
   return( intBoundPrune );
  if( name == "intUseCutOff" )
   return( intUseCutOff );
  if( name == "intUseEstimate" )
   return( intUseEstimate );
  if( name == "intIncumbent" )
   return( intIncumbent );
  if( name == "intReuse" )
   return( intReuse );
  if( name == "intWCtgIntervals" )
   return( intWCtgIntervals );
  if( name == "intBoundLag" )
   return( intBoundLag );
  if( name == "intBoundLagSteps" )
   return( intBoundLagSteps );
  if( name == "intSweepDom" )
   return( intSweepDom );
  return( name == "intParMinN" ? intParMinN
                               : Solver::int_par_str2idx( name ) );
  }

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string name = "intParMinN";
  static const std::string bname = "intBoundPrune";
  static const std::string names[] = { "intUseCutOff" , "intUseEstimate" ,
                                       "intIncumbent" , "intReuse" ,
                                       "intWCtgIntervals" , "intBoundLag" ,
                                       "intBoundLagSteps" , "intSweepDom" };
  if( idx == intBoundPrune )
   return( bname );
  if( ( idx >= intUseCutOff ) && ( idx < intLastAlgParTUDPS ) )
   return( names[ idx - intUseCutOff ] );
  return( idx == intParMinN ? name : Solver::int_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/

 /// honored parameters: dblRAccSol and dblAAccSol [see new_var_solution()],
 /// dblDomEps [see ThermalUnitDPSolverBase::dblDomEps] and dblUpCutOff,
 /// which asks for the run again where it bounds [see intUseCutOff]
 void set_par( idx_type par , double value ) override {
  if( ( par == dblUpCutOff ) && f_use_cut && ( value != f_up_cut ) &&
      f_Block )
   invalidate( eCosts );
  if( par == dblRAccSol )
   f_racc_sol = value;
  else
   if( par == dblAAccSol )
    f_aacc_sol = value;
   else
    ThermalUnitDPSolverBase::set_par( par , value );
  }

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  if( par == dblRAccSol )
   return( f_racc_sol );
  if( par == dblAAccSol )
   return( f_aacc_sol );
  return( ThermalUnitDPSolverBase::get_dbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/

 /// honored parameter: strAStarScheme, which throws std::invalid_argument
 /// if the name is not that of a search of the Solver
 void set_par( idx_type par , std::string && value ) override;

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( Solver::get_num_str_par() + strLastAlgParTUDPS - strLastAlgPar );
  }

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override {
  static const std::string dflt = "batch";
  return( par == strAStarScheme ? dflt
                                : Solver::get_dflt_str_par( par ) );
  }

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override {
  return( par == strAStarScheme ? f_astar_scheme
                                : Solver::get_str_par( par ) );
  }

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  return( name == "strAStarScheme" ? strAStarScheme
                                   : Solver::str_par_str2idx( name ) );
  }

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  static const std::string name = "strAStarScheme";
  return( idx == strAStarScheme ? name : Solver::str_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 /// the reduced costs of the commitment of the last compute()
 /** Fills \p rc , of size the time horizon, with the reduced cost
  * \f$ rc_t = p^1_t - p^0_t \f$ of each \f$ u_t \f$ not fixed in the Block
  * at the last compute(), and NaN where \f$ u_t \f$ is fixed there [see
  * get_var_solution(), whose cases say when the values are exact and when
  * lower bounds]. Returns false, with \p rc untouched, if there is nothing
  * of the last compute() (none yet, or one that threw), if the problem had
  * no schedule, if the run stopped at the cutoff, for a unit with labels and
  * after a lazy path. The mutex of the Solver is not taken, as in
  * get_var_solution(). */
 bool commitment_reduced_costs( std::vector< double > & rc ) const;

 /// one pass backward on the arcs of the graph, with their costs
 /** Computes, backward in the topological order, the least cost from each
  * node to the destination over the arcs of the graph with their costs, as
  * the pool of new_var_solution() does, and returns that of the source,
  * i.e., the optimal value if the economic dispatches of all the on nodes
  * are solved; it allocates nothing after the first call on a graph. It
  * needs the arcs of a full pass: after a compute() with intBoundPrune 0
  * on a unit without labels nor design, and it returns +INF otherwise, as
  * new_var_solution() returns false. It reads the graph of the last
  * compute() until the next one, which a set_par() that asks for the run
  * again does not change [see f_path_ok]. It is the bare pass on the arcs,
  * with no economic dispatch, which a derived class may time to compare it
  * with a solve. */
 double backward_pass( void );

 /// builds the graph
 void build_graph( void );

 /// prices again the fixed part (cost1) of the arcs of the graph
 /** After a change of the start-up, shut-down, constant or reactive costs
  * only [see invalidate()], the graph is the same, and so are the arcs, but
  * not their fixed costs; they are given the costs that build_graph() would
  * give them. Only the arcs of a unit without labels are stored, those of
  * a unit with labels being priced when they are made. */
 void price_arcs( void );

 /// computes the EDPs
 void compute_EDPs( void );

 /// implements the min-path algorithm
 void min_path( void );

 /// computes the variable values and the total cost
 void compute_solutions( void );

 /// the EDPs and the min-path at once, by bounds [see intBoundPrune]
 void bound_search( void );

 /// one search by bounds with the bound \p ub on the cost of the optimal
 /// path [see the class comment], +INF for none, after build_bounds()
 void bound_run( double ub );

 /// the EDPs and the min-path at once, the sweeps of the reached on nodes
 /// only [see the class comment]
 void lazy_path( void );

 /// read all the parameters from the ThermalUnitBlock
 void load_parameters( void ) override;

 /// drops the stages that the change \p what invalidates
 void invalidate( change_kind what ) override;


/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE TYPES ---------------------------------*/
/*--------------------------------------------------------------------------*/

 /// stage of the computation
 enum stage_value
 {
  start = 0 ,
  graph_OK = 1 ,
  edps_OK = 2 ,
  path_OK = 3 ,
  sol_OK = 4
 };

/*--------------------------------------------------------------------------*/
 /// a state of a sweep in the domination of intSweepDom
 /** \f$ g_{i,k} = z_{i,k} + \f$ off of the class comment, with the
  * domain, the minimum of \f$ z_{i,k} \f$, the first instant at which the
  * run may shut down and the topological index of its on node. */

 struct DomState {
  PQFun z;
  double off{ 0 };
  double lo{ 0 };
  double hi{ 0 };
  double zmin{ 0 };
  Index first{ 0 };
  Index owner{ 0 };
  };

 /// the states of the sweeps of a search, by instant [see intSweepDom]
 /** at[ k ][ j ] for j < n[ k ] are the states registered at k, the
  * others keeping their storage for the next search; tol is the
  * tolerance of the comparison, \f$ \varepsilon / T - \delta \f$, and
  * slack \f$ \varepsilon / T \f$. */

 struct DomArchive {
  std::vector< std::vector< DomState > > at;
  std::vector< std::size_t > n;
  double tol{ 0 };
  double slack{ 0 };
  };

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS EDSolver --------------------------------*/
/*--------------------------------------------------------------------------*/
 /// base class for the Economic Dispatch Solver
 /** EDSolver is a base class that defines a minimal interface between the
  * ThermalUnitDPSolver and the solvers of the individual Economic Dispatch
  * Problems that give the cost of the arc in the DP. This is geared towards
  * solvers that can cheaply compute all the costs of all the arcs
  * ( h , h ), ( h , h + 1 ), ..., ( h , n ) in one blow, as the DP
  * solver does. However, it being virtual other implementations may be
  * considered. */

 class EDSolver
 {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

  public:

/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/

  explicit EDSolver( ThermalUnitDPSolver * s ) : f_solver( s ) {}

  virtual ~EDSolver() = default;

/*--------------------- PUBLIC METHODS OF THE CLASS ------------------------*/

  /// sizes the buffers for the current time horizon
  /** Called whenever the time horizon changes: the buffers are those of a
   * run that starts at 0, the longest one, and they serve the runs from
   * every instant. */

  virtual void resize( void ) = 0;

  /// the runs of the next compute_costs() start at \p h
  /** Sets the instant \p h of the start of the runs, the label \p lab of
   * the on-state they start in and the range [ \p lo , \p hi ] of their
   * power at \p h [see ThermalUnitDPSolverBase::start_labels()], which
   * only the labelled economic dispatch reads, and the last instant that
   * the next compute_costs() reaches to \f$ T - 1 \f$ [see set_last()].
   * The runs that start at 0 of a unit on before the horizon are those of
   * the source, which continue from InitialPower. */

  void set_start( Index h , Index lab = 0 , double lo = - TUDPINF ,
                  double hi = TUDPINF ) {
   f_h = h;
   f_lab = lab;
   f_lo = lo;
   f_hi = hi;
   f_last = f_solver->time_horizon ? f_solver->time_horizon - 1 : 0;
   f_keep = false;
   f_dom_stop = f_solver->time_horizon;
   }

  /// the next compute_costs() stops after the instant \p k
  /** The costs of the runs that end after \p k are not computed, and
   * compute_power_variables() may then be asked for the runs that end at
   * \p k or before; this is what the recovery of the schedule needs. The
   * next compute_costs() also keeps what compute_power_variables() reads
   * (the value functions of the instants, or the states with labels), so
   * that the recovery sweeps the run only once, unless \p keep is false
   * (the sweeps of intSweepDom, which only stop at \p k). */

  void set_last( Index k , bool keep = true ) {
   f_last = k;
   f_keep = keep;
   }

  /// compute the dispatch costs of all the runs that start at h
  /** Writes in \p costs[ k E + e ], for \f$ k = h , \ldots , T - 1 \f$
   * and \f$ E \f$ = off_labels(), the value \f$ \mathrm{ED}( h , k ) \f$
   * of (2) of the class comment, i.e., the power-dependent cost of the arc
   * from \f$ ( h , 1 ) \f$ to the off node \f$ ( k + 1 , 0 ) \f$ with
   * label \f$ e \f$ for \f$ k < T - 1 \f$, with \f$ p_k \leq
   * P^{sd}_{k+1} \f$, and of the arc from \f$ ( h , 1 ) \f$ to \f$ d \f$
   * for \f$ k = T - 1 \f$ (in costs[ ( T - 1 ) E ]), with no shut-down
   * limit since the unit is not shut down within the horizon; a thermal
   * unit has \f$ E = 1 \f$. For the source of a unit on before the horizon
   * the run starts at \f$ h = 0 \f$ from InitialPower, rather than from a
   * start-up. The vector is at least \f$ T E \f$ long. */

  virtual void compute_costs( std::vector< double > & costs ) = 0;

/*--------------------------------------------------------------------------*/
  /// compute the optimal powers of the run from h to k
  /** After the compute_costs() that follows set_last( \p k ), writes in
   * \p p[ h ], ..., \p p[ k ] an optimal
   * dispatch of the run \f$ h , \ldots , k \f$ that shuts down into the off
   * node with label \p e if \f$ k < T - 1 \f$, i.e., a minimizer of
   * \f$ \mathrm{ED}( h , k ) \f$, by walking the recursion of the class
   * comment backwards from the minimizer of \f$ z_{h,k} \f$; it also writes
   * the label of each on instant and the tag of the move that reaches it
   * in U_lab and U_move of ThermalUnitDPSolverBase. */

  virtual void compute_power_variables( Index k , Index e ,
                                        std::vector< double > & p ) = 0;

/*--------------------------------------------------------------------------*/
  /// stop the next compute_costs() by a bound
  /** If \p g is not nullptr, the next compute_costs() stops after the
   * first \f$ k < T - 1 \f$ with \f$ \min_p z_{h,k}( p ) + g[ k ] >
   * \f$ \p budget, and writes \f$ +\infty \f$ in costs[ k' ] for all
   * \f$ k' > k \f$ [see intBoundPrune]; with nullptr it computes them all. */

  void set_bound( const double * g , double budget ) {
   f_bnd_g = g;
   f_bnd_budget = budget;
   }

  /// the domination of the next compute_costs() [see intSweepDom]
  /** If \p a is not nullptr, the next compute_costs() of a run that does
   * not start at a label (save the one of a thermal unit) tests, after it
   * has read \f$ \mathrm{ED}( h , k ) \f$ for \f$ k \f$ below the last
   * instant of the run [see set_last()], whether a state of \p a at
   * \f$ k \f$ dominates its own, \f$ z_{h,k} + \f$ \p off, as the class
   * comment says, \p first being the first instant at which its run may
   * shut down and \p owner the topological index of its on node; if one
   * does, it stops there and writes \f$ +\infty \f$ in costs[ k' ] for
   * all \f$ k' > k \f$, otherwise it registers its state in \p a; with
   * nullptr there is no domination. */

  void set_dom( DomArchive * a , double off = 0 , Index first = 0 ,
                Index owner = 0 ) {
   f_dom = a;
   f_dom_off = off;
   f_dom_first = first;
   f_dom_owner = owner;
   }

  /// the instant at which the last compute_costs() has stopped by the
  /// domination of set_dom(), \f$ T \f$ if it has not

  [[nodiscard]] Index dom_stop( void ) const { return( f_dom_stop ); }

  /// the number of instants that the last compute_costs() went through

  [[nodiscard]] Index steps( void ) const { return( f_steps ); }

  /// the entries of the costs that the last compute_costs() made finite
  /** The indices \f$ k E + e \f$ of the costs of the last compute_costs()
   * that are finite, by increasing index; only LabelledEDSolver records
   * them [see the class comment], the others leave this empty. */

  [[nodiscard]] const std::vector< Index > & finite( void ) const {
   return( f_fin );
   }

  /// the states that the last compute_costs() built and kept, summed over
  /// its instants, and the most it kept at an instant (0 for the solvers
  /// that carry no list of states)

  void states( unsigned long & built , unsigned long & kept ,
               unsigned long & peak ) const {
   built = f_built;
   kept = f_kept;
   peak = f_peak;
   }

  /// the error the domination within dblDomEps may have made at each
  /// instant: \p s[ k ] becomes the larger of itself and the largest
  /// excess, within the slack, with which a state at \f$ k \f$ has been
  /// removed by the sweeps since clear_slack() (by the labels of
  /// LabelledEDSolver, or by the domination of set_dom())

  void add_slack( std::vector< double > & s ) const {
   for( Index k = 0 ; k < f_slack.size() ; ++k )
    s[ k ] = std::max( s[ k ] , f_slack[ k ] );
   }

  /// forgets the errors of add_slack()
  void clear_slack( void ) { f_slack.clear(); }

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

  protected:

  /// the ThermalUnitDPSolver using this EDSolver
  ThermalUnitDPSolver * f_solver;

  /// the scratch of the operations on PQFun of the worker that runs this
  /// solver [see ThermalUnitDPSolverBase::Scratch]
  Scratch f_scr;

  Index f_h{ 0 };     ///< the instant the runs start at [see set_start()]
  Index f_lab{ 0 };   ///< the label they start in [see set_start()]
  double f_lo{ 0 };   ///< the range of their power at f_h [see set_start()]
  double f_hi{ 0 };
  Index f_last{ 0 };  ///< the last instant of compute_costs() [see set_last()]
  bool f_keep{ false };  ///< whether compute_costs() keeps [see set_last()]

  const double * f_bnd_g{ nullptr };  ///< the bound of set_bound()
  double f_bnd_budget{ 0 };           ///< the budget of set_bound()
  Index f_steps{ 0 };                 ///< the instants of compute_costs()
  unsigned long f_built{ 0 };         ///< the states of compute_costs()
  unsigned long f_kept{ 0 };          ///< [see states()]
  unsigned long f_peak{ 0 };
  std::vector< Index > f_fin;         ///< the entries of finite()
  std::vector< double > f_slack;      ///< [see add_slack()]

  DomArchive * f_dom{ nullptr };      ///< the states of set_dom()
  double f_dom_off{ 0 };              ///< the offset of set_dom()
  Index f_dom_first{ 0 };             ///< the first shut-down of set_dom()
  Index f_dom_owner{ 0 };             ///< the on node of set_dom()
  Index f_dom_stop{ 0 };              ///< [see dom_stop()]
  PQFun f_dom_z;                      ///< scratch of dom_step()

  /// the test of set_dom() at the instant \p k on \f$ z_{h,k} = \f$ \p z,
  /// whose minimum is \p zmin: true if a state dominates it, in which case
  /// it sets dom_stop(), otherwise it registers it
  bool dom_step( const PQFun & z , double zmin , Index k );

 };  // end( class( EDSolver ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS DPEDSolver ------------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
 /// the economic dispatches of the runs from one instant, by recursion
 /** DPEDSolver computes \f$ \mathrm{ED}( h , k ) \f$ for all \f$ k \f$ by
  * the forward recursion on \f$ z_{h,k} \f$ of the class comment. */

 class DPEDSolver : public EDSolver
 {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

  public:

/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/

  explicit DPEDSolver( ThermalUnitDPSolver * s ) : EDSolver( s ) {}

  virtual ~DPEDSolver() = default;

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

  void resize( void ) override;

  void compute_costs( std::vector< double > & costs ) override;

  void compute_power_variables( Index k , Index e ,
                                std::vector< double > & p ) override;

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

  protected:

  /// coefficients for a variable of the objective function
  struct coeff_t {
   double alfa;
   double beta;
   double gamma;
  };

  /// cost coefficients of the objective function
  std::vector< coeff_t > coeffs;

  /// indices for a piece of the (piece-wise) objective function
  struct pos_t {
   int begt;
   int begm;
  };

  /** For each k = h, ..., n - 1 the vector contains the indices of the pieces
   * of the objective function. */
  std::vector< pos_t > pos;

  /// unconstrained optimal power values
  std::vector< double > unc_p;

  /// constrained optimal power values
  std::vector< double > con_p;

  /// the value functions \f$ z_{h,t} \f$ of compute_costs_reserve()
  /// for t = h , ... , f_zlast, which it keeps after set_last() for
  /// compute_power_variables() (f_zlast < h if none)
  std::vector< PQFun > f_Z;
  Index f_zh{ 0 };
  long f_zlast{ -1 };

  std::vector< double > m;
  std::vector< int > v;

  /// the recursion of the class comment when a reserve cost is negative
  /** Used by compute_costs() when some reserve cost is negative: it carries
  * \f$ z_{h,k} \f$ as a PQFun and computes each step by
  * ThermalUnitDPSolverBase::sliding_min_corr(), which includes the reserve
  * term \f$ g_k \f$ with the ramp terms of its band. It fills the same
  * \p costs[ k ] \f$ = \mathrm{ED}( h , k ) \f$. */
  void compute_costs_reserve( std::vector< double > & costs );

 };  // end( class( DPEDSolver ) );

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS LabelledEDSolver ---------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
 /// the economic dispatches of the runs from one on node with a label
 /** LabelledEDSolver computes the economic dispatches of the runs that
  * start at an on node \f$ ( h , \ell , [ p^{lo} , p^{hi} ] ) \f$ of a
  * unit whose states carry labels [see the class comment]. It carries,
  * for each instant \f$ k \geq h \f$, the list of the on-states of the
  * run, each with its label and its value function, a convex piecewise
  * quadratic PQFun of the power at \f$ k \f$: the states at \f$ h \f$
  * are the start-up in \f$ \ell \f$ with the power in \f$ [ \max\{
  * P^{mn}_h , p^{lo} \} , \min\{ P^{mx}_h , P^{su}_h , p^{hi} \} ] \f$
  * (for the source, those of the moves out of init_label() from
  * InitialPower), and those at \f$ k \f$ are the images of those at
  * \f$ k - 1 \f$ by their moves [see ThermalUnitDPSolverBase::on_moves()
  * and ThermalUnitDPSolverBase::move_steps()]. A state is removed when
  * another one of the same instant, whose label is at least as good [see
  * ThermalUnitDPSolverBase::label_dominates()], has a value function not
  * larger on the whole domain of the former, and it loses the part of its
  * domain where the other one is not larger if trim_domination() [see
  * ThermalUnitDPSolverBase::prune_states()]. The cost of the run that
  * closes at \f$ k < T - 1 \f$ into the off label \f$ e \f$ is the least
  * minimum over \f$ [ P^{mn}_k , P^{sd}_{k+1} ] \f$ of the states at
  * \f$ k \f$ whose label shuts down into \f$ e \f$ [see
  * ThermalUnitDPSolverBase::shut_label()], taken before the domination,
  * with the reserve band under the cap \f$ P^{sd}_{k+1} \f$ as in
  * ThermalUnitExtDPSolver; that of the run to the end is the least minimum
  * of the states at \f$ T - 1 \f$. Unlike DPEDSolver, the value
  * functions comprise the fixed costs \f$ c_t \f$ of the instants and
  * the costs of the moves. */

 class LabelledEDSolver : public EDSolver
 {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

  public:

/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/

  explicit LabelledEDSolver( ThermalUnitDPSolver * s ) : EDSolver( s ) {}

  virtual ~LabelledEDSolver() = default;

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

  void resize( void ) override {}

  void compute_costs( std::vector< double > & costs ) override;

  void compute_power_variables( Index k , Index e ,
                                std::vector< double > & p ) override;

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

  protected:

  /// an on-state of the run: its label is that of mv, the move out of the
  /// state back at the previous instant that reaches it (the tag -1 for the
  /// start-up at h)
  struct State {
   OnMove mv;
   std::size_t back;
  };

  static constexpr std::size_t BAD = std::size_t( -1 );

  /// the sweep from f_h to f_last, the costs of the closing runs in
  /// \p costs if it is not nullptr; with \p keep all the states are kept
  /// in f_allF and f_allS, otherwise only those of the current instant
  void sweep( std::vector< double > * costs , bool keep );

  /// the cost of the run that closes at \p k by the state \p i of f_nF,
  /// f_nS (the states at \p k), whose predecessors are f_F, f_S, with its
  /// minimizer in \p p; +INF if it cannot close there
  double closing( Index k , std::size_t i , double & p );

  /// the domination of the states f_nF, f_nS of the instant \p k [see
  /// ThermalUnitDPSolverBase::prune_states()], with the offset of that
  /// instant [see ThermalUnitDPSolverBase::label_offset()]
  void prune( Index k );

  /// the states of the current instant and of the next one
  std::vector< PQFun > f_F , f_nF;
  std::vector< State > f_S , f_nS;

  /// all the states of the sweep, by instant from f_h [see sweep()]
  std::vector< std::vector< PQFun > > f_allF;
  std::vector< std::vector< State > > f_allS;

  std::vector< OnMove > f_mv;    ///< scratch of the moves
  std::vector< PQFun > f_out;    ///< scratch of the move_steps()
  PQFun f_tmp;                   ///< scratch of closing()
  ShutCap f_sc;                  ///< the readout at f_sc_k [see closing()]
  Index f_sc_k{ 0 };
  bool f_sc_ok{ false };
  PruneScratch f_ws;             ///< scratch of prune()
  /// the answers of label_dominance() [see prune()]
  LabelDomCache f_ldom;

 };  // end( class( LabelledEDSolver ) );

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 class node;  // forward declaration of node

/*--------------------------------------------------------------------------*/
 /// an arc

 class arc
 {
  public:

  arc( void ) : cost1( 0 ) , cost2( 0 ) , tail( nullptr ) {}

  ~arc() = default;

  double cost1;  ///< the part of the cost not on the power (fixed, start-up)
  double cost2;  ///< the power-dependent part of the cost
  node * tail;   ///< (pointer to) the tail node

 };  // end( class( arc ) )

/*--------------------------------------------------------------------------*/
 /// a node

 class node
 {
  public:

  node( void ) : lab( 0 ) , pred( nullptr ) , on( false ) {}

  ~node() = default;

  double lab;                 ///< the label of the node
  node * pred;                ///< the predecessor of the node in the path
  bool on;                    ///< true for an on node, and for the source
                              ///< of a unit on before the horizon
  bool fs{ false };           ///< whether the node has arcs (with labels,
                              ///< those made when it is expanded)
  Index h{ 0 };               ///< the instant of the node (T for d)
  Index elab{ 0 };            ///< the label of the on-state the runs of an
                              ///< on node start in, or of the off-state of
                              ///< an off node (that entering h)
  double lo{ 0 };             ///< the range of the power at h of the runs
  double hi{ 0 };             ///< of an on node [see start_labels()]
  Index id{ 0 };              ///< the index in v_on_nodes or v_off_nodes
  Index topo{ 0 };            ///< the index in the topological order
  std::vector< arc > v_arcs;  ///< the Forward Star of the node (empty with
                              ///< labels, whose arcs are not stored)

 };  // end( class( node ) )

/*--------------------------------------------------------------------------*/
/*---------------------- PRIVATE METHODS OF THE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 // the instant of a node: 0 for the source (it should be "-1", but we
 // make it 0), T for the destination

 static Index h_of_node( const node * n ) { return( n->h ); }

/*--------------------------------------------------------------------------*/

 // reset label and predecessor of a node

 static void init_node( node & nde ) {
  nde.lab = TUDPINF;
  nde.pred = nullptr;
 }

/*--------------------------------------------------------------------------*/

 // reset a node for a fresh build_graph(), reusing its arc storage; lab
 // == 0 means "not yet proved reachable from s"

 static void reset_node( node & nde ) {
  nde.lab = 0;
  nde.pred = nullptr;
  nde.fs = false;
  nde.v_arcs.clear();  // keeps the allocated capacity
 }

/*--------------------------------------------------------------------------*/

 /// sizes the economic dispatch solvers for the current time horizon
 /** The solver f_ed of the sweeps done one at a time, and the f_wed[ w ]
  * of the workers of compute_EDPs() when there are \p nw > 1 of them, are
  * created the first time and sized again only when the time horizon
  * changes [see EDSolver::resize()]. */

 void size_eds( long nw = 1 );

/*--------------------------------------------------------------------------*/

 /// the workers of compute_EDPs(): 1 if it is serial [see intMaxThread]
 long workers( void ) const;

/*--------------------------------------------------------------------------*/

 /// prepares the \p nw > 1 workers of the economic dispatches: the pool
 /// of threads, their solvers and their scratch
 void make_workers( long nw );

/*--------------------------------------------------------------------------*/

 /// the economic dispatches of the nodes \p nd( i ), for i = 0 , ... ,
 /// \p n - 1, on \p nw > 1 threads of the pool [see make_workers()]
 /** Each of the \p nw calls of the pool is a worker w, with its solver
  * f_wed[ w ] and its scratch f_tcost[ w ], that takes the indices one at a
  * time from a counter until there is none left, skips those whose
  * \p nd( i ) is nullptr and calls \p after( i , w ) once it has solved
  * \p nd( i ); each node writes only its own arcs, hence the arcs are
  * those of the serial sweep whatever the threads. */
 template< class F , class A >
 void parallel_eds( std::size_t n , long nw , F && nd , A && after );

/*--------------------------------------------------------------------------*/

 /// the on node at \p h with label \p lab and range [ \p lo , \p hi ]
 /** Returns the on node of build_graph() with these data, which it creates
  * the first time, reachable [see reset_node()]. */

 node & on_node( Index h , Index lab , double lo , double hi );

/*--------------------------------------------------------------------------*/

 /// whether the on node \p nd is dominated by another one [see the class
 /// comment]
 bool dominated( const node & nd ) const;

/*--------------------------------------------------------------------------*/

 /// the scratch of label_exits(), and what it writes
 /** exit holds, for each instant \f$ k \f$ from h to last, the off labels
  * that the runs may shut down into at \f$ k \f$ (beg[ k - h ] is the
  * first of those at k in exit), and end whether some label reaches
  * last; the others are the scratch of the labels. */

 struct ExitScratch {
  std::vector< Index > exit , beg , cur , next;
  std::vector< char > lmark , emark;
  std::vector< OnMove > mv;
  bool end{ false };
  };

 /// the off labels the runs from an on node may close into, by labels
 /** Writes in \p x, for each instant \f$ k \f$ from \p h to \p last, the
  * off labels that the runs from the on node at \p h with label \p lab
  * (from the initial state at 0 if \p src) may shut down into at \f$ k
  * \f$, following the labels of the moves regardless of the power, and
  * whether some label reaches \p last [see ExitScratch]. */

 void label_exits( Index h , Index lab , bool src , Index last ,
                   ExitScratch & x );

/*--------------------------------------------------------------------------*/

 /// the instants of the heads of the arcs of a node of a unit with labels
 /** The arcs of the on node \p nd (or of the source of a unit on before
  * the horizon) go into the off nodes \f$ ( j , e ) \f$ for \f$ j \f$
  * from \p jbeg to \p jend - 1, those of the off node \p nd (or of the
  * source of a unit off before the horizon) into the on nodes of the
  * start-ups at \f$ j \f$ from \p jbeg to \p jend - 1, and into \f$ d
  * \f$ if \p darc: the runs last at least the minimum up or down time and
  * do not reach an instant fixed to the opposite state. */

 void arc_range( const node & nd , Index & jbeg , Index & jend ,
                 bool & darc ) const;

 /// the arcs of an on node of a unit with labels, out of the labels
 /** Calls \p f( w , c1 ) for each arc of the on node \p nd (or of the
  * source of a unit on before the horizon), w being its head and c1 its
  * fixed cost: those into the off nodes \f$ ( j , e ) \f$ of
  * arc_range() and the off labels \f$ e \f$ that the runs may close into
  * at \f$ j - 1 \f$ [see label_exits()], the empty run of the source into
  * \f$ ( 0 , e_0 ) \f$ if the range starts at 0, and into \f$ d \f$ if
  * some label reaches \f$ T - 1 \f$; c1 is the shut-down cost, the
  * economic dispatch comprising the fixed costs. The arcs are those whose
  * costs the sweep of \p nd may make finite [see on_succ()], in the same
  * order. */

 template< class F >
 void on_heads( node & nd , F && f );

 /// the arcs of an on node of a unit with labels, out of its sweep
 /** Calls \p f( w , c1 , c2 ) for each arc of on_heads() whose cost c2,
  * the economic dispatch of its run, is finite, in the same order: the
  * \p n finite costs of the sweep of \p nd are given by \p get( p ) for
  * p = 0 , ... , \p n - 1, each as the pair of its index \f$ k E + e \f$
  * (that of the arc into \f$ ( k + 1 , e ) \f$, or \f$ ( T - 1 ) E \f$
  * that of the arc into \f$ d \f$) and its value, by increasing index
  * [see EDSolver::finite()]. As the labels of the sweep are among those
  * of label_exits(), these are all the arcs whose cost is finite, and the
  * others never lower a label. */

 template< class G , class F >
 void on_succ( const node & nd , std::size_t n , G && get , F && f );

 /// on_succ() out of the sweep of \p ed into \p cost
 template< class F >
 void on_succ( const node & nd , const EDSolver & ed ,
               const std::vector< double > & cost , F && f );

 /// the arcs of an off node of a unit with labels
 /** Calls \p f( w , c1 ) for each arc of the off node \p nd (or of the
  * source of a unit off before the horizon): those into the on nodes of
  * the start-ups at \f$ j \f$ of arc_range(), one per label and range of
  * start_labels() out of the off label after the idle instants [see
  * idle_label()], in their order, at the start-up cost c1, and into \f$ d
  * \f$; their power-dependent cost is 0. The on nodes are read from the
  * table of the start-ups [see start_at()]. */

 template< class F >
 void off_heads( const node & nd , F && f );

 /// the nodes of a unit with labels that the arcs reach, by the labels
 /** Called by build_graph() after the arcs of the source, it makes the
  * nodes that some path from the source reaches, in the order of the
  * topological scan of the arcs, and sets whether each has arcs, by a
  * pass forward and one backward over the instants on the on-states \f$ (
  * t , \ell ) \f$ of the labels rather than by the arcs of each node. The
  * pass forward carries, for each label \f$ \ell \f$ of an on-state at
  * \f$ t \f$, the first instant \f$ h_t( \ell ) \f$ at which a run of an
  * on node reaching it may have started up, i.e.,
  * \f[
  *   h_t( \ell ) = \min\bigl\{ \, h \, : \, ( h , \ell' , [ p^{lo} ,
  *     p^{hi} ] ) \mbox{ an on node, } \ell \mbox{ reached at } t
  *     \mbox{ from } \ell' \mbox{ by the moves, no instant of }
  *     [ h , t ] \mbox{ fixed off } \bigr\} \, ,
  * \f]
  * and the off node \f$ ( t + 1 , e ) \f$, \f$ e \f$ = shut_label( \f$ t ,
  * \ell \f$ ) \f$ \neq \f$ NO_LABEL, is reached if \f$ h_t( \ell ) +
  * \tau^+ \leq t + 1 \f$, which is the union of the exits of
  * label_exits() over the on nodes; the off nodes reached at \f$ t \f$
  * make their on nodes [see off_heads()] as the scan of the arcs does. The
  * pass backward computes, for each on-state reached, the last instant
  * \f$ X_t( \ell ) \f$ at which a run through it may shut down (
  * \f$ +\infty \f$ if it may reach \f$ T - 1 \f$, hence \f$ d \f$), and
  * the on node \f$ ( h , \ell , [ p^{lo} , p^{hi} ] ) \f$ has arcs if
  * \f$ X_h( \ell ) \geq h + \tau^+ - 1 \f$. Both cost \f$ O( \sum_t
  * | L_t | m ) \f$, \f$ L_t \f$ being the labels of the on-states at
  * \f$ t \f$ and \f$ m \f$ the moves of a label, rather than the sum over
  * the on nodes of the labels of their runs. */

 void reach_by_labels( void );

 /// the on nodes of the start-ups at \p j out of the off label \p e
 /** The pair of the first one in f_start_ids and of their number, which
  * the first call for ( \p j , \p e ) makes, the on nodes included [see
  * on_node()]; build_graph() makes all those that the off nodes reached
  * need, hence the table is only read afterwards. */

 std::pair< Index , Index > start_at( Index j , Index e );

/*--------------------------------------------------------------------------*/

 /// the economic dispatches of the runs from the on node \p nd by \p ed
 /** Computes by \p ed the economic dispatches of the runs that start at the
  * on node \p nd, writes them in the arcs of \p nd with \p cost as the
  * scratch (with labels, they stay in \p cost [see EDSolver::finite()]),
  * and returns the instants that the sweep went through; the states of
  * the sweep are added to the counters of the solve if \p count. */

 Index solve_node( EDSolver & ed , node & nd , std::vector< double > & cost ,
                   bool count = true , bool keep = false );

 /// solve_node() stopped by the budget \p b [see EDSolver::set_bound()]
 Index sweep_node( EDSolver & ed , node & nd , double b ,
                   std::vector< double > & cost , bool count = true ,
                   bool keep = false );

/*--------------------------------------------------------------------------*/

 /// the labels of the heads of the arcs of an on node of a unit with
 /// labels, out of the costs of its sweep \p n , \p get [see on_succ()]
 template< class G >
 void relax_on( node & nd , std::size_t n , G && get );

 /// the labels of the heads of the arcs of an off node of a unit with
 /// labels
 void relax_off( node & nd );

/*--------------------------------------------------------------------------*/

 // do the scanning of the forward star of a node of a unit without labels

 static void process_node( node & nde ) {
  for( auto a : nde.v_arcs ) {
   const auto nl = nde.lab + a.cost1 + a.cost2;
   if( ( a.tail )->lab > nl ) {
    ( a.tail )->lab = nl;
    ( a.tail )->pred = &nde;
   }
  }
 }

/*--------------------------------------------------------------------------*/

 /// writes the economic dispatches \p cost in the arcs of the on node \p nd;
 /// with \p keep, an infinite one does not replace the cost of the arc
 void set_arc_costs( node & nd , const std::vector< double > & cost ,
                     bool keep = false );

/*--------------------------------------------------------------------------*/

 /// the bounds of the class comment [see intBoundPrune]
 void build_bounds( void );

/*--------------------------------------------------------------------------*/

 /// the expansion of the node of index \p k in the topological order by
 /// the worker \p w (\p par if there are many) with the budget \p b of
 /// the best-first search of intBoundPrune = 2: the economic dispatches of
 /// an on node, stopped by the budget [see SearchDomain in the .cpp]
 void expand_node( Index k , std::size_t w , double b , bool par );

/*--------------------------------------------------------------------------*/

 /// the reactive term and the design in the label of d, after the path
 void close_path( void );

/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/

 double compute_startup_costs( const node & nd , Index k ) const {
  // the cost of the start-up at k after the off run of the off node nd,
  // [ nd.h , k ) or, for the source of a unit off before the horizon,
  // [ init_up_down_time , k ): that of the instant k plus the one of the
  // start-up tier of the duration of the run
  const Index d = ( & nd == & f_start ) ? Index( long( k ) -
                                                 init_up_down_time )
                                        : k - nd.h;
  return( ( startup_costs.empty() ? 0 : startup_costs[ k ] ) +
          su_tier( d ) );
 }

/*--------------------------------------------------------------------------*/

 double compute_shutdown_costs( Index h , Index k ) const {
  // the cost of the ON-run [ h , k ), which shuts down at k; a run that
  // reaches the end of the horizon never shuts down and pays nothing
  if( shutdown_costs.empty() )
   return( 0 );
  return( shutdown_costs[ k ] );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- PRIVATE FIELDS OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 // NOTE: the data loaded from the ThermalUnitBlock (power/ramp/cost bounds,
 // the spinning-reserve factors and prices, the design and commitment-fixing
 // data, the scalar parameters), the PieceQuad / PQFun value-function type
 // and its operations, and the whole reserve model (reserve_alloc /
 // reserve_alloc_band / reserve_reward / build_reserve_discount /
 // reserve_corr_argmin / sliding_min_corr / ...) live in the base class
 // ThermalUnitDPSolverBase and are inherited. Only the solver-specific
 // reactive increment, the on/off graph, the ED-solver pool and the output
 // are declared here.

 // reactive power q[t] in [reactive_min[t] + reactive_min_on[t] u[t],
 // reactive_max[t] + reactive_max_on[t] u[t]], separable from the
 // active-power DP but gated by the commitment u[t]; reactive_linear_term[t]
 // is its dualized linear cost (empty if the unit has no reactive power).
 // The off-box reward is priced as the constant Q_star; when the box is
 // gated (the _on vectors are non-empty) the per-on-period increment
 // reactive_delta[t] = r_on - r_off of ThermalUnitDPSolverBase is added to
 // the fixed cost of every on-period [see fill_reactive_delta()].


 char stage;                       ///< what has been computed

 node f_start;                     ///< starting node
 node f_end;                       ///< ending node

 /// the on nodes: those at h are v_on_nodes[ i ] for the i in
 /// v_on_at[ h ], in the order of their creation, and only the first
 /// f_non of them belong to the current graph (the others keep the
 /// storage of their arcs for the next build_graph())
 std::deque< node > v_on_nodes;
 std::vector< std::vector< Index > > v_on_at;
 Index f_non{ 0 };
 /// the off nodes, v_off_nodes[ k E + e ] with label e at k, E = f_E
 std::vector< node > v_off_nodes;
 Index f_E{ 1 };                   ///< off_labels() at build_graph()
 bool f_labelled{ false };         ///< has_labels() at build_graph()
 bool f_lazy{ false };             ///< whether the last path is lazy_path()
 bool f_run_bounded{ false };      ///< whether the last search was one by
                                   ///< bounds [see intBoundPrune]
 bool f_run_lag{ false };          ///< whether the bit 0 of intBoundLag
                                   ///< acted in the last search
 /// whether the labels of the nodes and the costs of the arcs are those of
 /// the last compute(), which ended: true at its end, false from the start
 /// of the next one and after set_Block(), whatever invalidate() says in
 /// between, as it only marks what the next compute() has to do
 bool f_path_ok{ false };
 bool f_reprice{ false };          ///< the arcs need price_arcs()
 std::vector< node * > v_topo;     ///< the nodes in the topological order
 Index f_kmin{ 0 };                ///< the first off instant of the source
                                   ///< of a unit on before the horizon
 unsigned long f_narcs{ 0 };       ///< the arcs of a unit with labels that
                                   ///< the last solve made

 // the pool of the eps-optimal schedules [see new_var_solution()]
 int f_max_sol{ 1 };                ///< intMaxSol
 double f_racc_sol{ Inf< double >() };  ///< dblRAccSol
 double f_aacc_sol{ Inf< double >() };  ///< dblAAccSol
 int f_pool_sols{ 1 };              ///< the schedules given since compute()
 double f_pool_val{ 0 };            ///< the value of the current one
 bool f_pool_built{ false };        ///< whether the arcs below are there
 Index f_pool_next{ 0 };            ///< the next arc of v_pool_arcs
 /// the arcs of reduced cost within the tolerances, by increasing reduced
 /// cost: the reduced cost, the node of the arc and its index in v_arcs
 std::vector< std::tuple< double , node * , Index > > v_pool_arcs;
 std::vector< node * > v_pool_succ;  ///< successor on the least cost to d
 std::vector< std::vector< char > > v_pool_used;  ///< arcs in the pool
 /// the predecessors that the current schedule of the pool has changed,
 /// with their values in the shortest path
 std::vector< std::pair< node * , node * > > v_pool_pred;

 /// builds v_pool_arcs, v_pool_succ and v_pool_used
 void pool_build( void );

 /// the least cost from each node to d in f_back, by the topological
 /// order, and the successor that gives it in v_pool_succ if Succ
 template< bool Succ >
 void back_costs( void );

 std::vector< double > f_back;  ///< the least costs of back_costs()

 /// puts back the predecessors of the shortest path
 void pool_restore( void );

 /// the scratch of reach_by_labels(): h_t( l ) of the instant and of the
 /// previous one, the labels of the on-states of each instant t in
 /// f_rl_lab[ f_rl_beg[ t ] , f_rl_beg[ t + 1 ] ), and X_t( l ) of the
 /// instant and of the next one
 std::vector< Index > f_rl_h , f_rl_hp , f_rl_lab , f_rl_beg;
 std::vector< long > f_rl_x , f_rl_xn;

 /// the table of the start-ups of a unit with labels [see start_at()]:
 /// f_start_at[ j E + e ] is the first in f_start_ids of the on nodes of
 /// the start-ups at j out of the off label e and their number, the first
 /// being NO_LABEL if they are not made yet
 std::vector< std::pair< Index , Index > > f_start_at;
 std::vector< Index > f_start_ids;

 /// the scratch of label_exits() of the serial callers, and that of
 /// start_labels()
 ExitScratch f_xs;
 std::vector< std::pair< Index , std::pair< double , double > > > f_ls;

 /// the finite costs of the sweeps of the on nodes of an instant that the
 /// workers of lazy_path() solve, one per node [see EDSolver::finite()]
 std::vector< std::vector< std::pair< Index , double > > > f_slot;

 /// the economic dispatch solver of the sweeps done one at a time: those of
 /// the serial compute_EDPs(), of bound_search() and of the recovery of the
 /// schedule; the sweeps are independent, hence one solver, whose buffers
 /// are those of the longest run, serves them all
 std::unique_ptr< EDSolver > f_ed;
 /// the economic dispatch solvers of the workers of the parallel
 /// compute_EDPs(), one per worker
 std::vector< std::unique_ptr< EDSolver > > f_wed;
 Index ed_pool_th{ 0 };          ///< time horizon the ED solvers are sized for
 bool f_ed_labelled{ false };    ///< whether they are the labelled ones

 int f_max_thread{ 1 };  ///< intMaxThread: 1 = serial, 0 = all the cores
 int f_par_min_n{ TUDPS_PAR_MIN_N };  ///< intParMinN: min horizon for parallel
 int f_bound_prune{ 0 };              ///< intBoundPrune: the search by bounds
 bool f_use_cut{ false };             ///< intUseCutOff
 bool f_use_est{ false };             ///< intUseEstimate
 int f_incumbent{ 0 };                ///< intIncumbent

 /// where the bound \f$ U' \f$ of the search comes from [see the class
 /// comment], in the order in which they are taken when two are equal
 enum inc_origin { eCutInc = 0 , eEstInc , ePrevInc , eStitchInc , eNumInc ,
                  eNoInc };

 /// the bound of each origin of \f$ U' \f$ for this run, +INF if none,
 /// and the one that the first search has taken, with its origin
 double f_inc_ub[ eNumInc ] = {};
 double f_inc_first{ Inf< double >() };
 inc_origin f_inc_from{ eNoInc };
 unsigned long f_inc_redo{ 0 };  ///< the searches made again in the run
 /// the bound of the estimate for this run, +INF if none
 double f_est_lvl{ Inf< double >() };
 bool f_cut_off{ false };  ///< the run has stopped at dblUpCutOff

 /// the schedule of the last run [see intIncumbent], its commitment and
 /// the tags of its moves, and whether it is still feasible
 std::vector< double > f_prev_P;
 std::vector< bool > f_prev_U;
 std::vector< int > f_prev_M;
 bool f_prev_ok{ false };

 int f_reuse{ 0 };  ///< intReuse
 int f_wctg_intervals{ 0 };  ///< intWCtgIntervals
 /// what a run leaves of the costs of the arcs [see intReuse]: its prices,
 /// the cost of the power of each arc of an on node, in the order of
 /// f_aoff, exact where it is known, +INF where it is not feasible, NaN
 /// where it is not known, and h( v ) of its search by topological index
 /// (empty once the fixed costs have changed)
 struct Archive {
  DriftPrices th;
  std::vector< double > c2;
  std::vector< double > hk;
  };
 std::vector< Archive > f_arch;  ///< the runs kept, the last first
 /// the first arc in an Archive of the node of each topological index,
 /// those of the off nodes having none
 std::vector< std::size_t > f_aoff;
 /// the drift from the prices of each Archive to those of this run
 std::vector< Drift > f_drift;
 /// the budget of each node in the last search [see bound_run()]
 std::vector< double > f_rbud;
 /// for the log: the arcs of the last Archive made exactly, and the time
 /// of the Archives in this run
 unsigned long f_arch_exact{ 0 };
 double f_arch_time{ 0 };

 int f_bound_lag{ 0 };   ///< intBoundLag
 int f_lag_steps{ 10 };  ///< intBoundLagSteps
 /// the multipliers of intBoundLag, kept from one run to the next, and
 /// the quadratic term they were made with (empty if none)
 LagMu f_mu;
 std::vector< double > f_mu_quad;
 /// the minima by instant of this run at f_mu [see intBoundLag]
 LagMin f_lag;
 /// the stop of bit 2 of intBoundLag: whether it is on, the coefficient
 /// \f$ \mu^d_{k+1} - \mu^u_{k+1} \f$ and f_cf[ k + 1 ] plus
 /// \f$ H^{in}_{k+1} \f$ for each k, and its tolerance
 bool f_lag_stop{ false };
 std::vector< double > f_lag_lin , f_lag_gb;
 double f_lag_tol{ 0 };

 /// the bits of intBoundLag that act in this run
 [[nodiscard]] int lagging( void ) const {
  return( f_bound_prune ? ( f_bound_lag & 7 ) : 0 );
  }

 /// the ascent of the multipliers of intBoundLag, from f_mu: leaves in
 /// f_mu the best ones and in f_lag their minima
 void lag_ascent( void );

 /// whether the sweep of an on node stops after \p k, \p z being
 /// \f$ z_{i,k} \f$ and \p budget that of EDSolver::set_bound(): by
 /// \f$ W \f$ of the class comment, by \f$ W_\mu \f$ and by the
 /// continuation of intBoundLag, those that this run has
 bool ctg_stop( const PQFun & z , Index k , double budget ) const;

 /// the distance to d of the node \p nd with the arcs \f$ \ell_\mu \f$
 /// of \p m alone [see intBoundLag], by topological index, backwards, in
 /// \p dv, and the head of the arc that gives it in \p nx
 void lag_dist( const LagMin & m , std::vector< double > & dv ,
                std::vector< const node * > & nx );

 /// calls \p f( a ) on the arcs a of the on node \p nd, of a unit with
 /// no labels, that may give its distance: the arcs into the off nodes at
 /// k < \p klo, those at k in [ \p klo , \p khi ] whose value in f_ton is
 /// within \p tau of the least one there, by increasing k, and that into d
 /// [see the class comment]
 template< class F >
 void dist_on( const node & nd , Index klo , Index khi , double tau ,
               F && f ) const;

 /// calls \p f( a ) on the arcs a of the off node \p nd, of a unit with
 /// no labels, whose start-up has a tier below the last one, and that into
 /// d, and \p g( m , j ) with the least value m in f_toff of the on nodes
 /// at j that the others reach and its first j, if it is finite
 template< class F , class G >
 void dist_off( const node & nd , F && f , G && g ) const;

 /// the bound on the error of a distance of dist_on() over \p sigma, the
 /// sum of the absolute values of the terms of its arcs, and \p hmax, the
 /// largest absolute value of the distance of a head [see the class
 /// comment]
 [[nodiscard]] double dist_tol( double sigma , double hmax ) const {
  return( 8 * double( time_horizon + 8 ) *
          std::numeric_limits< double >::epsilon() * ( sigma + hmax ) );
  }

 /// whether the Archives are used in this run [see intReuse]
 [[nodiscard]] bool reusing( void ) const {
  return( ( f_reuse > 0 ) && f_bound_prune && ( ! f_labelled ) &&
          ( ! has_design ) );
  }

 /// the Archive of the last search, at the current prices [see intReuse]
 void make_archive( void );

 int f_sweep_dom{ 0 };  ///< intSweepDom
 /// the states of the sweeps of the current search [see intSweepDom]
 DomArchive f_darch;
 /// whether the sweeps of this search are dominated [see intSweepDom]
 bool f_dom_on{ false };
 /// for each node by topological index, the last instant whose arcs the
 /// sweeps of the last search with no budget have computed, the others
 /// having been stopped by the domination (-1 if no such sweep, T if one
 /// has not been stopped) [see make_archive()]
 std::vector< long > f_rdom;

 /// whether intSweepDom acts in this run, save the threads [see
 /// intSweepDom]
 [[nodiscard]] bool sweep_dominating( void ) const {
  return( ( f_sweep_dom != 0 ) && f_bound_prune && ( ! f_labelled ) );
  }

 /// the sweep of the on node \p nd by \p ed, stopped by the budget \p b
 /// and dominated by the states of f_darch with the label \p lam [see
 /// intSweepDom], the arcs that it finds infinite keeping the cost that
 /// they have if \p keep; it records in f_rdom[ k ] the instant of its
 /// stop, \p k being the topological index of \p nd, and returns the
 /// instants that the sweep went through
 Index dom_sweep( EDSolver & ed , node & nd , double b , double lam ,
                  bool keep , std::vector< double > & cost );

 /// the bound that the Archives give to the cost of the arc of index \p i
 /// in them from \p nd , on node starting at \p h , to \p w , with the
 /// fixed part \p cost1 , above \p lb , the bound without them
 double archive_lb( const node & nd , const node & w , std::size_t i ,
                    double cost1 , double lb ) const;

 /// the bound of the class comment on the cost of the arc from \p nd ,
 /// starting at \p h , to \p w , with the fixed part \p cost1 : the
 /// fixed part, plus the least terms of the instants of its on-run if \p nd
 /// is on, with the bound \f$ \ell_\mu \f$ of the run if \p lag [see
 /// intBoundLag]; +INF if an instant of the run cannot be on
 double run_lb( const node & nd , Index h , const node & w , double cost1 ,
                bool lag ) const;

 /// the cost of the best path on the costs of the last Archive, where
 /// exact, raised by the largest drift [see intIncumbent]
 double stitched_cost( void ) const;
 std::string f_astar_scheme{ "batch" };  ///< strAStarScheme

 /// the bounds of the class comment: f_lbp[ t ] is the sum of the least
 /// energy and reserve terms before t (of the finite ones, f_ninf[ t ]
 /// counting the others), f_cf[ t ] that of the fixed costs c, f_hon,
 /// f_hoff and f_hs are h( v ) of the on nodes, of the off nodes and of s,
 /// and f_gb[ k ] is f_cf[ k + 1 ] plus the bound of the rest of a run that
 /// is on at k
 std::vector< double > f_lbp , f_cf , f_hon , f_hoff , f_gb;
 std::vector< Index > f_ninf;
 /// the last k >= t with f_ninf[ k ] == f_ninf[ t ], i.e., the arcs out of
 /// an on node at t whose run has no instant with an empty box end there
 std::vector< Index > f_kinf;

 /// the least of values by instant, as a segment tree
 /** The values of the instants 0 , ... , n - 1, +INF until set(): min()
  * gives the least value in [ a , b ] and the first instant that has it,
  * below() calls f( k ) for each k in [ a , b ] whose value is not above
  * \p thr, by increasing k; set() costs \f$ O( \log n ) \f$, min()
  * \f$ O( \log n ) \f$ and below() \f$ O( \log n ) \f$ per instant
  * reported. They give the distances of build_bounds() and of lag_dist()
  * in \f$ O( T \log T ) \f$ [see the class comment]. */
 class MinTree {
  public:
  void reset( Index n ) {
   f_n = 1;
   while( f_n < n )
    f_n <<= 1;
   f_v.assign( 2 * f_n , TUDPINF );
   }
  void set( Index i , double x ) {
   std::size_t p = std::size_t( i ) + f_n;
   f_v[ p ] = x;
   for( p >>= 1 ; p ; p >>= 1 )
    f_v[ p ] = std::min( f_v[ 2 * p ] , f_v[ 2 * p + 1 ] );
   }
  [[nodiscard]] std::pair< double , Index > min( Index a , Index b ) const {
   return( rmin( 1 , 0 , f_n - 1 , a , b ) );
   }
  template< class F >
  void below( Index a , Index b , double thr , F && f ) const {
   rbelow( 1 , 0 , f_n - 1 , a , b , thr , f );
   }

  private:
  std::pair< double , Index > rmin( std::size_t p , std::size_t l ,
                                    std::size_t r , std::size_t a ,
                                    std::size_t b ) const {
   if( ( b < l ) || ( r < a ) )
    return( std::pair< double , Index >( TUDPINF , 0 ) );
   if( ( a <= l ) && ( r <= b ) ) {  // the first leaf with the minimum
    const double m = f_v[ p ];
    while( p < f_n )
     p = ( f_v[ 2 * p ] <= m ) ? 2 * p : 2 * p + 1;
    return( std::pair< double , Index >( m , Index( p - f_n ) ) );
    }
   const std::size_t c = ( l + r ) / 2;
   const auto L = rmin( 2 * p , l , c , a , b );
   const auto R = rmin( 2 * p + 1 , c + 1 , r , a , b );
   return( R.first < L.first ? R : L );
   }
  template< class F >
  void rbelow( std::size_t p , std::size_t l , std::size_t r ,
               std::size_t a , std::size_t b , double thr , F & f ) const {
   if( ( b < l ) || ( r < a ) || ( ! ( f_v[ p ] <= thr ) ) )
    return;
   if( l == r ) {
    f( Index( l ) );
    return;
    }
   const std::size_t c = ( l + r ) / 2;
   rbelow( 2 * p , l , c , a , b , thr , f );
   rbelow( 2 * p + 1 , c + 1 , r , a , b , thr , f );
   }
  std::size_t f_n{ 1 };
  std::vector< double > f_v;
  };

 /// the trees of the distances of the arcs out of the on nodes, by the
 /// instant of their off head, and of those out of the off nodes, by the
 /// instant of their on head [see dist_on() and dist_off()]
 MinTree f_ton , f_toff;
 double f_hs{ 0 };
 double f_bscale{ 0 };  ///< the sigma of the class comment
 double f_m0{ -1 };     ///< M of the bounds without the runs kept, or -1

 /// what the last solve did: the on and off nodes expanded, the nodes not
 /// expanded by the bound, the nodes expanded again, the nodes that the
 /// best-first search took from its queue, the instants that the
 /// economic dispatches went through, the states that they built and
 /// kept, with the most kept at an instant [see EDSolver::states()], the
 /// on nodes not expanded as dominated [see dominated()] and the sweeps
 /// stopped by the domination of intSweepDom
 unsigned long f_on_exp{ 0 } , f_off_exp{ 0 } , f_bounded{ 0 } ,
   f_reopen{ 0 } , f_selected{ 0 } ,
   f_ed_steps{ 0 } , f_st_built{ 0 } , f_st_kept{ 0 } , f_st_peak{ 0 } ,
   f_ndom{ 0 } , f_sdom{ 0 };

 /// the calls to compute() [see get_elapsed_calls()], and the seconds that
 /// the bounds of the last solve took, of which those of the building of W
 /// (with W_mu and W per label) and of the ascent of intBoundLag, measured
 /// only with a log
 long f_ncalls{ 0 };
 double f_bnd_time{ 0 } , f_bnd_wtime{ 0 } , f_bnd_ltime{ 0 };

/// the graph as the domain of the best-first searches of intBoundPrune = 2,
 /// and the searches with the structures that they keep from one solve to
 /// the next, both defined in the .cpp
 struct SearchDomain;
 struct Search;
 std::unique_ptr< Search > f_search;

 /// the pool of threads of the solver, an executor defined in the .cpp,
 /// made at the first parallel solve with the threads that intMaxThread
 /// asks for, the caller included, and made again only if these change;
 /// its threads are reused across the solves, and the cost scratch of each
 /// worker lives in f_tcost, the instants of its sweeps in f_tsteps
 struct Pool;
 std::unique_ptr< Pool > f_pool;
 std::vector< std::vector< double > > f_tcost;
 std::vector< unsigned long > f_tsteps;
 std::mutex f_st_mutex;  ///< guards the counters of the states of the workers

 // the schedule recovered (P, U) is that of ThermalUnitDPSolverBase

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

};  // end( class( ThermalUnitDPSolver ) )

};  // end( namespace SMSpp_di_unipi_it )

#endif  /* ThermalUnitDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------ End File ThermalUnitDPSolver.h ------------------------*/
/*--------------------------------------------------------------------------*/
