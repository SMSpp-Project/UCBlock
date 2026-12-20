/*--------------------------------------------------------------------------*/
/*------------------------ File NuclearUnitRules.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the NuclearUnitRules class template, the rules on the
 * modulation of the output of a NuclearUnitBlock (i.e., of a thermal unit
 * subject to those rules) as the labels of the states of a dynamic
 * programming Solver of a ThermalUnitBlock [see ThermalUnitDPSolverBase].
 * NuclearUnitRules< Algo > derives from the Solver Algo of the thermal unit
 * and gives it the labels, the moves and the fixings of the rules, so that
 * the same rules make a Solver of a NuclearUnitBlock out of each dynamic
 * program of a thermal unit: NuclearUnitDPSolver out of ThermalUnitDPSolver,
 * which enumerates the on-intervals, and NuclearUnitExtDPSolver out of
 * ThermalUnitExtDPSolver, which carries one value function per run-length
 * and label. The template is instantiated explicitly for these two Algo in
 * NuclearUnitRules.cpp. The labels and the moves themselves are those of
 * NuclearRules [see NuclearRules.h], which the formulations of
 * NuclearUnitBlock on the label graph share.
 *
 * <b>The model.</b> On top of the rows of ThermalUnitBlock, a
 * NuclearUnitBlock has the binary variables \f$ m_t \f$ (a modulation step at
 * \f$ t \f$), \f$ d_t \f$ (the step goes downwards), \f$ \delta_t \f$ (a deep
 * decrease at \f$ t \f$) and \f$ b^k_t \f$ (the output at \f$ t \f$ is in
 * band \f$ k \f$), and the rows of
 * NuclearUnitBlock::generate_abstract_constraints() and of its operating
 * rules. In the notation of NuclearUnitBlock, these rows are the following:
 *
 * - An on instant \f$ t \f$ that is not a start-up is either stable or a
 *   modulation step. In the former case the output moves within
 *   \f$ [ -\Delta^{M-}_t , \Delta^{M+}_t ] \f$ (the ramps
 *   ModulationDeltaRampDown and ModulationDeltaRampUp, at most the ramps
 *   \f$ \Delta^-_t \f$ and \f$ \Delta^+_t \f$ of the step); in the latter
 *   \f$ m_t = 1 \f$, and the output moves within the ramps
 *   \f$ [ -\Delta^-_t , \Delta^+_t ] \f$, downwards if \f$ d_t = 1 \f$ and
 *   upwards otherwise when the direction matters.
 *
 * - A modulation is a sequence of at most \f$ L^M \f$ consecutive steps
 *   (MaxModulationLength) in the same direction, in which all the steps but
 *   the last move the output by exactly the ramp, and no step follows its
 *   last step for \f$ \tau^M - 1 \f$ instants (ModulationTime
 *   \f$ \tau^M \geq 2 \f$). There is no step at
 *   \f$ t < \tau^M - \tau^M_0 \f$, where the unit has modulated last
 *   \f$ \tau^M_0 \geq 1 \f$ instants before 0 (InitModulation), nor at the
 *   \f$ \tau^v \f$ instants that begin with a start-up
 *   (StabilityAfterStartUp).
 *
 * - In each day, i.e., in each of the disjoint sets of \f$ T^{day} \f$
 *   consecutive instants (DayLength, the whole horizon if 0), at most
 *   \f$ N^M \f$ modulations start (ModulationsPerDay), at most \f$ N^{dd} \f$
 *   deep decreases happen (DeepDecreasesPerDay) and at most \f$ N^{su} \f$
 *   start-ups happen (StartUpsPerDay); in each week, i.e., in each of the
 *   disjoint sets of \f$ T^{wk} \f$ consecutive instants (WeekLength,
 *   \f$ 7 T^{day} \f$ if not given, the whole horizon if this is 0), at most
 *   \f$ N^{sw} \f$ start-ups happen (StartUpsPerWeek). Each limit applies
 *   only if it is given.
 *
 * - A deep decrease happens at an on instant \f$ t \f$ with the unit on at
 *   \f$ t - 1 \f$ when \f$ p^{ac}_{t-1} - p^{ac}_t > \tilde\Delta_t \f$ and
 *   \f$ p^{ac}_t < \tilde p_t \f$ (DeepDecreaseGradient,
 *   DeepDecreaseThreshold); it is counted (against \f$ N^{dd} \f$) and paid
 *   \f$ c^{dd}_t \f$ (DeepDecreaseCost) at every instant at which it
 *   happens if DeepDecreaseCount is 0, and once per downward modulation, at
 *   its first deep step, if it is 1. A step on the boundary, i.e., with
 *   \f$ p^{ac}_{t-1} - p^{ac}_t = \tilde\Delta_t \f$ or \f$ p^{ac}_t =
 *   \tilde p_t \f$ and the other condition holding at least as an equality,
 *   may be counted as a deep decrease or not, as the limit of the steps on
 *   either side: the model is the closure of the one with the strict
 *   inequalities, which has the same infimum and attains it, while the
 *   strict one need not (with DeepDecreaseCount 1, a boundary step counted
 *   as the deep decrease of its modulation is the limit of a really deep
 *   one, which frees the later ones of the modulation). Hence every really
 *   deep step is counted and paid, with DeepDecreaseCount 1 once in its
 *   modulation, and with DeepDecreaseCount 0 a boundary step is not counted
 *   at an optimum. A step whose window cannot decrease the output by more
 *   than \f$ \tilde\Delta_t \f$ is never a deep decrease, the closure of
 *   the strict condition being empty there.
 *
 * - Each downward step costs \f$ c^-_t \f$ (DownModulationCost), and each
 *   downward modulation costs \f$ c^{s-}_t \f$ more at its first step
 *   \f$ t \f$ (DownModulationStartCost). The three costs of the rules are
 *   nonnegative in the data, but one folded in from the Objective (e.g., a
 *   Lagrangian price) may be negative [see
 *   NuclearUnitBlock::check_rule_costs()]: the dynamic programs are exact
 *   for costs of any sign.
 *
 * - If the output is split into three bands by the breakpoints
 *   \f$ P^b_1 < P^b_2 \f$ (PowerBands), the output of a stable instant stays
 *   in the band of the previous one, while a modulation crosses exactly one
 *   boundary of its band, towards the adjacent band in its direction. In
 *   particular, the steps that precede the last one keep the output in the
 *   band of origin, and its last step lands in the adjacent band. Hence, with
 *   a constant full ramp \f$ \Delta \f$, a modulation of \f$ k \f$ steps that
 *   starts from the output \f$ p \f$ and crosses the breakpoint \f$ P^b \f$
 *   needs \f$ ( k - 1 ) \Delta \leq | p - P^b | \leq k \Delta \f$; therefore,
 *   it lasts \f$ \lceil | p - P^b | / \Delta \rceil \f$ steps, or that number
 *   or one more if the ratio is an integer (the last step of the longer one
 *   moves the output by 0 from \f$ P^b \f$; see "PowerBands" in
 *   NuclearUnitBlock::deserialize()), and at most \f$ L^M \f$. Also, no
 *   modulation goes upwards from the highest band nor downwards from the
 *   lowest one, and the band at \f$ -1 \f$ is the lowest one that contains
 *   InitialPower.
 *
 * - The unit may shut down at any instant but in the middle of a modulation,
 *   i.e., after a step that is not the last one; in particular, it may shut
 *   down during the stability that follows a modulation or a start-up.
 *
 * - Also in the bands, the bounds of the output are the operational ones of
 *   ThermalUnitBlock; hence, at an instant with availability 0 the unit may
 *   be on at the output 0, in the lowest band, as in the rows of
 *   NuclearUnitBlock.
 *
 * <b>The labels.</b> The label of an on-state entering \f$ t + 1 \f$ is
 * the tuple \f$ ( \varpi , n^{lk} , k , n^M , n^{dd} , n^{su} , n^{sw} )
 * \f$, with the bit \f$ g \f$ in the mode \f$ \mathrm{dn} \f$ (see below).
 * Its
 * first component is the mode \f$ \varpi \f$, which is \f$ \mathrm{st} \f$
 * (stable, i.e., not in the middle of a modulation), \f$ \mathrm{up} \f$ or
 * \f$ \mathrm{dn} \f$ (in the middle of an upward or downward modulation).
 * The second one is, for \f$ \varpi = \mathrm{st} \f$, the lockout \f$ n^{lk}
 * \in \{ 0 , \ldots , \max\{ \tau^M , \tau^v \} - 1 \} \f$, i.e., the number
 * of instants from \f$ t + 1 \f$ on in which a step is still forbidden, and
 * for \f$ \varpi \in \{ \mathrm{up} , \mathrm{dn} \} \f$ the number
 * \f$ n^{lk} \in \{ 1 , \ldots , L^M - 1 \} \f$ of steps taken so far. Then
 * comes the band \f$ k \f$ of the output (for \f$ \varpi \in \{ \mathrm{up} ,
 * \mathrm{dn} \} \f$, the band the modulation left), which exists only if the
 * output is banded, and finally the numbers of modulations, deep decreases
 * and start-ups in the day of \f$ t + 1 \f$ and that of start-ups in its
 * week, each of which exists only if the corresponding limit is given. For
 * an off-state, the label is \f$ ( n^{lk} , n^M , n^{dd} , n^{su} , n^{sw} )
 * \f$. Let
 * \f$ n^{lk-} = \max\{ n^{lk} - 1 , 0 \} \f$, let \f$ \Pi_k \f$ be the range
 * of the output in band \f$ k \f$ (the closed interval between its
 * breakpoints, or everything if the output is not banded), and read
 * \f$ k \pm 1 \f$ as \f$ k \f$ when the output is not banded. The moves out
 * of an on-state with label \f$ ( \varpi , n^{lk} , k ) \f$ at \f$ t - 1 \f$
 * are then (omitting the counters where they do not change)
 * \f[
 *   \begin{array}{llllll}
 *     \mbox{from} & p^{ac}_t - p^{ac}_{t-1} & \mbox{to} & p^{ac}_t \in &
 *       \mbox{cost} & \mbox{when} \\
 *     ( \mathrm{st} , n^{lk} , k ) & [ -\Delta^{M-}_t , \Delta^{M+}_t ] &
 *       ( \mathrm{st} , n^{lk-} , k ) & \Pi_k & 0 & \\
 *     ( \mathrm{st} , 0 , k ) & [ -\Delta^-_t , \Delta^+_t ] &
 *       ( \mathrm{st} , \tau^M - 1 , k ) , \; n^M + 1 & & 0 & \mbox{(i)} \\
 *     ( \mathrm{st} , 0 , k ) & [ 0 , \Delta^+_t ] &
 *       ( \mathrm{st} , \tau^M - 1 , k + 1 ) , \; n^M + 1 & \Pi_{k+1} & 0 &
 *       \mbox{(ii)} \\
 *     ( \mathrm{st} , 0 , k ) & [ -\Delta^-_t , 0 ] &
 *       ( \mathrm{st} , \tau^M - 1 , k - 1 ) , \; n^M + 1 & \Pi_{k-1} &
 *       c^-_t + c^{s-}_t & \mbox{(iii)} \\
 *     ( \mathrm{st} , 0 , k ) & \{ \Delta^+_t \} & ( \mathrm{up} , 1 , k ) ,
 *       \; n^M + 1 & \Pi_k & 0 & \mbox{(ii), (iv)} \\
 *     ( \mathrm{st} , 0 , k ) & \{ -\Delta^-_t \} & ( \mathrm{dn} , 1 , k ) ,
 *       \; n^M + 1 & \Pi_k & c^-_t + c^{s-}_t & \mbox{(iii), (iv)} \\
 *     ( \mathrm{up} , n^{lk} , k ) & \{ \Delta^+_t \} & ( \mathrm{up} , n^{lk}
 *       + 1 , k ) & \Pi_k & 0 & n^{lk} + 1 < L^M \\
 *     ( \mathrm{up} , n^{lk} , k ) & [ 0 , \Delta^+_t ] &
 *       ( \mathrm{st} , \tau^M - 1 , k + 1 ) & \Pi_{k+1} & 0 & \\
 *     ( \mathrm{dn} , n^{lk} , k ) & \{ -\Delta^-_t \} & ( \mathrm{dn} ,
 *       n^{lk} + 1 , k ) & \Pi_k & c^-_t & n^{lk} + 1 < L^M \\
 *     ( \mathrm{dn} , n^{lk} , k ) & [ -\Delta^-_t , 0 ] &
 *       ( \mathrm{st} , \tau^M - 1 , k - 1 ) & \Pi_{k-1} & c^-_t &
 *   \end{array} \tag{1}
 * \f]
 * where the moves that start a modulation need \f$ n^M < N^M \f$. Move (i) is
 * the single move that replaces (ii) and (iii) when the direction does not
 * matter (\f$ L^M = 1 \f$, no cost of the downward steps or modulations, no
 * deep decrease and no band); when
 * the output is banded (ii) needs \f$ k < 3 \f$ and (iii) needs
 * \f$ k > 1 \f$, and (iv) needs \f$ L^M > 1 \f$. In the first row the window
 * is the stability ramp, intersected with the ramp of the step; a window
 * \f$ \{ \Delta^+_t \} \f$ is a step of exactly the ramp. When \f$ t + 1 \f$
 * begins a new day, the counters of the landing label are reset to 0. When
 * the deep decreases exist, a move whose window reaches a decrease of
 * \f$ \tilde\Delta_t \f$ is split into three moves. The first one is
 * restricted to a decrease of at least \f$ \tilde\Delta_t \f$ and to
 * \f$ p^{ac}_t \leq \tilde p_t \f$; it is a deep decrease, and therefore it
 * costs \f$ c^{dd}_t \f$ more, needs \f$ n^{dd} < N^{dd} \f$ and adds 1 to
 * \f$ n^{dd} \f$. The second one is restricted to a decrease of at least
 * \f$ \tilde\Delta_t \f$ and to \f$ p^{ac}_t \geq \tilde p_t \f$, and the
 * third one to a decrease of at most \f$ \tilde\Delta_t \f$. The three are
 * closed, hence a step on their common boundary may take the deep move or
 * not, which is the closure of the strict inequalities of the deep decrease
 * (see above): with DeepDecreaseCount 0 the cheaper of the two prevails
 * there, i.e., the one that is not deep if \f$ c^{dd}_t \geq 0 \f$. The
 * split is not made when the window does not exceed a decrease of
 * \f$ \tilde\Delta_t \f$ (the deep part would be a decrease of exactly
 * \f$ \tilde\Delta_t \f$, which is not the limit of deep ones). The moves
 * (ii), (iii) and (iv) that start a modulation have the
 * tag of a first step, and those that start a downward one cost
 * \f$ c^{s-}_t \f$ more, as the table says; the cost of every move is that
 * of its tag [see NuclearRules::tag_cost()]. If a deep decrease is counted
 * once per downward modulation (and \f$ L^M > 1 \f$), the labels of mode
 * \f$ \mathrm{dn} \f$ also say whether the modulation has had its deep
 * decrease, which is the bit \f$ g \f$: the deep move sets it in the
 * landing label, and from a label that has it the moves are not split, none
 * of them being a deep decrease; the label of a modulation that ends drops
 * it. A shut-down is allowed only
 * from mode \f$ \mathrm{st} \f$, and it drops the band. An idle instant
 * decreases \f$ n^{lk} \f$ by one, and the counters are reset when a new day
 * begins.
 * Finally, a start-up at \f$ t \f$ from the off-state
 * \f$ ( n^{lk} , n^M , n^{dd} , n^{su} , n^{sw} ) \f$ needs \f$ n^{su} <
 * N^{su} \f$ and \f$ n^{sw} < N^{sw} \f$ and lands in \f$ ( \mathrm{st} ,
 * \max\{ n^{lk-} , \tau^v - 1 \} , k ) \f$ with \f$ n^{su} + 1 \f$ and
 * \f$ n^{sw} + 1 \f$, the counter \f$ n^{sw} \f$ of the start-ups of the
 * week being reset when a new week begins, as those of the day are when a
 * new day begins, one state for each band \f$ k \f$ with the range
 * \f$ \Pi_k \f$ of the start-up power. Initially, the label is \f$ (
 * \mathrm{st} , \max\{ \tau^M - \tau^M_0 , 0 \} , k_0 , 0 , 0 , 0 , 0 )
 * \f$, with
 * \f$ k_0 \f$ the lowest band that contains InitialPower. Note that the
 * lockout runs in calendar time, i.e., also along the off instants, and
 * therefore it encodes the window of \f$ \tau^M \f$ instants between two
 * modulations, the initial condition and the stability after a start-up. This
 * is the stability of NuclearUnitBlock, i.e., the rows (7) if \f$ L^M = 1 \f$
 * and (15) otherwise, which are written on \f$ m_t \f$ only, and hence across
 * the off instants as well. For \f$ L^M > 1 \f$ and \f$ \tau^M = 2 \f$ there
 * is no row (15), and none is needed, since, by definition of the end of a
 * modulation, a step right after the last one would continue it. Any label is
 * accepted at \f$ T - 1 \f$. Hence, a modulation that the horizon cuts is cut
 * at \f$ T - 1 \f$ after a step of exactly the ramp, still in the band it
 * started from, with at most \f$ L^M - 1 \f$ steps; as in the rows of
 * NuclearUnitBlock, it cannot have started upwards from the highest band nor
 * downwards from the lowest one (and, as there, it is not required that it
 * could land within \f$ L^M \f$ steps after the horizon). A start-up resets
 * the counters of the day (of the week) of its landing label when
 * \f$ t + 1 \f$ begins a new day (week), as the moves do.
 *
 * <b>Domination.</b> A label is at least as good as another one [see
 * label_dominates()] if it has the same mode and the same band, and a lockout
 * (or number of steps) and counters not larger. A stable label with no
 * lockout and a counter \f$ n^M \f$ smaller than that of a label in the
 * middle of a modulation, in the same band, is also at least as good as the
 * latter, since it continues the modulation by the same move and ends it by
 * the move of a modulation of one step, with the same window, cost and
 * range. When the downward modulations have a cost \f$ c^{s-} \f$, starting
 * one at \f$ t + 1 \f$ costs \f$ c^{s-}_{t+1} \f$ more than continuing it:
 * the stable label is then at least as good as one in the middle of a
 * downward modulation up to that offset, i.e., a state of the latter is
 * pruned where the value function of a state of the former plus
 * \f$ c^{s-}_{t+1} \f$ is not larger [see label_dominance(),
 * label_offset()]. A label in the middle of a downward modulation that has
 * had its deep decrease is not dominated by a stable one, whose modulation
 * would count it again. A label of mode
 * \f$ \mathrm{dn} \f$ that has had its deep decrease is at least as good
 * as one that has not if \f$ c^{dd}_t \geq 0 \f$ at every \f$ t \f$,
 * and is not comparable with it otherwise (the latter may still collect a
 * negative \f$ c^{dd}_t \f$), the offset \f$ c^{s-}_{t+1} \f$ having
 * either sign. By (1), such a label allows any sequence of moves,
 * start-ups and
 * shut-downs of the other one, landing again in labels at least as good, as
 * the pruning of the dynamic programs requires. Furthermore, the labels are
 * kept in a canonical form [see canon()]: the counter \f$ n^{dd} \f$ is set
 * to 0 when it can no longer bind in the day, i.e., when \f$ N^{dd} -
 * n^{dd} \f$ is at least the number of instants left in it, or when no deep
 * decrease can happen any more in it (no stable instant can have one, the
 * label is not in a downward modulation that may still have one, and no
 * modulation can start in the rest of the day); the counter \f$ n^M \f$ is
 * set to 0 when it can no longer bind in the day, two starts being at least
 * \f$ \tau^M \f$ instants apart, and to \f$ \min\{ n^M , 1 \} \f$ in the
 * middle of a modulation, which is just as unbinding and keeps the
 * domination by a stable label above; the lockout is set to 0 when no
 * modulation can start any more in the day and it expires within it; the
 * counters \f$ n^{su} \f$ and \f$ n^{sw} \f$ are set to 0 when they can no
 * longer bind in the day and in the week, two start-ups being at least
 * \f$ \tau^+ + \tau^- \f$ instants apart and the first one of an on-state
 * \f$ \tau^- \f$ instants away (each time taken at least 1); the lockouts
 * up to \f$ \max\{ \tau^v , 1 \} \f$ of an off-state are one, a restart
 * leaving \f$ \tau^v - 1 \f$ after all of them, and an off-state starts
 * its first modulation after \f$ \max\{ n^{lk} , \tau^v , 1 \} \f$
 * instants; and the steps of a modulation are not counted when \f$ L^M \f$
 * cannot bind,
 * i.e., when it is at least \f$ \lfloor W / \Delta \rfloor + 1 \f$, with
 * \f$ W \f$ the widest band (the range of the output without bands) and
 * \f$ \Delta \f$ the smallest ramp. The labels so merged have the same
 * continuations, and the states that differ only in them compare both ways.
 * The pruning by domination is applied with the trimming of the domains [see
 * trim_domination()]. For the bounding of ThermalUnitExtDPSolver, the
 * moves cost at least the smallest of 0 and of the sums of \f$ c^-_t \f$
 * with \f$ c^{dd}_t \f$ and \f$ c^{s-}_t \f$, or of \f$ c^{dd}_t \f$ alone
 * [see min_move_cost()], and a state can keep its output to the end if
 * its mode is \f$ \mathrm{st} \f$, the window of the stable move contains 0
 * at all the instants and no Variable of the rules is fixed to 1 after it
 * [see can_hold()], the stable move keeping the output in its band.
 *
 * <b>Exactness.</b> Move by move, (1) and the rules on the start-ups, the
 * shut-downs and the idle instants are the rows of NuclearUnitBlock at a
 * fixed schedule, and the value functions of the states are exact convex
 * piecewise quadratic functions. Hence, the value of the dynamic program is
 * the optimal value of the rows of NuclearUnitBlock, with the exceptions of
 * ThermalUnitDPSolverBase.h (a ReferenceSchedule, which it refuses), for
 * costs of the rules of any sign, save a negative cost of a deep decrease
 * counted at every instant (DeepDecreaseCount 0, or \f$ L^M = 1 \f$) in
 * the formulations whose rows (31) bound
 * \f$ \delta_t \f$ only from below, which then have a lower optimum [see
 * NuclearUnitBlock::check_rule_costs()].
 * Furthermore, the rule on the extreme bands at the end of the horizon is
 * also written as rows of NuclearUnitBlock, and therefore its abstract
 * representation and these solvers have the same optimal value there too.
 * As for the fixings, the fixed Variable of the commitment and of the design
 * are honored as in the dynamic program of the thermal unit, while those of
 * \f$ m_t \f$ and \f$ d_t \f$, and \f$ \delta_t \f$ fixed to 0, are honored
 * by generating only the moves that agree with them. A \f$ \delta_t \f$
 * fixed to 1, and a fixed \f$ \delta'_t \f$, \f$ \delta''_t \f$,
 * \f$ s^M_t \f$, \f$ e_t \f$ or \f$ b^k_t \f$ (save the fixings to 0 at
 * \f$ t = 0 \f$ of a unit off before the horizon), are instead refused
 * [see load_extra_fixings()], and so is a fixed \f$ h_t \f$ or \f$ s^-_t
 * \f$ (the deep decrease done in a downward modulation and its start) [see
 * reads_group()]: the labels do not read the latter, and in the rows the
 * former is the cost and the count of a deep decrease at \f$ t \f$
 * whatever the unit does there, which is not a move of this program. The
 * spinning reserves, the reactive power and the design variable are
 * handled as for a thermal unit; in particular, the ramp terms of the
 * reserve band are those of the ramps of the step also at a stable instant,
 * since a change of the output due to the reserve is not a modulation.
 * Finally, the schedule is recovered with \f$ m_t = 1 \f$ exactly at the
 * on instants reached by a move with modulation, \f$ d_t = 1 \f$ at
 * those reached by a downward one and \f$ \delta_t = 1 \f$ at those
 * reached by a deep decrease; the other Variable of the rules follow from
 * them [see NuclearUnitBlock::set_solution()].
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

#ifndef __NuclearUnitRules
 #define __NuclearUnitRules
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "ThermalUnitDPSolver.h"

#include "ThermalUnitExtDPSolver.h"

#include "NuclearUnitBlock.h"

#include "NuclearRules.h"

#include <algorithm>

#include <type_traits>

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS NuclearUnitRules --------------------------*/
/*--------------------------------------------------------------------------*/
/// the rules of a NuclearUnitBlock on top of a DP Solver of a thermal unit
/** NuclearUnitRules< Algo > is the dynamic programming Solver Algo of a
 * ThermalUnitBlock (ThermalUnitDPSolver or ThermalUnitExtDPSolver) whose
 * states are labeled by the mode, the lockout (or the steps), the band, the
 * counters of the day and of the week of the unit and, in a downward
 * modulation, the bit \f$ g \f$ (cf. the file comment for the model and
 * the labels).
 * It implements the methods of the labels of ThermalUnitDPSolverBase, reads
 * the data and the fixings of the rules on top of those of Algo, and writes
 * the modulation of the schedule in the Solution; it is not in the factory,
 * the Solver being the classes derived from its instances. */

template< class Algo >
class NuclearUnitRules : public Algo
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

 using Index = Block::Index;

 static_assert( std::is_same_v< NuclearRules::Index , Index > ,
                "the Index of NuclearRules is not Block::Index" );

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 NuclearUnitRules( void ) : Algo() {}

 ~NuclearUnitRules() override = default;

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// writes the current solution, the modulation included, into the Block
 void get_var_solution( Configuration * solc ) override;

/*--------------------------------------------------------------------------*/
 /// packs the schedule, the modulation included, into a Solution
 /** Returns a NuclearUnitBlockSolution, i.e., what Algo::get_Solution()
  * returns plus the modulation, downward and deep-decrease indicators of
  * the optimal schedule. */

 [[nodiscard]] Solution * get_Solution( Configuration * solc = nullptr )
  override;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

 using OnMove = typename Algo::OnMove;
 using Algo::TUEDPINF;
 using Algo::NO_LABEL;

 // the data of ThermalUnitDPSolverBase that the rules read
 using Algo::time_horizon;
 using Algo::init_up_down_time;
 using Algo::initial_power;
 using Algo::min_power;
 using Algo::max_power;
 using Algo::delta_ramp_up;
 using Algo::delta_ramp_down;
 using Algo::has_design;
 using Algo::design_on;
 using Algo::P;
 using Algo::U;
 using Algo::U_move;
 using Algo::f_Block;
 using Algo::f_id;

/*--------------------------------------------------------------------------*/
/*----------------------- PROTECTED METHODS --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the Solver is for a NuclearUnitBlock
 const std::type_info & block_class( void ) const override {
  return( typeid( NuclearUnitBlock ) );
  }

 /// read the data of the operating rules, under the read lock of the base
 /// [see ThermalUnitDPSolverBase::load_common_parameters()]
 void load_extra_parameters( void ) override;

 /// intercept the nuclear-specific Modifications (else delegate to base)
 bool guts_of_process_modifications( const p_Mod mod ) override;

 /// read the fixed Variable of the operating rules
 /** Before what Algo::load_fixings() does, and under its read lock, reads
  * the fixed Variable of the operating rules, i.e., the modulation, its
  * direction and the deep
  * decrease: where one of them is fixed, only the moves that agree with its
  * value are generated [see on_moves()], so that the DP solves the problem
  * with the fixings as the rows of NuclearUnitBlock do. The fixings to 0
  * with which the NuclearUnitBlock encodes the initial conditions (the
  * instants \f$ t < \tau^M - \tau^M_0 \f$, and those before the first free
  * commitment of a unit initially off) are read like any other, the label
  * forbidding those moves anyway. A modulation or a direction fixed to 1 at
  * \f$ t \f$ forces the unit on at \f$ t \f$ and forbids a start-up
  * there. A deep decrease fixed to 1 is refused with std::logic_error,
  * since in the rows it is a cost and a count at \f$ t \f$ whatever the
  * unit does there (no row bounds \f$ \delta_t \f$ from above, save (32)
  * of the tight rules), while the DP would keep only the moves that are
  * deep decreases, a stricter problem. A fixed value that is neither 0 nor
  * 1 throws. A fixed Variable that the labels do not read, i.e.,
  * \f$ \delta'_t \f$, \f$ \delta''_t \f$, \f$ s^M_t \f$, \f$ e_t \f$ or
  * \f$ b^k_t \f$, is refused with std::logic_error as well, save the
  * fixings to 0 at \f$ t = 0 \f$ of a unit off before the horizon. */
 void load_extra_fixings( void ) override;

 /// a Variable of the rules fixed to 1 at \p t [see load_extra_fixings()]
 bool forced_on( Index t ) const override {
  return( f_rules.on_forced( t ) );
  }

 /// the groups of the base solver plus those of the operating rules
 bool reads_group( const std::string & name ) const override;

/*--------------------------------------------------------------------------*/
 // the labels of the states [see the file comment], those of the rules
 // [see NuclearRules]

 bool has_labels( void ) const override { return( true ); }

 Index on_labels( void ) const override { return( f_rules.on_labels() ); }

 Index off_labels( void ) const override {
  return( f_rules.off_labels() );
  }

 Index init_label( void ) const override {
  return( f_rules.init_label( initial_power ) );
  }

 void on_moves( Index t , Index lab ,
                std::vector< OnMove > & mv ) const override {
  f_rules.on_moves( t , lab , delta_ramp_up[ t ] , delta_ramp_down[ t ] ,
                    mv );
  }

 Index shut_label( Index t , Index lab ) const override {
  return( f_rules.shut_label( t , lab ) );
  }

 Index idle_label( Index t , Index e , Index k ) const override {
  return( f_rules.idle_label( t , e , k ) );
  }

 Index start_label( Index t , Index e ) const override {
  return( f_rules.start_label( t , e ) );
  }

 void start_labels( Index t , Index e ,
                    std::vector< std::pair< Index ,
                                 std::pair< double , double > > > & ls )
  const override { f_rules.start_labels( t , e , ls ); }

 bool label_dominates( Index a , Index b ) const override {
  return( f_rules.label_dominates( a , b ) );
  }

 int label_dominance( Index a , Index b ) const override {
  return( f_rules.label_dominance( a , b ) );
  }

 double label_offset( Index t ) const override {
  return( f_rules.label_offset( t ) );
  }

 bool trim_domination( void ) const override { return( true ); }

 double min_move_cost( Index t ) const override {
  return( f_rules.min_move_cost( t ) );
  }

 bool can_hold( Index t , Index lab ) const override;

 /// 1 if the move that reaches the instant \p i of the schedule has the bit
 /// \p bit in its tag [see NuclearRules::on_moves()] and the unit is built
 /// and on there, 0 otherwise: the value of \f$ m_t \f$, \f$ d_t \f$ or
 /// \f$ \delta_t \f$ (bit TagStep, TagDown or TagDeep) in the schedule
 double rule_bit( Index i , int bit ) const;

 double tag_cost( Index t , int tag ) const override {
  return( f_rules.tag_cost( t , tag ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 /// the operating rules of the unit: their data, the labels of the states
 /// and the moves out of them, filled by load_extra_parameters() out of
 /// NuclearUnitBlock::rules_of() and, for the fixed Variable of the rules,
 /// by load_extra_fixings()
 NuclearRules f_rules;

 /// the last instant at which a Variable of the rules is fixed to 1 [see
 /// NuclearRules::on_forced()], -1 if there is none
 int f_last_forced{ -1 };

 /// true if the window of the stable move contains 0 at every instant
 bool f_can_stay{ true };

/*--------------------------------------------------------------------------*/

 };  // end( class( NuclearUnitRules ) )

/*--------------------------------------------------------------------------*/

};  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* NuclearUnitRules.h included */

/*--------------------------------------------------------------------------*/
/*---------------------- End File NuclearUnitRules.h -----------------------*/
/*--------------------------------------------------------------------------*/
