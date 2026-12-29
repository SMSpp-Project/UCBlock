/*--------------------------------------------------------------------------*/
/*---------------------- File ThermalUnitExtDPSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the ThermalUnitExtDPSolver class, a Solver of the
 * single-unit commitment problem of a ThermalUnitBlock by a dynamic program
 * whose on-states are indexed by the length of the current on-run, while the
 * off-states are collapsed into one value per instant (and per label).
 * It is the run-length reorganization, with its domination, of
 *
 *   R. H. Wuijts, M. van den Akker and M. van den Broek, "An improved
 *   algorithm for single-unit commitment with ramping limits", Electric
 *   Power Systems Research 190, 106720, 2021,
 *
 * of the dynamic program of ThermalUnitDPSolver, extended to the spinning
 * reserves, the reactive power, the design variable and the labels of the
 * units derived from ThermalUnitBlock.
 *
 * We solve the problem of ThermalUnitDPSolverBase, i.e., that of the rows of
 * ThermalUnitBlock::generate_abstract_constraints(). In the file comment of
 * ThermalUnitDPSolverBase one finds the model, the notation, the cost
 * \f$ f_t( p ) = a_t p^2 + b_t p + c_t \f$ of an on instant and the reserve
 * term \f$ g_t( p , \mathcal{H}_t( p , q ) ) \f$ of (2)-(3) there.
 *
 * <b>States.</b> For each instant \f$ t \f$, run-length \f$ \tau \geq 1 \f$
 * (the number of consecutive instants the unit has been on, \f$ t \f$
 * included) and label \f$ \ell \f$, the convex piecewise quadratic function
 * \f$ F^{\tau,\ell}_t( p ) \f$ is the least cost of a schedule of the
 * instants \f$ 0 , \ldots , t \f$ that is on at \f$ t \f$ with
 * \f$ p^{ac}_t = p \f$, whose current on-run has length \f$ \tau \f$ and
 * whose state after the decision at \f$ t \f$ has label \f$ \ell \f$. The
 * label is a small integer that records the history which a unit derived from
 * ThermalUnitBlock needs for its rules. For instance, a thermal unit has the
 * single label 0, while a nuclear unit labels its states by its modulation
 * lockout, its mode, the band of its output and the counters of the day [see
 * NuclearUnitExtDPSolver]. On the off side there are two values per instant.
 * The first is \f$ c^{rdy}_t( o ) \f$, the least cost of a schedule that is
 * off at \f$ t \f$ since at least \f$ \tau^- \f$ instants (hence free to
 * start up at \f$ t + 1 \f$) and has off-label \f$ o \f$; the second is
 * \f$ c^{any}_t \f$, the least cost of a schedule that is off at \f$ t \f$,
 * which is used only at the end of the horizon. Finally, the values
 * \f$ \phi^{sd}_h( o ) \f$ are the least costs of the schedules that are on
 * at \f$ h \f$ and off at \f$ h + 1 \f$ with off-label \f$ o \f$. A unit
 * with start-up tiers [see ThermalUnitBlock], whose start-up costs
 * \f$ \kappa_{s(d)} \f$ more after \f$ d \f$ instants off, has
 * \f$ L_r = \max\{ 1 , L - \tau^- + 1 \} \f$ off layers instead of one,
 * with \f$ L \f$ the least duration from which the cost of the tier does
 * not change up to \f$ \min\{ L_S , T - 1 + \max\{ - \tau_0 , 0 \} \}
 * \f$ (no start-up within the horizon is longer off), e.g., \f$ L_S \f$
 * if the last two tiers cost differently, and \f$ \tau^- \f$ with a
 * single tier, and \f$ \tau^- \geq 1 \f$ (ThermalUnitBlock takes a
 * minimum down time 0 as 1); a unit off since at least \f$ L_S > T \f$
 * instants has instead at most \f$ T - \tau^- + 1 \f$, the durations up
 * to \f$ T - 1 \f$ and one for the cold start of the run before the
 * horizon [see su_layer_cost]:
 * \f$ c^{rdy}_t( o ) \f$ is then \f$ c^{rdy}_t( o , l ) \f$, the schedule
 * being off since exactly \f$ \tau^- + l \f$ instants for
 * \f$ l < L_r - 1 \f$ and since at least \f$ L \f$ for
 * \f$ l = L_r - 1 \f$, which suffices since every longer run costs the
 * same tier, or ends no start-up. A layer whose value is not less than that of
 * a younger one with the same off-label is not carried to \f$ t + 1 \f$:
 * it ages as the younger one does, and its tiers cost no less.
 *
 * <b>Moves.</b> An on-state with label \f$ \ell \f$ at \f$ t - 1 \f$
 * continues at \f$ t \f$ by the moves \f$ j \in J_t( \ell ) \f$ of
 * on_moves(): each has a landing label \f$ \ell_j \f$, a window
 * \f$ -\omega^-_j \leq p^{ac}_t - p^{ac}_{t-1} \leq \omega^+_j \f$ of the
 * scheduled move, a constant cost \f$ c_j \f$ and a range
 * \f$ [ p^{lo}_j , p^{hi}_j ] \f$ of the power at \f$ t \f$. A thermal unit
 * has the single move with \f$ \omega^+_j = \Delta^+_t \f$,
 * \f$ \omega^-_j = \Delta^-_t \f$ (the ramps of the step from \f$ t - 1 \f$
 * to \f$ t \f$), \f$ c_j = 0 \f$ and no range. In turn, the off-labels evolve
 * by shut_label() \f$ \varsigma_h( \ell ) \f$ at a shut-down after \f$ h \f$
 * and by idle_label() \f$ \iota_t( o , k ) \f$ along \f$ k \f$ idle instants
 * from \f$ t \f$. A start-up at \f$ t \f$ from the off-label \f$ o \f$ may
 * land in the on-labels of the set \f$ S_t( o ) \f$ given by start_labels(),
 * each with its range of the power. Also, a label NO_LABEL forbids the
 * shut-down or the start-up.
 *
 * <b>Recursion.</b> For \f$ t \geq 1 \f$,
 * \f{align*}{
 *   F^{\tau,\ell_j}_t( p ) &= f_t( p ) + c_j + \min \bigl\{ \,
 *     F^{\tau-1,\ell}_{t-1}( q ) + g_t( p , \mathcal{H}_t( p , q ) ) \, : \,
 *     p - \omega^+_j \leq q \leq p + \omega^-_j \, \bigr\} \, , \quad
 *     \tau \geq 2 \, , \; j \in J_t( \ell ) \, , \tag{1} \\
 *   F^{1,\ell'}_t( p ) &= f_t( p ) + c^{su}_t + g_t( p , \min\{ p -
 *     P^{mn}_t , P^{su}_t - p \} ) + \min \{ \, c^{rdy}_{t-1}( o , l ) +
 *     \kappa_{s(\tau^- + l)} \, : \, \ell' \in S_t( o ) \, \} \, ,
 *     \tag{2} \\
 *   \phi^{sd}_h( o ) &= c^{sd}_{h+1} + \min \{ \, \widetilde F^{\tau,\ell}_h(
 *     p ) \, : \, \tau \geq \tau^+ \, , \; \varsigma_h( \ell ) = o \, , \;
 *     P^{mn}_h \leq p \leq P^{sd}_{h+1} \, \} \, , \tag{3} \\
 *   c^{rdy}_t( o , l ) &= \min \Bigl( \bigl\{ \, c^{rdy}_{t-1}( o' , l' )
 *     \, : \, \iota_t( o' , 1 ) = o \, , \; \min\{ l' + 1 , L_r - 1 \} = l
 *     \, \bigr\} \cup \bigl\{ \, \phi^{sd}_{t-\tau^-}( o' ) \, : \,
 *     \iota_{t-\tau^-+1}( o' , \tau^- ) = o \, , \; l = 0 \, \bigr\}
 *     \Bigr) \, , \tag{4} \\
 *   c^{any}_t &= \min \bigl\{ \, c^{any}_{t-1} \, , \; \min_o
 *     \phi^{sd}_{t-1}( o ) \, \bigr\} \, , \tag{5}
 * \f}
 * where (1) is defined for \f$ p \in [ \max\{ P^{mn}_t , p^{lo}_j \} , \min\{
 * P^{mx}_t , p^{hi}_j \} ] \f$, (2) for \f$ p \in [ P^{mn}_t , \min\{
 * P^{mx}_t , P^{su}_t \} ] \f$ intersected with the range of \f$ \ell' \f$
 * (without tiers \f$ L_r = 1 \f$, \f$ \kappa = 0 \f$ and the layer index
 * \f$ l = 0 \f$ is dropped).
 * In (3), \f$ \widetilde F^{\tau,\ell}_h \f$ is \f$ F^{\tau,\ell}_h \f$ with
 * the cap of the reserve band of instant \f$ h \f$ lowered to
 * \f$ P^{sd}_{h+1} \f$; this requires recomputing (1) at \f$ h \f$ (or
 * adjusting (2), for \f$ \tau = 1 \f$) when a reserve cost is negative and
 * the cap is below \f$ P^{mx}_h \f$. The recomputation of a move is not
 * needed when the minimum of the state it gives at \f$ h \f$ by (1), if the
 * bounds have kept it, over \f$ [ P^{mn}_h , \min\{ P^{sd}_{h+1} , \bar{p}
 * \} ] \f$, with \f$ \bar{p} = ( P^{mn}_h + P^{sd}_{h+1} ) / 2 \f$, is
 * attained before the right end of the interval, or if \f$ P^{sd}_{h+1}
 * \leq \bar{p} \f$: the band \f$ \min\{ p - P^{mn}_h , K - p \} \f$ is
 * \f$ p - P^{mn}_h \f$ for both caps where \f$ p \leq \bar{p} \f$, hence
 * there the two functions coincide, and a local minimum of the convex
 * function recomputed is its minimum. The minimum in (1) is the transition (4)
 * of ThermalUnitDPSolverBase, computed by
 * ThermalUnitDPSolverBase::sliding_min_corr(), exactly. Note that the ramp
 * terms of the reserve
 * band are always those of the ramp of the step, also when the window of the
 * move is narrower. The second set in (4) is the shut-down at
 * \f$ h = t - \tau^- \f$ followed by \f$ \tau^- \f$ idle instants, which
 * enforces the minimum down time in one jump. In (3), the cost
 * \f$ c^{sd}_{h+1} \f$ is 0 for \f$ h = T - 1 \f$, and
 * \f$ \phi^{sd}_{T-1} \f$ is not used. A state at \f$ t \f$ does not exist if
 * the commitment Variable is fixed to the opposite value at \f$ t \f$, and
 * the second set in (4) needs no instant fixed on in
 * \f$ h + 1 , \ldots , t \f$ [see load_fixings()].
 *
 * <b>Initial state.</b> If the unit is on before the horizon
 * (\f$ \tau_0 > 0 \f$), the on-states at \f$ t = 0 \f$ are
 * \f$ F^{\tau_0+1,\ell_j}_0( p ) = f_0( p ) + c_j + g_0( p , \mathcal{H}_0( p
 * , p_{-1} ) ) \f$ for the moves \f$ j \f$ out of the initial label
 * init_label(), on \f$ [ \max\{ P^{mn}_0 , p_{-1} - \omega^-_j , p^{lo}_j \}
 * , \min\{ P^{mx}_0 , p_{-1} + \omega^+_j , p^{hi}_j \} ] \f$. Hence, the
 * reserve of instant 0 is bounded by the ramp left after the move from
 * InitialPower, as in the deliverability rows of ThermalUnitBlock at 0 [see
 * ThermalUnitDPSolverBase::initial_reserve_discount()]. Moreover, if
 * \f$ \tau_0 \geq \tau^+ \f$, the unit may also be off at 0, at the cost
 * \f$ c^{sd}_0 \f$ of the shut-down at 0, unless either
 * \f$ p_{-1} > P^{sd}_0 \f$, which all the formulations of ThermalUnitBlock
 * forbid whether or not DeltaRampDown is given (see
 * ThermalUnitBlock::generate_abstract_constraints()), or DeltaRampUp is given
 * and \f$ p_{-1} < P^{mn}_0 \f$, which ThermalUnitBlock excludes. When it is
 * off there, the unit is then ready to start up at \f$ t + 1 \f$ as soon as
 * \f$ t + 1 \geq \tau^- \f$, which adds the value \f$ c^{sd}_0 \f$ (the
 * initial off-trail) to the sets of (4), in the layer of the
 * \f$ t + 1 \f$ instants off. If, instead, the unit is off before
 * the horizon (\f$ \tau_0 \leq 0 \f$), it may start up at 0 if
 * \f$ - \tau_0 \geq \tau^- \f$, by (2) with \f$ c^{rdy}_{-1} = 0 \f$ and
 * the tier of \f$ - \tau_0 \f$ instants off. It may also be off at 0 at no
 * cost, and it is then ready to start up at \f$ t + 1 \f$ as soon as
 * \f$ - \tau_0 + t + 1 \geq \tau^- \f$, which adds the value 0 to the sets
 * of (4), in the layer of the \f$ - \tau_0 + t + 1 \f$ instants off. In
 * both cases the initial off-trail needs
 * no instant fixed on in \f$ 0 , \ldots , t \f$.
 *
 * <b>End of the horizon.</b> The optimal value is
 * \f[
 *   \min \Bigl\{ \, c^{any}_{T-1} \, , \; \min_{ \tau , \ell } \min_p
 *     F^{\tau,\ell}_{T-1}( p ) \, \Bigr\} \tag{6}
 * \f]
 * (no shut-down limit applies at \f$ T - 1 \f$, since the unit is not shut
 * down within the horizon), plus the constant of the reactive power when the
 * unit has it. If the unit has an InvestmentCost, it is built if this value
 * plus the current coefficient of the design variable is not positive (or if
 * a fixing forces it), and the value is 0 otherwise. Also, the reported value
 * is multiplied by the scale factor \f$ \sigma \f$. Finally, the schedule is
 * recovered by walking the recursion backwards, taking as power at
 * \f$ t - 1 \f$ a minimizer in (1) at the power at \f$ t \f$ [see
 * ThermalUnitDPSolverBase::reserve_corr_argmin()], and the reserves are those
 * of (2) of ThermalUnitDPSolverBase at the recovered schedule.
 *
 * <b>Pruning.</b> A state \f$ ( \tau , \ell , F ) \f$ at \f$ t \f$ is
 * discarded if another state \f$ ( \tau' , \ell' , F' ) \f$ at \f$ t \f$ has
 * \f$ F' \leq F \f$ everywhere on the domain of \f$ F \f$, a label
 * \f$ \ell' \f$ at least as good as \f$ \ell \f$ [see label_dominates()], and
 * either \f$ \tau , \tau' \geq \tau^+ \f$ or \f$ \tau' \geq \tau \f$ (also
 * when \f$ \tau < \tau^+ \f$, i.e., an older run dominates a younger one
 * that has not yet reached the minimum up time). This rule is exact. In fact,
 * the moves, the start-ups and the shut-downs out of a state depend only on
 * \f$ t \f$, on its label and on the power, and on the run-length only
 * through the condition \f$ \tau \geq \tau^+ \f$ of (3), which \f$ \tau' \f$
 * satisfies, at \f$ t \f$ and at every later instant of the run, whenever
 * \f$ \tau \f$ does. The value (3) of a shut-down at \f$ t \f$, in which
 * \f$ \widetilde F \f$ differs from \f$ F \f$ by a different amount for each
 * state (by the start-up band for \f$ \tau = 1 \f$), is read before the
 * domination at \f$ t \f$, which therefore only acts on the continuations
 * of the run after \f$ t \f$. Furthermore, a label at least as good allows
 * any sequence of moves of the other one, landing in labels that are again
 * at least as good, and (1), as well as the recomputation of (1) in (3), is
 * monotone in
 * \f$ F^{\tau-1,\ell}_{t-1} \f$. Hence, any completion of a schedule through
 * \f$ ( \tau , \ell , p ) \f$ is also a completion through
 * \f$ ( \tau' , \ell' , p ) \f$, at no greater cost, and the optimal value
 * (6) does not change. With trim_domination() the argument (which is
 * pointwise in \f$ p \f$) is also applied to the part of the domain of
 * \f$ F \f$ where \f$ F' \f$ is not larger, which is a union of intervals
 * since the difference of two quadratic pieces changes sign at most twice.
 * That part is removed, and what remains becomes one state per interval, each
 * with the restriction of \f$ F \f$; this keeps the states few when the
 * domains are narrow and shifted with respect to each other. A domain
 * narrower than \f$ 10^{-9} \f$ (the parts of a domain that the trimming
 * drops) is taken as a point, at which \f$ F' \f$ and \f$ F \f$ are compared
 * (an error of at most the slope of \f$ F \f$ times that width): the steps of
 * exactly the ramp that end at a bound of the power land there as states of
 * equal value up to the rounding, which the comparison piece by piece would
 * all keep, and whose number would grow at each step. Note that states
 * with different labels are never merged into their pointwise minimum, which
 * would not be convex. A state is only compared with the states whose label
 * dominates its own and whose domain meets its own, which are the only ones
 * that can remove a part of it, and not with those that keep the relation
 * of their predecessors. A state reached by a move of window \f$ \{ 0 \}
 * \f$ (e.g., the stable move of a nuclear unit whose output is constant
 * between two modulations) out of a state at \f$ t - 1 \f$ whose domain it
 * keeps has the function of the latter plus one that only depends on
 * \f$ p \f$ and on the move. Hence, if two such states with the same move
 * come from states that could be compared at \f$ t - 1 \f$ and that the
 * domination did not trim there, then neither removes nor trims the other
 * at \f$ t \f$, unless the one that may be dominated has been trimmed at
 * \f$ t \f$ by a third state; the pair is not compared. Since a pair is
 * only skipped when the comparison would find nothing, the states that
 * survive are the same, up to the rounding. The surviving states are
 * typically few, and
 * therefore the time usually grows much slower than in the worst case (as
 * about \f$ T^{1.7} \f$ on single units of 96 to 2976 periods, against
 * about \f$ T^2 \f$ for ThermalUnitDPSolver); however, in the worst case
 * their number grows linearly with \f$ t \f$ (times the number of labels).
 *
 * <b>Bounding.</b> Before the domination, the states are also pruned by
 * bounds, as in a branch-and-bound. Let
 * \f[
 *   \underline{c}_s = \min\{ \, 0 \, , \, \min_{ P^{mn}_s \leq p \leq
 *     P^{mx}_s } \bigl( f_s( p ) + g_s( p , \min\{ p - P^{mn}_s , P^{mx}_s
 *     - p \} ) \bigr) + \min\{ 0 , c^{su}_s + \kappa_{s(\tau^-)} \} +
 *     \min\{ 0 , \underline{c}^{mv}_s \} \, \} + \min\{ 0 , c^{sd}_s \} \, ,
 * \f]
 * where \f$ \kappa_{s(\tau^-)} \f$, the cost of the tier of the shortest
 * off run, is the least one of the tiers, which do not decrease, and
 * \f$ \underline{c}^{mv}_s \f$ is min_move_cost(); it is a lower bound
 * on the cost of the instant \f$ s \f$ in any schedule, since the reward of
 * the reserves is not positive and not increasing in the band, and hence
 * \f$ L_t = \sum_{ s > t } \underline{c}_s \f$ is a lower bound on the cost of
 * any completion of a state at \f$ t \f$. Also, let \f$ U \f$ be the cost of
 * the best feasible schedule seen so far, among those that leave an off-state
 * at some \f$ t' \f$ and stay off (\f$ c^{any}_{t'} \f$, if no instant after
 * \f$ t' \f$ is fixed on) and those that leave an on-state
 * \f$ ( \tau , \ell , F ) \f$ at \f$ t' \f$ and keep its output \f$ p \f$
 * to the end, whose cost is at most
 * \f$ F( p ) + \sum_{ s > t' } f_s( p ) \f$ (if can_hold(), no instant after
 * \f$ t' \f$ is fixed off and \f$ P^{mn}_s \leq p \leq P^{mx}_s \f$ for all
 * \f$ s > t' \f$). When only the costs have changed since the previous run,
 * \f$ U \f$ starts from the cost of the schedule of that run at the current
 * costs [see tag_cost()], with the reserves of that schedule at the
 * current prices: the schedule is still feasible. Otherwise,
 * \f$ U \f$ also takes, as soon as the cost-to-go below is built, the cost
 * of the schedule of rollout(), feasible by construction, which follows
 * the cost-to-go from the initial state. Then
 * a state at
 * \f$ t \f$ with
 * \f$ \min_p F( p ) + L_t > U + \epsilon \f$ is removed, with
 * \f$ \epsilon = 10^{-9} ( 1 + | U | + \sigma ) \f$ and \f$ \sigma \f$
 * the sum over the instants of the absolute values of the costs (the
 * largest that the power can give, the fixed, start-up, shut-down and move
 * costs and \f$ \underline{c}_s \f$), the tolerance of
 * ThermalUnitDPSolver, which covers the rounding of the values of the
 * states, made of many terms, and of the bounds. Since a schedule through
 * it costs more than \f$ U \f$, which is not smaller than the optimal
 * value, the optimal value (6) does not change. The schedule that gives
 * \f$ U \f$ is kept [see Incumbent]: should the rounding cut all the
 * schedules as good as it anyway, the Solver returns it, and never a worse
 * one or kInfeasible. The argument is pointwise, and it would also allow to
 * cut the domain of a state to the sublevel set
 * \f$ \{ p : F( p ) \leq U - L_t \} \f$, which is not done. This
 * matters when the prices make the unit costly: a unit that stays off has
 * \f$ U \leq 0 \f$ from the first instant at which it can be off, and
 * \f$ L_t \f$ close to 0, so that almost no on-state survives.
 *
 * Moreover, \f$ L_t \f$ is refined by a bound that depends on the
 * run-length of the state [see completion_bound()], the cost-to-go of a
 * relaxation that keeps the commitment with its minimum up and down times,
 * its start-up and shut-down costs and its fixings, and drops the ramps,
 * i.e., the coupling between the outputs of different instants: an instant
 * on costs
 * \f[
 *   \underline{c}^{on}_s = \min_{ P^{mn}_s \leq p \leq P^{mx}_s } \bigl(
 *     f_s( p ) + g_s( p , \min\{ p - P^{mn}_s , P^{mx}_s - p \} ) \bigr) +
 *     \min\{ 0 , \underline{c}^{mv}_s \}
 * \f]
 * (\f$ + \infty \f$ if the commitment is fixed off at \f$ s \f$) and an
 * instant off costs 0. The value of being off at \f$ k \f$ is kept by the
 * off layer \f$ l = 0 , \ldots , L_r - 1 \f$, the schedule being off since
 * \f$ \tau^- + l \f$ instants, whose start-up at \f$ k + 1 \f$ pays the
 * tier \f$ \kappa_l \f$ of that duration (su_layer_cost, 0 without tiers,
 * where \f$ L_r = 1 \f$). Let \f$ R_{T-1} = O_{T-1}( l ) = 0 \f$,
 * \f$ O_s( l ) = 0 \f$ for \f$ s \geq T \f$ and, backwards for
 * \f$ k = T - 2 , \ldots , 0 \f$,
 * \f{align*}{
 *   R_k &= \min\bigl\{ \, \underline{c}^{on}_{k+1} + R_{k+1} \, , \;
 *     c^{sd}_{k+1} + O_{k+\tau^-}( 0 ) \, \bigr\} \, , \\
 *   O_k( l ) &= \min\Bigl\{ \, O_{k+1}( \min\{ l + 1 , L_r - 1 \} ) \, ,
 *     \; c^{su}_{k+1} + \kappa_l + \sum_{ s = k + 1 }^{ e }
 *     \underline{c}^{on}_s + R_e \, \Bigr\} \, , \quad
 *     e = \min\{ k + \tau^+ , T - 1 \} \, ,
 * \f}
 * where the shut-down is \f$ + \infty \f$ if the commitment is fixed on at
 * one of \f$ k + 1 , \ldots , \min\{ k + \tau^- , T - 1 \} \f$, and so is
 * the first term of \f$ O_k( l ) \f$ if it is fixed on at \f$ k + 1 \f$.
 * Then \f$ R_k \f$ is not larger than the cost of the instants after
 * \f$ k \f$ of any schedule that is on at \f$ k \f$ and may shut down
 * after \f$ k \f$, and \f$ O_k( l ) \f$ than that of any schedule that is
 * off at \f$ k \f$ in the layer \f$ l \f$ and may start up at
 * \f$ k + 1 \f$, since the reward of the reserves is not positive and not
 * increasing in the band. A state
 * \f$ ( \tau , \ell , F ) \f$ at \f$ t \f$ must stay on until its run
 * reaches \f$ \tau^+ \f$, hence the cost of its completion is at least
 * \f[
 *   L_t( \tau ) = \sum_{ s = t + 1 }^{ k } \underline{c}^{on}_s + R_k \, ,
 *   \quad k = \min\{ \, t + \max\{ 0 , \tau^+ - \tau \} \, , \, T - 1 \,
 *   \} \, ,
 * \f]
 * which is not smaller than \f$ L_t \f$, since in the relaxation each
 * instant costs at least its term in \f$ L_t \f$, and the state is
 * removed if \f$ \min_p F( p ) + L_t( \tau ) > U \f$ (with the same
 * tolerance, and \f$ L_t( \tau ) \f$ lowered by a bound on the rounding of
 * its sums). The values \f$ R_k \f$ and \f$ O_k \f$ and the prefix sums of
 * \f$ \underline{c}^{on}_s \f$ are computed in \f$ O( T ) \f$ at the first
 * instant with more than intCBMinStates states to bound in a run (0 by
 * default) [see prepare_completion_bound() and completion_bound_after()]; a
 * derived unit may replace this bound by one that depends on its labels
 * and on the output, by overriding them and completion_bound().
 *
 * Neither bound sees the ramps. Hence, from the first instant of a run at
 * which more than intWCtgMinStates (4 by default) on-states are bounded,
 * and unless intWCtg is 0, the bounding also uses the
 * cost-to-go \f$ W^{on}_t \f$ of the relaxation of
 * ThermalUnitDPSolverBase::build_ramp_ctg(), which keeps the ramps, the
 * start-up and shut-down costs and the minimum down time of a shut-down
 * and drops the minimum up time
 * (by default with the band of the reserves capped by the half sum of the
 * ramps, i.e., with no intervals, and with those of intWCtgIntervals):
 * \f$ W^{on}_t( p ) \f$ is not larger than the cost of any completion of
 * the power \f$ p \f$ at \f$ t \f$, of every label, hence a state is
 * removed if \f$ \min_p ( F( p ) + W^{on}_t( p ) ) > U \f$ and otherwise
 * its domain is cut to the sublevel set \f$ \{ p : F( p ) + W^{on}_t( p )
 * \leq U \} \f$ (with the same tolerance, and \f$ W^{on}_t \f$ lowered by a
 * bound on its rounding), which is an interval since \f$ F + W^{on}_t \f$
 * is convex. The cut is exact by the same pointwise argument: a schedule
 * through a power that is cut costs more than \f$ U \f$, the values of the
 * states on the parts that are kept do not change, the transitions being
 * exact, and a shut-down read from a state that has been cut costs more
 * only if the one it replaces costs more than \f$ U \f$. For a derived
 * unit whose states carry labels [see ThermalUnitDPSolverBase::has_labels()]
 * the same is done with the cost-to-go \f$ W^{on}_t( \ell ) \f$ of the label
 * \f$ \ell \f$ of the state, which keeps the rules of the labels [see
 * ThermalUnitDPSolverBase::build_ramp_ctg()], on top of \f$ W^{on}_t \f$.
 *
 * Nor does \f$ L_t( \tau ) \f$ see the band of the reserves, which
 * couples the outputs of two instants of a run. With intBoundLag the
 * bounding also uses a Lagrangian bound: the rows \f$ U_s : r_s + p_s -
 * p_{s-1} \leq \Delta^+_s \f$ and \f$ D_s : r_s - p_s + p_{s-1} \leq
 * \Delta^-_s \f$ of the instants after \f$ t \f$ inside a run are moved
 * into the cost with multipliers \f$ \mu \geq 0 \f$ [see
 * ThermalUnitDPSolverBase::LagMu], and the cost of the instants after
 * \f$ t \f$ separates by instant, but for the term \f$ ( \mu^d_{t+1} -
 * \mu^u_{t+1} ) p_t \f$ of the row \f$ t + 1 \f$, which depends on the
 * output of the state. Let \f$ C^\mu_t( \tau ) \f$ be the least cost
 * of the instants after \f$ t \f$ of a schedule whose run, of length
 * \f$ \tau \f$ at \f$ t \f$, goes on at \f$ t + 1 \f$, in the
 * relaxation in which an instant \f$ s \f$ on costs the minimum
 * \f$ q^\rho_s( \mu ) \f$ of its role \f$ \rho \f$ in the run
 * (inside, first, last, alone) [see ThermalUnitDPSolverBase::LagMin] plus
 * its constant and reactive terms, and an instant off 0, with the start-up
 * and shut-down costs, the tiers, the minimum up and down times and the
 * fixings [see ThermalUnitDPSolverBase::LagCtg], and \f$ S_t \f$ the
 * shut-down at \f$ t + 1 \f$, its cost plus the least cost of the
 * instants after the minimum down time. Then
 * \f[
 *   B^\mu_t( \tau , F ) = \min\Bigl\{ \, \min_p \bigl( F( p ) +
 *     ( \mu^d_{t+1} - \mu^u_{t+1} ) p \bigr) + C^\mu_t( \tau ) \, ,
 *     \; \min_p F( p ) + S_t \, \Bigr\} \, ,
 * \f]
 * the second term only if \f$ \tau \geq \tau^+ \f$, is not larger
 * than the cost of any schedule through the state: a completion either goes
 * on with the run, and then the rows from \f$ t + 1 \f$ on are those of
 * the relaxation, which are not positive at a feasible schedule, or shuts it
 * down at \f$ t + 1 \f$, and then the row \f$ t + 1 \f$ is not there;
 * the minimum of two lower bounds of two disjoint cases is one. The state is
 * removed if \f$ B^\mu_t( \tau , F ) > U + \epsilon + 3 \eta_\mu ( T
 * + 1 ) + \epsilon_L \f$, \f$ \eta_\mu \f$ the rounding of a
 * minimum [see ThermalUnitDPSolverBase::lag_minima()] and \f$
 * \epsilon_L \f$ that of the sums of \f$ L_t( \tau ) \f$; its domain
 * is not cut, the minimum of the two terms not being convex. Since the
 * shut-down of a state at \f$ t + 1 \f$ is read after its bounding at
 * \f$ t \f$ [see run_DP()], the second term cannot be left out. With
 * \f$ \mu = 0 \f$ the first term is \f$ L_t( \tau ) \f$ with the
 * minima by role in place of \f$ \underline{c}^{on}_s \f$, whose boxes
 * are not larger, hence \f$ B^0_t \f$ is not smaller than \f$ L_t(
 * \tau ) \f$ (intCBRoles uses it); intBoundLag moves \f$ \mu \f$
 * by a supergradient ascent of \f$ C^\mu \f$ from the initial state.
 *
 * The minimum up and down times are taken to be at least 1, as in
 * ThermalUnitBlock, and therefore the value (6) is the optimal value of the
 * rows of ThermalUnitBlock, with the exceptions stated in
 * ThermalUnitDPSolverBase.h (a ReferenceSchedule and the fixed Variable other
 * than the commitment and the design, which are refused).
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

#ifndef __ThermalUnitExtDPSolver
 #define __ThermalUnitExtDPSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "ThermalUnitDPSolverBase.h"

#include "ThermalUnitBlock.h"

/*--------------------------------------------------------------------------*/
/*----------------------------- NAMESPACE ----------------------------------*/
/*--------------------------------------------------------------------------*/

namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS ThermalUnitExtDPSolver ----------------------*/
/*--------------------------------------------------------------------------*/
/// dynamic programming Solver of a ThermalUnitBlock over the run-lengths

class ThermalUnitExtDPSolver : public ThermalUnitDPSolverBase
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*------------------------------ PUBLIC TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// what the last run of the dynamic program did, counted over the horizon
 /** The counters do not depend on the machine nor on its load:
  *
  * - built: the on-states built by the moves and the restarts;
  *
  * - split: the on-states added by the trimming, when it splits a domain;
  *
  * - kept: the on-states that survive the pruning, i.e., the sum over the
  *   instants of the size of the lists of the file comment;
  *
  * - pieces: the quadratic pieces of the value functions of the kept states;
  *
  * - pieces_at: the same pieces, instant by instant (pieces_at[ t ] of the
  *   states kept at t, whose number is the size of the lists at t), so that
  *   they can be read after the solve, when the value functions are no
  *   longer stored [see f_dom];
  *
  * - peak: the largest number of on-states kept at an instant;
  *
  * - pairs: the pairs of states whose run-lengths and labels allow the
  *   domination and whose domains meet, i.e., for which the value
  *   functions are compared;
  *
  * - dominated: the states removed because another one is not larger on
  *   their whole domain;
  *
  * - trimmed: the comparisons that removed a part of the domain of a
  *   state, and the states whose domain the bounding has cut;
  *
  * - bounded, bounded_at: the states removed by the bounding, because no
  *   completion of theirs costs less than a feasible schedule [see the
  *   file comment], in all and instant by instant;
  *
  * - slack, slack_inst: the states removed because another one is not
  *   larger than them plus sigma, the slack of the run [see dblDomEps],
  *   and the instants at which at least one has been, or at which a value
  *   function has been replaced by a majorant with fewer pieces
  *   [see intDomPieces];
  *
  * - slack_cost: the error these instants may have made, the sum over
  *   them of the largest excess over its state of a state that removes
  *   it within sigma, and of sigma where majorants are taken;
  *
  * - cut_pieces: the pieces the majorants have removed. */

 struct DPStats {
  unsigned long long built = 0;
  unsigned long long split = 0;
  unsigned long long kept = 0;
  unsigned long long pieces = 0;
  unsigned long long peak = 0;
  unsigned long long pairs = 0;
  unsigned long long dominated = 0;
  unsigned long long trimmed = 0;
  unsigned long long bounded = 0;
  unsigned long long slack = 0;
  unsigned long long slack_inst = 0;
  unsigned long long cut_pieces = 0;
  double sigma = 0;
  double slack_cost = 0;
  std::vector< unsigned long long > pieces_at;
  std::vector< unsigned long long > bounded_at;
  };

 /// the counters of the last run of the dynamic program
 const DPStats & get_dp_stats( void ) const { return( f_stats ); }

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 ThermalUnitExtDPSolver( void ) {}

 ~ThermalUnitExtDPSolver() override = default;

/*--------------------------------------------------------------------------*/
/*--------------------- DERIVED METHODS OF BASE CLASS ----------------------*/
/*--------------------------------------------------------------------------*/

 /// solves the constructed problem
 int compute( bool changedvars = true ) override;

 /// tells whether a solution is available
 bool has_var_solution( void ) override { return( f_solved ); }

 /// returns a valid lower bound on the optimal objective function value
 /** The value of the dynamic program, less the error that the domination
  * within dblDomEps may have made in the last run, at each instant at
  * which it has removed a state or cut pieces the largest excess of a
  * removal there, at most sigma, or sigma [see slack_cost of DPStats]:
  * along the chain of the removals of an instant one step at most is
  * within sigma [see prune_states()]. The value of the schedule, priced
  * again, is not larger than that of the dynamic program with the
  * majorants [see intDomPieces]; dblUpCutOff if the run has stopped there
  * [see intUseCutOff]. */
 OFValue get_lb( void ) override {
  if( f_cut_off )
   return( f_up_cut - f_stats.slack_cost );
  return( ( f_best_cost < TUEDPINF ) && f_stats.slack_inst ?
          f_best_cost + f_maj_gain - f_stats.slack_cost : f_best_cost );
  }

 /// returns a valid upper bound on the optimal objective function value
 /** The value of the best schedule after compute(), that of the other
  * schedule after a new_var_solution() that returned true [see
  * Solver::get_ub()]. */
 OFValue get_ub( void ) override {
  return( f_alt_sols > 1 ? f_alt_val : f_best_cost );
  }

 /// returns the value of the current solution, if any
 OFValue get_var_value( void ) override { return( get_ub() ); }

 /// computes another schedule, if any, out of the last run
 /** Up to intMaxSol - 1 schedules besides the optimal one, out of the
  * on-states at the last instant in increasing order of their least value,
  * and of the ending off, as LagBFunction asks for further linearizations:
  * each is the backtrack of a different final state, hence a feasible
  * schedule, written by get_var_solution() and valued by get_var_value()
  * and get_ub(), as Solver asks, while get_lb() stays at that of the run;
  * the next compute() goes back to the optimal schedule. None when the
  * schedule returned is an incumbent rather than a path of the run, or with
  * a design decision; each costs a backtrack, \f$ O( T ) \f$. */
 bool new_var_solution( void ) override;

/*--------------------------------------------------------------------------*/
/*------------------------- THE PARAMETERS ---------------------------------*/
/*--------------------------------------------------------------------------*/

 /// extends Solver::int_par_type_S with the ThermalUnitExtDPSolver
 /// parameters
 /** They choose the bounds and the domination of the states, hence the
  * work of a run, not its value (up to the rounding, with
  * intTrimDomination); the schedule may be another one of the same value,
  * the states that survive being others. A run is serial: intMaxThread,
  * which ThermalUnitDPSolver uses, is not used here. */
 enum int_par_type_TUEDPS {
  intWCtg = intLastAlgPar ,  ///< the cost-to-go that bounds the states
  /**< 0: none; 1 (default): \f$ W_t \f$ of build_ramp_ctg(), the
   * relaxation that keeps the ramps; 2: also, for a unit whose states carry
   * labels (a NuclearUnitBlock), the cost-to-go per instant and label of
   * build_ramp_ctg( .. , true ), which keeps the rules of the labels too
   * (with no labels 2 is 1). Each is built from the first instant with
   * more than intWCtgMinStates on-states on [see run_DP()]. */
  intWCtgMinStates ,  ///< the on-states above which intWCtg is built
  /**< The cost-to-go of intWCtg is built at the first instant of a run with
   * more than this number of on-states (default 4), from that instant on,
   * and it bounds the states of that instant and of the later ones. */
  intCBMinStates ,    ///< the on-states above which the bound of the
                      ///< completion is used
  /**< The bound of completion_bound() is prepared at the first instant of a
   * run with more than this number of on-states (default 0, i.e., at the
   * first one), and used from there on [see completion_bound_after()]. */
  intTrimDomination , ///< whether the domination trims the domains
  /**< 1: a state of a ThermalUnitBlock also loses the part of its domain
   * where another state that dominates it is not larger [see
   * prune_states()], as those of a NuclearUnitBlock always do; 0
   * (default): a state is only removed, when another one is not larger on
   * the whole of its domain. */
  intBoundPrune ,     ///< whether the states are removed by bounds
  /**< 1 (default): a state that no completion can take below a feasible
   * schedule is removed, by the bound of the suffix and, as intCBMinStates
   * and intWCtg say, by those of completion_bound() and of
   * build_ramp_ctg(); 0: no bound, the states are only removed by the
   * domination (intWCtg and intCBMinStates are then ignored); any other
   * value is 1. The name is that of the parameter of ThermalUnitDPSolver,
   * whose meaning is another one: there it is the order in which the graph
   * of the on-intervals is searched by the bounds, 0 (its default) being no
   * search by bounds at all and 2 the best-first one [see
   * ThermalUnitDPSolver::intBoundPrune]; a BlockSolverConfig that attaches
   * both Solvers sets it for each of them on its own. */
  intDomination ,     ///< which states may dominate the others
  /**< 1 (default): a state may be dominated by one of a run that reaches
   * the minimum up time no later, i.e., either past the minimum up time or
   * of a run-length not smaller; 0: only by one past the minimum up time,
   * the rule of Wuijts et al. (2021). */
  intDomPieces ,      ///< whether the error of the domination also cuts
                      ///< pieces
  /**< 0 (default): the error \f$ \sigma \f$ of an instant [see
   * dblDomEps] is only spent removing states. 1: at an instant at which no
   * state has been removed within \f$ \sigma \f$, each value function
   * with three pieces or more is replaced by a convex majorant within
   * \f$ \sigma \f$ with fewer pieces, the chords of the longest runs of
   * pieces that stay within \f$ \sigma \f$ of it [see
   * ThermalUnitDPSolverBase::chord_majorant()], as in R.E. Burkard, H.W.
   * Hamacher, G. Rote, "Sandwich approximation of univariate convex
   * functions with an application to separable convex programming", Naval
   * Research Logistics 38(6), 911-924, 1991, doi:10.1002/nav.3800380609;
   * the instant counts as one with a removal, so that get_lb() is the
   * same bound, and the schedule found is priced again, its value being at
   * most that of the majorants. Nothing changes with \f$ \sigma = 0
   * \f$. */
  intUseCutOff ,      ///< whether dblUpCutOff bounds the states
  /**< 0 (default): dblUpCutOff is not used. 1: a finite dblUpCutOff
   * \f$ c \f$ bounds the states as an incumbent of value \f$ c \f$
   * would [see run_DP()], with no schedule, on a unit with no design
   * variable; if no schedule of value at most \f$ c \f$ is found, compute()
   * returns kCutOff, get_lb() is \f$ c \f$ (the optimum is not smaller,
   * up to the error of dblDomEps), get_ub() the value of the best schedule
   * found (the incumbent, if any), and the solution is that schedule, if
   * any. */
  intUseEstimate ,    ///< whether the estimate bounds the states
  /**< 0 (default): the estimate of set_value_estimate() is not used. 1:
   * with intBoundPrune 1, the upper end of the estimate, less \f$ Q^*
   * \f$ and made weaker by the accuracy of the Solver [see
   * ThermalUnitDPSolverBase::estimate_level()], bounds the states as an
   * incumbent with no schedule would, as dblUpCutOff does with
   * intUseCutOff, on a unit with no design variable; if no schedule within
   * it is found, the estimate was wrong, and the run is made again without
   * it [see get_num_estimate_retries()]. A right estimate does not change
   * the value; the schedule is one of the same value, the states that
   * survive being others. */
  intWCtgIntervals ,  ///< the intervals of the band in the cost-to-go W
  /**< The number \f$ K \f$ of the intervals into which the cost-to-go of
   * intWCtg (and the one per label) splits the range of the power at each
   * instant at which a reserve is rewarded, so as to keep the ramp terms of
   * the band of the reserves [see build_ramp_ctg()], with the values of
   * ThermalUnitDPSolver::intWCtgIntervals: K > 0, K intervals at every
   * horizon; 0, \f$ K = \lfloor T / 8 \rfloor \f$ if \f$ K \geq 16
   * \f$, i.e., from \f$ T = 128 \f$ on, and the tent below; -1 (the
   * default, which is not that of ThermalUnitDPSolver), the band bounded by
   * the fixed tent \f$ ( \Delta^+_s + \Delta^-_s ) / 2 \f$ at every
   * horizon; a value below -1, no cost-to-go at all, as with intWCtg 0.
   * Every choice gives a valid bound, hence only the work changes: K
   * intervals cost \f$ O( K ) \f$ minimisations per rewarded instant in
   * the building, and the larger K the closer the cost-to-go is to that
   * with the band. The line of the log [see Solver::strLogFileName] gives
   * the seconds of the bounds (bounds time) and of the building of the
   * cost-to-go (bounds W time). */
  intBoundLag ,       ///< the Lagrangian bound of the completion
  /**< A bit mask, 0 by default. With bit 0 (value 1) or bit 2 (value 4),
   * which are the same test, and intBoundPrune 1, on a unit whose states
   * carry no labels, a state is also removed by the bound
   * \f$ B^\mu_t \f$ of the file comment at the multipliers \f$ \mu
   * \geq 0 \f$ of the rows of the band and of the ramps [see
   * ThermalUnitDPSolverBase::LagMu]; bit 1, the cost-to-go \f$ W_\mu \f$
   * of ThermalUnitDPSolver::intBoundLag, is not used here, and it is
   * ignored. The multipliers are a state of the Solver, kept from one run
   * to the next until the data are loaded again, the initial state or the
   * fixings change, or the horizon or the quadratic term change (0 at
   * first): each run makes intBoundLagSteps steps of the projected
   * supergradient ascent of AdaGrad of ThermalUnitDPSolverBase::lag_adagrad()
   * on the root of the relaxation, \f$ C^\mu \f$ from the initial state,
   * whose supergradient is the vector of the rows at the minimisers by
   * instant along the runs of a schedule that attains it [see
   * ThermalUnitDPSolverBase::lag_ctg()], and keeps the best multipliers
   * found. Every \f$ \mu \f$ gives a valid bound, hence the value does not
   * change, and only the work does: each step costs \f$ O( T ) \f$ minima
   * by instant and a backward pass of \f$ O( T L_r ) \f$, and the test
   * one minimum of a function of the state; the bound is prepared with that
   * of completion_bound() [see intCBMinStates], and the line of the log
   * gives the seconds of the ascent (bounds LAG time). A change of the
   * value does not ask for the run again. */
  intBoundLagSteps ,  ///< the steps of the ascent of intBoundLag
  /**< The number \f$ m \geq 0 \f$ of the steps of the ascent of the
   * multipliers of intBoundLag in each run, from those of the run before;
   * 10 by default, with \f$ m = 0 \f$ the multipliers stay those of the
   * last run that has moved them (0 at first). A change of the value does
   * not ask for the run again. */
  intCBRoles ,        ///< whether the bound of the completion takes the
                      ///< roles of the instants
  /**< 0 (default): the bound of completion_bound() alone. 1: with
   * intBoundPrune 1, on a unit whose states carry no labels, a state is
   * also removed by the bound \f$ B^0_t \f$ of the file comment, i.e.,
   * that of intBoundLag at \f$ \mu = 0 \f$, which is not smaller than
   * \f$ L_t( \tau ) \f$, up to the rounding, since each instant costs
   * the least cost of its role in the run (the start-up limit at the first
   * instant, the shut-down limit at the last), and costs \f$ O( T ) \f$
   * minima and a backward pass of \f$ O( T L_r ) \f$ per run, made with
   * the bound of completion_bound() [see intCBMinStates]. The value does
   * not change; a change of the value does not ask for the run again. */
  intLastAlgParTUEDPS  ///< 1st allowed new int parameter for derived
                       ///< classes
  };

 using ThermalUnitDPSolverBase::set_par;  // keep the others visible
 using ThermalUnitDPSolverBase::get_int_par;

 void set_par( idx_type par , int value ) override {
  switch( par ) {
   case( intWCtg ): f_wctg_mode = value; return;
   case( intWCtgMinStates ): f_wctg_min = value; return;
   case( intCBMinStates ): f_cb_min = value; return;
   case( intTrimDomination ): f_trim_dom = ( value != 0 ); return;
   case( intBoundPrune ): f_bound_prune = ( value != 0 ); return;
   case( intDomination ): f_dom_young = ( value != 0 ); return;
   case( intMaxSol ): f_max_sol = value; return;
   case( intUseEstimate ): f_use_est = ( value != 0 ); return;
   case( intWCtgIntervals ): f_wctg_intervals = value; return;
   case( intBoundLag ): f_bound_lag = value; return;
   case( intBoundLagSteps ): f_lag_steps = std::max( value , 0 ); return;
   case( intCBRoles ): f_cb_roles = ( value != 0 ); return;
   case( intDomPieces ):
   case( intUseCutOff ): {
    // another use of the error or of the cutoff asks for the run again
    bool & f = ( par == intDomPieces ) ? f_dom_pieces : f_use_cut;
    if( f != ( value != 0 ) ) {
     f = ( value != 0 );
     if( f_Block )
      invalidate( eCosts );
     }
    return;
    }
   }
  ThermalUnitDPSolverBase::set_par( par , value );
  }

 /// dblUpCutOff asks for the run again where it bounds [see intUseCutOff]
 void set_par( idx_type par , double value ) override {
  if( ( par == dblUpCutOff ) && f_use_cut && ( value != f_up_cut ) &&
      f_Block )
   invalidate( eCosts );
  ThermalUnitDPSolverBase::set_par( par , value );
  }

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  switch( par ) {
   case( intWCtg ): return( f_wctg_mode );
   case( intWCtgMinStates ): return( f_wctg_min );
   case( intCBMinStates ): return( f_cb_min );
   case( intTrimDomination ): return( f_trim_dom ? 1 : 0 );
   case( intBoundPrune ): return( f_bound_prune ? 1 : 0 );
   case( intDomination ): return( f_dom_young ? 1 : 0 );
   case( intDomPieces ): return( f_dom_pieces ? 1 : 0 );
   case( intUseCutOff ): return( f_use_cut ? 1 : 0 );
   case( intUseEstimate ): return( f_use_est ? 1 : 0 );
   case( intWCtgIntervals ): return( f_wctg_intervals );
   case( intBoundLag ): return( f_bound_lag );
   case( intBoundLagSteps ): return( f_lag_steps );
   case( intCBRoles ): return( f_cb_roles ? 1 : 0 );
   case( intMaxSol ): return( f_max_sol );
   }
  return( ThermalUnitDPSolverBase::get_int_par( par ) );
  }

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( Solver::get_num_int_par() + intLastAlgParTUEDPS - intLastAlgPar );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  switch( par ) {
   case( intWCtg ): return( 1 );
   case( intWCtgMinStates ): return( 4 );
   case( intCBMinStates ): return( 0 );
   case( intTrimDomination ): return( 0 );
   case( intBoundPrune ): return( 1 );
   case( intDomination ): return( 1 );
   case( intDomPieces ): return( 0 );
   case( intUseCutOff ): return( 0 );
   case( intUseEstimate ): return( 0 );
   case( intWCtgIntervals ): return( -1 );
   case( intBoundLag ): return( 0 );
   case( intBoundLagSteps ): return( 10 );
   case( intCBRoles ): return( 0 );
   }
  return( Solver::get_dflt_int_par( par ) );
  }

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intWCtg" )
   return( intWCtg );
  if( name == "intWCtgMinStates" )
   return( intWCtgMinStates );
  if( name == "intCBMinStates" )
   return( intCBMinStates );
  if( name == "intTrimDomination" )
   return( intTrimDomination );
  if( name == "intBoundPrune" )
   return( intBoundPrune );
  if( name == "intDomination" )
   return( intDomination );
  if( name == "intDomPieces" )
   return( intDomPieces );
  if( name == "intUseCutOff" )
   return( intUseCutOff );
  if( name == "intUseEstimate" )
   return( intUseEstimate );
  if( name == "intWCtgIntervals" )
   return( intWCtgIntervals );
  if( name == "intBoundLag" )
   return( intBoundLag );
  if( name == "intBoundLagSteps" )
   return( intBoundLagSteps );
  if( name == "intCBRoles" )
   return( intCBRoles );
  return( Solver::int_par_str2idx( name ) );
  }

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string names[] = { "intWCtg" , "intWCtgMinStates" ,
                                       "intCBMinStates" ,
                                       "intTrimDomination" , "intBoundPrune" ,
                                       "intDomination" , "intDomPieces" ,
                                       "intUseCutOff" , "intUseEstimate" ,
                                       "intWCtgIntervals" , "intBoundLag" ,
                                       "intBoundLagSteps" , "intCBRoles" };
  if( ( idx >= intWCtg ) && ( idx < intLastAlgParTUEDPS ) )
   return( names[ idx - intWCtg ] );
  return( Solver::int_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*------------------------- PROTECTED TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// stages of the computation performed by compute()
 /** Each value records how far along the forward pipeline we have already
  * progressed for the current values of the ThermalUnitBlock parameters.
  * Once the Modification queue is drained, compute() only re-runs the
  * stages that have been invalidated (i.e., only those strictly after
  * the current stage value). Modifications that change input data reset
  * stage to start, forcing a full re-execution, except those of the cost
  * of building the unit, which only change f_best_cost [see invalidate()].
  */
 enum stage_value {
  start = 0 ,     ///< nothing computed (or parameters have changed)
  loaded_OK = 1 , ///< parameters loaded from ThermalUnitBlock (reserved)
  dp_OK = 2 ,     ///< forward DP has been run; f_best_cost is valid
  sol_OK = 3      ///< P[] and U[] have been assembled by backtracking
 };

/*--------------------------------------------------------------------------*/
 /// the minimum of an on-state, kept next to its value function
 /** For an on-state \f$ F^{\tau,\ell}_t \f$, as built by run_DP():
  *
  * - min_val: the minimum of \f$ F^{\tau,\ell}_t \f$ over its domain,
  *   TUEDPINF if the state is infeasible (empty function);
  *
  * - argmin_p: a minimizer of \f$ F^{\tau,\ell}_t \f$, the power at
  *   \f$ t \f$ the backward pass starts from if the state ends the optimal
  *   schedule. */

 struct OnSlot {
  double min_val;
  double argmin_p;
 };


/*--------------------------------------------------------------------------*/
 /// how an on-state has been reached, for the backward pass
 /** Kept next to each \f$ F^{\tau,\ell}_t \f$:
  *
  * - lab : the label of the on-state;
  *
  * - back : the index of the predecessor on-state in the list at
  *   \f$ t - 1 \f$, BAD for a start-up and for the states at
  *   \f$ t = 0 \f$;
  *
  * - off : for a start-up (\f$ \tau = 1 \f$), the label of the shut-down
  *   that the off-state the unit started up from comes from (the label of
  *   the initial state at \f$ t = 0 \f$);
  *
  * - move : the tag of the move that has been taken, -1 for a start-up;
  *
  * - win_up, win_down : the window of that move;
  *
  * - pred : for a start-up at \f$ t > 0 \f$, the instant of that
  *   shut-down, -1 if the off-state comes from the initial off trail, so
  *   that the ready values of \f$ t - 1 \f$ need not be kept [see
  *   c_off_ready]. */

 struct OnLink {
  Index lab;
  Index back;
  Index off;
  int move;
  double win_up;
  double win_down;
  int pred = -1;
 };

 static constexpr Index BAD = Index( -1 );

/*--------------------------------------------------------------------------*/
/*----------------------- PROTECTED METHODS --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// read all the parameters from the ThermalUnitBlock
 void load_parameters( void ) override;

 /// drops the stages that the change \p what invalidates
 void invalidate( change_kind what ) override;

 /// whether the domination trims the domains [see intTrimDomination]
 bool trim_domination( void ) const override { return( f_trim_dom ); }

/*--------------------------------------------------------------------------*/

 /// run the forward recursion (1)-(5) of the file comment
 void run_DP( void );

 /// recover the optimal schedule by walking the recursion backwards, or
 /// that of the on-state \p term at the last instant (of the ending off if
 /// off_term()) [see new_var_solution()]
 void build_solution( std::size_t term = std::size_t( -1 ) );

/*--------------------------------------------------------------------------*/
/*----------------------- THE BOUND OF THE COMPLETION ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name The bound of the completion
 *
 * The labels of the states and the moves out of them [see
 * ThermalUnitDPSolverBase] are those of every DP of a ThermalUnitBlock; the
 * methods below are those that the bounding of this DP adds to them.
 *  @{ */

 /// prepares the bound of completion_bound(), in the course of a run
 /** Called by run_DP(), at most once per run, at the first instant at which
  * more than completion_bound_after() on-states are bounded, with, for each
  * instant, the reward of the reserves on the whole band (empty if none is
  * rewarded) and the constant that being on adds for the reactive power.
  * The default computes the values \f$ R_k \f$, \f$ O_k \f$ and the prefix
  * sums of \f$ \underline{c}^{on}_s \f$ of the file comment, in
  * \f$ O( T ) \f$. */
 virtual void prepare_completion_bound( const std::vector< PQFun > & disc ,
                                        const std::vector< double > & qd );

 /// whether the schedules through an on-state may cost at most \p lev
 /** Returns false if a lower bound on the cost of any schedule that goes
  * through the on-state at \p t with run-length \p tau, label \p lab,
  * value function \p F and minimum \p m, its completion included, is
  * larger than \p lev; the bounding then removes the state, on top of the
  * bound \f$ L_t \f$ of the file comment. The default is the test of
  * \f$ \min_p F( p ) + L_t( \tau ) \f$ of the file comment. */
 virtual bool completion_bound( Index t , Index tau , Index lab ,
                                const PQFun & F , const OnSlot & m ,
                                double lev ) const;

 /// the number of on-states above which the bound is prepared
 /** The bound of completion_bound() is prepared [see
  * prepare_completion_bound()] and used from the first instant of a run at
  * which more than this number of on-states are bounded. The default is
  * intCBMinStates (0 unless set, for a bound that costs \f$ O( T ) \f$ to
  * prepare, uses it from the first instant with an on-state). */
 virtual std::size_t completion_bound_after( void ) const {
  return( std::size_t( std::max( f_cb_min , 0 ) ) );
  }


/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED FIELDS OF THE CLASS -----------------------*/
/*--------------------------------------------------------------------------*/

 // NOTE: the data loaded from the ThermalUnitBlock (power/ramp/cost bounds,
 // reactive box, spinning-reserve factors and prices, design and fixing
 // data), the PieceQuad / PQFun value-function type and all its operations,
 // the whole reserve model (reserve_alloc / build_reserve_discount /
 // sliding_min_corr / reserve_corr_argmin / ...) and the PQ storage pool
 // live in the base class ThermalUnitDPSolverBase and are inherited.

 // ---- DP state ------------------------------------------------------- //

 char stage;                  ///< computation stage (see stage_value)
 bool f_solved;               ///< true iff f_best_cost encodes a feasible
                              ///< schedule (finite cost); set by run_DP()
 double f_best_cost;          ///< optimal objective value after run_DP()
 DPStats f_stats;             ///< the counters of the last run_DP()

 // -- ON-side value functions ------------------------------------------ //

 /// the on-states that survive at each instant
 /** f_F[ t ], f_tau[ t ], f_on[ t ] and f_link[ t ] have the same length:
  * f_F[ t ][ i ] is the value function of the on-state at t with run-length
  * f_tau[ t ][ i ] and label f_link[ t ][ i ].lab. Only the states that are
  * reachable and that the pruning keeps are stored, and f_F[ t ] is empty
  * once its functions have been released [see f_dom]. */
 std::vector< std::vector< PQFun > > f_F;
 std::vector< std::vector< Index > > f_tau;

 /// the minimum of each on-state, parallel to f_F[ t ]
 std::vector< std::vector< OnSlot > > f_on;

 /// the label and the predecessor of each on-state, parallel to f_F[ t ]
 std::vector< std::vector< OnLink > > f_link;

 /// what the backward pass reads of f_F[ t ] when it is released
 /** When no reserve is rewarded at t + 1, the backward pass only reads the
  * domain and the first minimiser of each function of f_F[ t ]
  * [see reserve_corr_argmin()]: run_DP() keeps them in f_dom[ t ], parallel
  * to f_tau[ t ], and gives the storage of f_F[ t ] back to the pool as soon
  * as the instant t + 1 is done, f_F[ t ] being then empty. Otherwise
  * f_dom[ t ] is empty. */
 std::vector< std::vector< DomArgmin > > f_dom;

 // -- allocation pooling for run_DP() ---------------------------------- //
 // The per-step build buffers m_new_*, whose capacity is kept from an
 // instant to the next and from a run to the next, as that of the lists
 // f_F[t] / f_tau[t] / f_on[t] / f_link[t] the states kept are moved to;
 // the PQFun storage pool and the buffers of sliding_min() are those of
 // f_scratch of the base class.
 std::vector< PQFun >  m_new_F;
 std::vector< Index >  m_new_tau;
 std::vector< OnSlot > m_new_on;
 std::vector< OnLink > m_new_link;
 std::vector< OnMove > m_moves;

 /// the schedule of the last run, its commitment and the tags of its moves,
 /// and whether it is still feasible: only the costs have changed since
 std::vector< double > f_prev_P;
 std::vector< bool >   f_prev_U;
 std::vector< int >    f_prev_move;
 bool                  f_prev_ok{ false };
 std::vector< PQFun >  m_stepF;  ///< the value functions of move_steps()

 int f_wctg_mode{ 1 };  ///< intWCtg
 int f_wctg_min{ 4 };   ///< intWCtgMinStates
 int f_cb_min{ 0 };     ///< intCBMinStates
 bool f_bound_prune{ true };  ///< intBoundPrune
 bool f_trim_dom{ false };    ///< intTrimDomination
 bool f_dom_young{ true };    ///< intDomination
 bool f_dom_pieces{ false };  ///< intDomPieces
 bool f_use_cut{ false };     ///< intUseCutOff
 bool f_use_est{ false };     ///< intUseEstimate
 int f_wctg_intervals{ -1 };  ///< intWCtgIntervals
 int f_bound_lag{ 0 };        ///< intBoundLag
 int f_lag_steps{ 10 };       ///< intBoundLagSteps
 bool f_cb_roles{ false };    ///< intCBRoles

 /// the multipliers of intBoundLag, kept from one run to the next, and
 /// the quadratic term they were made with (empty if none)
 LagMu f_mu;
 std::vector< double > f_mu_quad;
 /// the bounds \f$ B^\mu_t \f$ and \f$ B^0_t \f$ of this run [see
 /// intBoundLag and intCBRoles], empty if not made, with their tolerance
 LagCtg f_lag_ctg , f_lag_ctg0;
 std::vector< double > f_lag_lin;
 double f_lag_tol{ 0 } , f_lag_tol0{ 0 };

 /// the multipliers of intBoundLag, by their ascent from f_mu, and the
 /// bounds of intBoundLag and intCBRoles that this run uses, with the
 /// sigma of the tolerance of the bounding [see run_DP()]
 void prepare_lag_bound( double sigma );

 /// whether the bounds of intBoundLag and intCBRoles remove the on-state
 /// at \p t with run-length \p tau, value function \p F and minimum
 /// \p m, at the level \p lev
 bool lag_bound( Index t , Index tau , const PQFun & F , const OnSlot & m ,
                 double lev ) const;

 /// the seconds that the bounds of the last run took, of which those of the
 /// building of the cost-to-go and of the ascent of intBoundLag, measured
 /// only with a log
 double f_bnd_time{ 0 } , f_bnd_wtime{ 0 } , f_bnd_ltime{ 0 };
 /// the bound of the estimate on the run [see intUseEstimate], +INF if none
 double f_est_lvl{ Inf< double >() };
 /// the run has left no schedule within the bound of the estimate
 bool f_est_failed{ false };
 /// the run has replaced value functions by majorants [see intDomPieces]
 bool f_majorized{ false };
 /// the value of the dynamic program with the majorants less that of the
 /// schedule priced again [see get_lb()]
 double f_maj_gain{ 0 };
 /// the run has stopped at dblUpCutOff [see intUseCutOff]
 bool f_cut_off{ false };
 int f_max_sol{ 1 };          ///< intMaxSol [see new_var_solution()]
 int f_alt_sols{ 1 };         ///< the schedules given out of the run
 double f_alt_val{ 0 };       ///< the value of the last of them
 /// the final states of the other schedules, in the order they are given
 /// (the ending off as off_term()), and the next one
 std::vector< std::size_t > v_alt;
 std::size_t f_alt_next{ 0 };
 static constexpr std::size_t off_term( void ) {
  return( std::size_t( -2 ) );
  }

 /// the labels a restart may land in, with their ranges [see start_labels()]
 mutable std::vector< std::pair< Index , std::pair< double , double > > >
  m_start_labs;
 /// scratch of the domination [see prune_states()]
 PruneScratch m_prune;
 /// whether each on-state of an instant keeps the order of its predecessor
 /// with respect to the others that do [see run_DP()]
 std::vector< char > m_carried;
 /// whether each on-state of the instant being pruned, and of the one
 /// before it, has been trimmed by the domination [see run_DP()]
 std::vector< char > m_shrunk , m_shrunk_prev;
 /// whether a label dominates another one, by their codes, for all the runs
 /// until the parameters are loaded again [see label_dom_cache()]
 LabelDomCache m_ldom_g;

 /// the schedule whose cost is the incumbent \f$ U \f$ of the bounding:
 /// the one of the last run (ePrevious), the off-trail of the instant t
 /// continued off (eOff), the state i of t that holds its output p to the
 /// end (eHold), or that of rollout() (eRollout); used is true if the run
 /// has ended above it, which only the rounding can do, so that it is the
 /// schedule the Solver returns
 struct Incumbent {
  enum Kind { eNone , ePrevious , eOff , eHold , eRollout };
  Kind kind = eNone;
  Index t = 0;
  std::size_t i = 0;
  double p = 0;
  bool used = false;
  };
 Incumbent f_inc;  ///< the incumbent of the last run [see run_DP()]

 /// the schedule of rollout(), the incumbent eRollout, with the label and
 /// the tag of the move of each on instant
 std::vector< double > f_roll_P;
 std::vector< bool > f_roll_U;
 std::vector< Index > f_roll_L;
 std::vector< int > f_roll_M;

 /// a schedule from 0 by the cost-to-go of build_ramp_ctg()
 /** Walks forward from the initial state through the moves, the
  * shut-downs and the restarts of the labels [see on_moves(),
  * shut_label(), start_labels()]: at each instant the unit is on if the
  * least cost of the instant, the move included, plus the cost-to-go of
  * the state it lands in (that of its label if f_lwctg has it,
  * \f$ W^{on}_t \f$ otherwise), over the window of the move (of the
  * start-up limit and the range of the label after a start-up, which pays
  * its cost and tier), is not larger than the cost-to-go of being off at
  * the end of the minimum down time, plus the shut-down cost, and at the
  * output and with the move that attain it; the minimum up and down times,
  * the shut-down limit and the fixings are kept. Writes the output, the
  * commitment, the label and the tag of the move of each instant in
  * \p rP, \p rU, \p rL and \p rM and returns true if it reaches the end
  * of the horizon: the schedule is then feasible, and run_DP() prices it
  * exactly, as it does the previous one. */
 bool rollout( std::vector< double > & rP , std::vector< bool > & rU ,
               std::vector< Index > & rL , std::vector< int > & rM ) const;

 /// f_lbsuf[ t ] is a lower bound on the cost of the instants after t of
 /// any schedule, f_hold[ t ] the quadratic cost of holding an output over
 /// them, with the range of the outputs where it is allowed [see run_DP()]
 std::vector< double > f_lbsuf;
 std::vector< PieceQuad > f_hold;

 /// the bound of completion_bound() [see prepare_completion_bound()]:
 /// f_ctg_ps[ s ] is the sum of \f$ \underline{c}^{on}_r \f$ over the
 /// instants r < s that can be on, f_ctg_blk[ s ] the first instant
 /// \f$ \geq s \f$ that cannot (T if none), f_ctg_R[ k ] is \f$ R_k \f$,
 /// and f_ctg_eps the bound on the rounding of the sums
 std::vector< double > f_ctg_ps;
 std::vector< Index > f_ctg_blk;
 std::vector< double > f_ctg_R;
 double f_ctg_eps{ 0 };

 // -- OFF-side values -------------------------------------------------- //
 // the arrays indexed by time and off label are flat, entry t * E + e with
 // E = off_labels(), so that a unit with a single label keeps one value per
 // time instant; those of the ready values also by the off layer l, entry
 // l * E + e of the slice of t with Lr the size of su_layer_cost (1 without
 // start-up tiers)

 /// c_off_ready[ ( t mod 2 ) Lr E + l E + e ] is \f$ c^{rdy}_t( o , l )
 /// \f$, o = e, of the file comment: the slices of the last two instants
 /// only, the backward pass reading the shut-down of a restart from its
 /// link [see OnLink]
 std::vector< double > c_off_ready;

 /// c_off_any[ t ] is \f$ c^{any}_t \f$ of the file comment
 std::vector< double > c_off_any;

 /// v_shutdown[ h * E + e ] is \f$ \phi^{sd}_h( o ) \f$, o = e, of the file
 /// comment, defined for h < time_horizon - 1
 std::vector< double > v_shutdown;

 /// the run-length, the power and the link of the on-state at h that
 /// attains v_shutdown[ h * E + e ], for the backward pass; the link is that
 /// of the closing on-state at h, which is not in f_F[ h ] when (1) has been
 /// recomputed at h under the shut-down cap
 std::vector< Index  > v_shutdown_tau;
 std::vector< double > v_shutdown_p;
 std::vector< OnLink > v_shutdown_link;

 /// the instant h of the shut-down that each entry of c_off_ready comes
 /// from through the second set of (4), -1 if it is +INF or it comes from
 /// the initial off-trail, and the off-label of that shut-down
 std::vector< int > f_ready_pred;
 std::vector< Index > f_ready_lab;

 /// the same as f_ready_pred and f_ready_lab, for c_off_any[ t ]
 std::vector< int > f_any_pred;
 std::vector< Index > f_any_lab;


 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

};  // end( class( ThermalUnitExtDPSolver ) )

};  // end( namespace SMSpp_di_unipi_it )

#endif  /* ThermalUnitExtDPSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------- End File ThermalUnitExtDPSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
