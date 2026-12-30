# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `ThermalUnitDPSolver::intSweepDom` (0 by default): with `intBoundPrune`
  1 or 2, on a unit with no labels and with one node expanded at a time,
  the sweep of an on node stops at an instant where the state of another
  sweep of the same search, label included, is below its own on its
  whole domain by more than the rounding of the search, the shut-downs
  that follow being allowed to both; the states are taken only before the
  first instant fixed off, the arcs that the domination leaves unknown
  are not taken as infeasible by `intReuse`, and a sweep stopped is made
  again when its label decreases. With `dblDomEps` 0 the value and the
  schedule are those of the search without it, otherwise `get_lb()`
  subtracts the error; the line of the log ends with the sweeps stopped

- `ThermalUnitExtDPSolver::intWCtgIntervals` (-1 by default, the fixed
  tent of the cost-to-go W of today): the intervals of the band of the
  reserves in W and in the W per label, with the values of
  `ThermalUnitDPSolver::intWCtgIntervals` (K > 0 K intervals, 0 floor(T/8)
  of them from T = 128 on and the tent below, a value below -1 no W, as
  `intWCtg` 0); the value does not change

- `ThermalUnitExtDPSolver::intBoundLag` (0 by default) and
  `intBoundLagSteps` (10 by default): with `intBoundPrune` 1, on a unit
  whose states carry no labels, bit 0 or bit 2 also removes a state by the
  Lagrangian bound of its completion, the multipliers of the rows of the
  band and of the ramps after the state in the cost: the least of the run
  that goes on, the minima by role of `LagMin` with the term of the next
  row in the output of the state, and of its shut-down, with the tolerance
  3 eta_mu (T + 1) plus the rounding of the bound of the run-length. Bit 1,
  the W with the multipliers of `ThermalUnitDPSolver`, is ignored. The
  multipliers are kept from one run to the next until the data are loaded
  again, the initial state or the fixings change, or the horizon or the
  quadratic term change, and moved by `intBoundLagSteps` steps of AdaGrad
  on the root of the relaxation per run; the value does not change

- `ThermalUnitExtDPSolver::intCBRoles` (0 by default): with
  `intBoundPrune` 1, on a unit whose states carry no labels, a state is
  also removed by the bound of `intBoundLag` at multipliers 0, which is
  not smaller than that of `completion_bound()`, each instant costing the
  least cost of its role in the run; the value does not change

- the line of the log of `ThermalUnitExtDPSolver` gives, with
  `intBoundPrune` 1, the seconds of the bounding of the states (`bounds
  time`), of the building of the cost-to-go (`bounds W time`) and, with
  `intBoundLag`, of the ascent of the multipliers (`bounds LAG time`), as
  that of `ThermalUnitDPSolver` does

- `ThermalUnitDPSolverBase::lag_adagrad()`, the projected supergradient
  ascent of AdaGrad of a bound made of the minima of `LagMin`, with the
  value and the on-runs of a schedule that attains it given by an oracle
  of the Solver (`LagOracle`, `LagRun`), and `lag_ctg()` with
  `lag_continue()`, the cost-to-go of the commitment in which an instant
  on costs the minimum of its role (`LagCtg`)

- `"UCBlock::get_replicate_feasibility_cut"` of the methods factory: the
  coefficient of the copies of a unit in a feasibility cut

- `ThermalUnitDPSolver::get_var_solution()` also writes the reduced cost
  rc_t = p^1_t - p^0_t of each commitment u_t free in the Block, p^s_t
  being by how much the optimal value of the problem of the last
  `compute()` gets worse with u_t fixed to s, as the dual -rc_t of the
  ZOConstraint "Commitment_bound_Thermal", if the BlockConfig of the unit
  asks for them (`static_constraints` 1), out of one backward pass on the
  arcs and a sweep of O(T^2), with no economic dispatch: |rc_t| is always
  a lower bound on the penalty of the single fixing, exact after a full
  pass (`intBoundPrune` 0), and 0 where nothing is known (a cutoff, labels,
  a lazy path) and for a u_t fixed in the Block; a value that the rules
  exclude gets +INF. After a search by bounds an arc not priced, or whose
  sweep the domination of `intSweepDom` has stopped before its end, takes the
  largest of the bound of its run, its bound of `intBoundLag` and
  h( v ) - h( w ) of the search. The design variable enters as the choice
  between the unit built and not built
  (`ThermalUnitDPSolverBase::unit_penalties()`); every
  `ThermalUnitDPSolverBase` writes 0 there, and `ConversionUnitDPSolver`
  writes those of its inner `ThermalUnitDPSolver` in the BoxConstraint
  "Commitment_Bound_Conversion" of a unit of one module with no design and
  no run of one instant left to the branching, all through
  `ThermalUnitDPSolverBase::write_reduced_cost()`, the one place where
  they are stored

- `ThermalUnitDPSolver` may start its search by bounds (`intBoundPrune`
  1 or 2) with an upper bound on the cost of the optimal path, the least
  of those that three new parameters, all 0 by default, ask for:
  `intUseCutOff`, `dblUpCutOff`, after which a search that finds no
  schedule within it stops with `kCutOff` as in `ThermalUnitExtDPSolver`;
  `intUseEstimate`, the upper end of the estimate of
  `set_value_estimate()` made weaker by the accuracy of the Solver as in
  `MILPSolver`, the search being made again without it if it finds no
  schedule within it; `intIncumbent` (bit 0), the cost at the current
  data of the schedule of the last call, kept until the graph is made
  again. Out of the cutoff, the value and the schedule are those of the
  search without them; the line of the log, when one of them is on, ends
  with the estimate, the bound taken, where it comes from and the searches
  made again

- `ThermalUnitDPSolver::intReuse` (0 by default): with `intBoundPrune`
  1 or 2, on a unit with no labels and no design variable, the costs of
  the power of the arcs of the on nodes that the last K runs have found
  exactly are kept with their prices, until the graph is made again or the
  quadratic term changes, and the bound of each arc is also the cost kept,
  or where it is not known h( v ) - h( w ) of the search of that run less
  the fixed part of the arc, plus the least change of the cost of its power since then over the box
  of the output of each instant (`ThermalUnitDPSolverBase::Drift`,
  `drift_build()`, `drift_run()`), lowered by the rounding; bit 1 of
  `intIncumbent` bounds the search by the best path on the costs kept,
  raised by the largest change. The value and the schedule are those
  without them (the search of `strAStarScheme` keeps the scale M of the
  bounds without them, so that the ties within the rounding go the same
  way); the line of the log, when it is nonzero, ends with the
  drift, the arcs kept exactly and the time of the costs kept

- `ThermalUnitDPSolver::intWCtgIntervals` (0 by default): the number of
  the intervals of the band of the reserves in the cost-to-go W of the
  search by bounds, which was fixed at floor(T/8) from T = 128 on and none
  (the fixed tent) below, the rule that 0 keeps; K > 0 asks for K
  intervals at every horizon, -1 for the fixed tent at every horizon and a
  value below -1 for no W at all, h being then the shortest path with the
  bounds of the arcs alone and no economic dispatch being stopped by W (nor
  by the W of bit 1 of `intBoundLag`, which is built only with W). The
  value and the schedule are those of `intBoundPrune` 0 whatever it is,
  and it is not used with `intBoundPrune` 0; the line of the log of a
  search by bounds gives the seconds of the building of W apart
  (`bounds W time`)

- `ThermalUnitDPSolver::intBoundLag` (0 by default) and
  `intBoundLagSteps` (10 by default): with `intBoundPrune` 1 or 2, the
  multipliers mu >= 0 of the rows r_t + p_t - p_{t-1} <= Delta^+_t and
  r_t - p_t + p_{t-1} <= Delta^-_t of the instants inside an on-run, one
  pair per instant shared by all the arcs, kept from one run to the next
  until the graph is made again or the quadratic term changes and moved in
  each run by `intBoundLagSteps` steps of the supergradient ascent of
  AdaGrad on the bound of s. Bit 0 raises the bound of each arc of an on
  node to the Lagrangian bound of its run, a sum of minima by instant
  (`ThermalUnitDPSolverBase::LagMu`, `LagMin`, `lag_minima()`,
  `lag_run()`); bit 1 also folds into h, and stops the economic dispatches
  by, the cost-to-go W of `build_ramp_ctg()` with the same multipliers;
  bit 2 stops the economic dispatches by the Lagrangian bound of the
  continuation of the run. The value and the schedule are those of
  `intBoundPrune` 0 whatever they are, and the line of the log gives the
  seconds of the ascent (`bounds LAG time`); `least_on_cost()`,
  `build_reserve_discount()`, `reserve_alloc()` and `reserve_alloc_band()`
  take the shifts of the multipliers, with defaults that leave them as
  they were

- `ThermalUnitExtDPSolver::intUseEstimate` (0 by default): with
  `intBoundPrune`, the upper end of the estimate bounds the states as
  `dblUpCutOff` does with `intUseCutOff`, and the run is made again
  without it if it leaves no schedule within it; the line of the log then
  ends with the estimate and the runs made again

- `ThermalUnitDPSolverBase` keeps the upper end of the estimate of
  `set_value_estimate()` for the next `compute()`, gives it, less the
  value of the reactive power and made weaker by the accuracy, as
  `estimate_level()`, and counts the calls it has limited and those made
  again without it (`get_num_estimate_limits()`,
  `get_num_estimate_retries()`)

- `ThermalUnitDPSolver::get_elapsed_calls()`, the number of calls to
  `compute()`, which each line of the log now carries (`call`), so that
  the lines can be matched with the caller, e.g., with the iteration of a
  Lagrangian dual that solves a unit twice in one iteration; the line of a
  search by bounds (`intBoundPrune` 1 or 2) also gives the seconds that
  the bounds took (`bounds time`), measured only when there is a log. The
  protected `backward_pass()` makes one pass backward on the arcs of the
  graph of a full pass, the one of the pool of `new_var_solution()`, for a
  derived class that times it against a solve

- `ConversionUnitDPSolver` and `ConversionUnitExtDPSolver`, exact dynamic
  programs for a `ConversionUnitBlock` with no continuous design whose
  ramps cannot bind: the cost of an instant at each position in a run (inside it, at
  its start-up, last before its shut-down, alone) is the minimum of the
  current prices over the vertices of the region of the instant, read off
  the rows of the unit and enumerated once, and the commitment is solved by
  `ThermalUnitDPSolver` or `ThermalUnitExtDPSolver` on a `ThermalUnitBlock`
  of unit power whose costs carry those values, with all their parameters;
  modules with no start-up or shut-down limit are split into those on and
  those off before the horizon, and a binary or integer design is chosen
  among the ends of its range. With a minimum up time of 1, a run of one
  instant that costs more than the `ThermalUnitBlock` can say is handled by
  a best-first branching on the commitment around it. `intMaxVertices`
  (1000) bounds the vertices of a region. A ramp row is dropped if no
  vertex of the regions of two consecutive instants can violate it at any
  transition of one module (on at both, a start-up, a shut-down, off at
  both), which is exact, e.g., for the ramps of the whole range of the
  power or those written with only start-up or shut-down limits; a ramp
  that can bind, a continuous design, a quadratic cost with several
  generators, modules or reserves, and modules with start-up or shut-down
  limits are refused with `std::logic_error`.
  The `ThermalUnitBlock` is read from a netCDF classic dataset in memory,
  which needs no HDF5. The unit test compares them, with each
  search and pool of `CUDPBSCfg.txt`, with a `:MILPSolver` on random units,
  before and after changes of the costs and of the fixings, with random
  ramps that cannot bind (accepted) and that can (refused);
  `data/gen_conversion.py` also writes `chp_3n_3g_1cl_ramp1`, the CHP with
  the ramps of PyPSA-Eur (one `p_nom` per hour, the start-up and the
  shut-down at the minimum power), which the dynamic programs take.

- `BatteryUnitDPSolver`, the dynamic programming Solver of a
  `BatteryUnitBlock` without the binary variables of the charge: the
  optimal cost to reach the level v_t is convex piecewise linear, the
  infimal convolution of the cost of an instant with the one of the
  previous instant scaled by the standing loss, and the recursion is exact,
  with the reserves, the converter, the reference schedule and prices on
  any `Variable` of the unit, as the ones of a `LagBFunction`. The cyclic
  level is solved by maximizing the concave dual of the row that closes
  the cycle by intersection of tangents. The changes of the coefficients of
  the `Objective` resume the recursion at the first instant whose price
  changed. A unit with ramps, a design variable or the binary variables of
  the charge is refused with `std::logic_error`.
- `test/BUDPBSCfg.txt`, and the unit test compares `BatteryUnitDPSolver`
  with the `:MILPSolver` on random units, cyclic ones and repricings
  included, and checks the refusals.

- `ThermalUnitBlock::form_bits()`, the bits of the formulation int that the
  class reads, extended by `NuclearUnitBlock`: a formulation int that is
  negative or has another bit is refused with `std::invalid_argument`
  before anything is generated, where its bits were ignored.
- `NuclearRules::len_binds_for()`, whether L^M may bind with a given
  initial output, without changing the rules.
- The unit test checks the refusal of a formulation int with unknown
  bits, and the dynamic programs of a nuclear and of a thermal unit turned
  on before the horizon by `set_init_updown_time()`, which the
  `ThermalUnitBlock` takes before its `Variable` are generated and refuses
  after, against values computed by hand.
- The unit test checks that an availability that brings the maximum power
  of a `NuclearUnitBlock` below its start-up or shut-down limit is refused,
  when the unit is read and by `set_availability()`, so that the maximum
  power cuts none of the limits in the rows of the reach.
- The unit test has in the chain of the relaxations the SD formulation
  with F2 (`NUBCfg-SD-F2.txt`), and checks that its copies of `RunRules`
  tighten it, as for the other bases.
- `dblDomEps` of `ThermalUnitDPSolverBase`, hence of
  `ThermalUnitExtDPSolver`, `ThermalUnitDPSolver` and of the nuclear ones,
  0 by default: with epsilon > 0 the domination of the on-states also
  removes a state when another one is not larger than it plus
  epsilon / T, the state that removes it being then removed only exactly,
  so that the schedule costs at most the optimum plus epsilon; `get_lb()`
  is its value less, for each instant at which a state has been so removed
  (counted in `DPStats::slack` and `slack_inst` of
  `ThermalUnitExtDPSolver`; in `ThermalUnitDPSolver` by its economic
  dispatches with labels), the largest excess over it of the state that
  removed one there, at most epsilon / T (`DPStats::slack_cost`, computed
  by `ThermalUnitDPSolverBase::max_excess()`), and `get_ub()` its value; a
  change of its value asks for the run again.
- `dblDomAcc` of `ThermalUnitDPSolverBase`, 0 by default: theta > 0 makes
  the error of the domination the larger of `dblDomEps` and theta times
  the accuracy asked, the larger of `dblAbsAcc` and of `dblRelAcc` times
  the value of the last schedule (at least 1), which a `LagBFunction`
  passes on from the Solver of its dual: either accuracy is enough, as in
  the `:MILPSolver` and in `BranchAndXSolver`.
- `intDomPieces` of `ThermalUnitExtDPSolver`, 0 by default: with 1, at an
  instant at which no state has been removed within the error sigma, each
  value function of three pieces or more is replaced by its convex
  majorant within sigma made of the chords of the longest runs of pieces
  that stay within sigma of it (`ThermalUnitDPSolverBase::chord_majorant()`),
  the instant counting as one with a removal of sigma, and the schedule is
  priced again, `get_lb()` starting from the value of the dynamic program;
  `DPStats::cut_pieces` counts the pieces removed.
- `intUseCutOff` of `ThermalUnitExtDPSolver`, 0 by default: with 1 a
  finite `dblUpCutOff` bounds the states as an incumbent of that value
  would, and a run that finds no schedule as good returns `kCutOff`, with
  `get_lb()` the cutoff (less the error of `dblDomEps`).
- `DPStats::bounded_at`, the states removed by the bounding instant by
  instant.
- `ThermalUnitExtDPSolver::new_var_solution()`, with `intMaxSol`: up to
  `intMaxSol - 1` schedules besides the optimal one, the backtracks of the
  other on-states at the last instant by their least value and of the
  ending off, each feasible and valued by `get_var_value()`, as a
  `LagBFunction` asks for further linearizations; none when the schedule
  returned is an incumbent.
- `ThermalUnitBlock::FormBits` and `NuclearUnitBlock::NuclearFormBits`, the
  bits of the formulation int that each class reads, which a
  `static_assert` keeps apart.
- The unit test checks the relaxations of F5 and F6 against that of F2 on
  a unit on which L^M cannot bind, and the chain of the relaxations also
  on 40 such units, whether L^M binds after `set_initial_power()`, an
  interval of `dblDomEps` narrower than sigma times its instants, and the
  schedules of `new_var_solution()` (`TUEDPCfg-sols.txt`).
- The unit test fails, rather than passing with the comparisons skipped,
  where a `Solver` it compares with is not in the build and the option
  `--require-milp` is given, which ctest passes when MILPSolver is built
  with Gurobi; it prints the number of comparisons skipped otherwise. It
  draws on half of the random units the data of the rules by instant,
  solves the options `intWCtg` 2 and 0, `TUEDPCfg-vanilla.txt` and
  `intTrimDomination` 1 with `intCBMinStates` 3 among the dynamic programs
  of every comparison, checks each change of data after the generation one
  at a time on data where it moves the optimum, and compares 3bin and T
  with the matching variables and with `SUTypes` with the dynamic programs
  on units with a first delay of the tiers below the minimum down time;
  `gen_startup_tiers.py` also writes such units (`96below`).
- The bit `F1Strong` (bit 25) of the formulation of `NuclearUnitBlock`,
  off by default: F1 writes the stability after a start-up by the turn-on
  row (39) of each instant, which with (39') describes it exactly, in
  place of the rows of each start-up (T rows in place of up to
  T (tau^v - 1)), and the starts of the modulations of `TightRules` get
  s_t <= m_t and s_t <= 1 - m_{t-1}.
- `NuclearUnitBlockSolution` saves every `Variable` of the rules that it
  does not save by name (s^-_t, h_t, the bands, those of the formulations
  other than F1) under the bit 1 of the `Configuration` of the `Solution`,
  in the order of `NuclearUnitBlock::for_each_rule_variable()`, and
  `write()` writes them back where they are saved: a convex combination of
  `Solution`, as a `LagBFunction` makes, is then the combination of the
  points, which satisfies the rows and costs the combination of the costs.
- Without a previous schedule, the bounding of `ThermalUnitExtDPSolver`
  and `NuclearUnitExtDPSolver` also takes the cost of the schedule that a
  forward pass from the initial state builds, following at each instant
  the move, the shut-down or the restart, within the rules of the labels,
  of least cost plus the cost-to-go of `intWCtg`, which is then built from
  0; the values do not change.

- A nonzero cost of the downward steps, of the deep decreases or of the
  starts of the downward modulations of `NuclearUnitBlock` given by its
  setter before `generate_objective()` gives the cost, and so the term of
  the `Objective`, provided that its `Variable` exist or are not generated
  yet, as for the costs that the unit is loaded with.
- `ThermalUnitBlock::IntTol` (1e-5), the distance from 0 or 1 up to which
  `set_path_solution()` and `set_tier_solution()` take a commitment as
  integer, written once.

- The bits 2, 3 and 4 of the `Configuration` of the `Objective` of
  `NuclearUnitBlock` put the terms of the costs of the downward steps, of
  the deep decreases and of the starts of the downward modulations in it,
  with coefficient 0, also for a unit with no such cost, as the bits 0 and
  1 do for the reserves, so that a decomposition whose linking rows have
  these variables finds their coefficients there; the cost stays absent in
  the data, its getter and `serialize()` until a nonzero value, through the
  `Objective` or by its setter, gives it, and the dynamic programs, whose
  labels dominate each other differently with a cost of the starts of the
  downward modulations, load the rules again when it is given.
- `ThermalUnitBlock::get_number_tier_variables()` and `get_tier_variable()`
  give the `Variable` that pay the start-up tiers.

- `ThermalUnitBlock` has start-up costs that depend on how long the unit has
  been off: the optional start-up tiers of its netCDF group
  (`NumberStartUpTiers`, `StartUpTierDelay`, `StartUpTierCost`), increasing
  delays in instants and nondecreasing costs, a start-up after `d` instants
  off costing `StartUpCost` plus the cost of the tier of `d`, the off time
  before the horizon being that of `InitUpDownTime`; without them nothing
  changes. The costs of the tiers change by `set_startup_tier_costs()` and
  the `Modification` `ThermalUnitBlockMod::eSetSUTC`, or through the
  `Objective`, the delays are fixed once the unit is loaded. In the pt, DP,
  SU, SD and SUSD formulations the tier is paid on the arcs of the off runs,
  in 3bin and T by the matching variables of Knueven, Ostrowski and Watson
  (2020), or, with the bit `SUTypes` of the formulation, by the start-up
  type indicators of Morales-España, Latorre and Ramos (2013), both exact
  for nondecreasing costs; `start_up_tier_objective()` gives the `Variable`
  that pay them. `ThermalUnitDPSolver` prices each start-up by the duration
  of its off run, `ThermalUnitExtDPSolver` keeps the off states by duration
  from the minimum down time to the cold start, and their bounds take the
  least tier; so do the dynamic programs of `NuclearUnitBlock`.
- `json2nc4.jl` writes with `--su-tiers` the start-up cost as the start-up
  tiers of the technology of each unit, the hot and warm starts costing
  the fraction of the cold one, and beginning after the hours off, of the
  cycling costs of Kumar et al. (NREL, 2012), Table 1-1 (for a combined
  cycle 44% below 5 hours off, 70% below 40), and `nc4generator` those of
  the cooling and banking costs of the MOD files, which it refused; the script
  `data/gen_startup_tiers.py` gives the start-up tiers to single-unit
  instances.

- `HydroUnitBlock::get_flow_rate_value()` and `set_flow_rate_value()` read
  and write the flow of an arc whether its flow Variable is there or not.
- `NuclearUnitBlock` has two more operating rules and one more way of
  counting the deep decreases, all optional in its netCDF group: a cost of
  a downward modulation paid once, at its first step
  (`DownModulationStartCost`, changed by `set_down_modulation_start_costs()`
  and the `Modification` `NuclearUnitBlockMod::eSetModStartCost`); a limit
  on the start-ups of each week (`StartUpsPerWeek`, the weeks being of
  `WeekLength` instants, seven days by default); and the deep decreases
  counted once per downward modulation (`DeepDecreaseCount` 1, the default
  0 counting every instant). Both dynamic programming Solvers and every
  formulation of the rules have them: the labels of `NuclearRules` carry
  the counter of the week and whether a downward modulation has had its
  deep decrease, and the formulations have the weekly rows, the start of
  the downward modulations as a variable with its cost, and the rows of the
  deep decrease done in the modulation.
- `TUDPS_test` changes the costs of the operating rules of a nuclear unit
  with the bit 8 of `-k`.
- The generator of the nuclear instances has the technology `:Nuclear`,
  with the sizes, minimum powers and ramps of the French fleet, and the
  preset `--edf` of the operating rules given by EDF; the data (version
  2026-12-17) add to `1UC_Data/nuclear` the families e8 (cost of the
  downward modulations), e9 (start-ups per week) and x1 (the values of
  EDF), and the instances of `UC_singlebus-nuclear` are generated again
  with these values; the other files of 2026-12-15 are unchanged.

- `NuclearUnitBlock` has seven more formulations of its operating rules,
  selected by the code in bits 8-11 of the int `Configuration` that selects
  the formulation of the thermal part (`NuclearUnitBlock::RulesFormMsk`,
  256 k for the code k): the one by the
  indicators of the states of the modulations (F0), the
  modulation-commitment one with the exact move of the output (F2) and its
  variant with the ends projected out (F3a), the one by the runs of the
  modulations (F4), and the flows on the label graph of the dynamic program
  without (F5) and with (F6) the counters of the day and with the output
  restricted to a finite set (F7); for F0, F2, F3a, F4, F2A and JZ the bits
  `StartUpStabSingle` (4096), `DeepByF1Rows` (8192) and `ReachRows` (16384)
  select the stability
  after a start-up by single instants, the deep decreases by the rows of the
  default formulation and the rows of the reach of the output from a
  start-up and towards a shut-down; every formulation is written on top of
  any formulation of `ThermalUnitBlock` and is kept up to date by its
  setters, or refuses the change; the constants of the codes and of the
  bits are those of `NuclearUnitBlock`, and a code above 9, or a bit with a
  formulation it does not apply to (`TightRules` and `TightRamp` but with
  F1, for instance), makes `generate_abstract_variables()` throw
  `std::logic_error`

- `NuclearUnitBlock` has six more bits of the formulation of its
  operating rules: `RunReach` (32768), the caps of the output of every run
  of the pt, DP, SU, SD and SUSD formulations of the thermal part by what
  the rules let it reach from the start-up of the run and towards its
  shut-down, with any formulation of the rules; `RunRules` (65536), the
  rows of F2 written once more on the private outputs of the DP (each run),
  SU (the runs of each start-up), SD (the runs of each shut-down) and SUSD
  (both) formulations; `BandPersp` (131072), the perspective cuts of the
  quadratic cost written on the bands of the output, with the Perspective
  Cuts; `CoupledStab` (1048576, with F0, F2, F3a and F2A), the rows of the
  stability after a modulation coupled with the commitment of the previous
  instant and the shut-downs, and, if the stability is not longer than the
  minimum down time, with the start-ups; `CasePersp` (2097152, with the
  Perspective Cuts), the perspective cuts of the quadratic cost on the
  ranges of the output of the start-ups, of the deep decreases and of the
  large decreases that are not deep; and `ContStartEnd` (4194304, with F0,
  F2, F3a and F2A), the starts and the ends of the modulations continuous
  but at the horizon, since they are integer at every point with the steps
  integer (`NUBCfg-T-F2-CS.txt`, `NUBCfg-T-PC-F2-CP.txt`,
  `NUBCfg-T-F2-CB.txt` in the unit test)

- the formulation F3b of the operating rules of `NuclearUnitBlock`, the bit
  `BandConfig` (524288) of its formulation together with F2: the bands of
  the output by the binary configurations of the mode of each instant
  (stable, upward or downward step) and of the band of its output, and by
  the changes of band at the last steps, at the start-ups and at the
  shut-downs, which are continuous and integer at every integer point, in
  place of the rows that keep and move the band (`NUBCfg-T-F3b.txt` in the
  unit test)

- with F2, F3a, F3b and F2A the bit `TightCuts` of `NuclearUnitBlock` alone
  separates the rows of the stability and of the longest modulation rather
  than writing them, as lazy constraints, since they describe the schedules
  (`NUBCfg-T-F2-WC.txt` and `LPCmpBSCfg-nuc-cuts.txt` in the unit test)

- the unit test checks Theorem F8 on the small random units, the relaxation
  of F2 with the copies on the runs of the DP formulation being the minimum
  over all the commitments of that of F2 at a fixed commitment, measures the
  perspective cuts on the bands against the Perspective Cuts separated until
  none is violated (`LPRelaxBSCfg-cuts.txt`), and with the option `--stats`
  prints how often the relaxations differ, how much of the gap they close
  and the mean gap of each from the optimum; `--nuclear-forms` runs only
  the tests of the formulations of the rules

- `NuclearUnitBlock` has two more formulations of its operating rules,
  the codes 8 and 9 of its formulation: F2A (2048), F2 with the flow on the
  automaton of the
  modulations built on the labels of `NuclearRules`, whose counters of the
  day make the sequences of the steps by direction the convex hull of
  those with the daily limits at a fixed commitment, and JZ (2304), the
  formulation of Jenkins et al. (Applied Energy 222, 2018) by big-M rows,
  with the rules it does not express written by the rows of F0
  (`NUBCfg-T-F2A.txt`, `NUBCfg-T-JZ.txt` in the unit test)

- `NuclearRules.h`: the data of the operating rules, the labels of the
  states and the moves out of them, which the dynamic programs of
  `NuclearUnitRules` and the flows on the label graph share, filled by
  `NuclearUnitBlock::rules_of()` and completed by `finalize()`, which
  computes the sizes of the labels

- `NuclearUnitBlockSolution::set_deep_decrease()`, by which the Solution of
  a DP Solver of a `NuclearUnitBlock` carries the deep decreases of its
  schedule

- the unit test checks every formulation of the operating rules against
  `NuclearUnitExtDPSolver` (the edge cases of the rules and random data),
  the chain of their continuous relaxations, the convex hull of the move of
  F2 and the setters after the generation (`NUBCfg-T-F*.txt`,
  `NUBCfg-T-TR-TM.txt`), also with the bits `RunReach`, `RunRules` and
  `BandPersp` on the network formulations of the thermal part
  (`NUBCfg-<base>-F2*.txt`, `NUBCfg-pt-RC.txt`, `NUBCfg-T-PC-F2*.txt`)

- the data (version 2026-12-15) hold in `1UC_Data/edf` the test `Block`s
  of the nuclear unit of EDF, each unit alone as a `NuclearUnitBlock` whose
  `LinearTerm` carries the price signal on which EDF gives its expected
  output (`edf_<case>.nc4`, with `edf_mindown_p2.nc4` the unit of mindown on
  the prices of mindown2); the files of 2026-12-02b are unchanged

- `ThermalUnitDPSolver` gives, after the optimal schedule, a pool of at most
  `intMaxSol` schedules by `new_var_solution()`: for each arc of the graph,
  by increasing reduced cost (how much worse than the optimal schedule the
  best one through the arc is, from a backward pass on the graph), the best
  schedule through it if no schedule of the pool uses the arc already and
  its value is within `dblAAccSol` and `dblRAccSol` of the optimal one; a
  master problem built on the arcs, as the restricted DP formulation of
  `ThermalUnitBlock`, thus gets the arcs of the eps-optimal schedules. The
  pool is empty with `intBoundPrune` nonzero, with labels and with a design
  decision, and `intMaxSol` 1, the default, keeps the Solver as it was

- `ThermalUnitBlock` has the restricted DP formulation, the bit `DPRestr`
  (16777216, the first one above `SUTypes`) of the formulation int on top
  of the DP formulation (3), for a unit without start-up tiers (and a
  `NuclearUnitBlock` without `RunReach`, `RunRules`, `BandPersp` and
  `CasePersp`, whose rows of the runs need all the arcs): it
  begins with the arcs of the path of the minimum commitment and
  of that of the unit always on (and, if no run out of the source of these
  is feasible, of the path by the first one that is, so that it is feasible
  whenever the DP formulation is), as dynamic Variable with their powers and
  their rows of minimum and maximum power and of ramp in dynamic groups,
  and `generate_dynamic_variables()` adds those of the path of the current
  schedule (the `SimpleConfiguration< int >` 0, the only value so far),
  with the coefficients of the new arcs at the end of the static rows, so
  that a bundle that grows its easy components (`intDoEasy` 32) gets the
  DP formulation as the S2DW master; `get_Y_minus()`, `get_dp_y()`,
  `get_dp_ym()` and `is_dp_restricted()` give its arcs, and the unit test
  checks that with all the arcs the optimum and the continuous relaxation
  are those of the DP formulation; with PCuts the quadratic cost is
  charged on the z_t of the unit, as in the formulations by time, and each
  new arc brings its z^{hk}_t, its term in the row that sums them into z_t
  and its initial perspective cuts, so that the S2DW master of a unit with
  quadratic cost is exact once the master solves its continuous relaxation
  with the separation loop (`intRelaxIntVars` 2 of `MILPSolver`)

- `ThermalUnitExtDPSolver` (hence `NuclearUnitExtDPSolver`) has the int
  parameters `intWCtg` (the cost-to-go that bounds the states: 0 none, 1,
  the default, that of the relaxation with the ramps, 2 also the one per
  label of a unit whose states carry labels, which a nuclear unit used
  before and which costs it more than it saves), `intWCtgMinStates` (the
  on-states of an instant above which that cost-to-go is built, default
  4), `intCBMinStates` (those above which the bound of the completion is
  used, default 0) and `intTrimDomination` (1: the domination also trims
  the domains of the states of a thermal unit, as it does for a nuclear
  one; default 0), which change the work of a solve but not its value (up
  to the rounding, with `intTrimDomination`), the schedule being possibly
  another one of the same value; with a log, a solve writes the counters
  of its states on it; and `intBoundPrune` (0: no bound, the states being
  removed by the domination only; 1, the default, the bounds as they are)
  and `intDomination` (0: a state is dominated only by one past the minimum
  up time, as in Wuijts et al. (2021); 1, the default, also by one of an
  older run that has not reached it yet), which together give the
  run-length algorithm as it was published; the `TUDPBSCfg.txt` of the
  unit test has it as a 9th Solver, `TUEDPCfg-vanilla.txt`

- `ThermalUnitDPSolver` (hence `NuclearUnitDPSolver`) has the string
  parameter `strAStarScheme`, the best-first search of `intBoundPrune` 2:
  `astar` (A*), `batch` (the default, the batch A*, which expands 8 nodes
  at a time on the pool of threads of the Solver, with the same nodes and
  result whatever the threads), `hda` (the hash distributed A*), `farm`
  and `kbfs` (a master that hands the nodes to the other threads, the
  second by synchronous rounds); the threads are those of `intMaxThread`,
  and with one thread, or a time horizon below `intParMinN`, the search is
  A*; any other name makes `set_par()` throw `std::invalid_argument`

- `ThermalUnitDPSolverBase::build_ramp_ctg()` computes, for a unit whose
  states carry labels, the cost-to-go of its relaxation per instant and
  label, which keeps the moves, the windows, the ranges, the costs, the
  shut-downs, the idle instants and the restarts of the labels and drops
  only the minimum up and down times and the fixings; the bounds of
  `intBoundPrune` of `NuclearUnitDPSolver` and the bounding of the states of
  `NuclearUnitExtDPSolver` use it on top of the one without labels, and the
  thermal units are unchanged. On the 250 units of `nuclear/48` and
  `nuclear/96` the on nodes that `NuclearUnitDPSolver` expands with
  `intBoundPrune` 2 go from 72 to 41 and from 196 to 83 in the family e7,
  and the states that `NuclearUnitExtDPSolver` keeps drop by 7% to 60%,
  the values unchanged

- `NuclearUnitDPSolver`, the Solver of a `NuclearUnitBlock` by the dynamic
  programme of `ThermalUnitDPSolver` over the on-intervals, whose states
  carry the labels of the operating rules: the graph has one off node per
  instant and off label and one on node per instant, label and range of the
  start-up power that a start-up reaches, and the runs from an on node are
  priced by the labelled economic dispatch, which carries the on-states of
  the run with their labels and value functions; the economic dispatches
  of an on node are solved when the shortest path reaches it, those of the
  on nodes of an instant by the workers at once if there are more than
  one, with the same path as one worker. An on node
  is not expanded when another one of the same instant has a label at
  least as good, a range of the start-up power that contains its own and a
  label of the shortest path not larger, and the bounds of `intBoundPrune`
  hold under the rules, the arcs having the fixed costs and the least costs
  of the moves in their bound. Its value is that of `NuclearUnitExtDPSolver`;
  on the 200 units of `nuclear/48` the dominated nodes halve the on nodes
  expanded in the families with daily limits and bands, and the bounds
  leave 25 to 263 of them out of 769 to 5485

- `NuclearUnitRules< Algo >`, the rules of a `NuclearUnitBlock` as the
  labels, the moves and the fixings of the states of a dynamic programme of
  a thermal unit `Algo`, instantiated for `ThermalUnitDPSolver`
  (`NuclearUnitDPSolver`) and for `ThermalUnitExtDPSolver`
  (`NuclearUnitExtDPSolver`), and `ThermalUnitDPSolverBase::has_labels()`,
  which says whether the states of a unit carry labels

- the data (version 2026-12-02b) hold also the cases of Man0euVRE as
  `SDDPBlock`s of pypsa2smspp at the capacities of their two-stage optimum,
  with one stage and with 12 (`man0euvre_<case>_sddp1` and
  `man0euvre_<case>_sddp12`, each a directory with the `UCBlock`s of its
  stages), d12_s21 in `pypsa-data/man0euvre` and d12_s52 and d12_s105 in
  the archive `man0euvre`, and three scenarios of d12 as `UCBlock`s with
  the expansion in their units and lines (`man0euvre_d12_<scenario>_uc.nc`);
  the files of 2026-12-02 are unchanged

- the data (version 2026-12-02) hold the PyPSA-Eur network of the
  stochastic batteries of tests as scenario trees (`pypsa-data/mssb`), as
  `SDDPBlock`s of 1 and 4 stages at the capacities of its two-stage optimum
  (`pypsa-data/sddp`), and the case d12_s21 of Man0euVRE as a tree of 3
  outer realizations, with and without the `InvestmentBlock` outside it
  (`pypsa-data/man0euvre`); the archive `man0euvre` holds d12_s52 and
  d12_s105 as trees of 21 outer realizations, in the same two forms

- `ThermalUnitDPSolver` has the parameter `intBoundPrune` (default 0, the
  whole graph as before): with 1 the graph is searched in topological order
  as in a branch-and-bound, a node is not expanded, i.e., its economic
  dispatch is not solved, when its label plus the shortest distance to the
  destination with the economic dispatches replaced by the sums of the least
  per-instant costs exceeds the best schedule found so far, and the economic
  dispatch of an expanded node is stopped at the first instant after which
  no run can be useful; with 2 the nodes are expanded in the order of the
  same bound, i.e., A*. The optimal value and the schedule are those of 0.
  On the Lagrangian dual of the 24-hour UC instances of T-Ramp and HT-Ramp
  the instants that the economic dispatches go through are 4.2 (1) and 4.6
  (2) times fewer

- `ThermalUnitDPSolver` writes in its log, if it has one, the nodes that
  each solve expands and does not expand and the instants of its economic
  dispatches

- the balance rows of the networks in `UCBlock`: with the bit 0 of a
  `SimpleConfiguration< int >` as the static variables Configuration of
  `UCBlock`, each `NetworkBlock` is asked by
  `NetworkBlock::set_balance_in_father()` to leave to `UCBlock` the rows in
  which its node injections enter, and one whose formulation allows it
  (`DCNetworkBlock` in the KIRCHHOFF formulation, `OTSNetworkBlock`,
  `ACNetworkBlock`, for the active and the reactive power, `ECNetworkBlock`,
  and `DesignNetworkBlock` through its sub-networks) generates neither the
  node injections nor their bounds nor those rows; the rows (1) and (1') of
  `UCBlock` have, in place of the node injection, what
  `NetworkBlock::get_balance_constraint_coefficients()` says it stands for,
  the network calls `UCBlock` back when a demand changes, and
  `NetworkBlockSolution` reads the node injections from the other Variable;
  `NetworkBlockSolution::get_node_injection()` gives them; the unit test
  compares the value, the duals of the rows (1) and the node injections of
  a `UCBlock` with those of the full model, and checks the interface on an
  `ACNetworkBlock` and on an `ECNetworkBlock`

- `get_R3_Block( nullptr )` of `UCBlock`, of every `UnitBlock` and of every
  `NetworkBlock` gives the copy, the physical representation as it is now,
  through the netCDF group that `serialize()` writes in a file in memory
  (`UnitBlock::copy_R3_Block()`), in a new `Block` or in a `base` of the same
  class, and `map_back_solution()` and `map_forward_solution()` move the
  `Solution` between the two; any other `r3bc` is that of `Block`

- the type of each energy carrier c > 0 as the string "CarrierType" in its
  group "Carrier_c", which must agree with "CarrierName" if both are there,
  the names of the constants of `UnitBlock` ("kHeat", ...) standing for their
  values; "CarrierName" is optional, the carrier 0 being the electricity
  without it, and `serialize()` writes "CarrierType" in each group and
  "CarrierName" only for another name of the carrier 0

- the unit test checks that the nodes with no line of nonzero susceptance
  have no voltage angle, by the size of the group `voltage_angle` and of
  the reference angles

- the unit test checks that the cost of a line whose flow can be negative
  cannot become zero or nonzero once the variables of a `DCNetworkBlock` are
  generated, by both `set_network_cost()`, and that the auxiliary variable
  is that of the priced lines only

- the instances of the EDF case Man0euVRE in `data/nc4/pypsa-data/man0euvre`
  (data 2026-11-16), as the workflow of SPSUnipi/RESILIENT-instances hands
  them to SMS++: 16 regions, 2 days and 3 scenarios, written for the Benders
  decomposition of the TwoStageStochasticBlock and with the InvestmentBlock
  outside it

- the cases d12_s21, d12_s52 and d12_s105 of Man0euVRE (16 regions, 12 days
  of 24 hours, 21, 52 and 105 scenarios) as the same workflow writes them,
  d12_s21 among the others (data 2026-11-17) and the two largest ones in the
  archive `man0euvre` (`data/man0euvre`), which has a version of its own
  [`DATA_VERSION_<fmt>`] and is downloaded only by the tests that read it

### Changed

- `ThermalUnitExtDPSolver::intLastAlgParTUEDPS` comes after the four new
  parameters, `intWCtgIntervals`, `intBoundLag`, `intBoundLagSteps` and
  `intCBRoles`

- `ThermalUnitDPSolver::lag_ascent()` makes its ascent by
  `ThermalUnitDPSolverBase::lag_adagrad()`, with the shortest path of its
  graph as the oracle: the arithmetic, the multipliers and the counters
  are those of before

- `ThermalUnitDPSolver` computes the distances h( v ) of its search by
  bounds, and those of the ascent of `intBoundLag`, in O( T log T ) on a
  unit with no labels, by two segment trees on the instants
  (`ThermalUnitDPSolver::MinTree`, `dist_on()`, `dist_off()`), instead of
  the scan of the O( T^2 ) arcs: the bound of an arc of an on node is a
  term of its head minus one of its tail, the start-up of an arc of an off
  node with the last tier a term of its head alone, and the arcs whose
  term is within the bound on the rounding of the least one are those
  priced as in the scan, hence h is the same bit for bit; the bounds of
  `intReuse` and of bit 0 of `intBoundLag`, and the units with labels,
  still scan the arcs

- the recovery of the schedule of `ThermalUnitDPSolver` sweeps each on-run
  of the optimal path once rather than twice: after `EDSolver::set_last()`
  the sweep of `compute_costs()` keeps the value functions of its instants
  (the states with labels), which `compute_power_variables()` reads

- the greedy reserves of `reserve_alloc_band()` are those of the static
  `ThermalUnitDPSolverBase::greedy_reserves()`, with the costs given, which
  the drift of the prices also takes

- `schedule_cost()`, the cost of a schedule at the current data, is in
  `ThermalUnitDPSolverBase`, out of `ThermalUnitExtDPSolver`, so that both
  dynamic programs price the schedule of their last call

- the active lock on the queue of the `Modification` is taken by the
  `FlagLock` of SMS++, which does the same, rather than by a spin and a
  private guard (`ModUnlock`)

- The copies of the rules of the bit `RunRules` of `NuclearUnitBlock`
  also bound their output before and after the move by their cases, the
  rows (45) and (45') of F2 without the split of the deep decreases
  ("CopyBefore_Nuclear", "CopyAfter_Nuclear"), so that F8 is the convex
  hull of its theorem relative to F2 as it is written.
- The documentation of `ThermalUnitDPSolver` gives the bounding of its
  graph as that of a dynamic program of Morin and Marsten (1976).
- `NuclearUnitExtDPSolver` and `NuclearUnitDPSolver` tell whether L^M may
  bind after a change of InitialPower or of the initial state by
  `NuclearRules::len_binds_for()` on the data of the unit, instead of
  building all the rules again under the lock of the `Modification`s.
- `NuclearRules::power_before` is `init_output`, which is negative for a
  unit off before the horizon, unlike `NuclearUnitBlock::power_before()`.
- The documentation of `ThermalUnitBlock` and `NuclearUnitBlock` numbers
  the bits of the formulation int from 0, says which bits each class
  reads, and that F4 has the starts of the downward modulations whenever
  the deep decreases are counted once; that of `ThermalUnitExtDPSolver`
  gives the off layers of a unit off since at least L_S > T instants, and
  its comments the costs of the shut-down and of the restart at 0.
- F5 and F6 of `NuclearUnitBlock` count the steps of a modulation up to
  min{L^M, T + 1} also where L^M cannot bind, so that their relaxations
  satisfy (37) and are not below that of F2; F7 keeps them collapsed.
- The start-up and shut-down limits of the rows (42) and (45') of
  `NuclearUnitBlock`, and of the restarts of F5, F6 and F7, are cut at the
  maximum power of their instant.
- The incremental domination of `ThermalUnitExtDPSolver` also takes the
  states reached by a move of window {delta}, the full steps of the
  modulations, whose domain is that of their predecessor shifted by delta.
- `NuclearUnitBlock::for_each_rule_variable()` walks the groups of
  `Variable` of the rules by the indices saved when they are generated
  (`add_rule_group()`) instead of by their names.
- The references of `NuclearUnitBlock.h` have the chapter of Bacci,
  Frangioni and Gentile (2024) on the DP-based MIP formulations, and the
  DOI of Guan, Pan and Zhou (2018).
- PBeFS at the commit `0485428` (`UCB_PBEFS_COMMIT`), with ADS at `f58eda3`
- F2, F3a, F4 and F2A of `NuclearUnitBlock` bound the output after the
  move by the cases of the instant ("ModulationAfter_Nuclear"),
  sum_k max{alpha_k, P^mn_{t-1} + a_k} kappa_k <= p_t <=
  sum_k min{beta_k, P^mx_{t-1} + b_k} kappa_k, in place of the last row of
  the box (42) and of the rows (45) of the landing of a deep decrease,
  which they dominate: with the rows of the output before the move they
  give the convex hull in (p_{t-1}, p_t, cases), but where a ramp exceeds
  the span of the outputs.
- A deep decrease of `NuclearUnitBlock` fixed to 1 is honored by the
  dynamic programs, which keep only the deep moves at that instant, as the
  rows (69) and (70) do in the formulations; before, it was refused.
- `ThermalUnitDPSolver` takes off `get_lb()` the sum over the instants of
  the largest slack with which a state has been removed there by the
  economic dispatches with labels of the run, in place of the largest
  `dblDomEps` since the data were loaded.
- The two non-deep parts of a downward move of `NuclearRules` that may be
  a deep decrease are the whole window landing at least at the threshold
  and a decrease of at most the gradient landing at most at it, which only
  meet at the threshold, in place of two that overlapped above it.
- `guts_of_set_rule_costs()` of `NuclearUnitBlock` is written once, on
  the sorted instants, for the Range and the Subset; the band of
  `InitialPower` is `NuclearUnitBlock::initial_band()` and the first
  instant that may have a deep decrease `first_deep_instant()`, written
  once each.
- `NuclearUnitBlock` writes the stability after a start-up longer than
  the minimum up time by the rows m_t + sum_{k=j+1}^{min{t,j+tau^+}} w_k
  <= u_j, j = max{t - tau^v, -1}, ..., t - tau^+ - 1, which with the
  turn-on row describe it exactly, in place of the cliques on the
  start-ups, which they imply, in F0, F2, F3a, F4, F2A and JZ, and also in
  F1; F2, F3a, F4 and F2A bound the output before the move by the cases of
  the instant (the convex hull in (p_{t-1}, cases)); F3a and F4 with the
  deep decreases counted once write h_t >= h_{t-1} + delta_{t-1} - f^-_t
  and delta_t + h_t <= d_t in place of (68'); the starts of the downward
  modulations of F1 have s^-_t <= 1 - m_{t-1} in place of
  s^-_t <= 1 - d_{t-1}.

- The answers of `label_dominance()` are kept in one cache of
  `ThermalUnitDPSolverBase` (`label_dom_cache()`), for the run and for each
  call of the domination, only up to 512 labels (a table of 256 KiB, in
  place of up to 16 MiB per thread up to 4096 labels and 4 MiB per call);
  with more labels they are computed again.
- `ThermalUnitExtDPSolver` builds the states of each instant in buffers
  that keep their capacity from an instant and a run to the next, and moves
  the states kept into the lists of the instant, in place of 8 allocations
  per instant; `OnLink` is 40 bytes instead of 48.
- The cost-to-go per label of `build_ramp_ctg()` keeps the functions of
  the labels reachable at each instant only, with an index per label and
  instant, in place of a dense table of `T x NL` functions.
- `identical()` and `assign()` are written once, in `UnitBlock`, and take
  the `Subset` by reference.

- `ThermalUnitDPSolver` raises the bound of its off node at `i` to the
  cost-to-go `W^off` of the layer 0 at `i + tau^- - 1`, where every
  completion of the node is ready to start, computed with the off layers of
  the start-up tiers, instead of `W^off_i` with the least tier: the bound
  is then consistent, and each start-up of the relaxation pays the tier of
  its off run. On two nuclear units of 672 instants with start-up tiers,
  the search A* (`intBoundPrune` 2) expands 77 on nodes and 80 off nodes
  instead of 208 and 345, and solves 28158 instants of economic dispatch
  instead of 74824; the values are the same in 1500 solves (the units of
  `nuclear/48` and `nuclear/96` and those of `gen_startup_tiers.py`, by
  the full pass and the two searches).
- With a unit off since at least `L_S > T` instants before the horizon, the
  dynamic programs keep the off layers of the durations up to `T - 1` and
  one for the cold start, the off run before the horizon being cold at
  every start-up, instead of one per duration up to `L_S`.
- In F2 and F2A of `NuclearUnitBlock`, with the deep decreases counted once
  per modulation, the two rows (68') on `h_t` from below are the single
  `h_t >= h_{t-1} + delta_{t-1} - f^-_t`, with `f^-_t = d_{t-1} - d_t +
  s^-_t`, and `delta_t + h_t <= 1` is `delta_t + h_t <= d_t`, which imply
  them by the rows of the stability: one row less per instant, a relaxation
  not weaker (save with `TightCuts` and `DeepByF1Rows`, which keep them).
- The cliques of the stability after a start-up of `NuclearUnitBlock`, with
  `tau^v > tau^+ + tau^-`, are those of every window of `tau^+ + tau^-`
  instants within the last `tau^v`, the maximal cliques of the start-ups,
  instead of a tiling of them, which a fractional point could satisfy.
- The refusal of the dynamic programs to run while the `Objective` has
  `Variable` that the unit does not price says that the `Configuration` of
  the `Objective` puts the unit's own there (bits 0-1 the reserves, 2-4 the
  rules of `NuclearUnitBlock`).

- `ThermalUnitExtDPSolver` keeps the values of the off layers of the
  start-up tiers for the last two instants only, each start-up keeping in
  its link the shut-down its off state comes from: memory `O( L_r E )`
  instead of `O( n L_r E )`, the same values and states (a nuclear unit of
  2976 periods with 49 layers uses 182 MB instead of 203 MB).
- The dynamic programs drop the trailing off layers whose tier costs as
  the last one (all but one with a single tier), the last layer standing
  for every longer off run, and 3bin and T have no matching variables with
  a single tier, whose coefficients were 0.
- The economic dispatches with labels of `ThermalUnitDPSolver` (the
  `NuclearUnitDPSolver`) dominate the states with the offset of the cost
  of the starts of the downward modulations, as `ThermalUnitExtDPSolver`
  does, and are stopped by the bound of `intBoundPrune` as those without
  labels, the bound of the rest of a run taking the least value of the off
  nodes of all the labels.
- The magnitude of the costs that the tolerances of the bounds of the
  dynamic programs are measured on is one method of
  `ThermalUnitDPSolverBase` (`cost_scale()`, `switch_cost_scale()`), and
  whether a downward step may be a deep decrease one of `NuclearRules`
  (`may_be_deep()`), which the dynamic programs and the split of the
  formulations of the rules share; the bounding pass of
  `ThermalUnitDPSolver` computes the least cost of a start-up once per
  instant.

- F3a and F4 of `NuclearUnitBlock` do not write `m^-_t <= m_t`, which
  `s^+_t <= m^+_t` and the runs imply: as many rows less, the same
  relaxation.
- `NuclearUnitBlock` has no `is_feasible()` of its own, that of
  `ThermalUnitBlock` checking its groups too, and keeps the number of the
  `Variable` it appends to the `Objective` instead of a copy of their
  coefficients, which nothing read; `ThermalUnitDPSolverBase` has no
  `eStructure`, which nothing issued, and `eHistory` says that the last
  schedule may be infeasible.

- Fixing and unfixing a `Variable` of a `ThermalUnitBlock` issue two
  types of `ThermalUnitBlockMod`, `eFixVars` and the new `eUnfixVars`, the
  first saying that the feasible region may only shrink, the second that it
  may only grow, as `eFixX` and `eUnfixX` of `BinaryKnapsackBlock` do, and
  either one saying both when the `VariableMod` also changes other bits of
  the state of the `Variable`;
  before `eFixVars` said both, so that a `LagBFunction` on the unit could
  not tell its Solver in which direction its value moves; the unit test
  checks the three cases.

- In the formulations of the rules of `NuclearUnitBlock` with the ends of
  the modulations (F0, F2, F3a, F4, F2A, JZ) the rows (25) of the
  direction of the band are written on the ends,
  `b^k_t + b^{k+1}_{t-1} <= 1 + f^-_{t+1}` and
  `b^{k+1}_t + b^k_{t-1} <= 1 + f^+_{t+1}` ("BandDirection_Nuclear"),
  which imply them: as many rows, and a continuous relaxation higher on
  about 2% of random units (5% of the gap of F2 closed), the same on the
  units of the batteries. With `CoupledStab` the clique of the stability
  after a start-up on the window that ends at `t`, which (62) implies, is
  not written.
- The setters of the costs of the operating rules of `NuclearUnitBlock`
  throw `std::logic_error`, changing nothing, for a nonzero cost of a kind
  that the unit was loaded without, as `set_shutdown_costs()` does; before
  the call did nothing.
- The cost-to-go `W` of `ThermalUnitExtDPSolver` (`intWCtg`) prices each
  start-up at the tier of its off layer instead of the least tier
  (`build_ramp_ctg()` with `layers`): on the units of
  `gen_startup_tiers.py` (48, 96 and 672 instants) the values are the
  same and the states built 2.2% fewer, the instructions up to 7% fewer
  (2.7% on six units of 96 and 672 instants); without tiers nothing
  changes. `ThermalUnitDPSolver` keeps the least tier, since
  its off nodes need a bound of the off runs shorter than the minimum down
  time.
- `NuclearUnitDPSolver` takes a change of the modulation ramps by
  restarting its search, as `NuclearUnitExtDPSolver` does, instead of
  reloading the unit: the values are the same.
- The stability after a start-up of `NuclearUnitBlock` longer than the
  minimum up time is written, in F0, F2, F3a, F4, F2A and JZ, by the
  turn-on row (39) on the start-ups of the last `min{ tau^v , tau^+ }`
  instants and by cliques on the start-ups of windows of `tau^+ + tau^-`
  instants, which hold at most one; these imply the rows of single
  instants, which are now written only with `StartUpStabSingle`, and they
  are stronger (the unit test has a fractional point that only the cliques
  cut). With `CoupledStab` the row (62) is written for every `B`, the
  window of the ends of the modulations being cut to `min{ B , tau^- }`,
  while before it was written only if `B <= tau^-`. In the split of the
  downward cases of F2, F3a, F4 and F2A only `g^h_t` is binary, `phi^d_t`
  and `g^d_t` being integer with it and with the deep decrease, two
  binaries less per instant of the split. The rows that other rows imply
  are not written: `s^±_t <= m^±_t` but in F3a, `m_t <= ~u_t` where (39)
  is, `d_t <= m_t` in F0, F2, F2A and JZ.
- `ThermalUnitExtDPSolver` keeps the off states of a unit with start-up
  tiers only up to the longest off run of a start-up within the horizon,
  does not carry to the next instant an off layer whose value is not less
  than that of a younger one with the same label, and bounds the states by
  a completion bound that keeps the duration of the off run, each start-up
  paying the tier of its layer instead of the least one; on the units of
  `gen_startup_tiers.py` the values are the same and the states built are
  2% fewer. The label after one more instant off is computed once per
  label, not once per layer.
- The unit test reads the `BlockConfig` of the balance rows in `UCBlock`
  from `UCBCfg-balance.txt` instead of building it, and has the start-up
  tiers of a unit shut down at the beginning of the horizon with
  `MinDownTime` 0, of a cold delay beyond the horizon, of one and of four
  tiers, of a tier below the minimum down time with `SUTypes` and of a
  nuclear unit, in every formulation.
- The unit test compares also F0, F3a and F2A with `CoupledStab`
  (`NUBCfg-T-F0-CS.txt`, `-F3a-CS`, `-F2A-CS`) with the dynamic program,
  and has the cases of decreasing tier costs through the `Objective`, of
  the band of an output below the minimum power within the integrality
  tolerance, of a nonzero cost of the rules for a unit without it, and of a
  change of the modulation ramp that F7 refuses, leaving the data, the
  rows and the value of the dynamic program as they were.

- breaking: the number of copies of a `UnitBlock` [see
  `UnitBlock::replicate()`] is its constraints weight, the new name of the
  weight of the Variable [see `Block::set_constraints_weight()`], with no
  alias for the old names, which `serialize()` writes as the attribute
  `ConstraintsWeight` in place of `VariableWeight`

- `json2nc4.jl` takes by default the ramps of the thermal units from the
  literature, the lower end of the ranges of DIW Data Documentation 68
  (2013), Table 26, in % of `MaxPower` per minute (CCGT 2, OCGT 6.7, oil
  4, old coal 1.5, lignite 1), times the length of a period, while those
  of the catalogue of the generator were 5 to 11 times slower; the
  start-up and shut-down limits are the largest average power of a period
  that the unit begins or ends at `MinPower` at that rate, `MinPower` plus
  half a ramp if it is within the range, and the secondary demand of the
  generator follows the new ramps. `--ramps tight` keeps the values of the
  data, with which `gen-all-nc4`, `gen-nuclear`, `gen-nuclear-scaling` and
  `gen-nuclear-uc` still build the data byte for byte; the nuclear units
  keep their ramps.

- `NuclearRules::canon()` takes the first start of a modulation after a
  label in the middle of one as tau^M instants away (its end and its
  lockout), not 0, when it reduces the counter of the modulations, and
  documents the deep move as the closure of the deep decreases, as the rows
  (29)-(31) and (70) are; the values are the same, and on the units of 48,
  96 and 672 periods the states built are up to 0.33% fewer and the
  instructions of six of them 0.12% fewer in all.
- The rows `ReachRows` of the compact formulations of `NuclearUnitBlock`
  compute the reach of the output once per start-up and once per instant,
  over the tau^+ instants they need (`rules_reach_all()` with a length),
  instead of once per pair of instants up to the end of the horizon, which
  was O(T^2 tau^+); `rules_reach()` is gone. The rows are the same.
- `NuclearUnitExtDPSolver` takes a change of the modulation ramps
  (`NuclearUnitBlockMod::eSetModDP`, `eSetModDM`) in place
  (`NuclearRules::set_mod_ramps()`) and solves again from scratch, instead
  of loading the unit and the labels again: the labels and their
  dominations do not depend on these ramps, only the windows of the stable
  moves do (0.2% to 10% fewer instructions on three units with ten changes
  of the ramps). `NuclearUnitDPSolver`, which builds its graph again
  anyway, still reloads, which measured faster on one of them.
- `ThermalUnitDPSolverBase::label_dominance()` is the only virtual method of
  the domination of the labels, `label_dominates()` being
  `label_dominance() == 1`; `refuse_fixed()` and `FixEps` are the one check
  and the one tolerance of the fixings that `load_fixings()` and
  `NuclearUnitRules::load_extra_fixings()` refuse, and `NuclearRules::Eps`
  the one tolerance on the powers of the rules and of the formulations that
  follow them.
- The row delta_t <= d_t of (70) is written at every instant, with
  right-hand side 1 where a stable instant may be a deep decrease, so that
  the rows of the deep decreases do not change with the ramps but in their
  coefficients and right-hand sides [see `ThermalUnitBlock::update_rows()`].
- In the default formulation of the operating rules of `NuclearUnitBlock`
  the rows (14') of the starts of the downward modulations also have
  d_t <= sum_{h=t-L^M+1}^t s^-_h and s^-_t <= s^M_t, which tighten the
  continuous relaxation where `DownModulationStartCost` is nonzero (with
  the rows (68') of the deep decreases counted once, the bound of 13 of 97
  units of 48 and 96 periods rises, by up to 18%); in the split of the
  downward cases of F2, F3a, F4 and F2A the full steps that are not deep
  and the small last steps are in [0, 1], the rows (43) making them integer
  (two binaries fewer per instant of the split).
- The labels of `NuclearRules` merge more: an off-label keeps the lockouts
  up to max{tau^v, 1}, which a restart does not tell apart, as one (fewer
  off-labels, `off_lockouts()`), an off-state waits max{lockout, tau^v, 1}
  instants for its first modulation and one for its first deep decrease,
  and the counters of the start-ups of an on-state count the first one
  tau^- instants away; the values are the same, the states built 1.2%
  fewer on the units of 672 periods.
- `UnitBlock::sort_by_index()`, protected, sorts the unordered `Subset` of
  the setters of `ThermalUnitBlock`, `NuclearUnitBlock` and
  `ConversionUnitBlock`, which had a copy each.
- `HydroUnitBlock` generates only the active power of the arcs whose flow is
  proportional to it, only the flow of the spillways, and neither for the arcs
  where both are 0 (see `generate_abstract_variables()`); the problem is
  equivalent. `get_flow_rate()` and `get_active_power()` return `nullptr` for
  a Variable that is not there. The groups
  `f_hydro`, `p_hydro`, `ActivePower_HydroUnit` and `FlowRateBounds_HydroUnit`
  are now `std::vector< std::vector< > >` indexed by arc and instant.
- `UnitBlockSolution::read()` skips the generators without active power, as
  `write()` does.
- The cost-to-go `W^on_t` of the dynamic programs of `ThermalUnitBlock` (and
  its version per label) keeps the minimum down time after a shut-down: the
  unit stays off at no cost up to `t + tau^-` [see
  `ThermalUnitDPSolverBase::down_end()`]; it is still a lower bound, and the
  bounding removes a few more states.
- `NuclearRules` decodes the on-labels once, in `finalize()`, and names the
  bits of the tags of the moves (`TagStep`, `TagDown`, `TagDeep`,
  `TagFirst`); the branch of a deep decrease fixed to 1, which the Solvers
  refuse, is gone. The four setters of the modulation ramps of
  `NuclearUnitBlock` share one body, the positions of the costs of the rules
  in the `Objective` one function each, and the rules are finalized once
  per load.
- The unit tests of `UCBlock` attach the `:MILPSolver` with the
  `ComputeConfig` of `test/MILPCfg-quiet.txt` instead of setting its
  parameters in the code.
- The preset `--edf` of `json2nc4.jl` allows 2 deep decreases a day
  instead of 1 (`DeepDecreasesPerDay`, as EDF confirmed), everything else
  of the preset unchanged; the instances made with it (`1UC_Data/nuclear`
  x1, base, cyc and w2, and `UC_singlebus-nuclear`) are generated again,
  in the data of version 2026-12-17b.
- The rows (68) of `NuclearUnitBlock`, of the deep decrease done in a
  downward modulation (`DeepDecreaseCount` 1), have the row
  h_t <= sum_{k=t-L^M+1}^{t-1} delta_k for t >= L^M: the deep decrease a
  modulation has had is in its last L^M - 1 instants, and without the row
  the continuous relaxation carried the deep decrease of a modulation into
  the next one (a gap of 0.5 against 5.5 on a unit of six instants); with
  L^M = 2 the row is h_t <= delta_{t-1} and the recursion
  h_t <= h_{t-1} + delta_{t-1} is not written for t >= 2. Where the starts
  s^-_t of the downward modulations exist, h_t <= d_t - s^-_t replaces
  h_t <= d_t and h_t <= d_{t-1}. In the rows (70) the big-M of the decrease
  is min{ P^mx_t , max{ Delta^+_t , P^su_t } }, the largest increase of
  the output, instead of P^mx_t, and delta_t <= 0 where the ramp down does
  not exceed the gradient, as in the split of F2 and in the dynamic
  programs. With MaxModulationLength 1 the start of a downward modulation
  is s^-_t >= d_t, stronger in the relaxation than (14').
- A deep decrease of `NuclearUnitBlock` is read on the closure of its
  strict conditions, as the dynamic programs and the formulations already
  did, and the Doxygen says so: a step whose decrease equals the gradient,
  or whose output equals the threshold, may be counted or not, the model
  having the infimum of the strict one, attained; every strictly deep step
  is counted and paid, with `DeepDecreaseCount` 1 once in its modulation.
- `NuclearRules` sets the counter of the deep decreases of a label to 0
  when it can no longer bind in the day (no deep decrease can happen any
  more, or there is room for one at every instant left), keeps the counter
  of the modulations at min{ n^M , 1 } in the middle of a modulation when
  it cannot bind, so that a stable label still dominates it, and lets a
  stable label dominate one in the middle of a downward modulation, when
  the downward modulations have a cost, up to the offset c^{s-}_{t+1}
  (`label_dominance()`, `label_offset()`, read by `prune_states()` of
  `ThermalUnitDPSolverBase`); the cost of a move is that of its tag
  (`tag_cost()`), computed in one place.
- `ThermalUnitDPSolverBase::get_var_solution()` releases the lock of the
  `Block` however it ends, by `WriteUnlock`, which
  `NuclearUnitRules::get_var_solution()` uses too.

- The `DeepDecreaseGradient` of `NuclearUnitBlock` may be 0 (no condition
  on the speed of the decrease), and the rows (32) of the tight rules are
  written also where it equals the stability ramp; `NuclearRules` does not
  split a move whose window does not exceed a decrease of the gradient, the
  deep part being a decrease exactly equal to it, and sets to 0 the counters
  of the start-ups of the day and of the week when they can no longer bind,
  so that the dynamic programs have fewer labels with the same optimum.
- A stable label of `NuclearRules` dominates a label in the middle of a
  downward modulation only if the downward modulations have no cost of
  their own and the modulation has not had its deep decrease.
- the domination of the on-states of `ThermalUnitExtDPSolver` (hence
  `NuclearUnitExtDPSolver`, and of the graph of `ThermalUnitDPSolver`)
  first compares a state with the states whose domain contains its own,
  the only ones that can remove it before it is trimmed, and trims it only
  if it is kept; the label groups that dominate each other are listed once
  per instant, the states removed are skipped, and a pair is not trimmed
  when the minimum of the dominating state on the overlap exceeds the
  values of the other one at the ends of the overlap (`prune_states()` of
  `ThermalUnitDPSolverBase`). The values and the schedules are the same,
  the states kept the same up to the rounding (at most 0.04% more), with
  38% to 51% fewer instructions in the dynamic program on the nuclear units
  of a week and of a month of the study

- `ThermalUnitExtDPSolver` gives the lists of on-states of an instant the
  size of the states kept, and the value functions of an instant back to
  the pool once the next one is done, unless a reserve is rewarded there:
  the backward pass only reads their domains and first minimisers, which it
  keeps (`DomArgmin` of `ThermalUnitDPSolverBase`). The schedules are the
  same, and the peak memory of a solve of a nuclear unit of a month falls
  from 528 to 157 MB; `get_dp_stats()` gives the pieces of the states kept
  at each instant (`pieces_at`), and the number of these states is the size
  of their links, which are kept

- the Doxygen of `ThermalUnitDPSolver` cites the searches of
  `strAStarScheme` (A* of Hart, Nilsson and Raphael, the hash distributed
  A* of Kishimoto, Fukunaga and Botea, the K-best-first search of Felner,
  Kraus and Korf for "kbfs") and says that the bounds of `intBoundPrune`,
  the stopping of the economic dispatches and the proof of exactness are
  our construction on the graph of Frangioni and Gentile; that of
  `OTSNetworkBlock` cites the Optimal Transmission Switching of Fisher,
  O'Neill and Ferris, whose big-M model is its standard formulation

- the caps of the runs of `NuclearUnitBlock` (bit RunReach) carry every
  maximum power met along a run to its other instants, by the largest
  increase that the rules allow from an on-state with any label and by the
  largest decrease towards the instant, as the caps (27) of
  `ThermalUnitBlock` do with the full ramps

- `NuclearUnitBlock::set_solution()` takes the deep decreases as they are,
  a decision with a cost, and derives from them and from the output only
  the two indicators of a large drop and of a low output; the DP Solvers of
  the unit write the modulation steps, their direction and the deep
  decreases from the moves of their schedule, and
  `NuclearUnitBlockSolution::write()` writes the three before deriving the
  rest, so that the deep decreases in the Variable are those the DP paid
  for

- the parameter `intBoundPrune` of `ThermalUnitDPSolver` (the order of the
  search by bounds, default 0) and that of `ThermalUnitExtDPSolver` (whether
  the states are removed by bounds, default 1) are documented as the two
  different things they are; the field of `intTrimDomination` is in
  `ThermalUnitExtDPSolver`, the only Solver that has it

- the unit test reads the variants of `NuclearUnitDPSolver` from the
  `ComputeConfig` of `NUDPCfg-*.txt` and `TUDPCfg-b1.txt` instead of setting
  their parameters in the code

- `NuclearUnitRules` takes the labels of the states and the moves out of
  them from `NuclearRules`, filled by `NuclearUnitBlock::rules_of()` (the
  same values and schedules as before); the
  bands and the deep decreases of `NuclearUnitBlock` are written by
  `build_band_rows()` and `build_deep_rows_f1()`, which the formulations of
  the rules share

- `ThermalUnitDPSolver` (hence `NuclearUnitDPSolver`) does not store the
  arcs of the graph of a unit whose states carry labels, whose number grows
  faster than the square of the horizon (71-84 million at 672 periods on
  the nuclear units of the study, 1.8-2.1 billion at 2976): the arcs of an
  on node are made when the node is expanded, out of the costs of its
  economic dispatches, and those of an off node out of a table of the on
  nodes of the start-ups, in every search (`intBoundPrune` 0, 1 and 2, every
  `strAStarScheme` and `intMaxThread`); `build_graph()` makes the nodes
  only, and an on node expanded again by a best-first search with a budget
  not larger solves its economic dispatches again. The values and the
  schedules are the same, to the last bit; the arcs of a thermal unit are
  stored as before

- `build_graph()` of `ThermalUnitDPSolver` (hence `NuclearUnitDPSolver`)
  makes the nodes of a unit whose states carry labels by a pass forward
  and one backward over the on-states of the labels of all the runs at
  once (`reach_by_labels()`), instead of following the labels of the runs
  of each on node, which at 2976 periods walked 1.3-1.5 billion exits of
  the labels (the bounds of `intBoundPrune` 1 and 2 still follow them, once
  per solve); the nodes, their order and the values and the schedules are
  the same, to the last bit, and with a log a solve writes the arcs made
  by its expansions (`arcs made`) in place of those of the graph

- after a change of the start-up, shut-down, constant or reactive costs
  only, `ThermalUnitDPSolver` (hence `NuclearUnitDPSolver`) keeps its graph
  and prices its arcs again (a unit with labels, whose arcs are not stored,
  prices them when they are made) instead of building it again; after a
  change of the cost of the design `Variable` only, both DP solvers give
  the schedule they have found its new value, instead of solving again.
  The values and the schedules are the same

- the upper bound that `ThermalUnitExtDPSolver` (hence
  `NuclearUnitExtDPSolver`) takes from the schedule of its previous solve
  comprises the optimal reserves of that schedule at the current prices,
  when some of them are negative, so that it is lower and the bounding
  removes more states; the values are the same

- the domination of `ThermalUnitExtDPSolver` does not compare two on-states
  that reach an instant by the same move of window { 0 } (the stable move
  of a nuclear unit whose output is constant between two modulations) out
  of states that keep their domains and could be compared at the previous
  instant without being trimmed there, which compare as those did; the
  states kept are the same up to the rounding, with about a third fewer
  pairs compared on the nuclear units of 672 and 2976 periods of the study
  (`prune_states()` of `ThermalUnitDPSolverBase` takes the pairs to skip)

- the search of `intBoundPrune` 2 of `ThermalUnitDPSolver` is the
  best-first search of `strAStarScheme` on the graph, whose expansion of an
  on node solves its economic dispatches with the budget of the search, in
  place of the A* of the Solver; the expansions of the parallel searches
  run on the pool of threads of the Solver, `intBoundPrune` 1 is
  unchanged. The costs are compared exactly and a tie goes to the node
  that comes first in the topological order, so that the values and the
  schedules are those of `intBoundPrune` 0 for every search and every
  `intMaxThread` (on 800 solves of 600 dumps of thermal units and on 300
  nuclear units, to the last bit), and A* expands the nodes that the A* of
  the Solver expanded

- the economic dispatches that `ThermalUnitDPSolver` (hence
  `NuclearUnitDPSolver`) solves in parallel in `compute_EDPs()` and in the
  wavefront of `lazy_path()` run on a pool of threads, an executor that the
  Solver makes at its first parallel solve and keeps for all the others,
  made again only when `intMaxThread` changes, which counts its threads
  with the caller (1 serial, k > 1 the caller and k - 1 threads more, 0 one
  per core); `intParMinN` is unchanged, and so are the values and the
  schedules for every `intMaxThread`; the headers of the executor are
  fetched at configuration time [see the README], and FastFlow is no
  longer used

- `ThermalUnitDPSolver` solves the economic dispatches of its on nodes by a
  single solver whose buffers are those of the longest run, one per worker
  when they run in parallel, and solves again those of the on-runs of the
  optimal path to recover their dispatch, instead of keeping one solver per
  instant: the peak memory of a unit of 2976 instants goes from 2.56 GB to
  0.23 GB, with the value and the schedule unchanged to the last bit

- the domination of the on-states of `ThermalUnitExtDPSolver`, with the
  trimming of the domains, is `ThermalUnitDPSolverBase::prune_states()`,
  with `ThermalUnitDPSolverBase::not_larger()`, which the labelled economic
  dispatch of `ThermalUnitDPSolver` uses too; the states, the values and the
  schedules of `ThermalUnitExtDPSolver` are unchanged

- the `ParallelFor` of `ThermalUnitDPSolver` has the workers that
  `intMaxThread` asks for, instead of one per core, and it is made again if
  more are asked later

- `NuclearUnitExtDPSolver` is `NuclearUnitRules< ThermalUnitExtDPSolver >`
  with its bound of the completion, the rules being in `NuclearUnitRules`;
  its results are unchanged

- `ThermalUnitExtDPSolver` keeps fewer states, with the same optimal value
  and schedule: an on-state is also dominated by one with a longer run that
  has not yet reached the minimum up time, the run-length only gating the
  shut-down, as `NuclearUnitExtDPSolver` already did; and the bounding of
  the states adds to the minimum of a state the cost-to-go of the
  commitment with the minimum up and down times, the start-up and shut-down
  costs and the fixings, each instant on at its least cost and no ramps,
  computed backwards in O(T), in place of the sum of the least per-instant
  costs; `completion_bound()` takes the run-length of the state, and
  `completion_bound_after()` says from how many states at an instant the
  bound is prepared (0, from the first instant; 256 for
  `NuclearUnitExtDPSolver`, whose bound is unchanged)

- the bounds of `ThermalUnitDPSolver` (with `intBoundPrune`) and of
  `ThermalUnitExtDPSolver` see the ramps, with the same optimal value and
  schedule: `ThermalUnitDPSolverBase::build_ramp_ctg()` computes backwards,
  one sliding minimum per instant, the convex cost-to-go of the power of a
  unit on, and that of a unit off, of a relaxation that keeps the ramps,
  the start-up and shut-down costs and the fixings and drops the minimum up
  and down times, the reward of the reserves on a band capped by the half
  sum of the ramps or, with intervals of the power, by their tent.
  `ThermalUnitDPSolver` takes the maximum of its heuristic and of this
  bound, and stops the economic dispatch of a node also when the minimum of
  the value function plus the bound exceeds the budget, with `T / 8`
  intervals (none below 16): on the units of the Lagrangian of a UC with
  rewarded reserves the economic dispatches go through 85% fewer instants
  over a week and 82% fewer over a month.
  `ThermalUnitExtDPSolver`, from the first instant with more than 4
  on-states to bound, removes the states whose minimum plus the bound
  exceeds the best schedule seen so far and cuts the domain of the others
  to the interval where it does not, which keeps 18% fewer states over a
  week and 14% fewer over a month

- `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` do not compute again
  the transition into the last instant k of a run with the cap of the
  shut-down on the reserve band when the minimum of the interior transition
  over [P^mn_k , min( P^sd_k+1 , ( P^mn_k + P^sd_k+1 ) / 2 )] is before the
  right end, the two transitions coinciding there and the one with the cap
  being convex; `ThermalUnitDPSolver` does not compute it again either when
  no reserve is rewarded at k, as `ThermalUnitExtDPSolver` already did

- the closed-form transition of `ThermalUnitDPSolverBase` with rewarded
  reserves emits fewer pieces, the same function: the reward of a cell is
  the sum over the reserves of the affine form of the band, or of the tent
  of the ramps, that is active there, rather than the sum of terms that
  cancel, whose rounding made two copies of a piece; the consecutive cells
  with the same piece of the value function, the same line of the
  minimiser and the same reward are one piece; and `add_quadratic()` merges
  two consecutive pieces that the sum makes the same quadratic

- the transition into an on instant at which a reserve is rewarded,
  `ThermalUnitDPSolverBase::sliding_min_corr()`, which `ThermalUnitDPSolver`,
  `ThermalUnitExtDPSolver` and `NuclearUnitExtDPSolver` share, is computed
  in closed form, exactly: the minimiser over the power at t-1 is the
  projection of the minimiser of the value function on nested intervals
  given by the ramps and by the fractions of the reserves, which is affine
  in the power at t between the crossings of O(1) lines, and the pieces of
  the value function at t follow from it; it replaces the sweep that
  identified the pieces by finite differences and covered the parts where
  it failed by linear interpolation, the value functions are no longer
  approximated there, and `reserve_corr_argmin()` returns the same
  minimiser. A piece whose chord is within the rounding error of its
  evaluation is replaced by the chord, which keeps the curvatures that the
  repeated compressions by the loci of slope 2 would give within what a
  quadratic can represent

- the DP formulation of `ThermalUnitBlock` writes its rows run by run
  (`dp_min_power_rows()`, `dp_max_power_rows()`, `dp_ramp_rows()`,
  `dp_init_pc_rows()`), each run finding its powers in `v_P_h_k` from the
  position of its first instant (`v_arc_pstart`) instead of searching them,
  and reaches its Variable through `dp_y()`, `dp_ym()`, `dp_p()` and
  `dp_z()`; the formulation is the same, row by row and term by term

- the default of `intMaxThread` of `ThermalUnitDPSolver` is 1, as for every
  Solver, i.e., the economic dispatches stay on the calling thread, where
  it was 0, i.e., all the cores, and hence with the defaults the horizons of
  at least `intParMinN` (768) periods were solved on all of them; 0 still
  asks all the cores, and k > 1 runs them on k FastFlow workers, at most
  the number of cores

- `ThermalUnitBlock::set_path_solution()` tells whether an arc is in the
  path of the schedule from its ends in O(1), rather than searching the list
  of the runs: Theta(T^3) instead of Theta(T^3 R) with R runs

- `NuclearUnitExtDPSolver` keeps fewer states, with the same optimal value:
  a stable label free to start a modulation dominates the labels in the
  middle of one, the counter of the modulations and the lockout are reset
  when they can no longer bind in the day, and the steps of a modulation are
  not counted when the longest modulation cannot bind; `ThermalUnitExtDPSolver`
  computes once the minimum shared by the moves with the same window, and
  bounds the states from the start of a run by the schedule of the previous
  run when only the costs have changed (`tag_cost()`)

- `DCNetworkBlock` generates the voltage angle of the Kirchhoff formulation
  only for the nodes that are an end of a line with nonzero susceptance, and
  the reference angle only for the components with an angle: the others were
  columns fixed at 0 in no row; `OTSNetworkBlock` takes the angle of a node
  from the protected `get_voltage_angle()`, and `DCNetworkBlock` has a data
  member more

- `BatteryUnitBlock` with a battery design, a converter with no design and
  no `ConverterMaxPower` (a converter of the power of each module) and no
  `ConverterKappa` does not generate the rows of the C-rates
  (`IntakeOuttake_Design_Battery`) and the bounds of the power
  (`ActivePower_Design_Battery`, with no reserve) that the rows of the
  converter imply at every instant; `get_implied_design_rows()` says which,
  `get_converter_design_row()` where the rows of the converter start in
  `get_intake_outtake_design_rows()`, and `set_converter_kappa()` throws
  `std::logic_error` if any row is missing, since a kappa of the converter
  of its own may no longer imply it; `set_kappa()`, which resizes battery
  and converter together, keeps them implied

- `DCNetworkBlock` generates the auxiliary variable `V_l >= | F_l |` of the
  network cost, and its two rows `power_flow_relax_abs`, only for the lines
  whose flow can be negative and that have a nonzero `NetworkCost`, as the
  others have no term to put it in. `has_auxiliary_variable()` says which
  lines have one, and `set_network_cost()` throws `std::logic_error` if the
  cost of such a line would become zero or nonzero once the variables are
  generated

- `BatteryUnitBlock` writes no rows `ActivePower_Battery` (the active power
  bounds (1) and (2)) for a unit whose power has no finite bound at any
  instant, as the Store of PyPSA: they would be free rows, which a Solver
  keeps with a slack of its own. `get_min_power_constraints()` and
  `get_max_power_constraints()` then give `nullptr`, as with a design
  variable, and `get_kappa_linearization()` takes no term from the
  multipliers of the rows that are not there; the optimal value and the
  derivatives are those of before

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- `ThermalUnitBlock`, `ThermalUnitDPSolver`, `ThermalUnitExtDPSolver`,
  `NuclearUnitExtDPSolver`, `UCBlock`, `UnitBlock` and `OTSNetworkBlock`
  find the type of a `Modification` by `memo_cast()` [see `SMSTypedefs.h`
  of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- the sweep of `test_power_limits()` runs every case in the process of the
  test, with its exceptions reported as an `ERROR` outcome, on every
  system, instead of in a child process made by `fork()` where there is
  one; a crash of a case stops the test, which ctest reports

- the scratch of the operations on the value functions of the dynamic
  programming Solvers of `UCBlock` (the pool of spare `PQFun`, the buffers
  of `sliding_min()`, `sliding_min_corr()` and `move_steps()`) is a
  `ThermalUnitDPSolverBase::Scratch` that the Solver owns for the work it
  does itself, and each economic dispatch solver of `ThermalUnitDPSolver`
  for the worker that runs it, in place of static `thread_local` storage
  shared by all the Solvers of a thread and kept by it; `sliding_min()`
  translates the minimum of a one-sided window in place instead of in a
  new `PQFun`, sorts its pieces only if they are not already in order, and
  `sliding_min_corr()` computes the crossings of the lines of its mesh
  that do not depend on the value function once for all the states of an
  instant that take the same move; the values and the schedules are the
  same

- the reactive power and the design decision that close a solve of
  `ThermalUnitDPSolver` and of `ThermalUnitExtDPSolver`, the least cost of
  being on at an instant and the first free instant `t_init` are each
  computed by one method of `ThermalUnitDPSolverBase` (`design_value()`,
  `least_on_cost()`, `compute_t_init()`) in place of a copy in each place
  that needs them

- `ThermalUnitDPSolverBase::prune_states()`, the domination of the
  on-states of an instant of `ThermalUnitExtDPSolver` (hence
  `NuclearUnitExtDPSolver`) and of the labelled economic dispatch, finds
  the states whose domain meets that of a state by two binary searches in
  each label group, kept sorted by the left end of the domains with the
  running maximum of the right ends, in place of a scan of all the states
  of the group; the candidates and their order are the same

- `ThermalUnitDPSolverBase::build_ramp_ctg()` takes the first instant
  `t0` of the cost-to-go to compute (0 by default), and stops its backward
  recursion there; `ThermalUnitExtDPSolver` builds it from the instant at
  which it is first needed, the only ones it reads, with the same values

### Removed

- `"BatteryUnitBlock::has_resize_feasibility_cut"` of the methods factory:
  the getters give a feasibility cut also with the binary variables

- `NuclearUnitRules::f_can_stay`, always true since the modulation ramps are
  nonnegative, and the branch of `NuclearRules` for no modulation ramp down

- the commented-out `add_Modification()` and `guts_of_add_Modification()`
  of `NuclearUnitBlock`

- the bound of the completion of `NuclearUnitExtDPSolver` on a grid of the
  output (a relaxation of the rules computed backwards from the instant
  with more than 256 states), whose work the cost-to-go per label already
  does: the unit takes the bound of the completion of
  `ThermalUnitExtDPSolver`, which depends on the run-length, and the states
  built change by -10 of 15.2 million on the 50 units of `nuclear/672` and
  by +9 of 112.4 million on the 50 of `nuclear/2976`, with the same values
  and schedules

- the profiling instrumentation of `ThermalUnitDPSolver` and
  `ThermalUnitExtDPSolver` (the macros `TUDPS_PROFILE` and
  `TUEDPS_PROFILE`, the environment switches and the counters they read,
  the copy of the stages of `ThermalUnitDPSolver::compute()` they timed),
  the macro `TUDPS_PARALLEL`, which was always 1, and the diagnostic
  methods `eval_allon_cost()`, `ff_at_traj()` and `dump_states_at()` of
  `ThermalUnitExtDPSolver`, which wrote on `std::cerr`

### Fixed

- `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` refuse with
  std::logic_error, as they did for an arc of the DP formulation, a fixed
  arc of the restricted one (`DPRestr`), whose dynamic Variable they
  ignored, so solving a problem other than that of the formulation; the
  fixing that removes the arcs incompatible with a commitment is that of
  u_t, which they read. The unit test compares, under random fixings of
  u_t, the :MILPSolver on the DP formulation with the DP Solvers, and its
  continuous relaxation with that of the arcs incompatible with the
  fixings fixed to 0

- `ThermalUnitBlock::set_solution()` writes the path of a unit kept off
  for the whole horizon in the pt, DP, SU, SD and SUSD formulations, whose
  only arc is the off-arc ( 0 , T + 1 ): having no on-arc, it was left
  out, and the Variable written by a DP Solver did not satisfy the rows

- `BatteryUnitBlock::get_kappa_linearization()` with reserves, and with the
  binary variables of intake and outtake, which it reads only if fixed

- the unit test compares the value c + V of a `ThermalUnitBlock` with the
  `InvestmentCost` c, V being the optimum without it, up to 1e-6 relative
  to |V| rather than to |c + V|, as it already decides whether x has to be
  1: V given by a :MILPSolver carries its error, which on a c + V close to
  0 exceeded 1e-6 absolute (e.g., 2e-6 on V = -45.12 with Gurobi 14)

- the backward pass on the arcs of `ThermalUnitDPSolver` reads the graph
  of the last `compute()` until the next one: a `set_par()` that asks for
  the run again (`dblUpCutOff` with `intUseCutOff`, `dblDomEps`,
  `dblDomAcc`) only marks what the next `compute()` has to do, and made it
  return +INF with the arcs still there

- `ThermalUnitDPSolver` records the search of its last `compute()`, which
  `new_var_solution()` and the backward pass on the arcs read instead of
  the current `intBoundPrune`: a new value set after a search by bounds
  made them read the costs of the arcs of an earlier run; a new value of
  `intBoundPrune` asks for the run again at the next `compute()`, as
  `intUseCutOff` does

- the search by bounds of `ThermalUnitDPSolver` (`intBoundPrune` = 2), and
  that of `NuclearUnitDPSolver`, adds to the cost of each arc M times the
  instants it covers and M ( T - t( v ) ) to the heuristic h( v ), M >= 0
  being the least that makes every h nonnegative: with costs below 0 the
  heuristic at the source was negative, which the A* of PBeFS at `920e22e`
  refuses ("AStar: a negative heuristic at the initial state"), and
  `compute()` threw; every path from s to d costs M T more, hence the
  search and the schedule it finds are those of before

- `compute()` and `new_var_solution()` of `ConversionUnitDPSolver` hold
  the mutex of the `Solver` (`std::lock_guard< Solver >`) while they run,
  as those of the other dynamic programs of the module do, so that two
  threads cannot run them at the same time [see `Solver::compute()`]

- `BatteryUnitBlockSolution::write()` and
  `IntermittentUnitBlockSolution::write()` say `write` rather than `read`
  in the message of the exception thrown when the Block is not of their
  type

- the exceptions thrown by `UCBlock::get_zero_copy_linearization()` and by
  `ECNetworkBlock::ECNetworkData::deserialize()` name in their message the
  method that throws them, where they named
  `UCBlock::get_replicate_linearization()` and
  `ECNetworkBlock::deserialize()`

- `NetworkBlock::NetworkData::new_NetworkData()` reads its factory by
  `SMSpp_find_or_load()` of SMS++, which loads the plugin that registers a
  class that the program does not link (e.g., `ACNetworkData`), as the
  factories of the core do

- `ConversionUnitDPSolver` writes and reads back the netCDF dataset in
  memory of its proxies under the `NcLock` of SMS++, in place of a mutex of
  its own that other users of netCDF did not see, and gives it back before
  `generate_abstract_variables()` and `register_Solver()` of the proxy

- `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` check whether the
  `ThermalUnitBlock` has a reference schedule under the read lock of the
  `Block`, with the rest of its data, while before they read it with no
  lock when the `Solver` was registered to the `Block`

- `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` (and the nuclear ones
  derived from them) write the counters of each run in the log only with
  `intLogVerb` >= 1, now handled by `ThermalUnitDPSolverBase`, while before
  they wrote them whenever a log was given, so that a `LagBFunction` that
  gives its log to the inner `Solver` printed one line per unit and per
  iteration; the default of `intLogVerb` stays 0, as in `Solver`

- `NetworkBlock::NetworkData::new_NetworkData()` reads the factory of
  `NetworkData` under the shared lock of the factories of SMS++
  (`SMSpp_factory_mutex()`), as `new_Block()` and `new_Solver()` do, and
  constructs the object out of it, while before it read it with no lock,
  racing with a plugin that registers a class in it, which a thread may be
  loading meanwhile under the exclusive lock

- With `intUseCutOff` 1, `ThermalUnitExtDPSolver` bounds its states by
  `dblUpCutOff` less the value of the reactive power, which the states do
  not carry: `dblUpCutOff` is on the value of the unit, and a unit with a
  priced reactive power was cut off at the wrong level, e.g., returning
  `kCutOff` on a unit worth less than the cutoff. The value of the
  reactive power is `ThermalUnitDPSolverBase::reactive_value()`, used also
  by `design_value()`; `test/TUEDPCfg-cut-r.txt`, and the unit test checks
  the case.

- `ThermalUnitBlock::build_rows()` throws `std::invalid_argument` on an
  unknown formulation, as `generate_abstract_variables()` does, instead of
  ending the process with `exit( 1 )`

- `ThermalUnitBlock::f_ignore_netcdf_vars`, written by `ignore_reserve()`
  and read when a `ThermalUnitBlock` is deserialized, is a
  `std::atomic<bool>`, as several threads (those of
  `BendersDecompositionSolver`) deserialize `ThermalUnitBlock` at once;
  the Doxygen of `ignore_reserve()` says that the setting is process-wide
  and is meant to be made once, before any deserialization

- The unit test is given `--require-milp` only where `MILPSolver` is
  built with Gurobi, as the property `MILPSolver_BACKENDS` of its target
  says: the option `MILPSolver_USE_GUROBI`, which stays ON when Gurobi is
  not found, made it fail on the comparisons where Gurobi is not there

- The unit test passes in a build whose only `:MILPSolver` is
  `HiGHSMILPSolver`: the formulations of a unit with a quadratic cost,
  which HiGHS cannot solve with the integer variables, are checked with
  the first `:MILPSolver` of a MIQP and counted as skipped if there is
  none (the start-up tiers below the minimum down time gave NaN), and the
  number of the relaxations of `NuclearUnitBlock` compared is asked for
  only if the `:MILPSolver` of `LPRelaxBSCfg.txt` is in the build (F2
  against F0 and JZ compared none).

- A change of a `UnitBlock`, of a `NetworkBlock` or of a `UCBlock` reaches
  its copy [see `get_R3_Block()`], e.g., the one that a
  `LagrangianDualSolver` with `int_LDSlv_iBCopy` works on: their
  `map_forward_Modification()` maps each physical `Modification` by calling
  on the copy the setter that has issued it, with the data the original has
  [see `UnitBlock::copy_R3_Modification()`], where the default of `Block`
  returned false and the copy kept the old data, so that resizing a battery
  of an `InvestmentFunction` left the Lagrangian dual at the old size. False
  is returned for the abstract `Modification`, for the investment cost of a
  `ThermalUnitBlock`, which comes from its `Objective`, and for the fixing of
  its `Variable`. The accessors `rng()` and `nms()` of the `Modification` of
  the classes are `const`.
- After a `new_var_solution()` that returns true, `get_ub()` of
  `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver`, hence of the nuclear
  ones, is the value of the new schedule, as `Solver` asks and
  `CPXMILPSolver` does; before, it stayed at the optimal value.
  `get_var_value()`, which `LagBFunction` reads, was already right.
- `UCBlockSolution::clone( true )` gives a `UCBlockSolution` of the same
  shape, empty: the sizes, the format of the networks, the empty clones of
  the `Solution` of the units and of the networks and the groups of duals,
  at 0, so that `read()` fills it; before, it gave one with none of them,
  which read nothing. Both clones keep the format of the networks, which
  went back to the compressed one

- `UCBlockSolution::sum()` throws `std::invalid_argument` if the argument
  lacks a piece this `UCBlockSolution` has (the `Solution` of a unit or of
  a network, a group of duals), checking before summing anything; before,
  it read the missing duals out of bounds. The pieces only the argument
  has are ignored

- `NuclearUnitExtDPSolver` and `NuclearUnitDPSolver` reload their data
  when a new InitialPower or initial state changes whether L^M may bind
  with the same `max_mod_length()`, where they let a modulation from the
  initial output run longer than L^M.
- The closing boxes of `NUBCfg-T-F1S.txt` and `NUBCfg-T-TR-TM-S.txt` are
  77 columns wide.
- The setters of the costs of the rules of `NuclearUnitBlock` refuse a
  negative value also under `issueAMod` `eDryRun`, whose meaning stays the
  usual one: the folding of a change of the `Objective`, which takes the
  coefficient whatever its sign, says so by an argument of its own of
  `guts_of_set_rule_costs()`; before, a negative cost given with
  `eDryRun` was stored. `ThermalUnitBlock::set_min_up_down_time()` changes
  nothing under `issuePMod` `eDryRun`, as the other setters.
- The rows of the output after the move of a deep decrease of
  `NuclearUnitBlock` take the threshold on the side that tightens each
  row, `min{ p~_t , P^mx_t }` after a deep decrease and
  `max{ p~_t , P^mn_t }` after a downward step that is not deep, and so do
  the rows (45') of the output before the move: the threshold clipped to
  `[ P^mn_t , P^mx_t ]` on both sides did not count a deep decrease forced
  by a threshold above the maximum power (e.g., lowered by the
  availability), and counted one where none can be, with a threshold below
  the minimum power, when the cost of a deep decrease is negative.
- With a `NuclearUnitBlock` on before the horizon, whether `L^M` may bind
  takes the initial output into account, which may be above the maximum
  power of every instant: before, a modulation from it could have more
  steps than `L^M` in the dynamic programs and in F5-F7, whose value was
  then below the optimum; the dynamic programs load the rules again when a
  change of `InitialPower` or of `InitUpDownTime` changes it.
- A change of `dblDomEps` asks the dynamic programs to run again; before,
  `compute()` returned the schedule and the bounds of the run with the
  old error.
- The rollout of `ThermalUnitExtDPSolver` is built, with the cost-to-go of
  its bound, as soon as an instant has more than `intWCtgMinStates`
  states, also when no incumbent exists yet (before, only once staying off
  or holding the output gave one, i.e., not at all before an instant fixed
  on or off late in the horizon), and it does not shut down where the
  minimum down time would cover an instant fixed on.
- The cost of a schedule that bounds the states of
  `ThermalUnitExtDPSolver` (the previous one, the rollout) charges the
  shut-down at 0 of a unit on before the horizon with its sign, as the
  dynamic program does; before, a negative cost was taken as 0, and the
  value of an incumbent used as the solution was above that of its
  schedule.
- The Solution of the dynamic programs of `NuclearUnitBlock` is the one
  the Block gives of the schedule written in its `Variable`
  (`is_get_Solution_physical()` false), of the same shape as those of the
  Block, with which it can be summed.
- `NuclearUnitBlockSolution::write()` writes back the start-up and
  shut-down indicators and the `Variable` of the tiers of the base class
  after it derives the `Variable` of the rules
  (`ThermalUnitBlockSolution::write_indicators()`): before, deriving them
  overwrote those of the `Solution` with the ones of the commitment, so
  that a convex combination of schedules violated the rows of the
  start-ups; and its `clone()` and `scale()` keep the `Variable` of the
  tiers.
- A `NuclearUnitBlock` with costs of the rules made negative through the
  `Objective` is read back from the file that `serialize()` writes:
  `check_data_consistency()` no longer refuses negative costs of the
  rules, which the setters still do.

- Whether a downward step of `NuclearUnitBlock` may be a deep decrease is
  `NuclearRules::may_be_deep()` also in the refusal of F2, F3a, F4 and F2A,
  in the rows `dd_t <= d_t` of `TightRules` and in the rows of the deep
  decreases of F1, as in the dynamic programs: before, a
  `ModulationDeltaRampDown` above `DeepDecreaseGradient` by less than the
  tolerance 1e-9 (e.g., after a round trip through a file) was refused by
  those formulations, and the row `dd_t <= d_t` was missing where the
  dynamic programs take a stable step as not deep, so that a negative cost
  of the deep decreases could be taken there.

- `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` keep in view the
  `get_*_par()` by name, which those by index they redefine hid when the
  class is the static type of the call, and their `using` of `set_par()`
  names their direct base `ThermalUnitDPSolverBase`; `NetworkBlockSolution`
  keeps in view the `Solution::serialize()` it does not redefine

- `UCBlock::get_replicate_linearization()` takes the minimum over one copy
  of the unit also with fewer copies than `UCBlock::kMinReadCopies` (1e-6),
  as with 0, and throws if the `BlockConfig` gives no `Solver` for the
  copy: before, it read the sum off the solution, where the `Solver` may
  have zeroed the terms of the unit (HiGHS 1.16.1 zeroes those below 1e-9),
  and the derivative was 0. A Bundle on an `InvestmentBlock` whose first
  trial point had 1e-10 copies of a unit stopped there, with no investment.

- A change through the `Objective` with a quadratic coefficient of a
  `Variable` of the costs of the rules of `NuclearUnitBlock`, or with a
  coefficient of the deviation from the reference schedule other than 1,
  or with one of a `Variable` that is not in the `Objective`, is refused
  before any of its sections is folded into the data, and the `Objective` is
  given back the coefficients of the physical representation: before, the
  sections before it were taken, with their `Modification`, while the
  `Objective` kept the refused coefficients.
- `ThermalUnitBlock::set_startup_costs()` in a dry run of the physical
  representation leaves the start-up costs as they are also when they are
  absent, where before it wrote them as zeros.
- The `Modification` of the initial up/down time of `ThermalUnitBlock`
  (`ThermalUnitBlockMod::eSetInitUD`) also concerns the `Objective`, whose
  coefficients of the start-up tiers it changes.
- In 3bin and T a change of the costs of the start-up tiers through the
  `Objective` with coefficients that are not integer is taken: the
  coefficient of each `Variable` of a tier was compared with the cost of
  the tier less that of the last one, which in floating point need not
  give the coefficient back, and the change was refused.
- A change through the `Objective` that the costs of the tiers refuse
  gives the `Objective` back all the coefficients of the physical
  representation, also those of the other sections of the same
  `Modification`, which before kept their change while the data and the
  `Solver` did not have it.
- `ThermalUnitBlock::is_feasible()` checks every group of `Variable` and of
  rows of the `Block`, the `BoxConstraint` included, and those of a derived
  class: that of
  `NuclearUnitBlock`, which listed them by hand, left out the start-ups per
  week, the starts of the downward modulations and the deep decreases done
  in a modulation, so that a schedule violating them was feasible.
- The `Objective` of a `ThermalUnitBlock` with `Variable` that others
  append to it, as `LagBFunction` does with those of a relaxed row that are
  not there: the sections of the unit, and the costs of the rules of
  `NuclearUnitBlock`, are found at the indices that `generate_objective()`
  gave them, where before the costs of the rules were read from the end of
  the `Objective`, hence from the wrong `Variable`; a change of the
  coefficients of the appended ones is left to the abstract representation,
  and the dynamic programs, which could not price them, refuse to run by
  `std::logic_error` as long as the `Objective` has them, whether they were
  appended before or after the `Solver` was registered, and run again once
  they are removed, where before they ignored them.
- `ThermalUnitBlockSolution` saves the `Variable` that pay the start-up
  tiers, as it does the start-up indicators, so that a fractional point
  written back has them; the tiers and the path of the arc formulations are
  derived from a commitment integer up to 1e-5, the integrality tolerance of
  a `:MILPSolver`, rather than 1e-6.
- In F2, F3a, F4 and F2A of `NuclearUnitBlock` the output before a
  shut-down at 0 is the initial power, `pi^sd_0 <= min{ SD_0 , p_{-1} } w_0`,
  as in the copies of `RunRules`: the shut-down limit allowed a cheaper
  fractional shut-down, and F2 could be weaker than F0 and JZ.
- F4 with the deep decreases counted once has the starts of the downward
  modulations, so that its rows (31) are those of F2, and not the weaker
  ones of a formulation without them.
- The check of the `Subset` of a change of the `Objective` refuses the
  index of the number of its `Variable`.
- The documentation of the cost-to-go `W` of the dynamic programs says that
  it keeps the minimum down time of a shut-down (`ThermalUnitExtDPSolver`,
  `ThermalUnitDPSolver`), that of the buffers of `ThermalUnitExtDPSolver`
  that they are moved, not swapped, that `ThermalUnitExtDPSolver` does not
  use `intMaxThread`, and that `start_up_tier_objective()` is empty in
  3bin and T also when the cold delay is not above the minimum down time.
- The boxes of `test/UCBCfg-balance.txt` have their width.

- A change of the costs of the start-up tiers through the `Objective` that
  `set_startup_tier_costs()` refuses (costs decreasing with the delay, a
  tier whose `Variable` get different costs, the last tier in 3bin and T)
  is refused before anything changes, and the `Objective` is given back
  the coefficients of the current costs: before, it kept the change, which
  the data and the `Solver` did not have.
- `NuclearUnitBlock::set_solution()` takes the band of an output, and the
  end of a modulation at the last instant, up to the integrality tolerance
  of a `:MILPSolver` (1e-5, relative): a schedule whose output was below
  the minimum power, or short of the full ramp, by that much got no band,
  or a wrong one, in the derived solution.
- The documentation of the bound of `ThermalUnitExtDPSolver` has the least
  tier in the cost of a start-up, as the code.
- `ThermalUnitDPSolverBase::process_modifications()` releases the spinlock
  of the queue of the `Modification` also when the processing throws, and
  keeps the queue, which the next call processes again: before, every
  later `Modification` of the `Block` waited for the spinlock forever.
- A change of the costs of the operating rules of `NuclearUnitBlock`
  through the `Objective` on a channel issues the `NuclearUnitBlockMod` of
  the costs on that channel (`objective_tail_change()` gets the `ModParam`
  of the change), while before it was issued at once, outside the
  `GroupModification` of the channel.
- In 3bin and T, a change through the `Objective` of the coefficient of the
  matching variable of a unit off before the horizon whose off run is in
  the last tier is refused, as `start_up_tier_objective()` does: it moved
  the cost of the last tier for the dynamic programs only, the start-up
  variables keeping the old one.
- The documentation of `NuclearUnitBlock` says that F2A, too, needs
  `ModulationDeltaRampDown` not larger than `DeepDecreaseGradient`, as its
  message does, and that with `TightCuts` F2, F3a and F3b need a
  `:MILPSolver` that separates the dynamic constraints.

- `NuclearUnitBlock::generate_abstract_variables()` checks the bits of the
  formulation of the rules (`check_form_bits()`) before generating anything,
  so that a combination it refuses leaves the `Block` as it was: before,
  the variables of `ThermalUnitBlock` were generated and the `Block` taken
  as generated. `is_feasible()` checks the rows (68), (68') and (70) too.
- The dynamic programs of `NuclearUnitBlock` and its formulations on the
  label graph (F5, F6, F7) allowed, with `DeepDecreasesPerDay` at least 2,
  one deep decrease more than the limit in a day that ends with a run of
  deep decreases: `NuclearRules::on_moves()` counted the deep move on the
  counter of the other moves, which `canon()` may have set to 0 already.
  The unit test has two cases with a known optimum, by the steps of a
  downward modulation and by stable instants, checked against every
  formulation and the enumeration of every schedule; no instance of the
  data has such a day (the units of EDF, with 2 a day, have no deep stable
  instant and count the deep decreases once per modulation).
- Every formulation of the operating rules of `NuclearUnitBlock` is exact
  for costs of the rules of any sign, which a decomposition writes in the
  `Objective`, whether a deep decrease is counted at every instant or once
  per downward modulation: the rows (68') bound h_t from below and forbid a
  second deep decrease in a downward modulation that has had one, the rows
  (70) bound delta_t from above with the indicators of (29)-(31) also with
  `DeepDecreaseCount` 0 (group `DeepBound_Nuclear`), and the rows (14') of
  the default formulation make s^-_t the start of a downward modulation
  (s^-_t <= d_t, s^-_t <= 1 - d_{t-1}). With a gradient of 0, F1, F1T, F0,
  JZ and the bit `DeepByF1Rows` counted a deep decrease at a start-up at
  the output 0 and at an upward step that leaves the output unchanged,
  which no move of the dynamic programs has: (70) has
  delta_t + m_t - d_t + v_t <= u_t in place of delta_t <= u_t. The unit
  test compares eight formulations with the enumeration under signed
  costs, with the gradient and the minimum power 0 too.
- `NuclearUnitDPSolver` and `NuclearUnitExtDPSolver` read the operating
  rules under the read lock under which they read the thermal unit, through
  `ThermalUnitDPSolverBase::load_extra_parameters()` and
  `load_extra_fixings()`, instead of a second one.
- The dynamic programs of `NuclearUnitBlock` are exact for costs of the
  operating rules of any sign, which a decomposition folds in through the
  `Objective`: with `DeepDecreaseCount` 1, a downward modulation that has had
  its deep decrease dominated one that has not only if no cost of a deep
  decrease is negative, and the labels now compare the bit `g` by equality
  otherwise (`NuclearRules::deep_cost_nonneg()`), the Solvers reloading the
  rules when the sign changes; the domination with the offset
  `c^{s-}_{t+1}` uses a negative offset too. The unit test compares the
  dynamic programs with the enumeration of every schedule on random signed
  costs.
- `ThermalUnitExtDPSolver` bounds the states with the tolerance of
  `ThermalUnitDPSolver`, `1e-9 ( 1 + |U| + sigma )`, and keeps the schedule
  of its incumbent, which it returns if the rounding cuts every schedule as
  good, instead of a worse one or `kInfeasible`.
- The formulations of `NuclearUnitBlock` admit a deep decrease where the
  ramp down exceeds the gradient by more than `1e-9`, as the dynamic
  programs do (the row of `kappa_t` and the split of F2).
- `NuclearUnitBlockMod::print()` prints the types of `ThermalUnitBlockMod`
  it used to leave out.

- The setters of the costs of the operating rules of `NuclearUnitBlock`
  (`set_down_modulation_costs()`, `set_deep_decrease_costs()`,
  `set_down_modulation_start_costs()`) refuse a negative cost by
  `std::invalid_argument`, a `std::logic_error`, naming the method and
  changing nothing, as the netCDF input already did: s^-_t and delta_t are
  bounded only from below, and a negative cost made the MILP differ from
  the dynamic programs. A coefficient changed in the `Objective`
  (`objective_tail_change()`) is still folded in whatever its sign, since
  the prices of a decomposition make it negative (`PrimalProximalHeur` and
  `LagrangianDualRelaxationSolver` on `smspp_nuclear_rules.nc`), and the
  dynamic programs are then the exact solvers of the unit.
- `NuclearUnitRules` takes the new minimum up and down times of
  `ThermalUnitBlock::set_min_up_down_time()`, which space the start-ups in
  `NuclearRules::canon()`: with the old ones the counters of the start-ups
  of the day and of the week could be dropped while still binding.


- The changes of the costs of the downward steps and of the deep decreases
  of `NuclearUnitBlock` are issued as `NuclearUnitBlockMod`, which the
  dynamic programming Solvers of the unit read, rather than as
  `ThermalUnitBlockMod`, which they did not take as a change of the costs.

- the documentation of the factory of `NetworkBlock::NetworkData` no
  longer tells to register a class name with parentheses by
  `SMSpp_insert_in_factory_cpp_0`, which pastes the name into that of its
  force-load function, but points to the `_t` macros for a template

- `NuclearUnitExtDPSolver` with `intWCtg` 2 no longer misses the optimum
  of a nuclear unit after some rounds of changes of its costs (by 2.4e-4
  on a unit of 48 instants): the sliding minimum of the dynamic
  programming Solvers of `ThermalUnitBlock` shifted whole a piece of the
  value function that ends within 1e-12 of its minimiser, a sliver that
  the rounding leaves where two pieces meet, which then overlapped the flat
  part of the result, and on overlapping pieces the domination of the
  states, which walks them in order, removed from a state a part of its
  domain that holds the optimal schedule; the pieces are cut at the
  minimiser exactly, which concerns `ThermalUnitExtDPSolver`, the economic
  dispatches of `NuclearUnitDPSolver` and the cost-to-go of
  `build_ramp_ctg()`, and the unit test has the case of a sliver on either
  side of the minimiser

- the DP solvers of a `ThermalUnitBlock` read the data that the
  `Modification`s change under the read lock of the `Block`

- in the DP formulation (3) of `ThermalUnitBlock` with reserves, every run
  has its own primary and secondary reserves (`pr_h_k_thermal`,
  `sc_h_k_thermal`, summed into those of the unit by
  `Eq_Reserve_Const_Thermal`), bound by the fractions of its power
  (`PrimaryRho_DP_Thermal`, `SecondaryRho_DP_Thermal`) and written in its
  rows of minimum and maximum power and of ramp, also in the restricted
  formulation: the rows of the reserves on the commitment and the output
  of the unit alone left a continuous relaxation weaker than the convex
  hull of the schedules (below the optimum on 166 of 300 random units with
  priced reserves, while now on none), so that the S2DW master went below
  the value of `ThermalUnitDPSolver` and the bundle stopped at an inexact
  oracle; the optimum is unchanged, as are the formulation without
  reserves and the other formulations

- `NuclearUnitDPSolver` (and the `NuclearUnitExtDPSolver` that uses the
  same bound) no longer prunes the optimal schedule with `intBoundPrune` 1
  or 2 when a start-up is capped at the minimum power, or an instant has
  equal minimum and maximum power: the cost-to-go with the labels kept
  such a single point as an empty domain, and hence was not a lower bound;
  the unit test has the unit where it showed as the case "nuclear, bounds"

- `ThermalUnitBlock::set_solution()` leaves as they are the start-up and
  shut-down variables that the initial state fixes, instead of writing on
  them the value derived from the commitments, which a point that is not
  feasible, e.g., the one that `Block::is_sol_feasible()` writes back, can
  make different from the fixed one, so that `ColVariable::set_value()`
  threw

- a fixed Variable that the dynamic programming Solvers of `UCBlock` do not
  support is refused with the name of the class of the Solver in the
  message (`NuclearUnitExtDPSolver::load_fixings: ...`), in place of
  `ThermalUnitDPSolver: ...` whatever the Solver, and the read lock of the
  Block taken by `ThermalUnitDPSolverBase::load_common_parameters()`,
  `ThermalUnitDPSolverBase::load_fixings()` and
  `NuclearUnitRules::load_parameters()` is released by a guard however
  they end, as `NuclearUnitRules::load_fixings()` did

- the allowances for the rounding of the cost-to-go of
  `ThermalUnitDPSolverBase::build_ramp_ctg()` (with and without the labels)
  and of the completion bound of `ThermalUnitExtDPSolver` take the terms
  of the functions that the recursion combines from their coefficients at
  the ends of their domains [see `coef_mag()`], in place of the absolute
  values of their minima, which may be much smaller than the terms whose
  rounding they carry; the bounds are lowered by a bound on their rounding

- `ThermalUnitDPSolverBase::is_dominated_by()` takes the minimum of the
  difference of two pieces at its vertex whenever its quadratic
  coefficient is positive, in place of above `1e-12` (below it the
  endpoints alone were checked), so that no tolerance on the curvature
  enters the domination of the states

- `ThermalUnitBlock` takes the default of `ShutDownLimit[ t ]`, which caps
  the power at `t - 1`, from the operational minimum power at `t - 1` (at
  `0` for `t = 0`, where it caps `InitialPower`), and checks a given one
  against the operational bounds of `t - 1`, in `deserialize()`,
  `set_availability()` and `set_maximum_power()`, in place of those of `t`:
  a unit unavailable from `t` on could not shut down at `t`, and had to be
  off already at `t - 1`; the formulations and the dynamic programming
  Solvers read the same limit

- `NuclearUnitBlock::set_solution()` and `NuclearUnitExtDPSolver` give the
  indicators of a deep decrease (`deep_low`, `deep_drop`) values that
  satisfy the rows DeepLow, DeepDrop and DeepLink: where the unit is on and
  the power is both under the threshold and dropping by more than the
  gradient, but not both by more than the tolerance, only the indicator
  whose condition holds by more (relative to the threshold or to the
  gradient) is 1, while before both were and DeepLink was violated

- `ThermalUnitExtDPSolver` and `NuclearUnitExtDPSolver`: the pointwise
  trimming of a state keeps the parts of its domain where it is better by
  any amount, the test taking the minimum of the difference over each
  segment instead of its value at the midpoint (which removed a state better
  by far at the ends of a segment where the other was nearly tangent from
  above), with a tolerance of 1e-12 instead of 1e-9 relative to the
  cumulative cost; and it keeps a sliver of the domain where the dominating
  state is not defined down to 1e-12 instead of 1e-9

- `NuclearUnitExtDPSolver` judges whether the maximum length of a modulation
  binds on a unit without bands from the highest maximum power and the
  lowest minimum power of the horizon, instead of from the widest range of
  a single instant, which with time-varying bounds let a modulation take
  more full-ramp steps than the rule allows

- `ThermalUnitDPSolver`: a unit on before the horizon whose ramp from
  `InitialPower` leaves no output within its bounds at 0, or a start-up
  limit below the minimum power, makes the runs that start there
  infeasible, instead of the inverted domain being clamped and the sweep
  going on (data that the formulations refuse, but that a dynamic programme
  alone was given)

- `ThermalUnitExtDPSolver` and `NuclearUnitExtDPSolver`: the value of the
  shut-down at an instant is read before the domination of the states of
  that instant, since the shut-down limit caps the reserve band of each
  state by a different amount, and a run of one period dominated by a
  longer run with a wider band could be the cheapest to shut down

- the covering subdivision of the residual-ramp transition of the dynamic
  programmes halves an interval with an end that no move reaches, instead
  of dropping it with its reachable part

- the dynamic programmes cap the start-up limit at the operational maximum
  power, as the rows do, and do not take the cost of a spinning reserve
  that the unit does not have from a Modification, which made every on
  node go through the slower residual-ramp transition

- the T formulation states in int the condition of its Bound 5 on the
  minimum up time, which was computed in unsigned and wrapped around for a
  minimum up time of 1 (the row was and is not generated then)

- the balance rows of the networks asked by bit 0 of the
  `SimpleConfiguration< int >` of the static `Variable`s are in `UCBlock`
  whatever the order of the `Solver`s: `UCBlock::set_BlockConfig()` asks
  the `NetworkBlock`s already, since one whose `Variable`s were generated
  before being asked (by the inner `Solver` of a `LagrangianDualSolver`
  attached first) kept its node injections and its own balance rows

- `UCBlock::static_initialization()` registers the methods only at its first
  call, as `Block::static_initialization()` recommends, the method being
  called again for each derived class that does not redefine it

- `ACNetworkBlock::generate_dynamic_constraints()` does not add again a
  McCormick cut that is already among the dynamic ones, which it did when
  the Solver imposed it up to a tolerance looser than that of the
  separation; the tester separates twice at the same point
- the unit Blocks register `replicate()` and `resize()` with the pointer to
  the member, with no braces around it, and `ThermalUnitDPSolver` and
  `ThermalUnitExtDPSolver` give their status with no conditional between two
  enumerations

- the unit test of the round trip of a unit or a network through an image
  compares the image of the copy with that of the `Block` by their content,
  as the other round trips do, rather than byte by byte, which failed now and
  then with the netCDF-C and HDF5 of MSYS2, whose images of the same content
  may differ in the bytes that the libraries leave unwritten

## [0.12.0] - 2026-11-16

### Added

- the unit test checks the Solution of a `DCNetworkBlock` with a priced
  network and a line whose flow cannot be negative, also through netCDF,
  and the pricing of a network whose abstract representation was generated
  with no priced line

### Changed

- `DCNetworkBlock` generates the auxiliary variable `V_l >= | F_l |` of the
  network cost, and its two rows `power_flow_relax_abs`, only for the
  lines whose flow can be negative (`MinPowerFlow` < 0): on the other lines
  `| F_l | = F_l`, and the cost goes on the flow. On a sector-coupled
  network with 348 lines, 43 of which can have a negative flow,
  those rows were about 40% of the rows. `get_auxiliary_variable()` has
  one element for each such line, in the order of the lines, and
  `set_auxiliary_variable()` takes as many; the netCDF format of
  `DCNetworkBlockSolution` does not change, `AuxiliaryValue` keeping one
  entry for each line, the flow for a line with no auxiliary variable
- with the reserves in the rows of the T formulation (`TRes`),
  `ThermalUnitBlock` no longer writes the rows `Reserve_Const_Thermal`,
  which those rows imply; for this, in the ramp-down row at 0 of the
  T formulation of a unit on before the horizon the shut-down limit is
  capped by `InitialPower`, the output before a shut-down at 0. The
  optimal value and the continuous relaxation are those of before

### Fixed

- `nc4generator` uses `smspp_terminate()` of the core, with which it aborts
  with a message when `std::terminate()` is called with no exception, e.g.,
  by the destructor of a `std::thread` that can still be joined, where
  rethrowing the null exception crashed

- the installed module `smspp.ucblock` could not be imported, since its
  package gave the interface of the module the target of the library by its
  name in the build tree, which an installed package does not have

- an infinite bound, as that of a storage with no power limit, gives no
  term in the derivatives with respect to the size of a unit or of a line,
  whatever the dual of its row: `BatteryUnitBlock::get_kappa_linearization()`,
  on the bounds of the active power, also with a C-rate 0, and of the
  storage level, `IntermittentUnitBlock::get_kappa_linearization()`,
  `DCNetworkBlock::get_resize_linearization()` and
  `UCBlock::get_resize_unit_linearization()`, on the bounds of the node
  injections, gave `inf` or `nan` with the duals of the order of 1e-16
  that a Solver leaves on rows that bound nothing, and all but the first
  also with a zero dual
- an infinite bound stays infinite at kappa 0, as it does in the rows of
  `BatteryUnitBlock`, rather than being `nan` (0 times infinity): the power
  bounds of an `IntermittentUnitBlock` with no design, the flow limits of a
  `DCNetworkBlock` line with no design, and the bounds of the active and
  reactive node injections that `UCBlock` writes for a unit with an
  infinite power or reactive power
- an `IntermittentUnitBlock` with a design (`InvestmentCost` != 0) refuses
  an infinite `MaxPower` or `MinPower`, when it is read and in
  `set_maximum_power()`, and a `DCNetworkBlock` line with a design variable
  an infinite flow limit, when the rows are generated: the design multiplies
  them in its rows, where they were infinite coefficients

## [0.11.0] - 2026-11-03

### Added

- the bit `ThermalUnitBlock::TRes` (262144) of the formulation, only with
  the T formulation, puts the spinning reserves in the rows of the T
  formulation that bound the active power (the ramps, the minimum power
  and the maximum power rows (22)-(25)), which tightens the continuous
  relaxation with the same optimum; `has_reserves_in_T()` tells whether it
  is on

- `"BatteryUnitBlock::has_resize_feasibility_cut"` in the methods factory,
  a getter writing 1 if, after a solve that ended infeasible, the getters
  of the derivatives with respect to the sizes give the coefficients of the
  condition that feasible sizes have to satisfy, and 0 with the binary
  variables of intake and outtake, whose values they read

- the tester checks what each physical Modification says it changes
  (`changes()`) against what the change does to the model, written down in
  the tester, for every type of the physical Modification of every class of the
  module

- the nodes of the generators on a carrier c > 0 are the variable
  `GeneratorNode` of its group `Carrier_c`, indexed over the generators, -1
  where a generator has none, and can be omitted for a carrier with one
  node; `GeneratorNode` of the `UCBlock` then gives those of the
  electricity alone, and its form in two dimensions over the generators
  and the carriers is still read; `serialize()` writes the nodes carrier by
  carrier

- `UnitBlock::get_copies( generator )`, the weight of the Variable of a
  generator, which `HydroSystemUnitBlock` multiplies by the copies of the
  generator in its `HydroUnitBlock`: the `UCBlock` multiplies by it the
  fixed consumption in the right-hand sides of the node injection rows and
  the bounds of the node injections

- `UnitBlock::has_design()`, true if the unit has a design Variable of its
  own (a nonzero investment cost for a `ThermalUnitBlock`, a
  `NuclearUnitBlock`, an `IntermittentUnitBlock` and a
  `ConversionUnitBlock`, a battery or converter investment cost for a
  `BatteryUnitBlock`), and `UCBlock::has_design()`, true if a unit has one or
  a `DesignNetworkBlock` has a line to be designed, registered in the methods
  factory as the getter `UCBlock::has_design`, so that a Block holding a
  `UCBlock` can tell its design mode without knowing the class

- the makefiles build the C++20 module `smspp.ucblock` when `SMSppMOD` is
  not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or later [see
  `lib/makefile-mod` of SMS++]

- the unit test writes in netCDF the Solution of each kind of
  `NetworkBlock`, of a `DesignNetworkBlock` and of a `UCBlock` on three
  nodes, in the natural format and in the compressed one, with the
  `Configuration` of the files `*SolCfg-*.txt`, and reads it back: the
  Solution read back has to write in the Block what the one written writes
  and to write in netCDF what it was read from, on a horizon of one instant
  and of four, with lines with and without a cost, an `ACNetworkBlock` with
  no flow and an `ECNetworkBlock` of one interval and of two

- `ConversionUnitBlock`: a continuous design ("MaxCapacityDesign" >= 0)
  takes ramps and start-up and shut-down limits, written per unit of design
  with big-M terms in the commitment and in the start-up and shut-down
  indicators, as the extendable units with commitment of the energy-system
  models; and a unit with a design may be on before the horizon, being
  then built (the binary design is 1, the integer one at least the modules
  on before it) and, with a continuous design, of a capacity that covers
  its InitialPower

- `BatteryUnitBlock` takes an infinite `MaxPower` or `MinPower` also with a
  battery design: the rows of the power stay free on that side with no term
  in the design, as those of an infinite level already did, and an infinite
  `ConverterMaxPower` is no converter limit; a Store of PyPSA, whose power is
  only bounded by its levels and by its lines, is written so

- `HydroUnitBlock` reads the optional `ExactFlowToPower`, one entry per arc:
  a single-piece turbine whose entry is nonzero produces exactly the power
  of its piece, its row being the equality whatever the spillways, as for
  the hydro storage of PyPSA, where the water released without producing
  is a flow of its own

- `ConversionUnitBlock` registers `scale()` in the methods factory also as
  `ConversionUnitBlock::replicate`, the name under which a Block is sized
  by identical copies

- the unit test checks the boxes of the infeasible arcs on a unit whose
  run from before the horizon cannot pass a low availability, read with it
  and given it, and back, by `set_availability()`

- the unit test checks the caps (27) through the maximum powers of a run on
  two units with a varying availability, read with it and given it by
  `set_availability()`, whose continuous relaxation in the pt, DP, SU, SD
  and SUSD formulations is the integer optimum

- `ThermalUnitExtDPSolver::get_dp_stats()` returns what the last run of
  the dynamic program did: the on-states built, split by the trimming, kept
  and their pieces, the largest number kept at an instant, the pairs of
  states compared for the domination and how many of them removed a state
  or a part of its domain; these counters do not depend on the machine

- the documentation of `ACNetworkBlock` says which relaxation each value of
  the static variables `Configuration` gives: with 0 the SOCP relaxation of
  the bus injection model, a convex QCP whose quadratic rows are second-order
  cones; by default its strengthening, whose static rows do not restrict
  the voltage products, so that a solve that does not separate its McCormick
  inequalities (a continuous relaxation by a `:MILPSolver` with
  `intRelaxIntVars` 1) has the value of the SOCP relaxation

- the unit test solves a `UCBlock` on an `ACNetworkBlock` in the two
  relaxations, read from `test/ACBCfg-SOCP.txt` and `test/ACBCfg-QC.txt`,
  with a `:MILPSolver` that solves a convex QCP (GUROBI or CPLEX): two
  nodes and no line (each node an island, the known value), a line and a
  chain (radial, the cones tight at the optimum and the two values equal)
  and a triangle (the SOCP value not above the strengthened one)

- `DCNetworkBlock` accepts hyperarcs together with lines of nonzero
  susceptance, in the KIRCHHOFF, PTDF and CYCLE formulations: a hyperarc,
  whose susceptance must be zero, is a controllable flow that enters the
  network as injections at its start and end nodes, so that a meshed grid
  obeying the voltage law and the hyperarcs of a multi-energy system (say,
  a back-pressure CHP feeding an electric and a heat node) can be written
  in one network; the model of a network without hyperarcs, or with
  hyperarcs and no susceptance, is the same as before

- the unit test checks a meshed electric network with a congested line and
  a heat node fed by a hyperarc in the three formulations against an
  independent optimum

- `ConversionUnitBlock`, a unit with one commitment and several generators,
  each on its own node, coupled by an operating region given by bounds and
  rows proportional to the commitment: plants that convert energy among
  several carriers (combined heat and power, electrolysers, heat pumps with
  commitment), inputs being generators of negative power, with minimum up
  and down times, start-up and shut-down limits, ramps on combinations of
  the powers, spinning reserves deployed along directions given by the
  data, its netCDF format, setters with Modification and its Solution

- `ConversionUnitBlock`: the coefficients of the operating rows may change
  with the instant ("OperatingMatrix" with a first dimension indexed over the
  instants, as the other data), e.g., the coefficient of performance of a
  heat pump; a file with the matrix of old reads and behaves as before

- `ConversionUnitBlock`: a generator may deliver its power with a delay of
  some instants ("Delay"), the rows being written at the instant of
  operation; the power delivered at the first instants comes from the
  operation before the horizon ("InitialDelayedPower", 0 by default) and the
  power of the last instants of operation is delivered after it, unless the
  delay wraps around the horizon ("CyclicDelay"); the Solution saves the
  powers delivered after the horizon

- `ConversionUnitBlock`: a unit of N identical modules committed one by
  one ("Modules"), the commitment, start-ups and shut-downs being the
  numbers of modules, integer in 0..N, with the data of one module, the
  minimum down time rows written with N - u and the modules on before the
  horizon given by "InitialCommitment"; with N = 1 the rows are those of
  before

- `ConversionUnitBlock`: the design variable of the other units
  ("InvestmentCost", "MinCapacityDesign", "MaxCapacityDesign", with their
  sign convention): binary (the unit built or not, u <= N x), integer (the
  number of modules built, each committed by itself, u <= x and the
  minimum down time rows with x - u, exact and linear) or continuous (the
  capacity, the data being per unit of it, with the big-M relaxation of
  the product with the commitment on the largest capacity, documented as
  weak); its cost in the Objective, its setter and its value in the
  Solution

- `data/gen_multi_energy.py` writes the multi-energy instances (a combined
  heat and power plant as a `ConversionUnitBlock` and with hyperarcs, a
  meshed network with a heat node) and prints their known optima; they are
  in `multi-energy/` of the archive of `data/` from version 2026-10-12

- `data/gen_constant.py` writes two bus `UCBlock` whose own `Objective` has
  the constant term of the network (+1000 and -1000) and prints their
  optima by hand; they are in `constant/` of the archive of `data/` from
  version 2026-10-13, which is that of 2026-10-12 plus this folder

- `data/gen_conversion.py` writes the instances that pypsa2smspp makes of
  the committable links of its test networks, each a `ConversionUnitBlock`
  (a combined heat and power plant with ramps, a store, a meshed network, a
  heat pump whose COP changes over time, delays, modules, the modules built
  and a continuous design), and prints the optimum of PyPSA; they are in
  `conversion/` of the archive of `data/` from version 2026-10-14, which is
  that of 2026-10-13 plus this folder; version 2026-10-15 adds four of them,
  with a continuous design with ramps and start-up and shut-down limits,
  with a continuous design and with modules built on before the horizon,
  and with modules built for the InvestmentBlock form

- the commitment of a unit whose generators share it is exposed through one
  generator only, and the documentation of `UnitBlock::get_commitment()`
  says so

- the unit test checks `ConversionUnitBlock` against `ThermalUnitBlock` with
  one generator, against the multi-energy instances written with hyperarcs,
  on a meshed network with a heat node in the three formulations, its
  continuous relaxation against the optimum, its setters against a unit
  read afresh, its refused data and its round trip

- `json2nc4.jl` accepts `--nuclear-share` and `--bands-reserve` with
  `--nuclear-single`, which then writes the nuclear units of the fleet of
  `--nuclear --nuclear-share`, with the reserve participation of the data
  and bands as wide as that reserve, i.e., the units of the fleet as
  standalone files; the output of the other options does not change

- the unit test checks the continuous relaxations of the pt, SU, SD and SUSD
  formulations against the integer optimum on units on and off before the
  horizon, with both ramps, one or none, and the MILP of every formulation
  of a `NuclearUnitBlock`, with and without bands, against
  `NuclearUnitExtDPSolver`

- the unit test checks that a `compute()` of `NuclearUnitExtDPSolver` that
  throws leaves the Solver usable, its value after a change of
  `InitialPower` against a fresh unit, the rows that forbid a modulation
  step at a start-up instant and the tolerance of
  `NuclearUnitBlock::is_feasible()`

- `<class>::replicate` and `<class>::resize`, the names under which a Block of
  unknown class is sized through the methods factory, each registered on the
  protected method of the same name: `replicate()`, k identical copies, is
  `scale()` of `ThermalUnitBlock`, `NuclearUnitBlock`, `IntermittentUnitBlock`,
  `BatteryUnitBlock` and `ConversionUnitBlock`; `resize()`, kappa times the
  size, is `set_kappa()` of `IntermittentUnitBlock` and `DCNetworkBlock`, and
  sizes `BatteryUnitBlock` and the lines of `ACNetworkBlock` and
  `OTSNetworkBlock`. A unit takes a scalar, or a pair for a battery, a network
  a span over a range or a subset, and throws if the span is shorter than what
  it is asked to write. The model page (`UCBlockModel.h`) lists which classes
  register them and when they refuse

- the lines of `ACNetworkBlock` and `OTSNetworkBlock` are sized by
  `resize()`, their `set_kappa()` refusing as before: kappa scales only the
  rows of the flow limits, as a design variable does, and limits the
  switching of an OTS line to min(1, kappa)

- `<class>::get_resize_linearization` and
  `UCBlock::get_replicate_linearization`, the derivatives of the value with
  respect to kappa and to the copies of a unit, in the same forms as the
  setters. They throw if the rows are not generated, on a short span and on
  a missing index. After an infeasible solve, a derivative with respect to
  kappa is the coefficient of a feasibility cut; the derivative with respect
  to the copies, and that of a `BatteryUnitBlock` with binary intake and
  outtake, read the primal solution and give no cut

- `UCBlock::resize_unit`, `UCBlock::replicate` and `UCBlock::resize_line` size
  by name the units and the lines of a subset or a range, with the values in a
  span, so that a caller never reaches the sub-Block; the lines are numbered
  carrier after carrier, and the rows and the bounds of the node injections are
  rewritten once, after the last unit. The derivative of a unit adds the duals
  of those bounds, and `UCBlock::get_replicate_linearization` sums the duals of
  the linking rows of the unit, each times what the number of copies multiplies
  in that row, plus the cost of one copy; at zero copies it is the lower bound
  that a Solver finds on a mirror of one copy, so that the cut stays valid,
  the Solver being the one of the BlockSolverConfig in the extra
  Configuration of the BlockConfig of the UCBlock. The unit is scaled to 1
  and back to be mirrored, and the UCBlock drops what it says of it: the
  query changes no row and issues no Modification

- `BatteryUnitBlock::resize( kappa , conv_kappa )` and its derivative size
  the storage and the converter apart, registered with a pair of scalars and
  reached from `UCBlock::resize_unit` through spans; the form with one
  scalar is `resize( k , k )`

- the methods that the derivatives read:
  `DCNetworkBlock::get_resize_linearization( line )`, protected and virtual,
  which a derived network overrides to add the rows of its own that kappa
  enters, as `OTSNetworkBlock` does, and
  `NetworkBlock::get_node_injection_bounds()` and
  `ACNetworkBlock::get_reactive_node_injection_bounds()`, the rows of the
  bounds of the node injections

- the unit test sizes the units and the lines by name, on DC, AC and OTS
  networks and on a battery with a pair of sizes, and checks the derivatives
  against duals set by hand and against a solve, the bounds of the node
  injections that follow the sizes, written once per call, and the refusals

- the C++20 module `smspp.ucblock` (`src/UCBlock.cppm`), which exports every
  name that the headers declare at namespace scope and re-exports `smspp`,
  so that a source file can write `import smspp.ucblock;` in place of the
  `#include` of the headers; it is built with the CMake option
  `SMSpp_BUILD_MODULE`, as the target `SMS++::UCBlock_module`

- the energy carriers of `UCBlock`: "NumberCarriers" and "CarrierName",
  the carrier 0 being the electricity described by all the data as before,
  and for each other carrier the group "Carrier_c" with its "NumberNodes",
  its NetworkData and classnames, its "EnergyDemand" and its
  "PollutantZones"; a carrier with more than one node has one NetworkBlock
  per time instant, built by `UCBlock`, unless its group gives them as the
  carrier 0 does ("NumberNetworks" and "NetworkBlock_n", e.g., one
  `DesignNetworkBlock` over the horizon for a network whose lines have a
  design), and each carrier has the balance rows (1c) of its nodes [see
  `get_carrier_balance_constraints()`]; the UCBlockSolution saves the
  Solution of their NetworkBlock and the duals of (1c) with those of the
  carrier 0, in the group "Carrier_c"

- the outputs of the generators of a `UnitBlock`: `get_number_outputs()`,
  `get_output_carrier()` and `get_output_efficiency()`, by default the
  output `UnitBlock::kElectricity` with efficiency 1, otherwise read by
  `UnitBlock::deserialize()` from "NumberOutputs", "OutputCarrier" and
  "OutputEfficiency" (constant or per instant, the same for all the
  generators or one per generator, as the generators of a
  `ConversionUnitBlock`, each on the carrier of its port, need, the number
  of the generators being checked by `UnitBlock::check_outputs()`): the
  active power of a generator gives the efficiency of each output times
  itself to the carrier of the output, at the node of the generator on it,
  a negative efficiency being what the generator consumes, in (1), (1b) and
  (1c); the standard names `kElectricity`, `kHeat`, `kGas` and `kHydrogen`

- "GeneratorNode" indexed over the generators and the carriers, with -1
  where a generator has no node on a carrier (and, as before, not needed
  by a network with no generator at all); such a generator gives
  nothing to that carrier, and one with no node on the electricity is in no
  zone of the reserves and of the inertia; its emissions are counted at its
  node on the first carrier where it has one [see
  `get_generator_pollutant_zone()` and `get_storage_pollutant_zone()`]

- `UCBlock::set_energy_demand()`, with a flattened index over the nodes of
  all the carriers, which also changes the demand of the carriers other
  than the electricity, and the Modification type `UCBlockMod::eSetEnD`

- `UCBlock::for_each_balance_term()`, the terms of a unit in the balances
  of all the carriers, each with its coefficient per unit of scale, which
  is what the linearization of an investment in the unit needs

- "NumberGenerators", the new name of "NumberElectricalGenerators", which
  is still read

- `deserialize_local_dim()`, which reads a dimension of a group and not of
  the groups above it

- `data/gen_carriers.py`, the instances with the electricity, the hydrogen,
  the gas and the heat as carriers made of small PyPSA networks, whose
  optimum is the reference, and the back-pressure cases and the mesh of
  `data/gen_multi_energy.py` with the electricity and the heat as two
  carriers (`me_*_carrier`), also with the plant as the `ConversionUnitBlock`
  whose generators have their outputs on the electricity and on the heat
  (`me_*_unitcarrier`, the extraction-condensing case included); and
  `data/gen_conversion.py --carriers`, which writes the cases of the
  committable links of pypsa2smspp also with the gas, the electric and the
  heat buses as three carriers (`conversion/*_carriers.nc4`)

- the unit test of the carriers: the coefficients of (1c), the optimum by
  hand on one heat node, on a heat network and on a heat network given as
  one `DesignNetworkBlock`, the duals of (1c) as the prices of the carriers,
  a Solution without them written back, `set_energy_demand()`, the scale of
  a unit, the netCDF group and back, the
  pollutant zones of a unit with no node on the electricity, the outputs
  per generator of a `ConversionUnitBlock` and back, and the data that
  cannot be read

### Changed

- every setter of the data of the module takes them as a `MF_dbl_sp`
  (`MF_int_sp` for `set_init_updown_time()`), and is registered in the
  methods factory only in that form: the Range and Subset versions throw
  `std::invalid_argument` if the span is shorter than what is left of the
  Range or than the Subset, those of a single datum (the kappa constants,
  the initial powers and storages, the peak tariff, the investment cost) if
  it is empty; `UCBlock::set_carrier_demand()` takes the one value as a
  `double`

- the comment of `DCNetworkBlock::get_resize_linearization()` writes the
  factor `C^v` of the flow limits, which the derivative already applies,
  and says that every formulation of the network has those limits; the
  comments of `BatteryUnitBlock::get_kappa_linearization()` and of
  `UCBlockModel.h` no longer refer to InvestmentFunction for the change of
  variable of the battery

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the copies of a unit are the weights of its Block [see
  `Block::set_weight()`] instead of a scale factor of each class:
  `UnitBlock::replicate( k )`, which the methods factory reaches as
  `<classname>::replicate` as before, is `set_weight( k )`, and
  `UnitBlock::set_weight()` tells the `UCBlock` among the ancestors of the
  unit [see `UCBlock::weight_changed()`]. The Objective, the Variable and
  the rows of a unit are those of one copy, the Solver applying the weights,
  and the `UCBlock` multiplies by them only the constants the unit brings
  (the fixed consumption in the right-hand sides of the node injection rows
  and the bounds of the node injections); `UnitBlock::get_scale()` is the
  weight of the Variable, and "Scale" is still read, as both the weights,
  while `serialize()` writes the weights as the attributes of `Block`. The
  methods `scale()` of `UnitBlock` and of the units, their registrations
  `<classname>::scale`, `UnitBlockMod::eScale` and the rewriting of the
  coefficients of the rows of `UCBlock` and of the Objective of the units
  are gone; the DP Solvers of a `ThermalUnitBlock` report the value of one
  copy, and `UCBlock::get_replicate_linearization()` with 0 copies mirrors
  the unit as it is, with weights 1, instead of scaling it to 1 and back

- `UCBlockSolution::serialize()` writes the solutions of the units and of
  the networks (in the standard format) by way of `write_via_memory()`, in a
  time linear in their number

- `UCBlock::set_active_power_demand()`, when the demand is held by the
  `NetworkBlock`, makes one call to `NetworkBlock::set_active_demand()` for
  each `NetworkBlock` with all its entries, rather than one per entry, which
  for a `DesignNetworkBlock` went through all its sub-Block each time

- `OTSNetworkBlock` in the Standard and Elastic formulations generates the
  group `OTS_switching_bound`, the limit min( 1 , kappa ) of the switching
  variable of each line, also when every kappa is 1: its abstract
  representation has one more Constraint per line than in 0.10.0

- the Modification of the module say what they change to the constructor
  of `Modification`, since `changes()` is no longer virtual and returns
  that value, which whoever forwards them can refine with `set_changes()`

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- `ConversionUnitBlock::replicate` takes a scalar, like the other names that
  size a unit, instead of a slice

- the derivative with respect to the copies of a unit, and the pollutant
  rows rewritten after a scaling, take a time linear in the units

- the exception of `ThermalUnitBlock` when the cost of a Variable that is
  not in its Objective changes says so, and that the reserve variables are
  there only with a nonzero cost or when the objective Configuration of the
  BlockConfig asks for them, as a `LagrangianDualSolver` needs

- in the pt, SU, SD and SUSD formulations of `ThermalUnitBlock` (and of
  `NuclearUnitBlock`) the arc of a run that no power satisfies (its bounds,
  start-up and shut-down limits and ramps leave an empty interval at some
  instant, the runs whose economic dispatch the DP Solvers find
  infeasible) is fixed to 0 by its box "ArcBound_Const_Thermal", which
  update_rows() changes with the data; before, such a run could carry a
  fractional flow in these formulations, whose relaxation could then be
  below that of the DP one also with the SUSD formulation

- the maximum power rows (27) of the pt, SU, SD and SUSD formulations of
  `ThermalUnitBlock` (and of `NuclearUnitBlock`, which inherits them) carry
  by the ramps every maximum power met along a run, not only the start-up
  and shut-down limits: the cap of an instant is the least of the maximum
  powers of the instants of the run plus the ramps from them to it, which
  is tighter when the maximum power changes in time, e.g., with the
  availability, and the same as before with constant data; on 1312 random
  units with a varying availability the continuous relaxation of SU is
  below the integer optimum on 48 instead of 99, that of pt on 74 instead
  of 129

- the documentation of `ThermalUnitBlock` cites the SD and SUSD
  formulations from their published version (AIRO Springer Series 5, 2021)
  in place of the technical report R. 20-01 of IASI-CNR, whose rows have
  the same numbers in the two

- the bounding of `ThermalUnitExtDPSolver` may use a bound of a derived unit
  that depends on the label and on the output (`completion_bound()`, built
  by `prepare_completion_bound()` once more than 256 states are kept at an
  instant); `NuclearUnitExtDPSolver` gives the cost-to-go of a relaxation of
  its rules, computed backwards on a grid of the output, which keeps the
  stability, the lockout and the counter of the modulations of the day: the
  values are the same to the last digit, and on the subproblems of the
  Lagrangian duals without bands the dynamic program takes about half of
  the instructions it took

- `ThermalUnitExtDPSolver` prunes the on-states by bounds, as a
  branch-and-bound does: a state whose least value plus a lower bound on
  the cost of the instants that follow (each at least the smaller of 0 and
  the least cost of being on there) exceeds the cost of a feasible schedule
  already met (one that stays off from an off-state, or that keeps the
  output of an on-state to the end) is removed, which leaves the optimal
  value unchanged, and on the instances of the tests the value of each
  solve is the same to the last digit; the new virtual methods `min_move_cost()` and
  `can_hold()` give the derived units the cost of their moves and whether a
  label can keep its output, which `NuclearUnitExtDPSolver` implements. On
  the subproblems of a Lagrangian dual in which a nuclear unit stays off,
  the dynamic program keeps a few states instead of thousands at an instant

- the unit test checks the bounding on a nuclear unit with long modulations
  at prices at which it stays off: the value is 0 and no on-state is kept

- the domination of `ThermalUnitExtDPSolver` compares a state only with the
  states whose label dominates its own and whose domain meets its own, the
  answers of `label_dominates()` being asked once per pair of labels, and
  kept until the parameters are loaded again: the states kept and their value functions are those of before,
  and the cost of the pruning is no longer that of all the pairs of states
  (on a unit with long modulations, the domination took 96% of the time and
  the decoding of the labels alone 43%)

- the documentation of `UCBlock` and of the model describes nodes of any
  carrier (heat, gas) with their units, lines, zones and pollutant budgets,
  instead of saying that units producing heat are not modelled

- in a network with hyperarcs and lines of nonzero susceptance,
  `DCNetworkData::get_end_line()` holds the (first) end node of every line,
  and `DCNetworkData::get_line_efficiency()` returns 1 for a line of nonzero
  susceptance instead of throwing; a hyperarc with nonzero susceptance is
  refused by `DCNetworkData::deserialize()`

- the instances of `data/` are downloaded and extracted by the targets
  `download_uc_<fmt>` and `extract_uc_<fmt>`, written as in every module
  that keeps its instances in the Package Registry, and the marker of the
  extraction carries the format in its name, so that a tree extracted
  before extracts once more

- the single-bus thermal instances (`tools/json2netCDF/instances_singlebus`
  and the `UC_singlebus` data) start from an initial state
  consistent with the demand and the reserve at instant 0: the units are
  committed in merit order while their minimum powers fit the lowest load net
  of the reserve of the first day, each holds an output with one ramp of room
  on both sides, and the others are off long enough to start at once; with the
  reserve, the secondary requirement is capped so that the reserve plus the
  change of the load in one instant fit within 0.7 times the one-instant ramp
  of the fleet; every thermal instance with the reserve is feasible over its
  horizon

- the nuclear single-bus fleets (`UC_singlebus-nuclear`, built by
  `gen-nuclear-uc`) are made of nuclear and thermal units: the largest units,
  whose capacity is at least 45% of the fleet's, are `NuclearUnitBlock` and
  the others `ThermalUnitBlock`, which balance the load around the nuclear
  output; the low and the high band of a nuclear unit are as wide as the
  primary plus secondary reserve it offers at full output, rather than 30% of
  its range, and its longest modulation no longer binds (it was 8 instants),
  the length of a modulation being set by the ramps and the bands; every
  instance of a day is feasible. `json2nc4.jl` has the options
  `--nuclear-share`, `--bands-reserve` and `--mod-length 0` for this

- `json2nc4.jl` keeps the band breakpoints and the deep-decrease threshold of
  a `NuclearUnitBlock` at least a tenth of a ramp away from a whole number of
  ramps from the minimum and the maximum power, and the standalone units it
  writes enter the horizon on at their minimum power whatever the initial
  state of the fleet they are taken from, so that the standalone units of
  `1UC_Data/nuclear` differ from the previous ones only in those thresholds

- the ramp rows of the DP formulation of `ThermalUnitBlock` find the power
  of the previous instant of the run and the commitment of the run without
  scanning all the powers and all the runs for each row (the same rows)

- the minimum power, maximum power and initial perspective cut rows of the
  DP formulation of `ThermalUnitBlock` find the commitment and the cut
  variable of the run without scanning all the runs and all the cuts for
  each row (the same rows)

- the NetworkData and the NetworkBlock read their dimensions from their own
  group only [see `deserialize_local_dim()`]: a "NetworkBlock_i" group
  with its demand alone no longer takes the "NumberNodes" of the UCBlock
  for a NetworkData of its own, and the network of a carrier cannot take
  the "NumberLines" of the electricity

- the balance rows (1), (1b) and (1') are written and updated by one
  function of their terms [see `UCBlock::balance_terms()`], and a
  commitment Variable whose fixed consumption is 0 at an instant is no
  longer in the row of that instant with more than one node

- `UCBlockSolution::serialize()` writes the solutions of the units stacked
  in the group `UnitBlock`, one stack per type of unit, and those of the
  networks in the standard format stacked in the group `NetworkBlock` when
  all of them are there [see `write_stacked()` of SMS++], which
  `deserialize()` tells apart from the compressed format; the groups
  `UnitBlock_i` and `NetworkBlock_t` are still read

### Fixed

- the dynamic programming Solvers added nothing of a piecewise function to
  a point at the right end of its domain, so that the shut-down cap of the
  reserves was lost when the output at the last instant before a shut-down
  could only be that cap, as from InitialPower with the window of the
  modulation of a NuclearUnitBlock: NuclearUnitExtDPSolver then counted a
  reserve that the unit cannot hold

- the Subset version of `DesignNetworkBlock::set_network_cost()` sorted an
  unordered Subset without the values, which then went to the wrong lines,
  and the Range versions of `set_active_demand()` and `set_network_cost()`
  of `DesignNetworkBlock` did not restrict the Range to the nodes and the
  lines there are

- the unit test copies the one value of the data of a battery given once
  before assigning it to both instants: `assign()` was given a reference into
  the vector itself, which it does not allow, and with the libc++ of macOS
  the data of the battery with a design were zeros

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- `UCBlock::get_replicate_linearization()` counts the cost of one copy with
  the weight of the `UCBlock` within the Block whose Solver gave the duals,
  which the duals carry too, and so does the copy of a unit with no copies:
  in a `TwoStageStochasticBlock` solved whole the cost was left without the
  probability of the scenario, and the derivative by copies was wrong

- the unit test solves the Solution of the formulations of a
  `ThermalUnitBlock`, whose cost is quadratic, and the `UCBlock` on an
  `ACNetworkBlock` with and without the bounds of the angles, whose
  Constraint are quadratic, with a `:MILPSolver` that solves them, which
  HiGHS does not: where HiGHS was the only one (e.g., on macOS) the test
  stopped at the first and failed the others

- `UCBlock::is_feasible()` weighs the Variable of each unit with its copies,
  as the Solver does, the rows holding the coefficients of one copy, and
  checks also the reactive node injection rows and the balances of the
  carriers other than the electricity, which it did not

- `ThermalUnitBlock` takes the `BlockWeightMod` of its copies, which it
  refused as a `BlockMod` it did not know

- `DesignNetworkBlock::set_active_demand()` with a `Subset` that is not
  ordered sorted the subset but not the values, which went to the wrong
  entries; it now sorts them together, and goes through the sub-Block and
  the subset in one pass

- a `DesignNetworkBlock` over `ACNetworkBlock` forwards the reactive
  injections, their bounds and the reactive demand to its sub-networks,
  without which the `UCBlock` left out the reactive balance with no error

- `expected_dims()` and `expected_vars()` of the `UnitBlock`, of the
  `NetworkBlock` and of their `NetworkData`, and of `UCBlock`, are declared
  also with `NDEBUG`, as those of `Block` in SMS++, so that the virtual
  tables do not depend on it

- the C++20 module `smspp.ucblock` exports `deserialize_local_dim()` of
  `NetworkBlock.h`, which it did not since the function was added after the
  interface was written, and its global module fragment includes only the
  headers that no other one includes

- `test/makefile` links SMS++, which `lib/makefile-c` leaves out of
  `UCBckOBJ` for `libUCBck.a`: the test did not link

- a build of the module alone, with `find_package()`, fetches FastFlow,
  which `ThermalUnitDPSolver.cpp` includes and which an installed SMS++
  does not carry [see `cmake/FastFlow.cmake` of SMS++]

- `UnitBlock::serialize()` declares the efficiencies of the outputs with
  one entry per instant as an array, not as a function (the most vexing
  parse, which Clang 21 rejects)

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- `scale()` of `IntermittentUnitBlock`, `BatteryUnitBlock` and
  `ConversionUnitBlock` refuses a scale other than 1 on a unit whose design
  has more than one module (or, for the `ConversionUnitBlock`, with more
  than one module), as `deserialize()` does: the two are the same fleet,
  which a unit with both counts twice
- a Block written with `serialize()` and read back with `deserialize()` has
  all the data it was read with: `DCNetworkBlock` writes `Kappa` (when a
  constant of a line is not 1), `ThermalUnitBlock` the `ReferenceSchedule`
  and `FixToMaximum`, `BatteryUnitBlock` and `HydroUnitBlock` the
  `ReferenceSchedule` and the bounds of the reactive power, and
  `IntermittentUnitBlock` and `SlackUnitBlock` the bounds of the reactive
  power; the unit test writes each of them to an image, reads it back and
  checks that the image of the copy is the same

- `NuclearUnitBlock` expects `NumberPowerBands` and `OTSNetworkData` expects
  `SwitchingCost`, which `serialize()` writes and a read in Debug reported
  as unexpected. The round trip of the unit test checks that a Block expects
  what it writes, and writes a `LinearTerm` per instant for the thermal unit
  instead of reading past the end of a vector of one

- `DCNetworkBlockSolution`, `ACNetworkBlockSolution` and
  `BatteryUnitBlockSolution` read their values indexed over the lines, the
  nodes or the instants whatever their size, and a netCDF scalar gave one
  value, past which `read()` and `write()` went, running over the lines,
  the nodes or the instants of the Block: a scalar, which their format
  does not have, is refused by `deserialize()` with
  `std::invalid_argument`. A `UnitBlockSolution` with no
  "NumberGenerators" read a scalar into the first instant only, and the
  others were 0: it gives the same value to every instant, as it already
  did with "NumberGenerators". The data of the Blocks that are netCDF
  scalars were already the same for every line, node or instant; the unit
  test checks them on the networks, and that each of these values of the
  Solution is refused, or read, as a scalar

- the distribution factors of the HVDC lines that a `DCNetworkData` keeps
  were those of the instant only, and a `DCNetworkBlock` sharing it with
  another of the same instant (as those not in a `UCBlock`, all at the
  instant `Inf< Index >()`) but with another Tikhonov coefficient got the
  factors of that coefficient: the coefficient is part of what they are
  kept for (`DCNetworkData::was_DCDF_computed()` and `compute_DCDF()`
  take it, 0 by default), and the unit test checks the factor of each
  coefficient on a `DCNetworkData` shared in both orders

- an `ACNetworkBlock` with no "ReactiveDemand", or with no bound given on
  its reactive injections (as one that is not in a `UCBlock`), read past
  empty vectors when generating its constraints: the reactive demand is 0
  and the bounds not given are infinite, also on the other side of a bound
  given afterwards. The data with no default are refused with
  `std::invalid_argument` where they read past them before:
  "LineReactance" and "LineResistance", mandatory as documented, by
  `ACNetworkData::deserialize()` when there are lines, "LineRATEA" (with
  AC lines) and the data of the nodes by
  `ACNetworkBlock::generate_abstract_constraints()`, before generating
  anything; "LineMinAngle" and "LineMaxAngle" remain optional

- `HydroSystemUnitBlock::deserialize()` and
  `HydroSystemUnitBlockSolution::deserialize()` looked up each sub-group with
  `NcGroup::getGroup()`, which lists all the sub-groups at each call: they
  list them once, as `UCBlock` does

- the compressed format of the `NetworkBlockSolution` of several networks
  (that of a `UCBlockSolution` and of a `DesignNetworkBlockSolution`)
  dereferenced an absent (nullptr) Solution, which the natural format
  skips; the compressed format has no way to say that a Solution is
  absent, and `NetworkBlockSolution::serialize()` throws
  `std::invalid_argument` before writing anything

- `DesignNetworkBlock::get_Solution()` passed to its sub-Solution bit 0
  of its own `Configuration` and its bits from 3 upward shifted by 3, so
  that bit 3 (its compressed format) became bit 0 of the sub-Solution and
  they held their node injections also when bit 0 did not ask for them;
  only the bits from 4 upward are passed, as documented, and the default
  31 is documented as what it is (15 + 16, the sub-Solution with their node
  injections and their flows)

- `DCNetworkBlock::set_dual_prices()` was not the inverse of
  `get_dual_prices()` on a line with a design variable: the latter gives
  the sum of the dual values of the two sides of its flow limit (the upper
  row, and the lower row or the lower half of the bound), the former wrote
  the whole price on the bound, which a line with a lower row does not use,
  so that a `DCNetworkBlockSolution` written in the network did not read
  back its prices; the price now goes by its sign to the side that it
  belongs to, the upper row if it is nonnegative and the lower side
  otherwise, with 0 on the other side

- `DCNetworkBlock`, PTDF formulation of a network with lines with
  susceptance and HVDC lines that is not in a `UCBlock`: its instant is
  `Inf< Index >()`, the value that marks the distribution factors of the
  HVDC lines as never computed, hence they were never computed and the rows
  of the flows read an empty matrix (an Eigen assertion in Debug, undefined
  behaviour otherwise); the matrix, which has a row and a column per line,
  is read where it is instead of being copied for each line

- `NetworkBlockSolution::serialize()` wrote the node injections of a
  Solution of one instant, as that of each `DCNetworkBlock` of a `UCBlock`,
  out of the column of the instant instead of its row, reading past the
  array for every node but 0: the natural format of a `UCBlockSolution`
  held garbage, now it holds the injections

- `DCNetworkBlockSolution::deserialize()` wanted "FlowValue",
  "AuxiliaryValue" and "DualCost", which `serialize()` writes only when the
  Solution holds them: a Solution with no auxiliary variable (no line with
  a nonzero `NetworkCost`) or with no flow could not be read back in the
  natural format, and `UCBlockSolution::deserialize()` lost its
  `NetworkBlock` without a word; they are optional, as documented, a
  missing "NetworkBlock_<t>" group is a missing `NetworkBlock` as for
  `serialize()`, and one that is not a `NetworkBlockSolution` an error

- `ACNetworkBlockSolution`: the natural format wrote "ReactiveFlowTOValue"
  in place of "ReactiveFlowToValue" and read its three variables as
  mandatory; the compressed one wrote the reactive injections only with the
  reactive flows, and with the flows and no injection wrote on a null
  variable; `clone()` (and so `scale()`) lost the auxiliary variables

- `DCNetworkBlock::set_power_flow()` read past its argument on an
  `ACNetworkBlock`, whose flows are two per line (the "from" ones first)
  while a `DCNetworkBlockSolution` holds one per line: it writes the first
  `pf.size()` flows

- the compressed `DesignNetworkBlockSolution` read the node injections of
  its sub-Solution as its own, and once read could not be written again
  ("NodeInjection" defined twice)

- "EndInstant", an `NcInt`, was read in a `size_t` through `void *` by
  `NetworkBlockSolution` and `ECNetworkBlockSolution`, which is right only
  on a little-endian machine; it is read in an `int`

- reading a `UCBlockSolution` in the natural format was quadratic in the
  number of `NetworkBlock`, 301400 calls of `nc_inq_grpname()` for 548
  instants, since `NcGroup::getGroup()` lists all the sub-groups at each
  call: `UCBlockSolution::deserialize()`, `UCBlock::deserialize()` and the
  two of `DesignNetworkBlock` list them once, and the calls are 550

- `BatteryUnitBlock::get_converter_kappa_linearization()`, and with it
  `get_kappa_linearization()` when the converter follows the kappa, was NaN
  with an infinite `ConverterMaxPower`, the zero dual value of the free
  converter row being multiplied by the infinite power; the converter rows
  (10) of a battery with no design variable now exist only at the instants
  where the converter power is positive and finite, the second index of
  `get_converter_bounds()` running over these instants, so that no free
  row is handed to the Solver, and the two linearizations skip the other
  instants

- an infinite `MaxPrimaryPower` or `MaxSecondaryPower` of a
  `BatteryUnitBlock` gave the reserve bound (9) the right-hand side NaN at
  kappa 0 (0 times +inf), a row (9d) with an infinite coefficient of the
  design variable, and a NaN `get_kappa_linearization()` (the zero dual of
  the free bound times +inf): the bound is now +inf whatever kappa is, the
  row (9d) is free with no term in the design, and the zero dual gives no
  term, as for the other infinite bounds of the unit

- the bounds of the node injections of `UCBlock` follow a change of the
  power range of a unit also when no Solver is listening, a Solver attached
  later reading them stale otherwise: `UnitBlock::issue_unit_mod()` issues
  the Modification of a unit as usual if anyone reads it and passes it to
  the father alone otherwise, if it changes the power range, as `scale()`
  already did; the setters of `MaxPower` of `ThermalUnitBlock` and
  `IntermittentUnitBlock`, of the kappa of `IntermittentUnitBlock` and
  `BatteryUnitBlock`, of the data of `ConversionUnitBlock` and `scale()` use
  it, and the unit test checks the bounds also with no Solver attached

- `UCBlock` recomputes the bounds of the node injections after a change of
  `MaxPower` or `MinPower` of a `ConversionUnitBlock`, which left them as
  they were: each `UnitBlockMod` says by `changes_power_range()` whether
  its type changes a datum of those bounds, and `UCBlock::add_Modification()`
  asks that of every unit instead of listing the types of some classes; the
  unit test compares the bounds after each such change with those of the
  `UCBlock` read afresh from the changed data

- the Solution of a `DCNetworkBlock` holds the auxiliary Variable
  V_l >= | F_l | of the lines, which carry the cost of the flows
  when some line has a `NetworkCost`: without them, writing the Solution left
  those Variable at whatever value they had, so that a Solver keeping its
  solutions as Solution (e.g., `PrimalProximalHeur`) wrote back a point whose
  cost was not the one it reported; they are read, written, scaled, summed,
  cloned and serialized with the flows (the optional "AuxiliaryValue"), and
  `DCNetworkBlock::set_auxiliary_variable()` writes them

- the Solution of a `HydroSystemUnitBlock` holds that of its
  `PolyhedralFunctionBlock`, whose epigraph Variable carries the future cost
  of the water in the linearized representation: without it, writing the
  Solution left that Variable at whatever value it had, so that a Solver
  keeping its solutions as Solution (e.g., `PrimalProximalHeur`) wrote back
  a point whose cost was not the one it reported; the Solution is also
  deleted with its inner ones, and serialized in the optional group
  "PolyhedralFunctionBlockSolution"

- `ThermalUnitBlock` (and so `NuclearUnitBlock`) separated a perspective
  cut every time the point violated it, also when the same cut, on the same
  variable and at the same \check{p}, was in the Block already: in the
  callback of a multithreaded MILP a point comes back many times, and on a
  unit commitment of 10 units the 71461 cuts of a solve were 31175 distinct
  ones. A cut is now added only if it is not there already, the
  solver that has dropped it being the one that gives it again; and the
  group "PC_cuts_Thermal" is registered once, by
  `generate_abstract_constraints()`, where `generate_dynamic_constraints()`
  added one more group viewing the same list at each call, so that a
  solver reading the Block anew found each cut once per call made

- `DCNetworkBlock` and `ACNetworkBlock` accept a network of several nodes
  with no line (`NumberLines` 0, with none of the variables of the lines),
  e.g., nodes of different carriers coupled only by a
  `ConversionUnitBlock`, where they refused to generate their rows: every
  node is then an island balanced by its own units, in the PTDF, CYCLE and
  KIRCHHOFF formulations as in the AC one (the PTDF formulation writes then
  the node balances of a pure HVDC network, which it wrote only when some
  line had zero susceptance, while a change of the demand already looked
  for them); a network with lines gives the same model as before

- `ThermalUnitExtDPSolver` (and so `NuclearUnitExtDPSolver`) prunes a
  state whose domain is narrower than 1e-9 by comparing the values at that
  point: the steps of exactly the ramp that end at a bound of the output
  left there states of equal value up to the rounding, which the test piece
  by piece kept all, and whose number grew at each instant (more than 12 h
  on 5 of the 25 week-long e7 units of `1UC_Data/nuclear` with no reserve
  price); the optimal values are unchanged

- the maximum power rows of the pt, SU, SD and SUSD formulations of
  `ThermalUnitBlock` (and so of `NuclearUnitBlock`) cap every instant of a
  run by the start-up limit plus the ramps up from the start-up and by the
  shut-down limit plus the ramps down to the shut-down, the first and the
  last instant included, where only the limits were used: the two arcs of a
  run that reaches the end of the horizon, which describe the same schedule,
  had different caps at its last instant, and the continuous relaxations of
  the pt, SU and SD formulations could be weaker than that of the DP one; a
  cap below the minimum power is no longer raised to it, so that a run that
  the limits and the ramps make impossible at an instant is excluded there

- `ACNetworkBlock` without `LineMinAngle` and `LineMaxAngle` no longer reads
  out of empty vectors when its rows are generated: the angle differences
  are then not bounded, there are no rows `AC_angle_bounds_limit` and
  `AC_elem_bounds`, and the strengthened relaxation, which needs the
  bounds, is not generated unless a Configuration asks for it, in which
  case it is refused; one of the two variables without the other is refused
  when read (`ACNetworkData::has_angle_bounds()` tells whether they are
  there)

- `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` compute again the
  ramps they take for a unit without `DeltaRampUp` or `DeltaRampDown` when
  `InitialPower` changes, so that the move from a new `InitialPower` above
  every `MaxPower` is free, as in the rows

- `ACNetworkBlock` reads `LineMinAngle` and `LineMaxAngle` as MATPOWER
  does: a value at most -360 (respectively at least 360), or NaN, leaves
  that side of the angle difference unbounded, and 0 for both leaves it
  unbounded altogether (`ACNetworkData::get_angle_difference_bounds()`);
  the bounds of +-360 of the MATPOWER instances made the rows
  `AC_angle_bounds_limit` force the imaginary part of the voltage product
  to 0 and `AC_elem_bounds` its real part above the product of the minimum
  voltages, and 0 / 0 made the angle difference 0. A line with an unbounded
  side, or with a range of a whole turn, now has neither group, and one
  with a range wider than 180 degrees has no `AC_angle_bounds_limit` (no
  such row is valid there); two finite bounds in the wrong order are
  refused when read

- the bounds `AC_elem_bounds` of `ACNetworkBlock` are the exact ranges of
  the real and imaginary parts of the voltage product over the bounds of
  the angle difference and of the voltages: the bound
  `sin( max - min )` of the imaginary part cut feasible points for
  symmetric bounds wider than +-45 degrees, and the lower bound of the real
  part was wrong for bounds beyond +-90; the rows `AC_angle_bounds_limit`
  of a bound beyond +-60 degrees are written as
  `cos( phi ) s - sin( phi ) c`, valid beyond +-90 too

- the strengthened relaxation of `ACNetworkBlock` covers the AC lines whose
  bounds on the angle difference are both within +-90 degrees, where its
  envelopes are valid, and leaves out the others, instead of using the
  envelopes of any range for every line

- the elementary check of the flows of `ACNetworkBlock` no longer reads the
  name of a line out of an empty vector when the data have no `LineName`

- the row of `NuclearUnitBlock` that forbids a modulation step at a start-up
  instant (`NoStartUpModulation_Nuclear`) is `m_t + v_t <= 1`, as documented,
  and no longer the void `m_t - v_t <= 1`, which let the MILP take a step at
  a start-up that the dynamic program does not admit

- `NuclearUnitBlock::is_feasible()` checks the part of `ThermalUnitBlock`
  with the tolerance it is given, and no longer with the default one of
  `Block`

- `compute()` of `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` (and so
  of `NuclearUnitExtDPSolver`) releases the mutex of the Solver also when it
  throws, e.g., on a fixed Variable whose value the dynamic program refuses,
  and `NuclearUnitExtDPSolver::get_var_solution()` releases the lock of the
  Block likewise: the mutex stayed locked, and any other thread asking for
  the Solver waited forever

- `UnitBlock::serialize()` writes "ChangeIntervals", the name that
  `UnitBlock::deserialize()` reads, instead of "ChangeInterval"

## [0.10.0] - 2026-10-09

### Added

- `BatteryUnitBlock` has a kappa of its own for the converter
  (`ConverterKappa`, `set_converter_kappa()`, `get_converter_kappa()`,
  `get_converter_kappa_linearization()`), so that storage and converter can
  be sized apart; without it the converter follows `Kappa` as before

- the unit test checks the continuous relaxation of the SUSD formulation
  against that of the DP one (`LPRelaxBSCfg.txt`, `LPRelaxMILPCfg.txt`)
  and the two kappas of `BatteryUnitBlock`

- the unit test checks `update_rows()` on the rows of a class derived from
  `ThermalUnitBlock` and `set_init_updown_time()` after the generation in the
  seven formulations, and the harness of the power limits changes
  `InitUpDownTime` keeping and changing the initial state

- `ThermalUnitBlock` has the box of the active power, `0 <= p[ t ] <=` the
  operational maximum power, as the static group of `BoxConstraint`
  `ActivePowerBound_thermal`, kept up to date by `set_maximum_power()` and
  `set_availability()`: the rows of the commitment already imply it, but a
  Solver that only reads the boxes (say, a `BoxSolver` bounding the Objective,
  as `LagrangianDualSolver` does) needs it to see the power bounded

- the unit test checks the cyclic reservoirs of `HydroUnitBlock` after a
  change of the inflows and of the initial volume, the design variables of
  `BatteryUnitBlock` and `IntermittentUnitBlock` whose two bounds are 1, a
  battery of several modules with binary variables and reserves, and the
  refusal of a negative `NetworkCost`

- the unit test checks the costs and the rows at instant 0 of the reserves
  of `ThermalUnitBlock` against the DP Solvers and a :MILPSolver on random
  instances, the availability in the DP Solvers, the changes of the maximum
  power and of the availability, the reactive power of absorbing
  units, the bounds on the node injections after a scaling, the inertia rows
  of a unit at two nodes of a zone and the infinite storage bounds of the
  batteries

- the unit test compares, after a change of `MaxPower`, `Availability`,
  `InitialPower` or `InitUpDownTime`, the model of every formulation of a
  `ThermalUnitBlock` and of a `NuclearUnitBlock` with the one of the unit
  read afresh from the changed data, row group by row group, and the dynamic
  programming Solver with a :MILPSolver (`test_power_limits.cpp`, the
  formulations as `BlockConfig` files `TUBCfg-*.txt` and `NUBCfg-*.txt`; a
  reduced matrix by default, the whole one with `--power-limits --full`);
  it also checks the shut-down at instant 0 in every formulation and the
  setters of `ThermalUnitBlock` with an unordered `Subset`

- the page "The unit commitment model of UCBlock" (`UCBlockModel.h`) gives
  the notation, the conventions on instants, signs and scale factors, the
  composed model, the capacities and the investment, the Lagrangian dual
  with the meaning and sign of the dual values, the multistage use and one
  list of what is not modeled; the headers of every Block and DP Solver of
  the module state their rows as built, with one equation numbering each,
  and refer to it

- the unit test covers the network formulations on components, references
  and pure HVDC networks, the hydro delays, spillways, data checks and
  inertia, the storage balance, converter and design rows of the batteries,
  the design reserve rows of the intermittent units, the slack unit, the 3bin
  and DP maximum power rows and the initial power of `ThermalUnitBlock`, the
  end-of-horizon and band rules of `NuclearUnitBlock`, the zones and network
  constants of `UCBlock` and, when a :MILPSolver is built, the sign of the
  dual values of the linking rows

- data/gen_network_cases.py writes the instances of the edge cases of the
  network, small PyPSA dispatch networks whose DC lines have a susceptance
  (parallel lines in the same and in opposite directions, a triangle with a
  parallel side, DC components joined by a link, nodes reached only by
  links with losses), together with the optimum of PyPSA as their
  reference; they are in pypsa-data/ucblock of the data from 2026-10-03

- the module has a unit test of its own in `test/`, which needs nothing but
  the core SMS++ and builds all of its instances in memory: the three DP
  Solvers are compared with each other and with a brute force on small units
  (a horizon of one instant, minimum up and down times cut by the initial
  state or by the end of the horizon, ramps with the limits of the start-up
  and of the shut-down, the commitment fixed in some instants, the scale
  factor, the modulations of a nuclear unit), every UnitBlock and
  NetworkBlock and a `UCBlock` go through a netCDF round trip, and the
  setters of a `ThermalUnitBlock` and of a `UCBlock` are checked against a
  `FakeSolver`. The CI of the module builds it with `SMS++` alone and runs it

- the data archive 2026-09-26, which adds to `pypsa-data` the networks of
  pypsa2smspp that the batteries of `tests` read in the form of each module:
  one scenario of the modular family with the design in the units
  (`ucblock/smspp_mod_t48_s1_b2c_det_ucblock.nc`), the modular family as an
  MSSB (`mssb/smspp_mod_t48_s10_b2c_o2_mssb_ucblock.nc`) and a TSSB of the
  thermal family, whose scenarios are unit commitments
  (`tssb-thermal/smspp_tuc_u10_t24_s3_b1.nc4`)

- `ThermalUnitBlock::is_sol_feasible()` reads the schedule out of the
  `:UnitBlockSolution` it is given and checks it against the data of the unit,
  i.e. the operational bounds of the power, the reserves it takes room for, the
  ramps with the limits of the start-up and of the shut-down and the minimum up
  and down times with the state the unit comes from, so that the Variable of
  the unit are not needed, which `is_sol_feasible_physical()` says; a Variable
  of the schedule that is fixed (start-up, shut-down and reserves included)
  holds it to its value. Those are the constraints of the unit for an integral
  commitment, which is what every formulation of it encodes, hence a commitment
  that is not integral is not declared feasible; a unit that carries something
  the schedule does not answer for, i.e. a dimensioning variable, the reactive
  power, a reference schedule, a scale of its own or a fixed Variable of a
  formulation that the schedule only implies (the commitment differences, the
  pieces of the power, the cuts, the deviation from the reference schedule), is
  left to the check of the base class, which goes through the Variable and pays
  an allocation and two passes over them for each entry of a global pool that
  is revalidated; so is a `NuclearUnitBlock`, whose modulation the schedule
  does not show

- `tools/replicate_units`, which writes an instance with K times the thermal
  units of a given one, each copy carrying the data of the original, and
  multiplies by K what counts the replicated components, i.e., the
  generators, the storages, the demands and the budgets of the pollutants

- `ThermalUnitBlock::set_min_up_down_time()` sets the minimum up and down
  times before the Variable are generated, which is when they can still be
  set: unlike the other data they decide how many Variable there are, and the
  method throws once those exist

- the costs of the operating rules of a `NuclearUnitBlock`, i.e., those of a
  downward modulation step and of a deep decrease, can change:
  `set_down_modulation_costs()` and `set_deep_decrease_costs()` do it, each in
  its Range and Subset form and both in the methods factory, and a
  change of the corresponding coefficients of the Objective is folded into
  them, so that the physical representation follows and the DP Solver hears of
  it. They used to be refused, which stopped any Solver that writes on the
  Objective of the unit, such as the primal proximal heuristic of
  `LagrangianDualSolver` with its penalty term

- `ThermalUnitBlock` reads the optional variable `ShutDownCost`, the cost the
  unit pays at the instant it goes off, mapped over the time horizon as
  `StartUpCost` is and changed with `set_shutdown_costs()`. A unit that pays
  nothing to shut down keeps the vector empty and its Objective has no term
  for the shut-down variables, as before; the two DP Solvers charge the cost
  on the arc that closes an ON run

- the pollutant budget constraints of `UCBlock`: for each zone of each
  pollutant, the emission of the electrical generators at the nodes of the
  zone summed over the whole time horizon, i.e., the conversion factor
  `PollutantRho` (which may depend on time, and includes the duration of the
  time instant) times the active power, lies between `PollutantMinBudget` and
  `PollutantBudget`, the two matching a value when they are equal. The
  constraints are one vector with the zones of all the pollutants one after
  the other, as the budgets are in the file, they follow the scaling of the
  units, their duals are in the `UCBlockSolution` (bit 128), and the two
  budgets are changed with `set_pollutant_budget()` and
  `set_pollutant_min_budget()`; if `NumberPollutantZones` is not given every
  pollutant has one zone, and if `PollutantZones` is not given then all the
  nodes are in it. The constraints are grouped by pollutant, each with as many
  as its zones (`get_pollutant_constraints()[ p ][ z ]`), while the budgets
  and the duals keep the zones of all the pollutants one after the other, as
  the file does. They also take the levels of the storages into account
  (`PollutantStorageRho`, a factor on the level of each storage at each time,
  the storages of a unit being at the node of its first generator), which is
  how a limit that charges a storage for the change of its level is written;
  to this end `UnitBlock` has `get_number_storages()` and
  `get_storage_level()`, returning 0 and nullptr unless redefined, as
  `BatteryUnitBlock` (its charge), `HydroUnitBlock` (its reservoirs) and
  `HydroSystemUnitBlock` (the reservoirs of all its units) do

### Changed

- `BatteryUnitBlock::get_kappa_linearization()` leaves out the converter
  rows when the converter has a kappa of its own

- `ThermalUnitBlock::set_init_updown_time()` after the generation of the
  Variable takes a value that keeps whether the unit is on before the horizon
  and the first instant at which it may switch (any two values not smaller
  than `MinUpTime`, or any two not larger than `-MinDownTime`), the rows being
  written anew by `update_rows()`, and refuses any other one with the data
  kept, since it would make Variable appear or disappear

- `DCNetworkBlock` refuses a negative `NetworkCost`, when read and in
  `set_network_cost()`, since it makes the problem unbounded

- the documentation states the dual function of the version that relaxes
  the network rows, the nodal prices in the general PTDF formulation, the
  reactive multipliers of the Lagrangian dual, the derivations of the PTDF
  and CYCLE rows, of the battery binary rows and of the multistage cuts, and
  uses one notation in all the headers

- the costs of the reserves of `ThermalUnitBlock` are 0 when the data do not
  give them, `PrimaryRho` and `SecondaryRho` being no price, in the
  Objective and in the DP Solvers; a reserve with cost 0 is in the Objective
  only if the objective `Configuration` (bit 0 primary, bit 1 secondary)
  asks for it, and its cost cannot then become nonzero after the generation

- the reserve deliverability rows of `ThermalUnitBlock` are also written at
  instant 0 for a unit on before the horizon, from `InitialPower`, in every
  formulation and in the DP Solvers, and they follow `set_initial_power()`

- the DP Solvers of `ThermalUnitBlock` use the operational power bounds,
  `Availability` included, and without ramp data a ramp no move reaches

- `ThermalUnitBlock::set_maximum_power()` and `set_availability()` update every
  formulation once the constraints are generated: the rows are written in one
  place, `build_rows()`, which `update_rows()` runs again on the changed data
  and compares with the rows there are, changing coefficients and sides in one
  GroupModification, `NuclearUnitBlock` included; the new data are checked
  first (availability in [0, 1], `MaxPower` not below `MinPower`, a given
  `StartUpLimit` or `ShutDownLimit` within the operational bounds) and restored
  if the update fails; `MaxRampUpSteps` and `MaxRampDownSteps` in the data are
  refused; `update_rows()` refuses a change after which no row would be written
  to a static group that has rows (one written by `size_rows()` or
  `push_row()`, as the rows of a derived class are), or a row would be written
  to a dynamic group that is not generated

- the rows of `ThermalUnitBlock` whose number depends on the power limits
  are dynamic groups that the setters add to and remove from: the bound rows
  5 and 6 of the maximum power of the T formulation
  (`MaxPower5_Const_Thermal`, `MaxPower6_Const_Thermal`) and the ramp rows
  of several steps of the SUSD formulation (`RampUp_SUSD_Const_Thermal`,
  `RampDown_SUSD_Const_Thermal`); the rows of the T formulation whose
  Variable depended on the data have them all, with coefficient 0 where the
  term vanishes

- a `ThermalUnitBlock` on before the horizon shuts down at instant 0 only if
  `InitialPower` is at most `ShutDownLimit[ 0 ]`, whatever the ramps, in
  every formulation and in both DP Solvers (without `DeltaRampDown` the 3bin
  and T formulations and `ThermalUnitExtDPSolver` allowed it for any
  `InitialPower`): the interval ( 0 , 0 ) of the path formulations always
  exists and the row `ShutDownZero_Const_Thermal` fixes it (or `w_0` in
  3bin and T without `DeltaRampDown`) to 0 when it is not allowed

- `ThermalUnitBlock::set_initial_power()` updates every formulation once the
  constraints are generated, and no longer throws when `InitialPower` crosses
  `ShutDownLimit[ 0 ]` or the formulation is a path one with ramps

- a `StartUpLimit` or `ShutDownLimit` that the data do not give is the
  operational minimum power also after a change of the availability, so
  that an unavailable unit cannot produce

- the reactive power of `ThermalUnitBlock` is free in sign, and its bound
  rows, like those of `SlackUnitBlock`, always exist with the reactive power,
  an absent bound being 0

- the bounds on the node injections are given to the `NetworkBlock` again
  when the scale, the kappa or the maximum power of a unit changes, and they
  include kappa; the rows of the bounds follow them

- the KIRCHHOFF formulation of `DCNetworkBlock` fixes one voltage angle in
  each component of the lines with nonzero susceptance

- the Tikhonov coefficient of `DCNetworkBlock` is 0 also in the constructor
  and in `DCNetworkData::get_PTDF()`, and
  `DCNetworkBlock::change_active_demand_constraints()` is virtual

- `DCNetworkData::deserialize()` rejects a `ReferenceNode` that is not a node,
  and a network with hyperarcs and lines with nonzero susceptance

- a modulation of a `NuclearUnitBlock` with `PowerBands` crosses exactly one
  band boundary, the steps before the last keeping the output in the band of
  origin, in the rows and in `NuclearUnitExtDPSolver`

- `NuclearUnitBlock::set_initial_power()` throws when the new initial power
  is in another band than the one the rows at instant 0 were built for

- `ThermalUnitBlock` rejects a negative `FixedConsumption`, and its checks of
  `InitialPower` against the ramps at instant 0 throw once, with the name of
  the method

- `HydroUnitBlock` requires `LinearTerm` when some arc is a turbine, requires
  `StartArc` and `EndArc` together (and with more than one reservoir), checks
  their range and self-loops, and rejects an arc with `MinFlow` < 0 <
  `MaxFlow` or that is a turbine at some instant and a pump at another

- `HydroSystemUnitBlock::deserialize()` rejects a concave future cost of the
  water

- `BatteryUnitBlock` refuses a positive `MinPower` when intake and outtake are
  split, and `serialize()` writes `ConverterMaxPower` only if it was given

- `UCBlock::deserialize()` refuses `PrimaryZones`, `SecondaryZones` or
  `InertiaZones` absent with more than one zone of that kind, instead of
  reading out of bounds

- the `is_feasible()` of `ThermalUnitBlock`, `NuclearUnitBlock`,
  `HydroUnitBlock`, `HydroSystemUnitBlock`, `BatteryUnitBlock`,
  `IntermittentUnitBlock`, `SlackUnitBlock`, `DCNetworkBlock`,
  `DesignNetworkBlock`, `ECNetworkBlock` and `OTSNetworkBlock` accept the
  relative violation `Block::DefaultFeasTol` of the core when no
  Configuration gives a tolerance, instead of none

- the data archive is downloaded by version: `DATA_VERSION` in CMakeLists.txt
  names the version of the Package Registry to read, and the archive and the
  marker of its extraction carry it in their name, so that a tree holding
  an older extraction (the cache of the CI, or a clone extracted before)
  downloads and extracts again instead of running on the old data;
  data/upload-nc4 publishes the archive under that version

- the folders of the instances have one sub-folder per kind of problem, and
  the converters write into the one of the problem they translate, an
  instance of one kind having landed among those of another

- the fleet instances carry the rules that follow a start-up and a cycling
  copy of the load, so that the units they hold are exercised on the whole
  set of the operating rules and not on the part of it a flat load reaches

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

- a `DCNetworkBlock` takes the KIRCHHOFF formulation where no Configuration
  says which one it wants, the PTDF one being both larger, since it carries a
  dense row per line, and the one whose flows a mixed network of AC lines and
  HVDC links used to get wrong; a `SimpleConfiguration< int >` of value 0 in
  the static-variables slot of the `BlockConfig` still asks for the PTDF
  formulation, and one of value 1 for the CYCLE one. A network whose lines all
  have a zero susceptance is a transport model under either formulation

- a `UCBlock` whose `NumberElectricalGenerators` is not the number of
  generators its units have is refused, instead of being read with the number
  the file states: everything indexed over the generators, from `GeneratorNode`
  to the emission rates, would be read over the wrong length, and the rows the
  `UCBlock` builds over them are sized with it, so that the model it gives
  depends on how far the two numbers are apart

- `ThermalUnitBlock` has the new virtual `update_objective_tail()`, with
  which a derived class makes the coefficients it appends to the Objective
  follow the scale factor: what includes its header has to be rebuilt

- `NuclearUnitBlock` keeps each family of operating rules in a group of its
  own (the tight rows on the starts of a modulation, `ModulationStartsApart`,
  `ModulationEndStarts` and `ModulationStepStarted`, are no longer mixed with
  `ModulationStability` and `ModulationMaxLength`), and the groups whose
  number of rows depends on the instant (`StartUpStability`, `BandKeep`,
  `BandMove`, `ModulationEndLink`) have the rows of instant t in their entry
  t

- the setters that change one datum spanning the whole time horizon issue
  their "abstract" Modification inside a GroupModification, one per setter,
  rather than one loose Modification per instant: a Solver able to execute a
  whole set of changes in one operation can then do so, while one that is not
  takes the group apart and sees exactly what it saw before. So far
  `SlackUnitBlock::set_active_power_cost`, `HydroUnitBlock::set_inflow`,
  `HydroUnitBlock::update_initial_flow_rate_in_cnstrs`,
  `ThermalUnitBlock::set_maximum_power`,
  `IntermittentUnitBlock::update_max_power_in_cnstrs` and `set_kappa`,
  `BatteryUnitBlock::update_kappa_in_cnstrs`,
  `DCNetworkBlock::change_power_flow_limit_constraints`, the four setters of
  the prices and of the demand of `ECNetworkBlock`, and the reaction of
  `UCBlock` to the scaling of a unit, where the four `update_*_constraints`
  now travel in one channel, `DCNetworkBlock::set_network_cost`, the
  `set_active_power_cost` of `HydroUnitBlock` and of
  `IntermittentUnitBlock`, `IntermittentUnitBlock::update_objective` and
  `ThermalUnitBlock::update_objective_active_power`. The last two were
  `const`, which opening a channel is not: they are private helpers called
  only from methods that are not const, and the const is gone

### Fixed

- the data check of a cyclic reservoir of `HydroUnitBlock` asks the total
  inflow over the horizon to lie between the smallest and the largest total net
  outflow that the flow bounds allow, a necessary condition, instead of the
  inflow of each instant to fit the arcs leaving the reservoir, which refused
  feasible instances; it is made also for a single reservoir without `StartArc`
  and `EndArc`

- the dynamic programming Solvers of `ThermalUnitBlock` no longer limit
  the move from `InitialPower`, when there is no `DeltaRampUp`/`DeltaRampDown`,
  by the largest `MaxPower`: a unit on before the horizon with `InitialPower`
  above `MaxPower` (e.g., one unavailable over the whole horizon) was declared
  infeasible, or given a power above its minimum at 0, while the formulations
  have no ramp row there

- the SUSD formulation of `ThermalUnitBlock` writes also the single-step
  ramp rows downwards on the runs by start-up and upwards on those by
  shut-down (`RampDown_Const_Thermal`, `RampUp_Const_Thermal`), as the SU
  and SD formulations do; without them its continuous relaxation could be
  weaker than that of the DP formulation

- the setters of the modulation ramps of `NuclearUnitBlock` change the rows
  through `update_rows()`, so that the coefficient of the modulation in the
  ramp rows with the direction of a modulation, the rows of TightRamp and the
  rows (32) of TightRules follow the new data; a change that adds or removes
  rows (32) is refused with the data kept, an unordered `Subset` keeps its
  values, and the `Range` form of `set_modulation_ramp_down()` issues
  `eSetModDM`

- `NuclearUnitExtDPSolver::load_fixings()` releases the read lock of the Block
  also when it throws

- `DCNetworkBlock` does not list "Kappa" among the expected netCDF names,
  since it does not read it

- the setters of `ThermalUnitBlock` with an unordered `Subset` sorted the
  indices but not the values, which went to the wrong instants (e.g.,
  `set_maximum_power()` with the values 60, 140 at the instants 4, 1 set 60
  at 1): the pairs are sorted together

- `NuclearUnitExtDPSolver` refuses a fixed band of the output, deep drop,
  deep low, modulation start or modulation end, whose fixings its labels
  cannot honor, instead of giving a schedule that may violate them, save the
  fixings at 0 of the first instant of a unit initially off;
  `NuclearUnitBlock` has the accessors of the band, modulation start and
  modulation end Variable

- `HydroUnitBlock::set_inflow()` and `set_initial_volume()` add the
  initial volume to the water balance of instant 0 only when it is
  nonnegative, as the generation does: a cyclic reservoir no longer gets
  the negative marker in its balance after a change of its inflows

- a design variable of `BatteryUnitBlock`, `IntermittentUnitBlock` or
  `DesignNetworkBlock` whose two bounds are 1 is fixed to 1 by its bound
  row; it was only bounded in [ 0 , 1 ], so the asset could be left out

- the binary rows and the reserve bounds of a `BatteryUnitBlock` whose battery
  design may exceed one module capped its power and reserves at those of one
  module: the binary rows are written with the largest design, and each reserve
  is bounded by the reserve of the modules built, a row with the design
  variable (`Primary_Design_Battery`, `Secondary_Design_Battery`), besides the
  bound of the largest design; an integer design may have a minimum above 1

- the cost of the secondary reserve of `ThermalUnitBlock` set after the
  generation landed on the wrong variable when the unit pays to shut down

- the inertia and reserve rows of `UCBlock` were updated with wrong
  positions for a unit with generators at several nodes of a zone

- `BatteryUnitBlock` with one instant and the cyclic level put the level
  twice in the row, and an infinite storage bound gave an infinite or NaN
  coefficient to the design variable (NaN bound with kappa 0)

- `ACNetworkBlock` gave the flows to the Solvers twice

- `ThermalUnitBlock` sized the rows fixing the commitment over the horizon
  instead of the instants it is fixed

- the PTDF and CYCLE formulations of `DCNetworkBlock` impose the balance of
  each component of the lines with nonzero susceptance, so that power does
  not move between components with no line carrying it, and `is_feasible()`
  checks these rows

- the PTDF formulation of `DCNetworkBlock` keeps the column of a
  `ReferenceNode` that is not the lowest node of its component

- `DCNetworkData::get_PTDF()` throws when the reduced susceptance matrix
  cannot be factorized, and without arguments it does not read the
  susceptances of a pure HVDC network out of bounds

- a change of the demand after generation updates the node balances of the
  CYCLE formulation of a pure HVDC network, does not write out of bounds in
  the KIRCHHOFF formulation of a mixed network, and updates the active
  balances of an `ACNetworkBlock` instead of crashing

- `OTSNetworkBlock` puts the cost of each flow in its Objective once

- `DCNetworkBlock::get_dual_prices()` gives a line with a design variable the
  sign of the dual of a bound

- a negative `UphillFlow` of `HydroUnitBlock` does not remove the withdrawal
  of the arc from the water balance of its start reservoir

- the flow-to-power row of a single-piece turbine of `HydroUnitBlock` is an
  equality only if a spillway with the same start and end reservoirs and the
  same delays can take its water at every instant, and the turbine has no
  positive `MinFlow` and no ramp rows

- `HydroUnitBlock::set_initial_volume()` throws if it would switch the cyclic
  closure of a reservoir on or off after the constraints are generated

- a `HydroSystemUnitBlock` without a PolyhedralFunctionBlock does not crash
  when its Variable are generated, and `get_polyhedral_function_block()`
  returns nullptr; `get_hydro_unit_block()` rejects the index
  `get_number_hydro_units()` in debug builds

- a change of the `InertiaPower` of a `HydroUnitBlock`, also inside a
  `HydroSystemUnitBlock`, changes the coefficients of the inertia rows of the
  `UCBlock`; adding an inertia term to a unit that had none when the rows
  were generated throws

- with only `ExtractingBatteryRho` given, the intake of a `BatteryUnitBlock`
  enters the storage balance with the sign of a charge

- `BatteryUnitBlock::set_initial_storage()` refuses, after the constraints are
  generated, a change of sign of `InitialStorage`, and `set_cost()` with an
  unsorted Subset gives each value to the index it comes with

- `ConverterMaxPower` bounds the converter of a `BatteryUnitBlock` also when
  the battery has no design variable, if the datum is given, and a converter
  design variable with no battery design variable is in its rows

- an `IntermittentUnitBlock` with a design variable has the reserve rows,
  with the capacity of the design variable in them

- `get_kappa_linearization()` of `BatteryUnitBlock` and
  `IntermittentUnitBlock` throws with a design variable instead of returning
  a wrong value

- `SlackUnitBlock` does not read `ActivePowerCost` out of range for the cost
  of the reactive power when the datum is absent, and does not throw in a
  `UCBlock` with inertia zones when the unit has no `MaxInertia`

- the 3bin maximum power rows of `ThermalUnitBlock` are counted and built
  right with a horizon of one instant or with the commitment fixed over the
  whole horizon, and with `MinUpTime` 1 a start-up at instant 0 is capped by
  `StartUpLimit` and the last power before a shut-down by the shut-down limit
  not above the maximum power, as in the other formulations and in the DP
  Solvers

- in the DP formulation of `ThermalUnitBlock` a run of one instant is capped
  by both the start-up and the shut-down limit

- the `InitialPower` of a `ThermalUnitBlock` on before the horizon is raised
  to `MinPower[0]`, also when the unit is unavailable at 0, before the
  numbers of ramp steps are derived from it; a value above `MaxPower[0]`
  gives a warning

- `ThermalUnitBlock::set_initial_power()` and `set_init_updown_time()`
  recompute the numbers of ramp steps from the initial power of the SUSD
  formulation

- a modulation of a `NuclearUnitBlock` cut by the end of the horizon cannot
  start upwards from the highest band or downwards from the lowest one, so
  that the MILP agrees with `NuclearUnitExtDPSolver`

- the operating-rule rows of a `NuclearUnitBlock` off before the horizon
  ignore `InitialPower`, and `set_solution()` does not end a modulation that
  covers a horizon shorter than `MaxModulationLength`, and takes a full-ramp
  step at the last instant that leaves the band of origin as the last step
  of a modulation

- with a single primary, secondary or inertia zone, a node whose zone index
  is not smaller than the number of zones is in no zone, as with several
  zones

- scaling a unit at a node in no reserve or inertia zone does not read and
  write past the rows of the zones

- the `ConstantTerm` of a `NetworkBlock` group of a `UCBlock` is not
  overwritten when `NetworkConstantTerms` is absent, and in the bus case the
  constant terms of the network are kept in the Objective of the `UCBlock`

- the overall balance of the PTDF formulation of DCNetworkBlock counts the
  losses of the HVDC lines, as the CYCLE one does: an HVDC line with
  an efficiency below 1 was forced to carry nothing, and a node reached
  only by such lines shed its whole demand

- the CYCLE formulation of DCNetworkBlock handles parallel DC lines: the
  spanning forest and the fundamental cycles are built on the lines rather
  than on the pairs of nodes, so that of two parallel lines one is in the
  forest and the other closes a cycle with it, while both used to be taken
  as tree edges and forced to carry the whole flow between their nodes (on
  a PyPSA network with two parallel lines the optimum was 5.6e-3 too high);
  also, an HVDC line with an efficiency other than 1 enters the flow of a
  tree edge with the efficiency at its end node, as in the nodal balance

- `NuclearUnitExtDPSolver` ignored a modulation (or a downward modulation,
  or a deep decrease) fixed to 1 at an instant in which the unit is off,
  since the fixings of those Variable were only checked on the moves of an
  on unit: a modulation at t needs the unit on at t and not starting up
  there (m_t <= u_t and m_t <= 1 - v_t), which is now what such a fixing
  imposes, and the DP no longer goes below the MILP when the tester fixes
  the modulations (TUDPS_FIXMOD)

- `BatteryUnitBlock::get_kappa_linearization()` reads the binary rows with
  the right sizes, sums the power rows under a reserve, and counts the intake
  and outtake bounds only on their upper side

- the cost setters of a `ThermalUnitBlock` (`set_linear_term()`,
  `set_quad_term()`, `set_const_term()`, `set_startup_costs()`,
  `set_shutdown_costs()`, `set_reactive_linear_term()` and those of the
  spinning reserves) write in the Objective the scale factor times the cost,
  as the Objective is generated. They wrote the cost of one copy, so that on
  a unit with a `Scale` other than 1 the Objective no longer agreed with the
  data after a change

- the minimum up (down) time of a `ThermalUnitBlock` is bounded by the
  horizon plus the number of instants the unit has been on (off) before it,
  both when it is read and when `set_min_up_down_time()` sets it, so that
  the unit stays as it is for as long as the minimum time says. The bound was
  the horizon plus one, which freed a unit that had been on (off) for more
  than one instant before the minimum time was over: a unit off since 3
  instants with a `MinDownTime` of 4 could start at the first instant of a
  horizon of one

- `ThermalUnitDPSolver.h` can be included where FastFlow is not seen: the
  constructor, which needs the destructor of the `ff::ParallelFor` should it
  throw, is defined in the `.cpp` as the destructor is

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- the scaling of a unit rewrites the rows of that unit also while a
  `LagrangianDualSolver` is attached: the index of the unit was asked to its
  father, which is then the `LagBFunction` holding the unit alone, so that
  every unit was taken for unit 0; the index is now looked up among the
  units of the `UCBlock`

- the reserve band of a unit that is on for a single period, i.e., starts up
  at t and shuts down at t+1, is capped by the smaller of the start-up and the
  shut-down limit in both `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver`,
  in their solutions as in their values, and so is that of a unit that is on
  before the horizon and shuts down at the first instant; the cap was that of
  the start-up alone, and the two DPs could give a value below the optimum

- `ThermalUnitExtDPSolver` builds the solution with the shut-down cap only
  where it bites, i.e., where it is below the maximum power, and restricts the
  value function to the domain of the shut-down before adding its term at the
  first instant, which was read at a point where the band was still uncapped

- the formulations of `ThermalUnitBlock` with time-varying minimum and maximum
  power are exact: in the T formulation the ramp rows weigh the state of the
  previous instant with the minimum power of the right instant, every
  coefficient of the max-power rows is measured against the maximum power of
  the row, and a single on period is capped by the smaller of the start-up and
  shut-down limits (the sign test was inverted and took the larger); in the
  pt, DP, SU, SD and SUSD formulations every shut-down cap is the limit of the
  instant the unit shuts down at, and the start-up limit of the SD ramp-up no
  longer reads one instant past the horizon

- in the design MIP of a unit with reactive power, the off-bounds of the
  reactive power are multiplied by the design variable, so that a unit that is
  not built produces no reactive power, as in the DPs

- `ThermalUnitDPSolver` with time-varying minimum and maximum power no longer
  writes out of bounds in the energy sweep when the lower end of the domain
  lies more than a ramp-down below the previous one, and a domain that is
  empty or below the shut-down cap makes the run infeasible instead

- the dominance test of `ThermalUnitExtDPSolver` between two value functions
  is linear in their pieces, and the profiling switches of the solver are read
  from the environment only when `TUEDPS_PROFILE` is set

- `ThermalUnitExtDPSolver` (and so `NuclearUnitExtDPSolver`) reads the label
  of the initial state as an off-state through `shut_label()` when the unit
  shuts down at the first instant or restarts from an initial off period,
  since the on-code of that label and the off-code a shut-down produces are
  different in general; the label was used as it was, i.e., as an on-code,
  and a unit whose initial state has no off-code does not take those arcs

- the PTDF matrix of a `DCNetworkBlock` is no longer perturbed by a Tikhonov
  term on the diagonal (`f_tikhonov_coeff` is 0 by default), the reduced
  Laplacian being nonsingular once a reference node per connected component is
  removed. The perturbation broke the conservation of the flows: the PTDF rows,
  the nodal balance of the nodes an HVDC line touches and the overall balance
  are then no longer consistent, and together they pin a relation among the
  injections that has nothing to do with the network, so that on a network of
  both kinds of lines the PTDF formulation gave an optimum far from that of the
  KIRCHHOFF one, and could even declare the problem infeasible. The two now
  agree, on a network of 8 countries as on a triangle

- two lines that join the same two nodes sum their susceptances in the PTDF
  matrix, instead of the second one overwriting the entry of the first

- `ThermalUnitBlock` accepts a `MinUpTime` (`MinDownTime`) of one instant more
  than the horizon, which says that the unit, being on (off) before it, never
  switches within it: the commitment is then fixed at every instant and there
  is no start-up or shut-down variable. The bound was the horizon itself, so
  that the last instant was free however long the minimum time

- the step that fetches the data archive of this module says what went wrong
  when it goes wrong: the download is checked, an archive that did not arrive
  is removed instead of being left on disk for the build to take for the real
  one, and the message names the URL. A server that answers with an error page
  used to leave a file of a few bytes there, which made the next build fail
  while extracting it, with the message of `tar` and no mention of the
  download

- scaling a `ThermalUnitBlock` after its Objective has been generated rewrites
  every term that carries the scale factor, i.e., also those of the shut-down,
  of the primary and secondary reserves, of the perspective cuts and of the
  reactive power, and in a `NuclearUnitBlock` those of the downward modulation
  steps and of the deep decreases, which used to keep the old factor; the model
  of a unit scaled after being built is now the same as that of a unit scaled
  before

- a `BatteryUnitBlock` reads the `ReferenceSchedule` its file declares: the
  variable was among the ones it expects and all the machinery was there, the
  deviation variables, the rows and the term of the Objective, but the datum
  was never deserialized, so that the schedule of a battery was thrown away in
  silence while a thermal or a hydro unit followed the one it is given. The AC
  instances carry one on each of their 15 batteries, as they do on their 153
  thermal units, hence the two kinds of unit now behave the same way

- a `BatteryUnitBlock` that follows a reference schedule refuses to have its
  kappa changed, i.e. to be resized: whether the profile a resized battery is
  asked to follow is the same one in absolute terms or one resized with it is
  not settled, and leaving the profile where it is would answer it in silence.
  `get_reference_schedule()` gives the schedule, empty where there is none

- the reactive node injection constraints of a `UCBlock` carry the reactive
  power of the generators and nothing else, as their documentation says: they
  used to carry the fixed consumption too, which is an ACTIVE power, on the
  commitment variables. Whether a unit that is off also absorbs reactive
  power is not settled; were it to, it would call for a datum of its own

- the fixed consumption of a unit that is off raises the right-hand side of
  the node injection constraints at a single node, as it already did with
  more than one node and as the setter of the demand already recomputed it:
  the generation lowered it instead, so that a unit consuming while off made
  the others generate less, and merely writing the demand back into the
  `UCBlock` changed the model. The value of the plan4res instances that carry
  a fixed consumption moves by 8 to 12%. The formula in the documentation,
  which wrote the consumption as a positive term of the injection, follows

- an `ACNetworkBlock` and an `OTSNetworkBlock` refuse a kappa on one of
  their lines, `DCNetworkBlock::set_kappa()` being virtual now and their
  override throwing: they build their own rows and not the power flow limit
  ones the kappa is written into, so that sizing a line of theirs used to
  reach rows that are not there. What supporting it would take is written
  where they refuse it. The method that writes the kappa into the rows
  refuses as well when there are none, so that any other derived class is
  told rather than left to write where there is nothing

- the dynamic programming Solvers refuse a unit that has a reference
  schedule, of which they have no term: they used to answer for a unit that
  pays nothing to depart from its schedule, i.e., a value that is not the one
  of the Objective, and silently. `ThermalUnitBlock::get_reference_schedule()`
  gives the schedule, empty where there is none

- the deviation from the reference schedule of a `ThermalUnitBlock` or of a
  `BatteryUnitBlock` is weighed with the scale factor, as every other term of
  their Objective: the schedule is that of one unit, from which each of the
  copies deviates on its own, so that the fleet pays the scale factor times
  what one copy pays; it used to be weighed with 1, so that the Objective of
  a scaled unit was neither the cost of one copy nor that of all of them. The
  guard that refuses a change of those coefficients now asks them to be the
  scale factor. A `HydroUnitBlock` has no scale factor, hence its own
  deviation is unchanged, and the reference schedule of a `BatteryUnitBlock`
  whose kappa changes is left as it is [see `set_kappa()`]

- a change of the coefficients of the Objective of a `ThermalUnitBlock`, as a
  dualizing Solver makes, is divided by the scale factor before being stored in
  the costs of the unit, which are those of one copy; they used to be stored as
  they are, i.e., multiplied by the scale factor, and a scaling made with
  `eModBlck` went the same way through the start-up and fixed costs

- the dynamic programming Solvers of the `ThermalUnitBlock` and of the
  `NuclearUnitBlock` report the value of all the copies of the unit, i.e.,
  the scale factor times that of the one copy they solve for, which is the
  value of the Objective; the Solution they produce is still that of one
  copy, as the Variable of the unit are

- the reactive node injection constraints of a `UCBlock` follow the scale
  factor of a unit as the active ones do, and a scaled unit with a fixed
  consumption at a single node gets the fixed consumption, and no longer the
  scale factor, as the coefficient of its commitment

- scaling a unit of a `UCBlock` with a single primary, secondary or inertia
  zone no longer reads the zone of its generators out of an empty vector,
  which crashed

- `IntermittentUnitBlock::scale()` tells the `UCBlock` even when no Solver
  is listening, as the thermal unit and the battery do, so that the rows
  carrying the scale factor are rewritten anyway

- the ramps of a `ThermalUnitBlock` that change over time are read as the
  documentation says in every formulation and Solver: `DeltaRampUp[ t ]`
  (`DeltaRampDown[ t ]`) bounds the increase (decrease) of the power from
  t - 1 to t, from `InitialPower` if t = 0. The 3bin and pt formulations,
  the reserve deliverability rows and the three dynamic programming Solvers
  used `DeltaRampUp[ t - 1 ]` for that step, so that `DeltaRampUp[ 0 ]` bound
  both the first two steps and the formulations disagreed with each other;
  the T formulation mixed the two indices in its ramp-down rows, and the
  formulations whose rows span several steps (SUSD, the bounds of T, the
  maximum powers of the interval formulations) multiplied one ramp by the
  number of steps instead of summing the ramps of the steps. With constant
  ramps nothing changes

- `IntermittentUnitBlock::check_data_consistency()` refused a
  `MinCapacityDesign` above 1 when `MaxCapacityDesign` is negative, as if the
  design were binary, while that design is an integer between 0 and
  `|MaxCapacityDesign|` (e.g., the number of modules of a modular asset): it
  now asks only that `MinCapacityDesign` be at most `|MaxCapacityDesign|`

- `NuclearUnitBlock::set_solution()` derived the start of a modulation and the
  three indicators of a deep decrease, and left the end of a modulation and
  the band of the output as they were, so that a Solver that writes the
  canonical Variable alone left them with the values of whoever had written
  them before: the schedule that came out then broke `ModulationEnd` by one
  and, since the band rows are relaxed by `MaxPower - MinPower` while a
  modulation travels, `BandPower` by that much. Both are derived now, the
  band by a sweep over the three of them, since it only changes where a
  modulation ends and a band that holds the output at one instant may leave
  none at the next

- the band of a `NuclearUnitBlock` could move against the direction of the
  modulation that moves it, the rows asking only that it change by one: where
  the landing power is a breakpoint, and both bands hold it, a modulation
  upwards could therefore leave the unit a band lower, which costs nothing
  while a downward one is paid for. The move now follows the direction, as it
  does in the dynamic program, the two having disagreed by up to `1.2e-4` on
  the instances of the battery. `has_modulation_direction()` is true whenever
  the output is banded, the direction Variable being what says which way the
  band goes

- at the last instant of the horizon a `NuclearUnitBlock` with the bands could
  take a modulation step that was neither a full ramp nor landed in a band:
  the full ramp of a step is imposed through the modulation of the next
  instant, which is not there, while the end of the modulation, which the band
  rows are relaxed without, was free. The step was therefore a last one for the
  ramp and not for the band, and on one instance of the battery the unit kept a
  lower output for the whole day and then modulated by a fraction of the ramp
  at its end, `5e-6` below what the dynamic program, where a modulation either
  ends in a band or goes on by the full ramp, could reach. At the last instant
  the next modulation is now replaced by the one that goes on past the horizon,
  i.e., `m_{T-1} - e_{T-1}`, a single-step modulation always ends there, and
  `set_solution()` marks as ended a modulation whose last step is not a full
  ramp

- the cuts that `ThermalUnitBlock` and `NuclearUnitBlock` separate carried a
  constant term of 1 in their `LinearFunction`, `eNoMod` having been passed to
  its constructor, where it is the constant, rather than to `set_function()`.
  The `MILPSolver` reads the coefficients and not the constant, hence the rows
  it got were right, but every check done on the `Block`, `is_feasible()`
  comprised, saw each separated cut violated by 1 at any solution

- `ACNetworkBlock` registered `"DCNetworkBlock::set_active_demand"` again,
  with an adapter casting to `ACNetworkBlock`, so that which of the two
  registrations survived depended on the order of the static initialization,
  and a call by name on a `DCNetworkBlock` could go through a cast to a class
  it is not. `DCNetworkBlock` registers it, and it reaches an
  `ACNetworkBlock` as well

- `DCNetworkBlock` scaled its flow limits by `C_v_scal` only in the box of
  the lines without a design variable, and lost the factor there too as soon
  as `set_kappa()` rewrote them: the rows of the lines with a design variable
  now carry it as well, and keep it through `set_kappa()`. The default factor
  is 1, which is why nothing showed

- `DCNetworkBlock` gave a line with a design variable its lower row only when
  kappa times the minimum flow was not zero, so that a line starting with a
  zero kappa and a nonzero minimum flow was left with the lower half of the
  box, i.e., with a nonnegative flow, and `set_kappa()` had no row to write
  the new lower limit in: the row now depends on the minimum flow alone, as
  the documentation of `v_design_min_row` already said

- `BatteryUnitBlock::get_max_power_constraints()` and
  `get_max_outtake_binary_constraints()` returned the second element of the
  first row of their two-row group rather than the first element of the
  second, so that `get_kappa_linearization()` read, for every instant, the
  multiplier of the row of the instant after it, and the coefficient the
  InvestmentFunction gets for a battery under investment was that of the
  wrong rows. The coefficient is now also read off one side at a time: where
  kappa is 0 the two rows pin the variable and both multipliers can be
  nonzero on what is a single equality, and summing the two terms made the
  linearization steeper than the function it linearizes

- `HydroUnitBlock` gave an arc that is neither a turbine nor a pump at some
  instant (no flow allowed) a single flow-to-power row, but then went on as if
  it had one per piece: with more than one piece on that arc, the rows of the
  arcs after it at that instant took the linear and constant terms of other
  pieces. `FlowActivePower_Const` is now grouped by instant and arc, the rows
  of an arc being its own

- `DCNetworkBlock` had a flow definition row for every line, and left those
  of the HVDC lines without a Function, which `is_feasible()` cannot compute;
  `ACNetworkBlock` had the two product-of-voltages variables for every line,
  and used them only on the DC lines; `DesignNetworkBlock` had a bound for
  every design variable, and left empty those of the variables fixed to 1.
  They now have them only where they are used

- `UCBlock::is_feasible()` answered false on an optimal solution: it checked
  the sub-Block with no Configuration, i.e., with tolerance 0 whatever the
  tolerance of the UCBlock, and `DCNetworkBlock::is_feasible()` checked the
  overall balance constraint also in the formulations that do not generate
  it, where a constraint with no Function cannot be computed. The sub-Block
  of `UCBlock`, `DesignNetworkBlock` and `HydroSystemUnitBlock` are now
  checked with the tolerance and type of violation of their father, unless
  their BlockConfig has a Configuration of its own, and the overall balance
  only where it exists

- `SecondaryZones`, `InertiaZones` and `NumberPollutantZones` were only read
  if the demand of the previous family of constraints was in the file

- `UCBlock::add_Modification` looked for the scaling of a unit only at the
  first level of the Modification it is given: the scaling of several units
  can arrive inside one GroupModification, and there the rows that use the
  Variable of those units, i.e., the node injection and the demand ones,
  were left untouched

## [0.9.0] - 2026-09-13

### Added

- the operating rules of a nuclear unit in the `NuclearUnitBlock`:
  modulations of up to `MaxModulationLength` steps at the full ramp with the
  last one free, the stability of `ModulationTime` instants that follows a
  modulation and the `StabilityAfterStartUp` instants that follow a start-up,
  the daily limits (`DayLength`, `ModulationsPerDay`, `StartUpsPerDay`,
  `DeepDecreasesPerDay`), the deep decreases (`DeepDecreaseThreshold`,
  `DeepDecreaseGradient`, `DeepDecreaseCost`), the cost of a downward
  modulation step (`DownModulationCost`) and the splitting of the output
  into `PowerBands`, each written only when the data asks for it, so that a
  file of the previous model keeps its meaning

- a tight version of the rules, selected by two further bits of the same
  integer `Configuration` that chooses the formulation (`TightRules`,
  `TightRamp` and `TightCuts`), the third of which gives the tight rows by
  separation, in `generate_dynamic_constraints()`, rather than writing them

- `NuclearUnitExtDPSolver` rewritten as a labelled run-length dynamic
  program over the `ThermalUnitExtDPSolver`, which grows the hooks the
  labels need (`on_moves()`, `shut_label()`, `idle_label()`,
  `start_labels()`, `label_dominates()`, `trim_domination()`)

## [0.8.0] - 2026-09-12

### Added

- `get_Solution()` for the three dynamic programming Solver of the
  ThermalUnitBlock, which fill the ThermalUnitBlockSolution straight out of
  the schedule the DP has found, without writing anything into the Block and
  therefore without requiring any Variable to exist; the recovery of the
  schedule, which get_var_solution() shares, is factored into
  `recover_schedule()`

- accessors and setters to the parts of the solution saved in
  `UnitBlockSolution` and to the dimensioning variable saved in
  `ThermalUnitBlockSolution`

- the factor the flow limits of a DCNetworkBlock are scaled by is readable,
  since whoever reads their duals needs it

### Changed

- an auxiliary Variable, and the rows that fence it, are only generated when
  the data asks for them: the intake and the outtake level of the
  `BatteryUnitBlock` when the storing and the extracting efficiency disagree
  at some time instant, the linearisation of the flow cost of the
  `DCNetworkBlock` and of the `OTSNetworkBlock` when some line is priced, the
  minimum power row of the `IntermittentUnitBlock` and the maximum and minimum
  power rows of the `HydroUnitBlock` when the unit produces reserve. Where the
  rows are not generated, what they reduce to is a bound on the active power,
  and it is stated as a bound

- the flow-to-power relation of a `HydroUnitBlock` arc is an equality, rather
  than the concave outer approximation a piecewise arc needs, when the arc has
  a single piece with no constant term and the reservoir it leaves has a
  spillage outlet: the flow can then be substituted away

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Fixed

- `UnitBlockSolution::write()` threw on a generator having no Variable for a
  part the Solution carries, while `read()` skips it: since what a Solution
  is made of is now decided by the data, that part can be there while the
  Variable are not, and writing on what is there is the only reading of it
  consistent with the other direction

- `HydroSystemUnitBlock` said it has the primary and the secondary reserve
  whenever the enclosing UCBlock asks for them, whatever the HydroUnitBlock
  it is made of have: it now answers for the units, which need not agree

- the dynamic programming Solver of the ThermalUnitBlock crashed on a unit
  whose power domain collapses to a single point at some time instant, say
  min_power == max_power: the sliding minimum dropped the zero-width piece,
  the value function came out empty, and the caller read that as no piece at
  all. The point is now emitted as a zero-width piece, which the rest of the
  machinery already handles, and a transition that really is infeasible
  closes the run instead of being walked into

- the documentation of the formulations of the ThermalUnitBlock, which
  numbered the p_t one 3 and the dynamic programming one 2, the other way
  round with respect to ptForm and DPForm and to what set_variables() does

- the intake and outtake bounds of a BatteryUnitBlock were held in a
  LB0Constraint, whose LHS is fixed at zero by the type: right for the pair
  of one-sided fences on the intake and the outtake, wrong once the pair is
  folded onto the signed active power, where the bound is two-sided and its
  charging side is negative. Generating the constraints of a battery in the
  folded form threw "cannot change LHS in a LB0Constraint"; they are now a
  BoxConstraint, which the split form uses with its default LHS of zero

## [0.7.0] - 2025-12-12

### Added 

- DesignNetworkBlockSolution

- [big] DesignNetworkBlock allowing to do design of lines across the
  time horizon

- simple stochastic case in csv2netcdf

- constant term to UCBlock

- design variables in Solution for BatteryUnitBlock,
  IntermittentUnitBlock, ThermalUnitBlock

- MinCapacityDesign for IntermittentUnitBlock and BatteryUnitBlock

- capacity expansion for Intermittent and Battery units

- [big] "compact" NetworkBlockSolution to avoid issue with netCDF
  files being very slow when writing many small sub-group

- [huge] hyperarcs in DCNetworkBlock, our quick-and-dirty solution
  to multi-energy modelling

- [big] efficiency of lines in DCNetworkBlock

- HydroUnitBlockSolution, BatteryUnitBlockSolution,
  HydroSystemUnitBlockSolution

- cycling for hydro (volume at the end of the interval equal to that
  at the beginning)

- add ActivePowerCost to HydroUnitBlock

- Include LinearTerm to IntermittentUnitBlock

- DCNetworkBlockSolution

- UCBlockSolution, UnitBlockSolution, NetworkBlockSolution

### Changed 

- type of ActivePower\_Bound\_Const for slack unit

- allow negative IntermittentUB and negative loads

- major data handling upgrade whereby instances are no longer included
  in the repo but can be downloaded

- refactored messy HydroUnitBlock constraints building

- checked the value of delta ramp-up/down

- moved node injection bound constraints to NetworkBlock

### Fixed 

- UCBlock::set\_active_power\_demand methods

- separated battery design from converter design in BatteryUnitBlock

- IntakeOuttake\_Design\_Battery constraint in BatteryUnitBlock

- Demand Battery constraints in BatteryUnitBlock

- issue in secondary and inertia demand constraints

- get\_min\_power() and get\_max\_power-89 in HydroUnitBlock

- bug in DCNetworkBlock::change\_power\_flow\_limit\_constraints()

- catastrophic blunder in NuclearUnitBlock

- bugs when getting AC/DC lines

- issue in HydroUnitBlock when having 0 pieces

- is\_cooperative in ECNB

- cleaned up factory issue in NetworkBlock

- objective in ECNB

- many minor fixes

## [0.6.3] - 2024-02-29

### Added 

- design variables in ThermalUnitBlock, BatteryUnitBlock,
  IntermittentUnitBlock

- `tools/csv2netCDF` from Energy Community Julia codebase

- `data/nc4/EC_Data` test data sets

- ECNetworkBlock

### Changed 

- adapted to new CMake / makefile organisation

- NetworkBlock can now span multiple time instants

- updated Julia and nc4 files with the stochastic logic

### Removed

- test/ moved to ThermalUnitBlock_Solver in test repository

- useless test_package

### Fixed

- bug in `ThermalUnitBlock::update_objective_start_up()` in which
  the `v_start_up` vector was being accessed at a wrong index

- bugs when retrieving and checking constraints in BatteryUnitBlock

- bug in ThermalUnitBlock::update\_objective\_start\_up()

- separation of Perspective Cuts in ThermalUnitBlock

- the 3bin formulation including the start-up and shut-down limits
  cnstrs even if the ramp ones are not present

- default value for f_MinDownTime

- too many minor others to list

## [0.6.2] - 2023-05-17

### Added

- NuclearUnitBlock (didactic)

- is_feasible() to BatteryUnitBlock, SlackUnitBlock

- IntermittentUnitBlock::set_BlockConfig()

### Changed

- updated is_feasible() in HydroUnitBlock, DCNetworkBlock,
  IntermittentUnitBlock, ThermalUnitBlock, and BatteryUnitBlock

- removed "battery_type" from BatteryUnitBlock and check if negative prices may
  occur

## [0.6.1] - 2022-07-01

### Added

- UnitBlock can be scaled (replicated)

- BatteryUnitBlock, IntermittentUnitBlock, and ThermalUnitBlock implement
  scale()

- BatteryUnitBlock and IntermittentUnitBlock can have their minimum and
  maximum power and storage levels scaled (set_kappa())

### Changed

- improved UCBlock abstract constraints code

### Fixed

- serialization of BatteryUnitBlock, HydroUnitBlock, IntermittentUnitBlock,
  NetworkBlock, ThermalUnitBlock, UCBlock

- deserialization of DCNetworkBlock and NetworkBlock

## [0.6.0] - 2021-12-08

### Added

- ThermalUnitDPSolver

- Option to add spinning reserve variables to the Objective of ThermalUnitBlock

- is_feasible() to UnitBlocks

### Fixed

- bugs in deserialization

- bug in the Objective of ThermalUnitBlock

- bugs in Constraints

- bugs in methods that are used to retrieve data

- bugs in methods to change the physical representation

## [0.5.0] - 2021-05-02

### Fixed

- too many fixes to list

## [0.4.1] - 2020-09-16

### Fixed

- generation of abstract Constraint in UCBlock

## [0.4.0] - 2020-09-16

### Added

- support for Hydro[System]UnitBlock.

## [0.3.1] - 2020-07-17

### Removed

- a bugged test file

## [0.3.0] - 2020-07-15

### Added

- methods for changing data after deserialization

- ThermalUnitBlock unit tests

- all the UCBlock codes

### Changed

- some getter methods for ThermalUnitBlock data

## [0.2.0] - 2020-03-06

### Added

- HydroSystemUnitBlock

### Fixed

- minor bugs

## [0.1.0] - 2020-02-06

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/ucblock/-/compare/0.12.0...develop
[0.12.0]: https://gitlab.com/smspp/ucblock/-/compare/0.11.0...0.12.0
[0.11.0]: https://gitlab.com/smspp/ucblock/-/compare/0.10.0...0.11.0
[0.10.0]: https://gitlab.com/smspp/ucblock/-/compare/0.9.0...0.10.0
[0.9.0]: https://gitlab.com/smspp/ucblock/-/compare/0.8.0...0.9.0
[0.8.0]: https://gitlab.com/smspp/ucblock/-/compare/0.7.0...0.8.0
[0.7.0]: https://gitlab.com/smspp/ucblock/-/compare/0.6.3...0.7.0
[0.6.3]: https://gitlab.com/smspp/ucblock/-/compare/0.6.2...0.6.3
[0.6.2]: https://gitlab.com/smspp/ucblock/-/compare/0.6.1...0.6.2
[0.6.1]: https://gitlab.com/smspp/ucblock/-/compare/0.6.0...0.6.1
[0.6.0]: https://gitlab.com/smspp/ucblock/-/compare/0.5.0...0.6.0
[0.5.0]: https://gitlab.com/smspp/ucblock/-/compare/0.4.1...0.5.0
[0.4.1]: https://gitlab.com/smspp/ucblock/-/compare/0.4.0...0.4.1
[0.4.0]: https://gitlab.com/smspp/ucblock/-/compare/0.3.1...0.4.0
[0.3.1]: https://gitlab.com/smspp/ucblock/-/compare/0.3.0...0.3.1
[0.3.0]: https://gitlab.com/smspp/ucblock/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/ucblock/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/ucblock/-/tags/0.1.0
