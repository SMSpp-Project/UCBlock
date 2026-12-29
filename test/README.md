# test

A tester for the `UCBlock` module that needs nothing but the core SMS++
library, all of its instances being built in memory.

The dynamic programming solvers of the module, i.e., `ThermalUnitDPSolver` and
`ThermalUnitExtDPSolver` on a `ThermalUnitBlock` and `NuclearUnitDPSolver`
(serial, on 1, 2 and 8 threads and searching by the bounds, with the
`ComputeConfig` of `NUDPCfg-*.txt` and `TUDPCfg-b1.txt`) and
`NuclearUnitExtDPSolver` on a `NuclearUnitBlock`, are compared with each
other and with a brute force that enumerates the commitment and runs a dynamic
programming over the integer power levels, which is exact when the costs are
linear and the data integer (the economic dispatch of a fixed commitment has
integer vertices then). The instances, some of them with an optimum known in
closed form and the others
drawn with a fixed seed, cover a horizon of one instant, the minimum up and
down times that the initial state or the end of the horizon cut, the ramps
with the limits of the start-up and of the shut-down, the commitment fixed ON
or OFF in some instants (an infeasible fixing included), the minimum times set
before the Variable are generated, the scale factor and the modulations of a
nuclear unit. The schedule each solver returns has to be feasible for the unit
and, when the abstract representation is there, to satisfy its Constraint and
to cost what the solver says. The design variable of a `ThermalUnitBlock`
with an `InvestmentCost`, on random units of 6 to 24 instants (reserves priced
and quadratic costs included), is checked against the optimum of the same
unit without it, by every variant of the two solvers that `TUDPBSCfg.txt`
attaches and by a `:MILPSolver` when the build has one. Under random fixings
of the commitment, u_t = 1 and then u_s = 0 at a later s among them, the
`:MILPSolver` on the DP formulation gives the optimum of the solvers, and its
continuous relaxation is that of the same unit with the arcs incompatible with
the fixings fixed to 0; a fixed arc, of the DP formulation or of the
restricted one, has to be refused by the solvers. The two dynamic
programming solvers of a `ConversionUnitBlock`, `ConversionUnitDPSolver` and
`ConversionUnitExtDPSolver`, with each search and pool of `CUDPBSCfg.txt`, are
compared with the `:MILPSolver` on random units with integer data (several
generators and operating rows, start-up and shut-down limits, reserves,
delays, modules, a design, a quadratic cost), before and after changes of the
prices, of the costs and of the fixings, some of them with a minimum up time
of 1 and start-up and shut-down limits, whose runs of one instant the solvers
branch on; the units they do not solve (ramps, modules with limits) have to be
refused by all of them.

`BatteryUnitDPSolver` is compared with the `:MILPSolver` that
`BUDPBSCfg.txt` attaches next to it on random `BatteryUnitBlock` of 1 to 24
instants, with and without the split of the power, the cyclic level, the
reserves, the converter, the reference schedule, an infinite power and the
standing loss, priced as a `LagBFunction` prices them and then repriced
twice: value, feasibility and cost of the schedule, infeasibility and
unboundedness have to agree. A unit with ramps, with a design variable or
with the binary variables of the charge has to be refused. With
`--battery-dp` only this test runs; `--battery-dp-count dp|milp|none` runs
the same sequence on 24 and 168 instants with one solver or none, to count
the instructions of a call.

Every `UnitBlock` and `NetworkBlock` of the module, and a `UCBlock` with no
unit or with one unit of each kind on two nodes, is then written in a netCDF
group, read back, written and read again: the two groups written by the Block
have to coincide, and the data read have to be those written, a single
instant and the optional data left out included.

The Solution of each kind of `NetworkBlock`, of a `DesignNetworkBlock` and
of a `UCBlock` on three nodes, with every Variable and dual different, is
written in netCDF in the natural format (a group per `NetworkBlock`) and in
the compressed one (all of them in a single group), with the `Configuration`
of the files `*SolCfg-*.txt`, and read back: the one read back has to write
in the Block what the one written writes, the node injections and the flows
included, and to write in netCDF what it was read from. The cases are on
the edges: a horizon of one instant and lines with no cost, hence no
auxiliary variable, an `ACNetworkBlock` with the reactive injections and no
flow, an `ECNetworkBlock` of one interval and of two. Values of a Solution
given as netCDF scalars, which its format does not have, have to be refused,
but those of a `UnitBlockSolution`, which are the same at every instant.

Finally the setters of the costs and of the scale factor of a
`ThermalUnitBlock`, and the one of the demand of a `UCBlock`, are called with
a `FakeSolver` attached: it has to receive the physical Modification, the
Objective (or the node balance) has to follow the change, with the scale
factor, and the DP solver attached to the unit has to find the new optimum.

The exit code is 0 when every check passes, printing `All tests passed!!`, and
1 otherwise, each failed check printing a line. The `makefile` builds the
executable including the `UCBlock` module and the core SMS++ library.


## Authors

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html),
see the [LICENSE](../LICENSE) file for details.
