# UCBlock

[![Pipeline](https://gitlab.com/smspp/ucblock/badges/develop/pipeline.svg)](https://gitlab.com/smspp/ucblock/-/pipelines?ref=develop)
[![Release](https://gitlab.com/smspp/ucblock/-/badges/release.svg)](https://gitlab.com/smspp/ucblock/-/releases)
[![Doxygen](https://img.shields.io/badge/docs-Doxygen-blue)](https://smspp.gitlab.io/smspp-project/)
[![Sphinx](https://img.shields.io/badge/docs-Sphinx-blue)](https://smspp.gitlab.io/smspp-project/sphinx/api/UCBlock/index.html)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://smspp.gitlab.io/smspp-project/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue.svg)](https://en.cppreference.com/w/cpp/20)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/SMSpp-Project/smspp-project/actions/workflows/platforms.yml)

A SMS++ module for modeling Unit Commitment (UC) problems in electrical power
production.

The core of the module is the `UCBlock` class which represents the UC problem.
The formulation is very flexible in that `UCBlock` only knows that is has a
bunch of generating units, each one a concrete class deriving from the abstract
base class `UnitBlock`; several of these are available, such as
`ThermalUnitBlock`, `NuclearUnitBlock`, `HydroUnitBlock`,
`HydroSystemUnitBlock`, `BatteryUnitBlock`, `IntermittentUnitBlock`,
`SlackUnitBlock` and `ConversionUnitBlock` (a plant with one commitment and
several outputs or inputs on different nodes, such as a combined heat and power
plant or a heat pump, the nodes of the network being of any energy carrier,
with coefficients that may change over time, outputs delivered with a delay,
identical modules committed one by one and a design variable). Also, `UCBlock`
knows that energy must flow between generating units and consumption points
through an energy network, represented by a concrete class deriving from the
abstract base class `NetworkBlock` (unless there is no network, i.e., the "bus"
case, which is handled directly by `UCBlock`); some of these are available, such
as `DCNetworkBlock` for the linear DC or HVDC (or hybrid) cases,
`ACNetworkBlock` for the AC case and `ECNetworkBlock` for Energy Communities
having to share the energy between users and then with the external grid, with
`OTSNetworkBlock` and `DesignNetworkBlock` also available. The system can have
several energy carriers (electricity, heat, gas, hydrogen, ...), each with its
own nodes, network and demand: the power of a unit goes to each carrier with
the efficiency of its outputs, a negative one being what the unit consumes, so
that a gas turbine, a combined heat and power plant with a fixed heat-to-power
ratio, an electrolyser or a heat pump is a unit of any kind, with its
commitment, whose outputs are on the carriers, and each generator of a
`ConversionUnitBlock` may have its output on the carrier of its own port; the
network of a carrier may have lines with a design, as that of the
electricity. Other kinds of units
and networks can easily be added, and specialised solution methods for certain
units (e.g., `ThermalUnitDPSolver` and `ThermalUnitExtDPSolver` for
`ThermalUnitBlock`, `NuclearUnitDPSolver` and `NuclearUnitExtDPSolver` for
`NuclearUnitBlock`, `ConversionUnitDPSolver` and `ConversionUnitExtDPSolver`
for `ConversionUnitBlock`, `BatteryUnitDPSolver` for `BatteryUnitBlock`) can
be developed.


## Getting started

These instructions will let you build UCBlock on your system.

The module also comes ready-made: on Ubuntu as `libsmspp-ucblock-dev` (and
`smspp-ucblock` for the tool), in vcpkg as `smspp[core,ucblock]`, and in the
other channels that the [installation
guide](https://gitlab.com/smspp/smspp-project/-/wikis/Installing-SMS++) of
SMS++ lists. What follows is about building it yourself.

### Requirements

- [SMS++ core library](https://gitlab.com/smspp/smspp)
- The headers of [PBeFS](https://github.com/dmeoli/PBeFS) and of
  [ADS](https://github.com/dmeoli/ADS) (`ThermalUnitDPSolver` runs its
  economic dispatches in parallel on a pool of threads of ADS): CMake
  downloads their sources, without building them, at the commit of PBeFS
  that `UCB_PBEFS_COMMIT` gives and at the commit of ADS that PBeFS pins,
  unless `FETCHCONTENT_SOURCE_DIR_PBEFS` and `FETCHCONTENT_SOURCE_DIR_ADS`
  give their sources or installations; the makefiles find them at
  `PBeFS_ROOT` and `ADS_ROOT`.

### Build and install with CMake

Configure and build the library with:

```sh
mkdir build
cd build
cmake ..
cmake --build .
```

The library has the same configuration options of
[SMS++](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration).

Optionally, install the library in the system with:

```sh
cmake --install .
```

### Usage with CMake

After the library is built, you can use it in your CMake project with:

```cmake
find_package(UCBlock)
target_link_libraries(<my_target> SMS++::UCBlock)
```

### Running the tests with CMake

Some unit tests will be built with the library. Launch `ctest` from the
build directory to run them. To disable them, set the option
`BUILD_TESTING` to `OFF`.

> **Note:**
> CMake will fetch and build it automatically.

### Build and install with makefiles

Carefully hand-crafted makefiles have also been developed for those unwilling
to use CMake. Makefiles build the executable in-source (in the same directory
tree where the code is) as opposed to out-of-source (in the copy of the
directory tree constructed in the build/ folder) and therefore it is more
convenient when having to recompile often, such as when developing/debugging
a new module, as opposed to the compile-and-forget usage envisioned by CMake.

Each executable using `UCBlock` has to include a "main makefile" of the
module, which typically is either [makefile-c](makefile-c) including all
necessary libraries comprised the "core SMS++" one, or
[makefile-s](makefile-s) including all necessary libraries but not the "core
SMS++" one (for the common case in which this is used together with other
modules that already include them). One relevant case is the [tester for
ThermalUnitDPSolver](https://gitlab.com/smspp/tests/-/tree/develop/ThermalUnitBlock_Solver?ref_type=heads). The makefiles in turn recursively include all the
required other makefiles, hence one should only need to edit the "main
makefile" for compilation type (C++ compiler and its options) and it all
should be good to go. In case some of the external libraries are not at their
default location, it should only be necessary to create the
`../extlib/makefile-paths` out of the `extlib/makefile-default-paths-*` for
your OS `*` and edit the relevant bits (commenting out all the rest).

Check the [SMS++ installation wiki](https://gitlab.com/smspp/smspp-project/-/wikis/Customize-the-configuration#location-of-external-libraries)
for further details.


## Data

We provide some data sets that are used, among other things, by some of the
testers of the [test repo](https://gitlab.com/smspp/tests). Since they are
large they are not included in the repo. They are automatically downloaded
by Cmake if the test repo is included, but if you are not using Cmake to
build the system you need to do it by hand, via

```sh
cd data
wget https://gitlab.com/api/v4/projects/14857791/packages/generic/nc4/latest/nc4.tgz
tar xzvf nc4.tgz
```

This builds the following folders:

- [data/nc4/1UC_Data](data/nc4/1UC_Data), which contains instances of the
  single-unit thermal UC problem, `ThermalUnitBlock`, useful to test
  specialised approaches such as the `ThermalUnitDPSolver`, and of the
  nuclear one, `NuclearUnitBlock`, among which, in `edf`, the test `Block`s
  of the nuclear unit of EDF

- [data/nc4/EC_Data](data/nc4/EC_Data), which contains instances of UC
  related to the optimal design of Energy Communities (and hence in
  particular containing `ECNetworkBlock`), in one sub-folder per kind of
  problem: `ucblock`, `tssb` (`TwoStageStochasticBlock`) and `mssb`
  (`MultiStageStochasticBlock`)

- [data/nc4/pypsa-data](data/nc4/pypsa-data), which contains the networks
  translated from PyPSA by pypsa2smspp, in the sub-folders `ucblock`,
  `pollutants` (those with pollutant budget constraints), `tssb` and `mssb`

- [data/nc4/UC_Data](data/nc4/UC_Data), which contains pure thermal and
  hydro-thermal instances produced by
  [classical random generators](https://commalab.di.unipi.it/datasets/UC)
  and widely used in the literature

- [data/nc4/plan4res-data](data/nc4/plan4res-data), which contains
  UC instances related to optimal planning of the EU-wide energy system
  developed during the [plan4res](https://www.plan4res.eu) project


## Tools

We provide some tool to generate input data for UCBlock:

- [a converter from text-based formats to netCDF](tools/nc4generator.cpp)
  that can be used to produce netCDF versions of the instances produced by
  [classical random generators](https://commalab.di.unipi.it/datasets/UC)

- [a mathpower2netCDF](tools/mathpower2netCDF/readme.txt), which contains
  a converter from instances in the [Matpower](https://matpower.org)
  format to the netCDF one of SMS++

- [a Matlab-based data generator](tools/UC2SMSpp/README.md)

- [a replicator of the thermal units of an instance](tools/replicate_units/README.md),
  which writes an instance with many times the units of a given one, the
  demand scaled accordingly

- [a converter from .yml and .csv data files](tools/csv2netCDF/README.md)
  used to describe UC instances corresponding to Energy Community design
  problems used in the [EnergyCommunity.jl JuMP
  package](https://github.com/SPSUnipi/EnergyCommunity.jl)


## Getting help

If you need support, you want to submit bugs or propose a new feature, you can
[open a new issue](https://gitlab.com/smspp/ucblock/-/issues/new).


## Contributing

Please read [CONTRIBUTING.md](CONTRIBUTING.md) for details on our code of
conduct, and the process for submitting merge requests to us.


## Authors

### Current Lead Authors

- **Antonio Frangioni**  
  Dipartimento di Informatica  
  Università di Pisa

- **Donato Meoli**  
  Dipartimento di Informatica  
  Università di Pisa

### Previous Lead Authors and Contributors

- **Tiziano Bacci**  
  Istituto di Analisi dei Sistemi ed Informatica "A. Ruberti"  
  Consiglio Nazionale delle Ricerche

- **Rafael Durbano Lobato**  
  Dipartimento di Informatica  
  Università di Pisa

- **Davide Fioriti**  
  Dipartimento di Ingegneria dell'Energia, dei Sistemi, del Territorio
  e delle Costruzioni  
  Università di Pisa

- **Ali Ghezelsoflu**  
  Dipartimento di Informatica  
  Università di Pisa

- **Niccolò Iardella**  
  Dipartimento di Informatica  
  Università di Pisa


## License

This code is provided free of charge under the [GNU Lesser General Public
License version 3.0](https://opensource.org/licenses/lgpl-3.0.html) -
see the [LICENSE](LICENSE) file for details.

## Disclaimer

The code is currently provided free of charge under an open-source license.
As such, it is provided "*as is*", without any explicit or implicit warranty
that it will properly behave or it will suit your needs. The Authors of
the code cannot be considered liable, either directly or indirectly, for
any damage or loss that anybody could suffer for having used it. More
details about the non-warranty attached to this code are available in the
license description file.
