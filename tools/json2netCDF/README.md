# json2netCDF

A small Julia tool that produces SMS++ `UCBlock` `netCDF` instances of the
**single-bus thermal Unit Commitment** problem. It takes randomly generated
realistic single-bus thermal UC instances, possibly with primary and secondary
reserve and reactive power constraints, in JSON format and converts them in the
SMS++ `netCDF` file consumed by `UCBlock`.

It is the JSON counterpart of the `csv2netCDF` tool (which targets the energy
community model): same layout, same `gen-all-nc4` driver, and the same idea of
committing only the lightweight source instances (here the JSON) while the
generated `.nc4` go to the standard `data/nc4/` location and are not committed.

## Layout

```
json2netCDF/
├── json2nc4.jl                 # the JSON -> SMS++ netCDF converter
├── gen-all-nc4                 # bash driver: (re)convert every JSON -> .nc4
├── gen-nuclear                 # bash driver: the standalone nuclear units of
│                               #   the tests of the nuclear operating rules
├── gen-nuclear-scaling         # bash driver: the nuclear units of the
│                               #   fleets at the day, two days, week and
│                               #   month horizons
├── gen-nuclear-uc              # bash driver: the single-bus UCBlock of
│                               #   nuclear and thermal units
├── Project.toml / Manifest.toml # pinned env for the converter (JSON+NCDatasets)
├── instances_singlebus/        # the JSON source instances (sb_*.json)
└── instances_singlebus_nuclear/ # the JSON of the fleets with nuclear units
```

The committed `Project.toml` + `Manifest.toml` pin only the converter's
dependencies (`JSON`, `NCDatasets`), so `julia --project=.` instantiates a
lightweight environment with no MILP solver.

The JSON under `instances_singlebus/` are the committed source of the suite;
the converter writes the `.nc4` into `../../data/nc4/UC_singlebus/`, the
standard location the tests and tools expect (and where the suite is
distributed from, not committed). The number of periods is therefore

| horizon | days | periods (= days × 96) |
|---------|------|-----------------------|
| `day`   | 1    | 96                    |
| `week`  | 7    | 672                   |
| `month` | 31   | 2976                  |

(note `month` is 31 days, i.e. 2976 periods, not 30.)

## The converter

`json2nc4.jl` reads a single-bus thermal UC JSON instance (schema
`v4.0-singlebus-reserve`, or `v4.1-singlebus-reserve-reactive-nuclear` for
the fleets with units of type `Nuclear`) and writes an `UCBlock` `netCDF` with:

- one `ThermalUnitBlock` per generator (all on node 0);
- `ActivePowerDemand` on the single node;
- optional primary (FCR) and secondary (aFRR) reserve: a single reserve zone,
  `PrimaryDemand` / `SecondaryDemand` at `UCBlock` level and `PrimaryRho` /
  `SecondaryRho` at `ThermalUnitBlock` level.

All quantities are assumed already discretised to the instance time-step
(min up/down times in periods, ramps in MW/period, costs per period) and are
copied verbatim, but for the ramps.

### Ramps

The ramps of the catalogue of the generator, which the JSON carry, are 5 to
11 times slower than the lower end of the literature. By default
(`--ramps literature`) the converter replaces them by that lower end, the
ranges of DIW Data Documentation 68 (2013), Table 26:

| type                 | % of `MaxPower` per minute |
|----------------------|----------------------------|
| `CCGT_*`             | 2                          |
| `OCGT_peaker`        | 6.7                        |
| `Oil_peaker`         | 4                          |
| `Coal_old`           | 1.5                        |
| `Lignite`            | 1                          |

times the length of a period, at most `MaxPower - MinPower`, the ramp down
keeping its ratio to the ramp up in the data. The variables are the average
powers of the periods, so the start-up limit is the largest average power
of a period that the unit begins at `MinPower` ramping at that rate,
`MinPower` plus half a ramp if it is within the range, and likewise the
shut-down limit; the secondary demand of the generator, capped by the ramp
of the fleet, follows. The nuclear units keep the ramps of the data.

`--ramps tight` keeps the ramps and the limits of the data, with which the
instances of `instances_singlebus/` and `instances_singlebus_nuclear/` were
built, and `gen-all-nc4`, `gen-nuclear`, `gen-nuclear-scaling` and
`gen-nuclear-uc` pass it.

### Start-up tiers

With `--su-tiers` the start-up cost depends on the time off, as the
start-up tiers of `ThermalUnitBlock`: the cold start costs as the constant
start-up cost of the data, and a hot and a warm start the fraction of it
that they have in the median lower bounds of the capital and maintenance
cost per start of Kumar et al., *Power Plant Cycling Costs*,
NREL/SR-5500-55433 (2012), Table 1-1, a warm start being one after the
"Warm Start Offline Hours" of the table:

| type                    | report      | hot    | warm   | from | cold |
|-------------------------|-------------|--------|--------|------|------|
| `CCGT_*`                | Gas - CC    | 35/79  | 55/79  | 5 h  | 40 h |
| `Coal_old`              | Coal - L SC | 59/105 | 65/105 | 12 h | 40 h |
| `OCGT_peaker`           | Gas - Aero  | none   | 24/32  | 0 h  | 1 h  |
| `Oil_peaker`            | Gas - Aero  | none   | 24/32  | 0 h  | 1 h  |

(L SC the large sub-critical units, Aero the aero-derivative combustion
turbines, as the peakers of 20 to 100 MW are). A tier of `h` hours begins
after `max(1, round(h / dt))` periods. The nuclear units keep the constant
cost, for which the report has no data.

### Usage

```bash
# convert one instance to an explicit output
julia --project=. json2nc4.jl in.json out.nc4
# the same with the ramps of the data
julia --project=. json2nc4.jl in.json out.nc4 --ramps tight
# (re)convert the whole suite: every instances_singlebus/*.json -> data/nc4/UC_singlebus
./gen-all-nc4
```

The conversion is deterministic: `./gen-all-nc4` regenerates the suite `.nc4`
byte for byte under `data/nc4/UC_singlebus/`.

### Standalone units

With `--thermal-single <dir>` or `--nuclear-single <dir>` the converter writes,
instead of one `UCBlock`, one standalone `ThermalUnitBlock` or
`NuclearUnitBlock` file per generator (the first `--n-units`), which the
`ThermalUnitBlock_Solver` tester reads directly. A nuclear unit gets a
time-varying linear cost that follows the demand, so that it has a reason to
change its output, and the modulation data (`--mod-time`, `--mod-frac`). The
operating rules of `NuclearUnitBlock` are added by further options (see
`julia json2nc4.jl` with no argument for the list): the longest modulation,
the length of a day and the daily limits on the modulations and the
start-ups, the length of a week and the weekly limit on the start-ups, the
deep decreases (their threshold as a fraction of the range or of
`MaxPower`, their gradient, possibly 0, whether they are counted at every
instant or once per downward modulation) and their daily limit, the costs
of the downward modulation steps, of the deep decreases and of a downward
modulation, paid once at its first step, spinning reserves, a
commitment-gated reactive box and the number of periods. Each of them is only
written when it differs from its default, so that the default output does not
change.

Three further options decide how hard the instance is, i.e., whether the
optimal schedule uses the rules at all. `--swing F` puts the trough of the
load-following target `F` of the range below `MinPower`, so that producing
there costs money rather than earning it and shutting the unit down for the
night is what it wants to do, which is what brings the minimum times, the
start-up ramp and the stability that follows a start-up into play;
`--su-frac F` scales the start-up cost, whose real value is worth thousands
of periods of production and would keep the unit from ever cycling; and
`--deep-frac F` and `--deep-grad F` place the threshold and the gradient of
the deep decreases, whose defaults (`0.4` of the range and `0.8` of the ramp)
make them too deep for the optimum to ever use one at a short horizon.

`--edf` sets the values of the nuclear units of EDF: a stable output for 2
hours after a modulation (`ModulationTime 9` at 15 minutes), modulations at
the full ramp only, 4 modulations and 2 deep decreases a day, the deep
decreases below 45% of `MaxPower` whatever their speed and counted once per
modulation, 1 start-up a week, the bands of the reserve and 3 instants of
stability after a start-up; the options given with it change any of these.
The cost of a downward modulation is the field `down_mod_start_cost` of
the data, unless `--down-start-cost` gives it.

`./gen-nuclear` builds with them the instances of the test battery
of the nuclear operating rules under `data/nc4/1UC_Data/nuclear/48/`, in
ten families of rules, and the family `x1`, the nuclear unit of the 10-unit
day fleets with the values of EDF, under `data/nc4/1UC_Data/nuclear/96/`;
`./gen-nuclear-scaling` writes the nuclear units of the 50-unit fleets with
the values of EDF at the horizons of one day, two days, one week and one
month, under `data/nc4/1UC_Data/nuclear/{96,192,672,2976}/`, in the families
`base`, which the unit follows while on throughout, `cyc`, whose trough
lies below the minimum power, and `w2`, `cyc` with 2 start-ups a week.

### Nuclear UCBlock

With `--nuclear` the converter writes one `UCBlock` whose units are
`NuclearUnitBlock`, with the same operating-rule options as above: those of
type `Nuclear` in the data, or all of them if there is none. With
`--nuclear-share F` only the largest units, whose capacity is at least `F`
of the fleet's, are nuclear, while the others stay `ThermalUnitBlock` and
balance the load around the nuclear output; `--bands-reserve` makes the low
and the high band of each nuclear unit as wide as the primary plus secondary
reserve it offers at full output, and `--mod-length 0` gives each nuclear
unit the longest modulation that never binds, so that the length of a
modulation is only set by its ramps and its bands. `./gen-nuclear-uc` builds
with `--edf` the single-bus instances of the 50-unit fleets of
`instances_singlebus_nuclear/` at the three horizons under
`data/nc4/UC_singlebus-nuclear/`.

The fleets of `instances_singlebus_nuclear/` come from the generator with a
nuclear technology modelled on the French fleet: a unit of 900, 1300, 1450
or 1650 MW (drawn with the weights 32, 20, 4 and 1 of the series), the
minimum power of its series (180, 260 and 370 MW, 25% for the largest),
ramps of 30 MW/min (900 MW) or 40 MW/min, minimum up and down times of 24
hours, a fuel cost of 8-12 EUR/MWh, and a cost of 4000 for a downward
modulation on a third of the nuclear units of a fleet. The nuclear units
are drawn until their capacity is at least a share of that of the fleet
(0.3 for the 10-unit fleets of a day, i.e., one unit, 0.45 for the 50-unit
ones), and replace base units of at least the same capacity; they come
first in the fleet.

`--nuclear-share` and `--bands-reserve` also apply to `--nuclear-single`:
the standalone files are then the nuclear units of the fleet that
`--nuclear --nuclear-share F` builds from the same source (the file name
carries the index of the unit in the fleet), with the reserve participation
of the data instead of the fixed one of `--reserve`, and their bands are as
wide as that reserve, so that a standalone unit has the rules it has in the
fleet.

## Authors

- **Antonio Frangioni**
- Dipartimento di Informatica, Universita' di Pisa
