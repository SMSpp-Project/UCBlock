#!/usr/bin/env julia
#=
  json2nc4.jl  --  Convert single-bus thermal UC instances to SMS++ netCDF.

  Usage:
    julia json2nc4.jl  <input.json>  [output.nc4]

  If output is omitted, replaces .json with .nc4 in the same directory.

  This converter targets the SINGLE-BUS, thermal-only UC instances produced by
  `generate_single_bus_uc` in DatasetGenerator_UCOTS.jl (schema
  "v4.0-singlebus-reserve"). The network / OTS part of the framework is
  intentionally ignored: instances have a single node and a single nodal
  balance, so no DCNetworkBlock / OTSNetworkBlock and no lines are written.
  The fleets of schema "v4.1-singlebus-reserve-reactive-nuclear" also have
  units of type "Nuclear", with the per-unit field `down_mod_start_cost`:
  with --nuclear (or --nuclear-single) those units are NuclearUnitBlocks.

  The produced file conforms to the SMS++ UCBlock format with:
    - one ThermalUnitBlock per generator (all on node 0);
    - ActivePowerDemand on the single node;
    - optional primary (FCR) and secondary (aFRR) reserve: a single reserve
      zone, PrimaryDemand / SecondaryDemand at UCBlock level and PrimaryRho /
      SecondaryRho at ThermalUnitBlock level.
    - optional reactive power: ReactivePowerDemand at UCBlock level and the
      commitment-gated capability MaxReactivePowerOn / MinReactivePowerOn at
      ThermalUnitBlock level (the off-state box defaults to {0}).

  All quantities are assumed to be ALREADY discretised to the instance
  time-step: minimum up/down times in PERIODS, ramps in MW/period, costs per
  period. The converter copies them verbatim, but for the ramps and the
  start-up and shut-down limits, which by default it takes from the
  literature, see `unit_ramps` (with --ramps tight those of the data), and
  for the start-up cost of --su-tiers, which depends on the time off (see
  `STARTUP_TIERS`).

  Author: Fabrizio Lacalandra / Antonio Frangioni
  Date:   2026
=#

using JSON
using NCDatasets

# =========================================================================
#  Start-up tiers
# =========================================================================

# The start-up tiers of each technology of the catalogue of the generator,
# as pairs (hours off at which the tier begins, cost of the start): the
# median lower bounds of the capital and maintenance cost of a hot, a warm
# and a cold start, in $/MW of capacity, of Table 1-1 of N. Kumar, P.
# Besuner, S. Lefton, D. Agan, D. Hilleman, "Power Plant Cycling Costs",
# NREL/SR-5500-55433, 2012, where a warm start is one after the "Warm Start
# Offline Hours" of the table, a shorter time off a hot start and a longer
# one a cold start. The combined cycles are its "Gas - CC" (warm from 5 to
# 40 hours), the old coal units its "Coal - Large Sub Critical" (12 to 40),
# and the peakers, of 20 to 100 MW, its "Gas - Aero Derivative CT" (0 to 1,
# hence no hot start). Only the ratios to the cold start are used. A
# technology that is not here (the nuclear one) keeps the constant cost.
const STARTUP_TIERS_CC   = ((0.0, 35.0), (5.0, 55.0), (40.0, 79.0))
const STARTUP_TIERS_COAL = ((0.0, 59.0), (12.0, 65.0), (40.0, 105.0))
const STARTUP_TIERS_AERO = ((0.0, 24.0), (1.0, 32.0))
const STARTUP_TIERS = Dict(
    "CCGT_efficient" => STARTUP_TIERS_CC,
    "CCGT_large"     => STARTUP_TIERS_CC,
    "CCGT_medium"    => STARTUP_TIERS_CC,
    "CCGT_small"     => STARTUP_TIERS_CC,
    "Coal_old"       => STARTUP_TIERS_COAL,
    "OCGT_peaker"    => STARTUP_TIERS_AERO,
    "Oil_peaker"     => STARTUP_TIERS_AERO,
)

"""
    def_startup_tiers(grp, c, tiers, dt)

Write in `grp` the start-up tiers of a unit whose cold start costs `c`:
each pair `(h, k)` of `tiers` (see `STARTUP_TIERS`) is a tier that begins
after `max(1, round(h / dt))` periods of `dt` hours and costs `c k / k_c`,
`k_c` the cost of the last pair, the cold start; of two tiers that begin
after the same periods the later one is kept. The StartUpCost of the unit
is then 0.
"""
function def_startup_tiers(grp, c::Float64, tiers, dt::Float64)
    delay = Int[]
    cost = Float64[]
    kc = tiers[end][2]
    for (h, k) in tiers
        L = max(1, round(Int, h / dt))
        if !isempty(delay) && delay[end] == L
            cost[end] = c * k / kc
        else
            push!(delay, L)
            push!(cost, c * k / kc)
        end
    end
    defDim(grp, "NumberStartUpTiers", length(delay))
    defVar(grp, "StartUpTierDelay", UInt32, ("NumberStartUpTiers",))[:] =
        UInt32.(delay)
    defVar(grp, "StartUpTierCost", Float64, ("NumberStartUpTiers",))[:] =
        cost
end

"""
    def_startup_cost(grp, c, th, g, su_tiers, dt)

Write in `grp` the start-up cost `c` of the unit `g`: as StartUpCost, or,
with `su_tiers`, as the start-up tiers of the technology of the unit (the
field "type" of the data, see `STARTUP_TIERS`) whose cold start costs `c`,
if the technology has them.
"""
function def_startup_cost(grp, c::Float64, th, g::Int, su_tiers::Bool,
                          dt::Float64)
    tiers = su_tiers && haskey(th, "type") ?
            get(STARTUP_TIERS, String(th["type"][g]), nothing) : nothing
    if tiers === nothing
        defVar(grp, "StartUpCost", Float64, ())[:] = c
    else
        defVar(grp, "StartUpCost", Float64, ())[:] = 0.0
        def_startup_tiers(grp, c, tiers, dt)
    end
end

# =========================================================================
#  Main conversion function
# =========================================================================

"""
    convert_json_to_nc4(json_path::String, nc_path::String)

Read a single-bus thermal UC JSON instance and write the SMS++ netCDF file.
With `nuclear` every unit is a NuclearUnitBlock, and the remaining keywords
(`rules`) are its operating rules, see `def_nuclear_rules`. `su_frac` scales
the start-up cost of every unit, whose real value is worth thousands of
periods of production and therefore keeps the whole fleet on: with it the
commitment of the marginal units becomes a decision, and they cycle. With
`su_tiers` the start-up cost depends on the time off, see
`def_startup_cost`. `ramps` chooses the ramps, see `unit_ramps`; but for
"tight" the secondary demand follows them, see `secondary_for_ramps`.

With `nuclear_share` < 1 only part of the fleet is nuclear: the units are
taken by decreasing MaxPower (the first one in the file first on a tie), and
the shortest such prefix whose capacity is at least `nuclear_share` times
that of the fleet is made of NuclearUnitBlocks, the other units staying
ThermalUnitBlocks, which balance the load around the nuclear output. See
`nuclear_units`. With `nuclear_share` = 0 the nuclear units are those of
type "Nuclear" in the data, or every unit if there is none.

The cost of a downward modulation (`DownModulationStartCost`) is the keyword
`down_start_cost` if given, otherwise the field `down_mod_start_cost` of the
unit in the data, if any.
"""
function convert_json_to_nc4(json_path::String, nc_path::String;
                             nuclear::Bool = false, mod_time::Int = 8,
                             mod_frac::Float64 = 0.25,
                             su_frac::Float64 = 1.0, su_tiers::Bool = false,
                             nuclear_share::Float64 = 0.0,
                             ramps::String = "literature", rules...)

    data = JSON.parsefile(json_path)

    meta = data["metadata"]
    th   = data["generators"]["thermal"]

    n_gen     = Int(meta["n_gen"])
    n_periods = Int(meta["n_periods"])

    # --- single-bus sanity check -----------------------------------------
    n_bus = Int(get(meta, "n_bus", 1))
    n_bus == 1 || error("json2nc4: this converter only handles single-bus " *
                        "instances (n_bus = $n_bus). Network/OTS is out of scope.")

    # --- thermal generator data ------------------------------------------
    p_min         = Float64.(th["p_min"])
    p_max         = Float64.(th["p_max"])
    c_lin         = Float64.(th["c_lin"])
    c_quad        = Float64.(th["c_quad"])
    c_fixed       = Float64.(th["c_fixed"])
    startup_cost  = Float64.(th["startup_cost"])
    min_up_time   = Int.(th["min_up_time"])
    min_down_time = Int.(th["min_down_time"])
    ramp_up, ramp_down, ramp_up_str, ramp_down_str = unit_ramps(data, ramps)
    pt0           = Float64.(th["pt0"])
    storia0       = Int.(th["storia0"])

    # reserve participation factors (optional)
    primary_rho   = haskey(th, "primary_rho")   ? Float64.(th["primary_rho"])   : zeros(n_gen)
    secondary_rho = haskey(th, "secondary_rho") ? Float64.(th["secondary_rho"]) : zeros(n_gen)

    # the units that are NuclearUnitBlocks, and the cost of their downward
    # modulations
    by_type = nuclear_share <= 0 && any(typed_nuclear(th))
    is_nuclear = !nuclear ? falses(n_gen) :
                 by_type ? typed_nuclear(th) :
                 nuclear_units(p_max, nuclear_share > 0 ? nuclear_share : 1.0)
    rules = down_start_costs(th, n_gen; rules...)

    # --- demand: single load = total system demand -----------------------
    # loads.profile is a 1-element list whose entry is the length-n_periods
    # total demand series.
    demand = Float64.(data["loads"]["profile"][1])
    length(demand) == n_periods ||
        error("json2nc4: demand length $(length(demand)) != n_periods $n_periods")

    # --- reserve demand (optional) ---------------------------------------
    has_reserve     = haskey(data, "reserve")
    has_primary     = has_reserve && haskey(data["reserve"], "primary_demand")
    has_secondary   = has_reserve && haskey(data["reserve"], "secondary_demand")
    primary_demand   = has_primary   ? Float64.(data["reserve"]["primary_demand"])   : Float64[]
    secondary_demand = has_secondary ? Float64.(data["reserve"]["secondary_demand"]) : Float64[]
    has_secondary && ramps != "tight" &&
        (secondary_demand = secondary_for_ramps(data, demand, ramp_up,
                                                  ramp_down))

    # --- reactive power (optional) ---------------------------------------
    # A "reactive" block carries the system reactive demand; each thermal unit
    # then offers reactive power within a [min, max] capability band.
    has_reactive    = haskey(data, "reactive")
    reactive_demand = has_reactive ? Float64.(data["reactive"]["reactive_demand"]) : Float64[]
    max_reactive    = has_reactive ? Float64.(th["max_reactive_power"]) : Float64[]
    min_reactive    = has_reactive ? Float64.(th["min_reactive_power"]) : Float64[]
    if has_reactive
        length(reactive_demand) == n_periods ||
            error("json2nc4: reactive demand length $(length(reactive_demand)) " *
                  "!= n_periods $n_periods")
    end

    # =====================================================================
    #  Write netCDF file
    # =====================================================================
    isfile(nc_path) && rm(nc_path)

    NCDataset(nc_path, "c") do ds

        # --- Root: SMS++ Block file header -------------------------------
        ds.attrib["SMS++_file_type"] = Int64(1)   # Block file

        # --- Block_0: the UCBlock ----------------------------------------
        blk = defGroup(ds, "Block_0")
        blk.attrib["type"] = "UCBlock"

        # --- Dimensions --------------------------------------------------
        defDim(blk, "TimeHorizon", n_periods)
        defDim(blk, "NumberUnits", n_gen)
        defDim(blk, "NumberNodes", 1)
        defDim(blk, "NumberElectricalGenerators", n_gen)

        # reserve zones: a single zone each; PrimaryZones/SecondaryZones are
        # NOT written, so by default every node belongs to zone 0.
        if has_primary
            defDim(blk, "NumberPrimaryZones", 1)
        end
        if has_secondary
            defDim(blk, "NumberSecondaryZones", 1)
        end

        # --- GeneratorNode: every generator on node 0 --------------------
        v_gn = defVar(blk, "GeneratorNode", UInt32, ("NumberElectricalGenerators",))
        v_gn[:] = fill(UInt32(0), n_gen)

        # --- ActivePowerDemand(NumberNodes, TimeHorizon) in C order ------
        # NCDatasets is column-major, so list dims reversed and store a
        # (TimeHorizon, NumberNodes) = (n_periods, 1) array.
        v_apd = defVar(blk, "ActivePowerDemand", Float64,
                       ("TimeHorizon", "NumberNodes"))
        v_apd[:, :] = reshape(demand, n_periods, 1)

        # --- PrimaryDemand(NumberPrimaryZones, TimeHorizon) in C order ---
        if has_primary
            v_pd = defVar(blk, "PrimaryDemand", Float64,
                          ("TimeHorizon", "NumberPrimaryZones"))
            v_pd[:, :] = reshape(primary_demand, n_periods, 1)
        end
        if has_secondary
            v_sd = defVar(blk, "SecondaryDemand", Float64,
                          ("TimeHorizon", "NumberSecondaryZones"))
            v_sd[:, :] = reshape(secondary_demand, n_periods, 1)
        end

        # --- ReactivePowerDemand(NumberNodes, TimeHorizon) in C order ----
        if has_reactive
            v_rpd = defVar(blk, "ReactivePowerDemand", Float64,
                           ("TimeHorizon", "NumberNodes"))
            v_rpd[:, :] = reshape(reactive_demand, n_periods, 1)
        end

        # =================================================================
        #  UnitBlock sub-groups (one ThermalUnitBlock per generator)
        # =================================================================
        for g in 1:n_gen
            ug = defGroup(blk, "UnitBlock_$(g-1)")
            ug.attrib["type"] = is_nuclear[g] ? "NuclearUnitBlock" :
                                                "ThermalUnitBlock"

            defVar(ug, "MinPower",      Float64, ())[:] = p_min[g]
            defVar(ug, "MaxPower",      Float64, ())[:] = p_max[g]
            defVar(ug, "LinearTerm",    Float64, ())[:] = c_lin[g]
            defVar(ug, "QuadTerm",      Float64, ())[:] = c_quad[g]
            defVar(ug, "ConstTerm",     Float64, ())[:] = c_fixed[g]
            def_startup_cost(ug, su_frac * startup_cost[g], th, g, su_tiers,
                             Float64(get(meta, "dt_hours", 1.0)))
            defVar(ug, "DeltaRampUp",   Float64, ())[:] = ramp_up[g]
            defVar(ug, "DeltaRampDown", Float64, ())[:] = ramp_down[g]
            defVar(ug, "StartUpLimit",  Float64, ())[:] = min(ramp_up_str[g],   p_max[g])
            defVar(ug, "ShutDownLimit", Float64, ())[:] = min(ramp_down_str[g], p_max[g])
            defVar(ug, "MinUpTime",     UInt32,  ())[:] = UInt32(min_up_time[g])
            defVar(ug, "MinDownTime",   UInt32,  ())[:] = UInt32(min_down_time[g])
            defVar(ug, "InitialPower",  Float64, ())[:] = pt0[g]
            defVar(ug, "InitUpDownTime", Int32,  ())[:] = Int32(storia0[g])

            # reserve participation factors (scalar, constant over time).
            # Written only when the corresponding reserve zone exists AND the
            # unit actually offers that reserve (rho > 0).
            if has_primary && primary_rho[g] > 0.0
                defVar(ug, "PrimaryRho", Float64, ())[:] = primary_rho[g]
            end
            if has_secondary && secondary_rho[g] > 0.0
                defVar(ug, "SecondaryRho", Float64, ())[:] = secondary_rho[g]
            end

            # reactive-power capability, gated by the commitment: a stopped
            # unit produces essentially no reactive power, so the json capability
            # band is the on-state coefficient (^on) and the off-state box is
            # {0}. This realises the state-dependent bound Qoff + Qon*u_t of
            # ThermalUnitBlock; the ^off terms default to 0 (unit off => q = 0).
            if has_reactive
                defVar(ug, "MaxReactivePowerOn", Float64, ())[:] = max_reactive[g]
                defVar(ug, "MinReactivePowerOn", Float64, ())[:] = min_reactive[g]
            end

            # nuclear modulation data (only when emitting NuclearUnitBlocks).
            # Constant modulation ramps = mod_frac * the thermal ramps; the unit
            # is free to modulate from the start (InitModulation = ModulationTime).
            # The time-varying incentive to ramp comes from the UCBlock demand.
            if is_nuclear[g]
                defVar(ug, "ModulationTime",  UInt32, ())[:] = UInt32(mod_time)
                defVar(ug, "InitModulation",  UInt32, ())[:] = UInt32(mod_time)
                defVar(ug, "ModulationDeltaRampUp",   Float64, ())[:] =
                    mod_frac * ramp_up[g]
                defVar(ug, "ModulationDeltaRampDown", Float64, ())[:] =
                    mod_frac * ramp_down[g]
                def_nuclear_rules(ug, p_min[g], p_max[g], ramp_up[g], ramp_down[g];
                                  reserve_mw = (primary_rho[g] + secondary_rho[g]) *
                                               p_max[g],
                                  unit_rules(rules, g)...)
            end
        end

        # --- Informational metadata on Block_0 ---------------------------
        blk.attrib["source_json"] = basename(json_path)
        blk.attrib["n_gen"]       = n_gen
        blk.attrib["n_periods"]   = n_periods
        blk.attrib["dt_hours"]    = Float64(get(meta, "dt_hours", 1.0))
        haskey(meta, "horizon") && (blk.attrib["horizon"] = meta["horizon"])
        haskey(meta, "seed")    && (blk.attrib["seed"]    = meta["seed"])
        nuclear && (by_type || 0 < nuclear_share < 1) &&
            (blk.attrib["n_nuclear"] = count(is_nuclear))
    end  # NCDataset

    println("Written: $nc_path")
    println("  Generators: $n_gen, Periods: $n_periods, " *
            "Primary reserve: $(has_primary ? "yes" : "no"), " *
            "Secondary reserve: $(has_secondary ? "yes" : "no"), " *
            "Reactive power: $(has_reactive ? "yes" : "no")")
end


# =========================================================================
#  Ramps
# =========================================================================

# the ramp rate of a type, in % of MaxPower per minute: the lower end of the
# ranges of DIW Data Documentation 68 (2013), Table 26
const LITERATURE_RAMPS = Dict("CCGT_efficient" => 2.0, "CCGT_large" => 2.0,
                              "CCGT_medium" => 2.0, "CCGT_small" => 2.0,
                              "OCGT_peaker" => 6.7, "Oil_peaker" => 4.0,
                              "Coal_old" => 1.5, "Lignite" => 1.0)

"""
    unit_ramps(data, ramps) -> (ramp_up, ramp_down, su, sd)

The ramps (MW per period) and the start-up and shut-down limits (MW) of the
thermal units of `data`. With `ramps` = "tight" they are those of the data,
i.e., of the catalogue of the generator, 5 to 11 times slower than the
lower end of the literature. With "literature" a unit of a type of
`LITERATURE_RAMPS`, whose rate is R MW/min, ramps up by E = R D in a period
of D minutes, at most MaxPower - MinPower, and down by as much times the
ratio of its two ramps in the data. The variables are the average powers of
the periods, so the start-up limit is the largest average power of a period
that the unit begins at MinPower ramping up at the rate R,

    MinPower + E / 2                            if E <= MaxPower - MinPower,
    MaxPower - (MaxPower - MinPower)^2 / (2 E)  otherwise,

and the shut-down limit the same with the ramp down, the unit ending the
period at MinPower. The units of the other types (Nuclear) keep the values
of the data.
"""
function unit_ramps(data, ramps::String)
    th = data["generators"]["thermal"]
    up = Float64.(th["ramp_up"])
    dn = Float64.(th["ramp_down"])
    su = Float64.(th["ramp_up_str"])
    sd = Float64.(th["ramp_down_str"])
    ramps == "tight" && return (up, dn, su, sd)
    ramps == "literature" ||
        error("unit_ramps: ramps \"$ramps\" is neither literature nor tight")
    haskey(th, "type") || return (up, dn, su, sd)
    p_min = Float64.(th["p_min"])
    p_max = Float64.(th["p_max"])
    D = 60 * Float64(get(data["metadata"], "dt_hours", 1.0))
    for g in eachindex(up)
        rate = get(LITERATURE_RAMPS, th["type"][g], 0.0)
        rate > 0 || continue
        r = p_max[g] - p_min[g]
        Eu = rate / 100 * p_max[g] * D
        Ed = up[g] > 0 ? Eu * dn[g] / up[g] : Eu
        su[g] = Eu <= r ? p_min[g] + Eu / 2 : p_max[g] - r^2 / (2 * Eu)
        sd[g] = Ed <= r ? p_min[g] + Ed / 2 : p_max[g] - r^2 / (2 * Ed)
        up[g] = min(Eu, r)
        dn[g] = min(Ed, r)
    end
    return (up, dn, su, sd)
end

"""
    secondary_for_ramps(data, demand, ramp_up, ramp_down; kappa)

The secondary demand of the generator for the ramps `ramp_up`, `ramp_down`:
that of the ENTSO-E formula, sqrt(a L + b^2) - b on the demand L of the
period, capped so that it, the primary demand and the change of the demand
since the previous period fit within `kappa` times the ramp
min(ramp_up, ramp_down) of the fleet.
"""
function secondary_for_ramps(data, demand, ramp_up, ramp_down;
                             kappa::Float64 = 0.7)
    meta = data["metadata"]
    a = Float64(meta["afrr_a"])
    b = Float64(meta["afrr_b"])
    rsv = data["reserve"]
    primary = haskey(rsv, "primary_demand") ?
              Float64.(rsv["primary_demand"]) : zeros(length(demand))
    m_fleet = sum(min.(ramp_up, ramp_down))
    dD = [0.0; abs.(diff(demand))]
    return min.(sqrt.(a .* demand .+ b^2) .- b,
                max.(0.0, kappa * m_fleet .- primary .- dD))
end

# =========================================================================
#  Standalone single-unit ThermalUnitBlock instances (for testing TUDPS)
# =========================================================================

"""
    emit_thermal_single_tubs(json_path, outdir; n_units, su_tiers, ramps)

For the first `n_units` thermal generators of the JSON instance, write a
*standalone* ThermalUnitBlock netCDF file (one per unit) directly testable by
the ThermalUnitBlock_Solver tester.

Each file carries the unit's thermal data and a *time-varying* `LinearTerm`
synthesised from the system demand profile so that the unit is incentivised
to follow the load and therefore to ramp and cycle: a standalone unit with
constant costs would just sit at a constant power (or off) and the solvers
under comparison would only meet trivial schedules.

The unconstrained per-period optimum of `a p^2 + b_t p` is `p* = -b_t/(2a)`;
we set `b_t = -2 a * p_target_t` so that `p*` tracks `p_target_t`, a
load-following target swinging between `MinPower` and `MaxPower` with the
(normalised) demand.

Returns the list of written file paths.
"""
function emit_thermal_single_tubs(json_path::String, outdir::String;
                                  n_units::Int = 5, su_tiers::Bool = false,
                                  ramps::String = "literature")
    data = JSON.parsefile(json_path)
    meta = data["metadata"]
    th   = data["generators"]["thermal"]
    n_gen     = Int(meta["n_gen"])
    n_periods = Int(meta["n_periods"])

    p_min         = Float64.(th["p_min"])
    p_max         = Float64.(th["p_max"])
    c_quad        = Float64.(th["c_quad"])
    startup_cost  = Float64.(th["startup_cost"])
    min_up_time   = Int.(th["min_up_time"])
    min_down_time = Int.(th["min_down_time"])
    ramp_up, ramp_down, ramp_up_str, ramp_down_str = unit_ramps(data, ramps)
    # a standalone unit enters the horizon on at its minimum power, with a
    # day of history beyond its minimum up time, whatever the initial state
    # of the fleet it is taken from
    ppd           = round(Int, 24 / Float64(get(meta, "dt_hours", 0.25)))
    pt0           = copy(p_min)
    storia0       = min_up_time .+ ppd

    demand = Float64.(data["loads"]["profile"][1])
    dmin, dmax = extrema(demand)
    dn = dmax > dmin ? (demand .- dmin) ./ (dmax - dmin) : fill(0.5, n_periods)

    mkpath(outdir)
    base = splitext(basename(json_path))[1]
    K = min(n_units, n_gen)
    written = String[]

    for g in 1:K
        # ensure a strictly positive quadratic so the vertex p* is well defined
        a = c_quad[g] > 1e-9 ? c_quad[g] : 0.01
        p_target = p_min[g] .+ dn .* (p_max[g] - p_min[g])
        lin = -2.0 .* a .* p_target           # places p* on the load-following target

        nc_path = joinpath(outdir, "$(base)_TUB$(g-1).nc4")
        isfile(nc_path) && rm(nc_path)
        NCDataset(nc_path, "c") do ds
            ds.attrib["SMS++_file_type"] = Int64(1)   # Block file
            blk = defGroup(ds, "Block_0")
            blk.attrib["type"] = "ThermalUnitBlock"

            defDim(blk, "TimeHorizon", n_periods)
            defDim(blk, "NumberIntervals", n_periods)

            defVar(blk, "MinPower",       Float64, ())[:] = p_min[g]
            defVar(blk, "MaxPower",       Float64, ())[:] = p_max[g]
            defVar(blk, "DeltaRampUp",    Float64, ())[:] = ramp_up[g]
            defVar(blk, "DeltaRampDown",  Float64, ())[:] = ramp_down[g]
            defVar(blk, "QuadTerm",       Float64, ())[:] = a
            defVar(blk, "LinearTerm",     Float64, ("NumberIntervals",))[:] = lin
            # ConstTerm = 0 so that being on is *profitable* (the per-period
            # cost at the load-following target is -a*p_target^2 < 0): the
            # unit then wants to stay on and track the demand, so ramps and
            # start-up/shut-down limits actually bind
            defVar(blk, "ConstTerm",      Float64, ())[:] = 0.0
            def_startup_cost(blk, startup_cost[g], th, g, su_tiers,
                             Float64(get(meta, "dt_hours", 0.25)))
            defVar(blk, "StartUpLimit",   Float64, ())[:] = min(ramp_up_str[g],   p_max[g])
            defVar(blk, "ShutDownLimit",  Float64, ())[:] = min(ramp_down_str[g], p_max[g])
            defVar(blk, "MinUpTime",      UInt32,  ())[:] = UInt32(min_up_time[g])
            defVar(blk, "MinDownTime",    UInt32,  ())[:] = UInt32(min_down_time[g])
            defVar(blk, "InitialPower",   Float64, ())[:] = pt0[g]
            defVar(blk, "InitUpDownTime", Int32,   ())[:] = Int32(storia0[g])

            blk.attrib["source_json"] = basename(json_path)
            blk.attrib["unit"]        = g - 1
            blk.attrib["n_periods"]   = n_periods
        end
        push!(written, nc_path)
        println("Written: $nc_path  (ThermalUnitBlock, $n_periods periods)")
    end
    return written
end

# =========================================================================
#  The operating rules of a NuclearUnitBlock
# =========================================================================

"""
    nuclear_units(p_max, share)

The units of the fleet that are nuclear: taken by decreasing `p_max` (the
first one in the file first on a tie), the shortest such prefix whose total
`p_max` is at least `share` times that of the fleet. `share` = 1 makes every
unit nuclear. Deterministic, no random draw.
"""
function nuclear_units(p_max::Vector{Float64}, share::Float64)
    0.0 < share <= 1.0 || error("nuclear_units: share $share not in (0, 1]")
    is_nuc = falses(length(p_max))
    share >= 1.0 && return .!is_nuc
    goal = share * sum(p_max)
    cap = 0.0
    for g in sortperm(p_max; rev = true, alg = MergeSort)
        cap >= goal && break
        is_nuc[g] = true
        cap += p_max[g]
    end
    return is_nuc
end

"""
    typed_nuclear(th) -> BitVector

The units of type "Nuclear" in the thermal block `th` of the data (none if
the data have no type).
"""
typed_nuclear(th) = haskey(th, "type") ? BitVector(th["type"] .== "Nuclear") :
                                         falses(length(th["p_min"]))

"""
    down_start_costs(th, n; rules...) -> Dict

The keywords `rules` with `down_start_cost` turned into a vector over the `n`
units: the keyword if given, the same for every unit, otherwise the field
`down_mod_start_cost` of the data, otherwise 0. `unit_rules` gives back the
keywords of one unit.
"""
function down_start_costs(th, n::Int; rules...)
    d = Dict{Symbol,Any}(rules)
    d[:down_start_cost] =
        haskey(d, :down_start_cost) ? fill(Float64(d[:down_start_cost]), n) :
        haskey(th, "down_mod_start_cost") ?
            Float64.(th["down_mod_start_cost"]) : zeros(n)
    return d
end

unit_rules(d::Dict{Symbol,Any}, g::Int) =
    Dict{Symbol,Any}(k => (k == :down_start_cost ? v[g] : v) for (k, v) in d)

"""
    off_ramp(b, p_min, p_max, ramp_up, ramp_down) -> Float64

The threshold `b` moved, if needed, so that neither its distance from
`p_min` nor the one from `p_max` is within a tenth of a ramp (up or down) of
a whole number of ramps: a unit moving at full ramp then never lands on it up
to the last bits. `b` is rounded to 1e-3 and shifted by eighths of the
smaller ramp, the nearest acceptable first. Deterministic, no random draw.
"""
function off_ramp(b, p_min, p_max, ramp_up, ramp_down)
    d = min(ramp_up, ramp_down)
    ok(x) = all(let k = abs(x - r) / s; abs(k - round(k)) >= 0.1 end
                for r in (p_min, p_max), s in (ramp_up, ramp_down))
    for j in 0:64, sg in (1, -1)
        x = round(b + sg * j * d / 8; digits = 3)
        p_min < x < p_max && ok(x) && return x
    end
    error("off_ramp: no threshold near $b")
end

"""
    def_nuclear_rules(grp, p_min, p_max, ramp_up, ramp_down; mod_length, day_length,
                      mods_per_day, starts_per_day, deep, deeps_per_day,
                      down_cost, deep_cost)

Write into the NuclearUnitBlock group `grp` the operating rules of the
nuclear units (see NuclearUnitBlock), each only when it differs from its
default, so that with the default keywords nothing is written and the unit is
the original model:

- `mod_length`: `MaxModulationLength`, the longest modulation (1 = single
  instant, the original model; 0 = `floor((p_max - p_min) / min(ramp_up,
  ramp_down)) + 1`, the smallest value that never binds, so that the length
  of a modulation is only set by the ramps and by the bands);
- `stab_start`: `StabilityAfterStartUp`, the instants of stability that follow
  a start-up (0 = none);
- `bands`: the fraction of the range of the output at which the two
  breakpoints of `PowerBands` are put (0 = the output is not banded); a
  negative value puts them at `p_min + reserve_mw` and `p_max - reserve_mw`,
  i.e., the low and the high band are those in which the unit cannot hold
  its whole reserve, `reserve_mw` being the primary plus the secondary
  reserve it offers at full output (no bands if `reserve_mw` is 0 or the two
  breakpoints would not be increasing);
- `init_off`: the unit enters the horizon off, and its start-up cost is
  zeroed, so that it does start up inside the horizon;
- `day_length`, `mods_per_day`, `starts_per_day`: `DayLength` and the daily
  limits on the modulations and the start-ups (-1 = unlimited);
- `starts_per_week`, `week_length`: the weekly limit on the start-ups (-1 =
  unlimited) and `WeekLength` (0 = not written, i.e., 7 days, or the
  horizon if there are no days);
- `deep`: add the deep decreases, with threshold `MinPower + deep_frac
  (MaxPower - MinPower)`, or `deep_pn MaxPower` if `deep_pn` > 0, and
  gradient `deep_grad DeltaRampDown` (0 = no condition on the speed), and
  `deeps_per_day` of them at most per day (-1 = unlimited); with
  `deep_count` = 1 a deep decrease is counted once per downward modulation
  (`DeepDecreaseCount`, 0 = at every instant that meets the conditions);
- `down_cost`, `deep_cost`, `down_start_cost`: the cost of a downward
  modulation step, of a deep decrease and of a downward modulation, paid
  once at its first step (0 = none).

The breakpoints and the deep-decrease threshold are kept away from the whole
numbers of ramps from `MinPower` and `MaxPower` by `off_ramp`.
"""
function def_nuclear_rules(grp, p_min::Float64, p_max::Float64,
                           ramp_up::Float64, ramp_down::Float64;
                           mod_length::Int = 1, stab_start::Int = 0,
                           bands::Float64 = 0.0, reserve_mw::Float64 = 0.0,
                           day_length::Int = 0,
                           mods_per_day::Int = -1, starts_per_day::Int = -1,
                           starts_per_week::Int = -1, week_length::Int = 0,
                           deep::Bool = false, deeps_per_day::Int = -1,
                           deep_frac::Float64 = 0.4, deep_pn::Float64 = 0.0,
                           deep_grad::Float64 = 0.8, deep_count::Int = 0,
                           down_cost::Float64 = 0.0, deep_cost::Float64 = 0.0,
                           down_start_cost::Float64 = 0.0)
    mod_length == 0 &&
        (mod_length = floor(Int, (p_max - p_min) / min(ramp_up, ramp_down)) + 1)
    mod_length != 1 &&
        (defVar(grp, "MaxModulationLength", UInt32, ())[:] = UInt32(mod_length))
    stab_start > 0 &&
        (defVar(grp, "StabilityAfterStartUp", UInt32, ())[:] = UInt32(stab_start))
    # the width of the low and of the high band
    width = bands > 0 ? bands * (p_max - p_min) : bands < 0 ? reserve_mw : 0.0
    if width > 0 && p_min + width < p_max - width
        # the two breakpoints, `width` above p_min and below p_max
        b = [off_ramp(p_min + width, p_min, p_max, ramp_up, ramp_down),
             off_ramp(p_max - width, p_min, p_max, ramp_up, ramp_down)]
        if b[1] < b[2]
            defDim(grp, "NumberPowerBands", 2)
            defVar(grp, "PowerBands", Float64, ("NumberPowerBands",))[:] = b
        end
    end
    day_length > 0 &&
        (defVar(grp, "DayLength", UInt32, ())[:] = UInt32(day_length))
    mods_per_day >= 0 &&
        (defVar(grp, "ModulationsPerDay", UInt32, ())[:] = UInt32(mods_per_day))
    starts_per_day >= 0 &&
        (defVar(grp, "StartUpsPerDay", UInt32, ())[:] = UInt32(starts_per_day))
    starts_per_week >= 0 &&
        (defVar(grp, "StartUpsPerWeek", UInt32, ())[:] =
             UInt32(starts_per_week))
    week_length > 0 &&
        (defVar(grp, "WeekLength", UInt32, ())[:] = UInt32(week_length))
    if deep
        thr = deep_pn > 0 ? deep_pn * p_max :
                            p_min + deep_frac * (p_max - p_min)
        defVar(grp, "DeepDecreaseThreshold", Float64, ())[:] =
            off_ramp(thr, p_min, p_max, ramp_up, ramp_down)
        defVar(grp, "DeepDecreaseGradient", Float64, ())[:] =
            deep_grad * ramp_down
        deeps_per_day >= 0 &&
            (defVar(grp, "DeepDecreasesPerDay", UInt32, ())[:] = UInt32(deeps_per_day))
        deep_cost > 0 &&
            (defVar(grp, "DeepDecreaseCost", Float64, ())[:] = deep_cost)
        deep_count != 0 &&
            (defVar(grp, "DeepDecreaseCount", UInt32, ())[:] =
                 UInt32(deep_count))
    end
    down_cost > 0 &&
        (defVar(grp, "DownModulationCost", Float64, ())[:] = down_cost)
    down_start_cost > 0 &&
        (defVar(grp, "DownModulationStartCost", Float64, ())[:] =
             down_start_cost)
    return nothing
end


# =========================================================================
#  Standalone single-unit NuclearUnitBlock instances (for testing NUDPS)
# =========================================================================

"""
    emit_nuclear_single_tubs(json_path, outdir; mod_time, mod_frac, n_units)

For the first `n_units` thermal generators of the JSON instance, write a
*standalone* NuclearUnitBlock netCDF file (one per unit) directly testable by
the ThermalUnitBlock_Solver tester (a NuclearUnitBlock is-a ThermalUnitBlock).

Each file carries the unit's thermal data plus the modulation data, and a
*time-varying* `LinearTerm` synthesised from the system demand profile so that
the unit is incentivised to follow the load and therefore to ramp: with the
small modulation ramp `mod_frac * Delta`, big moves require a modulation, which
the window constraint limits. This is what exercises the new DP logic; a
standalone unit with constant costs would just sit at a constant power and never
modulate.

The unconstrained per-period optimum of `a p^2 + b_t p` is `p* = -b_t/(2a)`; we
set `b_t = -2 a * p_target_t` so that `p*` tracks `p_target_t`, a load-following
target swinging between `MinPower` and `MaxPower` with the (normalised) demand,
or, with `swing`, between a trough that lies *below* `MinPower` and `MaxPower`,
so that in the trough the unit is better off shut down and the commitment is a
decision rather than a foregone conclusion.

The remaining keywords add the operating rules of the nuclear units
(see NuclearUnitBlock), each only when it differs from its default, so that
the default output is unchanged:

- `periods`: keep only the first `periods` periods (0 = all);
- `mod_length`: `MaxModulationLength`, the longest modulation (1 = single
  instant, the original model);
- `stab_start`: `StabilityAfterStartUp`, the instants of stability that follow
  a start-up (0 = none);
- `bands`: the fraction of the range of the output at which the two
  breakpoints of `PowerBands` are put (0 = the output is not banded), or a
  negative value for a low and a high band as wide as the primary plus the
  secondary reserve of the unit at full output (see `def_nuclear_rules`);
- `init_off`: the unit enters the horizon off, and its start-up cost is
  zeroed, so that it does start up inside the horizon;
- `swing`: how far below `MinPower`, as a fraction of the range, the trough of
  the load-following target goes, which is what makes shutting down worth it
  (0 = the target stays within `[MinPower, MaxPower]`);
- `su_frac`: the start-up cost is multiplied by this, so that a unit whose one
  is worth thousands of periods of production can still afford to cycle;
- `day_length`, `mods_per_day`, `starts_per_day`: `DayLength` and the daily
  limits on the modulations and the start-ups (-1 = unlimited);
- `starts_per_week`, `week_length`: the weekly limit on the start-ups (-1 =
  unlimited) and `WeekLength` (0 = not written);
- `deep`, `deeps_per_day`, `deep_frac`, `deep_pn`, `deep_grad`,
  `deep_count`: the deep decreases (see `def_nuclear_rules`);
- `down_cost`, `deep_cost`, `down_start_cost`: the cost of a downward
  modulation step, of a deep decrease and of a downward modulation (0 =
  none; `down_start_cost`, if not given, from the data, see
  `down_start_costs`);
- `reserve`: primary and secondary spinning reserve (`PrimaryRho = 0.05`,
  `SecondaryRho = 0.08`, or those of the data with `nuclear_share` or with
  units of type "Nuclear");
- `reactive`: a commitment-gated reactive box (`[-1, 1]` when off, widened by
  `[-0.3, 0.45] MaxPower` when on);
- `nuclear_share`: if positive, the units are not the first `n_units` but
  those that a fleet with this nuclear share makes nuclear (see
  `nuclear_units`), with the reserve participation of the data, so that
  each file is a unit of the fleet of `--nuclear --nuclear-share` (the file
  name carries its index in the fleet); if 0 and the data have units of
  type "Nuclear", the units are those, in the same way;
- `ramps`: the ramps, see `unit_ramps`;
- `suffix`: appended to the name of each file.

Returns the list of written file paths.
"""
function emit_nuclear_single_tubs(json_path::String, outdir::String;
                                  mod_time::Int = 8, mod_frac::Float64 = 0.25,
                                  n_units::Int = 5, periods::Int = 0,
                                  mod_length::Int = 1, stab_start::Int = 0,
                                  bands::Float64 = 0.0, day_length::Int = 0,
                                  mods_per_day::Int = -1,
                                  starts_per_day::Int = -1,
                                  starts_per_week::Int = -1,
                                  week_length::Int = 0,
                                  init_off::Bool = false,
                                  swing::Float64 = 0.0,
                                  su_frac::Float64 = 1.0,
                                  su_tiers::Bool = false,
                                  deep::Bool = false, deeps_per_day::Int = -1,
                                  deep_frac::Float64 = 0.4,
                                  deep_pn::Float64 = 0.0,
                                  deep_grad::Float64 = 0.8,
                                  deep_count::Int = 0,
                                  down_cost::Float64 = 0.0,
                                  deep_cost::Float64 = 0.0,
                                  down_start_cost::Union{Nothing,Float64} =
                                      nothing,
                                  reserve::Bool = false,
                                  reactive::Bool = false,
                                  nuclear_share::Float64 = 0.0,
                                  ramps::String = "literature",
                                  suffix::String = "")
    data = JSON.parsefile(json_path)
    meta = data["metadata"]
    th   = data["generators"]["thermal"]
    n_gen     = Int(meta["n_gen"])
    n_periods = Int(meta["n_periods"])

    p_min         = Float64.(th["p_min"])
    p_max         = Float64.(th["p_max"])
    c_lin         = Float64.(th["c_lin"])
    c_quad        = Float64.(th["c_quad"])
    c_fixed       = Float64.(th["c_fixed"])
    startup_cost  = Float64.(th["startup_cost"])
    min_up_time   = Int.(th["min_up_time"])
    min_down_time = Int.(th["min_down_time"])
    ramp_up, ramp_down, ramp_up_str, ramp_down_str = unit_ramps(data, ramps)
    # a standalone unit enters the horizon on at its minimum power, with a
    # day of history beyond its minimum up time, whatever the initial state
    # of the fleet it is taken from
    ppd           = round(Int, 24 / Float64(get(meta, "dt_hours", 0.25)))
    pt0           = copy(p_min)
    storia0       = min_up_time .+ ppd

    demand = Float64.(data["loads"]["profile"][1])
    if periods > 0 && periods < n_periods
        n_periods = periods
        demand = demand[1:n_periods]
    end
    dmin, dmax = extrema(demand)
    dn = dmax > dmin ? (demand .- dmin) ./ (dmax - dmin) : fill(0.5, n_periods)

    # the units: the first `n_units`, or, with `nuclear_share`, those that
    # the fleet makes nuclear (see `nuclear_units`), which then keep the
    # reserve participation of the data, as in the fleet
    by_type = nuclear_share <= 0 && any(typed_nuclear(th))
    units = nuclear_share > 0 ? findall(nuclear_units(p_max, nuclear_share)) :
            by_type ? findall(typed_nuclear(th)) :
                      collect(1:min(n_units, n_gen))
    dsc = down_start_costs(th, n_gen; (down_start_cost === nothing ? () :
                           (; down_start_cost))...)[:down_start_cost]
    rho1 = fill(0.05, n_gen)
    rho2 = fill(0.08, n_gen)
    if nuclear_share > 0 || by_type
        haskey(th, "primary_rho") && haskey(th, "secondary_rho") ||
            error("json2nc4: --nuclear-share needs primary_rho and " *
                  "secondary_rho in $json_path")
        rho1 = Float64.(th["primary_rho"])
        rho2 = Float64.(th["secondary_rho"])
    end

    mkpath(outdir)
    base = splitext(basename(json_path))[1]
    written = String[]

    for g in units
        # ensure a strictly positive quadratic so the vertex p* is well defined
        a = c_quad[g] > 1e-9 ? c_quad[g] : 0.01
        # with `swing` the trough of the load-following target goes below the
        # minimum power, where producing costs money rather than earning it,
        # so that the commitment becomes a decision instead of a foregone
        # conclusion and the unit has to cycle
        p_lo = p_min[g] - swing * (p_max[g] - p_min[g])
        p_target = p_lo .+ dn .* (p_max[g] - p_lo)
        lin = -2.0 .* a .* p_target           # places p* on the load-following target

        nc_path = joinpath(outdir, "$(base)_NUB$(g-1)$(suffix).nc4")
        isfile(nc_path) && rm(nc_path)
        NCDataset(nc_path, "c") do ds
            ds.attrib["SMS++_file_type"] = Int64(1)   # Block file
            blk = defGroup(ds, "Block_0")
            blk.attrib["type"] = "NuclearUnitBlock"

            defDim(blk, "TimeHorizon", n_periods)
            defDim(blk, "NumberIntervals", n_periods)

            defVar(blk, "MinPower",       Float64, ())[:] = p_min[g]
            defVar(blk, "MaxPower",       Float64, ())[:] = p_max[g]
            defVar(blk, "DeltaRampUp",    Float64, ())[:] = ramp_up[g]
            defVar(blk, "DeltaRampDown",  Float64, ())[:] = ramp_down[g]
            defVar(blk, "QuadTerm",       Float64, ())[:] = a
            defVar(blk, "LinearTerm",     Float64, ("NumberIntervals",))[:] = lin
            # ConstTerm = 0 so that being on is *profitable* (the per-period cost
            # at the load-following target is -a*p_target^2 < 0): the unit then
            # wants to stay on and track the demand, which makes the modulation
            # constraints bind. With the unit's real (positive) fixed cost it
            # would just stay off and the test would not exercise modulation.
            defVar(blk, "ConstTerm",      Float64, ())[:] = 0.0
            # with `init_off` the start-up cost is zeroed as well: the real
            # one is worth thousands of periods of production, so the unit
            # would simply never start and the rules that follow a start-up
            # would never be exercised
            def_startup_cost(blk, init_off ? 0.0 : su_frac * startup_cost[g],
                             th, g, su_tiers,
                             Float64(get(meta, "dt_hours", 0.25)))
            defVar(blk, "StartUpLimit",   Float64, ())[:] = min(ramp_up_str[g],   p_max[g])
            defVar(blk, "ShutDownLimit",  Float64, ())[:] = min(ramp_down_str[g], p_max[g])
            defVar(blk, "MinUpTime",      UInt32,  ())[:] = UInt32(min_up_time[g])
            defVar(blk, "MinDownTime",    UInt32,  ())[:] = UInt32(min_down_time[g])
            # with `init_off` the unit enters the horizon off and with no
            # output, so that it has to start up inside it and the rules
            # that concern a start-up are actually exercised
            defVar(blk, "InitialPower",   Float64, ())[:] =
                init_off ? 0.0 : pt0[g]
            defVar(blk, "InitUpDownTime", Int32,   ())[:] =
                init_off ? Int32(-1) : Int32(storia0[g])

            # modulation data
            defVar(blk, "ModulationTime", UInt32, ())[:] = UInt32(mod_time)
            defVar(blk, "InitModulation", UInt32, ())[:] = UInt32(mod_time)
            defVar(blk, "ModulationDeltaRampUp",   Float64, ())[:] = mod_frac * ramp_up[g]
            defVar(blk, "ModulationDeltaRampDown", Float64, ())[:] = mod_frac * ramp_down[g]

            def_nuclear_rules(blk, p_min[g], p_max[g], ramp_up[g], ramp_down[g];
                              mod_length, stab_start, bands,
                              reserve_mw = (rho1[g] + rho2[g]) * p_max[g],
                              day_length, mods_per_day, starts_per_day,
                              starts_per_week, week_length, deep,
                              deeps_per_day, deep_frac, deep_pn, deep_grad,
                              deep_count, down_cost, deep_cost,
                              down_start_cost = dsc[g])
            if reserve
                rho1[g] > 0.0 &&
                    (defVar(blk, "PrimaryRho",   Float64, ())[:] = rho1[g])
                rho2[g] > 0.0 &&
                    (defVar(blk, "SecondaryRho", Float64, ())[:] = rho2[g])
            end
            if reactive
                defVar(blk, "MinReactivePower",   Float64, ())[:] = -1.0
                defVar(blk, "MaxReactivePower",   Float64, ())[:] = 1.0
                defVar(blk, "MinReactivePowerOn", Float64, ())[:] = -0.3 * p_max[g]
                defVar(blk, "MaxReactivePowerOn", Float64, ())[:] = 0.45 * p_max[g]
            end

            blk.attrib["source_json"] = basename(json_path)
            blk.attrib["unit"]        = g - 1
            blk.attrib["n_periods"]   = n_periods
            blk.attrib["modulation_time"] = mod_time
            blk.attrib["modulation_frac"] = mod_frac
        end
        push!(written, nc_path)
        println("Written: $nc_path  (NuclearUnitBlock, $n_periods periods, " *
                "ModulationTime=$mod_time, mod ramp=$(round(mod_frac, digits=3))*Delta)")
    end
    return written
end

# =========================================================================
#  CLI entry point
# =========================================================================

const USAGE = """
Usage:
  julia json2nc4.jl <input.json> [output.nc4]            # thermal UCBlock (default)
  julia json2nc4.jl <input.json> [output.nc4] --nuclear  # UCBlock of NuclearUnitBlocks
  julia json2nc4.jl <input.json> --nuclear-single <dir>  # standalone NuclearUnitBlock
                                                         # files, one per unit
  julia json2nc4.jl <input.json> --thermal-single <dir>  # standalone ThermalUnitBlock
                                                         # files, one per unit
Options (all modes):
  --ramps P       the ramps and the start-up and shut-down limits: literature
                  (default), the lower end of the literature for the type of
                  the unit, or tight, those of the data (the instances made
                  before the literature ramps)
Options (nuclear modes):
  --mod-time N    modulation interval tau^M (>=2), default 8
  --mod-frac F    modulation ramp = F * thermal ramp (0..1), default 0.25
  --n-units K     (single modes only) number of units to emit, default 5
Options (nuclear modes; the operating rules of NuclearUnitBlock):
  --mod-length L      longest modulation (MaxModulationLength), default 1;
                      0 = the smallest value that never binds
  --stab-start A      instants of stability after a start-up, default 0
  --bands F           split the output into three bands at the fractions F
                      and 1 - F of its range, default none
  --bands-reserve     the low and the high band are as wide as the primary
                      plus secondary reserve of the unit at full output
                      (PrimaryRho + SecondaryRho times MaxPower)
  --nuclear-share F   only the largest units, whose capacity is at least F
                      of the fleet's, are nuclear, default those of type
                      Nuclear in the data, or all if there is none; with
                      --nuclear-single the files are those units, with the
                      reserve participation of the data
  --init-off          the unit enters the horizon off
  --swing F           the trough of the load-following target goes F of the
                      range below MinPower, default 0
  --su-frac F         multiply the start-up cost by F, default 1
  --su-tiers          the start-up cost depends on the time off, as the
                      start-up tiers of the technology of the unit, whose
                      cold start costs as the constant start-up cost (also
                      in the other modes), default none
  --day-length D      periods of a day (DayLength), default the horizon
  --mods-per-day C    modulations per day, default unlimited
  --starts-per-day V  start-ups per day, default unlimited
  --starts-per-week V start-ups per week, default unlimited
  --week-length W     periods of a week (WeekLength), default 7 days
  --deep              add the deep decreases
  --deeps-per-day A   deep decreases per day, default unlimited
  --deep-frac F       the threshold of the deep decreases at F of the range
                      above MinPower, default 0.4
  --deep-pn F         the threshold of the deep decreases at F of MaxPower,
                      instead of --deep-frac
  --deep-grad F       the gradient of the deep decreases at F of the ramp
                      down (0 = no condition on the speed), default 0.8
  --deep-count-mod    a deep decrease is counted once per downward
                      modulation (DeepDecreaseCount 1)
  --down-cost X       cost of a downward modulation step, default 0
  --deep-cost X       cost of a deep decrease, default 0
  --down-start-cost X cost of a downward modulation, paid at its first step,
                      default the field down_mod_start_cost of the unit in
                      the data, or 0
  --edf               the values of EDF, which the options that follow
                      or precede it change: --mod-time 9 --mod-frac 0
                      --mod-length 0 --stab-start 3 --bands-reserve
                      --day-length 96 --mods-per-day 4 --deep
                      --deeps-per-day 1 --deep-pn 0.45 --deep-grad 0
                      --deep-count-mod --starts-per-week 1
Options (--nuclear-single only):
  --periods N         keep the first N periods only
  --reserve           primary and secondary spinning reserve
  --reactive          commitment-gated reactive power box
  --suffix S          appended to the name of each file
"""

# the operating rules of the preset --edf, those of a nuclear unit of EDF:
# a stable output for 8 instants (2 hours at 15 minutes) after a modulation,
# whose length only the ramps and the bands set, 4 modulations and 2 deep
# decreases a day, the deep decreases below 45% of MaxPower whatever their
# speed and counted once per modulation, 1 start-up a week, 3 instants of
# stability after a start-up and the bands of the reserve; ModulationTime 9
# and a modulation ramp of 0 are set in main()
const EDF_RULES = (mod_length = 0, stab_start = 3, bands = -1.0,
                   day_length = 96, mods_per_day = 4, deep = true,
                   deeps_per_day = 2, deep_pn = 0.45, deep_grad = 0.0,
                   deep_count = 1, starts_per_week = 1)

function main()
    if length(ARGS) < 1
        print(stderr, USAGE)
        exit(1)
    end

    # split flags from positional arguments
    positional = String[]
    nuclear = false
    single_dir = ""
    thermal_single_dir = ""
    mod_time = nothing
    mod_frac = nothing
    edf = false
    n_units = 5
    ramps = "literature"
    rules = Dict{Symbol,Any}()
    i = 1
    while i <= length(ARGS)
        a = ARGS[i]
        if a == "--nuclear"
            nuclear = true
        elseif a == "--nuclear-single"
            single_dir = ARGS[i += 1]
        elseif a == "--thermal-single"
            thermal_single_dir = ARGS[i += 1]
        elseif a == "--mod-time"
            mod_time = parse(Int, ARGS[i += 1])
        elseif a == "--mod-frac"
            mod_frac = parse(Float64, ARGS[i += 1])
        elseif a == "--n-units"
            n_units = parse(Int, ARGS[i += 1])
        elseif a == "--ramps"
            ramps = ARGS[i += 1]
        elseif a == "--periods"
            rules[:periods] = parse(Int, ARGS[i += 1])
        elseif a == "--mod-length"
            rules[:mod_length] = parse(Int, ARGS[i += 1])
        elseif a == "--stab-start"
            rules[:stab_start] = parse(Int, ARGS[i += 1])
        elseif a == "--bands"
            rules[:bands] = parse(Float64, ARGS[i += 1])
        elseif a == "--bands-reserve"
            rules[:bands] = -1.0
        elseif a == "--nuclear-share"
            rules[:nuclear_share] = parse(Float64, ARGS[i += 1])
        elseif a == "--init-off"
            rules[:init_off] = true
        elseif a == "--swing"
            rules[:swing] = parse(Float64, ARGS[i += 1])
        elseif a == "--su-frac"
            rules[:su_frac] = parse(Float64, ARGS[i += 1])
        elseif a == "--su-tiers"
            rules[:su_tiers] = true
        elseif a == "--day-length"
            rules[:day_length] = parse(Int, ARGS[i += 1])
        elseif a == "--mods-per-day"
            rules[:mods_per_day] = parse(Int, ARGS[i += 1])
        elseif a == "--starts-per-day"
            rules[:starts_per_day] = parse(Int, ARGS[i += 1])
        elseif a == "--deep"
            rules[:deep] = true
        elseif a == "--deeps-per-day"
            rules[:deeps_per_day] = parse(Int, ARGS[i += 1])
        elseif a == "--deep-frac"
            rules[:deep_frac] = parse(Float64, ARGS[i += 1])
        elseif a == "--deep-grad"
            rules[:deep_grad] = parse(Float64, ARGS[i += 1])
        elseif a == "--deep-pn"
            rules[:deep_pn] = parse(Float64, ARGS[i += 1])
        elseif a == "--deep-count-mod"
            rules[:deep_count] = 1
        elseif a == "--starts-per-week"
            rules[:starts_per_week] = parse(Int, ARGS[i += 1])
        elseif a == "--week-length"
            rules[:week_length] = parse(Int, ARGS[i += 1])
        elseif a == "--down-start-cost"
            rules[:down_start_cost] = parse(Float64, ARGS[i += 1])
        elseif a == "--edf"
            edf = true
        elseif a == "--down-cost"
            rules[:down_cost] = parse(Float64, ARGS[i += 1])
        elseif a == "--deep-cost"
            rules[:deep_cost] = parse(Float64, ARGS[i += 1])
        elseif a == "--reserve"
            rules[:reserve] = true
        elseif a == "--reactive"
            rules[:reactive] = true
        elseif a == "--suffix"
            rules[:suffix] = ARGS[i += 1]
        elseif startswith(a, "--")
            println(stderr, "Unknown option: $a"); print(stderr, USAGE); exit(1)
        else
            push!(positional, a)
        end
        i += 1
    end

    if isempty(positional)
        print(stderr, USAGE); exit(1)
    end

    # the values of EDF, under the options given
    if edf
        rules = merge(Dict{Symbol,Any}(pairs(EDF_RULES)), rules)
        mod_time === nothing && (mod_time = 9)
        mod_frac === nothing && (mod_frac = 0.0)
    end
    mod_time === nothing && (mod_time = 8)
    mod_frac === nothing && (mod_frac = 0.25)
    json_path = positional[1]
    if !isfile(json_path)
        println(stderr, "Error: file not found: $json_path")
        exit(1)
    end

    if !isempty(thermal_single_dir) &&
       (haskey(rules, :nuclear_share) || get(rules, :bands, 0.0) < 0)
        println(stderr, "Error: --nuclear-share and --bands-reserve are " *
                "not allowed with --thermal-single")
        print(stderr, USAGE); exit(1)
    end

    # mode 1a: standalone single-unit ThermalUnitBlock files
    if !isempty(thermal_single_dir)
        emit_thermal_single_tubs(json_path, thermal_single_dir;
                                 n_units = n_units, ramps = ramps,
                                 su_tiers = pop!(rules, :su_tiers, false))
        return
    end

    # mode 1: standalone single-unit NuclearUnitBlock files
    if !isempty(single_dir)
        emit_nuclear_single_tubs(json_path, single_dir;
                                 mod_time = mod_time, mod_frac = mod_frac,
                                 n_units = n_units, ramps = ramps,
                                 rules...)
        return
    end

    # default / --nuclear: one UCBlock netCDF
    nc_path = length(positional) >= 2 ? positional[2] :
              (replace(json_path, r"\.json$" => ".nc4") == json_path ?
               json_path * ".nc4" : replace(json_path, r"\.json$" => ".nc4"))
    su_tiers = pop!(rules, :su_tiers, false)

    single_only = intersect(keys(rules),
                            (:periods, :reserve, :reactive, :suffix,
                             :init_off, :swing))
    get(rules, :bands, 0.0) < 0 && !nuclear &&
        (single_only = union(single_only, (:bands,)))
    if !isempty(single_only) || (!nuclear && !isempty(rules))
        println(stderr, "Error: option(s) $(collect(isempty(single_only) ? keys(rules) : single_only)) " *
                "not allowed in this mode")
        print(stderr, USAGE); exit(1)
    end
    su_frac = pop!(rules, :su_frac, 1.0)
    nuclear_share = pop!(rules, :nuclear_share, 0.0)
    convert_json_to_nc4(json_path, nc_path;
                        nuclear = nuclear, mod_time = mod_time,
                        mod_frac = mod_frac, su_frac = su_frac,
                        su_tiers = su_tiers, nuclear_share = nuclear_share,
                        ramps = ramps,
                        rules...)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
