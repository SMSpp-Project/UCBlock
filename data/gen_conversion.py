#!/usr/bin/env python3
"""
Writes the UCBlock instances with a ConversionUnitBlock that pypsa2smspp
makes of the committable links of its test networks, i.e., the xlsx cases
chp_*, chpx_* and chpy_* of test/configs/data/test of pypsa2smspp that its
sweep test_ucblock solves in the UCBlock form: a back-pressure CHP between a
gas, an electric and a heat node, alone, with no line, with ramps and an
empty start-up range, with a heat store and the CO2 of the fuel as third
output, in a meshed AC network with a hyperarc, with an extendable boiler or
a solar generator, with a heat pump whose COP changes over time (also
delayed), with a delayed heat output, with modules, with the modules built
(also with one on before the horizon) and with a continuous design (also
with ramps and start-up and shut-down limits, and on before the horizon).
The case with ramps is also written with those of PyPSA-Eur
(chp_3n_3g_1cl_ramp1): one p_nom per hour, which cannot bind, and the
start-up and shut-down at the minimum power.

Each network is built as test_ucblock builds it (the slack units included),
solved by PyPSA with HiGHS, whose optimum is the reference, and written by
pypsa2smspp as the SMS++ file of its UCBlock, <case>.nc4, and, with
--carriers, also with the gas, the electric and the heat buses as the nodes
of three carriers (option multi_carrier), the generators of the
ConversionUnitBlock having each its output on the carrier of its node,
<case>_carriers.nc4, held to the same reference.

usage: gen_conversion.py <pypsa2smspp directory> <output directory>
                         [--carriers]

The pypsa2smspp directory is a checkout with ConversionUnitBlock (option
enable_conversion_units), and with the carriers (option multi_carrier) for
--carriers, and with its test cases, in an environment with PyPSA, HiGHS
and pySMSpp; the reference objectives are printed in the form the batteries
read them.
"""

import os
import sys
from pathlib import Path


def main():
    if len(sys.argv) not in (3, 4) or sys.argv[3:] not in ([], ["--carriers"]):
        sys.exit("usage: gen_conversion.py <pypsa2smspp directory> "
                 "<output directory> [--carriers]")
    forms = (False, True) if sys.argv[3:] else (False,)
    root = Path(sys.argv[1]).resolve()
    out = Path(sys.argv[2]).resolve()
    out.mkdir(parents=True, exist_ok=True)

    # the helpers of the tests of pypsa2smspp read their data relative to
    # the test directory
    sys.path.insert(0, str(root))
    sys.path.insert(0, str(root / "test"))
    os.chdir(root / "test")

    from conftest import create_test_config
    from network_definition import NetworkDefinition
    from pypsa2smspp.network_correction import (add_slack_unit,
                                                clean_ciclicity_storage)
    from pypsa2smspp.transformation import Transformation

    cases = sorted(p for p in (root / "test/configs/data/test").glob("*.xlsx")
                   if p.name.startswith(("chp_", "chpx_", "chpy_")))

    nets = []
    for xlsx in cases:
        n = clean_ciclicity_storage(NetworkDefinition(
            create_test_config(xlsx)).n)
        n = add_slack_unit(n)
        nets.append((xlsx.stem, n))
        if xlsx.stem == "chp_3n_3g_1cl_ramp":
            # the ramps of PyPSA-Eur: one p_nom per hour, which cannot
            # bind, and the start-up and shut-down at the minimum power
            m = n.copy()
            c = m.links.index[m.links.committable.astype(bool)]
            m.links.loc[c, ["ramp_limit_up", "ramp_limit_down"]] = 1.0
            for attr in ("ramp_limit_start_up", "ramp_limit_shut_down"):
                m.links.loc[c, attr] = m.links.loc[c, "p_min_pu"]
            nets.append((xlsx.stem + "1", m))

    for stem, n in nets:
        reference = n.copy()
        reference.optimize(solver_name="highs")
        objective = float(reference.objective
                          + getattr(reference, "objective_constant", 0.0))

        for multi_carrier in forms:
            name = stem + ("_carriers" if multi_carrier else "")
            transformation = Transformation(
                capacity_expansion_ucblock=True,
                enable_thermal_units=bool(n.generators.committable.any()),
                enable_conversion_units=bool(n.links.committable.any()),
                multi_carrier=multi_carrier,
                workdir=out, name=name, overwrite=True,
            )
            transformation.create_model(n.copy(), verbose=False)
            transformation.sms_network.to_netcdf(str(out / f"{name}.nc4"),
                                                 force=True)

            print("REF_OBJ[%s.nc4]=%.9e" % (name, objective))


if __name__ == "__main__":
    main()
