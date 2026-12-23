#!/usr/bin/env python3
"""
Writes, at each run of the battery batch-startup of the tests, the
single-unit instances with start-up tiers on which it runs: the 1UC
academic units of 24 and 96 instants (profiles S1, S12 and S23, ramps 1, 50
and 100), the units of 24 instants also off before the horizon
(InitUpDownTime = - MinDownTime - 3, so that the first start-up is warm),
and two nuclear units of 48 instants, one off at the beginning (e5) and one
that shuts down at night (e7).

Each unit gets the tiers of its own data: with c its StartUpCost and tau^-
its minimum down time, the StartUpCost becomes c / 2 and the tiers are

    StartUpTierDelay = tau^- , tau^- + 2 , tau^- + 6
    StartUpTierCost  = 0 , 0.3 c , 0.5 c

i.e., a hot start costs c / 2, a warm one 0.8 c and a cold one c, the first
tier being free; the units of 96 instants are also written with a first
delay below the minimum down time, as in the units of the fleets with
tiers, i.e., with no StartUpCost and
    StartUpTierDelay = 1 , tau^- + 2 , tau^- + 6
    StartUpTierCost  = 0.44 c , 0.7 c , c
(in 96below); a unit whose StartUpCost is 0, as the nuclear ones, takes
as c the cost of 4 instants at its maximum power and at the absolute value
of its mean LinearTerm.

usage: gen_startup_tiers.py <1UC_Data directory> <output directory>

The instances are written by ncgen from the CDL of the originals (ncdump).
"""

import re
import subprocess
import sys
from pathlib import Path


def value(cdl, name):
    m = re.search(r"^\s*%s = ([^;]+);" % name, cdl, re.M)
    return [float(v) for v in m.group(1).replace("\n", " ").split(",")]


def tiers(cdl, off, below=False):
    suc = value(cdl, "StartUpCost")
    tm = int(value(cdl, "MinDownTime")[0])
    if not any(suc):
        lin = value(cdl, "LinearTerm")
        suc = [4 * value(cdl, "MaxPower")[0] * abs(sum(lin)) / len(lin)]
    c = suc[0]
    cdl = re.sub(r"^(\s*StartUpCost = )[^;]+;",
                 lambda m: m.group(1) + ", ".join(repr(0.0 if below
                                                       else v / 2)
                                                  for v in suc)
                 + " ;", cdl, flags=re.M)
    if off:
        cdl = re.sub(r"^(\s*InitUpDownTime = )[^;]+;",
                     lambda m: m.group(1) + "%d ;" % (- tm - 3), cdl,
                     flags=re.M)
    cdl = re.sub(r"^(\s*dimensions:\n)", r"\1\tNumberStartUpTiers = 3 ;\n",
                 cdl, count=1, flags=re.M)
    cdl = re.sub(r"^(\s*variables:\n)",
                 r"\1\tuint StartUpTierDelay(NumberStartUpTiers) ;\n"
                 r"\tdouble StartUpTierCost(NumberStartUpTiers) ;\n",
                 cdl, count=1, flags=re.M)
    if below:
        data = ("\n StartUpTierDelay = 1, %d, %d ;\n"
                "\n StartUpTierCost = %r, %r, %r ;\n" % (tm + 2, tm + 6,
                                                         0.44 * c, 0.7 * c,
                                                         c))
    else:
        data = ("\n StartUpTierDelay = %d, %d, %d ;\n"
                "\n StartUpTierCost = 0, %r, %r ;\n" % (tm, tm + 2, tm + 6,
                                                         0.3 * c, 0.5 * c))
    return cdl.replace("} // group Block_0", data + "} // group Block_0")


def write(src, dst, off=False, below=False):
    cdl = subprocess.run(["ncdump", str(src)], check=True,
                         capture_output=True, text=True).stdout
    dst.parent.mkdir(parents=True, exist_ok=True)
    cdlf = dst.with_suffix(".cdl")
    cdlf.write_text(tiers(cdl, off, below))
    subprocess.run(["ncgen", "-k", "nc4", "-o", str(dst), str(cdlf)],
                   check=True)
    cdlf.unlink()


def main():
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    for i in (24, 96):
        for j in (1, 12, 23):
            for h in (1, 50, 100):
                name = "S%dramp%d_%d" % (j, h, i)
                write(src / str(i) / (name + ".nc4"),
                      out / str(i) / (name + ".nc4"))
                if i == 24:
                    write(src / str(i) / (name + ".nc4"),
                          out / str(i) / (name + "_off.nc4"), off=True)
                else:
                    write(src / str(i) / (name + ".nc4"),
                          out / "96below" / (name + ".nc4"), below=True)
    for fam in ("e5", "e7"):
        name = "sb_10u_day_nores_noreac_seed1_NUB0_%s.nc4" % fam
        write(src / "nuclear" / "48" / name, out / "nuclear" / name)


if __name__ == "__main__":
    main()
