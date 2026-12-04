#!/usr/bin/env python3
"""The totals of the runs of a usage table (validation/sampled.py) as one row per run.

  collect_runs.py USAGE.tsv > runs.tsv

A label is PROGRAM_SET (orig_pairs, exact_traits_200, default4_cor): the program is the part
before the first underscore. Columns: set, program, wall_s, cpu_s, peak_mb. The last run of a
label counts."""
import sys

NAMES = {"orig": "hyprcoloc 0.0.2", "exact": "hyprcoloc_fast --exact", "default": "hyprcoloc_fast", "default4": "hyprcoloc_fast, 4 threads"}
rows = {}
for line in open(sys.argv[1]):
    f = line.rstrip("\n").split("\t")
    if len(f) > 4 and f[1] == "end":
        program, _, what = f[0].partition("_")
        rows[(what, program)] = (f[2], f[3], f[4])
print("set\tprogram\twall_s\tcpu_s\tpeak_mb")
for (what, program), v in rows.items():
    print("\t".join((what, NAMES.get(program, program)) + v))
