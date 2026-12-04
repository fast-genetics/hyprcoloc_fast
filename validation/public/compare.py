#!/usr/bin/env python3
"""Compare a table of results of the original (stock_pipeline.R) with one of hyprcoloc_fast
(batch --hex): the same rows in the same order, every text the same, every number the same bits.

  compare.py ORIGINAL.tsv PORT.tsv [STDERR_OF_THE_PORT]

Prints the counts and the first rows that differ; the exit status is 1 if any row differs. A
region the original stopped on has a row with its error; the port prints the same error on
standard error (the third argument) and writes no row."""
import sys
def rows(path):
    out = []
    for i, l in enumerate(open(path)):
        if i == 0: continue
        out.append([("NA" if x in ("NA_real_", "NA_character_") else x) for x in l.rstrip("\n").split("\t")])
    return out
a, b = rows(sys.argv[1]), rows(sys.argv[2])
errors = [r for r in a if len(r) == 4 and r[3].startswith("Error:")]
a = [r for r in a if not (len(r) == 4 and r[3].startswith("Error:"))]
port_err = {}
if len(sys.argv) > 3:
    for l in open(sys.argv[3]):
        if ": Error: " in l: k, m = l.rstrip("\n").split(": Error: ", 1); port_err[k] = m
bad = [(x, y) for x, y in zip(a, b) if x != y]
bad_err = [r for r in errors if port_err.get(r[0]) != r[3][len("Error: "):]] if len(sys.argv) > 3 else []
regions = len({r[0] for r in a})
print(f"{len(a)} rows of {regions} regions in the original, {len(b)} in hyprcoloc_fast; {len(bad) + abs(len(a) - len(b))} rows differ; "
      f"{len(errors)} regions the original stops on" + (f", {len(errors) - len(bad_err)} with the same message in hyprcoloc_fast" if len(sys.argv) > 3 else ""))
for x, y in bad[:5]: print("  original:", "\t".join(x)[:200]); print("  port:    ", "\t".join(y)[:200])
for r in bad_err[:5]: print("  error only in the original, or another message:", r[0], r[3], "| port:", port_err.get(r[0]))
sys.exit(1 if bad or len(a) != len(b) or bad_err else 0)
