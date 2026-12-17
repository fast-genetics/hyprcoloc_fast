#!/usr/bin/env python3
"""Compare stock_pipeline.R with batch --hex, preserving row and error order.

  compare.py ORIGINAL.tsv PORT.tsv [STDERR_OF_THE_PORT]

A stopped region has a four-field row in the original and an error on standard
error in the port. Supply the log whenever the original has any such rows.
"""
from itertools import zip_longest
import sys


def rows(path):
    data, errors = [], []
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        if header[0] != "region" or len(header) < 2:
            sys.exit(f"{path}: missing table header")
        for i, line in enumerate(f, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 4 and fields[3].startswith("Error: "):
                errors.append((fields[0], fields[3][len("Error: "):]))
            elif len(fields) != len(header):
                sys.exit(f"{path}:{i}: row width differs from header")
            else:
                data.append(["NA" if x in ("NA_real_", "NA_character_") else x for x in fields])
    return header, data, errors


header, a, errors = rows(sys.argv[1])
other, b, unexpected = rows(sys.argv[2])
if header != other or unexpected:
    sys.exit("Headers differ or port errors are in the results table")
if not a and not errors:
    sys.exit("No original rows to compare")
if errors and len(sys.argv) < 4:
    sys.exit("Supply the stderr log to verify stopped regions")
port_err = []
if len(sys.argv) > 3:
    with open(sys.argv[3]) as log:
        for line in log:
            if ": Error: " in line:
                port_err.append(tuple(line.rstrip("\n").split(": Error: ", 1)))

bad = [(x, y) for x, y in zip(a, b) if x != y]
bad_err = [(x, y) for x, y in zip_longest(errors, port_err) if x != y]
regions = len({r[0] for r in a})
print(f"{len(a)} rows of {regions} regions in the original, {len(b)} in hyprcoloc_fast; "
      f"{len(bad) + abs(len(a) - len(b))} rows differ; {len(errors)} regions the original stops on"
      + (f", {len(port_err)} in hyprcoloc_fast, {len(bad_err)} error messages differ" if len(sys.argv) > 3 else ""))
for x, y in bad[:5]:
    print("  original:", "\t".join(x)[:200])
    print("  port:    ", "\t".join(y)[:200])
for x, y in bad_err[:5]:
    print("  original error:", x, "| port:", y)
sys.exit(1 if bad or len(a) != len(b) or bad_err else 0)
