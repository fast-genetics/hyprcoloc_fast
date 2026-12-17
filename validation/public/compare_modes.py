#!/usr/bin/env python3
"""Compare the results of the default mode with those of the exact mode, region by region.

  compare_modes.py EXACT.tsv DEFAULT.tsv [STDERR_OF_THE_EXACT_RUN]
  compare_modes.py --scores EXACT.snpscores.tsv DEFAULT.snpscores.tsv

Both tables are of `batch --hex`. A region is counted once, under the first of these that
holds: identical; numbers within 1e-9 (relative) and every text the same; the exact mode stops
(the original's error, by message) and the default mode does not; the same clusters and
numbers with another candidate variant; anything else, which is listed. With --scores: how
many scores differ at all and by more than 1e-9 of their value, and the largest difference.
The exit status is 1 if a region is under "anything else" or a score is beyond 1e-9."""
import collections
from itertools import zip_longest
import math
import sys

def num(x):
    try:
        return float.fromhex(x) if x.startswith(("0x", "-0x")) else float(x)
    except (ValueError, OverflowError):
        return None

def near(x, y):
    if x == y: return True
    a, b = num(x), num(y)
    if a is None or b is None or not (math.isfinite(a) and math.isfinite(b)): return False
    return abs(a - b) <= 1e-9 * max(abs(a), abs(b))

def by_region(path):
    d = collections.OrderedDict()
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        if header[0] != "region" or "candidate_snp" not in header:
            sys.exit(f"{path}: missing results header")
        last = None
        for i, line in enumerate(f, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                sys.exit(f"{path}:{i}: row width differs from header")
            region = fields[0]
            if region != last and region in d:
                sys.exit(f"{path}:{i}: region {region} is split across the file")
            d.setdefault(region, []).append(["NA" if x in ("NA_real_", "NA_character_") else x for x in fields[1:]])
            last = region
    return header, d


if sys.argv[1] == "--scores":
    n = diff = beyond = 0
    worst = 0.0
    with open(sys.argv[2]) as fa, open(sys.argv[3]) as fb:
        if not fa.readline().rstrip("\n") == fb.readline().rstrip("\n") == "region\titeration\tsnp\tscore":
            sys.exit("Missing or inconsistent score headers")
        for la, lb in zip_longest(fa, fb):
            if la is None or lb is None:
                sys.exit("the two files do not have the same number of rows")
            a, b = la.rstrip("\n").split("\t"), lb.rstrip("\n").split("\t")
            if len(a) != 4 or len(b) != 4 or a[:-1] != b[:-1]:
                sys.exit(f"rows do not match: {la[:100]} {lb[:100]}")
            n += 1
            if a[-1] == b[-1]: continue
            diff += 1
            x, y = num(a[-1]), num(b[-1])
            if x is None or y is None or not (math.isfinite(x) and math.isfinite(y)):
                beyond += 1
                continue
            r = 0.0 if x == y else abs(x - y) / max(abs(x), abs(y))
            worst = max(worst, r)
            if r > 1e-9: beyond += 1
    if not n:
        sys.exit("No scores to compare")
    print(f"{n} scores; {diff} differ in a bit; {beyond} by more than 1e-9 of their value; largest relative difference {worst:.3g}")
    sys.exit(1 if beyond else 0)

header, ex = by_region(sys.argv[1])
other, de = by_region(sys.argv[2])
if header != other or not de:
    sys.exit("Results headers differ or no default results to compare")
stopped = {}
if len(sys.argv) > 3:
    with open(sys.argv[3]) as log:
        for line in log:
            if ": Error: " in line:
                k, m = line.rstrip("\n").split(": Error: ", 1)
                if k in ex or k in stopped or k not in de:
                    sys.exit(f"Unexpected or repeated exact error for region {k}")
                stopped[k] = m
if list(ex) != [r for r in de if r not in stopped]:
    sys.exit("Regions differ in membership or order")
# --no-bb omits iteration and dropped_trait, shifting the candidate column.
candidate = header.index("candidate_snp") - 1
numeric = {i for i, key in enumerate(header[1:]) if key in
           ("posterior_prob", "regional_prob", "posterior_explained_by_snp")}


def agrees(a, b, allow_candidate=False):
    return all(p == q or (c in numeric and near(p, q)) or (allow_candidate and c == candidate)
               for x, y in zip(a, b) for c, (p, q) in enumerate(zip(x, y)))


counts, other = collections.Counter(), []
for region in de:
    a, b = ex.get(region), de.get(region)
    if a == b: counts["identical"] += 1
    elif a is None and region in stopped: counts["the original stops, the default mode does not: " + stopped[region][:60]] += 1
    elif a is None or b is None or len(a) != len(b): counts["anything else"] += 1; other.append(region)
    elif agrees(a, b): counts["numbers within 1e-9, every text the same"] += 1
    elif agrees(a, b, allow_candidate=True): counts["the same clusters and numbers, another candidate variant"] += 1
    else: counts["anything else"] += 1; other.append(region)
for k, v in counts.most_common(): print(f"{v:7d}  {k}")
for r in other[:8]:
    print("  ", r)
    for x in (ex.get(r) or [])[:3]: print("     exact:  ", "\t".join(x)[:170])
    for x in (de.get(r) or [])[:3]: print("     default:", "\t".join(x)[:170])
sys.exit(1 if other else 0)
