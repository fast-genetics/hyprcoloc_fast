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
import sys

def num(x):
    try:
        return float.fromhex(x) if x.startswith(("0x", "-0x")) else float(x)
    except ValueError:
        return None

def near(x, y):
    if x == y: return True
    a, b = num(x), num(y)
    if a is None or b is None: return False
    return abs(a - b) <= 1e-9 * max(abs(a), abs(b))

def by_region(path):
    d = collections.OrderedDict()
    for i, l in enumerate(open(path)):
        if i == 0: continue
        f = [("NA" if x in ("NA_real_", "NA_character_") else x) for x in l.rstrip("\n").split("\t")]
        d.setdefault(f[0], []).append(f[1:])
    return d

if sys.argv[1] == "--scores":
    n = diff = beyond = 0
    worst = 0.0
    with open(sys.argv[2]) as fa, open(sys.argv[3]) as fb:
        for la, lb in zip(fa, fb):
            a, b = la.rstrip("\n").split("\t"), lb.rstrip("\n").split("\t")
            if a[:-1] != b[:-1]: print("rows do not match:", la[:100], lb[:100]); sys.exit(1)
            n += 1
            if a[-1] == b[-1]: continue
            diff += 1
            x, y = num(a[-1]), num(b[-1])
            if x is None or y is None: beyond += 1; continue
            r = abs(x - y) / max(abs(x), abs(y))
            worst = max(worst, r)
            if r > 1e-9: beyond += 1
        if fa.readline() or fb.readline(): print("the two files do not have the same number of rows"); sys.exit(1)
    print(f"{n - 1} scores; {diff} differ in a bit; {beyond} by more than 1e-9 of their value; largest relative difference {worst:.3g}")
    sys.exit(1 if beyond else 0)

ex, de = by_region(sys.argv[1]), by_region(sys.argv[2])
stopped = {}
if len(sys.argv) > 3:
    for l in open(sys.argv[3]):
        if ": Error: " in l: k, m = l.rstrip("\n").split(": Error: ", 1); stopped[k] = m
counts, other = collections.Counter(), []
for region in list(de) + [r for r in ex if r not in de]:
    a, b = ex.get(region), de.get(region)
    if a == b: counts["identical"] += 1
    elif a is None and region in stopped: counts["the original stops, the default mode does not: " + stopped[region][:60]] += 1
    elif a is None or b is None or len(a) != len(b): counts["anything else"] += 1; other.append(region)
    elif all(len(x) == len(y) and all(near(p, q) for p, q in zip(x, y)) for x, y in zip(a, b)): counts["numbers within 1e-9, every text the same"] += 1
    elif all(len(x) == len(y) and all(near(p, q) or c == 6 for c, (p, q) in enumerate(zip(x, y))) for x, y in zip(a, b)): counts["the same clusters and numbers, another candidate variant"] += 1
    else: counts["anything else"] += 1; other.append(region)
for k, v in counts.most_common(): print(f"{v:7d}  {k}")
for r in other[:8]:
    print("  ", r)
    for x in (ex.get(r) or [])[:3]: print("     exact:  ", "\t".join(x)[:170])
    for x in (de.get(r) or [])[:3]: print("     default:", "\t".join(x)[:170])
sys.exit(1 if other else 0)
