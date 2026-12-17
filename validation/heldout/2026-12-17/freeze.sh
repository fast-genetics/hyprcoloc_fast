#!/bin/bash
set -euo pipefail
export LC_ALL=C
sha256sum design.R common.R files.R oracle.R compare.R replay.R cli.R simulate.py prepare.sh protocol.md freeze.sh
sha256sum work/{telomere_length,cardiogram}.txt work/reef.trait*.sumstats.tsv
find work/cli -type f | sort | xargs sha256sum
while read -r id kind seed input expected; do
  printf '# %s %s set.seed(%s)\n' "$id" "$kind" "$seed"
  printf '%s\n%s\n' "$input" "$expected"
done <work/calls | python3 -c '
import sys,hashlib
for line in sys.stdin:
    name=line.strip()
    print(name if name.startswith("#") else hashlib.sha256(open(name,"rb").read()).hexdigest()+"  "+name)'
