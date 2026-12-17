#!/usr/bin/env python3
"""Check the original's input dumps against the correctly rounded TSV numbers.

  check_inputs.py tests/golden
"""
import csv
from pathlib import Path
import sys


bad = n = 0
for case in sorted(p for p in Path(sys.argv[1]).glob("*") if p.is_dir()):
    # make_golden.R writes LD with keep_bits = FALSE and calls.tsv as metadata.
    tables = {p.name for p in case.glob("*.tsv")} - {"ld.tsv", "calls.tsv"}
    dumps = {p.name[len("input."):-len(".txt")] for p in (case / "expected").glob("input.*.txt")}
    if not {"betas.tsv", "ses.tsv"} <= tables or tables != dumps:
        sys.exit(f"{case}: missing input table or dump, tables {sorted(tables)}, dumps {sorted(dumps)}")
    for name in sorted(tables):
        table = case / name
        exp = case / "expected" / f"input.{name}.txt"
        with table.open() as f:
            reader = csv.reader(f, delimiter="\t")
            header = next(reader, [])
            rows = list(reader)
        if not header or any(len(r) != len(header) for r in rows):
            sys.exit(f"{table}: missing header or wrong row width")
        start = 1 if name in ("betas.tsv", "ses.tsv") else 0
        lines = exp.read_text().splitlines()
        if len(lines) != len(header) - start:
            sys.exit(f"{exp}: wrong number of columns")
        for i, line in enumerate(lines, start):
            tag, *vals = line.split()
            if tag != "input$" + header[i] or len(vals) != len(rows):
                sys.exit(f"{exp}: wrong column or length for {header[i]}")
            for row, v in zip(rows, vals):
                n += 1
                x = row[i]
                same = x == v if "NA" in (x, v) else float(x).hex() == float.fromhex(v).hex()
                if not same:
                    bad += 1
                    print("DIFFERS", table, header[i], x, v)
print(f"{n} numbers checked, {bad} differ")
sys.exit(1 if bad or not n else 0)
