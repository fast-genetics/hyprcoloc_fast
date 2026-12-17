#!/bin/bash
set -euo pipefail
mkdir -p work
for name in telomere_length cardiogram; do
  curl -fsSL "https://raw.githubusercontent.com/MRCIEU/TwoSampleMR/dc7c50346548f0256f7cc33881d8a61eebafd7d4/inst/extdata/$name.txt" -o "work/$name.txt"
done
sha256sum -c <<'HASH'
09a6b0de76263520b0440bc3cb1ed90b1899e24c14ba971dd353f3d722e6b1dd  work/telomere_length.txt
646cb0a0e4cba8f42a4eae3093d793533d3ce12d83d9867ae89dc87a5ea38ccb  work/cardiogram.txt
HASH
python3 simulate.py --out work/reef --n 1367 --m 113 --traits 6 --k 3 --fst .008 --ld .943 --seed 841139 --causal 3 --h2 .18
