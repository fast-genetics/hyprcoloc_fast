Use the Ubuntu 24.04 recipe at v0.1.2 on x86-64 (AMD EPYC 9V74),
R 4.3.3, reference BLAS/LAPACK, Eigen 3.3.9, C.UTF-8, OMP_NUM_THREADS=1,
R_LIBS_USER=/nonexistent. Each process sets its own seed. Use uncompressed
files, R version 2 serialization, no timestamps. Compare R return types,
attributes, values including double bits, warning and message text, printed
lines, errors and RNG state. Report default RNG separately from value changes.
For CLI-only surfaces compare all tabular fields losslessly against the R
objects where available, exits and diagnostic lines including warnings,
errors and Notes. Preserve raw output for cross-mode and cross-release checks.
No R file serialization exists for CLI-only tables. Damaged or out-of-order
input files have only the documented exit 2 contract. Compare only the matrix
from sensitivity.plot, and use cred.sets on the result with SNP scores.
