# Replaying the 17 December 2026 review

This set is spent. See the [verdict](../../../docs/VALIDATION.md#held-out-review)
and the [lock posted before the port ran](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813849625).

## Regenerate the answers

Use a fresh checkout. From the repository root build the reference image with
`apptainer build original.sif container/original/hyprcoloc_original.def`.
Use Python 3 with NumPy 2.3.5 for the simulation. The copy of simulate.py is
from fast-genetics/skills at `b4c64d8`. The two public input tables come
from MRCIEU/TwoSampleMR at `dc7c503`. prepare.sh checks both hashes.

```bash
root=$PWD
cd validation/heldout/2026-12-17
bash prepare.sh
apptainer exec --bind "$root" "$root/original.sif" Rscript oracle.R
bash freeze.sh | cmp - manifest.sha256
sha256sum -c --quiet manifest.sha256
```

The recorded build translated the Ubuntu 24.04 recipe's post, environment and
test steps to Docker, downloading source archives on the host for TLS trust.
All three pinned archive digests passed. The image passed the recipe test.
R 4.3.3 loaded the reference BLAS and LAPACK 3.12.0. See [protocol.md](protocol.md)
for the comparison conditions. A second generation produced the same manifest.

Each manifest comment identifies one call, interface and seed. The next two
lines hash the R argument bundle and expected result. CLI arguments and
input tables are hashed separately under work/cli. The two file checks have
no equivalent in the R API. All other answers are from the original.
A single fresh R invocation took 1.31–1.52 seconds on three trials, so we
chose 2,500 calls for about an hour of separate invocations. Two persistent
workers amortized startup. The first reference pass took 47 seconds after
setup. Six repeat calls had identical serialized answers.

## Compare a build

From this directory, with `root` as above, run the commands below with a
new output label each time. Use a fresh directory for each reference build.
The comparison changes one byte of an in-memory copy of the public answer and
checks that the first changed field reports `None` versus `Xone`.

```bash
git -C "$root" show v0.1.2:r/hyprcoloc_fast.R > work/v012.R
gh release download v0.1.2 -R fast-genetics/hyprcoloc_fast -D work -p '*-linux*'
(cd work && sha256sum -c hyprcoloc_fast-x86_64-linux.sha256 && chmod +x hyprcoloc_fast-x86_64-linux)
run_r() { apptainer exec --bind "$root" "$root/original.sif" Rscript "$@"; }
run_r replay.R work/hyprcoloc_fast-x86_64-linux work/v012.R baseline
cmp first.tsv baseline.tsv
(cd "$root" && cargo build --release --locked)
run_r replay.R "$root/target/release/hyprcoloc_fast" "$root/r/hyprcoloc_fast.R" candidate baseline
cmp fixed.tsv candidate.tsv
run_r audit.R candidate
```

[First](first.tsv) and [fixed](fixed.tsv) have five tab-separated columns
without a header. They give the call, mode, first differences from the
reference by component, differences from exact and differences from the
first run. A dash means no comparison. The last command also prints the
original's intermediate table and expected cred.sets failure for cred4.
Keep the raw CLI files in work for byte comparisons across releases.
The score audit checks the observed gap separately from the frozen
bit comparison. It never changes the verdict.

## SHA-256

| Artifact | Digest |
|---|---|
| Frozen manifest | `1070f5275061e0c43d1e7f4d1d0708121b942fff5f5b654a1e90e3dc5e4a2adf` |
| R executable | `eb3593fece43a6706946118b22a8126cdbdcb7bcaf96a4206873b2c07a1a1717` |
| hyprcoloc.so | `185ea1fd17634b40895792062ce4371a1cc0204d3c70bb39e9afb98bd738b46d` |
| v0.1.2 Linux asset | `9b1e17b5abbf8d78e1a2f423518f54cbcad2604ea8ebead4b7fac8f02a9bd8e7` |
| v0.1.2 R wrapper | `d057ae62cf2b8448aebd0a6786431bea7984a35ba99be1b20a1963850b494af5` |
| First log | `e8f3b8e0c21c6f559ccf01e2d289e006883550940e47b197b37df216f1888eb7` |
| v0.1.3 local candidate, Rust 1.99.1 | `9e1a3ed77e408ca24e1fd71395425d1f9d816f4c481ac91eb09f24859e67568c` |
| Candidate R wrapper | `2114005d0237b6eb3fd7c155478e183303bfab3d643c25c9f4d89b330676b1f6` |
| Replay log | `add9c83ba45c87570c1febbe3f871e8d56afe18c9fe4f0143346dba8911a2005` |
