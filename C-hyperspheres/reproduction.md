# Reproducing the cap proof

Certificates, propositions and steps below are those of [`hyperspheres.pdf`](hyperspheres.pdf).

The numerical input is a pair of explicit finite series, not a claim that a numerical solver has converged. Every estimate concerns the rounded series as stored. Only the error estimates and the separate contraction argument pass from this approximate surface to a minimal one.

## Inputs

The archive `scripts/cap-inputs.tar.xz` has SHA-256 `62eba60e365ca31f32e6642a186d4b25f235a1d16938e66a37a56cc28fd0cfc1`. It contains exactly the following two data files:

- `center.txt`, SHA-256 `19878a49c34556f9fc499cac1cdd35555a6a2da575340bf5d7ee9bfc5f2c404a`. The definition in Certificate G, Step 1 uses the analytic angular parity and the smooth exponential splice. The source variables are $s=\log r$ and $v\in[0,1]$ from center to wall.
- `chart.txt`, SHA-256 `e715a9e1d4c66e04ef65ffc9f2470618728d15507856621617680bba92d71810`. The definition in Certificate C, Step 1 uses the polynomial splice. The strip variables are $t,z$ with $z$ from the wall to the center. Subtract the raw time at $(0,1/2)$ and use the stored right slope $\zeta$ exactly. The chart is only required to be $C^3$ with bounded one-sided fourth jets.

## Complete replay

Run from this folder with Bash, GNU core utilities, tar with xz, Python 3.11 or newer, `/usr/bin/g++` with GMP, OpenMP and the undefined-behavior sanitizer. Use node-local temporary storage. Require the binary arithmetic contract of Certificate J. No network, numerical solver, external data, or prior working directories are needed. Assertions must be enabled. Here the first two commands check the verifier manifest and the separate log checker before executing either.

```sh
set -eu
echo 'd0d8872c92788aed244e0631568af3791f7bad9635f78ff54ff45fcf3316c317  scripts/verification.sha256' | sha256sum -c -
echo '7c000702002989ee42913a41173785faaf598ac80e72bde8e8231e37a4d7f99c  scripts/check-transcript.py' | sha256sum -c -
unset PYTHONOPTIMIZE
export OMP_THREAD_LIMIT=4 SLURM_CPUS_PER_TASK=4
log=$(mktemp "${TMPDIR:?}/infspheres-log.XXXXXXXXXX")
bash scripts/verify-main.sh >"$log" 2>&1
python3 -IB scripts/check-transcript.py "$log"
```

The main script checks the SHA-256 manifest, then runs the eight wrappers in fresh temporary directories. The last command is part of acceptance. In particular Certificate F requires the exact hash of the generated grid and of the result, including the sharper separate angular estimate. The exit threshold in the numerical program alone is weaker. Certificate P uses the independent global maxima from the coefficient program, not the looser local stopping criteria. The transcript checker compares all 31 required printed maxima to the published integer bounds with an additional $10^{-8}$ margin. They are printed with seventeen significant digits; the table is below $10^4$ so the margin exceeds binary and decimal conversion errors. No comparison of rounded diagnostic decimals is used to accept the moment conditions.

## Guarded replay

On 2026-12-14 the commands above were executed via `scripts/replay-guarded.sh` and exited zero. The wrapper also copies the temporary replay log to the job output. The guarded header hash appears in each of the weight, coefficient and moment builds. All eight wrappers passed, and `scripts/check-transcript.py` returned `PASS: published grid, defect limits and coefficient maxima`. This is the reference run.

The separate negative test `bash scripts/test-horner-guard.sh` (exit zero) compiles with `-DNDEBUG` and checks that the guard accepts small finite sums but rejects the threshold, excessive sums and nonfinite values. This test is supplementary; the full replay itself checks the bound on the published input.

## Logical order

1. Certificate L tests a whole interval of signed shots. It is applied to the corrected limiting link, not directly to `center.txt`.
2. Certificate G gives the projection, chamber and limiting wall estimates. Certificate F controls the scaled trace and its derivatives on the entire center.
3. Certificate C proves global coordinates and the small metric error. Certificate J specifies the outward-rounded derivative enclosures. Certificate P verifies the lifted coefficient bounds.
4. Certificate W separates the finite and stationary forcing norms. Certificate M tests the full strip potential. These imply the linear estimates with the two-end weight, not with a uniform weight on an uncorrected stationary forcing.
5. Certificate N checks the rational constants used in the two contractions. The disk theorem supplies the topology and the corrected link, and the end argument supplies the oscillatory trace and injectivity.

No gluing computation depends on truncating the ambient dimension or the number of solutions.
