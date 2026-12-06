# Hypermodes Test Results Summary

Recorded on branch `higher-genus` at commit `d869a43` (`tag: higher-genus-phase5`), built with `gfortran -O2 -fopenmp` against Apple `Accelerate` LAPACK/BLAS.

## Overview

| Target | Runner | Count | Status | Runtime | Scope |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `make test-unit` | `test_unit` ([tests/test_unit.f90](tests/test_unit.f90)) | `13 / 13` | Pass | `< 0.5s` | Core modules, Option A & B multi-chart assembly, sparse vs dense LOBPCG |
| `make test-cli` | `unittest` ([tests/test_cli.py](tests/test_cli.py)) | `17 / 17` | Pass | `6.571s` | End-to-end CLI across $g = 2, 3, 4, 5, 8$, `task = 1..5`, CLI args, error guards |
| `make test-bolza` | `unittest` ([tests/bolza_reference_check.py](tests/bolza_reference_check.py)) | `1 / 1` | Pass | `6.852s` | First 33 distinct eigenvalues (99 modes, $\lambda \le 102$) vs [examples/bolza_eigen.dat](examples/bolza_eigen.dat) |
| `make test-klein` | `unittest` ([tests/klein_reference_check.py](tests/klein_reference_check.py)) | `1 / 1` | Pass | `23.714s` | All 28 distinct eigenvalues (197 modes, $\lambda \le 98$) vs [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat) |
| `make test-bring` | `unittest` ([tests/bring_reference_check.py](tests/bring_reference_check.py)) | `1 / 1` | Pass | `20.821s` | All 19 distinct eigenvalues (96 modes, $\lambda \le 31.48$) vs [examples/bring_eigen.dat](examples/bring_eigen.dat) |

---

## 1. Fortran Unit Tests (`make test-unit` — `13 / 13` Pass)

| # | Test Name | Module(s) | Verified Properties | Status |
| :---: | :--- | :--- | :--- | :---: |
| 1 | `util: gauss_legendre weights, symmetry, ordering, and exactness` | `util` | Weight sum `= 2`, node/weight symmetry, strict ordering, polynomial exactness for $n \in \{1, 2, 5, 16, 32\}$ | Pass |
| 2 | `util: sort ascending and descending index tables` | `util` | Ascending/descending permutation index consistency | Pass |
| 3 | `util: brent_min_step quadratic and floored skewed convergence` | `util` | Brent parabolic minimization on smooth & floored objectives | Pass |
| 4 | `fermi: coordinate round-trips, hyperbolic distance, and project/unproject` | `fermi` | `rect2fermi`/`fermi2rect` round-trips, hyperbolic distance, projections | Pass |
| 5 | `basis: analytic m=0,lam=0 solution, Wronskian invariant, and ierr guard` | `basis` | Closed-form $(\lambda=0, m=0)$ solution, Wronskian conservation, error guard | Pass |
| 6 | `basis: fz_both_real matches real/imag transformation of fz_both` | `basis` | Equivalence of real trig basis and complex exponential basis | Pass |
| 7 | `basis: rfun_chart_modes orthonormality, Wronskian, and m=45 conditioning` | `basis` | Directional Taylor solver ($r < 0$ and $r > 0$), $L^2(C_k)$ orthonormality, conditioning up to $m = 45$ | Pass |
| 8 | `linalg: qr0, qr_r, and real/complex rlinsolve` | `linalg` | Economy QR, $R$-only QR, and triangular/linear solves | Pass |
| 9 | `linalg: subspace_svd fast path and m1 < n fallback path` | `linalg` | $2n \times n$ reduction and under-determined fallback | Pass |
| 10 | `linalg: complex LAPACK wrappers qr0, rsvddcmp, eigval, invmul` | `linalg` | Complex QR, SVD, eigenvalues, and $A^{-1}B$ solves | Pass |
| 11 | `surface: Bolza symmetry sectors, exactness vs full SVD, and OpenMP safety` | `surface` | Legacy genus-2 symmetry sectors at Bolza eigenvalues & OpenMP thread safety | Pass |
| 12 | `surface: Option A & B multi-chart Bolza consistency and Dumbbell isometry` | `surface` | `init_general` Option A (`chart_mode = 1`) and Option B (`chart_mode = 2`) on Bolza ($\lambda_1, \lambda_2$), OpenMP safety, and Theta vs Dumbbell first eigenvalue | Pass |
| 13 | `surface: block-sparse preconditioned LOBPCG matches dense SVD` | `surface`, `linalg` | `svd_mode = 2` vs `1` within `< 1.0e-9` on Bolza Option A/B (including `compute_error` gap) and `< 1.0e-8` on Klein quartic (multiplicity `8`) | Pass |

---

## 2. Python CLI & Integration Tests (`make test-cli` — `17 / 17` Pass in `6.571s`)

| # | Test Method | Genus | Modes Tested | Key Assertions | Status |
| :---: | :--- | :---: | :--- | :--- | :---: |
| 1 | `test_bolza_task1_eigenvalues_and_multiplicities` | 2 | Legacy | First Bolza eigenvalues & multiplicities on `[0, 9]` (`N = 35`) | Pass |
| 2 | `test_bring_surface_ground_state` | 4 | Option B | Bring's surface (`3` paired charts, `N = 22`) $\lambda_1 \approx 1.91690$, mult `6` | Pass |
| 3 | `test_buser_genus8_isospectral_pair` | 8 | Option B, Dense & Sparse | Buser $\mathrm{PSL}(2,7)$ $S_1$ vs $S_2$: `svd_mode = 1` vs `2` agreement `< 1e-8` at `lam = 1.5`; doublet `0.27087447` & `0.28524341` within `1e-7` | Pass |
| 4 | `test_cli_input_file_argument` | 2 | Legacy CLI arg | `./hypermodes custom_bolza.dat` without `input.dat`; error on missing file and $> 1$ argument | Pass |
| 5 | `test_genus2_dumbbell_matches_theta` | 2 | Option A | Self-glued dumbbell (`[1,2,2],[1,3,3]`, $\ell_1 = 4.70863671144199$) matches isometric theta (`5.0, 3.0, 3.0`) within `1e-6` | Pass |
| 6 | `test_genus5_cube_cover_of_bolza` | 5 | Option B | 4-sheeted $Q_3$ cover (`8` pants, `4` paired charts): new mode $\lambda \approx 0.7734715$ (mult `2`) and exact Bolza pullbacks ($3.838887$, $5.353601$, $8.249555$) | Pass |
| 7 | `test_klein_quartic_ground_state_option_b_and_a` | 3 | Option A & B | $K_4$ marking: `chart_mode = 2` vs `1` match `< 1e-6` at $\lambda_1 \approx 2.677933$ (mult `8`), plus `task = 4` errors and `task = 5` `psi.0001` grid | Pass |
| 8 | `test_multichart_bolza_tasks` | 2 | Option A | Multi-chart Bolza `task = 1, 2, 4, 5` (`eig.000`, `v.0001`, `error_estimates`, `psi.0001`) | Pass |
| 9 | `test_negative_invalid_pants_topology` | 2, 3 | Topology guard | Rejects disconnected $g=3$ graph, invalid cuff incidence, missing `pants` rows | Pass |
| 10 | `test_negative_invalid_parameters` | 2 | Input guard | Rejects invalid namelist parameters with non-zero exit & `stderr` message | Pass |
| 11 | `test_negative_missing_and_empty_eigenvalue_files` | 2 | Task guard | Rejects missing/empty `eig` files on `task = 2..5` | Pass |
| 12 | `test_task2_eigenvectors` | 2 | Legacy | Computes orthonormalized Fourier coefficients `v.0001` | Pass |
| 13 | `test_task3_refinement` | 2 | Legacy | Refines candidate eigenvalues to `eig2.000` | Pass |
| 14 | `test_task4_error_estimates` | 2 | Legacy | Writes `error_estimates` separating null modes from spurious singular values | Pass |
| 15 | `test_task5_plot` | 2 | Legacy | Evaluates eigenfunctions onto rectangular plotting grid `psi.0001` | Pass |
| 16 | `test_twisted_surface_smoke` | 2 | Legacy | Non-zero Fenchel–Nielsen twists converge cleanly | Pass |
| 17 | `test_warnings_on_stderr` | 2 | Warnings | Emits `nb1 <= N/2` and `sig0` warnings on `stderr` | Pass |

---

## 3. Opt-In Full-Spectrum Reference Validations

All reference tables originate from FreeFEM++ computations in J. Cook / Joseph (2021), `arXiv:2108.11825`. Because conformal FEM underestimates continuous eigenvalues by $\sim 0.04\%$–$0.09\%$, each reference suite checks relative agreement `< 1.5e-3` along with exact multiplicities and spectral gap thresholds.

| Target | Surface | Genus | Discretization | Distinct / Total Modes | Singular Value & Gap Thresholds | Observed Runtime |
| :--- | :--- | :---: | :--- | :---: | :--- | :---: |
| `make test-bolza` | Bolza | 2 | Legacy symmetry path (`N = 50`, `nb1 = 30`, `nr = 10`, $\lambda \in [0, 102]$) | `33 / 99` | `sigs[:m] < 1.0e-9`, `sigs[m] > 1.0e-3`, `rel < 1.5e-3` | `6.852s` |
| `make test-klein` | Klein quartic ($K_4$) | 3 | Option B (`chart_mode = 2`, `N = 32`, `nb1 = 24`, `nr = 10`, $\lambda \in [2.0, 98.0]$) | `28 / 197` | `sigs[m-1] < 1.0e-4`, spectral gap $\ge 50\times$, `rel < 1.5e-3` | `23.714s` |
| `make test-bring` | Bring's surface (prism) | 4 | Option B (`chart_mode = 2`, `N = 28`, `nb1 = 22`, `nr = 10`, $\lambda \in [1.0, 31.48]$) | `19 / 96` | `sigs[m-1] < 1.0e-4`, spectral gap $\ge 50\times$, `rel < 1.5e-3` | `20.821s` |

---

## 4. Sample Inputs & Genus-8 Sparse LOBPCG Benchmark

### Verified Sample Input Files in `examples/`

- [examples/bolza_input.dat](examples/bolza_input.dat) — Genus-2 Bolza (`0.40s`, 6 eigenvalues in `[0, 20]`).
- [examples/klein_quartic_input.dat](examples/klein_quartic_input.dat) — Genus-3 Klein quartic (`chart_mode = 2`, 7 eigenvalues in `[0, 25]`).
- [examples/bring_input.dat](examples/bring_input.dat) — Genus-4 Bring's surface (`7.48s`, 8 eigenvalues in `[0, 15]`).
- [examples/buser_g8_s1_input.dat](examples/buser_g8_s1_input.dat) & [examples/buser_g8_s2_input.dat](examples/buser_g8_s2_input.dat) — Genus-8 Buser/Sunada $\mathrm{PSL}(2,7)$ isospectral pair (`3.45s` / `3.64s`, identical 5 eigenvalues in `[0.2, 1.5]`).

### Genus-8 Dense vs. Sparse Preconditioned LOBPCG Benchmark

Measured on [examples/buser_g8_s1_input.dat](examples/buser_g8_s1_input.dat) (`genus = 8`, `chart_mode = 2`, `7` paired cylinder charts):

| Benchmark | $N_{\text{col}}$ | Dense (`svd_mode = 1`) | Sparse LOBPCG (`svd_mode = 2`) | Speedup | Max Discrepancy | Fallbacks |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Single point (`lam = 1.5`, $N = 22$) | 630 | `0.502s` | `0.077s` | `6.56x` | `1.10e-14` | `0` |
| Single point (`lam = 1.5`, $N = 32$) | 910 | `0.191s` | `0.107s` | `1.78x` | `2.30e-14` | `0` |
| Single point (`lam = 1.5`, $N = 40$) | 1134 | `0.326s` | `0.135s` | `2.42x` | `1.00e-13` | `0` |
| Single point (`lam = 1.5`, $N = 50$) | 1414 | `0.612s` | `0.225s` | `2.73x` | `1.19e-11` | `0` |
| Full `[0.2, 1.5]` scan ($N = 22$, 5 eigs) | 630 | `3.33s` | `2.07s` | `1.61x` | `8.87e-12` | `0` |
| Full `[0.2, 1.5]` scan ($N = 36$, 5 eigs) | 1022 | `24.85s` | `4.52s` | `5.50x` | `2.75e-12` | `0` |
