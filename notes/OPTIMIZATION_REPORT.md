# Hypermodes Optimization & Error-Handling Report

This report summarizes the bug fixes, all six performance/accuracy optimizations (plus Apple Accelerate tuned BLAS/LAPACK), runtime and numerical error-handling hardening, and the automated test suite implemented across stacked branches off `fa5221d`.

---

## 1. Executive Summary & Benchmark Progression

All timings below are full end-to-end `task = 1` runs on the Bolza surface ([examples/input.dat](examples/input.dat): `N = 35`, $\lambda \in [0, 20]$, `rtol = atol = 1e-14`, compiled with `gfortran -O2` / Homebrew GCC 16.2.0 and Homebrew Reference LAPACK/BLAS 3.12.0 on Apple Silicon).

| Stage | Branch / Commit | `nb1` | Wall Time | Speedup vs Baseline | Max $\Delta\lambda$ vs Ref |
| :--- | :--- | :---: | :---: | :---: | :--- |
| Baseline (`DLSODA` + Simpson + `qr0`/`DGESVD`) | `taylor-radial-solver` (`1cdf6b0`) | `30` | `31.75s` | `1.00x` | $\le 5 \times 10^{-11}$ |
| **Opt #1**: Adaptive Taylor ODE solver + `fz_both` | `taylor-radial-solver` (`560bd83`) | `30` | `25.39s` | `1.25x` | $\le 5 \times 10^{-11}$ |
| **Opt #2**: $R_A/R_B$ QR compression + `DGESDD` + workspace reuse | `qr-svd-compression` (`e0d55ba`) | `30` | `13.55s` | `2.34x` | $\le 5 \times 10^{-11}$ |
| **Opt #3**: Direct real `Amatr`/`Bmatr` assembly + precomputed tables | `real-basis-assembly` (`78715a5`) | `30` | `12.51s` | `2.54x` | $\le 5 \times 10^{-11}$ |
| **Opt #4**: Piecewise Gauss–Legendre boundary quadrature | `gauss-legendre-quadrature` (`9712400`) | `30` | `12.83s` | `2.47x` | $\le 6 \times 10^{-11}$ |
| **Opt #4** (tuned `nb1`) | `gauss-legendre-quadrature` (`9712400`) | `22` | `9.85s` | `3.22x` | Identical to `nb1=30` (15 digits) |
| **Opt #4** (recommended `nb1`) | `gauss-legendre-quadrature` (`9712400`) | `20` | `9.10s` | `3.49x` | $\le 1 \times 10^{-13}$ vs `nb1=30` |
| **Opt #5a**: Brent parabolic minimization on $\sigma_1(\lambda)^2$ (1 thread) | `min-finding-load-balance` (`0da4d2b` / `8d404a4`) | `20` | `8.33s` | `3.81x` | $\le 5 \times 10^{-11}$ vs ref ($\le 1 \times 10^{-12}$ on $1\text{–}3$) |
| **Opt #5b**: + Thread-safe assembly & OpenMP dynamic scheduling (8 threads) | `min-finding-load-balance` (`8d404a4`) | `20` | `1.82s` | `17.4x` | Identical to 1-thread run ($\le 1 \times 10^{-13}$) |
| **Tuned BLAS/LAPACK** (`-framework Accelerate`, 1 thread) | `apple-accelerate` (`7f0149d`) | `20` | `1.46s` | `21.7x` | $\le 5 \times 10^{-11}$ vs ref ($\le 1 \times 10^{-12}$ on $1\text{–}3$) |
| **Tuned BLAS/LAPACK** (`-framework Accelerate`, 8 threads) | `apple-accelerate` (`7f0149d`) | `20` | `0.375s` | `84.7x` | Identical to 1-thread run ($\le 1 \times 10^{-13}$) |
| **Opt #6**: Discrete symmetry sectors (4 sectors, 1 thread) | `discrete-symmetries` (`e967a36`) | `20` | `0.853s` | `37.2x` | $\le 5 \times 10^{-11}$ vs ref ($\le 1 \times 10^{-12}$ on $1\text{–}3$) |
| **Opt #6**: Discrete symmetry sectors (4 sectors, 8 threads) | `discrete-symmetries` (`e967a36`) | **`20`** | **`0.209s`** | **`151.9x`** | Identical to 1-thread run ($\le 1 \times 10^{-13}$) |

> [!NOTE]
> - All 6 Bolza eigenvalues (`3.838887258843`, `5.353601341189`, `8.24955481520`, `14.7262167878`, `15.0489161333`, `18.6588196273`) and multiplicities (`3, 4, 2, 4, 3, 3`) agree with [examples/eig.000](examples/eig.000) across every stage, and `task = 2` (eigenvectors), `task = 3` (refinement), `task = 4` (a posteriori error bounds), and `task = 5` (eigenfunction plots) are verified automatically in [tests/test_cli.py](tests/test_cli.py).
> - With fine stepping (`dlam2 = 0.1`, `1444–1460` scan points on `N = 35, nb1 = 20, nr = 10`), **Opt #6** reduces wall time further to `2.967s` (1 thread) and **`0.678s`** (8 threads, **43.0$\times$** faster than Reference LAPACK 1 thread `29.18s`).

---

## 2. Optimization Breakdown & Verification

### 2.1 Bug Fixes & Build Setup (`d193b5f`, `1cdf6b0`)
Before optimizing, blocking correctness and build issues were resolved:
- **LAPACK LP64 integer kind** ([params.f90:18-19](params.f90#L18-L19), [linalg.f90](linalg.f90)): replaced 14 `integer*8` declarations with `integer(LAPACK_INT)` (`selected_int_kind(9)`).
- **SVD buffer & slice fixes** ([linalg.f90](linalg.f90)): fixed `u2` allocation/copying in `svddcmpc`/`svddcmpr`, eliminated unused $m \times m$ `u2` allocation in `rsvddcmpc`/`rsvddcmpr`, added `info /= 0` checks to `svdlist*`, zero-padded `A2` in `svdlist3`, and freed `work`/`rwork` in `eigval`/`eigval2`.
- **Quadrature, geometry & task fixes** ([surface.f90](surface.f90), [tasks.f90](tasks.f90), [main.F90](main.F90)): fixed even-node Simpson parity, replaced `gethexagon` bisection with exact $s_2 = \exp(\ell_1/2)$, fixed `real :: LL` $\to$ `real(WP) :: LL`, removed duplicate `rlinsolve` in `writeerror`, fixed stale `lam` in `task3` fallback and unallocated `size(lams)` error prints in `task2`/`task4`/`task5`, and updated [make.inc](make.inc) and [make.inc_homebrew](make.inc_homebrew) for GCC 16 + Homebrew LAPACK.

### 2.2 Optimization #1: Adaptive Taylor Radial ODE Solver (`560bd83`, `a26ec9f`, `520bccf`, `19c43f3`)
- **What changed** ([basis.f90](basis.f90), [surface.f90](surface.f90), [Makefile](Makefile), [README.md](README.md)):
  - Replaced `ODEPACK`/`DLSODA` with a self-contained, thread-safe adaptive Taylor series solver (`P = 24` in double precision, `36` in quad) exploiting the exact degree-4 polynomial-coefficient ODE:
    $$(1 + r^2)^2 F'' + 2r(1 + r^2) F' + \bigl(\lambda(1 + r^2) - \mu^2\bigr) F = 0, \qquad \mu = \frac{2\pi m}{\ell}.$$
  - Integrated Dirichlet `(0, 1)` and Neumann `(1, 0)` solutions simultaneously with dense Horner evaluation and OpenMP loops over `m = 0..N` (`fz_both`), then deleted the bundled 104-file `ODEPACK/` directory (`a26ec9f`), updated [.gitignore](.gitignore), and added [AGENTS.md](AGENTS.md).
- **Verification**:
  - `fz_both` per $\lambda$ (`N = 35, nall = 380`) dropped from `13.54 ms` (`2x DLSODA`) to `0.811 ms` (**16.7$\times$ faster**).
  - Exact analytical check at $\lambda = 0$ ($\cosh(\mu \arctan r)$ and $\sinh(\mu \arctan r)/\mu$): relative errors `1.4e-16` to `3.9e-15` for $m = 0, 1, 18, 35$ (where `DLSODA` previously aborted with `istate = -1` after `MXSTEP = 4000`).
  - Wronskian $(1+r^2)(F_1 F_0' - F_1' F_0) = 1$ at $\lambda = 10{,}000$: `|W - 1| <= 2.89e-15` for $m = 0, 50$.

### 2.3 Optimization #2: $R_A/R_B$ QR Compression & `DGESDD` (`e0d55ba`)
- **What changed** ([linalg.f90](linalg.f90), [linalg_nolapack.f90](linalg_nolapack.f90), [surface.f90](surface.f90)):
  - Added `subspace_svd(A, B, s, ns, v, Rmat)` and `qr_r(A, R)`: instead of forming the full $(3n_1) \times n_2$ orthonormal matrix $Q$ via `DORGQR`, `subspace_svd` computes $R_A$ and $R_B$ via `DGEQRF` alone, stacks $\begin{pmatrix} R_A \\ R_B \end{pmatrix}$ into a $2n_2 \times n_2$ matrix, runs `DGEQRF` + `DORGQR` on that small block, and computes the SVD on the $n_2 \times n_2$ top block using divide-and-conquer `DGESDD`.
  - Switched `rsvddcmpr` and `svdlistr` to `DGESDD`, hoisted grow-only LAPACK scratch buffers (`ws_*`), and added matching fallbacks in [linalg_nolapack.f90](linalg_nolapack.f90).
- **Verification**:
  - End-to-end Bolza `task = 1` dropped from `25.39s` to `13.55s` (**1.87$\times$ faster**), with identical eigenvalues and verified `task = 2` / `task = 4` outputs.

### 2.4 Optimization #3: Direct Real-Arithmetic Assembly (`78715a5`)
- **What changed** ([basis.f90](basis.f90), [surface.f90](surface.f90)):
  - Added `rfun_both_sorted` and `fz_both_real` in [basis.f90](basis.f90).
  - Precomputed sorted radii (`rs_all`, `ix_all`), parity flags (`is_neg_b`), twist-shifted real trig tables (`cos_b`, `sin_b`), `sqrt` quadrature weights (`sqrt_wi`, `sqrt_w2`, `sqrt_w3`), and work buffers once in `surface::init`, eliminating complex `Amat`, `Bmat`, and `toreal`.
  - Halved spline normalization calls in `getAB` from $2(2N+1)$ to $2(N+1)$ by sharing radial norms across $\pm m$ pairs.
- **Verification**:
  - Non-trivial twist test (`t1 = 0.27, t2 = 0.13, t3 = 0.37, lam = 3.0`): all 5 singular values matched `qr-svd-compression` to $\sim 10^{-14}$.
  - Standalone `fz_both_real` matched `toreal(fz_both)` to $\sim 10^{-16}$ relative.
  - Bolza `task = 1` dropped from `13.55s` to `12.51s`.

### 2.5 Optimization #4: Piecewise Gauss–Legendre Quadrature (`9712400`)
- **What changed** ([util.f90:507-552](util.f90#L507-L552), [surface.f90:696-749](surface.f90#L696-L749)):
  - Implemented `gauss_legendre(n, x, w)` via Newton–Raphson on $P_n(x)$ and `build_gl_panels` in `surface.f90` to split each boundary segment at reflection/twist discontinuities (`sides(4)`, `modulo(-tw2*ell2, ell2)`, `modulo(sides(4)-tw2*ell2, ell2)` on `izb2`; `modulo(-tw3*ell3, ell3)` on `izb3`).
- **Verification & `nb1` sweep** (`N = 35`, $\lambda \in [0, 20]$):
  - `gauss_legendre` is exact for degrees $0\text{–}(2n-1)$ to $\le 4.7 \times 10^{-15}$ ($n = 2, 5, 16, 31$).
  - Non-trivial twist (`t1 = 0.27, t2 = 0.13, t3 = 0.37, lam = 3.0`): `nb1 = 30` and `nb1 = 40` agree to $\sim 10^{-9}$, eliminating the $\sim 10^{-4}$ Simpson discontinuity error.
  - Bolza `nb1` sweep: `nb1 = 22` (`132` pts, `9.85s`) matches `nb1 = 30` (`180` pts, `12.83s`) to all 15 digits; **`nb1 = 20`** (`120` pts, **`9.10s`**) agrees to $\le 10^{-13}$ (and matches `task = 4` `error_estimates` to 3–4 digits); `nb1 = 12` (`72` pts, `34.06s`) breaks down because `nb < 2*N` under-determines the boundary system and produces spurious `~1e-15` singular values.

### 2.6 Optimization #5: Brent Parabolic Minimization & OpenMP Dynamic Load Balancing (`0da4d2b`, `8d404a4`)
- **What changed** ([util.f90](util.f90), [linalg.f90](linalg.f90), [surface.f90](surface.f90), [tasks.f90](tasks.f90), [make.inc](make.inc), [make.inc_homebrew](make.inc_homebrew)):
  - Added `brent_min_step` in [util.f90](util.f90) (safeguarded 1973 Brent parabolic interpolation with golden-section fallback) and extracted shared `refine_minimum` in [tasks.f90](tasks.f90) minimizing $\sigma_1(\lambda)^2$ with `tol1 = 4.0_wp * eps * max(one, abs(x))` using 1 evaluation per iteration (eliminating the 2-eval regula-falsi trial and redundant post-loop evaluation in `task1` and `task3`).
  - Made LAPACK scratch buffers `threadprivate` in [linalg.f90](linalg.f90).
  - Refactored [surface.f90](surface.f90) to precompute `sympl`/`dsympl` once in `init`, replaced shared assembly buffers with stack/local-buffer `getAB_local(lam, Amatr_loc, Bmatr_loc, nrms_loc)`, updated `getrelsingval`, `writeevec`, and `plot` accordingly, and extracted thread-safe `compute_error`.
  - Enabled OpenMP `schedule(dynamic, 1)` across `task1` (chunked $\lambda$ scans + parallel candidate refinement), `task2` (using `open(newunit=...)`), `task3`, and `task4`, guarding `use omp_lib` with `!$` so non-OpenMP builds continue to work. Enabled `-fopenmp` in [make.inc](make.inc) and [make.inc_homebrew](make.inc_homebrew).
- **Verification**:
  - Bolza `task = 1` (`N = 35, nb1 = 20, nr = 10, dlam2 = 0.5`): 1-thread wall time dropped from `9.10s` to `8.329s` (`382` scan pts; refinement evals roughly halved), and 8-thread OpenMP cut wall time to **`1.820s`** (`398` scan pts, **4.58$\times$** parallel speedup; **17.4$\times$** cumulative vs `31.75s`), with matching eigenvalues (`<= 1e-13`).
  - Non-OpenMP compatibility build (`make OPT="-O2 -ffree-line-length-none -DMPI=0" LDFLAGS=""`) compiled cleanly and passed all 9 unit tests.

### 2.7 Automated Test Suite (`3183643`, extended in `0da4d2b`, `8d404a4`, & `7f0149d`)
- **What changed** ([tests/test_harness.f90](tests/test_harness.f90), [tests/test_unit.f90](tests/test_unit.f90), [tests/test_cli.py](tests/test_cli.py), [Makefile](Makefile), [.gitignore](.gitignore), [README.md](README.md)):
  - Added a zero-dependency Fortran test harness + 10 module unit tests (`util::gauss_legendre`, `util::sort`, `util::brent_min_step`, `fermi` coordinates/project/dist, `basis` analytic/`Wronskian`/`ierr`/`fz_both_real`, `linalg::qr0`/`qr_r`/`rlinsolve`, `linalg::subspace_svd` fast and `m1 < n` paths, `linalg` complex LAPACK wrappers `qr0`/`rsvddcmp`/`eigval`/`invmul`, `surface` Bolza ground-state multiplicity + 8-point serial-vs-OpenMP parity) executed in `mktemp -d` via `make test-unit`.
  - Added 9 stdlib-only Python `unittest` integration tests (`make test-cli`) covering `task = 1..5`, twisted surfaces, invalid namelists/parameters, missing/empty eigenvalue files, and `stderr` warnings.
- **Verification**:
  - `make clean && make && make test` passes `10 / 10` Fortran unit tests and `9 / 9` Python CLI tests (`1.45s` under Apple Accelerate, down from `4.55s` with Reference LAPACK and `15.19s` before Opt #5b).

### 2.8 Apple Accelerate Tuned BLAS & LAPACK (`7f0149d`)
- **What changed** ([make.inc](make.inc), [make.inc_accelerate](make.inc_accelerate), [README.md](README.md), [tests/test_unit.f90](tests/test_unit.f90)):
  - Switched [make.inc](make.inc) from Homebrew Reference LAPACK/BLAS (`-llapack -lblas`) to Apple's tuned Accelerate framework (`-framework Accelerate`), saved [make.inc_accelerate](make.inc_accelerate) alongside [make.inc_homebrew](make.inc_homebrew), and documented both templates in [README.md](README.md).
  - Added `test_linalg_complex_lapack` in [tests/test_unit.f90](tests/test_unit.f90) verifying `qr0` (`ZGEQRF`/`ZUNGQR`), `rsvddcmp` (`ZGESVD`), `eigval` (`ZHEEV`), and `invmul` (`ZGESV`) against Accelerate.
- **Verification**:
  - `otool -L ./hypermodes ./test_unit` confirmed both binaries link only system `/System/Library/Frameworks/Accelerate.framework` (no Homebrew `liblapack`/`libblas`), and `make test` passed all `10` unit tests and all `9` CLI tests (`1.446s`).
  - Bolza `task = 1` (`N = 35, nb1 = 20, nr = 10, dlam2 = 0.5`): `OMP_NUM_THREADS=1` completed in `1.463s` (`382` scan pts) and `OMP_NUM_THREADS=8` in **`0.375s`** (`398` scan pts, **84.7$\times$** cumulative speedup vs `31.75s`); fine scan `dlam2 = 0.1` completed in `5.013s` (1 thread) / **`1.188s`** (8 threads).
  - Linking Accelerate also eliminated the `IEEE_INVALID_FLAG` and `IEEE_DIVIDE_BY_ZERO` warnings previously emitted by Reference LAPACK's `DGESDD`, leaving only benign `IEEE_UNDERFLOW_FLAG`.

### 2.9 Optimization #6: Discrete Symmetry Sector Decomposition (`e967a36`)
- **What changed** ([surface.f90](surface.f90), [tests/test_unit.f90](tests/test_unit.f90), [tests/test_cli.py](tests/test_cli.py)):
  - Rewrote the real cylinder angle symmetrically as $\hat{\theta}_R = \frac{2\pi}{\ell_1}t_r - \pi\tau_1$, $\hat{\theta}_L = \frac{2\pi}{\ell_1}t_l + \pi\tau_1$ in `surface::init` so every genus-2 surface decomposes into **2 exact hyperelliptic sectors** under $\Phi: (r, \hat{\theta}) \mapsto (-r, -\hat{\theta})$ (`nsec = 2`), and surfaces with $2\tau_i \in \mathbb{Z}$ decompose further under reflection $R_t$ into **4 exact $\mathbb{Z}_2 \times \mathbb{Z}_2$ sectors** (`nsec = 4`).
  - Stored basis columns contiguously by sector (`col_map`, `orig_col`, `sec_start`, `sec_end`, `sec_size`), exported `get_num_sectors` and `getrelsingval_sector`, added optional `use_sym` to `getrelsingval`, updated `compute_error`, `writeevec`, and `plot` to solve sector-by-sector via shared `solve_sector_modes`, and updated `tocomplex` with the exact $e^{-im\pi\tau_1}$ phase shift.
- **Verification**:
  - `make clean && make && make test` passes `10 / 10` Fortran unit tests (including `test_surface_bolza_ground_state` verifying `get_num_sectors() == 4`, `< 1e-11` agreement against `use_sym = .false.`, and multiplicity-3 splitting across sectors) and `9 / 9` Python CLI tests in **`1.092s`** (including end-to-end `task = 1, 2, 4` on a non-symmetric 2-sector twisted surface `t1 = 0.25, t2 = 0.3, t3 = 0.4` and non-trivial amplitude in `psi.0001`).
  - Standalone `nsec = 2` twisted-surface probe (`ell1 != ell2 != ell3`, `t1 = 0.27, t2 = 0.13, t3 = 0.37, N = 30`) matched `use_sym = .true.` vs `.false.` across all 6 singular values to `6.22e-15` at $\lambda = 3.0$ and `9.16e-15` at $\lambda = 5.5$.
  - Bolza `task = 1` (`N = 35, nb1 = 20, nr = 10, dlam2 = 0.5`): `OMP_NUM_THREADS=1` completed in `0.853s` (`382` scan pts) and `OMP_NUM_THREADS=8` in **`0.209s`** (`398` scan pts, **151.9$\times$** cumulative speedup vs `31.75s`); fine scan `dlam2 = 0.1` completed in `2.967s` (1 thread) / **`0.678s`** (8 threads); `N = 70` (20 single-thread evals) dropped from `0.324s` (`use_sym = .false.`) to `0.226s` (`use_sym = .true.`, `maxdiff = 6.22e-11`).

---

## 3. Error Handling & Numerical Error Control Audit

Because `hypermodes` targets **certified/rigorous spectral computations** (high-precision eigenvalues, degenerate eigenspace orthonormalization, and a posteriori error bounds), error handling spans both **numerical error guarantees** and **runtime failure detection**.

### 3.1 Improvements Already Completed
1. **Eliminated silent ABI/memory corruption**: fixed `integer*8` LAPACK mismatches (`LAPACK_INT`), `svddcmp*` `u2` row-slice out-of-bounds copies, and `size(lams)` reads before allocation.
2. **Checked LAPACK `info` returns**: added `info /= 0` stops to `subspace_svd`, `rsvddcmpr`, `svdlistc`, `svdlistr`, and `svdlist3`.
3. **Hardened ODE error control in `basis.f90`**: replaced `DLSODA` (which crashed at $\lambda = 0, m = 35$ with `MXSTEP`) with Taylor error monitoring on **both** function values and derivatives (`max(|b(P)|+|b(P-1)|, P|b(P)|+(P-1)|b(P-1)|)/scale <= tol`), an analyticity-radius step cap ($0.4\sqrt{1+r^2}$), and an anti-cancellation guard (`max |b(k)| <= 16 * scale`).
4. **Eliminated quadrature jump/parity errors**: removed the $O(h)$ even-node Simpson endpoint error and the $O(h)$ discontinuity error across twisted cuffs via `build_gl_panels`.
5. **Diagnosed floating-point exception (FPE) flags**: compiling with `-O0 -g -fbacktrace -ffpe-trap=invalid,zero` confirmed that the `IEEE_INVALID_FLAG` and `IEEE_DIVIDE_BY_ZERO` warnings seen during runs originate inside Homebrew Reference LAPACK's `DGESDD` ([linalg.f90:424-425](linalg.f90#L424-L425)), not in `hypermodes`' Fortran code (which only triggers benign `IEEE_UNDERFLOW_FLAG` in high-$m$ tails).
6. **Hardened runtime & numerical error handling (`303c921`, `eeb846d`)**:
   - Added centralized `fatal_error(msg)` in [params.f90](params.f90) writing to `iso_fortran_env::error_unit` and exiting via `error stop 1`, replacing plain `stop` error exits across all modules.
   - Added `max_steps = 100000`, step-floor (`h <= 1e-13` with `.not. (err <= tol)`), and parameter validation with optional `ierr` in `rfun_taylor_sorted`/`rfun_both_sorted`, propagated out of OpenMP loops via `reduction(max:ierr_any)` in [basis.f90](basis.f90) and [surface.f90](surface.f90).
   - Checked `converged` in `gauss_legendre` ([util.f90](util.f90)), checked `info /= 0` on all LAPACK `lwork = -1` workspace queries and calls plus zero-diagonal/norm guards in `rlinsolver`/`rlinsolvec`/`qr0r` ([linalg.f90](linalg.f90), [linalg_nolapack.f90](linalg_nolapack.f90)).
   - Added namelist validation in [main.F90](main.F90) (`ell_i > 0`, `N >= 0`, `nb1 >= 2`, `nr >= 2`, `rtol > 0`, `atol >= 0`, `nsig >= 1`, `dlam1 > 0`, `dl > 0`, nonzero exit on unknown `task`), `iostat`/`iomsg` file checks across [main.F90](main.F90), [tasks.f90](tasks.f90), and [surface.f90](surface.f90), `n1 >= n2` check + `nb1 <= N/2` warning in `surface::init`, `s0` bounds guard in `task1`, `isig == 0` warnings + `symplform`/`esigs` guards + stabilized `deltalam` in `writeevec`/`plot`, and `nr`-point Gauss–Legendre radial normalization (`rp`, `wrp`) in `surface.f90` (`eeb846d`).

### 3.2 Remaining Error-Handling Gaps

| Priority | Location | Remaining Gap / Risk | Suggested Future Fix |
| :---: | :--- | :--- | :--- |
| **Med** | [surface.f90](surface.f90) (`compute_error`) | **Incomplete error budget in `task = 4`**: `compute_error` uses only the boundary-residual quasimode formula (omitting quadrature discretization error, ODE `rtol` residual, and rounding error) and uses forward $\Delta\lambda$ finite differences in Green's normalization (`writeevec`/`plot`). | Add quadrature/ODE residual terms + condition-number diagnostics to `compute_error` ([README.md:149](README.md#L149)), and evaluate a central difference $(\lambda \pm \Delta\lambda)$ if higher eigenvector accuracy is needed. |
| **Med** | [main.F90](main.F90), [params.f90](params.f90) | **MPI error abort & static interval splitting (`-DMPI=1`)**: `error stop 1` handles serial runs cleanly, but `-DMPI=1` builds were not tested with `MPI_Abort` and still split $[\lambda_0, \lambda_1]$ statically across MPI ranks. | Hook `MPI_Abort` on rank failures when `MPI == 1` and add dynamic MPI work distribution alongside OpenMP. |
| **Low** | [surface.f90](surface.f90), [tasks.f90](tasks.f90), [main.F90](main.F90) | **Legacy unused variables**: `Lp` in `input` namelist, `lam1_`/`ode_method_` in `init`, and `isav`/`rsav`/`lsav`/`csav` in `tasks` remain unused. | Remove unused legacy globals during any future derived-type cleanup. |

---

## 4. Recommended Next Steps

1. **Generalize to genus $g \ge 3$** using the multi-chart `surface_t` / `chart_t` / `seam_t` architecture outlined in [ARCHITECTURE.md](ARCHITECTURE.md#L140-L196).
