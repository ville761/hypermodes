# Hypermodes Optimization & Error-Handling Report

This report summarizes the bug fixes and four performance/accuracy optimizations implemented across stacked branches off `fa5221d`, together with a detailed audit of numerical and runtime error handling.

---

## 1. Executive Summary & Benchmark Progression

All timings below are full end-to-end `task = 1` runs on the Bolza surface ([test/input.dat](test/input.dat): `N = 35`, $\lambda \in [0, 20]$, `rtol = atol = 1e-14`, compiled with `gfortran -O2` / Homebrew GCC 16.2.0 and Homebrew Reference LAPACK/BLAS 3.12.0 on Apple Silicon).

| Stage | Branch / Commit | `nb1` | Wall Time | Speedup vs Baseline | Max $\Delta\lambda$ vs Ref |
| :--- | :--- | :---: | :---: | :---: | :--- |
| Baseline (`DLSODA` + Simpson + `qr0`/`DGESVD`) | `taylor-radial-solver` (`1cdf6b0`) | `30` | `31.75s` | `1.00x` | $\le 5 \times 10^{-11}$ |
| **Opt #1**: Adaptive Taylor ODE solver + `fz_both` | `taylor-radial-solver` (`560bd83`) | `30` | `25.39s` | `1.25x` | $\le 5 \times 10^{-11}$ |
| **Opt #2**: $R_A/R_B$ QR compression + `DGESDD` + workspace reuse | `qr-svd-compression` (`e0d55ba`) | `30` | `13.55s` | `2.34x` | $\le 5 \times 10^{-11}$ |
| **Opt #3**: Direct real `Amatr`/`Bmatr` assembly + precomputed tables | `real-basis-assembly` (`78715a5`) | `30` | `12.51s` | `2.54x` | $\le 5 \times 10^{-11}$ |
| **Opt #4**: Piecewise Gauss–Legendre boundary quadrature | `gauss-legendre-quadrature` (`9712400`) | `30` | `12.83s` | `2.47x` | $\le 6 \times 10^{-11}$ |
| **Opt #4** (tuned `nb1`) | `gauss-legendre-quadrature` (`9712400`) | `22` | `9.85s` | `3.22x` | Identical to `nb1=30` (15 digits) |
| **Opt #4** (recommended `nb1`) | `gauss-legendre-quadrature` (`9712400`) | **`20`** | **`9.10s`** | **`3.49x`** | $\le 1 \times 10^{-13}$ vs `nb1=30` |

> [!NOTE]
> All 6 Bolza eigenvalues (`3.838887258843`, `5.353601341189`, `8.24955481520`, `14.7262167878`, `15.0489161333`, `18.6588196273`) and multiplicities (`3, 4, 2, 4, 3, 3`) agree with [test/eig.000](test/eig.000) across every stage, and `task = 2` (eigenvectors) and `task = 4` (a posteriori error bounds) were verified on `qr-svd-compression`, `real-basis-assembly`, and `gauss-legendre-quadrature`.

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

---

## 3. Error Handling & Numerical Error Control Audit

Because `hypermodes` targets **certified/rigorous spectral computations** (high-precision eigenvalues, degenerate eigenspace orthonormalization, and a posteriori error bounds), error handling spans both **numerical error guarantees** and **runtime failure detection**.

### 3.1 Improvements Already Completed
1. **Eliminated silent ABI/memory corruption**: fixed `integer*8` LAPACK mismatches (`LAPACK_INT`), `svddcmp*` `u2` row-slice out-of-bounds copies, and `size(lams)` reads before allocation.
2. **Checked LAPACK `info` returns**: added `info /= 0` stops to `subspace_svd`, `rsvddcmpr`, `svdlistc`, `svdlistr`, and `svdlist3`.
3. **Hardened ODE error control in `basis.f90`**: replaced `DLSODA` (which crashed at $\lambda = 0, m = 35$ with `MXSTEP`) with Taylor error monitoring on **both** function values and derivatives (`max(|b(P)|+|b(P-1)|, P|b(P)|+(P-1)|b(P-1)|)/scale <= tol`), an analyticity-radius step cap ($0.4\sqrt{1+r^2}$), and an anti-cancellation guard (`max |b(k)| <= 16 * scale`).
4. **Eliminated quadrature jump/parity errors**: removed the $O(h)$ even-node Simpson endpoint error and the $O(h)$ discontinuity error across twisted cuffs via `build_gl_panels`.
5. **Diagnosed floating-point exception (FPE) flags**: compiling with `-O0 -g -fbacktrace -ffpe-trap=invalid,zero` confirmed that the `IEEE_INVALID_FLAG` and `IEEE_DIVIDE_BY_ZERO` warnings seen during runs originate inside Homebrew Reference LAPACK's `DGESDD` ([linalg.f90:424-425](linalg.f90#L424-L425)), not in `hypermodes`' Fortran code (which only triggers benign `IEEE_UNDERFLOW_FLAG` in high-$m$ tails).

### 3.2 Remaining Error-Handling Gaps & Hardening Recommendations

| Priority | Location | Gap / Risk | Recommended Fix |
| :---: | :--- | :--- | :--- |
| **High** | [basis.f90:478-479](basis.f90#L478-L479) | **Silent step-floor acceptance**: `if (... .or. h <= 1.0e-13_wp) exit` accepts a step even when `err > tol` if `h` hits `1e-13`, with no warning or status flag. | Return an `ierr` flag (or increment a module/out counter + emit a warning when `err > tol` on exit) and abort if step count exceeds a safety bound or tolerance is missed. |
| **High** | [surface.f90:193-224](surface.f90#L193-L224) | **Under-resolved `nb1` allowed silently**: `nb1 = 12` at `N = 35` yields `nb = 72` boundary nodes for `2N+1 = 71` angular modes per parity, causing rank deficiency and spurious `~1e-15` singular values. | Enforce `if (nb1 <= N/2)` (or `nb < 2*(2*N+1)/3` per cuff) with a clear error message/warning in `surface::init` (matching [README.md:57](README.md#L57)). |
| **High** | [linalg.f90:371-381](linalg.f90#L371-L381), [275-279](linalg.f90#L275-L279), [1142-1159](linalg.f90#L1142-L1159) | **Unchecked LAPACK `lwork = -1` queries, `info < 0` in `qr_r`, and unguarded `rlinsolver`**: `subspace_svd` doesn't check `info` on `lwork = -1` queries; `qr_r` checks `info < 0` instead of `info /= 0`; `rlinsolver`/`rlinsolvec` divide by `R(j,j)` with no zero/near-zero check. | Check `info /= 0` on all LAPACK workspace queries and calls; check `abs(R(j,j)) <= beta/eps` (or return `info`) in `rlinsolver`/`rlinsolvec` and verify `Rmat` conditioning before back-substitution. |
| **High** | [surface.f90:871-914](surface.f90#L871-L914), [1106-1149](surface.f90#L1106-L1149) | **Unguarded divisions in Green's normalization (`writeevec`, `plot`)**: divides by `normconst = sqrt(abs(symplform))` and `sqrt(esigs(i))` without checking `symplform > 0` or `esigs(i) > 0`; `esigs` also isn't guaranteed positive if `minner` is poorly conditioned when `sig0` is set too large. | Validate `symplform > tiny` and `esigs(i) > 0` (aborting or warning if `sig0` pulled in non-eigenmodes), and replace one-sided forward $\Delta\lambda$ difference with a central difference $(\lambda \pm \Delta\lambda)$ or warn if `deltalam` hits floor/overflow. |
| **Med** | [util.f90:533-547](util.f90#L533-L547) | **Silent Newton non-convergence in `gauss_legendre`**: exits `do iter = 1, 50` without checking whether `abs(z - z1) <= tol` was actually reached. | Track a `converged` logical and fail loudly if Newton fails to converge within 50 iterations. |
| **Med** | All `stop` / `open` / `read` calls ([tasks.f90](tasks.f90), [main.F90](main.F90), etc.) | **Exit code 0 on fatal errors & unchecked file I/O**: plain `stop` writes to `stdout` and may exit `0` or hang peer ranks under `-DMPI=1`; file `open`/`read` calls (except `tasks.f90:330`) lack `iostat`/`iomsg`. | Use Fortran 2008 `error stop 1` (or a central `fatal_error(msg)` helper writing to `iso_fortran_env::error_unit` and calling `MPI_ABORT` when `MPI == 1`), and check `iostat`/`iomsg` on all `open`/`read` calls (including `input.dat`). |
| **Med** | [surface.f90:994](surface.f90#L994), [699-705](surface.f90#L699-L705) | **Incomplete error budget in `task = 4` (`writeerror`) & `rp` spline integration**: `writeerror` uses the boundary-residual formula only (omitting quadrature discretization error, ODE `rtol` residual, and rounding error), and `rp` uses uniform nodes + cubic spline while boundary segments now use Gauss–Legendre. | Switch the radial normalization integral over $[0, r_c]$ in `genpoints`/`getAB` from uniform `rp` + `fderiv` to Gauss–Legendre (removing `spline` overhead too), and add quadrature/ODE residual terms + condition-number diagnostics to `writeerror` as noted in [README.md:149](README.md#L149). |
| **Low** | [surface.f90:204-205](surface.f90#L204-L205), [tasks.f90:23-28](tasks.f90#L23-L28), [main.F90:47-54](main.F90#L47-L54) | **Dead/unused parameters & global variables**: `Lp` in `input` namelist, `lam1_`/`ode_method_` in `init`, `isav`/`rsav`/`lsav`/`csav` in `tasks`, and `u` in `writeevec` are unused; `input.dat` silently falls back to Bolza defaults if missing without checking typos or invalid ranges (`lam1 < lam0`, `dlam1 <= 0`, `nb1 < 2`). | Validate all namelist parameters in `main.F90` (`ell_i > 0`, `N >= 0`, `nb1 >= 2`, `nr >= 2`, `lam1 >= lam0`, `dlam1 > 0`, `rtol > 0`) and remove dead variables. |

---

## 4. Recommended Next Steps

1. **Harden error handling** (addressing the High/Medium items in Section 3.2 — especially `fatal_error` with `error stop 1` / `MPI_ABORT`, `rfun_taylor_sorted` status reporting, `gauss_legendre` convergence check, `nb1` validation, `rlinsolver`/`symplform` guards, and switching `rp` normalization to Gauss–Legendre).
2. **Finish remaining low-risk optimizations** from [ARCHITECTURE.md](ARCHITECTURE.md): link `-framework Accelerate` (or OpenBLAS) for multi-threaded BLAS/LAPACK and upgrade regula-falsi in `task1`/`task3` to inverse parabolic interpolation on $\sigma_1(\lambda)^2$.
3. **Generalize to genus $g \ge 3$** using the multi-chart `surface_t` / `chart_t` / `seam_t` architecture outlined in [ARCHITECTURE.md](ARCHITECTURE.md#L166-L246).
