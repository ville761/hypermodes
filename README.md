# Hypermodes

This is a FORTRAN 90 program designed to compute Laplace–Beltrami eigenvalues and eigenfunctions of closed hyperbolic surfaces of arbitrary genus $g \ge 2$ (`MAX_GENUS = 20`) with high accuracy, with a specialized symmetric fast path for genus 2.

## License

Copyright (C) Ville Uski and Alexander Strohmaier

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program. If not, see <http://www.gnu.org/licenses/>.

## Installation

You should have a Fortran compiler and the BLAS/LAPACK libraries installed. The code is compiled using `make` with a `make.inc` file containing compiler-specific options. On macOS, ready-made templates are provided in `make.inc_accelerate` (Apple's tuned Accelerate framework, used by the default `make.inc`) and `make.inc_homebrew` (Homebrew Reference LAPACK/BLAS). After adjusting `make.inc` and `Makefile`, running `make` creates the `hypermodes` executable.

The program has been tested with both `ifort` and `gfortran`. Quad-precision arithmetic is supported on `ifort` (substantially slower).

## Testing

To build and run the full automated test suite (Fortran unit tests and Python CLI/integration tests):

```sh
make test
```

You can also run each layer and opt-in full-spectrum reference check independently:

- `make test-unit` — compiles and runs the Fortran unit test executable `test_unit` ([tests/test_unit.f90](tests/test_unit.f90)), covering utilities, Fermi transforms, radial basis solvers, LAPACK wrappers (`subspace_svd` / `subspace_svd_rb`), genus-2 symmetry sectors, Option A/B multi-chart Bolza consistency, and Dumbbell isometry.
- `make test-cli` — builds `hypermodes` and runs `python3 -m unittest` on [tests/test_cli.py](tests/test_cli.py), covering `task = 1..5`, genus-2 twisted/dumbbell surfaces, genus-3 Klein quartic (Option A & B), genus-4 Bring's surface, genus-5 4-sheeted Bolza cube cover, genus-8 Buser $\mathrm{PSL}(2,7)$ isospectral pair, error handling, and `stderr` warnings.
- `make test-bolza` — opt-in reference validation ([tests/bolza_reference_check.py](tests/bolza_reference_check.py)) against the first 33 distinct nonzero eigenvalues (99 modes, up to $\lambda \approx 101$) of the Bolza surface in [examples/bolza_eigen.dat](examples/bolza_eigen.dat).
- `make test-klein` — opt-in reference validation ([tests/klein_reference_check.py](tests/klein_reference_check.py)) against all 28 distinct eigenvalues (197 modes, up to $\lambda \approx 97$) of the Klein quartic in [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat) using `chart_mode = 2`.
- `make test-bring` — opt-in reference validation ([tests/bring_reference_check.py](tests/bring_reference_check.py)) against all 19 distinct eigenvalues (96 modes, up to $\lambda \approx 31.4$) of Bring's surface in [examples/bring_eigen.dat](examples/bring_eigen.dat) using `chart_mode = 2`.

All three extended reference targets are excluded from `make test` so routine checks stay fast.

## Benchmarking

To run the quick cross-platform benchmark suite (`1` warmup + `3` timed runs per case, taking ~15 s total on Apple M3):

```sh
make bench
```

On Windows (or without `make`), invoke the script directly with Python 3:

```sh
python scripts/benchmark.py
```

### Comparing Hardware / OS Builds and Feature Branches

A reference baseline recorded on this Apple M3 macOS machine (`Accelerate` BLAS/LAPACK, 8 threads) is stored in [notes/benchmark_baseline.json](notes/benchmark_baseline.json). After building on Linux or Windows, compare directly against it:

```sh
python3 scripts/benchmark.py --compare notes/benchmark_baseline.json
```

To measure the performance impact of a code change or branch:

```sh
# 1. Record a baseline on the base branch
python3 -B scripts/benchmark.py --label "before" --save /tmp/bench_base.json

# 2. Rebuild after your edits and compare
make clean && make
python3 -B scripts/benchmark.py --label "after" --compare /tmp/bench_base.json
```

Useful flags: `--threads N` (sets `OMP_NUM_THREADS`), `--exe PATH` (override binary path, e.g. `hypermodes.exe`), `--cases NAME...` (run a subset), `--repeats N`, `--warmup N`, and `--list`.

| Case | Solver path covered | Apple M3 median (8 threads) |
| :--- | :--- | :---: |
| `bolza_g2_legacy_scan` | Legacy $g=2$ symmetry sectors (`task=1`, $N=35$, $\lambda \in [3, 22]$) | `0.542 s` |
| `bolza_g2_legacy_err` | Legacy $g=2$ error bounds (`task=4`, $N=45$, $n_r=25$, 6 eigs) | `0.021 s` |
| `klein_g3_dense_scan` | Option B dense SVD (`g=3` Klein quartic, `task=1`, $N=24$, $\lambda \in [2, 8]$) | `0.827 s` |
| `klein_g3_dense_err` | Option B dense error bounds (`g=3` Klein quartic, `task=4`, $N=28$, $n_r=20$) | `0.037 s` |
| `buser_g8_sparse_scan` | Option B sparse LOBPCG (`g=8` Buser S1, `task=1`, $N=22$, $\lambda \in [0.2, 1.5]$) | `2.072 s` |
| **Total (sum of medians)** | | **`3.498 s`** |

## Description

`hypermodes` implements the Strohmaier–Uski boundary-matching / subspace-angle algorithm described in *"A Rigorous Algorithm for the Computation of Eigenvalues, Spectral Zeta Functions and Zeta-Determinants on Hyperbolic Surfaces"* (`arXiv:1110.2150`) by Ville Uski and Alexander Strohmaier, generalized to closed surfaces of genus $g \ge 2$ via multi-chart domain decomposition (`Option A` single-pants and `Option B` paired-pants cylinder charts).

Inputs are specified in Fenchel–Nielsen coordinates (with optional explicit pants-gluing topology for $g \ge 3$ or arbitrary genus-2 graphs such as dumbbells). The solver is designed for low-lying eigenvalues on surfaces away from the boundary of Teichmüller space.

This research and early development were funded by the Leverhulme grant F/00 261/Z.

## Usage

`hypermodes` reads the Fortran `&input` namelist from an optional command-line filename argument (`./hypermodes [input_file]`), defaulting to `input.dat` in the working directory, and accepts optional `--param value` or `--param=value` CLI flags that override values from the namelist (useful for quick parameter sweeps without editing `.dat` files; run `./hypermodes --help` for the full list):

```fortran
&input
task = 1          ! 1=eigenvalue search, 2=eigenvector Fourier coeffs, 3=refine eigenvalues,
                  ! 4=a posteriori error estimates, 5=eigenfunction grid for plotting,
                  ! 6=one-shot pipeline (coarse scan -> refine -> certified errors),
                  ! 7=spectral zeta function zeta_Delta(s) with truncation error estimates
genus = 2         ! Surface genus (2..20; default 2 uses legacy genus-2 path unless pants is given)
chart_mode = 0    ! 0=legacy (genus=2 without pants), 1=Option A (2g-2 pants charts),
                  ! 2=Option B (paired cylinder charts, g-1 charts for bridgeless graphs)
svd_mode = 0      ! 0=auto (sparse LOBPCG when ncharts >= 4 and N_col > 500),
                  ! 1=dense block-RB SVD, 2=block-sparse preconditioned LOBPCG SVD

! --- General higher-genus Fenchel-Nielsen inputs (used when genus >= 3, chart_mode /= 0, or pants is set) ---
ell(1:3g-3) = ... ! Cuff geodesic lengths (> 0) for cuffs 1..3g-3
twist(1:3g-3) = . ! Cuff twist parameters in [-0.5, 0.5] under front-to-front gluing:
                  ! s1 + s2 = ell_c/2 - tau_c*ell_c (mod ell_c)
pants(1:3, 1:2g-2) = ... ! Cuff IDs (1..3g-3) around each pair of pants in cyclic order

! --- Legacy genus-2 theta shortcut (default when genus=2, chart_mode=0, and pants omitted) ---
ell1 = ...        ! Length of cuff 1 (shared axis)
ell2 = ...        ! Length of cuff 2
ell3 = ...        ! Length of cuff 3
t1 = ...          ! Twist on cuff 1 (-1 and 1 are full twists)
t2 = ...          ! Twist on cuff 2 (applied with Buser 1-t convention internally)
t3 = ...          ! Twist on cuff 3

! --- Discretization & search parameters ---
target_err = 1e-8 ! Optional accuracy target (0 < target_err < 1) auto-selecting
                  ! coupled N, nb1, nr, nbi, rtol/atol, and genus-scaled dlam1
N = 35            ! Maximum Fourier mode index per chart (nsmax = 64 tracked singular values)
nb1 = 20          ! Boundary GL points on shortest segment: keep nb1 > N/2 for legacy or pure Option B,
                  ! and nb1 > N for Option A (unpaired charts); increase to >= 2*N for task = 4
nr = 10           ! Interior GL radial points for collar L^2 normalization
lam0 = 0.0        ! Search interval lower bound
lam1 = 20.0       ! Search interval upper bound
dlam1 = 0.001     ! Minimum step size (default: 0.001 for g=2, min(0.005, 0.05/(g-1)) for g>2)
dlam2 = 0.2       ! Adaptive step factor: dlam = max(dlam1, sqrt(lam + 1) * sigma_1 * dlam2)
ouf = 'sig'       ! Basename for singular value scan output (sig.000)
ouf2 = 'eig'      ! Basename for task=1 output (eig.000), or exact filename for tasks 2..5, 7
ouf6 = 'zeta.dat' ! Output filename for spectral zeta values and truncation errors (task=7)
nsig = 5          ! Number of smallest singular values written (up to 64)
nbi = 7           ! Maximum Brent minimization steps per candidate bracket
bisec = .true.    ! Refine local minima in task=1
sig0 = 0.1        ! Singular value threshold to trigger search / select degenerate modes
tans = .true.     ! Include tangential derivative continuity (recommended)
dl = 0.2          ! Rectangular plotting grid spacing for task=5
s0 = -2.0         ! Lower bound of spectral zeta argument s grid (task=7)
s1 = 4.0          ! Upper bound of spectral zeta argument s grid (task=7)
ds = 0.5          ! Step size in s for task=7 (or set s_vals(:) explicitly)
zeta_t0 = 0.0     ! Heat-trace splitting parameter t0 for task=7 (0 = automatic plateau t0*)
rtol = 1.0e-12    ! Relative tolerance for radial ODE Taylor solver
atol = 1.0e-12    ! Absolute tolerance for radial ODE Taylor solver
/
```

### Accuracy Preset (`target_err`)

Setting `target_err` (either in `&input` or via `--target-err 1e-8`) automatically chooses coupled values for any omitted discretization parameters (`N`, `nb1`, `nr`, `nbi`, `rtol`, `atol`, and genus-scaled `dlam1`), accounting for `lam1` and whether `chart_mode = 1` (unpaired) or `2` (paired) is active. Explicitly setting any parameter in `input.dat` or via CLI flags overrides the preset value while still deriving coupled dependent defaults (for example, `nb1` scales from an explicit `N` if `nb1` is omitted).

**One-shot workflow example** (scan, refine, and certify Klein quartic eigenvalues up to $\lambda = 12$ without editing `examples/klein_quartic_input.dat`):

```sh
./hypermodes examples/klein_quartic_input.dat --task 6 --target-err 1e-8 --lam0 2.0 --lam1 12.0
```

### Specifying the Pants Decomposition (`pants`)

A closed hyperbolic surface of genus $g \ge 2$ decomposes along $C = 3g - 3$ closed geodesic cuffs into $P = 2g - 2$ pairs of pants. In `&input`, the integer matrix `pants(1:3, 1:2g-2)` encodes this gluing graph one pair of pants per **column**:

- **Namelist syntax:** Write either one column per pair of pants (`pants(:, 1) = c1, c2, c3`, `pants(:, 2) = ...`), or a flat column-major list `pants(1:3, 1:P) = p1_c1, p1_c2, p1_c3, p2_c1, p2_c2, p2_c3, ...`, where each entry is a cuff ID in `1..3g-3` indexing `ell(c)` and `twist(c)`.
- **Topology rules** (validated at startup):
  - Every cuff ID `1..3g-3` must appear **exactly twice** across `pants(1:3, 1:2g-2)`.
  - Self-glued handles are valid: the same cuff ID may appear twice in a single column (for example `pants(:, 1) = 1, 2, 2` in the dumbbell example below).
  - The resulting graph (vertices = pants, edges = cuffs) must be connected.
- **Cyclic order & orientation:** The three cuff IDs `(c1, c2, c3)` in column `p` follow the **counterclockwise cyclic order** around the front right-angled hexagon of pants `p`:
  - **Cyclic rotations** `(c1, c2, c3)`, `(c2, c3, c1)`, and `(c3, c1, c2)` define the same oriented pair of pants — `hypermodes` automatically rotates each column cyclically to place its axis (paired or longest) cuff in slot 1.
  - **Non-cyclic swaps** (e.g. `(c1, c2, c3)` vs. `(c1, c3, c2)`) reverse the orientation of that pair of pants (swapping its front and back hexagons), which reverses twist orientation on its incident cuffs. For instance, the genus-2 theta graph sets `pants(:, 1) = 1, 3, 2` and `pants(:, 2) = 1, 2, 3` — opposite cyclic orders so that front-to-front gluing preserves orientation.
- **Twist convention & chart pairing (`chart_mode = 2`):** Each cuff `c` is glued front-to-front via $s_1 + s_2 \equiv \ell_c / 2 - \tau_c \ell_c \pmod{\ell_c}$ (`twist(c) = 0` aligns orthogeodesic seams, `±0.5` is a half-twist, and `±1` is a full twist). Under `chart_mode = 2`, distinct pants sharing non-self-glued cuffs are automatically paired greedily along the longest available cuffs into cylinder charts with no manual slot reordering required.

### Sample Input Files & Higher-Genus Examples

Ready-to-run sample inputs are provided in `examples/` (pass directly as `./hypermodes examples/<file>` from an output directory, or copy to `input.dat`):

- [examples/bolza_input.dat](examples/bolza_input.dat) — Genus-2 Bolza surface ($\lambda \in [0, 20]$).
- [examples/klein_quartic_input.dat](examples/klein_quartic_input.dat) — Genus-3 Klein quartic ($K_4$ pants decomposition, `chart_mode = 2`, $\lambda \in [0, 25]$).
- [examples/bring_input.dat](examples/bring_input.dat) — Genus-4 Bring's surface (triangular prism decomposition, `chart_mode = 2`, $\lambda \in [0, 15]$).
- [examples/buser_g8_s1_input.dat](examples/buser_g8_s1_input.dat) and [examples/buser_g8_s2_input.dat](examples/buser_g8_s2_input.dat) — Non-isometric isospectral genus-8 pair via Buser/Sunada $\mathrm{PSL}(2,7)$ Fano-plane Schreier graphs (`chart_mode = 2`, $\lambda \in [0.2, 1.5]$).

#### Genus-2 Dumbbell (self-glued handles)

```fortran
&input
task = 1
genus = 2
chart_mode = 2
ell(1:3) = 4.70863671144199, 3.0, 3.0
twist(1:3) = 0.0, 0.0, 0.0
pants(:, 1) = 1, 2, 2
pants(:, 2) = 1, 3, 3
N = 28, nb1 = 30, nr = 10
lam0 = 0.5, lam1 = 6.0, dlam1 = 0.005, dlam2 = 0.1
nsig = 4, nbi = 7, sig0 = 0.1, bisec = .true., tans = .true.
rtol = 1.0e-12, atol = 1.0e-12
/
```

#### Genus-3 Klein Quartic ($K_4$ Tetrahedral Marking)

```fortran
&input
task = 1
genus = 3
chart_mode = 2
ell(1:6)   = 3.93594624883033, 3.93594624883033, 3.93594624883033, &
             3.93594624883033, 3.93594624883033, 3.93594624883033
twist(1:6) = 0.375, 0.375, 0.375, 0.375, 0.375, 0.375
pants(:, 1) = 1, 2, 3
pants(:, 2) = 1, 5, 4
pants(:, 3) = 2, 4, 6
pants(:, 4) = 3, 6, 5
N = 28, nb1 = 24, nr = 10, nsig = 10
lam0 = 2.0, lam1 = 15.0, dlam1 = 0.005, dlam2 = 0.2, nbi = 7, sig0 = 0.05
bisec = .true., tans = .true., rtol = 1.0e-12, atol = 1.0e-12
/
```

## Tasks

All tasks will generate files `hexagon.dat` and `domain.dat` which contain the data of the fundamental domain. (see source code) `hexagon.dat` contains the centers and radii of the circles in the upper half space that describe the hexagon used to construct the fundamental domain.

### task=1

Will need only the input file `input.dat` and produces `sig.000` (with a `# lambda sigma_1 ...` header). If `bisec = .true.`, it also produces `eig.000` and prints a `Weyl check:` summary comparing the detected mode count against the leading Weyl estimate $(g - 1)(\lambda_1 - \lambda_0)$.

The format of both is as follows:

```
# lambda  sigma_1  sigma_2 ...
lambda mu_1 , mu2, ... , mu_nsig
```

If the first `mu_1`, ..., `mu_k` are very small this means that are k eigenvalues in a small interval around lambda (e.g. when the multiplicity is k).

From the data in `eig.000` the eigenvalues and their multiplicities can be read off. k very small singular values indicate multiplicity k. Note that other small singular values can also be there because of near eigenvalues. The distinction can be made by increasing N and has to be made manually at the current stage. In the future there should be an automatic procedure for this.

### task=2

Reads the eigenvalue list from `ouf2` (`eig` by default, automatically falling back to `eig2.000` then `eig.000` if `eig` is absent; blank lines and `#` comments are skipped).

And then it will produce the Fourier coefficients of the eigenvectors with respect to the basis used in the files `v.0001` .... These files will have the format:

```
m   value_1 values_2 ... value_k
.      .      .          .
.      .      .          .
```

where `value_k` is the m-th Fourier coefficient of the k-th eigenfunction with the eigenvalue in `eig`. All singular values below `sig0` will be interpreted as eigenfunctions so that should be made small enough for this task. It also automatically writes certified bounds and diagnostics to `ouf4` (`error_estimates` by default, with header `# lambda  err_1 ... err_nsig  mult  gap_ratio  gram_min  fine_ratio`) from the same SVD/LOBPCG solve without repeating the eigensolve.

### task=3

Reads `eig.000` (falling back to `eig` if absent; `#` comments are skipped), assuming initial estimates are within roughly `dlam1` — or walks downhill automatically (`1.5x` step growth up to 8 steps) to bracket shifted minima when `N` increases — and writes refined eigenvalues to `eig2.000` (with a `#` header). This is used after increasing N to obtain higher accuracy after a rough search with small N and maybe lower precision in the radial ODE solver.

### task=4

Reads the eigenvalue list from `ouf2` (`eig` by default, with automatic fallback to `eig2.000` then `eig.000`), and produces `error_estimates` containing full-$L^2(\Sigma)$ certified eigenvalue error bounds, independent interleaved fine-grid (`2*nb1 + 1`) seam verification, inferred multiplicity `mult`, spectral gap ratio `sigma_{m+1}/sigma_m`, minimum $L^2(\Sigma)$ Gram eigenvalue `gram_min`, and `fine_ratio` (`err_fine / err_colloc`), matching `task = 2` identically:

```
# lambda  err_1 ... err_nsig  mult  gap_ratio  gram_min  fine_ratio
```

If `mult == nsig`, `fine_ratio > 5` (with nontrivial fine residual), or `gram_min < 0.1`, warnings are written to `stderr`. Note that this estimate uses floating-point arithmetic without interval rounding bounds.

### task=5

Was developed for plotting the eigenfunctions. It will create the file `psi-data` that contains a list in an obvious format that maps eigenfunctions to eigenvalues.

The files `psi.0001`, `psi.0002`, ... contain ONB in each eigenspace as function values on a rectangular grid in the upper half space with length `dl` (in the input file).

The format is:

```
x  y  value_1 value_2 ...
.  .    .        .
.  .    .        .
```

where `value_k` is the k-th eigenvector evaluated at the point (x,y) in the upper half space. The value 0 is returned for points outside the fundamental domain.

If `twist1` is not equal to zero the function will be discontinuous at the imaginary axis. The data is suitable for import into Mathematica or Matlab where they can be used as interpolating functions for further use.

### task=6

Runs the full three-stage pipeline in a single invocation without manual intermediate steps:

1. **Coarse scan (`[task6 1/3]`):** Runs `task = 1` with reduced `N`, `nb1`, `nr`, `nbi`, and relaxed radial tolerances to bracket all candidate eigenvalues in `[lam0, lam1]` and write `sig.000` / `eig.000`.
2. **High-accuracy refinement (`[task6 2/3]`):** Runs `task = 3` on every detected bracket at target `N`, `nb1`, `nr`, and `nbi`, writing refined eigenvalues to `eig2.000`.
3. **Certified error bounds (`[task6 3/3]`):** Runs `task = 4` on `eig2.000`, emitting full-$L^2(\Sigma)$ certified bounds, fine-grid checks, `mult`, `gap_ratio`, and `gram_min` to `error_estimates`.

If no candidate eigenvalues are found in stage 1, stages 2–3 are skipped cleanly and header-only `eig2.000` / `error_estimates` files are written.

### task=7

Computes the spectral zeta function $\zeta_\Delta(s) = \sum_{\lambda_k > 0} \lambda_k^{-s}$ (and its meromorphic analytic continuation to all real $s \neq 1$, including the Casimir energy $s = -1/2$ and exact local spectral invariants at $s = 0, -1, -2, \dots$) from previously calculated Laplace–Beltrami eigenvalues via the Strohmaier–Uski Selberg heat-trace splitting (`arXiv:1110.2150`), and saves the numerical values together with per-$s$ truncation error estimates to `ouf6` (`zeta.dat` by default).

- **Inputs:** Reads eigenvalues and multiplicities from `ouf2` (`eig` by default, automatically falling back to `eig2.000` then `eig.000`). Automatically recognizes `eig.000`/`eig2.000` singular-value files (using gap-aware multiplicity inference), `error_estimates` files (reading the certified `mult` column), 2-column `(lambda, mult)` files, or 1-column eigenvalue lists. Only `genus` ($\ge 2$) and the eigenvalue file are required; Fenchel–Nielsen `pants`/`ell` arrays need not be supplied.
- **Argument grid:** Evaluates across the uniform grid `[s0, s1]` with step `ds` (default `s0 = -2.0`, `s1 = 4.0`, `ds = 0.5`; or explicit `s_vals(:)` in `&input`), cleanly skipping the simple pole at $s = 1$ (residue $g - 1$).
- **Splitting parameter & truncation error estimates:** When `zeta_t0 <= 0` (default), automatically selects the optimal splitting $t_0^*$ balancing the omitted eigenvalue tail and omitted closed-geodesic hyperbolic contribution ($\Delta K(t_0^*) = 0$); an explicit positive splitting may be supplied via `zeta_t0` / `--zeta-t0` (`--t0`). For each $s$, writes:

```
# s  zeta(s)  err_trunc  err_tail  err_hyp  t0
```

where `err_tail` is the leading Weyl spectral-tail estimate for omitted eigenvalues $\lambda > \lambda_{\max}$, `err_hyp` estimates the omitted small-$t$ closed-geodesic hyperbolic term from the trace discrepancy, and `err_trunc = err_tail + err_hyp` is the total truncation error estimate (identically `0` at $s = 0, -1, -2, \dots$).

Example (after running `task = 6` or `task = 1`):

```sh
./hypermodes examples/bolza_input.dat --task 7 --s0 -2.0 --s1 4.0 --ds 0.5 --ouf6 zeta.dat
```
