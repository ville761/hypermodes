# Hypermodes Architecture Analysis & Generalization Roadmap

This document analyzes the architecture, mathematical algorithms, numerical bottlenecks, implementation bugs, and higher-genus generalization path for `hypermodes` (a Fortran 90 implementation of the Strohmaier–Uski algorithm, `arXiv:1110.2150`, for computing Laplace–Beltrami eigenvalues and eigenfunctions on closed hyperbolic surfaces).

---

## 1. Architecture & Module Map

`hypermodes` uses a modular Fortran 90/95 design supporting both a fast symmetry-sector legacy genus-2 path and a general multi-chart domain decomposition engine for closed hyperbolic surfaces of arbitrary genus $g \ge 2$ (`MAX_GENUS = 20`):

| File | Responsibility |
| :--- | :--- |
| [src/params.f90](src/params.f90) | Defines working precision `WP`, `LAPACK_INT`, mathematical/machine constants, `fatal_error`, and higher-genus bounds (`MAX_GENUS = 20`, `MAX_PANTS = 38`, `MAX_CUFFS = 57`). |
| [src/main.F90](src/main.F90) | Parses `&input` from optional CLI filename argument or `input.dat` (including optional `genus`, `ell`, `twist`, `pants`, `chart_mode`, `svd_mode`), checks symmetry sectors / validates inputs, and dispatches to `task1`–`task5` (with MPI interval splitting in `task1`). |
| [src/tasks.f90](src/tasks.f90) | Workflow drivers: `task1` (adaptive spectral scan + Brent refinement up to `nsmax = 64`), `task2` (Fourier coefficients of eigenvectors), `task3` (list refinement), `task4` (a posteriori error bounds), `task5` (eigenfunction grid evaluation). |
| [src/surface.f90](src/surface.f90) | Surface geometry, basis assembly, and spectral linear algebra. Generic `init` dispatches to `init_legacy` (genus-2 symmetry-sector fast path) or `init_general` (Option A & B multi-chart engine using `surface_t`, `pants_geom_t`, `cuff_t`, `chart_t`, `seam_t`, `grid_chunk_t`). |
| [src/basis.f90](src/basis.f90) | Order-$P$ adaptive Taylor series radial solver in Fermi coordinate $r = \sinh \rho$: `rfun1` (parity-split legacy) and `rfun_chart_modes` (directional outward/inward + twice-iterated $2\times 2$ $L^2(C_k)$ Gram–Schmidt for one- or two-sided cylinder charts). |
| [src/fermi.f90](src/fermi.f90) | Upper half-plane $\mathbb{H}$ geometry: `rect2fermi`, `fermi2rect`, `vect2fermi`, `dderiv`, `dist`, `motion`, `move`, `project`, `unproject`. |
| [src/linalg.f90](src/linalg.f90) | LAPACK/BLAS wrappers (`subspace_svd` / `subspace_svd_rb` via $2n_2 \times n_2$ QR + `DGESDD`, `qr_r`, `qr0`, `rsvddcmp`, `tri_solve_upper`, `chol_factor_spd`, `chol_solve_spd`, `gemm_add`, `syrk_add`, `eigval`, `invmul`, `rlinsolve`) and OpenMP-safe workspace management. |
| [src/linalg_nolapack.f90](src/linalg_nolapack.f90) | Pure-Fortran linear algebra fallback implementing matching interfaces (`qr_r`, `subspace_svd`, `subspace_svd_rb`, `tri_solve_upper`, `chol_factor_spd`, `chol_solve_spd`, `gemm_add`, `syrk_add`, etc.) for non-LAPACK or quad-precision builds. |
| [src/util.f90](src/util.f90) | Gauss–Legendre quadrature (`gauss_legendre`), shell sort (`sort`), `brent_min_step`, `acosh`, `asinh`, `angle`, and interpolation helpers. |
| [Makefile](Makefile) & `make.inc*` | Build rules linking LAPACK/BLAS ([make.inc](make.inc), [make.inc_accelerate](make.inc_accelerate), [make.inc_homebrew](make.inc_homebrew)), plus test targets `test`, `test-unit`, `test-cli`, `test-bolza`, `test-klein`, `test-bring`. |
| [examples/](examples/) & [tests/](tests/) | Reference eigenvalue tables ([examples/bolza_eigen.dat](examples/bolza_eigen.dat), [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat), [examples/bring_eigen.dat](examples/bring_eigen.dat)), sample inputs ([examples/bolza_input.dat](examples/bolza_input.dat), [examples/klein_quartic_input.dat](examples/klein_quartic_input.dat), [examples/bring_input.dat](examples/bring_input.dat), [examples/buser_g8_s1_input.dat](examples/buser_g8_s1_input.dat), [examples/buser_g8_s2_input.dat](examples/buser_g8_s2_input.dat)), and automated unit/CLI/reference tests. |

### Execution Flow (`task1`–`task5`)

```mermaid
flowchart LR
    In["input.dat (FN params, N, nb1, nr, ...)"] --> Main["main.F90 (twist flip + MPI split)"]
    Main --> Tasks["tasks.f90 (task1..task5)"]
    Tasks --> Init["surface::init -> genpoints -> gethexagon"]
    Init --> Eval["getAB(lam) -> basis::fz -> ODEPACK DLSODA"]
    Eval --> LinAlg["getrelsingval / writeevec / writeerror / plot (QR + SVD)"]
    LinAlg --> Out["sig.000, eig.000, v.NNNN, error_estimates, psi.NNNN"]
```

---

## 2. Algorithms Used

### 2.1 Single-Chart Genus-2 Fundamental Domain & Cylinder Expansion
In genus 2, cutting along three disjoint simple closed geodesics $(\ell_1, \ell_2, \ell_3)$ yields **two isometric pairs of pants** ($Y_R, Y_L$). In `surface::genpoints` ([surface.f90:272-677](surface.f90#L272-L677)):
1. Hyperbolic trigonometry (Buser Theorem 2.4.1) computes the remaining three sides $(a, b, c)$ of a right-angled hexagon with alternating sides $(\ell_1/2, \ell_2/2, \ell_3/2)$.
2. `gethexagon` places this hexagon in the upper half-plane $\mathbb{H}$ with side $\ell_1/2$ along the imaginary axis $[i, i e^{\ell_1/2}]$ and side $a$ along the unit circle.
3. Reflecting across the unit circle ($z \mapsto 1/\bar{z}$) creates the right-hand octagon $Y_R$; reflecting across the imaginary axis ($z \mapsto -\bar{z}$) creates $Y_L$, forming a 12-gon fundamental domain.

Because both pairs of pants meet along $\ell_1$ (the imaginary axis), a **single** hyperbolic cylinder expansion around $\ell_1$ covers the entire fundamental domain:

$$u(r, t) = \sum_{m=-N}^{N} \left( c_m^{-} F_m^{-}(r) + c_m^{+} F_m^{+}(r) \right) e^{2\pi i m t / \ell_1}, \qquad n_2 = 2(2N + 1)$$

where $(r, t)$ are Fermi coordinates ($r = \sinh \rho$, with $\rho$ the signed hyperbolic distance from the imaginary axis and $t = \log |z|$). The first twist $\tau_1$ is applied analytically on the left half via $e^{2\pi i m \tau_1}$ ([surface.f90:1435-1450](surface.f90#L1435-L1450)), so continuity across $\ell_1$ holds identically.

### 2.2 Radial Basis via ODE Integration
For each $m = 0, \dots, N$ and parity (`iflag = 0` Dirichlet / antisymmetric at $r=0$; `iflag = 1` Neumann / symmetric), `basis::rfun1` ([basis.f90:108-222](basis.f90#L108-L222)) sorts $|r|$ across all boundary and normalization points and integrates

$$-\frac{d}{dr}\!\left((1 + r^2) F'(r)\right) + \left(\frac{4\pi^2 m^2}{\ell_1^2(1 + r^2)} - \lambda\right) F(r) = 0$$

from $r = 0$ upward using `DLSODA` with an analytical Jacobian (`jac`). Parity at $r < 0$ is handled by flipping signs of $p$ (`iflag == 0`) or $dp$ (`iflag /= 0`) in `basis::fz` ([basis.f90:71-79](basis.f90#L71-L79)).

### 2.3 Subspace-Angle (Betcke–Trefethen / Strohmaier–Uski) Eigenvalue Criterion
In `surface::getAB` ([surface.f90:1327-1610](surface.f90#L1327-L1610)), gluing conditions are enforced along the remaining boundaries (the internal pants seam of length $b$, and the twisted cuffs $\ell_2, \ell_3$) using quadrature weights $\sqrt{w_i}$:
- $A \in \mathbb{R}^{n_1 \times n_2}$: weighted differences of $u$, $\partial_n u$, and (when `tans = .true.`) $\partial_\tau u$ across identified boundary pairs.
- $B \in \mathbb{R}^{2n_1 \times n_2}$: weighted boundary values on each side individually.
- Column normalization: each basis mode is divided by its $L^2$ norm over an inscribed cylinder $[0, r_c] \times [0, \ell_1]$ computed by spline integration of $|F_m^\pm(r)|^2$ ([surface.f90:1585-1596](surface.f90#L1585-L1596)).
- `toreal` converts the complex Fourier basis $e^{\pm 2\pi i m t / \ell_1}$ into a real $\cos/\sin$ basis (`Amatr`, `Bmatr`).

`getrelsingval` ([surface.f90:679-707](surface.f90#L679-L707)) forms the economy QR decomposition

$$M = \begin{pmatrix} A \\ B \end{pmatrix} = Q R, \qquad Q = \begin{pmatrix} Q_1 \\ Q_2 \end{pmatrix} \in \mathbb{R}^{3n_1 \times n_2},$$

and computes the smallest singular values $\sigma_1 \le \dots \le \sigma_{\text{nsig}}$ of $Q_1 = Q(1:n_1, :)$. Zeros/sharp minima of $\sigma_1(\lambda)$ identify eigenvalues, and the number of near-zero singular values estimates multiplicity.

### 2.4 Adaptive Scan & Root Refinement
- `task1` ([tasks.f90:113-126](tasks.f90#L113-L126)) steps $\lambda$ adaptively by $\Delta\lambda = \max\!\left(\text{dlam1},\, \sqrt{\lambda + 1}\,\sigma_1(\lambda)\,\text{dlam2}\right)$.
- Local minima with $\sigma_1 < \text{sig0}$ are refined in `task1` ([tasks.f90:142-174](tasks.f90#L142-L174)) and `task3` ([tasks.f90:363-393](tasks.f90#L363-L393)) using a two-sided regula-falsi bracket update across $(x_1, x_2, x_3)$ for `nbi` iterations.

### 2.5 Green's Formula Normalization & A Posteriori Error Bounds
- `writeevec` ([surface.f90:788-845](surface.f90#L788-L845)) and `plot` ([surface.f90:1042-1099](surface.f90#L1042-L1099)) compute the $L^2(\Sigma)$ norm and Gram matrix of degenerate eigenspaces from boundary data alone via Green's identity:

$$\langle u, v \rangle_{L^2(\Sigma)} = \int_{\partial \mathcal{F}} \left( u \, \partial_\lambda \partial_n v - \partial_n u \, \partial_\lambda v \right) ds,$$

where $\partial_\lambda$ is approximated by forward finite differences with $\Delta\lambda = 1000\,\lambda\sqrt{\epsilon}$ and the boundary pairing is tracked via `(sympl, dsympl)`.
- `writeerror` ([surface.f90:949](surface.f90#L949)) computes the rigorous error bound proportional to $(33/L^2 + 6/L + 1) \|A w\|_2 / \|w\|_2$, where $L$ estimates the minimal distance between non-adjacent domain sides.

---

## 3. Efficiency Improvements

### 3.1 Replace `DLSODA` in $r$-Coordinates with a Schrödinger-Form / Special-Function Solver
Changing to geodesic distance $\rho = \operatorname{arsinh}(r)$ and substituting $G(\rho) = \sqrt{\cosh \rho}\,F(\rho)$ eliminates the $(1+r^2)$ factor and first-derivative term:

$$G''(\rho) + \left( \lambda - \frac{1}{4} - \frac{\mu^2 + 1/4}{\cosh^2 \rho} \right) G(\rho) = 0, \qquad \mu = \frac{2\pi m}{\ell_1}.$$

- **Chebyshev / Piecewise Spectral Collocation**: On $[0, \rho_{\max}]$, this smooth, linear, non-stiff ODE can be solved with a Chebyshev spectral solver or high-order explicit integrator (e.g., DOP853 / Magnus), avoiding `DLSODA`'s Jacobian and stiff/non-stiff switching overhead. Evaluating at arbitrary boundary and grid points then becomes an $O(1)$ Clenshaw evaluation without sorting points or restarting the ODE solver.
- **High-$\lambda$ regime ($\lambda > 2000$)**: Using the phase-function method (Bremer) or hypergeometric ${}_2F_1$ / conical Legendre series in $u = \tanh^2\rho \in [0, 1)$ plus uniform asymptotics removes the breakdown noted in [README.md](README.md#L27).
- **Parallelism**: The $2(N+1)$ radial ODE solves per $\lambda$ are independent and trivially parallelizable with OpenMP.

### 3.2 Eliminate the $3n_1 \times n_2$ `DORGQR` and Shrink SVD to $n_2 \times n_2$
Currently, `getrelsingval` ([surface.f90:697-702](surface.f90#L697-L702)), `writeevec`, `writeerror`, and `plot` stack `ABmat(3*n1, n2)`, run `DGEQRF` + `DORGQR` (materializing all $3n_1$ rows of $Q$ even though $Q(n_1+1:3n_1, :)$ is never read), and run `DGESVD` on $Q_1 \in \mathbb{R}^{n_1 \times n_2}$.

**Exact algebraic reduction**:
1. Factor $A = Q_A R_A$ and $B = Q_B R_B$ via `DGEQRF` *without* calling `DORGQR` (never forming $Q_A$ or $Q_B$).
2. Stack the two small $n_2 \times n_2$ upper-triangular factors and run thin QR on the $2n_2 \times n_2$ matrix:
   $$\begin{pmatrix} R_A \\ R_B \end{pmatrix} = \begin{pmatrix} \tilde{Q}_1 \\ \tilde{Q}_2 \end{pmatrix} R.$$
3. Since $\operatorname{diag}(Q_A, Q_B)$ is orthogonal, $\tilde{Q}_1 \in \mathbb{R}^{n_2 \times n_2}$ has the **exact same singular values and right singular vectors** as $Q_1 = Q(1:n_1, :)$.
4. Replace `DGESVD` with `DGESDD` (divide-and-conquer, typically 2–5$\times$ faster) and hoist LAPACK workspace allocations out of the $\lambda$-loop.

### 3.3 Build `Amatr` and `Bmatr` Directly in Real Arithmetic
`getAB` ([surface.f90:1350-1606](surface.f90#L1350-L1606)) allocates over 10 complex $n_b \times n_2$ arrays, evaluates `exp(twopi*iu*m*t/ell)` up to 6 times per $m$ in `basis::fz` ([basis.f90:88-100](basis.f90#L88-L100)), and then converts everything to real via `toreal`. Building real $\cos(2\pi m t / \ell_1)$ and $\sin(2\pi m t / \ell_1)$ directly via angle-addition recurrence (with $\tau_1$ acting as a $2\times 2$ rotation on each mode pair) cuts memory traffic and trigonometric evaluations by $>2\times$.

### 3.4 Replace Broken Even-Node Simpson Quadrature with Gauss–Legendre / Periodic Trapezoidal Quadrature
In `getAB` ([surface.f90:1354-1392](surface.f90#L1354-L1392)), `nzbi`, `nzb2/2`, and `nzb3` are **even**, whereas Simpson's rule requires an **odd** number of nodes. As a result, `do ib = 2, n-2, 2` generates weights `(1, 2, 4, 2, ..., 4, 1)`, missing a `4` weight and leaving an $O(h)$ quadrature error at the endpoint (also, weights are reallocated on every $\lambda$ call instead of computed once in `init`).

Replacing uniform points + Simpson with **Gauss–Legendre quadrature** on each smooth geodesic segment (or the **periodic trapezoidal rule** on closed cuffs $\ell_2, \ell_3$) gives exponential convergence and allows a 2–4$\times$ smaller `nb1` (reducing both $n_1$ and ODE cost).

### 3.5 Faster Minimum-Finding & Dynamic Load Balancing
- Each regula-falsi iteration in `task1` and `task3` evaluates `getrelsingval` twice (`x4` and `x5`) and discards one, plus runs one extra redundant call after the loop ([tasks.f90:142-180](tasks.f90#L142-L180), [tasks.f90:363-394](tasks.f90#L363-L394)). Fitting a **quadratic to $\sigma_1(\lambda)^2$** (or Brent / inverse parabolic interpolation) requires 1 evaluation per step, handles non-zero truncation floors $\sigma_1(\lambda_*) > 0$ cleanly, and roughly halves evaluations per eigenvalue.
- Static equal-width MPI splitting of $[\lambda_0, \lambda_1]$ in [main.F90:165-171](main.F90#L165-L171) is load-imbalanced because step density and ODE cost both grow with $\lambda$. Dynamic scheduling (OpenMP `schedule(dynamic)` or MPI master–worker over small sub-intervals) balances load and extends parallelism to `task2`–`task5`.

### 3.6 Exploit Discrete Symmetries
Every genus-2 surface is hyperelliptic (has an isometric involution), and surfaces with twists $\tau_i \in \{0, \frac{1}{2}\}$ admit additional reflection symmetries. Splitting the basis into even/odd symmetry sectors halves or quarters $n_2$ ($4\times$–$8\times$ faster $O(n_2^3)$ linear algebra) and separates degenerate eigenspaces automatically.

---

## 4. Concrete Bugs & Pitfalls Found

| Severity | Location | Issue |
| :--- | :--- | :--- |
| **High** | [linalg.f90:146, 214, 316, 408, 497, 586, 676, 738, 802, 1006, 1037, 1120](linalg.f90#L146) | **LAPACK ILP64 vs LP64 mismatch**: `m, n, info, lwork, lda` are declared `integer*8` (matching `-lmkl_intel_ilp64` in [make.inc_ifort](make.inc_ifort#L24)), which corrupts arguments or segfaults against standard 32-bit LP64 LAPACK ([make.inc](make.inc), [make.inc_homebrew](make.inc_homebrew)). |
| **Medium** | [surface.f90:1363-1388](surface.f90#L1363-L1388) | **Simpson node-parity bug**: `nzbi`, `nzb2/2`, and `nzb3` are even, producing `(1, 2, 4, ..., 4, 1)` weights whose sum is $(n - 1 - \frac{1}{3})h$ instead of $(n-1)h$. |
| **Medium** | [linalg.f90:449](linalg.f90#L449), [linalg.f90:538](linalg.f90#L538) | **Wasted $m \times m$ allocation**: `rsvddcmpc` and `rsvddcmpr` allocate `u2(ldu, m)` even though they call `ZGESVD`/`DGESVD` with `JOBU = 'N'` (`u2(1,1)` with `ldu = 1` suffices). |
| **Medium** | [tasks.f90:400](tasks.f90#L400) | **Stale `lam` in `task3`**: When refinement fails (`else` branch), `write(99,fm2) lam, ...` prints the *previous* loop iteration's `lam` instead of `s0(3*i-1, 1)`. |
| **Low** | [surface.f90:943-950](surface.f90#L943-L950) | **Duplicate triangular solve**: `writeerror` calls `rlinsolve(Rmat, v(:,j), w(:,j))` twice in consecutive loops. |
| **Low** | [surface.f90:104](surface.f90#L104) | **Single-precision `LL`**: `real :: LL` lacks `(WP)` precision specifier. |
| **Low** | [surface.f90:1000](surface.f90#L1000) | **Shadowing keyword**: `plot` declares an unused local array literally named `integer`. |
| **Low** | [surface.f90:1645-1686](surface.f90#L1645-L1686) | **Unnecessary bisection**: `gethexagon` uses bisection to solve for `s2`, which has the closed-form value $s_2 = \exp(\ell_1 / 2)$ (since `corners(1) = i`, `corners(6) = i*s2`, and $\operatorname{dist}(i, i s_2) = \log s_2 = \ell_1/2$). |

---

## 5. Generalizing to Higher Genus Surfaces ($g \ge 2$)

### 5.1 Why the Genus-2 Approach Does Not Directly Generalize
A closed hyperbolic surface $\Sigma_g$ of genus $g \ge 2$ has area $4\pi(g - 1)$ and decomposes into:
- $P = 2g - 2$ **pairs of pants**, glued along
- $C = 3g - 3$ **simple closed geodesics** with Fenchel–Nielsen parameters $\{(\ell_c, \tau_c)\}_{c=1}^{3g-3}$ and a **pants-gluing graph** (a 3-regular multigraph with $2g - 2$ vertices and $3g - 3$ edges; e.g., 2 topologies at $g = 2$, 5 at $g = 3$).

The current code relies on a coincidence of the genus-2 "theta" graph: there are only two pairs of pants, so they are isometric and share cuff $\ell_1$, allowing **one** cylinder expansion to cover $\Sigma_2$. For $g \ge 3$:
- A single cylinder cannot cover more than two adjacent pants without self-overlap or exponentially large $r = \sinh \rho$ (causing radial modes $F_m(r)$ to blow up and destroying matrix conditioning).
- Likewise, a single geodesic disk on a $4g$-gon fundamental domain has circumradius $\ge \operatorname{arcosh}(2g - 1) \sim \log(4g)$, which also becomes poorly conditioned as $g$ grows or cuffs stretch.

### 5.2 Implemented Multi-Chart Domain Decomposition (Options A & B)
Multi-chart generalization is implemented in [surface.f90](surface.f90) (`init_general`, `assemble_multi_chart`, `solve_multi_modes`) alongside directional radial bases in [basis.f90](basis.f90) and block-compressed SVD in [linalg.f90](linalg.f90):

| Chart Strategy | # Charts $K$ | Implemented Behavior |
| :--- | :---: | :--- |
| **Option A (`chart_mode = 1`)** | $2g - 2$ | One one-sided cylinder chart ($r_{\min} = 0$, longest local cuff placed in slot 1 as $\ell_{\text{ref}}$) per pair of pants. Handles arbitrary cubic multigraphs including self-glued handles and bridges. |
| **Option B (`chart_mode = 2`)** | $g - 1$ (bridgeless) | Greedy descending-length matching over non-self-loop cuffs pairs adjacent pants $(p_R, p_L)$ across a shared cuff into a two-sided cylinder chart on $[-r_c, r_c]$; any remaining unpaired or self-looped pants fall back cleanly to Option A charts. |
| **Option C (Future / Optional)** | $4g - 4$ | Geodesic-disk hexagon charts with conical modes paired to collar cylinder charts for extreme thin cuffs ($\ell_c \ll 1$). |

Key algorithmic details in the implemented multi-chart solver:
1. **Directional radial basis (`basis::rfun_chart_modes`)**: Integrates the radial ODE outward ($[0, r_{\max}]$) and, when `r_min < 0`, backward ($[r_{\min}, 0]$) via `rfun_interval_taylor` with adaptive `1.0e-50`/`1.0e50` rescaling at `1.0e+-60` thresholds, then orthonormalizes $(F_m^{(1)}, F_m^{(2)})$ over the chart's collar quadrature $C_k$ (`[-rc, 0] U [0, rc]` for paired charts, `[0, rc]` for Option A) using twice-iterated $2 \times 2$ $L^2(C_k)$ Gram–Schmidt. Because Option A leaves the $r = 0$ cuff discretized over its full $[0, \ell_{\text{ref}}]$ period, Option A requires `nb1 > N` (versus `nb1 > N/2` for legacy and pure Option B).
2. **Option B $\operatorname{PSL}(2, \mathbb{R})$ chart pairing (`apply_left_half_transform`)**: On paired charts, the shared cuff sits in local slot 1 (`r = 0`) of both `pants_r` and `pants_l`, and is omitted from the discretized seam list. All boundary points and `(r, t)` derivative vectors belonging to `pants_l` undergo $z \mapsto -e^\delta / z$ ($\delta = (\tau_{\text{ref}} - \tfrac{1}{2})\ell_{\text{ref}}$, $r \mapsto -r$, $t \mapsto -t + \delta$, $(n_r, n_t) \mapsto (-n_r, -n_t)$) before entering the shared chart, while `scan_pants_grid_half` / `setgrid_multi` sample both halves uniformly for `task = 5`.
3. **Canonical seam gluing & topology validation (`validate_and_build_topology`)**: Each pair of pants uses cyclic counterclockwise local cuff order; internal `b`-seams reflect via `reflect_unit_circle`, and external cuffs glue front-to-front with $s_2 \equiv \tfrac{\ell_c}{2} - \tau_c \ell_c - s_1 \pmod{\ell_c}$. Incidence counts (`2` per cuff), index bounds, and BFS connectedness across pants are enforced at `init_general`.

### 5.3 Linear Algebra Scaling, Green's Identity & Error Bounds
With $K$ charts and $N_{\text{col}} = \sum_{k=1}^K n_{2,k} = O(gN)$ columns:

1. **Block-diagonal $B$ and dense/sparse SVD modes (`svd_mode = 0, 1, 2`)**:
   Each chart $k$ computes its own boundary QR factor $B_k = Q_{B,k} R_{B,k}$ via `qr_r`.
   - **Dense path (`svd_mode = 1`, `linalg::subspace_svd_rb`)**: Stacks $\begin{pmatrix} R_A \\ R_B \end{pmatrix}$ into $2N_{\text{col}} \times N_{\text{col}}$ QR + `DGESDD` without forming large $Q$ factors.
   - **Block-sparse preconditioned LOBPCG path (`svd_mode = 2`, auto when `ncharts >= 4` and $N_{\text{col}} > 500$, `solve_multi_modes_sparse`)**: Stores only the two seam blocks $(A_{s,1}, A_{s,2})$ per seam (`seam_block_t`) and per-chart $R_{B,k}$, applying $\tilde{A} = A\,\operatorname{blkdiag}(R_{B,k}^{-1})$ and $\tilde{A}^T$ via `DTRSM` + `DGEMM` without forming dense $A$. A Block-Jacobi Cholesky preconditioner $H_{kk} + \mu I = U_k^T U_k$ ($H_{kk} = R_{B,k}^{-T} (\sum_{s \ni k} A_{s,k}^T A_{s,k}) R_{B,k}^{-1}$) accelerates convergence, while an SVD-based Rayleigh–Ritz projection (`qr_r(AZ)` + `rsvddcmp`) preserves accuracy down to near-zero eigenvalues without squaring $\tilde{\sigma}_j$, with locking, stagnation stabilization, and automatic fallback to dense `subspace_svd_rb`. Singular values map exactly via $\sigma_j(Q_1) = \tilde{\sigma}_j / \sqrt{1 + \tilde{\sigma}_j^2}$. On the genus-8 Buser $\mathrm{PSL}(2,7)$ surface (`N_col = 1022` at `N = 36`), sparse LOBPCG achieved a `5.50x` speedup over dense SVD across `[0.2, 1.5]` (`4.52s` vs `24.85s`) while matching eigenvalues to `< 3e-12`.
2. **Global Green's formula normalization (`compute_orthonormal_modes_multi`)**:
   Summing the outward normal/Dirichlet traces across all discretized seams $\sum_s \int_s \left( -u_1 \partial_\lambda \partial_{n_2} v_2 + \partial_{n_1} u_1 \partial_\lambda v_2 \right) ds$ (equivalently summing each closed $\partial \Omega_k$ boundary because outward normals and tangents on glued sides are opposite) produces the exact global $L^2(\Sigma_g)$ Gram matrix for `task = 2` and `task = 5`.
3. **Error estimates (`compute_error_multi`) & spectral density**:
   Disjoint collar normalization $C_k \subset \Omega_k$ preserves $\|u\|_{L^2(\Sigma_g)}^2 \ge \sum_k \|u_k\|_{L^2(C_k)}^2$, using global minimum side separation $L = \min_k L_k$. Up to `nsmax = 64` singular values are tracked to handle high-symmetry degeneracies and clustered modes.

### 5.4 Implemented Fortran Derived Types
Multi-chart state lives inside `surface_t` in [surface.f90](surface.f90):

- `pants_geom_t`: cuff IDs, local permutation (`perm`, `inv_perm`), sorted cuff lengths `L_abc(1:3)`, right-angled hexagon parameters `(a, b, c)`, geometry (`centres`, `corners`, `radii`, `sides`), `chart_id`, and `is_left_half`.
- `cuff_t`: `length`, `twist`, endpoints `pants_id(1:2)`, `slot_id(1:2)`, and `is_paired_axis`.
- `chart_t`: `pants_r`, `pants_l`, `paired_cuff`, `is_paired`, `ell_ref`, `tau_ref`, `N_k`, `n2`, column range `(col_start, col_end)`, boundary coordinates `(zb, rb, tb, normals_rt, tangents_rt)`, two- or one-sided collar quadrature `(rp, wrp, rs_all, ix_all)`, and Fourier tables `(cos_b, sin_b)`.
- `seam_t`: `(chart1, chart2, npts, a_row_start, idx1, idx2, b_row1, b_row2, sqrt_w)` representing both internal `b`-seams and non-axis cuff seams identically.
- `surface_t` & `grid_chunk_t`: container for topology/geometry and side-by-side upper-half-plane plotting grids (`multi_grid(:)`).
- Legacy genus-2 compatibility is preserved seamlessly through the generic `interface init` overloading `init_legacy` and `init_general`.

### 5.5 Validation Coverage
All milestones below are automated and passing on branch `higher-genus`:
1. **Genus-2 Bolza consistency (`Option A` & `Option B` vs legacy)**: Reproduces Bolza eigenvalues ($\lambda_1 \approx 3.838887$, mult 3; $\lambda_2 \approx 5.353601$, mult 4) and OpenMP determinism in [tests/test_unit.f90](tests/test_unit.f90) and [tests/test_cli.py](tests/test_cli.py).
2. **Self-glued handle isometry (Dumbbell vs Theta)**: Matches all low-lying eigenvalues and multiplicities between the self-glued genus-2 dumbbell (`pants = [1,2,2], [1,3,3]`) and isometric theta surface (`[1,3,2], [1,2,3]`) under both `chart_mode = 1` and `2`.
3. **Genus-3 Klein quartic benchmark**: Matches $\lambda_1 \approx 2.677933$ (mult 8) between Option A and B in `make test`, and validates all 28 eigenvalues (sum multiplicity 197, up to $\lambda \approx 96.9$) against [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat) via `make test-klein`.
4. **Genus-4 Bring's surface benchmark**: Triangular-prism `chart_mode = 2` decomposition matches all 19 eigenvalues (sum multiplicity 96, up to $\lambda \approx 31.4$) in [examples/bring_eigen.dat](examples/bring_eigen.dat) via `make test-bring`, with ground-state smoke test ($\lambda_1 \approx 1.91690$, mult 6) in `make test`.
5. **Genus-5 & Genus-8 higher-genus tests**: 4-sheeted cube-graph ($Q_3$) cover of the Bolza surface at $g = 5$ verifies exact pullback of Bolza eigenvalues to $< 10^{-6}$, and the Buser/Sunada $\mathrm{PSL}(2,7)$ Fano-plane Schreier pair at $g = 8$ verifies strict numerical isospectrality between non-isometric point- and line-stabilizer surfaces as well as agreement between `svd_mode = 1` (dense) and `svd_mode = 2` (sparse LOBPCG).
