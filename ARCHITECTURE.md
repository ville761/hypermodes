# Hypermodes Architecture Analysis & Generalization Roadmap

This document analyzes the architecture, mathematical algorithms, numerical bottlenecks, implementation bugs, and higher-genus generalization path for `hypermodes` (a Fortran 90 implementation of the Strohmaier–Uski algorithm, `arXiv:1110.2150`, for computing Laplace–Beltrami eigenvalues and eigenfunctions on closed hyperbolic surfaces).

---

## 1. Architecture & Module Map

The codebase (~4,500 LOC excluding bundled `ODEPACK`) has a procedural/module-state design built around a single genus-2 surface:

| File | Responsibility |
| :--- | :--- |
| [params.f90](params.f90) | Defines working precision `WP = kind(1.0D0)` and mathematical/machine constants (`pi`, `twopi`, `eps`, `prec`). |
| [main.F90](main.F90) | Parses the `input` namelist from `input.dat`, applies Peter Buser's twist convention (`t2 -> 1 - t2`, `t3 -> 1 - t3`), and dispatches to `task1`–`task5`. Coarse-grained MPI (`#if MPI==1`) exists only in `task1`, dividing $[\lambda_0, \lambda_1]$ evenly across ranks. |
| [tasks.f90](tasks.f90) | Workflow drivers: `task1` (adaptive spectral scan + bisection/regula-falsi), `task2` (Fourier coefficients of eigenvectors), `task3` (refining a candidate list), `task4` (a posteriori error bounds), `task5` (evaluating eigenfunctions on a Euclidean grid). |
| [surface.f90](surface.f90) | Monolithic core (1,852 lines). Holds **module-level global state** for one genus-2 surface: Fenchel–Nielsen parameters, 12-gon boundary points/normals/tangents, segment index maps (`izb2`, `izb3`, `izbi`, `izbir`), matrices `Amat`/`Bmat`/`Amatr`/`Bmatr`, symplectic maps `sympl`/`dsympl`, and plotting grid state. |
| [basis.f90](basis.f90) | Evaluates hyperbolic cylinder basis functions and derivatives in Fermi coordinates $(r = \sinh \rho, t)$ by integrating the radial ODE with `DLSODA` (`ODEPACK`). |
| [fermi.f90](fermi.f90) | Upper half-plane $\mathbb{H}$ geometry: `rect2fermi`, `fermi2rect`, `jacobi`, `vect2fermi`, `dderiv`, `dist`, `motion`, `move`, `project`, `unproject`. |
| [linalg.f90](linalg.f90) | LAPACK wrappers (`DGEQRF`/`DORGQR`, `DGESVD`, `ZGEQRF`/`ZUNGQR`, `ZGESVD`, `ZGESDD`, `ZHEEV`, `ZGEEV`, `ZGESV`) and custom `rlinsolve`/`norm`/`gramschmidt`. |
| [linalg_nolapack.f90](linalg_nolapack.f90) | Pure-Fortran linear algebra fallback used on Windows or for quadruple precision (`ifort -double-size 128`). |
| [util.f90](util.f90) | Shell sort (`sort`), cubic spline interpolation/quadrature (`spline`, `fderiv`), `acosh`, `asinh`, `linspace`, `polyfit`. |
| [Makefile](Makefile) & `make.inc*` | Build rules linking `ODEPACK/odepack.a` and BLAS/LAPACK ([make.inc](make.inc), [make.inc_homebrew](make.inc_homebrew), [make.inc_gfortran](make.inc_gfortran), [make.inc_ifort](make.inc_ifort), [make.inc_g95](make.inc_g95)). |
| [test/](test/) | Bolza surface reference configuration ([test/input.dat](test/input.dat), [test/domain.dat](test/domain.dat), [test/hexagon.out](test/hexagon.out), [test/eig.000](test/eig.000), [test/sig.000](test/sig.000)). |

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

### 5.2 Multi-Chart Domain Decomposition (DDM-MPS)
The natural generalization that preserves the subspace-angle criterion, Green's formula normalization, and rigorous error estimates is a **multi-chart domain decomposition** into $K$ local charts $\Omega_1, \dots, \Omega_K$ of bounded diameter, enforcing $C^1$ continuity across all gluing seams:

| Chart Strategy | # Charts $K$ | Local Basis per Chart | Tradeoffs |
| :--- | :---: | :--- | :--- |
| **A. One cylinder per pair of pants** | $2g - 2$ | Cylinder $(F_m^\pm(r) e^{2\pi i m t / \ell_{\text{ref}}})$, $2(2N_k + 1)$ modes | Works for **all** pants graphs (including self-glued handles/bridges). Directly reuses `basis.f90`. Choose each pants' longest cuff as $\ell_{\text{ref}}$ to minimize $r_{\max}$. |
| **B. Paired-pants cylinders** | $g - 1$ (bridgeless) | Cylinder spanning 2 pants across a shared cuff | Halves chart count and **reduces identically to the current genus-2 code** at $g = 2$. Unpaired pants (on bridges) fall back to Option A. |
| **C. One geodesic disk per hexagon** | $4g - 4$ | Polar conical modes $P_{-1/2 + i\kappa}^{|m|}(\cosh\rho) e^{im\theta}$, $2N_k + 1$ modes | Smallest $\rho_{\max}$ per chart (hexagon circumradius $\ll$ octagon $r$-span) and no internal pants seam. Can be paired with cylinder collar charts when any cuff is thin ($\ell_c \ll 1$). |

**Recommended path**: Implement **Option A** first (with optional **Option B** pairing) because it reuses the existing Fermi-coordinate + radial-ODE infrastructure and handles arbitrary 3-regular pants graphs uniformly. Option C can be added later as a second chart type under the same seam-gluing interface for extreme thin-cuff or high-$g$ regimes.

### 5.3 Linear Algebra Scaling with Genus $g$
With $K$ charts and $N_{\text{col}} = \sum_{k=1}^K n_{2,k} = O(gN)$ columns:

1. **Block-diagonal $B$ and pre-compression**:
   Since boundary data of chart $k$ depends only on its own coefficients $c^{(k)}$, $B = \operatorname{blkdiag}(B_1, \dots, B_K)$ is strictly block-diagonal. Each $B_k$ can be QR-factored **independently in parallel**: $B_k = Q_{B,k} R_{B,k}$ ($O(g)$ cost). Setting $\tilde{c}_k = R_{B,k} c^{(k)}$ gives $\|B c\|_2 = \|\tilde{c}\|_2$, and the subspace-angle singular values satisfy the exact identity

   $$\sigma_j(Q_1) = \frac{\tilde{\sigma}_j}{\sqrt{1 + \tilde{\sigma}_j^2}}, \qquad \text{where } \tilde{\sigma}_j = \sigma_j\!\left(A \, \operatorname{blkdiag}\!\left(R_{B,1}^{-1}, \dots, R_{B,K}^{-1}\right)\right).$$

   - For moderate genus ($g = 3, 4$, $N_{\text{col}} \lesssim 1000$), stacking $\begin{pmatrix} R_A \\ \operatorname{blkdiag}(R_{B,k}) \end{pmatrix}$ in dense LAPACK (`DGESDD`) is simple and avoids inverting $R_{B,k}$.
   - For larger genus ($g \ge 5$), $\tilde{A} = A\,\operatorname{blkdiag}(R_{B,k}^{-1})$ remains **block-sparse** (each seam couples at most 2 charts), enabling iterative smallest-singular-value solvers (`ARPACK` / Lanczos / `LOBPCG` on $\tilde{A}^T \tilde{A}$).

2. **Green's formula normalization (`task2`, `task5`)**:
   Summing the boundary symplectic form over all $K$ chart boundaries gives the exact global $L^2(\Sigma_g)$ inner product:
   $$\langle u, v \rangle_{L^2(\Sigma_g)} = \sum_{k=1}^{K} \int_{\partial \Omega_k} \left(u_k \partial_\lambda \partial_{n_k} v_k - \partial_{n_k} u_k \partial_\lambda v_k\right) ds.$$

3. **Error estimates (`task4`)**:
   Each chart $k$ normalizes its columns on an inscribed collar/disk $C_k \subset \Omega_k$. Because the $C_k$ are disjoint, $\sum_k \|u_k\|_{L^2(C_k)}^2 \le \|u\|_{L^2(\Sigma_g)}^2$, and the quasimode bound remains valid using $L = \min_k L_k$.

4. **Spectral density (`task1`)**:
   By Weyl's law, $N(\lambda) \sim (g - 1)\lambda$, so mean level spacing scales as $1/(g - 1)$. `dlam1` should scale proportionally as $1/(g-1)$, `nsig` should increase, and tracking $\sigma_1, \dots, \sigma_k$ (not only $\sigma_1$) helps avoid missing clustered eigenvalues.

### 5.4 Proposed Fortran Derived-Type Refactor
Replace the global arrays in [surface.f90](surface.f90) with explicit data structures:

- `cuff_t`: `length`, `twist`, endpoints `(pants1, slot1)`, `(pants2, slot2)`, orientation flag.
- `chart_t`: hexagon geometry (closed-form, no bisection), reference cuff $\ell_{\text{ref}}$, mode cutoff `N_k`, column range `(col_start, col_end)`, local Fermi evaluation points, and normalization quadrature points.
- `seam_t`: `(chart1, chart2, npts, idx1, idx2, normals1, normals2, tangents1, tangents2, sqrt_w, sign_tan)`. Both internal pants seams and inter-pants cuff seams use this single representation.
- `surface_t`: `g`, `cuffs(:)`, `charts(:)`, `seams(:)`.

Extend `input.dat` to accept `g`, the $3g - 3$ `(ell, twist)` pairs, and the $2g - 2$ pants-to-cuff connectivity triples (keeping a genus-2 default shortcut for backward compatibility).

### 5.5 Validation Milestones
1. **Genus-2 consistency**: Reproduce [test/eig.000](test/eig.000) for the Bolza surface using both a 1-chart paired setup and a 2-chart per-pants setup.
2. **Self-glued handle test**: Test a genus-2 **dumbbell** pants decomposition (two pants connected by 1 cuff, each with 1 self-glued handle) against an isometric theta-graph realization.
3. **Genus-3 benchmark**: Validate on the **Klein quartic** ($g = 3$), comparing against published low-lying eigenvalues (e.g., $\lambda_1 \approx 2.6779$, multiplicity 8).
