# Higher-Genus Generalization Plan ($g \ge 2$)

This document defines the multi-phase implementation plan for generalizing `hypermodes` from genus-2 single-chart theta surfaces to arbitrary closed orientable hyperbolic surfaces $\Sigma_g$ of genus $g \ge 2$, building on Section 5 of [ARCHITECTURE.md](ARCHITECTURE.md) and incorporating verification findings against the current codebase.

---

## 1. Overview & Goals

- **Scope**: Support arbitrary closed hyperbolic surfaces $\Sigma_g$ ($g \ge 2$, area $4\pi(g-1)$) decomposed into $P = 2g - 2$ pairs of pants glued along $C = 3g - 3$ simple closed geodesics (any connected 3-regular pants multigraph).
- **Algorithms Preserved**: Retain the subspace-angle eigenvalue criterion (`subspace_svd`), piecewise Gauss–Legendre seam quadrature, Green's formula eigenfunction normalization (`task = 2, 5`), a posteriori quasimode error estimates (`task = 4`), safeguarded parabolic minimum refinement, and OpenMP dynamic parallelism across `task1`–`task4`.
- **Backward Compatibility & Legacy Fast Path**: Keep existing genus-2 namelists (`ell1`, `ell2`, `ell3`, `t1`, `t2`, `t3` without higher-genus inputs) routed to the legacy 1-chart theta path (`chart_mode = 0`), preserving 4-sector discrete symmetry (`get_num_sectors() = 2` or `4`) and the existing speedup.
- **Validation**: Verify every milestone with automated unit tests ([tests/test_unit.f90](tests/test_unit.f90)), CLI integration tests ([tests/test_cli.py](tests/test_cli.py)), a genus-2 dumbbell vs. isometric theta check, and an opt-in genus-3 Klein quartic benchmark against [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat).

---

## 2. Audit Findings on [ARCHITECTURE.md](ARCHITECTURE.md) Section 5

Double-checking Section 5 against the current code and hyperbolic geometry revealed six critical mathematical and numerical details that must be handled explicitly:

| Topic | [ARCHITECTURE.md](ARCHITECTURE.md) Section | Issue / Refinement Found | Planned Solution |
| :--- | :--- | :--- | :--- |
| **1. One-sided cylinder basis rank collapse** | §5.2 Option A | Section 5.2 states Option A *"Directly reuses `basis.f90`"*. However, `rfun_taylor_sorted` ([basis.f90](basis.f90#L381)) integrates outward parity modes $\{F_m^-, F_m^+\}$ from $r=0$. On a one-sided pants chart $r \in [0, r_{\max}]$, both modes grow as $+\frac{1}{2}e^{\mu\rho}$, differing only by $O(e^{-2\mu\rho_{\max}}) < \epsilon_{\text{mach}}$ by $m \approx 20\text{--}25$ (collapsing to rank 0 in `float64`). They are also non-orthogonal on $[0, r_{c,k}]$, invalidating `task4`'s $\|u\|_{L^2(C_k)} = \|w_k\|_2$ assumption. | Add `rfun_interval_taylor` (signed-step forward/backward order-$P$ Taylor with $10^{100}$ rescaling) and `rfun_chart_modes`: integrate outward ($r_{\min} \to r_{\max}$) + inward ($r_{\max} \to r_{\min}$) when $\mu\,\Delta\rho > 2.5$, then apply twice-iterated $2\times 2$ Gram–Schmidt in the $L^2(C_k)$ collar norm. |
| **2. Orientation-preserving pairing** | §5.2 Option B | Legacy genus-2 places $Y_L$ in $r \le 0$ via $z \mapsto -\bar{z}$ (orientation-reversing), which only works on symmetric/bipartite theta graphs because it reverses cyclic cuff order. | Embed $Y_{p_L}$ into $r \le 0$ via the orientation-preserving $\operatorname{PSL}(2,\mathbb{R})$ involution $z_L = -e^\delta / z_{\text{local}}$ with $\delta = (\tau_{\text{ref}} - \tfrac{1}{2})\ell_{\text{ref}}$, mapping $(r_L, t_L) = (-r_{\text{local}}, -t_{\text{local}} + \delta)$ and $(\partial_{r_L}, \partial_{t_L}) = (-\partial_{r_{\text{local}}}, -\partial_{t_{\text{local}}})$. |
| **3. Canonical symmetric cuff marking & uniform gluing** | §5.4 | Arbitrary per-cuff orientations complicate twist sign conventions and require an orientation flag on `cuff_t`. | Use CCW front-hexagon cuff order `(1,2,3)` on every pants $Y_p$, positively-oriented unit-speed boundary arc-length $s \in [0, \ell_c)$ ($Y_p$ on the left, outward normal $n=(\tau_y, -\tau_x)$, $s=0$ entering $H_p^+$). Every cuff gluing satisfies $s_1 + s_2 \equiv \frac{\ell_c}{2} - \tau_c \ell_c \pmod{\ell_c}$ with no orientation flag, and every seam (cuff, self-loop, or internal $b_p$ with `flip_tangent=.true.`) satisfies $u_1 - u_2 = 0$, $\partial_{n_1} u_1 + \partial_{n_2} u_2 = 0$, $\partial_{\tau_1} u_1 + \partial_{\tau_2} u_2 = 0$. |
| **4. Klein quartic ($g=3$) twist convention** | §5.5 Milestone 3 | Literature quotes twist $\tfrac{1}{8}\ell_{\text{sys}}$ on the Klein quartic, which depends on the zero-twist hexagon reference frame. | Checked against exact closed-geodesic traces of $\ker(\Delta(2,3,7) \to \operatorname{PSL}(2,7))$: on the front-to-front $K_4$ marking (`pants` table in §6) with $\ell_{\text{sys}} = 8\operatorname{arcosh}(\tfrac{3}{2} - 2\sin^2\frac{\pi}{7}) \approx 3.93594625$, $\tau_c = \tfrac{1}{2} - \tfrac{1}{8} = \tfrac{3}{8}$ (`0.375`) reproduces the exact length spectrum (`3.93594625`, `5.20801725`, `7.60940779`, ...), whereas $\tau_c = 0.125$ gives a spurious closed geodesic of length `2.9520 < ell_sys`. |
| **5. Multigraph connectivity & `nsmax`** | §5.1, §5.3 | Degree-3 per vertex does not guarantee connectedness for $g \ge 3$ (e.g. two disjoint genus-2 theta graphs have $P=4, C=6$). Also [tasks.f90](tasks.f90#L50) hardcodes `nsmax = 9`, which cannot display/handle multiplicity $\ge 9$ or give a non-null singular-value gap cleanly above multiplicity-8 modes. | Validate cuff counts (`== 2` per cuff) **and** run BFS over pants `1..P` in `validate_and_build_topology`. Raise `nsmax` from `9` to `64` in [tasks.f90](tasks.f90) (and handle 2-digit format counts for `nsig + 1 >= 10`). |
| **6. Green's form sign & single-pants `LL_k`** | §5.3 | Eq. (5.3.2) writes $(u_k \partial_\lambda \partial_{n_k} v_k - \partial_{n_k} u_k \partial_\lambda v_k)$, which is $- \langle u, v \rangle_{L^2}$ with outward normals (cf. `-sw1(sympl)*sw2(dsympl) + sw1(dsympl)*sw2(sympl)` in [surface.f90](surface.f90#L1108)). Also legacy `LL` uses `2*a, 2*c, 2*acosh(1+rc**2)` assuming interior reflection across $r=0$, which fails on single-pants charts where $r=0$ is a seam. | Preserve positive-definite `symplform` sign `(-u d_lam d_n v + d_n u d_lam v)` across all charts. Use `LL_k = min(l1, l2, l3, a_k, 2*b_k, c_k, asinh(rc_k))` for single-pants charts and `min(..., a_R+a_L, c_R+c_L, 2*b_R, 2*b_L, 2*asinh(rc_k))` for paired-pants charts. |

---

## 3. Target Architecture & Data Structures

### 3.1 Compile-Time Limits ([params.f90](params.f90))
- Add `integer, parameter, public :: MAX_GENUS = 20, MAX_PANTS = 2*MAX_GENUS - 2, MAX_CUFFS = 3*MAX_GENUS - 3` (`38` pants, `57` cuffs) so static namelist arrays have a clean bound.

### 3.2 Derived Types ([surface.f90](surface.f90))
Replace fixed genus-2 globals in the general multi-chart path with `type(surface_t)`:

- **`pants_geom_t`**: cuff indices `(3)` and lengths `(3)`, hexagon half-sides `(a, b, c)`, hexagon geometry `(centres(5), radii(5), corners(6), sides(6))`, owner `(chart_id, is_left_half)`.
- **`cuff_t`**: `length`, `twist`, endpoints `pants_id(2)`, `slot_id(2)`, `is_paired_axis`.
- **`chart_t`**: `chart_id`, `is_paired`, `pants_r`, `pants_l`, `paired_cuff`, `ell_ref`, `tau_ref`, `N_k`, `n2` (`2*(2*N_k+1)`), `(col_start, col_end)`, `(b_row_start, nb_rows)`, boundary geometry `(nb_pts, zb, rb, tb, normals_rt, tangents_rt)`, collar quadrature `(r_min, r_max, rc, nr_col, rp, wrp)`, pre-sorted `(rs_all, ix_all)`, and trig tables `(cos_b, sin_b)`.
- **`seam_t`**: `(chart1, chart2)`, `npts`, `(idx1(:), idx2(:))`, `(b_row1(:), b_row2(:))`, `(a_row_start)`, `sqrt_w(:)`. Both internal pants seams (length $b_p$) and inter-pants / self-loop cuff seams (length $\ell_c$) share this single structure.
- **`surface_t`**: `genus`, `npants`, `ncuffs`, `ncharts`, `nseams`, `n1`, `n2`, `LL`, `Vol`, `pants(:)`, `cuffs(:)`, `charts(:)`, `seams(:)`, `sympldim`, `sympl(:)`, `dsympl(:)`, `b_row_chart(:)`, `b_row_local(:)`.

### 3.3 Backward-Compatible Namelist Interface ([main.f90](main.f90))
Extend `namelist /input/` with:
- `integer :: genus = 2`
- `real(WP) :: ell(MAX_CUFFS) = zero, twist(MAX_CUFFS) = zero`
- `integer :: pants(3, MAX_PANTS) = 0`
- `integer :: chart_mode = 0` (`0` = legacy genus-2 fast path if no higher-genus fields given; `1` = Option A one cylinder per pants; `2` = Option B paired-pants cylinders where possible with Option A fallback)

Dispatch rule in [main.f90](main.f90):
- General mode activates whenever `genus > 2 .or. any(pants(:, 1:2) /= 0) .or. any(ell(1:MAX_CUFFS) > zero) .or. chart_mode /= 0`.
- Otherwise, `main.f90` preserves the legacy `t2 -> 1 - t2`, `t3 -> 1 - t3` flip and calls the legacy `task1`–`task5` -> `surface::init` path unchanged.
- Note: in general mode (`init_general`), twists `twist(1:C)` follow the direct symmetric formula $s_1 + s_2 \equiv \frac{\ell_c}{2} - \tau_c\ell_c \pmod{\ell_c}$ (no `1 - t` flip).

---

## 4. Multi-Phase Implementation Plan

### Phase 1: Numerical Building Blocks (Basis & Block-Diagonal SVD)
**Goal**: Implement overflow-safe directional radial integration, $L^2$-collar orthonormalization, and pre-compressed block-diagonal `subspace_svd_rb`, verified by unit tests.

1. **Linear Algebra ([linalg.f90](linalg.f90), [linalg_nolapack.f90](linalg_nolapack.f90))**:
   - Export `subspace_svd_rb(A, RB, s, ns, v, Rmat)` taking `A(m1, n)` and already upper-triangular `RB(n, n)` (representing $\operatorname{blkdiag}(R_{B,1}, \dots, R_{B,K})$).
   - In [linalg.f90](linalg.f90): when `m1 >= n`, run `DGEQRF` on `A` only (skipping QR on `RB`), form `2n x n` stack `[RA; RB]`, then run `DGEQRF` + `DORGQR` + `DGESDD` using `threadprivate` workspaces `ws_*`. When `m1 < n`, stack `[A; RB]` and run `DGEQRF` + `DORGQR` + `DGESDD`.
   - In [linalg_nolapack.f90](linalg_nolapack.f90): delegate to `subspace_svd(A, RB, s, ns, v, Rmat)`.
2. **Radial Basis ([basis.f90](basis.f90))**:
   - Implement private `rfun_interval_taylor(m, ell, lam, r_start, r_end, y_init, yp_init, rs_asc, ix_map, rtol, atol, p_out, dp_out, ierr)`: signed step $h$ (forward or backward) with order-$P$ Taylor expansion and `1.0e-100_wp` rescaling of `(y, yp)` and previously populated `(p_out, dp_out)` entries when `max(|y|, |yp|) > 1.0e100_wp`.
   - Export `rfun_chart_modes(m, ell, lam, r_min, r_max, rs_asc, ix_map, n_eval, wrp, rtol, atol, p1, dp1, p2, dp2, ierr)`:
     - If $\mu(\operatorname{arsinh}(r_{\max}) - \operatorname{arsinh}(r_{\min})) \le 2.5$: integrate `(0, 1)` and `(1, 0)` outward from midpoint `r_mid` (or `0` if $r_{\min} \le 0 \le r_{\max}$).
     - Else: integrate Mode 1 forward $r_{\min} \to r_{\max}$ with $y=1, y' = +\sqrt{\max(1, |\mu^2/(1+r_{\min}^2) - \lambda|)}/\sqrt{1+r_{\min}^2}$ and Mode 2 backward $r_{\max} \to r_{\min}$ with $y=1, y' = -\sqrt{\max(1, |\mu^2/(1+r_{\max}^2) - \lambda|)}/\sqrt{1+r_{\max}^2}$.
     - Apply twice-iterated $2\times 2$ Gram–Schmidt on the collar quadrature `<f, g> = ell * dot_product(wrp, f(n_eval+1:)*g(n_eval+1:))`; return `ierr = 3` on non-positive norm.
3. **Unit Tests ([tests/test_unit.f90](tests/test_unit.f90))**:
   - Extend `test_linalg_subspace_svd` to verify `subspace_svd_rb` vs. `subspace_svd` on both `m1 >= n` and `m1 < n`.
   - Add `test_basis_chart_modes` on one-sided `[0.0, 2.0]` (collar `[0.0, 0.8]`) for $m = 0, 5, 25, 45$, asserting $L^2$ orthonormality (`< 1e-13`), Wronskian invariance `(1+r^2)(u1*u2' - u2*u1')`, and boundary trace conditioning (`s_min > 0.5`) at $m = 45$.
4. **Gate & Atomic Commit 1**: `make test` passes cleanly; commit `linalg.f90`, `linalg_nolapack.f90`, `basis.f90`, `tests/test_unit.f90`.

---

### Phase 2: Multi-Chart Topology, Option A (`chart_mode = 1`), and CLI
**Goal**: End-to-end working solver for arbitrary connected pants graphs using Option A ($K = 2g - 2$ single-pants cylinder charts), verified on Bolza (2-chart vs 1-chart) and a genus-2 dumbbell vs. isometric theta pair.

1. **Constants ([params.f90](params.f90))**: Add `MAX_GENUS`, `MAX_PANTS`, `MAX_CUFFS`.
2. **Surface Engine ([surface.f90](surface.f90))**:
   - Overload `interface init` with `init_legacy` and `init_general(genus_, ell_, twist_, pants_, n_, nb1_, nr_, rc_, rtol_, atol_, tans_, chart_mode_)`, keeping legacy internals untouched when `is_legacy_mode = .true.`.
   - Implement `validate_and_build_topology`: validate `2 <= genus <= MAX_GENUS`, positive cuff lengths, valid cuff indices `1..C`, exact cuff incidence count `== 2`, and **BFS connectivity** over `1..P`.
   - Implement Option A chart layout: $K = P$ single-pants charts; for each pants $p$, cyclically rotate `(1,2,3)` so `slot_A` is a longest cuff of $Y_p$; compute `(a_p, b_p, c_p)` and call `gethexagon`.
   - Implement canonical cuff/seam sampling:
     - Arc-length semicircle evaluator + exact $\operatorname{PSL}(2,\mathbb{R})$ $|z|=1$ pushforward (`reflect_unit_circle`) so outward normals and positively-oriented tangents are exact across all 3 cuff slots and internal seam $b_p$.
     - Piecewise Gauss–Legendre panels via `build_gl_panels` split at $\{L/2, (\tfrac{1}{2}-\tau)L \bmod L, (-\tau L) \bmod L\}$ with global `short_len = min_p min(L_B(p)/2, L_C(p)/2, b_p)`.
     - Build each chart's Gauss–Legendre collar quadrature (`[0, rc_k]` with `rc_k = min(sinh(a_p), sinh(c_p))` when `rc_ < 0`), pre-sort `[rb, rp]`, precompute `cos_b, sin_b`, compute `LL = min_k LL_k`, write `hexagon.out` and `domain.dat`, and populate `sympl`/`dsympl` + chart row maps (`b_row_chart`, `b_row_local`).
   - Implement thread-safe `assemble_multi_chart`: evaluates `rfun_chart_modes` per chart, builds `A_loc(n1, col_start:col_end)` and local `B_k(nb_rows_k, n2_k)`, factors `qr_r(B_k, RB_loc_block)` per chart (without ever allocating a dense $2n_1 \times N_{\text{col}}$ `B` matrix), and optionally computes `B_k * w_k` slices for Green's formula.
   - Update `getrelsingval`, `getrelsingval_sector`, `solve_sector_modes`, `writeevec`, `compute_error`, and `plot` (`setgrid_multi` laying charts side-by-side in `x` with an `x_offset` so `psi.NNNN` plots cleanly).
3. **Drivers ([tasks.f90](tasks.f90), [main.f90](main.f90))**:
   - Raise `nsmax` to `64` in [tasks.f90](tasks.f90); add optional `(genus, ell_arr, twist_arr, pants_arr, chart_mode)` parameters to `task1`–`task5`.
   - Add `/input/` higher-genus fields, validation, and general-mode dispatch in [main.f90](main.f90).
4. **Tests ([tests/test_unit.f90](tests/test_unit.f90), [tests/test_cli.py](tests/test_cli.py))**:
   - **Bolza 2-chart consistency (`chart_mode = 1`)**: Assert $\lambda_1 = 3.838887258843$ (`m=3`), $\lambda_2 = 5.353601341189$ (`m=4`), plus full `task = 1, 2, 4, 5` workflow outputs (`eig.000`, `v.0001`, `error_estimates`, `psi.0001`).
   - **Genus-2 Dumbbell vs. Isometric Theta**: Scan `[0.0, 5.0]` on `Theta(ell=[5.0, 3.0, 3.0], twist=[0,0,0])` and `Dumbbell(ell=[4.70863671144199, 3.0, 3.0], twist=[0,0,0], pants(:,1)=[1,2,2], pants(:,2)=[1,3,3])` (self-glued handle on both pants) and assert identical eigenvalues and multiplicities (`delta < 1e-6`).
   - **Negative topology validation**: Assert non-zero exit + clear `stderr` error for disconnected genus-3 (`theta + theta`) and invalid cuff incidence (`/= 2`).
5. **Gate & Atomic Commit 2**: Both `make test` and `make test-bolza` pass cleanly; commit `params.f90`, `surface.f90`, `tasks.f90`, `main.f90`, `tests/test_unit.f90`, `tests/test_cli.py`.

---

### Phase 3: Option B Paired-Pants Charts (`chart_mode = 2`) & Genus-3 Klein Quartic Validation
**Goal**: Halve chart count on bridgeless/matchable pairs via orientation-preserving paired cylinders (~$8\times$ smaller dense QR/SVD work at $g=3$), validate on the Klein quartic, and wire the opt-in `make test-klein` check using [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat).

1. **Option B Paired Charts ([surface.f90](surface.f90))**:
   - Greedy maximum-length matching of non-self-loop cuffs (`pants1 /= pants2`) into paired charts (`is_paired = .true.`, `paired_cuff = c`), falling back to Option A for any remaining unmatched/bridge pants.
   - Apply orientation-preserving $\operatorname{PSL}(2, \mathbb{R})$ involution $z_L = -e^\delta / z_{\text{local}}$ ($\delta = (\tau_{\text{ref}} - \tfrac{1}{2})\ell_{\text{ref}}$) for `pants_l`, build two-sided $2 \cdot nr$ Gauss–Legendre collar quadrature on `[-rc_k, 0] U [0, rc_k]`, and apply `tau_ref` analytically across $r = 0$ via phase shift on the left half.
2. **Unit & CLI Verification ([tests/test_unit.f90](tests/test_unit.f90), [tests/test_cli.py](tests/test_cli.py))**:
   - Verify `chart_mode = 2` matches `chart_mode = 1` and legacy mode on Bolza (`< 1e-10`) and Dumbbell (`< 1e-7`).
   - Add fast Klein quartic ($g = 3$) smoke test in [tests/test_cli.py](tests/test_cli.py): `chart_mode = 2` scan over `[2.4, 3.0]` (`N = 24, nb1 = 16, nr = 10, nsig = 10`) verifying $\lambda_1 \approx 2.67793$ (`delta = 2e-4`) with **exact multiplicity 8** (`sigs(1:8) < 1e-4`, `sigs(9) > 0.05`), plus `chart_mode = 1` single-point cross-check at $\lambda_1$.
3. **Opt-In Klein Quartic Spectrum Suite ([tests/klein_reference_check.py](tests/klein_reference_check.py), [Makefile](Makefile), [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat))**:
   - Add `tests/klein_reference_check.py` (modeled on [tests/bolza_reference_check.py](tests/bolza_reference_check.py), outside `test_*.py` so `make test` remains fast) wired to `make test-klein`.
   - Note on [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat): contains **28 distinct nonzero eigenvalues** (multiplicities `6..8`, summing to **197 eigenfunctions**, up to `96.8869`) from Joseph (2021), `arXiv:2108.11825`.
   - Calibration considerations to handle in `klein_reference_check.py`:
     - Joseph (2021)'s FEM values systematically undershoot exact eigenvalues by $\sim 4\times 10^{-4}$ to $10^{-3}$ (e.g. `2.6767` vs. exact `~2.67793`).
     - Entries #16 (`57.7794`, mult `8`) and #17 (`57.8082`, mult `7`) are separated by only `0.0288` (`4.98e-4` relative), requiring `dlam1 <= 0.001`, small `dlam2` (e.g. `0.08`–`0.10`), `nsig >= 10` (`nsig = 12`), and sufficient `N`/`nb1` up to $\lambda \approx 97$.
4. **Gate & Atomic Commit 3**: `make test`, `make test-bolza`, and `make test-klein` all pass; commit `surface.f90`, `Makefile`, `tests/test_unit.f90`, `tests/test_cli.py`, `tests/klein_reference_check.py`, `examples/klein_quartic_eigen.dat`.

---

### Phase 4: Documentation Sync
**Goal**: Update architectural and user documentation to match the verified implementation.

1. **[ARCHITECTURE.md](ARCHITECTURE.md)**: Update Section 5 with the directional radial basis, $\operatorname{PSL}(2,\mathbb{R})$ Option B pairing, canonical symmetric gluing, Green's form sign, connectivity validation, and completed status.
2. **[README.md](README.md)**: Document `genus`, `ell`, `twist`, `pants`, `chart_mode`, `make test-klein`, and add copyable genus-2 dumbbell & genus-3 Klein quartic `input.dat` examples.
3. **Gate & Atomic Commit 4**: `make test` passes cleanly; commit `ARCHITECTURE.md` and `README.md`.

---

### Phase 5 (Future / Optional): High-Genus Scaling ($g \ge 5$) & Thin-Cuff Disk Charts
- **Sparse iterative SVD**: Use `A * blkdiag(R_{B,k}^{-1})` matrix-vector products with Lanczos / LOBPCG / ARPACK when $N_{\text{col}} \gg 1000$.
- **Geodesic-disk hexagon charts (Option C)**: Polar conical modes $P_{-1/2 + i\kappa}^{|m|}(\cosh\rho) e^{im\theta}$ paired with collar cylinder charts via the unified `seam_t` interface for extreme thin cuffs ($\ell_c \ll 1$).

---

## 5. Summary of Verified Reference Test Geometries

### 5.1 Genus-2 Dumbbell vs. Isometric Theta (Exact Analytical Isometry)
Cutting two symmetric $(1,1)$-tori along orthogonal simple closed geodesics of length $3.0$ gives an exact isometry (`all twists = 0.0`):

```fortran
! Realization 1: Genus-2 Theta (2 charts in Option A, 1 chart in Option B)
&input
  genus = 2, chart_mode = 1,
  ell(1:3) = 5.0, 3.0, 3.0,
  twist(1:3) = 0.0, 0.0, 0.0,
  pants(:, 1) = 1, 3, 2,
  pants(:, 2) = 1, 2, 3,
/

! Realization 2: Genus-2 Dumbbell (self-glued handles, 2 charts in both Option A & B)
! L_sep = 2*acosh(2*sinh(1.5)^2 * sinh(a_th)^2 - 1), cosh(a_th) = (cosh(1.5)+cosh(2.5)*cosh(1.5))/(sinh(2.5)*sinh(1.5))
&input
  genus = 2, chart_mode = 1,
  ell(1:3) = 4.70863671144199, 3.0, 3.0,
  twist(1:3) = 0.0, 0.0, 0.0,
  pants(:, 1) = 1, 2, 2,
  pants(:, 2) = 1, 3, 3,
/
```

### 5.2 Genus-3 Klein Quartic ($K_4$ Tetrahedral Marking)
Using [examples/klein_quartic_eigen.dat](examples/klein_quartic_eigen.dat) (28 eigenvalues up to `96.8869`, multiplicities `6..8`, first nonzero $\lambda_1 \approx 2.67793$ with multiplicity $8$):
- Cuffs: `ell(1:6) = 3.93594624883033` ($8\operatorname{arcosh}(\tfrac{3}{2} - 2\sin^2\frac{\pi}{7})$), `twist(1:6) = 0.375` ($\tfrac{3}{8}$ in the front-to-front marking).
- Connectivity (`cuffs 1..6` = edges `12, 13, 14, 23, 24, 34` in CCW vertex order):

```fortran
&input
  task = 1, genus = 3, chart_mode = 2,
  ell(1:6)   = 3.93594624883033, 3.93594624883033, 3.93594624883033, &
               3.93594624883033, 3.93594624883033, 3.93594624883033,
  twist(1:6) = 0.375, 0.375, 0.375, 0.375, 0.375, 0.375,
  pants(:, 1) = 1, 2, 3,
  pants(:, 2) = 1, 5, 4,
  pants(:, 3) = 2, 4, 6,
  pants(:, 4) = 3, 6, 5,
  N = 24, nb1 = 16, nr = 10, nsig = 10,
  lam0 = 2.4, lam1 = 3.0, dlam1 = 0.002, dlam2 = 0.1, nbi = 7, sig0 = 0.1,
  bisec = .true., tans = .true., rtol = 1.0e-12, atol = 1.0e-12,
/
```
