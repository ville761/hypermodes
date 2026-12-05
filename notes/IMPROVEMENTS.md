# Code & Error-Estimate Improvement Roadmap

This document records recommended improvements to `hypermodes` for robustness of a posteriori eigenvalue error bounds and day-to-day usability.

---

## Priority 1 — Quick Wins *(Implemented)*

1. **Auto-bracket expansion in `task = 3`** ([tasks.f90](file:///Users/ville.uski/devel/hypermodes/tasks.f90))
   - Previously `task = 3` only checked `[lam - dlam, lam, lam + dlam]` and gave up if the true minimum shifted farther than `dlam` upon increasing `N`.
   - Now, if `lam` is not already a bracketed minimum, `task = 3` walks downhill (doubling/stepping by `1.5x` up to 8 steps, clamped at `>= 0`) until a bracket is found before invoking Brent's method.

2. **Genus-scaled default `dlam1`** ([main.F90](file:///Users/ville.uski/devel/hypermodes/main.F90))
   - For closed surfaces of genus $g > 2$, Weyl's law gives mean eigenvalue spacing $\sim 1 / (g - 1)$.
   - When `dlam1` is omitted in `task = 1`, `main.F90` keeps `0.001` at $g = 2$ and defaults to `min(0.005, 0.05 / (g - 1))` for $g > 2$ so high-genus scans do not silently step over close eigenvalues.

3. **Weyl's law completeness check & `#`-commented output headers** ([tasks.f90](file:///Users/ville.uski/devel/hypermodes/tasks.f90))
   - `task = 1` counts candidate eigenvalues and modes (`sigma < sig0`), compares against Weyl's leading estimate $(g - 1)(\lambda_1 - \lambda_0)$, warns if all `nsig` singular values fall below `sig0` (possible truncated multiplicity), and warns if found modes lag well below the Weyl estimate.
   - `sig.000`, `eig.000`, `eig2.000`, and `error_estimates` now include a `#`-commented header row, and `task = 2..5` ignore blank or `#`-commented lines when reading input files.

4. **Clean startup summary banner** ([main.F90](file:///Users/ville.uski/devel/hypermodes/main.F90), [surface.f90](file:///Users/ville.uski/devel/hypermodes/surface.f90))
   - Replaces the raw `write(*, nml=input)` dump (which printed all unused entries of `ell(MAX_CUFFS)`, `twist(MAX_CUFFS)`, and `pants(:, MAX_PANTS)`) and bare `LL` print statements with a compact 3-line summary of task, genus, chart/SVD mode, thread count, discretization, and range/step parameters.

5. **Automatic `eig` / `eig2.000` / `eig.000` input resolution** ([tasks.f90](file:///Users/ville.uski/devel/hypermodes/tasks.f90))
   - `task = 2, 4, 5` fall back to `eig2.000` then `eig.000` when default `eig` does not exist; `task = 3` falls back from `eig.000` to `eig`. Explicit `ouf2` filenames still fail cleanly if missing.

---

## Priority 2 — Core Error-Estimate Upgrade

1. **Validate boundary residuals on an independent (interleaved) test grid**
   - `compute_error` / `solve_multi_modes` currently evaluates $\|A w_j\|_2$ on the exact same `nb1` boundary collocation nodes used to fit $w_j$. If `nb1` is too small relative to `N`, collocation residuals can appear artificially small while seam jumps oscillate between nodes.
   - **Action:** Once per candidate eigenvalue, assemble the seam jumps $[u]$, $[\partial_n u]$ on an interleaved / $2\times$ finer Gauss–Legendre seam grid and compare both residuals, warning if the fine-grid residual significantly exceeds the collocation residual.

2. **Tighten `err_out` using the full $L^2(\Sigma)$ Green's-formula norm**
   - `err_out(j)` currently divides by `norm(w_j)` (the $L^2$ norm restricted to the reference collar(s) rather than $\|u_j\|_{L^2(\Sigma)} \ge \|u_j\|_{L^2(\text{collars})}$), which can overstate bounds by $10\times\text{–}1000\times$ for modes concentrated away from the collars or when `rc` is small.
   - **Action:** Reuse `normconst = sqrt(|symplform|)` already computed in `writeevec` / `compute_orthonormal_modes_multi` (upgraded to a central difference $(f(\lambda + h) - f(\lambda - h)) / (2h)$ for $\partial_\lambda$), and report both collar-only and full-$L^2(\Sigma)$ error bounds.

3. **Certify multiplicity, spectral gap, and $L^2$-independence in `error_estimates`**
   - Report inferred multiplicity $m$ ($\#\{\sigma_j < \text{sig0}\}$), gap ratio $\sigma_{m+1}/\sigma_m$, a warning if $\sigma_{\text{nsig}} < \text{sig0}$, and the smallest singular value $\min(\text{esigs})$ of the $L^2(\Sigma)$ Gram matrix `minner` to certify linear independence of the quasimodes.

4. **Unify `surf%LL` and separate tangential residuals in `c_err`**
   - Align the collar/injectivity-radius constant `LL_k` in `init_general` ([surface.f90](file:///Users/ville.uski/devel/hypermodes/surface.f90)) with legacy `init` ([surface.f90](file:///Users/ville.uski/devel/hypermodes/surface.f90#L896)), and separate $[u]$, $[\partial_n u]$, and $[\partial_t u]$ components when `tans = .true.` instead of lumping `[dtan u]` into the bound norm.

---

## Priority 3 — Ergonomics Upgrade

1. **One-shot pipeline (`task = 6` or `auto_refine = .true.`)**
   - Scan coarsely at reduced `N`, refine all detected brackets at target `N`, and emit certified error bounds in one run without intermediate manual steps.

2. **`target_err` accuracy preset**
   - Allow setting e.g. `target_err = 1.0e-8` (with explicit overrides still respected) to auto-select coupled values for `N`, `nb1`, `nr`, `nbi`, `rtol`, `atol`, and genus-scaled `dlam1`.

3. **CLI parameter overrides & suffixless single-rank outputs**
   - Support flag overrides such as `./hypermodes input.dat --task 3 --N 36 --dlam1 1e-4 --lam1 10` for sweeps without editing `.dat` files, and omit `.000` filename suffixes in non-MPI builds.
