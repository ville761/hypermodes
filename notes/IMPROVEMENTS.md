# Code & Error-Estimate Improvement Roadmap

This document records recommended improvements to `hypermodes` for robustness of a posteriori eigenvalue error bounds and day-to-day usability.

---

## Priority 1 — Quick Wins *(Implemented)*

1. **Auto-bracket expansion in `task = 3`** ([tasks.f90](file:///Users/ville.uski/devel/hypermodes/src/tasks.f90))
   - Previously `task = 3` only checked `[lam - dlam, lam, lam + dlam]` and gave up if the true minimum shifted farther than `dlam` upon increasing `N`.
   - Now, if `lam` is not already a bracketed minimum, `task = 3` walks downhill (doubling/stepping by `1.5x` up to 8 steps, clamped at `>= 0`) until a bracket is found before invoking Brent's method.

2. **Genus-scaled default `dlam1`** ([main.F90](file:///Users/ville.uski/devel/hypermodes/src/main.F90))
   - For closed surfaces of genus $g > 2$, Weyl's law gives mean eigenvalue spacing $\sim 1 / (g - 1)$.
   - When `dlam1` is omitted in `task = 1`, `main.F90` keeps `0.001` at $g = 2$ and defaults to `min(0.005, 0.05 / (g - 1))` for $g > 2$ so high-genus scans do not silently step over close eigenvalues.

3. **Weyl's law completeness check & `#`-commented output headers** ([tasks.f90](file:///Users/ville.uski/devel/hypermodes/src/tasks.f90))
   - `task = 1` counts candidate eigenvalues and modes (`sigma < sig0`), compares against Weyl's leading estimate $(g - 1)(\lambda_1 - \lambda_0)$, warns if all `nsig` singular values fall below `sig0` (possible truncated multiplicity), and warns if found modes lag well below the Weyl estimate.
   - `sig.000`, `eig.000`, `eig2.000`, and `error_estimates` now include a `#`-commented header row, and `task = 2..5` ignore blank or `#`-commented lines when reading input files.

4. **Clean startup summary banner** ([main.F90](file:///Users/ville.uski/devel/hypermodes/src/main.F90), [surface.f90](file:///Users/ville.uski/devel/hypermodes/src/surface.f90))
   - Replaces the raw `write(*, nml=input)` dump (which printed all unused entries of `ell(MAX_CUFFS)`, `twist(MAX_CUFFS)`, and `pants(:, MAX_PANTS)`) and bare `LL` print statements with a compact 3-line summary of task, genus, chart/SVD mode, thread count, discretization, and range/step parameters.

5. **Automatic `eig` / `eig2.000` / `eig.000` input resolution** ([tasks.f90](file:///Users/ville.uski/devel/hypermodes/src/tasks.f90))
   - `task = 2, 4, 5` fall back to `eig2.000` then `eig.000` when default `eig` does not exist; `task = 3` falls back from `eig.000` to `eig`. Explicit `ouf2` filenames still fail cleanly if missing.

---

## Priority 2 — Core Error-Estimate Upgrade *(Implemented)*

1. **Independent interleaved fine-grid boundary residual verification** ([surface.f90](file:///Users/ville.uski/devel/hypermodes/src/surface.f90), [basis.f90](file:///Users/ville.uski/devel/hypermodes/src/basis.f90))
   - Evaluates `[u]`, `[∂_n u]`, and `[∂_t u]` on an independent interleaved `nb1_test = 2 * nb1 + 1` seam grid (`init_error_test_grid`, `eval_fine_residuals_legacy`, `eval_fine_residuals_multi`) and takes `max(err_colloc, err_fine)` for certified modes while flagging high `fine_ratio` when `nb1` is under-resolved.

2. **Sharp $L^2(\Sigma)$ Green's-formula normalization with central-difference $\partial_\lambda$** ([surface.f90](file:///Users/ville.uski/devel/hypermodes/src/surface.f90))
   - Replaced one-sided $\partial_\lambda$ with a balanced central difference (`deltalam = max(1e-5, rtol^(1/3)) * max(1, |lam|)`) in both `compute_orthonormal_modes_legacy` and `compute_orthonormal_modes_multi`, normalizing certified modes to full $\|u\|_{L^2(\Sigma)} = 1$ (with collar-norm floor protection) and propagating the Gram-orthonormalization rotation directly to `Aw_colloc`.

3. **Multiplicity, spectral gap, and Gram-condition certification** ([surface.f90](file:///Users/ville.uski/devel/hypermodes/src/surface.f90), [tasks.f90](file:///Users/ville.uski/devel/hypermodes/src/tasks.f90))
   - `error_estimates` now appends `mult`, `gap_ratio` (`σ_{m+1}/σ_m`), `gram_min` ($\min(\text{esigs})$ of `minner`), and `fine_ratio`, and emits `stderr` warnings when `nsig` saturates, `fine_ratio > 5` with significant fine-grid residual, or `gram_min < 0.1`. `task = 2` and `task = 4` share identical certification and output formatting.

4. **Unified collar distance `LL` and separated jump norms** ([surface.f90](file:///Users/ville.uski/devel/hypermodes/src/surface.f90))
   - Unified `LL` across legacy `init` (`two * asinh(rc)`) and multi-chart `init_general` (paired `a_r + a_l, c_r + c_l, two * asinh(rc)` vs. unpaired `a_r, b_r, c_r, asinh(rc)`), and separated `[u]`, `[∂_n u]`, `[∂_t u]` so `error_bound_const` uses `hypot(res_u, res_dn)` independently of `tans`.

---

## Priority 3 — Ergonomics Upgrade *(Implemented)*

1. **One-shot pipeline (`task = 6`)** ([tasks.f90](file:///Users/ville.uski/devel/hypermodes/src/tasks.f90), [main.F90](file:///Users/ville.uski/devel/hypermodes/src/main.F90))
   - Runs coarse scan (`task = 1` at reduced `N`, `nb1`, `nr`, `nbi`) to locate brackets, refines all detected candidates at target `N` (`task = 3` -> `eig2.000`), and emits certified full-$L^2(\Sigma)$ error bounds (`task = 4` -> `error_estimates`) in a single run.

2. **`target_err` accuracy preset** ([main.F90](file:///Users/ville.uski/devel/hypermodes/src/main.F90))
   - Setting `target_err` in `&input` or via `--target-err` auto-selects coupled values for omitted `N`, `nb1` (scaled for Option A vs. Option B/legacy), `nr`, `nbi`, `rtol`/`atol`, and genus-scaled `dlam1` while honoring any explicit namelist or CLI overrides.

3. **CLI parameter overrides (`--param value` / `--help`)** ([main.F90](file:///Users/ville.uski/devel/hypermodes/src/main.F90))
   - Supports `./hypermodes [input_file] [--option value ...]` (`--task`, `--N`, `--nb1`, `--nr`, `--nsig`, `--nbi`, `--genus`, `--chart-mode`, `--svd-mode`, `--lam0`, `--lam1`, `--dlam1`, `--dlam2`, `--sig0`, `--rtol`, `--atol`, `--target-err`, `--bisec`, `--tans`, `--ouf*`, `--help`) without editing `.dat` files; `.000` output suffixes were retained for compatibility with existing scripts and reference checks.
