# Changelog

All notable changes to `hypermodes` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2.1.0] - 2026-12-13

### Added
- **Spectral zeta function (`task = 7`)**: Added `src/zeta.f90` and CLI integration to compute $\zeta_\Delta(s)$ and its analytic continuation across real $s \neq 1$ (including the Casimir energy $s = -1/2$ and exact local invariants at $s = 0, -1, -2, \dots$) using the Strohmaier–Uski Selberg heat-trace splitting, with automatic optimal splitting $t_0^*$ and per-$s$ truncation error estimates (`err_trunc`, `err_tail`, `err_hyp`).
- CLI flags for `task = 7`: `--s0`, `--s1`, `--ds`, `--zeta-t0` (`--t0`), `--ouf6`, plus `s_vals(:)` support in `&input`.
- `HYPERMODES_VERSION` constant in `src/params.f90` and `-V` / `--version` CLI flags.
- `CHANGELOG.md` and `CITATION.cff` release and citation metadata.

## [2.0.0] - 2026-12-06

### Added
- **Arbitrary higher-genus support ($g \ge 2$, `MAX_GENUS = 20`)**: Generalized the boundary-matching / subspace-angle solver beyond genus 2 using multi-chart domain decomposition (`chart_mode = 1` Option A single-pants charts and `chart_mode = 2` Option B paired-pants cylinder charts), explicit `pants(1:3, 1:2g-2)` connectivity, `ell(1:3g-3)`, and `twist(1:3g-3)`.
- **Block-sparse preconditioned LOBPCG SVD solver** (`svd_mode = 2`, auto-selected for large multi-chart systems).
- **One-shot pipeline (`task = 6`)**: Runs coarse scan (`task = 1`), refinement (`task = 3`), and error certification (`task = 4`) in a single invocation.
- **`target_err` accuracy preset**: Coupled auto-selection of `N`, `nb1`, `nr`, `nbi`, `rtol`, `atol`, and genus-scaled `dlam1` with explicit parameter override support.
- **CLI flexibility**: Optional positional input filename argument and `--param value` / `--param=value` flag overrides, plus `-h` / `--help`.
- **Upgraded eigenvalue error certification**: Full-$L^2(\Sigma)$ certified eigenvalue bounds, independent interleaved fine-grid (`2*nb1 + 1`) seam verification, gap-aware multiplicity inference, ordered Cholesky Gram orthonormalization (`gram_min`), and automatic `error_estimates` output during `task = 2`.
- **Usability improvements**: Column headers in `sig.000`, `eig.000`, `eig2.000`, and `error_estimates`; automatic input file fallbacks; Weyl law mode-count check in `task = 1`; downhill auto-bracketing in `task = 3`; `DGESVD` fallback when `DGESDD` fails.
- **Automated testing and benchmarking**: Fortran unit test suite (`make test-unit`), Python CLI/integration test suite (`make test-cli`), opt-in Bolza/Klein/Bring reference checks (`make test-bolza`, `make test-klein`, `make test-bring`), and cross-platform benchmark suite (`make bench`).
- Sample inputs and reference data in `examples/` (defaulting to `task = 6`) and post-processing spectral determinant script in `scripts/`.

### Changed
- Replaced bundled `ODEPACK` (`DLSODA`) with a self-contained adaptive Taylor radial ODE solver.
- Replaced Simpson boundary and radial quadrature with piecewise Gauss–Legendre quadrature.
- Switched matrix assembly to real arithmetic (`Amatr`, `Bmatr`) with QR/SVD compression (`DGESDD`), hyperelliptic/reflection symmetry block-diagonalization for genus 2, safeguarded parabolic minimization on $\sigma_1^2$, and OpenMP dynamic load balancing.
- Reorganized Fortran sources into `src/` and renamed `test/` to `examples/`.
- Added Apple Accelerate BLAS/LAPACK build configuration (`make.inc_accelerate`) and updated documentation in `README.md` and `notes/`.

### Removed
- Removed bundled `ODEPACK` Fortran 77 sources.

## [1.0.1] - 2026-12-02

### Fixed
- Fixed LAPACK LP64 integer kind (`LAPACK_INT`), SVD workspace/argument issues, Simpson quadrature, hexagon construction, and task bugs.
- Updated `make.inc` and `make.inc_homebrew` for Homebrew `gfortran` and LAPACK/BLAS.

### Added
- Added architecture and algorithm notes.

## [1.0.0] - 2026-06-04

### Added
- Initial genus-2 release accompanying A. Strohmaier and V. Uski, *"An Algorithm for the Computation of Eigenvalues, Spectral Zeta Functions and Zeta-Determinants on Hyperbolic Surfaces"* (`arXiv:1110.2150`).
- Boundary-matching / subspace-angle solver for closed genus-2 hyperbolic surfaces (`task = 1..5`) with `ODEPACK` radial integration, Windows build fixes, `README.md`, and Bolza surface test data.

[2.1.0]: https://github.com/ville761/hypermodes/compare/v2.0.0...v2.1.0
[2.0.0]: https://github.com/ville761/hypermodes/compare/v1.0.1...v2.0.0
[1.0.1]: https://github.com/ville761/hypermodes/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/ville761/hypermodes/releases/tag/v1.0.0
