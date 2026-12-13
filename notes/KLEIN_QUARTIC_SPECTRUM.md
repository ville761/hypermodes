# High-Accuracy Laplace Spectrum of the Klein Quartic ($0 < \lambda < 100$)

This note lists all **28 distinct positive eigenvalues** (**197** modes counting multiplicity) of the Laplace–Beltrami operator on the Klein quartic ($g = 3$, constant curvature $-1$) below $\lambda = 100$, computed to 11–13 significant digits with `hypermodes`.

---

## Geometry and Computation Pipeline

- **Surface & Fenchel–Nielsen coordinates:** Genus $g = 3$, `chart_mode = 2` (paired $4$-punctured sphere / $K_4$ gluing graph `pants(:, 1:4) = [1,2,3], [1,5,4], [2,4,6], [3,6,5]`).
- **Exact parameters:** All six cuffs share equal systole length and half-twist fraction:
  $$\ell = 2\operatorname{arccosh}\!\left(\frac{3 + 2\cos(\pi/7) + 4\cos(2\pi/7)}{2}\right) = 3.9359462488303287, \qquad t = 0.375.$$
- **Solver pipeline:**
  1. Initial scan (`task = 1`, `N = 44`, `nb1 = 32`, `nr = 10`, $\lambda \in [0.5, 100.0]$, `dlam1 = 0.005`, `dlam2 = 0.15`, `nsig = 12`, `nbi = 15`, `sig0 = 0.05`, `tans = .true.`, `rtol = atol = 1.0e-13`): completed in **`71.53 s`**, finding all `28` distinct eigenvalues.
  2. Refinement 1 (`task = 3`, `N = 52`, `nb1 = 38`, `nbi = 25`, `dlam1 = 1.0e-5`, `nsig = 12`): completed in **`6.70 s`**.
  3. Refinement 2 (`task = 3`, `N = 56`, `nb1 = 42`, `nbi = 25`, `dlam1 = 1.0e-6`, `nsig = 12`): completed in **`4.80 s`**.
  4. Rigorous inclusion error bounds (`task = 4` at `N = 44`, `nb1 = 32`, `svd_mode = 0`): completed in **`0.36 s`** (note: `task = 4` at `N = 52` failed in Apple Accelerate `DGESDD`, so the bounds tabulated below are the `N = 44` upper bounds; actual errors at `N = 56` are orders of magnitude smaller).

---

## Eigenvalues $0 < \lambda < 100$

| # | $\lambda$ (`N = 56`) | Mult. $m$ | $\|\lambda_{52} - \lambda_{44}\|$ | $\|\lambda_{56} - \lambda_{52}\|$ | $\sigma_m(N=56)$ | $\sigma_{m+1}(N=56)$ | `task = 4` bound (`N = 44`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | `2.6779329066479` | 8 | `2.00e-14` | `0.00e+00` | `7.77e-15` | `5.30e-01` | `4.83e-10` |
| 2 | `6.6225129945903` | 7 | `4.00e-14` | `0.00e+00` | `9.46e-15` | `4.49e-01` | `1.72e-09` |
| 3 | `10.8691335418337` | 6 | `1.01e-13` | `0.00e+00` | `1.74e-14` | `7.37e-02` | `4.69e-09` |
| 4 | `12.1843835971201` | 8 | `1.01e-13` | `0.00e+00` | `1.44e-14` | `2.89e-01` | `5.40e-09` |
| 5 | `17.2486120516212` | 7 | `2.98e-13` | `0.00e+00` | `1.08e-14` | `2.32e-01` | `1.58e-08` |
| 6 | `21.9705432823297` | 7 | `1.99e-13` | `0.00e+00` | `9.43e-15` | `1.22e-01` | `3.80e-08` |
| 7 | `24.0810756870769` | 8 | `7.99e-13` | `0.00e+00` | `1.95e-14` | `9.90e-02` | `7.91e-08` |
| 8 | `25.9276221433836` | 6 | `1.03e-13` | `0.00e+00` | `1.40e-14` | `7.54e-02` | `7.88e-08` |
| 9 | `30.8039141279105` | 6 | `5.01e-13` | `0.00e+00` | `3.51e-14` | `2.05e-01` | `1.56e-07` |
| 10 | `36.4555443740611` | 8 | `7.03e-13` | `0.00e+00` | `3.63e-14` | `3.72e-02` | `2.89e-07` |
| 11 | `37.4245801765650` | 8 | `1.59e-11` | `0.00e+00` | `5.54e-14` | `4.72e-02` | `2.84e-07` |
| 12 | `41.5131651720028` | 6 | `1.99e-13` | `9.95e-14` | `4.92e-14` | `6.87e-02` | `3.36e-07` |
| 13 | `44.8883536039685` | 8 | `6.96e-13` | `9.95e-14` | `4.24e-14` | `1.07e-01` | `8.49e-07` |
| 14 | `49.0428827514324` | 6 | `5.60e-12` | `2.98e-13` | `7.73e-14` | `7.98e-02` | `1.17e-06` |
| 15 | `50.6283148495646` | 6 | `3.06e-13` | `9.95e-14` | `2.52e-13` | `2.27e-02` | `1.24e-06` |
| 16 | `57.8120364334365` | 8 | `2.05e-10` | `0.00e+00` | `4.20e-13` | `9.27e-04` | `3.41e-06` |
| 17 | `57.8401031036811` | 7 | `5.00e-11` | `0.00e+00` | `5.08e-13` | `1.10e-03` | `3.15e-06` |
| 18 | `61.9831803601020` | 7 | `1.09e-10` | `9.95e-14` | `5.07e-13` | `1.16e-01` | `2.66e-06` |
| 19 | `67.7939457791974` | 8 | `2.02e-10` | `9.95e-14` | `3.93e-13` | `4.97e-02` | `6.51e-06` |
| 20 | `70.0089915444194` | 6 | `8.90e-12` | `6.96e-13` | `3.56e-13` | `1.69e-02` | `7.66e-06` |
| 21 | `71.0543043923179` | 8 | `1.17e-10` | `9.95e-14` | `1.36e-12` | `4.03e-02` | `8.23e-06` |
| 22 | `75.6753080447767` | 6 | `2.26e-10` | `8.95e-13` | `1.00e-12` | `6.88e-02` | `1.18e-05` |
| 23 | `81.9185933345114` | 6 | `2.23e-11` | `5.97e-13` | `2.24e-12` | `1.30e-02` | `2.62e-05` |
| 24 | `82.6469753441822` | 7 | `4.28e-09` | `1.14e-11` | `2.78e-12` | `4.44e-02` | `2.01e-05` |
| 25 | `89.4724876948110` | 7 | `1.09e-10` | `5.12e-13` | `2.54e-12` | `3.06e-02` | `4.02e-05` |
| 26 | `90.5452342094362` | 8 | `7.14e-11` | `1.21e-12` | `4.46e-12` | `2.32e-02` | `4.72e-05` |
| 27 | `92.7917612359758` | 8 | `1.25e-09` | `2.84e-11` | `3.13e-12` | `6.60e-02` | `5.14e-05` |
| 28 | `96.9290975015760` | 6 | `1.37e-09` | `8.95e-13` | `3.11e-12` | `6.27e-02` | `6.44e-05` |

---

## Accuracy and Comparison Notes

1. **Convergence:** Between `N = 52` and `N = 56`, `26` of the `28` eigenvalues agree to `<= 1.2e-12`, and the remaining two (`#24` and `#27`) agree to `1.14e-11` and `2.84e-11`.
2. **Comparison to FreeFEM++ (`arXiv:2108.11825`):** All `28` eigenvalues and multiplicities (`197` modes total, including the closely spaced `#16`/`#17` pair at `57.8120` and `57.8401`) match [klein_quartic_eigen.dat](file:///Users/ville.uski/devel/hypermodes/examples/klein_quartic_eigen.dat), while removing the systematic `~0.04%–0.09%` downward conformal FEM bias.
3. **Group representations of $\operatorname{PSL}(2, 7)$:** Every eigenspace multiplicity (`6`, `7`, or `8`) corresponds to one of the non-trivial irreducible representations of $\operatorname{PSL}(2, 7)$ of dimensions $6, 7, 8$ (no accidental degeneracies occur below $\lambda = 100$).
