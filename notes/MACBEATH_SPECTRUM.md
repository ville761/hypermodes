# Laplace Spectrum of the Fricke–Macbeath Surface ($g = 7$, $0 < \lambda < 20$)

This note records the exact closed-form Fenchel–Nielsen parameters of the genus-7 Fricke–Macbeath Hurwitz surface ($|\operatorname{Aut}| = 504 = |\operatorname{PSL}(2,8)|$), the complete set of **15 distinct positive eigenvalues** (**121** modes counting multiplicity) below $\lambda = 20$ computed with `hypermodes`, and a spectral determinant estimate from those modes.

---

## Geometry and Exact Fenchel–Nielsen Parameters

Derived from the Hurwitz quotient $\Delta^+(2,3,7) \twoheadrightarrow \operatorname{PSL}(2,8)$, the Macbeath surface admits an **all-systole 18-cuff pants decomposition** (chosen from an 18-clique inside its 126 systoles) in which all 18 cuffs share the exact systole length $\ell$, 9 cuffs are untwisted (`0.0`), and 9 share a single twist constant $-\tau_0$:

- **All 18 cuff lengths** (systole of Macbeath's surface):
  $$\ell = 2\operatorname{arccosh}\!\left(3 + 4\cos\!\left(\frac{\pi}{7}\right) + 4\cos\!\left(\frac{2\pi}{7}\right)\right) = 5.7962988907103448\ldots$$
- **Twist constant** (hyperbolic common-perpendicular displacement equals the Klein quartic orthogeodesic seam):
  $$\cosh(\tau_0 \ell) = \frac{3 + 2\cos(\pi/7) + 4\cos(2\pi/7)}{1 + 2\cos(\pi/7) + 4\cos(2\pi/7)}, \qquad \tau_0 = 0.1455795366523525\ldots$$
  - `twist(c) = -0.1455795366523525` on cuffs `1, 2, 3, 4, 7, 8, 16, 17, 18`
  - `twist(c) = 0.0` on cuffs `5, 6, 9, 10, 11, 12, 13, 14, 15`
- **Pants connectivity** (`chart_mode = 2`, 12 pairs of pants, 6 paired charts; sample file [macbeath_g7_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/macbeath_g7_input.dat)):
  `[1,2,11], [1,10,3], [2,4,9], [3,5,7], [4,8,6], [5,13,9], [6,10,15], [7,12,16], [8,17,14], [11,12,14], [13,17,18], [15,18,16]`.

---

## Computation Pipeline

1. **Initial scan ([macbeath_g7_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/macbeath_g7_input.dat)):** `task = 1`, `N = 32`, `nb1 = 26`, `nr = 10`, $\lambda \in [0.0, 20.0]$, `dlam1 = 0.01`, `dlam2 = 0.15`, `nsig = 18`, `nbi = 12`, `rtol = atol = 1.0e-13` — completed in **`237.99 s`** (`1294` scan rows in `sig.000`, `15` refined eigenvalues in `eig.000`).
2. **Refinement 1:** `task = 3`, `N = 40`, `nb1 = 32`, `nbi = 18`, `dlam1 = 1.0e-4` — completed in **`110.06 s`**.
3. **Refinement 2:** `task = 3`, `N = 46`, `nb1 = 36`, `nbi = 18`, `dlam1 = 1.0e-5` — completed in **`154.66 s`**.

---

## Positive Eigenvalues $0 < \lambda < 20$

All `15` eigenvalues sum to **`121` modes** (compared against Weyl's law leading prediction $N_{\text{Weyl}}(20) \approx (g - 1)\lambda = 120$), and every eigenspace multiplicity (`7`, `8`, or `9`) corresponds to a non-trivial irreducible representation of $\operatorname{PSL}(2,8)$:

| # | $\lambda$ (`N = 46`) | Mult. $m$ | $\|\lambda_{40} - \lambda_{32}\|$ | $\|\lambda_{46} - \lambda_{40}\|$ | $\sigma_m(N=46)$ | $\sigma_{m+1}(N=46)$ | Gap ratio |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | `1.240109530048` | 7 | `7.64e-10` | `2.20e-11` | `4.26e-10` | `1.86e-01` | `4.37e+08` |
| 2 | `2.047135313302` | 9 | `3.62e-09` | `9.70e-12` | `8.94e-10` | `2.43e-01` | `2.72e+08` |
| 3 | `4.883080647988` | 8 | `5.04e-09` | `4.53e-11` | `1.69e-09` | `4.27e-02` | `2.52e+07` |
| 4 | `5.147720604260` | 7 | `3.86e-10` | `2.09e-10` | `2.14e-09` | `4.40e-03` | `2.06e+06` |
| 5 | `5.177593640155` | 9 | `7.58e-09` | `7.93e-11` | `1.64e-09` | `5.13e-03` | `3.13e+06` |
| 6 | `8.495880924701` | 9 | `2.47e-08` | `5.80e-10` | `2.90e-09` | `1.20e-01` | `4.12e+07` |
| 7 | `9.610738155014` | 7 | `1.34e-08` | `2.25e-11` | `7.12e-09` | `8.34e-02` | `1.17e+07` |
| 8 | `10.544308247526` | 8 | `1.14e-07` | `7.29e-10` | `7.94e-09` | `6.84e-02` | `8.62e+06` |
| 9 | `11.538534752903` | 9 | `6.24e-08` | `1.94e-09` | `9.58e-09` | `8.75e-02` | `9.13e+06` |
| 10 | `13.081482745143` | 7 | `9.39e-08` | `1.38e-09` | `8.63e-09` | `4.07e-02` | `4.71e+06` |
| 11 | `13.682747285922` | 7 | `1.22e-07` | `6.39e-10` | `1.18e-08` | `4.50e-02` | `3.83e+06` |
| 12 | `16.206166792699` | 7 | `6.42e-07` | `9.62e-09` | `1.53e-08` | `7.92e-02` | `5.19e+06` |
| 13 | `17.744466160117` | 9 | `4.83e-09` | `3.78e-09` | `2.26e-08` | `4.68e-02` | `2.07e+06` |
| 14 | `18.498897808906` | 9 | `1.89e-07` | `4.48e-09` | `3.00e-08` | `4.24e-02` | `1.42e+06` |
| 15 | `19.682855801640` | 9 | `2.58e-07` | `3.24e-09` | `2.07e-08` | `5.79e-02` | `2.80e+06` |

- **First eigenvalue check:** $\lambda_1 = 1.2401095300$ (`7`-fold) lies cleanly inside the rigorously proved `[1.23, 1.26]` interval, and the closely spaced pair `#4`/`#5` (`5.14772` vs. `5.17759`, separated by `0.0299`) is separated with `> 2e6x` singular-value gap ratios.

---

## Initial Spectral Determinant Estimate

Running [spectral_determinant.py](file:///Users/ville.uski/devel/hypermodes/scripts/spectral_determinant.py) on the `N = 46` spectrum (`15` distinct / `121` modes up to $\lambda = 19.682856$, `--genus 7 --t0-min 0.25 --t0-max 0.85 --systole 5.7962988907103448`):

- **Uncorrected plateau (`t0* = 0.625000`):** $\det'(\Delta) = 359.585733$ ($\log \det' = 5.8849526$, `weyl_tail = 3.08e-6`, `exp(-L^2/(4*t0*)) = 1.46e-6`).
- **Tail-corrected plateau (`t0* = 0.602500`):** $\det'(\Delta) = 359.584046$ ($\log \det' = 5.8849479$, `weyl_tail = 5.13e-6`, `exp(-L^2/(4*t0*)) = 8.82e-7`).

Because Macbeath's surface has `126` systoles (`exp(-L^2/(4*t0*)) ~ 1e-6`), omitting the closed-geodesic hyperbolic term leaves an expected `O(1e-4)` shift, giving an identity-only estimate of $\det'(\Delta_{\mathrm{Macbeath}}) \approx 359.58$.
