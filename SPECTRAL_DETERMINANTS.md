# Spectral Determinant Estimates from `hypermodes`

This note documents the zeta-regularized spectral determinant $\det'(\Delta) = \exp(-\zeta_\Delta'(0))$ estimates produced by [spectral_determinant.py](file:///Users/ville.uski/devel/hypermodes/scripts/spectral_determinant.py) from `hypermodes` eigenvalue spectra (`eig.000`), validates them against closed-form benchmarks in Kalvin (`arXiv:2608.01611`) and Strohmaier–Uski (`arXiv:1110.2150`), and reports estimates for the **Bolza surface** ($g = 2$), the **Klein quartic** ($g = 3$, both baseline and high-accuracy), and **Bring's surface** ($g = 4$).

---

## Method Summary

Following the Strohmaier–Uski Selberg heat-trace splitting (`arXiv:1110.2150`) at a cutoff $t_0 > 0$:

$$\log \det'(\Delta; t_0) = -\sum_{0 < \lambda_k \le \Lambda} m_k E_1(\lambda_k t_0) + \frac{g - 1}{t_0} + \frac{g + 2}{3}(\gamma + \ln t_0) - \int_0^{t_0} \frac{R_{\mathrm{id}}(t)}{t}\,dt,$$

where:
- **Large-$t$ eigenvalue sum ($t \ge t_0$):** summed over all positive eigenvalues $\lambda_k \le \Lambda$ in `eig.000`, with multiplicities $m_k$ inferred automatically from the singular-value gap ratio $\sigma_{m+1}/\sigma_m$. Uncomputed high-lying eigenvalues contribute an exponentially small error estimated by the leading Weyl tail $\frac{g-1}{t_0}\bigl(e^{-\Lambda t_0} - \Lambda t_0 E_1(\Lambda t_0)\bigr)$ (optionally subtracted via `--tail-correct`).
- **Small-$t$ Selberg identity term ($0 < t \le t_0$):** evaluated analytically in closed form for the $e^{-t/4}/t$ term plus composite 16-point Gauss–Legendre quadrature (`n_panels = 20` on `[0, 40]`, `< 1e-16` integration error) for the smooth $r/(e^{2\pi r} + 1)$ remainder.
- **Plateau selection ($t_0^*$):** because closed-geodesic hyperbolic terms are omitted (suppressed as $O(e^{-L_{\mathrm{sys}}^2 / (4 t_0)})$), `spectral_determinant.py` selects $t_0^*$ minimizing $|\partial \log \det'(\Delta)/\partial t_0|$ across `[t0_min, t0_max]`.

### Usage

```bash
./hypermodes input.dat
python3 scripts/spectral_determinant.py eig.000 --genus 3 --t0-min 0.08 --t0-max 0.35 --sweep --tail-correct
```

---

## Summary Results

| Surface ($g$) | Modes ($\Lambda$) | `hypermodes` Time | Uncorrected $\det'(\Delta)$ ($t_0^*$) | Tail-Corrected $\det'(\Delta)$ ($t_0^*$) | $\log \det'(\Delta)$ (tail-corr.) | Exact / Benchmark | Relative Diff |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Bolza** ($2$, `N=50`) | `33` / `99` (`100.7096`) | `7.62 s` | `4.7227339424` (`0.14875`) | **`4.7227330661`** (`0.13750`) | `1.552387671454` | `4.72273280444557...` | `+5.54e-8` |
| **Klein quartic** ($3$, `N=32`) | `28` / `197` (`96.9291`) | `26.59 s` | `14.2047351784` (`0.19750`) | **`14.2047351302`** (`0.19375`) | `2.653575368897` | `14.20473512535...` | `+3.43e-10` |
| **Klein quartic HQ** ($3$, `N=44`) | `39` / `273` (`134.3570`) | `86.58 s` | `14.2047351268` (`0.16775`) | **`14.2047351257`** (`0.16775`) | `2.653575368577` | `14.20473512535...` | **`+2.29e-11`** |
| **Bring's surface** ($4$, `N=32`) | `29` / `146` (`46.7463`) | `50.21 s` | `34.7085158151` (`0.32500`) | **`34.7085120214`** (`0.32875`) | `3.546984960081` | — | `~1.1e-7` (raw vs. tail) |

---

## Per-Surface Details

### 1. Bolza Surface ($g = 2$, Validation Benchmark)

- **Spectrum generation:** Legacy symmetric path (`N = 50`, `nb1 = 30`, `nr = 10`, $\lambda \in [0, 102]$, `nsig = 6`), yielding `33` distinct eigenvalues (`99` total modes up to $\lambda = 100.709597$, `max sig_m = 1.761e-11`, `min gap ratio = 1.02e+09`) in `7.62 s`.
- **Exact benchmark** (Strohmaier–Uski; Kalvin `arXiv:2608.01611`):
  $$\det \Delta_B = 4.7227328044455737935557601334449190323388$$
- **Plateau results (`--systole 3.057142`):**
  - Uncorrected: `t0* = 0.148750`, $\det'(\Delta) = 4.722733942404$ ($\log\det' = 1.552387856997$, diff `+1.14e-6`, rel. `+2.41e-7`).
  - Tail-corrected: `t0* = 0.137500`, $\det'(\Delta) = 4.722733066132$ ($\log\det' = 1.552387671454$, diff `+2.62e-7`, rel. `+5.54e-8`), with `weyl_tail = 4.477e-07` and `exp(-L^2/(4*t0*)) = 4.169e-08`.
- **Residual behavior:** The remaining `+2.6e-7` offset matches the omitted short-geodesic hyperbolic sum at $t_0^* = 0.1375$ (`12` systoles of length $3.057142$ weighted by `exp(-L^2/(4*t0*))`).

### 2. Klein Quartic ($g = 3$)

- **Closed-form benchmark (Kalvin, `arXiv:2608.01611`, Theorem 4.5, eq. 4.20):**
  Direct Euler–Maclaurin evaluation of Theorem 4.5 ($\det \Delta_K = \frac{7 \cdot 3^{8/7}}{2^8 \pi^9} \mathcal{G}_K \exp\{-1 + \frac{62}{3}\zeta_R'(-1) + \mathcal{Z}_K\}$, self-checked to `~1e-14` against Hurwitz multiplication identities) gives:
  $$\det \Delta_K = 14.20473512535\ldots, \qquad \log \det \Delta_K = 2.65357536855\ldots$$

- **Baseline run (`N = 32`, `nb1 = 24`, `nbi = 7`, `nsig = 12`, $\lambda \in [2.0, 98.0]$):**
  - Completed in `26.59 s` (`28` distinct / `197` modes up to $\lambda = 96.929102$, `max sig_m = 3.694e-05`, `min gap ratio = 2.25e+02`).
  - Uncorrected: `t0* = 0.197500`, $\det'(\Delta) = 14.204735178422$ (`+5.31e-8`, rel. `+3.74e-9`).
  - Tail-corrected: `t0* = 0.193750`, $\det'(\Delta) = 14.204735130222$ (`+4.87e-9`, rel. `+3.43e-10`).

- **High-accuracy run (`N = 44`, `nb1 = 32`, `nbi = 15`, `nsig = 16`, `rtol = atol = 1e-13`, $\lambda \in [2.0, 140.0]$):**
  - Completed in `86.58 s` (`39` distinct / `273` modes up to $\lambda = 134.356990$, `max sig_m = 1.377e-07`, `min gap ratio = 1.14e+05`).
  - Uncorrected (`t0* = 0.167750`): $\det'(\Delta) = 14.204735126803$ ($\log\det' = 2.653575368656$, diff `+1.45e-9`, rel. `+1.02e-10`).
  - Tail-corrected (`t0* = 0.167750`): **$\det'(\Delta) = 14.204735125675$** ($\log\det' = 2.653575368577$, diff **`+3.25e-10`**, rel. **`+2.29e-11`**), with `weyl_tail = 7.935e-11` and `exp(-L^2/(4*t0*)) = 9.403e-11`.
  - **Accuracy takeaway:** Pushing $\Lambda_{\max}$ from `98` to `140` lets $t_0^*$ drop from `0.194` to `0.168`, balancing `exp(-lam_max*t0*) ~ 1.6e-10` with `exp(-L^2/(4*t0*)) ~ 9.4e-11` and reaching **11 significant digits** (`14.2047351257`) without enumerating closed geodesics. Increasing `nbi` (`7 -> 15`) and basis size (`N: 32 -> 44`, `nb1: 24 -> 32`, `nsig: 12 -> 16`) keeps `max sig_m <= 1.4e-7` and prevents high-degeneracy clusters near $\lambda \in [100, 140]$ from saturating `nsig`.

### 3. Bring's Surface ($g = 4$)

- **Spectrum generation:** `chart_mode = 2` (prism gluing, `N = 32`, `nb1 = 24`, `nr = 10`, $\lambda \in [1.0, 50.0]$, `nsig = 12`), yielding `29` distinct eigenvalues (`146` total modes up to $\lambda = 46.746282$, `max sig_m = 2.904e-05`, `min gap ratio = 6.33e+02`) in `50.21 s`.
- **Plateau results (`--systole 4.795655`):**
  - Uncorrected: `t0* = 0.325000`, $\det'(\Delta) = 34.708515815115$ ($\log\det' = 3.546985069383$, `weyl_tail = 1.363e-07`, `exp(-L^2/(4*t0*)) = 2.074e-08`).
  - Tail-corrected: `t0* = 0.328750`, $\det'(\Delta) = 34.708512021401$ ($\log\det' = 3.546984960081$, `weyl_tail = 1.119e-07`, `exp(-L^2/(4*t0*)) = 2.538e-08`).
- **Stability:** Across $t_0 \in [0.288, 0.363]$, both uncorrected and tail-corrected curves hold flat at **`34.70851–34.70852`** (`~1.1e-7` relative spread between raw and tail-corrected plateaus).
