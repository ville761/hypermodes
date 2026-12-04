# Spectral Determinant Estimates from `hypermodes`

This note documents the zeta-regularized spectral determinant $\det'(\Delta) = \exp(-\zeta_\Delta'(0))$ estimates produced by [spectral_determinant.py](file:///Users/ville.uski/devel/hypermodes/scripts/spectral_determinant.py) from `hypermodes` eigenvalue spectra (`eig.000`), validates them against high-precision closed-form benchmarks in Kalvin (`arXiv:2608.01611`) and Strohmaier–Uski (`arXiv:1110.2150`), and reports estimates for the **Bolza surface** ($g = 2$), the **Klein quartic** ($g = 3$), and **Bring's surface** ($g = 4$).

---

## Method Summary

Following the Strohmaier–Uski Selberg heat-trace splitting (`arXiv:1110.2150`) at a cutoff $t_0 > 0$:

$$\log \det'(\Delta; t_0) = -\sum_{0 < \lambda_k \le \Lambda} m_k E_1(\lambda_k t_0) + \frac{g - 1}{t_0} + \frac{g + 2}{3}(\gamma + \ln t_0) - \int_0^{t_0} \frac{R_{\mathrm{id}}(t)}{t}\,dt,$$

where:
- **Large-$t$ eigenvalue sum ($t \ge t_0$):** summed over all positive eigenvalues $\lambda_k \le \Lambda$ in `eig.000`, with multiplicities $m_k$ inferred automatically from the singular-value gap ratio $\sigma_{m+1}/\sigma_m$. Uncomputed high-lying eigenvalues contribute an exponentially small error estimated by the leading Weyl tail $\frac{g-1}{t_0}\bigl(e^{-\Lambda t_0} - \Lambda t_0 E_1(\Lambda t_0)\bigr)$ (optionally subtracted via `--tail-correct`).
- **Small-$t$ Selberg identity term ($0 < t \le t_0$):** evaluated analytically in closed form for the $e^{-t/4}/t$ term plus an exponentially convergent 1D composite trapezoidal integral for the $r/(e^{2\pi r} + 1)$ remainder (`n_quad = 800`, `u_max = 40.0`).
- **Plateau selection ($t_0^*$):** because closed-geodesic hyperbolic terms are omitted (suppressed as $O(e^{-L_{\mathrm{sys}}^2 / (4 t_0)})$), `spectral_determinant.py` selects $t_0^*$ minimizing $|\partial \log \det'(\Delta)/\partial t_0|$ across `[t0_min, t0_max]`.

### Usage

```bash
./hypermodes input.dat
python3 scripts/spectral_determinant.py eig.000 --genus 3 --t0-min 0.10 --t0-max 0.40 --sweep --tail-correct
```

---

## Summary Results

| Surface ($g$) | Modes ($\Lambda$) | `hypermodes` Time | Uncorrected $\det'(\Delta)$ ($t_0^*$) | Tail-Corrected $\det'(\Delta)$ ($t_0^*$) | $\log \det'(\Delta)$ (tail-corr.) | Exact / Benchmark | Relative Diff |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Bolza** ($2$) | `33` / `99` (`100.7096`) | `6.99 s` | `4.7227357789` (`0.14875`) | **`4.7227347341`** (`0.13375`) | `1.552388024636` | `4.72273280444557...` | `+4.09e-7` |
| **Klein quartic** ($3$) | `28` / `197` (`96.9291`) | `23.09 s` | **`14.2047481363`** (`0.16750`) | `14.2047494795` (`0.19375`) | `2.653576379069` | `14.20473512535...` | `+9.16e-7` / `+1.01e-6` |
| **Bring's surface** ($4$) | `29` / `146` (`46.7463`) | `41.76 s` | `34.7086003272` (`0.30625`) | **`34.7086005186`** (`0.32875`) | `3.546987509803` | — | `~2e-7` (internal plateau) |

---

## Per-Surface Details

### 1. Bolza Surface ($g = 2$, Validation Benchmark)

- **Spectrum generation:** Legacy symmetric path (`N = 50`, `nb1 = 30`, `nr = 10`, $\lambda \in [0, 102]$, `nsig = 6`), yielding `33` distinct eigenvalues (`99` total modes up to $\lambda = 100.709597$, `max sig_m = 1.761e-11`, `min gap ratio = 1.02e+09`) in `6.99 s`.
- **Exact benchmark** (Strohmaier–Uski; Kalvin `arXiv:2608.01611`):
  $$\det \Delta_B = 4.7227328044455737935557601334449190323388$$
- **Plateau results (`--systole 3.057142`):**
  - Uncorrected: `t0* = 0.148750`, $\det'(\Delta) = 4.722735778882$ ($\log\det' = 1.552388245856$, diff `+2.97e-6`, rel. `+6.30e-7`).
  - Tail-corrected: `t0* = 0.133750`, $\det'(\Delta) = 4.722734734118$ ($\log\det' = 1.552388024636$, diff `+1.93e-6`, rel. `+4.09e-7`), with `weyl_tail = 6.880e-07` and `exp(-L^2/(4*t0*)) = 2.589e-08`.
- **Residual behavior:** The small `+1.9e-6` upward offset matches the omitted short-geodesic hyperbolic sum at $t_0^* = 0.13375$.

### 2. Klein Quartic ($g = 3$)

- **Spectrum generation:** `chart_mode = 2` ($K_4$ gluing, `N = 32`, `nb1 = 24`, `nr = 10`, $\lambda \in [2.0, 98.0]$, `nsig = 12`), yielding `28` distinct eigenvalues (`197` total modes up to $\lambda = 96.929102$, `max sig_m = 3.694e-05`, `min gap ratio = 2.25e+02`) in `23.09 s`.
- **Closed-form benchmark (Kalvin, `arXiv:2608.01611`, Theorem 4.5, eq. 4.20):**
  Direct Euler–Maclaurin evaluation of Theorem 4.5 ($\det \Delta_K = \frac{7 \cdot 3^{8/7}}{2^8 \pi^9} \mathcal{G}_K \exp\{-1 + \frac{62}{3}\zeta_R'(-1) + \mathcal{Z}_K\}$, self-checked to `~1e-14` against Hurwitz multiplication identities) gives:
  $$\det \Delta_K = 14.20473512535\ldots, \qquad \log \det \Delta_K = 2.65357536855\ldots$$
- **Plateau results (`--systole 3.935946`):**
  - Uncorrected: `t0* = 0.167500`, $\det'(\Delta) = 14.204748136266$ ($\log\det' = 2.653576284509$, diff `+1.30e-5`, rel. `+9.16e-7`).
  - Tail-corrected: `t0* = 0.193750`, $\det'(\Delta) = 14.204749479461$ ($\log\det' = 2.653576379069$, diff `+1.44e-5`, rel. `+1.01e-6`), with `weyl_tail = 3.483e-09` and `exp(-L^2/(4*t0*)) = 2.083e-09`.
- **Comparison:** Agreement between `hypermodes` ($N = 32$, identity-only splitting) and Theorem 4.5 reaches 6 significant digits (`14.2047`).

### 3. Bring's Surface ($g = 4$)

- **Spectrum generation:** `chart_mode = 2` (prism gluing, `N = 32`, `nb1 = 24`, `nr = 10`, $\lambda \in [1.0, 50.0]$, `nsig = 12`), yielding `29` distinct eigenvalues (`146` total modes up to $\lambda = 46.746282$, `max sig_m = 2.904e-05`, `min gap ratio = 6.33e+02`) in `41.76 s`.
- **Plateau results (`--systole 4.795655`):**
  - Uncorrected: `t0* = 0.306250`, $\det'(\Delta) = 34.708600327196$ ($\log\det' = 3.546987504290$, `weyl_tail = 3.664e-07`, `exp(-L^2/(4*t0*)) = 7.023e-09`).
  - Tail-corrected: `t0* = 0.328750`, $\det'(\Delta) = 34.708600518556$ ($\log\det' = 3.546987509803$, `weyl_tail = 1.119e-07`, `exp(-L^2/(4*t0*)) = 2.538e-08`).
- **Stability:** Across $t_0 \in [0.250, 0.363]$, both uncorrected and tail-corrected estimates hold steady at **`34.70860`** (agreeing to `~2e-7` at $t_0^*$).
