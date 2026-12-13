# Genus Scaling Benchmark for Computing $\lambda_1$ ($g = 2 \dots 20$)

This note records wall-clock runtime scaling to compute the first positive Laplace eigenvalue $\lambda_1$ on typical (non-extreme) closed hyperbolic surfaces across genus $g \in \{2, 3, 4, 6, 8, 10, 12, 16, 20\}$ and four target accuracy tiers ($\sim 10^{-5}$ to $\sim 10^{-10+}$).

![Wall-clock runtime vs. genus g across target accuracy tiers](figures/genus_scaling.svg)

---

## Benchmark Setup

- **Surfaces:** Deterministic, well-conditioned paired-chart surfaces (`chart_mode = 2`, $2g - 2$ pairs of pants glued along $3g - 3$ cuffs with lengths $\ell \in [3.4, 4.2]$ and twists $\in [-0.23, 0.23]$, avoiding short-cuff or long-collar extremes).
- **Solver configuration:** `svd_mode = 0` (automatically switches from dense SVD to sparse Block-Jacobi LOBPCG once $n_{\text{charts}} = g - 1 \ge 4$ and $N_{\text{col}} = 2(g - 1)(2N + 1) > 500$), `nr = 10`, `nsig = 4`, `sig0 = 0.05`, `bisec = .true.`, `tans = .true.`, `rtol = atol = 1.0e-13`, scan interval $[0.05,\ \lambda_{\text{ref}} + 0.08]$, executed on an 8-core machine. Zero sparse-to-dense fallbacks occurred across all runs.
- **Reference values:** Computed separately for each surface using `task = 3`, `N = 36`, `nb1 = 30`, `nbi = 18`, `dlam1 = 1.0e-5`.

| Tier | Target $|\lambda_1 - \lambda_{\text{ref}}|$ | `N` | `nb1` | `nbi` | Coarse `dlam1` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `~1e-5` | $\sim 10^{-5}$ | 12 | 10 | 4 (`6` at $g \ge 16$) | `0.02` (`0.01` at $g=16$, `0.005` at $g=20$) |
| `~1e-7` | $\sim 10^{-7}$ | 16 | 14 | 7 (`8` at $g=20$) | `0.01` (`0.005` at $g=20$) |
| `~1e-9` | $\sim 10^{-9}$ | 22 | 18 | 11 | `0.005` |
| `~1e-10+` | $\le 2 \times 10^{-10}$ | 30 | 24 | 16 | `0.005` |

*(At $g = 16$ and $g = 20$, shrinking `dlam1` and slightly increasing `nbi` prevents the coarse scan from stepping past $\lambda_1$ onto a nearby mode.)*

---

## End-to-End `task = 1` Scan Timings and Achieved Accuracy

| Genus $g$ | $\lambda_1$ (`N = 36` ref) | $\sim 10^{-5}$ ($N=12$) | $\sim 10^{-7}$ ($N=16$) | $\sim 10^{-9}$ ($N=22$) | $\sim 10^{-10+}$ ($N=30$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 2 | `2.576145931562` | `0.032 s` (dense, `9.0e-6`) | `0.057 s` (dense, `6.1e-7`) | `0.124 s` (dense, `9.2e-9`) | `0.313 s` (dense, `2.3e-11`) |
| 3 | `0.885355473158` | `0.050 s` (dense, `3.4e-7`) | `0.106 s` (dense, `1.2e-7`) | `0.247 s` (dense, `3.5e-9`) | `0.773 s` (dense, `8.3e-13`) |
| 4 | `0.911665003364` | `0.088 s` (dense, `1.1e-5`) | `0.207 s` (dense, `2.8e-7`) | `0.552 s` (dense, `9.5e-9`) | `1.223 s` (dense, `2.8e-12`) |
| 6 | `0.915038838297` | `0.401 s` (dense, `5.4e-6`) | `1.122 s` (dense, `1.7e-7`) | `1.542 s` (dense, `3.3e-9`) | `3.032 s` (sparse, `2.0e-11`) |
| 8 | `0.608041647195` | `0.488 s` (dense, `5.7e-6`) | `0.953 s` (dense, `1.8e-7`) | `1.835 s` (sparse, `4.1e-9`) | `3.628 s` (sparse, `1.7e-10`) |
| 10 | `0.393524678620` | `0.744 s` (dense, `9.4e-7`) | `1.080 s` (sparse, `5.6e-8`) | `2.518 s` (sparse, `6.9e-10`) | `4.844 s` (sparse, `4.8e-11`) |
| 12 | `0.391529696965` | `0.600 s` (sparse, `2.6e-6`) | `1.558 s` (sparse, `9.3e-9`) | `3.454 s` (sparse, `4.9e-10`) | `6.662 s` (sparse, `7.0e-11`) |
| 16 | `0.338378990470` | `1.429 s` (sparse, `3.0e-6`) | `2.509 s` (sparse, `2.6e-8`) | `5.939 s` (sparse, `8.7e-10`) | `12.054 s` (sparse, `1.8e-11`) |
| 20 | `0.281400659256` | `2.952 s` (sparse, `2.4e-6`) | `5.459 s` (sparse, `6.3e-8`) | `10.694 s` (sparse, `1.5e-9`) | `20.759 s` (sparse, `5.8e-11`) |

*(Values in parentheses report the active SVD backend under `svd_mode = 0` and achieved error $|\lambda_1 - \lambda_{\text{ref}}|$.)*

---

## Single-Point Evaluation Time and Fitted Scaling Exponents

| Genus $g$ | $\sim 10^{-5}$ (`N=12`, $N_{\text{col}}$) | $\sim 10^{-7}$ (`N=16`, $N_{\text{col}}$) | $\sim 10^{-9}$ (`N=22`, $N_{\text{col}}$) | $\sim 10^{-10+}$ (`N=30`, $N_{\text{col}}$) |
| :---: | :---: | :---: | :---: | :---: |
| 2 | `0.014 s` (`50`) | `0.013 s` (`66`) | `0.018 s` (`90`) | `0.020 s` (`122`) |
| 3 | `0.017 s` (`100`) | `0.022 s` (`132`) | `0.025 s` (`180`) | `0.032 s` (`244`) |
| 4 | `0.020 s` (`150`) | `0.026 s` (`198`) | `0.036 s` (`270`) | `0.053 s` (`366`) |
| 6 | `0.041 s` (`250`) | `0.060 s` (`330`) | `0.065 s` (`450`) | `0.092 s` (`610`) |
| 8 | `0.046 s` (`350`) | `0.062 s` (`462`) | `0.083 s` (`630`) | `0.116 s` (`854`) |
| 10 | `0.072 s` (`450`) | `0.076 s` (`594`) | `0.100 s` (`810`) | `0.160 s` (`1098`) |
| 12 | `0.071 s` (`550`) | `0.091 s` (`726`) | `0.132 s` (`990`) | `0.207 s` (`1342`) |
| 16 | `0.097 s` (`750`) | `0.135 s` (`990`) | `0.202 s` (`1350`) | `0.303 s` (`1830`) |
| 20 | `0.147 s` (`950`) | `0.236 s` (`1254`) | `0.362 s` (`1710`) | `0.514 s` (`2318`) |

Fitted power-law exponents $T \propto g^\alpha$ over the sparse-crossover / asymptotic regime $g \in [6, 20]$:

| Metric | $\sim 10^{-5}$ | $\sim 10^{-7}$ | $\sim 10^{-9}$ | $\sim 10^{-10+}$ |
| :--- | :---: | :---: | :---: | :---: |
| Total scan exponent $\alpha_{\text{scan}}$ | `1.58` | `1.34` | `1.63` | `1.63` |
| Single-point exponent $\alpha_{\text{pt}}$ | `1.05` | `1.13` | `1.40` | `1.42` |

---

## Key Takeaways

1. **Sub-quadratic scaling up to $g = 20$:** Once $N_{\text{col}} > 500$ ($g = 6$ at $N = 30$, $g = 8$ at $N = 22$, $g = 10$ at $N = 16$, $g = 12$ at $N = 12$), automatic switching to sparse Block-Jacobi LOBPCG avoids $O(g^3)$ dense SVD scaling, yielding $T_{\text{pt}} \propto g^{1.05\text{–}1.42}$ and $T_{\text{scan}} \propto g^{1.34\text{–}1.63}$ (with `0` dense fallbacks).
2. **Modest cost per extra precision:** Going from $\sim 10^{-5}$ (`N = 12`) to $\sim 10^{-10+}$ (`N = 30`) at fixed genus adds roughly a $7\text{–}10\times$ runtime factor (`0.31 s` at $g = 2$, `3.03 s` at $g = 6$, `20.76 s` at $g = 20$).
3. **High-genus step-size (`dlam1`) rule:** Because Weyl's law gives a mean eigenvalue spacing of $\sim 1 / (g - 1)$, `dlam1` should be tightened as $g$ increases. On the $g = 20$ surface ($\lambda_1 = 0.281401$, $\lambda_2 \approx 0.288795$, separation `0.0074`), running with `dlam1 = 0.02` or `0.01` stepped past $\lambda_1$ and converged onto $\lambda_2$, whereas `dlam1 = 0.005` resolved $\lambda_1$ across every accuracy tier.
