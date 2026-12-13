# Stress Tests for `hypermodes`

This document describes five challenging benchmark/stress-test cases designed to probe the numerical, topological, and spectral limits of `hypermodes`, provides ready-to-run namelist inputs in `examples/`, and reports full numerical results for **Cases 1–3** and **Case 5**, plus a `[0, 20]` windowed scan for **Case 4**.

---

## Overview of Stress-Test Suite

| Case | Name | Genus $g$ | Stress Axis | Input File(s) |
| --- | --- | :---: | --- | --- |
| **1** | Thin-collar separating pinch | 3 | Spectral collapse ($\lambda \to 0$), ill-conditioned Hankel/Fourier basis | [pinched_g3_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/pinched_g3_input.dat) |
| **2** | 16-sheeted abelian Bolza cover | 17 | High-genus scaling ($32$ pants, $48$ cuffs, $16$ paired charts), `svd_mode = 2` | [bolza_cover_g17_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/bolza_cover_g17_input.dat) |
| **3** | Genus-7 high-symmetry benchmarks (3-sheeted Klein cover & Macbeath Hurwitz surface) | 7 | High-multiplicity irrep clustering (`nsig = 12..18`, $7$/$8$/$9$-fold modes) | [klein_cover_g7_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/klein_cover_g7_input.dat), [macbeath_g7_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/macbeath_g7_input.dat) |
| **4** | High-energy asymmetric $K_4$ scan | 3 | Deep Weyl scan ($\lambda \in [0, 200]$, ~$398$ modes predicted by Weyl's law), `N = 70` | [chaos_g3_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/chaos_g3_input.dat) |
| **5** | Deep Sunada isospectrality check on Buser's $\mathrm{PSL}(2,7)$ pair | 8 | Deep sparse comparison ($\lambda \in [0, 10]$, $N = 36$, ~$70$ modes predicted) | [buser_g8_deep_s1_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_deep_s1_input.dat), [buser_g8_deep_s2_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_deep_s2_input.dat) |

All inputs use `chart_mode = 2` (paired 4-punctured-sphere / 6-holed gluing charts) and can be run directly with `./hypermodes <path_to_input>`.

---

## Case 1: Thin-Collar Pinching (Spectral Collapse & Basis Conditioning)

### Setup and Asymptotic Target

A genus-3 surface is constructed from 4 pairs of pants (`pants(:, 1:4) = [1,2,2], [1,3,4], [3,4,5], [5,6,6]`, all twists `0.0`) consisting of three components of areas $2\pi$, $4\pi$, and $2\pi$ joined in a chain across separating cuffs `1` and `5` of equal pinching length $\ell_p$:

- `ell(1) = ell(5) = ell_p`, `ell(2) = ell(3) = ell(4) = ell(6) = 3.0`
- Discretization & solver: `chart_mode = 2`, `svd_mode = 1` (dense SVD, avoiding ill-conditioned Block-Jacobi iterations as $\ell_p \to 0$ and $\lambda \to 0$), `N = 28`, `nb1 = 32`, `nr = 10`
- Fine-scan sweep grid: `lam0 = 0.0005`, `lam1 = 0.35`, `dlam1 = 0.0005`, `dlam2 = 0.05`, `nsig = 5`, `bisec = .true.`, `nbi = 7`, `sig0 = 0.05`, `tans = .true.`, `rtol = 1.0e-12`, `atol = 1.0e-12`
- Sample file [pinched_g3_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/pinched_g3_input.dat) is configured at $\ell_p = 0.20$ over the focused bracket `lam0 = 0.001`, `lam1 = 0.05` (completed in `12.59 s` on verification, recovering both $\lambda_1$ and $\lambda_2$ identically to the sweep below).

For a symmetric 3-component surface pinched along two separating geodesics of length $\ell_p \to 0$ separating regions of areas $A_1 = 2\pi$, $A_2 = 4\pi$, and $A_3 = 2\pi$, collar degeneration predicts two small eigenvalues collapsing linearly in $\ell_p$:

$$\frac{\lambda_1}{\ell_p} \longrightarrow \frac{1}{2\pi^2} \approx 0.050661, \qquad \frac{\lambda_2}{\ell_p} \longrightarrow \frac{1}{\pi^2} \approx 0.101321, \qquad \frac{\lambda_2}{\lambda_1} \longrightarrow 2.$$

### Observed Results ($\ell_p \in \{0.50, 0.20, 0.10, 0.05\}$, scan $[0.0005, 0.35]$)

| $\ell_p$ | Runtime (s) | $\lambda_1$ | $\lambda_1 / \ell_p$ | $\sigma_1(\lambda_1)$ | $\sigma_2(\lambda_1)$ | $\lambda_2$ | $\lambda_2 / \ell_p$ | $\sigma_1(\lambda_2)$ | $\sigma_2(\lambda_2)$ | $\lambda_2 / \lambda_1$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.50` | `6.29` | `0.029181016` | `0.058362` | `3.13e-08` | `2.47e-02` | `0.065519260` | `0.131039` | `5.41e-08` | `2.68e-02` | `2.2453` |
| `0.20` | `20.49` | `0.010881192` | `0.054406` | `1.17e-06` | `8.05e-03` | `0.023066073` | `0.115330` | `1.92e-06` | `8.28e-03` | `2.1198` |
| `0.10` | `64.66` | `0.005282051` | `0.052821` | `7.02e-05` | `3.53e-03` | `0.010931653` | `0.109317` | `1.13e-04` | `3.57e-03` | `2.0696` |
| `0.05` | `287.09` | `0.002594068` | `0.051881` | `1.69e-04` | `1.58e-03` | `0.005293778` | `0.105876` | `2.67e-04` | `1.59e-03` | `2.0407` |
| $\to 0$ (limit) | — | — | `0.050661` | — | — | — | `0.101321` | — | — | `2.0000` |

**Observations:**
1. Both $\lambda_1/\ell_p$ and $\lambda_2/\ell_p$ converge smoothly and monotonically from above toward $\frac{1}{2\pi^2}$ and $\frac{1}{\pi^2}$, while $\lambda_2/\lambda_1$ approaches $2$ (`2.2453 -> 2.1198 -> 2.0696 -> 2.0407`).
2. As $\ell_p$ decreases from `0.50` to `0.05`, the spectral gap between $\sigma_1$ and $\sigma_2$ shrinks by roughly an order of magnitude (`2.47e-02 / 3.13e-08` down to `1.58e-03 / 1.69e-04`) and the very dense step grid (`dlam1 = 0.0005`) plus collar basis evaluations raise the sweep runtime from `6.29 s` to `287.09 s`.

---

## Case 2: 16-Sheeted Abelian Cover of the Bolza Surface ($g = 17$)

- **Input:** [bolza_cover_g17_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/bolza_cover_g17_input.dat)
- **Topology & Geometry:** Unramified $16$-sheeted cover of the genus-2 Bolza surface (`genus = 17`, `32` pairs of pants, `48` cuffs, `16` paired charts). Cuffs `1:16` have length `4.89690489535615158` and twist `0.5`; cuffs `17:48` have length `3.05714183896199632` and twist `0.0`. Sheets are coupled transitively via `pants(:, 2k+1) = [k+1, 33+k, 17+k]` and `pants(:, 2k+2) = [k+1, 17+((k-1) mod 16), 33+((k-5) mod 16)]` for `k = 0..15`.
- **Solver Configuration:** `chart_mode = 2`, `svd_mode = 2` (sparse CSR + Block-Jacobi LOBPCG), `N = 20`, `nb1 = 16`, `nr = 8`, `nsig = 8`, scan `[3.75, 3.92]`.
- **Why It Is Tough:** Stresses `svd_mode = 2` memory/matrix assembly and iterative convergence on $16$ coupled charts while folding all $3$-fold degenerate Bolza $\lambda_1$ modes into the cover spectrum alongside newly unlocked cover eigenvalues.
- **Verified Smoke Test (`bisec = .false.` at $\lambda = 3.83888725884306$):** Topology check and solve completed in `0.50 s` (`rc = 0`), cleanly isolating the 3-fold lifted Bolza $\lambda_1$:
  - `sig(1:3) = 2.13e-06, 2.18e-06, 2.65e-06` vs. `sig(4:7) = 3.04e-03`, `sig(8) = 1.23e-02`.
- **Observed Full-Scan Results (`./hypermodes examples/bolza_cover_g17_input.dat`, scan `[3.75, 3.92]`):**
  - Completed in **`6.10 s`** (`rc = 0`, `24` scan rows in `sig.000`, `3` refined minima in `eig.000`).
  - Resolves `9` total eigenvalues (counted with multiplicity) across `3` distinct spectral lines — two newly unlocked degenerate cover modes bracketing the 3-fold lifted Bolza $\lambda_1$:

| Index | Refined $\lambda$ | Multiplicity $m$ | $\sigma_1 \dots \sigma_m$ | First non-zero $\sigma_{m+1}$ | Origin |
| :---: | :---: | :---: | :---: | :---: | --- |
| `1` | `3.826115834121` | `4` | `9.92e-07` (4x) | `4.60e-03` | Cover mode ($4$-fold) |
| `2` | `3.838887258844` | `3` | `2.13e-06, 2.18e-06, 2.65e-06` | `3.04e-03` | Lifted Bolza $\lambda_1$ ($3$-fold) |
| `3` | `3.878256648628` | `2` | `1.95e-06` (2x) | `1.23e-02` | Cover mode ($2$-fold) |

---

## Case 3: 3-Sheeted Cyclic Cover of the Klein Quartic ($g = 7$)

- **Input:** [klein_cover_g7_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/klein_cover_g7_input.dat)
- **Topology & Geometry:** Unramified $3$-sheeted cyclic cover of the genus-3 Klein quartic (`genus = 7`, `12` pairs of pants, `18` cuffs, `6` paired charts). All cuffs have length `3.93594624883033` and twist `0.375`, cyclically permuting cuffs `3 -> 9 -> 15 -> 3` across the 3 sheets.
- **Solver Configuration:** `chart_mode = 2`, `svd_mode = 2`, `N = 24`, `nb1 = 20`, `nr = 10`, `nsig = 12`, scan `[2.55, 2.80]`.
- **Why It Is Tough:** Tests high-multiplicity singular-value clustering (`nsig = 12` to resolve all $8$ degenerate lifted Klein quartic $\lambda_1$ eigenmodes simultaneously while monitoring additional cover modes).
- **Verified Smoke Test (`bisec = .false.` at $\lambda = 2.677933$):** Topology check and solve completed in `0.21 s` (`rc = 0`), cleanly resolving all 8 lifted $\lambda_1$ modes:
  - `sig(1:8) = 6.63e-08, 9.27e-08, 2.22e-07, 2.22e-07, 3.16e-07, 3.16e-07, 3.99e-07, 4.92e-07` vs. `sig(9) = 4.87e-03`.
- **Observed Full-Scan Results (`./hypermodes examples/klein_cover_g7_input.dat`, scan `[2.55, 2.80]`):**
  - Completed in **`3.17 s`** (`rc = 0`, `36` scan rows in `sig.000`, `2` refined minima in `eig.000`).
  - Resolves `12` total eigenvalues (counted with multiplicity) across `2` degenerate clusters separated by `0.0128` (`~10,000x` singular-value gap):

| Index | Refined $\lambda$ | Multiplicity $m$ | $\sigma_1 \dots \sigma_m$ | First non-zero $\sigma_{m+1}$ | Origin |
| :---: | :---: | :---: | :---: | :---: | --- |
| `1` | `2.665156051085` | `4` | `2.86e-07, 2.86e-07, 3.40e-07, 3.40e-07` | `3.14e-03` | Cover mode ($4$-fold) |
| `2` | `2.677932901678` | `8` | `5.80e-08 .. 4.91e-07` (`8` modes) | `4.87e-03` | Lifted Klein quartic $\lambda_1$ ($8$-fold) |

- **Macbeath's $g = 7$ Hurwitz Surface ([macbeath_g7_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/macbeath_g7_input.dat)):** Derived an exact all-systole 18-cuff pants decomposition from $\Delta^+(2,3,7) \twoheadrightarrow \operatorname{PSL}(2,8)$ (`ell(1:18) = 5.7962988907103448`, `9` untwisted cuffs, `9` cuffs twisted by `-0.1455795366523525`, `chart_mode = 2`, `svd_mode = 1`, `N = 32`, `nsig = 18`). Full `[0.0, 20.0]` scan completed in **`237.99 s`** (`rc = 0`, `1294` scan rows), followed by `N = 40` (`110.06 s`) and `N = 46` (`154.66 s`) refinements recovering all **`15` distinct eigenvalues (`121` total modes)** below $\lambda = 20$ — every cluster exhibiting pure $\operatorname{PSL}(2,8)$ irrep multiplicities `7`, `8`, or `9` (starting with $\lambda_1 = 1.240109530048$, mult `7`, `gap = 4.37e+08`). Complete table and $\det'(\Delta) \approx 359.58$ estimate are recorded in [MACBEATH_SPECTRUM.md](file:///Users/ville.uski/devel/hypermodes/notes/MACBEATH_SPECTRUM.md).

---

## Case 4: High-Energy Quantum Chaos Scan ($\lambda \in [0, 200]$, Asymmetric $K_4$, $g = 3$)

- **Input:** [chaos_g3_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/chaos_g3_input.dat)
- **Topology & Geometry:** Generic symmetry-broken genus-3 $K_4$ surface (`4` pants, `6` cuffs) with distinct lengths `ell = [3.1, 3.4, 3.7, 4.0, 4.3, 4.6]` and distinct asymmetric twists `twist = [0.11, -0.23, 0.31, -0.17, 0.29, -0.07]`.
- **Solver Configuration:** `chart_mode = 2`, `svd_mode = 0`, `N = 70`, `nb1 = 44`, `nr = 10`, `lam0 = 0.0`, `lam1 = 200.0`, `dlam1 = 0.002`, `dlam2 = 0.08`, `nsig = 8`.
- **Why It Is Tough:** Tests high-frequency Helmholtz accuracy ($N = 70$) and Weyl-regime mode counting (~$398$ eigenvalues predicted up to $\lambda = 200$ for GOE level-spacing statistics without symmetry degeneracies).
- **Verified Smoke Test (`bisec = .false.` at $\lambda = 20.0$):** Topology check and solve completed in `0.14 s` (`rc = 0`, `sig(1) = 5.94e-03`).
- **Observed Windowed Scan Results ([chaos_g3_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/chaos_g3_input.dat) with `lam1 = 20.0`, scan `[0.0, 20.0]`):**
  - Completed in **`213.54 s`** (`rc = 0`, `4830` scan rows in `sig.000`, `39` eigenvalues in `eig.000`, compared against Weyl's law prediction $N_{\text{Weyl}}(20) \approx (g - 1)\lambda = 40$).
  - Every detected eigenvalue is simple (`max(sigma_1) = 1.029e-12`, `min(sigma_2) = 6.012e-03`, minimum spectral gap `sigma_2 / sigma_1 = 4.010e+10`), confirming full breaking of discrete symmetries.
  - Across `38` level spacings (`37` consecutive ratios), the mean adjacent spacing ratio is $\langle r \rangle = 0.5488$ (consistent with the GOE RMT benchmark `0.5307`, well above Poisson `0.3863`).

| Index | $\lambda_n$ | $\sigma_1$ | $\sigma_2$ |
| :---: | :---: | :---: | :---: |
| `1` | `1.436297403994` | `2.001e-15` | `2.705e-01` |
| `2` | `1.983364432220` | `2.545e-15` | `1.297e-01` |
| `3` | `2.297205630651` | `2.486e-15` | `5.290e-02` |
| `4` | `2.440311559385` | `1.833e-15` | `5.919e-02` |
| `5` | `2.783253366829` | `2.014e-15` | `1.269e-01` |
| `...` | `...` | `...` | `...` |
| `35` | `18.209328417009` | `2.330e-15` | `2.910e-02` |
| `36` | `18.565622128328` | `2.386e-15` | `2.249e-02` |
| `37` | `18.850104029575` | `2.338e-15` | `2.129e-02` |
| `38` | `19.224761469395` | `2.683e-15` | `3.122e-02` |
| `39` | `19.929043769105` | `2.644e-15` | `5.430e-02` |

---

## Case 5: Deep Isospectrality Check on Buser's $\mathrm{PSL}(2,7)$ Pair ($g = 8$)

- **Inputs:** [buser_g8_deep_s1_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_deep_s1_input.dat) and [buser_g8_deep_s2_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_deep_s2_input.dat)
- **Topology & Geometry:** Buser's non-isometric isospectral Sunada pair ($g = 8$, `14` pairs of pants, `21` cuffs, `7` paired charts) reusing the exact Fenchel–Nielsen parameters from [buser_g8_s1_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_s1_input.dat) and [buser_g8_s2_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_s2_input.dat).
- **Solver Configuration:** `chart_mode = 2`, `svd_mode = 2`, `N = 36`, `nb1 = 26`, `nr = 10`, `lam0 = 0.0`, `lam1 = 10.0`, `dlam1 = 0.003`, `dlam2 = 0.12`, `nsig = 8`.
- **Why It Is Tough:** Extends isospectral verification from low-lying modes into the higher-density spectral region (~$70$ eigenvalues predicted up to $\lambda = 10.0$) using higher angular resolution (`N = 36`) and the sparse LOBPCG solver (`svd_mode = 2`).
- **Verified Smoke Test (`bisec = .false.` at $\lambda = 1.5$):** Both `S1` and `S2` completed in `0.14 s` (`rc = 0`), with all `8` singular values agreeing to `~1e-13`:
  - `S1 sig(1:5) = 0.0556792848851846, 0.0645930126068972, 0.0669058652863389, 0.0956592469555060, 0.100026323258830`
  - `S2 sig(1:5) = 0.0556792848852017, 0.0645930126068879, 0.0669058652863221, 0.0956592469554868, 0.100026323258843`
- **Observed Full-Scan Results (`[0.0, 10.0]` on [buser_g8_deep_s1_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_deep_s1_input.dat) and [buser_g8_deep_s2_input.dat](file:///Users/ville.uski/devel/hypermodes/examples/buser_g8_deep_s2_input.dat)):**
  - `S1`: completed in **`163.19 s`** (`rc = 0`, `2455` scan rows in `sig.000`, `64` simple eigenvalues in `eig.000`, `max(sigma_1) = 5.167e-09`, minimum spectral gap `sigma_2 / sigma_1 = 3.666e+05`).
  - `S2`: completed in **`178.73 s`** (`rc = 0`, `2455` scan rows in `sig.000`, `64` simple eigenvalues in `eig.000`, `max(sigma_1) = 5.170e-09`, minimum spectral gap `sigma_2 / sigma_1 = 3.664e+05`).
  - **Sunada isospectral match:** `64 / 64` eigenvalues matched one-to-one (`0` multiplicity mismatches, compared against Weyl's leading term $N_{\text{Weyl}}(10) \approx (g - 1)\lambda = 70$) with `max |lam_S1 - lam_S2| = 1.952e-10` and `max relative diff = 3.590e-11`.

| Index | `S1` $\lambda_n$ | `S1` $\sigma_1$ | `S2` $\lambda_n$ | `S2` $\sigma_1$ | $|\lambda_{n,S1} - \lambda_{n,S2}|$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1` | `0.270874474211` | `3.76e-10` | `0.270874474210` | `4.16e-10` | `5.01e-13` |
| `2` | `0.285243410487` | `2.08e-10` | `0.285243410489` | `3.17e-10` | `1.83e-12` |
| `3` | `0.794490963952` | `2.52e-10` | `0.794490963948` | `3.96e-10` | `3.36e-12` |
| `4` | `0.804546779885` | `3.12e-10` | `0.804546779884` | `1.87e-10` | `1.02e-12` |
| `5` | `1.288207383521` | `3.07e-10` | `1.288207383510` | `2.10e-10` | `1.07e-11` |
| `...` | `...` | `...` | `...` | `...` | `...` |
| `60` | `9.310811809665` | `1.37e-10` | `9.310811809664` | `1.11e-10` | `1.11e-12` |
| `61` | `9.427789374916` | `1.71e-10` | `9.427789374912` | `1.45e-10` | `4.09e-12` |
| `62` | `9.703882434682` | `1.35e-10` | `9.703882434704` | `1.78e-10` | `2.15e-11` |
| `63` | `9.819680980897` | `1.34e-10` | `9.819680980925` | `2.69e-10` | `2.80e-11` |
| `64` | `9.979219315950` | `3.14e-10` | `9.979219315976` | `2.86e-10` | `2.58e-11` |
