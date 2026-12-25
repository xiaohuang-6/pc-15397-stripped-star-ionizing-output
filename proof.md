# PC-015397: Simplified Metallicity-Dependent (`Z = 0.002`) Binary-Stripped-Star Ionizing Photon Budget and Benchmark Against Götberg et al. (2019) Table 4

## 1. Scope of Claim (Revision 2)

This submission (**partial result**) pairs our unchanged legacy synthetic blackbody sensitivity study (`data/solve.cpp.gz`) with a **simplified, parametric, metallicity-dependent (`Z = 0.002` and `Z = 0.014`) binary-population model** (`data_z002/solve_z002.py`) coupled to published non-LTE CMFGEN stripped-star tables and metallicity-dependent lifetimes, benchmarked per total stellar mass against Götberg et al. (2019) Table 4 (`Z = 0.002`).

In **revision 2**, we make two substantive corrections requested in review:
1. **Withdrawal of the late-expansion `23–40%` stripping-reduction claim:** The revision-1 ratios `f_strip(Z=0.002)/f_strip(Z=0.014) = 0.766, 0.739` at `M_init = 16, 18 M_sun` came from an undocumented `100 R_sun` radius cap switched on for `Z <= 0.002, M_init >= 15 M_sun` in `solve_z002.py`. We have **removed that cap** (turning `16` and `18 M_sun` into `1.002` and `0.985`, and `1.012, 1.008, 0.998, 0.996` at `16–40 M_sun` when the heuristic logistic is also disabled) and **withdrawn** the `23–40%` reduction claim. We also explicitly reconcile our `M_init <= 20 M_sun` domain with **Hovis-Afflerbach et al. (2025, [arXiv:2412.05356](https://arxiv.org/abs/2412.05356))** Table 1 (cited as Götberg et al. 2024 in revision 1).
2. **Explicit accounting of assumptions and parameter sensitivity:** We drop the earlier claim of parameter-free first-principles agreement. The agreement with Götberg et al. (2019) Table 4 is a **simplified reproduction that depends on chosen parameters** — specifically the assumed radius scalings (`r_ZAMS`, `r_TAMS`, `r_HG`, `2 M_sun` logistic) and constant common-envelope survival fraction (`p_CE = 0.35`) documented in Section 2.2 and tested via one-factor-at-a-time sensitivity sweeps in Section 4.2.

All results remain **partial** (open-source analytical/tabular synthesis rather than self-consistent binary stellar evolution + radiative transfer + accretor rejuvenation).

---

## 2. Model Specification: Published Inputs vs. Explicit Assumptions

### 2.1 Published Inputs
1. **Non-LTE CMFGEN stripped-star grids:** `23` models each at $Z = 0.002$ and $Z = 0.014$ ($X_{\mathrm{He,c}} = 0.5$, $M_{\mathrm{init}} \in [2.0, 18.17]\,M_\odot$, $M_{\mathrm{strip}} \in [0.39, 7.23]\,M_\odot$ at $Z = 0.002$ and $[0.35, 6.72]\,M_\odot$ at $Z = 0.014$) from Götberg et al. (2018, A&A 615, A78, [arXiv:1802.03018](https://arxiv.org/abs/1802.03018), `table_param_002.tex` and `table_param.tex`). Log-linearly extrapolated on $[18.17, 20.0]\,M_\odot$ to reach Götberg et al. (2019)'s $20\,M_\odot$ ceiling.
2. **IMF, binary statistics, and mass-transfer stability thresholds:** Following Götberg et al. (2019, A&A 629, A134, [arXiv:1908.06102](https://arxiv.org/abs/1908.06102), Sec. 2.2): Kroupa (2001) IMF on $[0.1, 100]\,M_\odot$ normalized to $10^6\,M_\odot$, Moe & Di Stefano (2017) binary fraction $f_{\mathrm{bin}}(M_1) = \mathrm{clip}(0.09 + 0.63\log_{10}(M_1/M_\odot), 0, 1)$, flat $q \in [0.1, 1]$, Sana et al. (2012) period law for $M_1 \ge 15\,M_\odot$ and Öpik flat-in-$\log_{10} P$ below $15\,M_\odot$ on $[P_{\min}(M_1,q), 10^{3.7}\,\mathrm{d}]$, Eggleton (1983) ZAMS Roche-lobe radius, and stability thresholds $q_{\mathrm{crit,MS}} = 0.65$, $q_{\mathrm{crit,HG}} = 0.40$ (cited there from de Mink et al. 2007 and Hurley et al. 2002).
3. **Metallicity-dependent stellar lifetimes:** Hurley, Pols & Tout (2000, MNRAS 315, 543, [astro-ph/0001295](https://arxiv.org/abs/astro-ph/0001295), Eqs. 4–6 and Eq. 79; verified directly from `mnpap2.tex`).

### 2.2 Explicit Assumptions (Not Taken From Evolutionary Tracks or Literature Formulas)
Every one of the following prescriptions in `data_z002/solve_z002.py` is a **chosen modeling assumption**:
- **ZAMS radius proxy:** $r_{\mathrm{ZAMS}}(M, Z) = 1.06\,(M/M_\odot)^{0.57}\,(Z/0.014)^{0.08}\,R_\odot$ — assumed power-law scaling used solely to set minimum contact period $P_{\min}$ via Kepler's third law.
- **TAMS radius factor:** $r_{\mathrm{TAMS}} = 2.6\,r_{\mathrm{ZAMS}}$ — assumed constant expansion factor separating Case A and Case B periods (not read from MESA tracks).
- **Pre-He-ignition / HG maximum radius:** $r_{\mathrm{HG,solar}}(M) = \min\!\big(1200,\,40\,(M/3)^{1.35}\big)\,R_\odot$ — assumed parametric scaling setting the Case B upper period boundary.
- **Low-$Z$ late-expansion logistic:** $f_{\mathrm{HE}}(M_1, Z) = \big[1 + \exp((M_1 - M_{\mathrm{init,drop}})/2.0)\big]^{-1}$ with $M_{\mathrm{init,drop}} = 21.0\,(M_{\mathrm{strip,drop}}/8.6)$ (referencing $M_{\mathrm{strip,drop}} = 8.6\,M_\odot$ at $Z = 0.002$ from Hovis-Afflerbach et al. 2025, `arXiv:2412.05356`, for the midpoint only) and blending $r_{\mathrm{HG}} = r_{\mathrm{TAMS}} + (r_{\mathrm{HG,solar}} - r_{\mathrm{TAMS}})\,(0.25 + 0.75\,f_{\mathrm{HE}})$ — assumed heuristic smoothing (2 $M_\odot$ width and `0.25` floor), **not** derived from published radius tracks. The undocumented revision-1 `100 R_sun` cap for `Z <= 0.002, M_1 >= 15 M_sun` has been **removed**.
- **Common-envelope survival fraction:** $p_{\mathrm{CE}} = 0.35$ (varied across $[0.15, 0.55]$) — assumed constant survival probability for $q < 0.40$ HG systems, replacing the explicit $\alpha_{\mathrm{CE}} = 1, \lambda_{\mathrm{CE}} = 0.5$ binding-energy criterion used by Götberg et al. (2019, Sec. 2.2).

---

## 3. Lifetimes, Cap-Free Stripping Ratios, and Reconciliation with Hovis-Afflerbach et al. (2025)

### 3.1 Hurley, Pols & Tout (2000) Lifetimes vs. Götberg et al. (2019) Table 7

| $M_{\mathrm{init}}$ [$M_\odot$] | $t_{\mathrm{MS}}$ (HPT2000, $Z=0.014$) [Myr] | $t_{\mathrm{MS}}$ (HPT2000, $Z=0.002$) [Myr] | $t_{\mathrm{MS}}$ (G19 Table 7) [Myr] | $t_{\mathrm{HeMS}}$ (HPT2000 Eq. 79) [Myr] | $t_{\mathrm{He}}$ (G19 Table 7 est.) [Myr] |
|---:|---:|---:|---:|---:|---:|
| 8.15 | 36.47 | 36.87 | ~37.0 | 3.938 | ~3.00 |
| 12.17 | 18.00 | 19.24 | ~18.7 | 1.586 | ~1.25 |
| 18.17 | 10.19 | 11.18 | ~10.6 | 0.873 | ~0.625 |

(The `~25–30%` longer `t_HeMS` relative to G19's `X_He,c = 0.9 → 0.1` window reflects pure-He vs. thin-H-envelope stars and minor wind mass loss.)

### 3.2 Cap-Free Stripping Probability Diagnostics (`p_CE = 0.35`, No `100 R_sun` Cap)

| $M_{\mathrm{init}}$ [$M_\odot$] | $f_{\mathrm{strip}}(Z=0.002)$ (logistic ON) | $f_{\mathrm{strip}}(Z=0.002)$ (logistic OFF) | $f_{\mathrm{strip}}(Z=0.014)$ | Ratio ON `0.002/0.014` | Ratio OFF `0.002/0.014` |
|---:|---:|---:|---:|---:|---:|
| 3.0 | 0.1351 | 0.1351 | 0.1306 | 1.034 | 1.034 |
| 5.0 | 0.2149 | 0.2149 | 0.2096 | 1.025 | 1.025 |
| 8.0 | 0.3044 | 0.3045 | 0.2988 | 1.019 | 1.019 |
| 12.0 | 0.3940 | 0.3948 | 0.3892 | 1.012 | 1.015 |
| 16.0 | 0.4688 | 0.4733 | 0.4678 | **1.002** | **1.012** |
| 18.0 | 0.4878 | 0.4993 | 0.4954 | **0.985** | **1.008** |
| 25.0\* | 0.4811 | 0.5759 | 0.5769 | 0.834\* | 0.998 |
| 40.0\* | 0.5022 | 0.6266 | 0.6291 | 0.798\* | 0.996 |

\*Above $M_{\mathrm{init}} = 20\,M_\odot$ (outside the G18 grid and outside our population integral), the `0.834` and `0.798` ratios reflect solely the assumed heuristic `2 M_sun` logistic with `0.25` floor, **not** published stellar radius tracks. With the revision-1 `100 R_sun` cap removed, the revision-1 `0.766 / 0.739 / 0.670 / 0.596` (`23–40%` deficit) claim is **withdrawn**.

### 3.3 Continuous Star Formation Reconciliation vs. Hovis-Afflerbach et al. (2025) Table 1 (`1 M_sun yr^-1`)

| $M_{\mathrm{strip}}$ bin [$M_\odot$] | Our $Z=0.002$ model | HA25 Table 1 ($Z=0.002$) | Our $Z=0.014$ model | HA25 Table 1 ($Z=0.014$) |
|---:|---:|---:|---:|---:|
| `1.0–1.4` | 19,703.6 | 17,168 ± 140 | 18,426.7 | 14,733 ± 133 |
| `1.4–2.6` | 11,670.6 | 10,655 ± 104 | 10,241.3 | 9,044 ± 87 |
| `2.6–5.0` | 2,856.8 | 2,913 ± 61 | 2,565.6 | 2,579 ± 46 |
| `5.0–10.0` | 921.6\* | 1,067 ± 30 | 693.3\* | 912 ± 30 |
| `>10.0` | *not modeled* | **63 ± 9** | *not modeled* | **301 ± 16** |

\*The `G18` grid covers $M_{\mathrm{init}} \in [2.0, 18.17]\,M_\odot$ ($M_{\mathrm{strip}} \le 7.23\,M_\odot$ at $Z = 0.002$; extended log-linearly to $20.0\,M_\odot$), omitting `M_strip` between `~8` and `10 M_sun`.

**Reconciliation with Table 1 of `arXiv:2412.05356`:**
- In the `5–10 M_sun` bin, Hovis-Afflerbach et al. (2025) Table 1 shows **no low-metallicity deficit**: `1,067 ± 30` at $Z = 0.002$ vs. `912 ± 30` at $Z = 0.014$ (ratio `1.17×`). Our cap-free model qualitatively preserves that sign (`921.6` vs. `693.3`, whereas the revision-1 `100 R_sun` cap erroneously suppressed `Z = 0.002` down to `785.4`).
- The strong late-expansion deficit reported in `arXiv:2412.05356` occurs at **$M_{\mathrm{strip}} > 10\,M_\odot$**, dropping by **`~4.8×` (`79%`)** from `301 ± 16` ($Z = 0.014$) to `63 ± 9` ($Z = 0.002$). Because our model integrates only $M_{\mathrm{init}} \in [2.0, 20.0]\,M_\odot$, it does **not** sample that regime and therefore makes no physical claim on the magnitude of low-$Z$ late-expansion suppression.

---

## 4. Normalized-per-`M_sun` Comparison Against Götberg et al. (2019) Table 4 (`Z = 0.002`)

Table 4 of Götberg et al. (2019) (`Table_parameters_Z0.002.tex`) reports $\log_{10} Q$ for a **$10^6\,M_\odot$ co-eval burst** at $Z = 0.002$. We normalize every entry to **$1\,M_\odot$ total cluster mass** (`s⁻¹ M_sun⁻¹`) and compute exact reference shares $f_{\mathrm{ref}} = 10^{\log Q_{\mathrm{strip}}} / (10^{\log Q_{\mathrm{strip}}} + 10^{\log Q_{\mathrm{SB99}}})$.

| Age [Myr] | $N_{\mathrm{strip}}$ (per $10^6 M_\odot$) | $Q_{\mathrm{strip,HI}}/M$ mod / ref [s⁻¹ M_sun⁻¹] | $\Delta_{\mathrm{HI}}$ [dex] | $f_{\mathrm{HI}}$ mod / ref | $Q_{\mathrm{strip,HeI}}/M$ mod / ref [s⁻¹ M_sun⁻¹] | $\Delta_{\mathrm{HeI}}$ [dex] | $Q_{\mathrm{strip,HeII}}/M$ mod / ref [s⁻¹ M_sun⁻¹] | $\Delta_{\mathrm{HeII}}$ [dex] | He II `NLTE − BB` [dex] |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2–7 | 0.0 | `0 / 0` | — | `0.000 / 0.000` | `0 / 0` | — | `0 / 0` | — | — |
| 11 | 126.3 | `8.82e44 / 7.94e44` | `+0.046` | `0.816 / 0.799` | `5.57e44 / 5.01e44` | `+0.046` | `4.81e42 / 3.98e42` | `+0.082` | `−0.874` |
| 20 | 130.6 | `2.57e44 / 2.51e44` | `+0.010` | `0.953 / 0.952` | `1.29e44 / 1.58e44` | `−0.090` | `1.28e41 / 1.58e41` | `−0.092` | `−1.264` |
| 30 | 148.8 | `1.03e44 / 1.26e44` | `−0.085` | `0.970 / 0.976` | `4.54e43 / 6.31e43` | `−0.143` | `1.99e40 / 3.16e40` | `−0.201` | `−1.365` |
| 50 | 185.9 | `3.82e43 / 5.01e43` | `−0.118` | `0.987 / 0.990` | `1.52e43 / 2.00e43` | `−0.118` | `1.16e39 / 1.58e39` | `−0.134` | `−1.703` |
| 100 | 263.3 | `1.11e43 / 1.26e43` | `−0.055` | `0.997 / 0.998` | `2.87e42 / 3.16e42` | `−0.041` | `1.05e37 / 1.58e37` | `−0.179` | `−2.575` |
| 200 | 356.7 | `1.89e42 / 2.00e42` | `−0.024` | `1.000 / 1.000` | `1.40e41 / 1.58e41` | `−0.053` | `5.41e35 / 2.51e35` | `+0.333` | `−2.550` |
| 300 | 424.1 | `4.24e41 / 3.98e41` | `+0.028` | `1.000 / 1.000` | `6.52e40 / 6.31e40` | `+0.014` | `5.89e35 / 5.01e35` | `+0.070` | `−1.605` |
| 500 | 554.8 | `1.91e40 / 1.58e40` | `+0.080` | `1.000 / 1.000` | `4.33e38 / 3.98e38` | `+0.036` | `9.36e33 / 5.01e33` | `+0.271` | `−2.051` |
| 800 | 726.9 | `1.45e39 / 1.00e39` | `+0.162` | `1.000 / 1.000` | `2.81e36 / 1.58e36` | `+0.249` | `3.07e30 / 1.26e30` | `+0.387` | `−4.121` |
| 1000 | 388.7 | `4.44e38 / 2.00e38` | `+0.347` | `1.000 / 1.000` | `3.61e35 / 1.58e35` | `+0.358` | `4.85e28 / 1.58e28` | `+0.485` | `−5.141` |

Across all `8` overlapping post-turnoff epochs (`11–500 Myr`), this simplified parametric model reproduces Götberg et al. (2019) Table 4 with:
- **H I RMS residual = `0.065 dex`** (max `0.118 dex`)
- **He I RMS residual = `0.080 dex`** (max `0.143 dex`)
- **He II RMS residual = `0.192 dex`** (max `0.333 dex`, occurring at `200 Myr` where `X_He,c = 0.5` interpolation spans the sharp `He II` opacity step near $M_{\mathrm{init}} \approx 4\,M_\odot$).

(Removing the `100 R_sun` cap affects only `11 Myr`, shifting `N_strip` from `94.6 → 126.3`, `Δ_HI` from `−0.080 → +0.046 dex`, `Δ_HeI` from `−0.080 → +0.046 dex`, and `Δ_HeII` from `−0.043 → +0.082 dex`; all epochs `≥20 Myr` are unchanged.)

For **solar metallicity (`Z = 0.014`)** benchmarked against Götberg et al. (2019) **Table 1** (`11–500 Myr`), H I agrees within `−0.074` to `+0.035 dex`, He I within `−0.201` to `+0.223 dex`, and He II within `−0.462` to `+0.237 dex`.

### 4.2 Parameter Sensitivity (One-Factor-at-a-Time, `Z = 0.002`, `11–500 Myr`, No `100 R_sun` Cap)

| Perturbed parameter | H I RMS [dex] | He I RMS [dex] | He II RMS [dex] | $\Delta_{\mathrm{HI}}$ at `11 Myr` [dex] |
|---|---:|---:|---:|---:|
| Fiducial (`r_HG=40`, `r_TAMS=2.6`, `p_CE=0.35`, `t_He=1.0`, logistic ON) | `0.065` | `0.080` | `0.192` | `+0.046` |
| `r_HG` coeff `0.5×` (`20`) | `0.136` | `0.163` | `0.201` | `−0.010` |
| `r_HG` coeff `2.0×` (`80`) | `0.095` | `0.079` | `0.222` | `+0.091` |
| `r_TAMS = 2.0 r_ZAMS` | `0.066` | `0.073` | `0.197` | `+0.066` |
| `r_TAMS = 3.2 r_ZAMS` | `0.069` | `0.088` | `0.190` | `+0.031` |
| `p_CE = 0.15` | `0.082` | `0.105` | `0.193` | `+0.012` |
| `p_CE = 0.55` | `0.066` | `0.066` | `0.197` | `+0.076` |
| `t_He = 0.80×` | `0.136` | `0.172` | `0.220` | `−0.048` |
| `t_He = 1.20×` | `0.115` | `0.103` | `0.223` | `+0.135` |
| Late-expansion logistic OFF | `0.067` | `0.081` | `0.193` | `+0.061` |

*(For direct comparison with revision-1's `100 R_sun`-capped script, halving/doubling the `r_HG` coefficient changed the `H I` RMS from `0.069` to `0.139` / `0.094 dex`.)*

The residuals are comparably sensitive to the assumed `r_HG` scaling (`0.065 → 0.136 dex`) and to the helium-burning lifetime scale (`0.065 → 0.136 dex`), confirming that the Table 4 match reflects the chosen simplified parameter set rather than a parameter-free prediction.

---

## 5. What This Analysis Adds Beyond Götberg et al. (2019) Table 4

1. **Exact non-LTE vs. blackbody bias spectrum:** Evaluating Planck photon rates at the exact same $(L, T_{\mathrm{eff}})$ as the G18 CMFGEN models shows directly that blackbody approximations overpredict stripped-star **He II (`>54.4 eV`)** emission by **`0.87 dex` (`7.5×`) at `11 Myr`, `1.26 dex` (`18.4×`) at `20 Myr`, `2.58 dex` (`376×`) at `100 Myr`, and `>4 dex` at `≥800 Myr`** (explaining the main bias of our legacy toy model).
2. **Explicit parameter-sensitivity envelopes:** Götberg et al. (2019) Table 4 reports a single fiducial curve with no error bars. Sweeping `r_HG` (`0.5×–2.0×`), `r_TAMS` (`2.0–3.2 r_ZAMS`), $p_{\mathrm{CE}} \in [0.15, 0.55]$, and $t_{\mathrm{He}}$ scale $\in [0.80, 1.20]$ quantifies how strongly the curve depends on those choices (e.g., for `(p_CE, t_He)` at `20 Myr`: $\log_{10} Q_{\mathrm{HI}} \in [50.258, 50.521]$, $\log_{10} Q_{\mathrm{HeII}} \in [46.950, 47.223]$; at `100 Myr`: $\log_{10} Q_{\mathrm{HI}} \in [48.911, 49.162]$, $\log_{10} Q_{\mathrm{HeII}} \in [42.860, 43.164]$; full table in `data_z002/z002_results.json`).
3. **Mass-normalization audit of the legacy Salpeter `[3, 100]` baseline:** Only **`35.02%`** of a Kroupa `[0.1, 100] M_sun` cluster's mass resides above `3 M_sun`. Re-normalizing our archived synthetic study (`data/`, Salpeter `[3, 100]`) reduces its per-`M_sun` rates by `2.86×` (`p=0.25`: $Q_{\mathrm{strip,HI}}/M = 1.17\times 10^{44}$, $Q_{\mathrm{strip,HeII}}/M = 4.31\times 10^{42}\;\mathrm{s^{-1}\,M_\odot^{-1}}$ — still `>1.4 dex` above Table 4's `He II` at `20 Myr` due to the blackbody tail and uncalibrated lifetime/temperature sweep).

---

## 6. Legacy Synthetic Archive (`data/`, Preserved Unchanged)

The original 2,048-replica (`4 × 512`, `40,960,000` draws) Salpeter `[3, 100] M_sun` blackbody archive remains intact and independently verified by `verify.py`:
- Exact Salpeter `[3, 100] M_sun` expectation: `165,051.73 M_sun`; empirical mean: `164,996.12 ± 30.82 M_sun` (`SD = 1,409.73`, `z = -1.804`).
- Blackbody tail truncation error (`n = 60` vs. `n = 500` at worst-case `x_min = 1.232709`): `0.000e+00`.
- Zero violations of positivity, subset ordering (`0 ≤ Q_strip ≤ Q_tot`), or threshold monotonicity across all 2,048 replicas.
- Shard-averaged legacy rates (per `[3, 100]` mass / re-normalized to Kroupa `[0.1, 100]` total mass):
  - `p=0.10`: H I share `0.0713`, He I `0.7019`, He II `0.9803`; `Q_strip,HI/M` `1.298e44` (`4.546e43` Kroupa-norm), `Q_strip,HeII/M` `5.005e42` (`1.753e42` Kroupa-norm)
  - `p=0.25`: H I share `0.1543`, He I `0.8077`, He II `0.9868`; `Q_strip,HI/M` `3.353e44` (`1.174e44` Kroupa-norm), `Q_strip,HeII/M` `1.231e43` (`4.309e42` Kroupa-norm)
  - `p=0.40`: H I share `0.2171`, He I `0.8493`, He II `0.9926`; `Q_strip,HI/M` `5.431e44` (`1.902e44` Kroupa-norm), `Q_strip,HeII/M` `2.160e43` (`7.564e42` Kroupa-norm)
  - `p=0.55`: H I share `0.2804`, He I `0.8796`, He II `0.9954`; `Q_strip,HI/M` `7.723e44` (`2.704e44` Kroupa-norm), `Q_strip,HeII/M` `3.110e43` (`1.089e43` Kroupa-norm)

---

## 7. Key Limitations and Open Questions

- Single-star background emission in the share comparison uses the published `Starburst99` (`Z = 0.002`) column from Götberg et al. (2019) Table 4 rather than re-running `Starburst99`.
- Binary radii (`r_ZAMS`, `r_TAMS`, `r_HG`), the `2 M_sun` logistic, and constant `p_CE = 0.35` are simplified assumptions rather than evolutionary tracks or an `alpha_CE`/`lambda_CE` calculation.
- Stripped stars are evaluated at mid-He-burning ($X_{\mathrm{He,c}} = 0.5$) from the G18 Case B grid; puffed-up transitional phases (Ramachandran et al. 2024, [doi:10.1051/0004-6361/202449665](https://doi.org/10.1051/0004-6361/202449665)), mass-transfer-induced accretor rejuvenation/rotation, and binaries with $M_{1,\mathrm{init}} > 20\,M_\odot$ (`t < 10 Myr` and `M_strip > 10 M_sun`, including the `arXiv:2412.05356` late-expansion deficit) are not evolved explicitly.
- Observed metal-poor stripped-star ionizing flux calibrations remain active (Drout et al. 2023, [arXiv:2307.00061](https://arxiv.org/abs/2307.00061); Götberg et al. 2023, [arXiv:2307.00074](https://arxiv.org/abs/2307.00074); Subramaniam et al. 2026, [doi:10.1007/s11214-026-01310-w](https://doi.org/10.1007/s11214-026-01310-w)).

---

## 8. Verified References

1. Götberg, Y., de Mink, S. E., Groh, J. H., Kupfer, T., Crowther, P. A., Zapartas, E., & Renzo, M. (2018), *Spectral models for binary products*, A&A 615, A78, [arXiv:1802.03018](https://arxiv.org/abs/1802.03018).
2. Götberg, Y., de Mink, S. E., Groh, J. H., Leitherer, C., & Norman, C. (2019), *The impact of stars stripped in binaries on the integrated spectra of stellar populations*, A&A 629, A134 (Table 4: `Z = 0.002`; Table 1: `Z = 0.014`), [arXiv:1908.06102](https://arxiv.org/abs/1908.06102).
3. Hurley, J. R., Pols, O. R., & Tout, C. A. (2000), *Comprehensive analytic formulae for stellar evolution as a function of mass and metallicity*, MNRAS 315, 543, [astro-ph/0001295](https://arxiv.org/abs/astro-ph/0001295).
4. Hovis-Afflerbach, B., Götberg, Y., Schootemeijer, A., Klencki, J., Strom, A. L., Ludwig, B. A., & Drout, M. R. (2025), *The mass distribution of stars stripped in binaries: The effect of metallicity*, A&A (cited as Götberg et al. 2024 in revision 1), [arXiv:2412.05356](https://arxiv.org/abs/2412.05356).
5. Drout, M. R., Götberg, Y., Ludwig, B. A., et al. (2023), *Discovery of the missing intermediate-mass helium stars stripped in binaries*, Science, [arXiv:2307.00061](https://arxiv.org/abs/2307.00061).
6. Götberg, Y., Drout, M. R., Ji, A. P., et al. (2023), *Stellar properties of observed stars stripped in binaries in the Magellanic Clouds*, [arXiv:2307.00074](https://arxiv.org/abs/2307.00074).
7. Ramachandran, V., Sander, A. A. C., Pauli, D., Klencki, J., et al. (2024), A&A 692, A90, [doi:10.1051/0004-6361/202449665](https://doi.org/10.1051/0004-6361/202449665).
8. Subramaniam, A., et al. (2026), *Star Clusters in the Ultraviolet*, Space Science Reviews, [doi:10.1007/s11214-026-01310-w](https://doi.org/10.1007/s11214-026-01310-w).
