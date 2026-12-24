# Mathematical Specification, Derivations, and Verification Notes (PC-15397)

## 1. Scope of Claim

This document formalizes the synthetic Monte Carlo population-synthesis toy model implemented in `data/solve.cpp.gz` (`cluster()` and `blackbody()`) and verifies every mathematical identity, numerical approximation, and empirical invariant recorded in `data/results_0.json.gz`–`results_3.json.gz`.

**What is established:**
- Exact closed-form series representation and machine-precision convergence of the blackbody ionizing photon rate above H I (13.6 eV), He I (24.6 eV), and He II (54.4 eV).
- Exact analytic Salpeter `[3, 100] M_sun` cluster mass expectation and variance, verified against 2,048 independent Monte Carlo replicas (`40,960,000` stellar draws).
- Exact parametric dependence and age-transition behavior of the stripped-star ionizing photon share within the stated synthetic model.
- Zero violations of non-negativity, subset ordering, and threshold monotonicity across all 2,048 replicas.

**What is NOT claimed:**
- This work does **not** establish calibrated astrophysical ionizing photon rates for real metal-poor star clusters. It omits non-LTE model atmospheres (such as CMFGEN/PoWR), metallicity-dependent evolutionary tracks and "helium-star desert" effects (e.g., Götberg et al. 2024, [arXiv:2412.05356](https://arxiv.org/abs/2412.05356)), explicit binary mass-transfer histories, accretor rejuvenation, and stellar wind opacities.

---

## 2. Exact Blackbody Ionizing Photon Rate Series

For a blackbody of bolometric luminosity $L$ and effective temperature $T$, the number of photons emitted per second with energy $E > E_0$ is

$$Q(E > E_0) = \frac{L}{k_B T}\,\frac{\int_x^\infty \frac{u^2}{e^u - 1}\,du}{\int_0^\infty \frac{u^3}{e^u - 1}\,du}, \qquad x = \frac{E_0}{k_B T}.$$

Using the exact Bose–Einstein integral

$$\int_0^\infty \frac{u^3}{e^u - 1}\,du = \Gamma(4)\zeta(4) = \frac{\pi^4}{15}$$

and expanding the denominator as a convergent geometric series for $u > 0$,

$$\frac{1}{e^u - 1} = \sum_{n=1}^\infty e^{-n u},$$

monotone convergence justifies term-by-term integration over $[x, \infty)$:

$$\int_x^\infty u^2 e^{-n u}\,du = \frac{e^{-n x}}{n}\left(x^2 + \frac{2x}{n} + \frac{2}{n^2}\right).$$

Hence,

$$Q(E > E_0) = \frac{L}{k_B T}\,\frac{15}{\pi^4}\sum_{n=1}^\infty \frac{e^{-n x}}{n}\left(x^2 + \frac{2x}{n} + \frac{2}{n^2}\right).$$

In CGS units, `blackbody()` uses `L_sun = 3.828e33 erg s⁻¹`, `k_B = 1.380649e-16 erg K⁻¹`, and `k_B = 8.617333e-5 eV K⁻¹`, truncating at `n ≤ 60` or `v_n < 1e-12 · sum`.

### Truncation Error Bound

The largest possible stripped-star temperature in the simulation is

$$T_{\max,\mathrm{strip}} = 110{,}000 \times \left(\frac{100}{15}\right)^{0.08} \approx 128{,}028.1\;\mathrm{K},$$

corresponding to the smallest dimensionless threshold (at H I, `E_0 = 13.6 eV`):

$$x_{\min,\mathrm{strip}} = \frac{13.6}{8.617333\times 10^{-5} \cdot 128{,}028.1} \approx 1.232709.$$

Because the terms decrease faster than $e^{-n x_{\min}}$, comparing the truncated sum at `n = 60` against `n = 500` gives a relative error of `0.000e+00` in IEEE-754 double precision (`exp(-60 × 1.232709) ≈ 7.7 × 10⁻³³`). For the main-sequence population capped at `T_MS ≤ 50,000 K`, `x ≥ 3.156429` and `exp(-60 x) ≈ 5.6 × 10⁻⁸³`.

---

## 3. Synthetic Population Model

Each shard `sh ∈ {0, 1, 2, 3}` fixes the stripping probability

$$p_{\mathrm{sh}} = 0.10 + 0.15\,\mathrm{sh} \in \{0.10, 0.25, 0.40, 0.55\}.$$

Each shard runs `512` independent replicas indexed by `idx ∈ {0, …, 511}` with deterministic 64-bit Mersenne Twister (`std::mt19937_64`) seed

$$\mathrm{seed} = 15397 \times 10^9 + \mathrm{sh} \times 10^6 + \mathrm{idx}.$$

For each replica:
1. **Cluster parameters:**
   - Cluster age: $t = 3 + (\mathrm{idx} \bmod 40) \in \{3, 4, \dots, 42\}\;\mathrm{Myr}$.
   - Stripped-star reference temperature: $T_0 \sim \mathrm{Uniform}(60{,}000,\; 110{,}000)\;\mathrm{K}$.
   - Hot-phase duration fraction: $\delta \sim \mathrm{Uniform}(0.05,\; 0.25)$.
2. **Stellar sampling (`N = 20,000` stars per replica):**
   - Inverse-transform Salpeter IMF on $[M_{\min}, M_{\max}] = [3, 100]\,M_\odot$ with slope $\alpha = 2.35$ ($dN/dM \propto M^{-2.35}$):
     $$M = \left[M_{\min}^{-1.35} + U\,(M_{\max}^{-1.35} - M_{\min}^{-1.35})\right]^{-1/1.35}, \qquad U \sim \mathrm{Uniform}(0,1).$$
   - Synthetic main-sequence lifetime:
     $$t_{\mathrm{MS}}(M) = 2.5 + 25\left(\frac{10\,M_\odot}{M}\right)^{1.8}\;\mathrm{Myr}.$$
   - Evolutionary state at cluster age $t$:
     - If $t \le t_{\mathrm{MS}}(M)$: main-sequence star with
       $$T_{\mathrm{MS}} = \min\!\left(50{,}000,\; 19{,}000\left(\frac{M}{8\,M_\odot}\right)^{0.45}\right)\;\mathrm{K}, \qquad L_{\mathrm{MS}} = 10^4\left(\frac{M}{10\,M_\odot}\right)^{2.1}\,L_\odot.$$
     - If $t > t_{\mathrm{MS}}(M)$: with probability $p_{\mathrm{sh}}$ **and** if $t \le t_{\mathrm{MS}}(M)(1+\delta)$, the star is an active stripped helium star with
       $$T_{\mathrm{strip}} = T_0\left(\frac{M}{15\,M_\odot}\right)^{0.08}\;\mathrm{K}, \qquad L_{\mathrm{strip}} = 0.35 \times 10^4\left(\frac{M}{10\,M_\odot}\right)^{2.1}\,L_\odot.$$
     - Otherwise, the star has evolved past its ionizing phase and contributes zero photons.

---

## 4. Exact Salpeter Moments and Turnoff Mass

For $dN/dM \propto M^{-\alpha}$ on $[M_1, M_2] = [3, 100]\,M_\odot$ with $\alpha = 2.35$, the $k$-th raw moment is

$$\mathbb{E}[M^k] = \frac{\frac{M_2^{k+1-\alpha} - M_1^{k+1-\alpha}}{k+1-\alpha}}{\frac{M_2^{1-\alpha} - M_1^{1-\alpha}}{1-\alpha}}.$$

Evaluating analytically:
- $\mathbb{E}[M] = 8.252587\,M_\odot$
- $\mathrm{SD}[M] = 9.862586\,M_\odot$
- For $N = 20{,}000$ stars: $\mathbb{E}[M_{\mathrm{cluster}}] = 165{,}051.73\,M_\odot$, $\mathrm{SD}[M_{\mathrm{cluster}}] = 1{,}394.78\,M_\odot$.
- For `2,048` independent replicas: $\mathrm{SEM} = 30.82\,M_\odot$.

Observed across all 2,048 replicas:
- Mean cluster mass = `164,996.12 M_sun` (SD = `1,409.73 M_sun`), corresponding to $z = -1.804$ relative to the exact analytic mean—fully consistent with unbiased sampling.

Inverting $t = t_{\mathrm{MS}}(M_{\mathrm{to}})$ gives the main-sequence turnoff mass:

$$M_{\mathrm{to}}(t) = 10\,M_\odot \left(\frac{25}{t - 2.5}\right)^{1/1.8}.$$

Representative values explain the rapid age transition of the He I and He II shares:

| Age `t` [Myr] | `M_to` [`M_sun`] | `T_MS(M_to)` [K] |
| :---: | :---: | :---: |
| 3 | 87.876 | 50,000.0 (cap) |
| 5 | 35.938 | 37,356.2 |
| 10 | 19.520 | 28,384.6 |
| 20 | 12.191 | 22,966.2 |
| 30 | 9.484 | 20,512.3 |
| 42 | 7.756 | 18,736.9 |

As $T_{\mathrm{MS}}(M_{\mathrm{to}})$ drops below ~30 kK after 10 Myr, the main-sequence blackbody tail above 24.6 eV (`x > 9.5`) and especially 54.4 eV (`x > 21`) collapses exponentially, driving the stripped-star share toward unity even at `p = 0.10`.

---

## 5. Exact Invariants and Statistical Summary

Every replica in `data/results_0.json.gz`–`results_3.json.gz` satisfies:
- Non-negativity: `Q_tot,j ≥ 0`, `Q_strip,j ≥ 0` for `j ∈ {0, 1, 2}` (`0` violations).
- Subset ordering: `Q_strip,j ≤ Q_tot,j` (`0` violations).
- Threshold monotonicity: `Q_tot,0 ≥ Q_tot,1 ≥ Q_tot,2` and `Q_strip,0 ≥ Q_strip,1 ≥ Q_strip,2` (`0` violations).
- Seed uniqueness and exact deterministic mapping (`2,048` unique seeds).
- Exact parameter bounds for `age_Myr`, `probability`, `temperature`, and `duration_fraction`.

### Share-Threshold Counts Across All 2,048 Replicas

| Threshold | `f > 50%` | `f > 90%` | `f > 99%` |
| :---: | :---: | :---: | :---: |
| H I (`>13.6 eV`) | 51 / 2,048 (2.5%) | 0 / 2,048 (0.0%) | 0 / 2,048 (0.0%) |
| He I (`>24.6 eV`) | 1,761 / 2,048 (86.0%) | 1,176 / 2,048 (57.4%) | 230 / 2,048 (11.2%) |
| He II (`>54.4 eV`) | 2,030 / 2,048 (99.1%) | 1,991 / 2,048 (97.2%) | 1,945 / 2,048 (95.0%) |

### Age-Binned Mean Stripped Shares by Stripping Probability `p`

| Shard (`p`) | Age bin | `n` | Mean H I share | Mean He I share | Mean He II share |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0 (0.10) | 3–5 Myr | 39 | 0.0129 | 0.0916 | 0.7468 |
| 0 (0.10) | 10–20 Myr | 143 | 0.0408 | 0.6084 | 0.9999 |
| 0 (0.10) | 30–42 Myr | 161 | 0.1240 | 0.9523 | 1.0000 |
| 1 (0.25) | 3–5 Myr | 39 | 0.0355 | 0.1969 | 0.8284 |
| 1 (0.25) | 10–20 Myr | 143 | 0.0971 | 0.7961 | 1.0000 |
| 1 (0.25) | 30–42 Myr | 161 | 0.2527 | 0.9798 | 1.0000 |
| 2 (0.40) | 3–5 Myr | 39 | 0.0516 | 0.2626 | 0.9043 |
| 2 (0.40) | 10–20 Myr | 143 | 0.1418 | 0.8516 | 1.0000 |
| 2 (0.40) | 30–42 Myr | 161 | 0.3442 | 0.9865 | 1.0000 |
| 3 (0.55) | 3–5 Myr | 39 | 0.0752 | 0.3492 | 0.9411 |
| 3 (0.55) | 10–20 Myr | 143 | 0.2033 | 0.9003 | 1.0000 |
| 3 (0.55) | 30–42 Myr | 161 | 0.4289 | 0.9907 | 1.0000 |

---

## 6. Key Limitations and Open Questions

1. **Blackbody vs. non-LTE atmospheres:** Real stripped stars show strong He II/metal line blanketing and wind opacities (Götberg et al. 2023, [arXiv:2307.00074](https://arxiv.org/abs/2307.00074); Ramachandran et al. 2024, [doi:10.1051/0004-6361/202449665](https://doi.org/10.1051/0004-6361/202449665)) that alter the >54.4 eV flux by orders of magnitude relative to a Planck function at the same `T_eff`.
2. **Metallicity dependence:** Low-metallicity massive stars expand later and can produce a "helium-star desert" near `~15 M_sun` (Götberg et al. 2024, [arXiv:2412.05356](https://arxiv.org/abs/2412.05356)), which is not modeled by the constant-`p` parameter sweep here.
3. **Binary population & accretor physics:** Mass-transfer timing, envelope stripping efficiency, transitional puffed-up phases, and spun-up/rejuvenated OB/Be companions are not explicitly evolved.
4. **Separate MS output:** The archived JSON records `total` and `stripped` photon rates; the main-sequence residual is implied by `total - stripped ≥ 0`.
