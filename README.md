# PC-15397: Ionizing Photon Output of Binary-Stripped Stars in Metal-Poor Clusters (Synthetic Sensitivity Study)

**Status:** Partial / exploratory computational sensitivity study (`partially_resolved` in Physics Commons).

This repository packages a reproducible, self-contained synthetic Monte Carlo sensitivity study for **PC-015397** (*"Ionizing photon output of binary-stripped stars in metal-poor clusters"*). It quantifies how the intrinsic photon rates above the H I (13.6 eV), He I (24.6 eV), and He II (54.4 eV) ionization thresholds—and the stripped-star share of the total stellar output—scale with cluster age, stripping probability, stripped-star effective temperature, and hot-phase duration in a simplified coeval-burst toy model.

> **Scope and honesty note:** This is **not** a calibrated astrophysical prediction and does **not** resolve the full PC-15397 open problem. It omits non-LTE stellar atmospheres (line blanketing and wind opacities), metallicity-dependent stellar tracks, mass-transfer physics, accretor rejuvenation, and explicit binary-population synthesis. All stellar lifetimes, luminosities, temperatures, and stripping probabilities are synthetic analytic assumptions intended solely to isolate parametric sensitivities and verify mathematical invariants.

## Key Results Summary

Across **4 shards × 512 independent replicas = 2,048 coeval clusters** (each drawing `N = 20,000` stars from a Salpeter IMF on `[3, 100] M_sun`; `40,960,000` stellar draws total), with cluster age `t ∈ {3, 4, …, 42} Myr`, stripped-star temperature parameter `T_0 ∈ [60, 110] kK`, hot-phase duration fraction `δ ∈ [0.05, 0.25]`, and stripping probability `p ∈ {0.10, 0.25, 0.40, 0.55}`:

| Shard | `p` | Mean H I share (`>13.6 eV`) | Mean He I share (`>24.6 eV`) | Mean He II share (`>54.4 eV`) | Mean `Q_strip/M` (H I) [`s⁻¹ M_sun⁻¹`] | Mean `Q_strip/M` (He II) [`s⁻¹ M_sun⁻¹`] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 0.10 | 0.0713 | 0.7019 | 0.9803 | `1.298e+44` | `5.005e+42` |
| 1 | 0.25 | 0.1543 | 0.8077 | 0.9868 | `3.353e+44` | `1.231e+43` |
| 2 | 0.40 | 0.2171 | 0.8493 | 0.9926 | `5.431e+44` | `2.160e+43` |
| 3 | 0.55 | 0.2804 | 0.8796 | 0.9954 | `7.723e+44` | `3.110e+43` |

- **He II (>54.4 eV)** is overwhelmingly dominated by the stripped population in this toy model: stripped stars supply **>50%** of He II photons in **2,030 / 2,048 (99.1%)** replicas, **>90%** in **1,991 / 2,048 (97.2%)**, and **>99%** in **1,945 / 2,048 (95.0%)**.
- **He I (>24.6 eV)** transitions rapidly with cluster age as the main-sequence turnoff cools: **>50%** in **1,761 / 2,048 (86.0%)** replicas, rising from `0.09–0.35` at `3–5 Myr` to `0.95–0.99` at `30–42 Myr`.
- **H I (>13.6 eV)** exceeds **50%** in only **51 / 2,048 (2.5%)** replicas (at large `p`, late age, and long `δ`), and never exceeds 90%.
- **Physical invariants:** Zero violations across all 2,048 replicas for non-negativity (`Q_tot, Q_strip ≥ 0`), subset ordering (`0 ≤ Q_strip,j ≤ Q_tot,j`), and threshold monotonicity (`Q_13.6 ≥ Q_24.6 ≥ Q_54.4`).
- **Analytic checks:** Empirical mean cluster mass is `164,996.12 ± 30.82 M_sun` (SD `1,409.73 M_sun`), consistent with the exact Salpeter `[3, 100] M_sun` expectation `165,051.73 M_sun` (`z = -1.804`). The truncated exponential-series blackbody tail integral (`n ≤ 60`) agrees with `n = 500` to machine precision across the entire sampled parameter space.

## Repository Contents

- `README.md` — Overview, scope disclaimer, and summary table.
- `proof.md` — Exact mathematical specification of the toy model, analytic derivations (blackbody series, Salpeter moments, turnoff mass), invariant checks, and limitations.
- `log.md` — Audit trail of verification, citation checks, and scope boundaries.
- `candidate.json` — Structured summary of the problem metadata, model parameters, verified claims, and literature references.
- `data/` — Lossless deterministic gzip archives (`problem.json.gz`, `solve.cpp.gz`, `results_0.json.gz`–`results_3.json.gz`) and `manifest.json` with SHA-256 digests and sizes.
- `verify.py` — Pure Python 3 standard-library verifier (zero external dependencies).
- `verify.sh` — Executable wrapper running `verify.py`.
- `check_output.txt` — Captured deterministic verification output.

## Reproduction / Verification

Run the standalone verifier (requires only Python 3 standard library):

```sh
./verify.sh
```

To verify exact determinism against the recorded output:

```sh
diff -u check_output.txt <(./verify.sh)
```

## References

- Götberg, Y., de Mink, S. E., Groh, J. H., Kupfer, T., et al. (2019), *The impact of stars stripped in binaries on the integrated spectra of stellar populations*, A&A 629, A134, [arXiv:1908.06102](https://arxiv.org/abs/1908.06102).
- Drout, M. R., Götberg, Y., Ludwig, B. A., Groh, J. H., de Mink, S. E., O'Grady, A. J. G., & Smith, N. (2023), *Discovery of the missing intermediate-mass helium stars stripped in binaries*, Science, [arXiv:2307.00061](https://arxiv.org/abs/2307.00061).
- Götberg, Y., Drout, M. R., Ji, A. P., Groh, J. H., et al. (2023), *Stellar properties of observed stars stripped in binaries in the Magellanic Clouds*, [arXiv:2307.00074](https://arxiv.org/abs/2307.00074).
- Ramachandran, V., Sander, A. A. C., Pauli, D., Klencki, J., et al. (2024), *X-Shooting ULLYSES: Massive stars at low metallicity. VIII. Stellar and wind parameters of newly revealed stripped stars in Be binaries*, A&A 692, A90, [doi:10.1051/0004-6361/202449665](https://doi.org/10.1051/0004-6361/202449665).
- Götberg, Y., et al. (2024), *The mass distribution of stars stripped in binaries: The effect of metallicity*, [arXiv:2412.05356](https://arxiv.org/abs/2412.05356).
- Subramaniam, A., Choudhury, S., de Grijs, R., Jadhav, V. V., Li, C., Sahu, S., Vaidya, K., & Wang, L. (2026), *Star Clusters in the Ultraviolet*, Space Science Reviews, [doi:10.1007/s11214-026-01310-w](https://doi.org/10.1007/s11214-026-01310-w).
