# PC-15397: Binary-Stripped-Star Ionizing Photon Output at `Z = 0.002` (with Legacy Sensitivity Archive)

**Problem:** `PC-015397` (*Ionizing photon output of binary-stripped stars in metal-poor clusters*)  
**Status:** Partially resolved — metallicity-dependent (`Z = 0.002` & `Z = 0.014`) binary-population synthesis coupled to published non-LTE CMFGEN stripped-star tables (Götberg et al. 2018) and benchmarked per `M_sun` against Götberg et al. (2019) Table 4, plus the retained 2,048-replica legacy blackbody archive.

## Key Verified Results

- **Zero-tuning reproduction of Götberg et al. (2019) Table 4 (`Z = 0.002`, `11–500 Myr`):**
  - **H I (`>13.6 eV`):** RMS `0.069 dex` (max `0.118 dex`); stripped share `0.768` vs. `0.799` (`11 Myr`), `0.953` vs. `0.952` (`20 Myr`), `0.970` vs. `0.976` (`30 Myr`), `0.987` vs. `0.990` (`50 Myr`).
  - **He I (`>24.6 eV`):** RMS `0.083 dex` (max `0.143 dex`).
  - **He II (`>54.4 eV`):** RMS `0.190 dex` (max `0.333 dex`).
- **Continuous SF check vs. Götberg et al. (2024) Table 1 (`1 M_sun yr⁻¹`, `Z = 0.002`):** `1.0–1.4 M_sun`: `19,704` vs. `17,168`; `1.4–2.6`: `11,671` vs. `10,655`; `2.6–5.0`: `2,857` vs. `2,913`.
- **Non-LTE vs. blackbody bias:** Matched Planck spectra at identical `(L, T_eff)` overpredict `He II` by `0.87 dex` (`11 Myr`), `1.26 dex` (`20 Myr`), `2.58 dex` (`100 Myr`), and `>4 dex` (`≥800 Myr`).
- **Legacy normalization audit:** Only `35.02%` of Kroupa `[0.1, 100] M_sun` cluster mass lies above `3 M_sun`; re-normalizing the archived Salpeter `[3, 100]` rates lowers them by `2.86×`.

## Files

- `data_z002/solve_z002.py` — pure-stdlib metallicity-dependent binary population synthesis (`Kroupa 2001`, `Moe & Di Stefano 2017`, `Sana 2012`/Öpik, `Eggleton 1983`, `Hurley, Pols & Tout 2000`, `Götberg et al. 2018` CMFGEN, `Götberg et al. 2024` late-expansion cutoff).
- `data_z002/gotberg2018_grids.json` — verified `23 × 2` CMFGEN models (`Z = 0.002` and `Z = 0.014`).
- `data_z002/gotberg2019_ref.json` — verified Table 4 (`Z = 0.002`) and Table 1 (`Z = 0.014`) co-eval $10^6\,M_\odot$ tables.
- `data_z002/z002_results.json` — full normalized-per-`M_sun` comparison, uncertainty envelopes, and legacy re-normalization.
- `data_z002/manifest.json` — SHA-256 digests for `data_z002/`.
- `data/` — unchanged legacy 2,048-replica synthetic archive and `manifest.json`.
- `proof.md` — full model specification, comparisons, what this adds beyond Table 4, limitations, and references.
- `verify.py` / `verify.sh` — pure Python 3 stdlib verifier (re-runs `solve_z002` and checks both archives).
- `check_output.txt` — deterministic verifier output (byte-identical across consecutive runs).

## Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```
