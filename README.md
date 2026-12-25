# PC-15397: Binary-Stripped-Star Ionizing Photon Output at `Z = 0.002` (with Legacy Sensitivity Archive)

**Problem:** `PC-015397` (*Ionizing photon output of binary-stripped stars in metal-poor clusters*)  
**Status:** Partially resolved — simplified parametric metallicity-dependent (`Z = 0.002` & `Z = 0.014`) binary-population synthesis coupled to published non-LTE CMFGEN stripped-star tables (Götberg et al. 2018) and benchmarked per `M_sun` against Götberg et al. (2019) Table 4, plus the retained 2,048-replica legacy blackbody archive.

## Key Verified Results (Revision 2)

- **Simplified parametric reproduction of Götberg et al. (2019) Table 4 (`Z = 0.002`, `11–500 Myr`, ad-hoc `100 R_sun` cap removed):**
  - **H I (`>13.6 eV`):** RMS `0.065 dex` (max `0.118 dex`); stripped share `0.816` vs. `0.799` (`11 Myr`), `0.953` vs. `0.952` (`20 Myr`), `0.970` vs. `0.976` (`30 Myr`), `0.987` vs. `0.990` (`50 Myr`).
  - **He I (`>24.6 eV`):** RMS `0.080 dex` (max `0.143 dex`).
  - **He II (`>54.4 eV`):** RMS `0.192 dex` (max `0.333 dex`).
  - Agreement depends on explicitly stated assumed parameters (`r_TAMS = 2.6 r_ZAMS`, `r_HG = min(1200, 40 (M/3)^1.35) R_sun`, `2 M_sun` heuristic logistic, and constant `p_CE = 0.35`). Halving or doubling the `r_HG` coefficient changes the `H I` RMS from `0.065` to **`0.136`** or **`0.095 dex`** (on the revision-1 capped script: `0.069` to `0.139` or `0.094 dex`).
- **Withdrawal of revision-1 late-expansion claim:** The revision-1 `23–40%` reduction in high-mass stripping at `16–40 M_sun` (`0.766, 0.739` at `16, 18 M_sun`) originated from an undocumented `100 R_sun` radius cap for `Z <= 0.002, M_init >= 15 M_sun`. That cap is removed in revision 2 (giving `1.002, 0.985` at `16, 18 M_sun`, and `1.012, 1.008, 0.998, 0.996` across `16–40 M_sun` with the heuristic logistic disabled), and the `23–40%` claim is **withdrawn**.
- **Continuous SF check & reconciliation vs. Hovis-Afflerbach et al. (2025, `arXiv:2412.05356`, Table 1; cited as Götberg et al. 2024 in revision 1):** At `1 M_sun yr⁻¹` (`Z = 0.002`), `1.0–1.4 M_sun`: `19,703.6` vs. `17,168`; `1.4–2.6`: `11,670.6` vs. `10,655`; `2.6–5.0`: `2,856.8` vs. `2,913`; `5.0–10.0`: `921.6` vs. `1,067` (no low-`Z` deficit in Table 1: `1,067 ± 30` at `Z = 0.002` vs. `912 ± 30` at `Z = 0.014`). The strong deficit in Table 1 occurs at `M_strip > 10 M_sun` (`63 ± 9` vs. `301 ± 16`), outside this model's `M_init <= 20 M_sun` (`M_strip <= 7.23 M_sun` on the G18 grid) domain.
- **Non-LTE vs. blackbody bias:** Matched Planck spectra at identical `(L, T_eff)` overpredict `He II` by `0.87 dex` (`11 Myr`), `1.26 dex` (`20 Myr`), `2.58 dex` (`100 Myr`), and `>4 dex` (`≥800 Myr`).
- **Legacy normalization audit:** Only `35.02%` of Kroupa `[0.1, 100] M_sun` cluster mass lies above `3 M_sun`; re-normalizing the archived Salpeter `[3, 100]` rates lowers them by `2.86×`.

## Files

- `data_z002/solve_z002.py` — pure-stdlib simplified parametric metallicity-dependent binary population synthesis (`Kroupa 2001`, `Moe & Di Stefano 2017`, `Sana 2012`/Öpik, `Eggleton 1983`, `Hurley, Pols & Tout 2000`, `Götberg et al. 2018` CMFGEN, explicit assumed radius & `p_CE` prescriptions, sensitivity sweeps).
- `data_z002/gotberg2018_grids.json` — verified `23 × 2` CMFGEN models (`Z = 0.002` and `Z = 0.014`).
- `data_z002/gotberg2019_ref.json` — verified Table 4 (`Z = 0.002`) and Table 1 (`Z = 0.014`) co-eval $10^6\,M_\odot$ tables.
- `data_z002/z002_results.json` — full normalized-per-`M_sun` comparison, parameter sensitivity table, uncertainty envelopes, and legacy re-normalization.
- `data_z002/manifest.json` — SHA-256 digests for `data_z002/`.
- `data/` — unchanged legacy 2,048-replica synthetic archive and `manifest.json`.
- `proof.md` — full model specification (published inputs vs. assumptions), comparisons, revision-2 withdrawal and reconciliation, limitations, and references.
- `verify.py` / `verify.sh` — pure Python 3 stdlib verifier (re-runs `solve_z002` and checks both archives).
- `check_output.txt` — deterministic verifier output (byte-identical across consecutive runs).

## Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```
