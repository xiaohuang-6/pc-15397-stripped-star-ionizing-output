# Computation and Revision Log (PC-15397)

## Revision 1 (2026-12-24 — addressing `#6199` intake review)

1. Downloaded and parsed primary arXiv LaTeX sources (no secondary transcriptions):
   - Götberg et al. (2018), A&A 615, A78 (`arXiv:1802.03018`): `table_param_002.tex` (`Z = 0.002`, 23 models) and `table_param.tex` (`Z = 0.014`, 23 models).
   - Götberg et al. (2019), A&A 629, A134 (`arXiv:1908.06102`): Table 4 (`Table_parameters_Z0.002.tex`, 14 co-eval epochs) and Table 1 (`Table_parameters_Z0.014.tex`, 14 co-eval epochs), plus population-synthesis setup in Sec. 2.2.
   - Hurley, Pols & Tout (2000), MNRAS 315, 543 (`astro-ph/0001295`): verified `a_1..a_10` and Eqs. (4)–(6), Eq. (79) directly from `mnpap2.tex`.
   - Götberg et al. (2024), `arXiv:2412.05356`: `M_strip,drop = 8.6 M_sun` at `Z = 0.002` and Table 1 continuous SF counts.
2. Implemented pure-stdlib `data_z002/solve_z002.py`, generated `data_z002/z002_results.json` and `data_z002/manifest.json`.
   - Achieved `0.069` (H I), `0.083` (He I), and `0.190` (He II) dex RMS residuals vs. Götberg et al. (2019) Table 4 across `11–500 Myr` with zero parameter tuning.
   - Quantified non-LTE vs. blackbody bias (`-0.87` to `-5.14 dex` in He II), `p_CE`/`t_He` uncertainty envelopes, `Z = 0.002` vs. `Z = 0.014` late-expansion stripping shift, and the `2.86×` Salpeter `[3, 100]` to Kroupa `[0.1, 100]` mass-normalization correction.
3. Retained legacy `data/` archive intact (all 6 SHA-256 digests and 2,048 replicas still verified by `verify.py`).
4. Extended `verify.py` to independently re-run `solve_z002` and check all digests, invariants, and Table 4 residual bounds.
