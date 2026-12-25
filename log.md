# Computation and Revision Log (PC-15397)

## Revision 2 (2026-12-25 — addressing `#6199` revision-2 review)

1. Removed the undocumented `100 R_sun` cap (`Z <= 0.002, M_init >= 15 M_sun`) from `data_z002/solve_z002.py`.
   - `f_strip(0.002)/f_strip(0.014)` changed from `0.766 / 0.739` to `1.002 / 0.985` at `16 / 18 M_sun` (and `1.012 / 1.008 / 0.998 / 0.996` at `16–40 M_sun` with the heuristic logistic disabled).
   - Withdrew the revision-1 `23–40%` late-expansion stripping-reduction claim everywhere and corrected the citation for `arXiv:2412.05356` to Hovis-Afflerbach et al. (2025), reconciling Table 1 (`M_strip = 5–10 M_sun`: `1,067` vs. `912`, no deficit; `>10 M_sun`: `63` vs. `301`, outside our `M_init <= 20 M_sun` domain).
2. Removed all "zero-tuning first-principles" wording and explicitly labeled `r_ZAMS`, `r_TAMS = 2.6 r_ZAMS`, `r_HG = min(1200, 40 (M/3)^1.35) R_sun`, the `2 M_sun` logistic (`0.25` floor), and `p_CE = 0.35` as modeling assumptions.
3. Added one-factor-at-a-time sensitivity runs (`r_HG` `0.5x/2.0x`, `r_TAMS` `2.0/3.2`, `p_CE` `0.15/0.55`, `t_He` `0.80/1.20`, logistic ON/OFF) to `solve_z002.py`, `z002_results.json`, `proof.md`, and `verify.py`.
   - Cap-free `11–500 Myr` RMS vs. Götberg et al. (2019) Table 4: `H I = 0.065`, `He I = 0.080`, `He II = 0.192 dex` (`r_HG 0.5x/2.0x`: `H I = 0.136 / 0.095 dex`; original capped script: `0.069 -> 0.139 / 0.094 dex`).
4. Added `.gitignore` (`__pycache__/`, `*.pyc`), regenerated `data_z002/manifest.json`, and updated `verify.py` (retaining `data/` unchanged).

## Revision 1 (2026-12-24 — addressing `#6199` intake review)

1. Downloaded and parsed primary arXiv LaTeX sources (no secondary transcriptions):
   - Götberg et al. (2018), A&A 615, A78 (`arXiv:1802.03018`): `table_param_002.tex` (`Z = 0.002`, 23 models) and `table_param.tex` (`Z = 0.014`, 23 models).
   - Götberg et al. (2019), A&A 629, A134 (`arXiv:1908.06102`): Table 4 (`Table_parameters_Z0.002.tex`, 14 co-eval epochs) and Table 1 (`Table_parameters_Z0.014.tex`, 14 co-eval epochs), plus population-synthesis setup in Sec. 2.2.
   - Hurley, Pols & Tout (2000), MNRAS 315, 543 (`astro-ph/0001295`): verified `a_1..a_10` and Eqs. (4)–(6), Eq. (79) directly from `mnpap2.tex`.
   - Hovis-Afflerbach et al. (2025), `arXiv:2412.05356` (cited as Götberg et al. 2024 in revision 1): `M_strip,drop = 8.6 M_sun` at `Z = 0.002` and Table 1 continuous SF counts.
2. Implemented pure-stdlib `data_z002/solve_z002.py`, generated `data_z002/z002_results.json` and `data_z002/manifest.json`.
   - Achieved `0.069` (H I), `0.083` (He I), and `0.190` (He II) dex RMS residuals vs. Götberg et al. (2019) Table 4 across `11–500 Myr` (with the later-removed `100 R_sun` cap and assumed parameters).
3. Retained legacy `data/` archive intact (all 6 SHA-256 digests and 2,048 replicas still verified by `verify.py`).
4. Extended `verify.py` to independently re-run `solve_z002` and check all digests, invariants, and Table 4 residual bounds.
