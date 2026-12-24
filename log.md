# Audit Log (PC-15397)

- **Source data archived losslessly:** `problem.json`, `solve.cpp`, and `results_0.json`–`results_3.json` compressed deterministically (`mtime=0`) into `data/*.gz` with round-trip byte-identity verified and SHA-256 digests recorded in `data/manifest.json`.
- **Excluded files:** No cluster submission scripts, compiled binaries, or runtime logs were copied into this repository.
- **Mathematical audit:**
  - Verified exact equivalence of `blackbody()` in `data/solve.cpp.gz` to the Bose–Einstein tail series; truncation at `n ≤ 60` matches `n = 500` to `0.000e+00` relative error at the worst-case `x_min = 1.232709`.
  - Verified exact Salpeter `[3, 100] M_sun` mean cluster mass (`165,051.73 M_sun`) vs. empirical mean across 2,048 replicas (`164,996.12 ± 30.82 M_sun`, `z = -1.804`).
  - Verified zero violations of non-negativity, subset ordering (`0 ≤ Q_strip ≤ Q_tot`), and threshold monotonicity (`Q_HI ≥ Q_HeI ≥ Q_HeII`) across all 2,048 replicas.
  - Confirmed scope framing: strictly a synthetic sensitivity study, not a calibrated astrophysical prediction.
- **Citation verification:** All six literature references in `candidate.json`, `README.md`, and `proof.md` were checked against live web sources:
  - `arXiv:1908.06102` (Götberg et al. 2019, A&A 629, A134) — verified.
  - `doi:10.1007/s11214-026-01310-w` (Subramaniam et al. 2026, Space Science Reviews) — verified.
  - `arXiv:2307.00061` (Drout et al. 2023, Science) — verified.
  - `arXiv:2307.00074` (Götberg et al. 2023) — verified.
  - `doi:10.1051/0004-6361/202449665` (Ramachandran et al. 2024, A&A 692, A90) — verified.
  - `arXiv:2412.05356` (Götberg et al. 2024) — verified.
- **Reproducibility:** `verify.sh` (pure Python 3 stdlib) run twice consecutively with byte-identical output stored in `check_output.txt`. Fail-closed tamper checks executed and reverted cleanly.
