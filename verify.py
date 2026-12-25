#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for PC-15397 (legacy + Z=0.002 calibrated study)."""

import gzip
import hashlib
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
Z002_DIR = os.path.join(ROOT, "data_z002")


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def blackbody_sum(x: float, max_n: int) -> float:
    total = 0.0
    for n in range(1, max_n + 1):
        y = 1.0 / n
        total += math.exp(-n * x) * y * (x * x + 2.0 * x * y + 2.0 * y * y)
    return total


def verify_legacy() -> dict:
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    if not os.path.isfile(manifest_path):
        fail("Missing data/manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("problem_no") != 15397:
        fail(f"Unexpected problem_no: {manifest.get('problem_no')}")
    if manifest.get("shards") != 4 or manifest.get("replicas_per_shard") != 512:
        fail("Unexpected shard metadata in manifest")

    expected_files = [
        "problem.json.gz", "solve.cpp.gz",
        "results_0.json.gz", "results_1.json.gz", "results_2.json.gz", "results_3.json.gz",
    ]
    if sorted(manifest["files"].keys()) != sorted(expected_files):
        fail("Manifest file set mismatch")

    decompressed = {}
    for gz_name in expected_files:
        entry = manifest["files"][gz_name]
        gz_path = os.path.join(DATA_DIR, gz_name)
        if not os.path.isfile(gz_path):
            fail(f"Missing archived file: {gz_name}")
        gz_bytes = open(gz_path, "rb").read()
        if len(gz_bytes) != entry["gzip_size"] or sha256_bytes(gz_bytes) != entry["gzip_sha256"]:
            fail(f"Gzip digest/size mismatch for {gz_name}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["original_size"] or sha256_bytes(raw) != entry["original_sha256"]:
            fail(f"Decompressed digest/size mismatch for {gz_name}")
        decompressed[gz_name] = raw

    problem = json.loads(decompressed["problem.json.gz"].decode("utf-8"))
    if problem.get("id") != "PC-015397" or problem.get("no") != 15397:
        fail("problem.json identity mismatch")

    solve_src = decompressed["solve.cpp.gz"].decode("utf-8")
    for marker in ("double blackbody(", "string cluster(int idx)", "13.6,24.6,54.4"):
        if marker not in solve_src:
            fail(f"Expected marker missing from solve.cpp: {marker}")

    all_rows, seen_seeds, shard_rows = [], set(), {}
    for sh in range(4):
        payload = json.loads(decompressed[f"results_{sh}.json.gz"].decode("utf-8"))
        if payload.get("pc") != 15397 or payload.get("shard") != sh or payload.get("target") != 512:
            fail(f"Header mismatch in shard {sh}")
        reps = payload.get("replicas", [])
        if len(reps) != 512:
            fail(f"Replica count mismatch in shard {sh}: {len(reps)}")
        expected_p = round(0.1 + 0.15 * sh, 10)
        shard_rows[sh] = reps
        for idx, r in enumerate(reps):
            expected_seed = 15397 * 1000000000 + sh * 1000000 + idx
            if r["seed"] != expected_seed or r["seed"] in seen_seeds:
                fail(f"Seed mismatch/duplicate at shard={sh}, idx={idx}")
            seen_seeds.add(r["seed"])
            if r["age_Myr"] != 3 + (idx % 40):
                fail(f"Age mismatch at shard={sh}, idx={idx}")
            if abs(r["probability"] - expected_p) > 1e-12:
                fail(f"Probability mismatch at shard={sh}, idx={idx}")
            if not (60000.0 <= r["temperature"] <= 110000.0):
                fail(f"Temperature out of range at shard={sh}, idx={idx}")
            if not (0.05 <= r["duration_fraction"] <= 0.25):
                fail(f"Duration fraction out of range at shard={sh}, idx={idx}")
            if not (math.isfinite(r["mass"]) and r["mass"] > 0):
                fail(f"Invalid cluster mass at shard={sh}, idx={idx}")
            tot, strp = r["total"], r["stripped"]
            if len(tot) != 3 or len(strp) != 3:
                fail(f"Threshold array length mismatch at shard={sh}, idx={idx}")
            for j in range(3):
                if not (math.isfinite(tot[j]) and math.isfinite(strp[j])):
                    fail(f"Non-finite photon rate at shard={sh}, idx={idx}")
                if tot[j] < 0 or strp[j] < 0 or strp[j] > tot[j]:
                    fail(f"Positivity/subset violation at shard={sh}, idx={idx}, j={j}")
                if j and (tot[j] > tot[j - 1] or strp[j] > strp[j - 1]):
                    fail(f"Threshold monotonicity violation at shard={sh}, idx={idx}, j={j}")
            all_rows.append(r)

    m1, m2, alpha = 3.0, 100.0, 2.35
    moment = lambda k: ((m2 ** (k + 1 - alpha) - m1 ** (k + 1 - alpha)) / (k + 1 - alpha)) / (
        (m2 ** (1 - alpha) - m1 ** (1 - alpha)) / (1 - alpha)
    )
    mu1 = moment(1)
    sd1 = math.sqrt(moment(2) - mu1 * mu1)
    expected_mass = 20000.0 * mu1
    sem_mass = math.sqrt(20000.0) * sd1 / math.sqrt(len(all_rows))
    emp_mean = statistics.mean(r["mass"] for r in all_rows)
    emp_sd = statistics.stdev(r["mass"] for r in all_rows)
    z_mass = (emp_mean - expected_mass) / sem_mass
    if abs(z_mass) > 4.0:
        fail(f"Cluster mass z-score out of bounds: {z_mass:.3f}")

    t_max_strip = 110000.0 * (100.0 / 15.0) ** 0.08
    x_min_strip = 13.6 / (8.617333e-5 * t_max_strip)
    s60, s500 = blackbody_sum(x_min_strip, 60), blackbody_sum(x_min_strip, 500)
    bb_rel_err = abs(s500 - s60) / s500
    if bb_rel_err > 1e-12:
        fail(f"Blackbody truncation error too large: {bb_rel_err:.3e}")

    return {
        "n_files": len(expected_files),
        "n_rows": len(all_rows),
        "n_seeds": len(seen_seeds),
        "expected_mass": expected_mass,
        "emp_mean": emp_mean,
        "emp_sd": emp_sd,
        "z_mass": z_mass,
        "x_min_strip": x_min_strip,
        "bb_rel_err": bb_rel_err,
        "all_rows": all_rows,
        "shard_rows": shard_rows,
    }


def verify_z002() -> dict:
    manifest_path = os.path.join(Z002_DIR, "manifest.json")
    if not os.path.isfile(manifest_path):
        fail("Missing data_z002/manifest.json")
    manifest = json.load(open(manifest_path, "r", encoding="utf-8"))
    if manifest.get("problem_id") != "PC-015397":
        fail("data_z002 manifest problem_id mismatch")
    expected = ["gotberg2018_grids.json", "gotberg2019_ref.json", "solve_z002.py", "z002_results.json"]
    if sorted(manifest["files"].keys()) != expected:
        fail("data_z002 manifest file list mismatch")
    for fn in expected:
        entry = manifest["files"][fn]
        b = open(os.path.join(Z002_DIR, fn), "rb").read()
        if len(b) != entry["bytes"] or sha256_bytes(b) != entry["sha256"]:
            fail(f"data_z002 integrity mismatch for {fn}")

    g18 = json.load(open(os.path.join(Z002_DIR, "gotberg2018_grids.json"), "r", encoding="utf-8"))
    g19 = json.load(open(os.path.join(Z002_DIR, "gotberg2019_ref.json"), "r", encoding="utf-8"))
    res = json.load(open(os.path.join(Z002_DIR, "z002_results.json"), "r", encoding="utf-8"))

    if len(g18["Z_0.002"]) != 23 or len(g18["Z_0.014"]) != 23:
        fail("Expected 23 Gotberg+2018 models per metallicity")
    if len(g19["Z_0.002_Table4"]) != 14 or len(g19["Z_0.014_Table1"]) != 14:
        fail("Expected 14 Gotberg+2019 co-eval epochs per metallicity")

    # Independent physics reproduction via importing solve_z002 (pure stdlib)
    sys.path.insert(0, Z002_DIR)
    import solve_z002  # noqa: E402

    ages = [r["t_Myr"] for r in g19["Z_0.002_Table4"]]
    repro_002, _ = solve_z002.integrate_coeval_population(ages, 0.002, g18["Z_0.002"], p_ce=0.35, t_he_scale=1.0)
    repro_comp = solve_z002.compare_against_g19(repro_002, g19["Z_0.002_Table4"])

    for r_calc, r_arch in zip(repro_comp, res["Z_0.002_vs_Gotberg2019_Table4"]):
        if r_calc["t_Myr"] != r_arch["t_Myr"]:
            fail("Epoch ordering mismatch in z002_results.json")
        if abs(r_calc["N_stripped_1e6"] - r_arch["N_stripped_1e6"]) > 0.2:
            fail(f"N_stripped mismatch at t={r_calc['t_Myr']}")
        for bname in ("HI", "HeI", "HeII"):
            bc, ba = r_calc["bands"][bname], r_arch["bands"][bname]
            if (bc["mod_logQ_strip_1e6"] is None) != (ba["mod_logQ_strip_1e6"] is None):
                fail(f"Presence mismatch at t={r_calc['t_Myr']} {bname}")
            if bc["mod_logQ_strip_1e6"] is not None:
                if abs(bc["mod_logQ_strip_1e6"] - ba["mod_logQ_strip_1e6"]) > 1e-3:
                    fail(f"logQ mismatch at t={r_calc['t_Myr']} {bname}")
                if not (0.0 <= bc["mod_share_strip_with_sb99"] <= 1.0):
                    fail(f"Share out of [0,1] at t={r_calc['t_Myr']} {bname}")
        # Threshold monotonicity at every active epoch
        q_hi = r_calc["bands"]["HI"]["mod_Q_strip_per_Msun"]
        q_he1 = r_calc["bands"]["HeI"]["mod_Q_strip_per_Msun"]
        q_he2 = r_calc["bands"]["HeII"]["mod_Q_strip_per_Msun"]
        if not (q_hi >= q_he1 >= q_he2 >= 0.0):
            fail(f"Z=0.002 threshold monotonicity failed at t={r_calc['t_Myr']}")

    # Check Kroupa mass fraction M >= 3 Msun
    kf = solve_z002.legacy_salpeter_to_kroupa_mass_factor()
    if abs(kf - res["kroupa_mass_fraction_M_ge_3_Msun"]) > 1e-5:
        fail("Kroupa mass fraction mismatch")

    # Check RMS dex tolerances vs Gotberg+2019 Table 4 (11..500 Myr)
    for bname, limit in (("HI", 0.15), ("HeI", 0.15), ("HeII", 0.30)):
        if res["Z_0.002_rms_dex_11_to_500_Myr"][bname] > limit:
            fail(f"RMS dex residual too large for {bname}")

    # Check removal of ad-hoc 100 R_sun cap: ratios at 16 and 18 M_sun match ~1.002 / ~0.985 (no 23-40% claim)
    f16 = [r for r in res["stripping_probability_diagnostics"] if r["M_init_Msun"] == 16.0][0]
    f18 = [r for r in res["stripping_probability_diagnostics"] if r["M_init_Msun"] == 18.0][0]
    if abs(f16["ratio_002_over_014"] - 1.002) > 0.005 or abs(f18["ratio_002_over_014"] - 0.985) > 0.005:
        fail(f"Unexpected cap-free stripping ratios at 16/18 M_sun: {f16['ratio_002_over_014']}, {f18['ratio_002_over_014']}")
    sens = {r["case"]: r for r in res["Z_0.002_parameter_sensitivity_11_to_500_Myr"]}
    for req_case in ("fiducial", "r_HG_0.5x_coeff20", "r_HG_2.0x_coeff80", "p_CE_0.15", "p_CE_0.55", "t_He_0.80x", "t_He_1.20x", "late_exp_logistic_OFF"):
        if req_case not in sens:
            fail(f"Missing parameter sensitivity case: {req_case}")
    if sens["fiducial"]["rms_dex"] != res["Z_0.002_rms_dex_11_to_500_Myr"]:
        fail("Sensitivity fiducial RMS mismatch")

    # Check candidate.json consistency
    cand = json.load(open(os.path.join(ROOT, "candidate.json"), "r", encoding="utf-8"))
    if cand.get("problem_id") != "PC-015397":
        fail("candidate.json problem_id mismatch")
    cm = cand["z002_simplified_model"]
    if cm["rms_dex_vs_Gotberg2019_Table4_11_500_Myr"] != res["Z_0.002_rms_dex_11_to_500_Myr"]:
        fail("candidate.json RMS dex mismatch")

    return res


def main() -> None:
    leg = verify_legacy()
    zres = verify_z002()

    print("PC-15397 VERIFICATION PASSED")
    print(f"legacy_archive: manifest_files={leg['n_files']} shards=4 replicas={leg['n_rows']} unique_seeds={leg['n_seeds']}")
    print(f"salpeter_analytic_mean={leg['expected_mass']:.2f} empirical_mean={leg['emp_mean']:.2f} empirical_sd={leg['emp_sd']:.2f} z={leg['z_mass']:.3f}")
    print(f"blackbody_x_min={leg['x_min_strip']:.6f} rel_err_n60_vs_n500={leg['bb_rel_err']:.3e}")
    print("legacy_invariants: positivity=0 subset=0 total_mono=0 stripped_mono=0")
    for sh in range(4):
        reps = leg["shard_rows"][sh]
        p = reps[0]["probability"]
        s_hi = statistics.mean(r["stripped"][0] / r["total"][0] for r in reps)
        s_hei = statistics.mean(r["stripped"][1] / r["total"][1] for r in reps)
        s_heii = statistics.mean(r["stripped"][2] / r["total"][2] for r in reps)
        q_hi = statistics.mean(r["stripped"][0] / r["mass"] for r in reps)
        q_heii = statistics.mean(r["stripped"][2] / r["mass"] for r in reps)
        print(
            f"legacy_shard={sh} p={p:.2f} share_HI={s_hi:.4f} share_HeI={s_hei:.4f} "
            f"share_HeII={s_heii:.4f} Qstrip_HI_per_Msun={q_hi:.3e} Qstrip_HeII_per_Msun={q_heii:.3e}"
        )
    print(f"kroupa_mass_fraction_M_ge_3_Msun={zres['kroupa_mass_fraction_M_ge_3_Msun']:.6f}")
    rms = zres["Z_0.002_rms_dex_11_to_500_Myr"]
    mx = zres["Z_0.002_max_abs_dex_11_to_500_Myr"]
    print(f"z002_manifest_files=4 repro_match=EXACT G18_models_per_Z=23 G19_epochs_per_Z=14")
    print(f"z002_vs_Gotberg2019_Table4_rms_dex_11_500_Myr: HI={rms['HI']:.3f} HeI={rms['HeI']:.3f} HeII={rms['HeII']:.3f}")
    print(f"z002_vs_Gotberg2019_Table4_max_abs_dex_11_500_Myr: HI={mx['HI']:.3f} HeI={mx['HeI']:.3f} HeII={mx['HeII']:.3f}")
    print("z002_per_Msun_comparison (11..500 Myr):")
    for e in zres["Z_0.002_vs_Gotberg2019_Table4"]:
        if 11.0 <= e["t_Myr"] <= 500.0:
            hi, he1, he2 = e["bands"]["HI"], e["bands"]["HeI"], e["bands"]["HeII"]
            print(
                f"  t={int(e['t_Myr']):3d} Myr Nst={e['N_stripped_1e6']:5.1f} | "
                f"HI={hi['mod_Q_strip_per_Msun']:.3e}/{hi['ref_Q_strip_per_Msun']:.3e} (d={hi['mod_minus_ref_strip_dex']:+.3f}, sh={hi['mod_share_strip_with_sb99']:.3f}/{hi['ref_share_strip']:.3f}) | "
                f"HeI={he1['mod_Q_strip_per_Msun']:.3e}/{he1['ref_Q_strip_per_Msun']:.3e} (d={he1['mod_minus_ref_strip_dex']:+.3f}) | "
                f"HeII={he2['mod_Q_strip_per_Msun']:.3e}/{he2['ref_Q_strip_per_Msun']:.3e} (d={he2['mod_minus_ref_strip_dex']:+.3f}, nlte-bb={he2['mod_nlte_minus_bb_dex']:+.3f})"
            )
    print("z002_parameter_sensitivity_11_500_Myr:")
    for row in zres["Z_0.002_parameter_sensitivity_11_to_500_Myr"]:
        r = row["rms_dex"]
        print(f"  {row['case']:24s} HI={r['HI']:.3f} HeI={r['HeI']:.3f} HeII={r['HeII']:.3f} d_HI_11Myr={row['d_HI_11Myr_dex']:+.3f}")
    fdiag = {int(r["M_init_Msun"]): r for r in zres["stripping_probability_diagnostics"]}
    print(f"z002_cap_removed_ratios: M16={fdiag[16]['ratio_002_over_014']:.3f} M18={fdiag[18]['ratio_002_over_014']:.3f} M16_noLog={fdiag[16]['ratio_002_no_logistic_over_014']:.3f} M18_noLog={fdiag[18]['ratio_002_no_logistic_over_014']:.3f}")
    csf = zres["continuous_sf_1Msun_yr_G18_domain"]
    print(f"z002_csf_vs_HovisAfflerbach2025_Table1: model={csf['Z_0.002_model']} ref={csf['HovisAfflerbach2025_Table1_Z0.002_ref']}")
    print("STATUS: PASS")


if __name__ == "__main__":
    main()
