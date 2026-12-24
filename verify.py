#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for PC-15397 synthetic sensitivity study."""

import gzip
import hashlib
import json
import math
import os
import statistics
import sys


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


def main() -> None:
    root = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(root, "data")
    manifest_path = os.path.join(data_dir, "manifest.json")

    if not os.path.isfile(manifest_path):
        fail("Missing data/manifest.json")

    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    if manifest.get("problem_no") != 15397:
        fail(f"Unexpected problem_no: {manifest.get('problem_no')}")
    if manifest.get("shards") != 4 or manifest.get("replicas_per_shard") != 512:
        fail("Unexpected shard metadata in manifest")

    expected_files = [
        "problem.json.gz",
        "solve.cpp.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
    ]
    if sorted(manifest["files"].keys()) != sorted(expected_files):
        fail("Manifest file set mismatch")

    decompressed = {}
    for gz_name in expected_files:
        entry = manifest["files"][gz_name]
        gz_path = os.path.join(data_dir, gz_name)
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

    all_rows = []
    seen_seeds = set()
    shard_rows = {}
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
                if tot[j] < 0 or strp[j] < 0:
                    fail(f"Negative photon rate at shard={sh}, idx={idx}")
                if strp[j] > tot[j]:
                    fail(f"Subset violation (stripped > total) at shard={sh}, idx={idx}, j={j}")
                if j and tot[j] > tot[j - 1]:
                    fail(f"Total monotonicity violation at shard={sh}, idx={idx}, j={j}")
                if j and strp[j] > strp[j - 1]:
                    fail(f"Stripped monotonicity violation at shard={sh}, idx={idx}, j={j}")
            all_rows.append(r)

    # Analytic Salpeter moment check
    m1, m2, alpha = 3.0, 100.0, 2.35
    def moment(k: int) -> float:
        return ((m2 ** (k + 1 - alpha) - m1 ** (k + 1 - alpha)) / (k + 1 - alpha)) / (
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

    # Blackbody series truncation error check
    t_max_strip = 110000.0 * (100.0 / 15.0) ** 0.08
    x_min_strip = 13.6 / (8.617333e-5 * t_max_strip)
    s60 = blackbody_sum(x_min_strip, 60)
    s500 = blackbody_sum(x_min_strip, 500)
    bb_rel_err = abs(s500 - s60) / s500
    if bb_rel_err > 1e-12:
        fail(f"Blackbody truncation error too large: {bb_rel_err:.3e}")

    print("PC-15397 VERIFICATION PASSED")
    print(f"manifest_files={len(expected_files)} shards=4 replicas={len(all_rows)} unique_seeds={len(seen_seeds)}")
    print(f"salpeter_analytic_mean={expected_mass:.2f} empirical_mean={emp_mean:.2f} empirical_sd={emp_sd:.2f} z={z_mass:.3f}")
    print(f"blackbody_x_min={x_min_strip:.6f} rel_err_n60_vs_n500={bb_rel_err:.3e}")
    print("invariants: positivity=0 subset=0 total_mono=0 stripped_mono=0")
    for sh in range(4):
        reps = shard_rows[sh]
        p = reps[0]["probability"]
        s_hi = statistics.mean(r["stripped"][0] / r["total"][0] for r in reps)
        s_hei = statistics.mean(r["stripped"][1] / r["total"][1] for r in reps)
        s_heii = statistics.mean(r["stripped"][2] / r["total"][2] for r in reps)
        q_hi = statistics.mean(r["stripped"][0] / r["mass"] for r in reps)
        q_heii = statistics.mean(r["stripped"][2] / r["mass"] for r in reps)
        print(
            f"shard={sh} p={p:.2f} mean_share_HI={s_hi:.4f} mean_share_HeI={s_hei:.4f} "
            f"mean_share_HeII={s_heii:.4f} mean_Qstrip_HI_per_Msun={q_hi:.3e} mean_Qstrip_HeII_per_Msun={q_heii:.3e}"
        )
    for j, label in enumerate(("HI", "HeI", "HeII")):
        shares = [r["stripped"][j] / r["total"][j] for r in all_rows]
        n50 = sum(1 for v in shares if v > 0.5)
        n90 = sum(1 for v in shares if v > 0.9)
        n99 = sum(1 for v in shares if v > 0.99)
        print(f"exceedance_{label}: gt50={n50}/2048 gt90={n90}/2048 gt99={n99}/2048")


if __name__ == "__main__":
    main()
