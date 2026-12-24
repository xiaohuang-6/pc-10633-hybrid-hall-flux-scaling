#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for PC-010633 partial Hall-MHD survey."""

import gzip
import hashlib
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")
MANIFEST_PATH = os.path.join(DATA_DIR, "manifest.json")

EXPECTED_S = [1000, 2000, 4000, 8000]
EXPECTED_DI = [0.004, 0.012]
EXPECTED_T_END = 9.0
EXPECTED_SAMPLES = 114
EXPECTED_SEEDS = [31710001, 31710098]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    return num / den


def ols_fit_r2(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    a = num / den
    b = my - a * mx
    ss_res = sum((y - (a * x + b)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return a, b, r2


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def main() -> None:
    if not os.path.isfile(MANIFEST_PATH):
        fail(f"missing manifest: {MANIFEST_PATH}")

    with open(MANIFEST_PATH, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    if manifest.get("problem_id") != "PC-010633":
        fail("unexpected problem_id in manifest")
    artifacts = manifest.get("artifacts", [])
    if len(artifacts) != 17:
        fail(f"expected 17 artifacts in manifest, found {len(artifacts)}")

    # 1. Verify compressed & uncompressed SHA-256 checksums for every artifact.
    decompressed = {}
    for entry in artifacts:
        fname = entry["file"]
        fpath = os.path.join(DATA_DIR, fname)
        if not os.path.isfile(fpath):
            fail(f"missing artifact file: {fname}")
        gz_bytes = open(fpath, "rb").read()
        if len(gz_bytes) != entry["compressed_bytes"]:
            fail(f"compressed size mismatch for {fname}")
        if sha256_bytes(gz_bytes) != entry["compressed_sha256"]:
            fail(f"compressed sha256 mismatch for {fname}")
        try:
            raw = gzip.decompress(gz_bytes)
        except Exception as exc:
            fail(f"gzip decompress failed for {fname}: {exc}")
        if len(raw) != entry["uncompressed_bytes"]:
            fail(f"uncompressed size mismatch for {fname}")
        if sha256_bytes(raw) != entry["uncompressed_sha256"]:
            fail(f"uncompressed sha256 mismatch for {fname}")
        decompressed[fname] = raw

    print("CHECK 1 PASS: 17/17 manifest SHA-256 and size checks (compressed + uncompressed)")

    # 2. Validate problem metadata and solver source presence.
    prob = json.loads(decompressed["problem.json.gz"].decode("utf-8"))
    if prob.get("id") != "PC-010633" or prob.get("no") != 10633:
        fail("problem.json id/no mismatch")
    cpp_src = decompressed["solve.cpp.gz"].decode("utf-8")
    if "compute_diagnostics" not in cpp_src or "FLUID_PC" not in cpp_src:
        fail("solve.cpp.gz missing expected solver symbols")
    print("CHECK 2 PASS: problem.json.gz and solve.cpp.gz validated")

    # 3. Validate all 8 shards, 16 seeds, horizons, finiteness, and recompute metrics.
    data = {}
    task7_nonzero = []
    for tid in range(8):
        fname = f"results_{tid}.json.gz"
        shard = json.loads(decompressed[fname].decode("utf-8"))
        if shard.get("pc") != "PC-10633":
            fail(f"{fname}: pc != PC-10633")
        if shard.get("task_id") != tid:
            fail(f"{fname}: task_id mismatch")
        pr = shard["params"]
        if (pr["nx"], pr["ny"]) != (320, 640):
            fail(f"{fname}: unexpected grid")
        if pr["Lx"] != 1.0 or pr["Ly"] != 2.0:
            fail(f"{fname}: unexpected domain")
        if pr["bg"] != 0.0 or pr["eta_anom"] != 0.0 or pr["eta_H"] != 0.0:
            fail(f"{fname}: unexpected closure parameters")
        if pr["nu"] != 0.0005 or pr["v_drive"] != 0.02 or pr["t_end"] != EXPECTED_T_END:
            fail(f"{fname}: unexpected transport/drive/horizon parameters")

        S = int(round(pr["S"]))
        di = float(pr["d_i"])
        exp_S = EXPECTED_S[tid % 4]
        exp_di = EXPECTED_DI[tid // 4]
        if S != exp_S or abs(di - exp_di) > 1e-12:
            fail(f"{fname}: unexpected (S, d_i)=({S}, {di})")

        seeds = shard["seeds"]
        if len(seeds) != 2:
            fail(f"{fname}: expected 2 seeds, got {len(seeds)}")

        recs = []
        for si, s in enumerate(seeds):
            if s["seed"] != EXPECTED_SEEDS[si]:
                fail(f"{fname}: unexpected seed {s['seed']}")
            if not s["converged_ok"]:
                fail(f"{fname} seed {s['seed']}: converged_ok is false")
            if abs(s["final_t"] - EXPECTED_T_END) > 1e-9:
                fail(f"{fname} seed {s['seed']}: final_t != {EXPECTED_T_END}")
            ser = s["series"]
            if len(ser) != EXPECTED_SAMPLES:
                fail(f"{fname} seed {s['seed']}: expected {EXPECTED_SAMPLES} samples, got {len(ser)}")
            # Check monotonic t and finite values
            prev_t = -1.0
            for pt in ser:
                t = pt["t"]
                if t <= prev_t:
                    fail(f"{fname} seed {s['seed']}: non-increasing t at {t}")
                prev_t = t
                for k, v in pt.items():
                    if not isinstance(v, (int, float)) or not math.isfinite(v):
                        fail(f"{fname} seed {s['seed']}: non-finite {k} at t={t}")
            if abs(ser[0]["t"]) > 1e-12 or abs(ser[-1]["t"] - EXPECTED_T_END) > 1e-9:
                fail(f"{fname} seed {s['seed']}: time endpoints mismatch")
            # Cross-check summary fields against series
            if abs(max(x["M_R"] for x in ser) - s["M_R_peak"]) > 1e-8:
                fail(f"{fname} seed {s['seed']}: M_R_peak mismatch")
            if abs(max(x["J_max"] for x in ser) - s["J_max_overall"]) > 1e-6:
                fail(f"{fname} seed {s['seed']}: J_max_overall mismatch")
            if abs((s["E_B_0"] - ser[-1]["E_B"]) - s["delta_E_B"]) > 1e-7:
                fail(f"{fname} seed {s['seed']}: delta_E_B mismatch")
            if max(x["N_O"] for x in ser) != s["max_N_O"]:
                fail(f"{fname} seed {s['seed']}: max_N_O mismatch")

            r_full = (ser[-1]["Phi_rec"] - ser[0]["Phi_rec"]) / (ser[-1]["t"] - ser[0]["t"])
            r_49 = ols_slope([x["t"] for x in ser if x["t"] >= 4.0], [x["Phi_rec"] for x in ser if x["t"] >= 4.0])
            r_69 = ols_slope([x["t"] for x in ser if x["t"] >= 6.0], [x["Phi_rec"] for x in ser if x["t"] >= 6.0])
            fd = [
                (ser[i]["Phi_rec"] - ser[i - 1]["Phi_rec"]) / (ser[i]["t"] - ser[i - 1]["t"])
                for i in range(1, len(ser))
            ]
            mr_49_pts = [x["M_R"] for x in ser if x["t"] >= 4.0]
            recs.append({
                "r_full": r_full,
                "r_49": r_49,
                "r_69": r_69,
                "r_max": max(fd),
                "phi_end": ser[-1]["Phi_rec"],
                "mr_pk": s["M_R_peak"],
                "mr_49": sum(mr_49_pts) / len(mr_49_pts),
                "jmax": s["J_max_overall"],
                "nX_max": max(x["N_X"] for x in ser),
                "nO_max": max(x["N_O"] for x in ser),
                "drift_end": ser[-1]["drift"],
            })
            if tid == 7:
                nz = [x["t"] for x in ser if x["N_X"] > 0 or x["N_O"] > 0]
                task7_nonzero.append((s["seed"], len(nz), nz[0], max(x["N_X"] for x in ser), max(x["N_O"] for x in ser)))

        data[(di, S)] = {k: sum(r[k] for r in recs) / len(recs) for k in recs[0]}

    print("CHECK 3 PASS: 8/8 shards, 16/16 seeds, 1824 finite diagnostic samples, summary cross-checks ok")

    # 4. Print verified seed-averaged table
    print("\nSeed-averaged summary:")
    print("S    | di    | r_full   | r_49     | r_69     | r_max   | MR_pk   | MR_49   | r_f/MRp | r49/MR49 | Phi_end | J_max  | nX  | nO  | drift_end")
    for di in EXPECTED_DI:
        for S in EXPECTED_S:
            r = data[(di, S)]
            print(
                f"{S:4d} | {di:.3f} | {r['r_full']:.6f} | {r['r_49']:.6f} | {r['r_69']:.6f} | "
                f"{r['r_max']:.5f} | {r['mr_pk']:.5f} | {r['mr_49']:.5f} | "
                f"{r['r_full']/r['mr_pk']:.4f}  | {r['r_49']/r['mr_49']:.4f}   | "
                f"{r['phi_end']:.5f} | {r['jmax']:6.2f} | {r['nX_max']:.1f} | {r['nO_max']:.1f} | {r['drift_end']:.4f}"
            )

    # 5. Verify qualitative claims strictly
    ratios = []
    print("\nHall enhancement ratios (d_i=0.012 / d_i=0.004):")
    for S in EXPECTED_S:
        ratio = data[(0.012, S)]["r_full"] / data[(0.004, S)]["r_full"]
        slope = math.log(data[(0.004, S)]["r_full"] / data[(0.012, S)]["r_full"]) / math.log(3.0)
        ratios.append(ratio)
        print(f"  S={S:4d}: r_full_ratio={ratio:.4f}, dlog(r_full)/dlog(Lx/di)={slope:+.4f}")

    if not all(r > 1.0 for r in ratios):
        fail("Hall enhancement ratio not > 1 at every S")
    if not all(ratios[i] < ratios[i + 1] for i in range(len(ratios) - 1)):
        fail("Hall enhancement ratio not monotonically increasing with S")

    # Verify plateau at d_i=0.004 and monotonic rise at d_i=0.012
    if not (data[(0.004, 8000)]["r_full"] < data[(0.004, 4000)]["r_full"]):
        fail("expected slight plateau/dip at d_i=0.004 S=8000 vs S=4000")
    r_012 = [data[(0.012, S)]["r_full"] for S in EXPECTED_S]
    if not all(r_012[i] < r_012[i + 1] for i in range(len(r_012) - 1)):
        fail("expected monotonic r_full rise at d_i=0.012")

    # Verify tasks 0-6 have zero extrema, task 7 has supra-threshold extrema
    for tid_di, tid_S in [(0.004, s) for s in EXPECTED_S] + [(0.012, s) for s in EXPECTED_S[:3]]:
        if data[(tid_di, tid_S)]["nX_max"] != 0.0 or data[(tid_di, tid_S)]["nO_max"] != 0.0:
            fail(f"expected zero extrema at d_i={tid_di}, S={tid_S}")
    print("\nTask 7 supra-threshold extrema (thresh=5e-5):")
    for seed, cnt, t_first, nx_m, no_m in task7_nonzero:
        print(f"  seed={seed}: nonzero_samples={cnt}/114, first_t={t_first:.2f}, max_N_X={nx_m}, max_N_O={no_m}")

    # Verify log-log OLS fits vs S
    print("\nLog-log OLS fits vs S:")
    xs = [math.log(S) for S in EXPECTED_S]
    for di in EXPECTED_DI:
        for metric in ["r_full", "r_49", "r_69", "jmax", "mr_49"]:
            ys = [math.log(data[(di, S)][metric]) for S in EXPECTED_S]
            a, _, r2 = ols_fit_r2(xs, ys)
            print(f"  d_i={di:.3f} {metric:6s} ~ S^{a:+.4f} (R^2={r2:.4f})")

    print("\nALL CHECKS PASSED (PC-010633 original 8 shards)")

    # 6. Audit exact upstream numerical dissipation & effective Pm across original and extended runs
    cf_up = math.sqrt((5.0 / 3.0) * 0.1 + 1.0)
    print(f"\nUpstream numerical dissipation & effective Pm audit (320x640, c_f={cf_up:.6f}, D_rho=2.0e-4):")
    for S_g, nu_g, rus_g in [(1000, 5e-4, 0.15), (2000, 5e-4, 0.15), (4000, 5e-4, 0.15), (8000, 5e-4, 0.15), (8000, 1.25e-4, 0.15), (16000, 5e-4, 0.05), (16000, 6.25e-5, 0.15)]:
        eta_g = 1.0 / S_g
        d_rus = rus_g * 0.5 * cf_up / 320.0
        d_bz = 0.25 * d_rus
        print(f"  S={S_g:5d} nu={nu_g:.2e} rus={rus_g:.2f}: Pm_nom={nu_g/eta_g:.2f} Pm_eff={(nu_g+d_rus)/eta_g:.2f} d_rus/eta0={d_rus/eta_g:.2f}x d_bz/eta0={d_bz/eta_g:.2f}x")

    # 7. Validate all 6 extended high-S / resolved-d_i / Pm=1 runs (seed 31710001)
    ext_specs = [
        ("ext_S8000_di008_Pm4_v02_r015.json.gz",  8000,  0.008, 5.0e-4,   0.02, 0.15, True,  1, 2),
        ("ext_S8000_di012_Pm1_v02_r015.json.gz",  8000,  0.012, 1.25e-4,  0.02, 0.15, True,  2, 2),
        ("ext_S16000_di008_Pm8_v04_r015.json.gz", 16000, 0.008, 5.0e-4,   0.04, 0.15, True,  1, 4),
        ("ext_S16000_di012_Pm8_v02_r005.json.gz", 16000, 0.012, 5.0e-4,   0.02, 0.05, False, 6, 8),
        ("ext_S16000_di012_Pm1_v02_r015.json.gz", 16000, 0.012, 6.25e-5,  0.02, 0.15, False, 3, 5),
        ("ext_S16000_di012_Pm1_v04_r005.json.gz", 16000, 0.012, 6.25e-5,  0.04, 0.05, False, 0, 2),
    ]
    print("\nExtended runs (320x640, seed=31710001; ok=False indicates explicit-Hall NaN/Inf abort at eta_H=0 after plasmoid onset):")
    ext_rf = {}
    for fn, exp_s, exp_di, exp_nu, exp_v, exp_r, exp_ok, exp_nx, exp_no in ext_specs:
        d = json.loads(decompressed[fn].decode("utf-8"))
        pr = d["params"]
        if abs(pr["S"] - exp_s) > 1e-6 or abs(pr["d_i"] - exp_di) > 1e-12 or abs(pr["nu"] - exp_nu) > 1e-12:
            fail(f"{fn}: param mismatch")
        if abs(pr["v_drive"] - exp_v) > 1e-12 or abs(pr["rusanov"] - exp_r) > 1e-12:
            fail(f"{fn}: v_drive/rusanov mismatch")
        s = d["seeds"][0]
        if bool(s["converged_ok"]) != exp_ok:
            fail(f"{fn}: converged_ok mismatch")
        ser = s["series"]
        for pt in ser:
            if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in pt.values()):
                fail(f"{fn}: non-finite diagnostic sample at t={pt.get('t')}")
        nx_m = max(x["N_X"] for x in ser)
        no_m = max(x["N_O"] for x in ser)
        if nx_m != exp_nx or no_m != exp_no:
            fail(f"{fn}: extrema mismatch got ({nx_m},{no_m}) != ({exp_nx},{exp_no})")
        t_end = ser[-1]["t"]
        rf = (ser[-1]["Phi_rec"] - ser[0]["Phi_rec"]) / (t_end - ser[0]["t"])
        r49 = ols_slope([x["t"] for x in ser if x["t"] >= 4.0], [x["Phi_rec"] for x in ser if x["t"] >= 4.0]) if t_end >= 5.0 else float("nan")
        mr49_pts = [x["M_R"] for x in ser if x["t"] >= 4.0]
        mr49 = sum(mr49_pts) / len(mr49_pts) if mr49_pts else float("nan")
        nz = [x["t"] for x in ser if x["N_X"] > 0 or x["N_O"] > 0]
        ext_rf[fn] = rf
        print(
            f"  {fn:39s} ok={str(exp_ok):5s} t={t_end:5.2f} r_f={rf:.6f} r_49={r49:.6f} "
            f"MR_pk={s['M_R_peak']:.5f} MR_49={mr49:.5f} Jm={s['J_max_overall']:5.1f} "
            f"NX={nx_m} NO={no_m} t_on={nz[0]:.2f}"
        )

    # Confirm monotonic d_i ladder at S=8000, Pm=4, v=0.02, seed 31710001: 0.004 < 0.008 < 0.012
    r3_s0 = json.loads(decompressed["results_3.json.gz"].decode("utf-8"))["seeds"][0]["series"]
    r7_s0 = json.loads(decompressed["results_7.json.gz"].decode("utf-8"))["seeds"][0]["series"]
    rf_004 = (r3_s0[-1]["Phi_rec"] - r3_s0[0]["Phi_rec"]) / (r3_s0[-1]["t"] - r3_s0[0]["t"])
    rf_012 = (r7_s0[-1]["Phi_rec"] - r7_s0[0]["Phi_rec"]) / (r7_s0[-1]["t"] - r7_s0[0]["t"])
    rf_008 = ext_rf["ext_S8000_di008_Pm4_v02_r015.json.gz"]
    rf_pm1 = ext_rf["ext_S8000_di012_Pm1_v02_r015.json.gz"]
    if not (rf_004 < rf_008 < rf_012 < rf_pm1):
        fail(f"Unexpected S=8000 ordering: {rf_004}, {rf_008}, {rf_012}, {rf_pm1}")
    print(f"\nCHECK 4 PASS: S=8000 (seed 31710001) r_full: di=0.004 ({rf_004:.6f}) < di=0.008 ({rf_008:.6f}) < di=0.012/Pm4 ({rf_012:.6f}) < di=0.012/Pm1 ({rf_pm1:.6f})")
    print(f"  resolved-only Hall ratio di=0.012/0.008 = {rf_012/rf_008:.4f}x; Pm=1 vs Pm=4 at di=0.012 = {rf_pm1/rf_012:.4f}x")
    print("ALL CHECKS PASSED (PC-010633 partial Hall-MHD survey + 6 extended runs)")


if __name__ == "__main__":
    main()
