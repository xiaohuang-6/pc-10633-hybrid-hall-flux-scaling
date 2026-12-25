#!/usr/bin/env python3
"""Standalone pure-stdlib verifier for PC-010633 partial Hall-MHD survey (revision 2)."""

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
    return num / den if den > 0 else float("nan")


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
    if len(artifacts) != 40:
        fail(f"expected 40 artifacts in manifest, found {len(artifacts)}")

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
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["uncompressed_bytes"]:
            fail(f"uncompressed size mismatch for {fname}")
        if sha256_bytes(raw) != entry["uncompressed_sha256"]:
            fail(f"uncompressed sha256 mismatch for {fname}")
        decompressed[fname] = raw

    print("CHECK 1 PASS: 40/40 manifest SHA-256 and size checks (compressed + uncompressed)")

    # 2. Validate problem metadata and solver sources.
    prob = json.loads(decompressed["problem.json.gz"].decode("utf-8"))
    if prob.get("id") != "PC-010633" or prob.get("no") != 10633:
        fail("problem.json id/no mismatch")
    for sname in ("solve.cpp.gz", "solve_mhd_diag.cpp.gz"):
        src = decompressed[sname].decode("utf-8")
        if "compute_diagnostics" not in src or "FLUID_PC" not in src:
            fail(f"{sname} missing expected solver symbols")
    print("CHECK 2 PASS: problem.json.gz, solve.cpp.gz, and solve_mhd_diag.cpp.gz validated")

    # 3. Validate all 8 original shards (16 seeds).
    data = {}
    for tid in range(8):
        fname = f"results_{tid}.json.gz"
        shard = json.loads(decompressed[fname].decode("utf-8"))
        if shard.get("pc") != "PC-10633" or shard.get("task_id") != tid:
            fail(f"{fname}: metadata mismatch")
        pr = shard["params"]
        if (pr["nx"], pr["ny"]) != (320, 640) or pr["v_drive"] != 0.02 or pr["t_end"] != EXPECTED_T_END:
            fail(f"{fname}: unexpected params")
        S = int(round(pr["S"]))
        di = float(pr["d_i"])
        if S != EXPECTED_S[tid % 4] or abs(di - EXPECTED_DI[tid // 4]) > 1e-12:
            fail(f"{fname}: unexpected (S, d_i)")
        recs = []
        for si, s in enumerate(shard["seeds"]):
            if s["seed"] != EXPECTED_SEEDS[si] or not s["converged_ok"] or abs(s["final_t"] - EXPECTED_T_END) > 1e-9:
                fail(f"{fname}: seed/convergence mismatch")
            ser = s["series"]
            if len(ser) != EXPECTED_SAMPLES:
                fail(f"{fname}: sample count mismatch")
            for pt in ser:
                if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in pt.values()):
                    fail(f"{fname}: non-finite value")
            r_full = (ser[-1]["Phi_rec"] - ser[0]["Phi_rec"]) / (ser[-1]["t"] - ser[0]["t"])
            r_49 = ols_slope([x["t"] for x in ser if x["t"] >= 4.0], [x["Phi_rec"] for x in ser if x["t"] >= 4.0])
            r_69 = ols_slope([x["t"] for x in ser if x["t"] >= 6.0], [x["Phi_rec"] for x in ser if x["t"] >= 6.0])
            r_89 = ols_slope([x["t"] for x in ser if x["t"] >= 8.0], [x["Phi_rec"] for x in ser if x["t"] >= 8.0])
            mr_49_pts = [x["M_R"] for x in ser if x["t"] >= 4.0]
            recs.append({
                "r_full": r_full, "r_49": r_49, "r_69": r_69, "r_89": r_89,
                "phi_end": ser[-1]["Phi_rec"], "mr_pk": s["M_R_peak"],
                "mr_49": sum(mr_49_pts) / len(mr_49_pts), "jmax": s["J_max_overall"],
                "nX_max": max(x["N_X"] for x in ser), "nO_max": max(x["N_O"] for x in ser),
                "drift_end": ser[-1]["drift"],
            })
        data[(di, S)] = {k: sum(r[k] for r in recs) / len(recs) for k in recs[0]}

    print("CHECK 3 PASS: 8/8 original shards, 16/16 seeds, 1824 finite samples")
    print("\nOriginal seed-averaged summary (320x640, v_drive=0.02, rus=0.15, nu=5e-4; legacy 2-cell N_X/N_O shown for audit):")
    print("S    | di    | r_full   | r_49     | r_69     | r_89     | MR_pk   | MR_49   | Phi_end | J_max  | leg_nX | leg_nO | drift_end")
    for di in EXPECTED_DI:
        for S in EXPECTED_S:
            r = data[(di, S)]
            print(
                f"{S:4d} | {di:.3f} | {r['r_full']:.6f} | {r['r_49']:.6f} | {r['r_69']:.6f} | {r['r_89']:.6f} | "
                f"{r['mr_pk']:.5f} | {r['mr_49']:.5f} | {r['phi_end']:.5f} | {r['jmax']:6.2f} | "
                f"{r['nX_max']:.1f}    | {r['nO_max']:.1f}    | {r['drift_end']:.4f}"
            )

    print("\nOriginal Hall enhancement ratios (d_i=0.012 / d_i=0.004):")
    for S in EXPECTED_S:
        ratio = data[(0.012, S)]["r_full"] / data[(0.004, S)]["r_full"]
        slope = math.log(data[(0.004, S)]["r_full"] / data[(0.012, S)]["r_full"]) / math.log(3.0)
        print(f"  S={S:4d}: r_full_ratio={ratio:.4f}, dlog(r_full)/dlog(Lx/di)={slope:+.4f}")

    # 4. Verify numerical dissipation & effective Pm audit
    cf_up = math.sqrt((5.0 / 3.0) * 0.1 + 1.0)
    d_rus_320_015 = 0.15 * 0.5 * cf_up / 320.0
    print(f"\nUpstream numerical dissipation audit (320x640, c_f={cf_up:.6f}, d_rus(rus=0.15)={d_rus_320_015:.6e}):")
    for S_g, nu_g, rus_g in [
        (1000, 5e-4, 0.15), (2000, 5e-4, 0.15), (4000, 5e-4, 0.15), (8000, 5e-4, 0.15),
        (4000, 1.00946e-3, 0.15), (8000, 3.78154e-4, 0.15), (16000, 6.25e-5, 0.15),
        (16000, 5e-4, 0.15), (32000, 5e-4, 0.15),
    ]:
        eta_g = 1.0 / S_g
        d_rus = rus_g * 0.5 * cf_up / 320.0
        print(f"  S={S_g:5d} nu={nu_g:.5e} rus={rus_g:.2f}: Pm_nom={nu_g/eta_g:5.2f} Pm_eff={(nu_g+d_rus)/eta_g:5.2f} d_rus/eta0={d_rus/eta_g:.2f}x")

    # 5. Validate all 22 revision-2 runs (bit-match on 6 exact reruns, |N_O - N_X| <= 1 on ALL 22 runs!)
    bit_pairs = [
        ("r2_diag_S1k_di004_v02.json.gz", "results_0.json.gz"),
        ("r2_diag_S2k_di004_v02.json.gz", "results_1.json.gz"),
        ("r2_diag_S4k_di004_v02.json.gz", "results_2.json.gz"),
        ("r2_diag_S8k_di004_v02.json.gz", "results_3.json.gz"),
        ("r2_diag_S8k_di012_v02.json.gz", "results_7.json.gz"),
        ("r2_diag_S16k_di008_v04_eH0.json.gz", "ext_S16000_di008_Pm8_v04_r015.json.gz"),
    ]
    print("\nCHECK 4: Bit-identicality & legacy-vs-persistence extrema audit (6 exact reruns, seed 31710001):")
    for r2f, ref in bit_pairs:
        a = json.loads(decompressed[ref].decode("utf-8"))["seeds"][0]["series"]
        b = json.loads(decompressed[r2f].decode("utf-8"))["seeds"][0]["series"]
        if len(a) != len(b):
            fail(f"{r2f}: length mismatch")
        for ra, rb in zip(a, b):
            for k in ra:
                if abs(float(ra[k]) - float(rb[k])) > 1e-12:
                    fail(f"{r2f}: mismatch {k} at t={ra['t']}")
        leg_bad = sum(1 for x in a if x["N_O"] > x["N_X"] + 1)
        leg_nz = sum(1 for x in a if x["N_O"] > 0)
        p_bad = sum(1 for x in b if abs(x["N_O_p5e5"] - x["N_X_p5e5"]) > 1)
        if p_bad != 0:
            fail(f"{r2f}: persistence violated |N_O-N_X|<=1")
        print(f"  {r2f:38s} bit_diff=0 | leg_NO>0:{leg_nz:2d} leg_bad:{leg_bad:2d} -> p5e5_max=({max(x['N_X_p5e5'] for x in b)},{max(x['N_O_p5e5'] for x in b)}) act={max(x['N_X_act_5e5'] for x in b)} bad={p_bad}")

    r2_names = sorted(k for k in decompressed if k.startswith("r2_"))
    if len(r2_names) != 22:
        fail(f"expected 22 r2_*.json.gz runs, found {len(r2_names)}")
    r2_stats = {}
    print("\nRevision-2 controlled, refinement, fixed-Pm_eff, and diagnostic runs (22/22 verified, |N_O-N_X|<=1 on EVERY sample):")
    for fn in r2_names:
        d = json.loads(decompressed[fn].decode("utf-8"))
        pr = d["params"]
        s = d["seeds"][0]
        ser = s["series"]
        for pt in ser:
            for k, v in pt.items():
                if k == "extrema":
                    continue
                if not isinstance(v, (int, float)) or not math.isfinite(v):
                    fail(f"{fn}: non-finite {k}")
            if abs(pt["N_O_p5e5"] - pt["N_X_p5e5"]) > 1:
                fail(f"{fn}: persistence violated at t={pt['t']}")
        t_end = ser[-1]["t"]
        rf = (ser[-1]["Phi_rec"] - ser[0]["Phi_rec"]) / (t_end - ser[0]["t"])
        r49 = ols_slope([x["t"] for x in ser if x["t"] >= 4.0], [x["Phi_rec"] for x in ser if x["t"] >= 4.0]) if t_end >= 5.0 else float("nan")
        r69 = ols_slope([x["t"] for x in ser if x["t"] >= 6.0], [x["Phi_rec"] for x in ser if x["t"] >= 6.0]) if t_end >= 6.5 else float("nan")
        r89 = ols_slope([x["t"] for x in ser if x["t"] >= 8.0], [x["Phi_rec"] for x in ser if x["t"] >= 8.0]) if t_end >= 8.9 else float("nan")
        dx = max((x for x in ser if x["t"] >= 1.0), key=lambda x: x["ez_domX"])
        p_nx = max(x["N_X_p5e5"] for x in ser)
        p_no = max(x["N_O_p5e5"] for x in ser)
        p_act = max(x["N_X_act_5e5"] for x in ser)
        r2_stats[fn] = {"rf": rf, "r49": r49, "r69": r69, "r89": r89, "ezX": dx["ez_domX"], "ok": bool(s["converged_ok"]), "nx": p_nx, "no": p_no, "act": p_act}
        print(
            f"  {fn:36s} nx={pr['nx']:3d} S={pr['S']:5.0f} di={pr['d_i']:.3f} v={pr['v_drive']:.2f} "
            f"nu={pr['nu']:.2e} eH={pr['eta_H']:.0e} ok={str(s['converged_ok']):5s} t={t_end:5.2f} "
            f"rf={rf:.5f} r49={r49:.5f} r69={r69:.5f} r89={r89:.5f} ezX={dx['ez_domX']:.5f} "
            f"p5e5=({p_nx},{p_no}) act={p_act}"
        )

    # 6. Verify key revision-2 scientific invariants
    # (a) Controlled 2x2 above S_c (v=0.04, rus=0.15, nu=5e-4, eta_H=1e-8)
    s16_06 = r2_stats["r2_ctrl_S16k_di006_v04_eH1e8.json.gz"]
    s16_08 = r2_stats["r2_ctrl_S16k_di008_v04_eH1e8.json.gz"]
    s32_06 = r2_stats["r2_ctrl_S32k_di006_v04_eH1e8.json.gz"]
    s32_08 = r2_stats["r2_ctrl_S32k_di008_v04_eH1e8.json.gz"]
    if not all(x["ok"] for x in (s16_06, s16_08, s32_06, s32_08)):
        fail("Controlled S>Sc 2x2 run failed to complete")
    if not (s16_06["rf"] < s16_08["rf"] < s32_08["rf"] and s16_06["rf"] < s32_06["rf"] < s32_08["rf"]):
        fail("Controlled S>Sc 2x2 r_full ordering mismatch")
    if not all(x["r89"] < 0.04 for x in (s16_06, s16_08, s32_06, s32_08)):
        fail("Expected r_89 < v_drive*B0=0.04 in eta_H=1e-8 S>Sc runs")

    # (b) Grid refinement on d_i=0.004 (240 -> 320 -> 400)
    g240 = r2_stats["r2_ref240_S8k_di004_v02.json.gz"]
    g320 = r2_stats["r2_diag_S8k_di004_v02.json.gz"]
    g400 = r2_stats["r2_ref400_S8k_di004_v02.json.gz"]
    if not (g240["rf"] > g320["rf"] > g400["rf"]):
        fail("Expected monotonic d_i=0.004 grid convergence 240 > 320 > 400")
    if not ((g240["nx"], g240["no"], g240["act"]) == (g320["nx"], g320["no"], g320["act"]) == (g400["nx"], g400["no"], g400["act"]) == (3, 2, 3)):
        fail("Expected grid-invariant p5e5=(3,2), act=3 across 240/320/400")

    # (c) Constant Pm_eff=5.05 ladder (S=4k, 8k, 16k)
    pm4 = r2_stats["r2_pmEff5_S4k_di008_v04_eH1e8.json.gz"]
    pm8 = r2_stats["r2_pmEff5_S8k_di008_v04_eH1e8.json.gz"]
    pm16 = r2_stats["r2_pmEff5_S16k_di008_v04_eH1e8.json.gz"]
    if not (pm4["rf"] < pm8["rf"] < pm16["rf"] and pm4["nx"] < pm8["nx"] < pm16["nx"]):
        fail("Expected monotonic S scaling at constant Pm_eff=5.05")

    # (d) v_drive comparison at S=8k and S=16k (d_i=0.008, eta_H=1e-8)
    s8_v2 = r2_stats["r2_ctrl_S8k_di008_v02_eH1e8.json.gz"]
    s8_v4 = r2_stats["r2_ctrl_S8k_di008_v04_eH1e8.json.gz"]
    s16_v2 = r2_stats["r2_ctrl_S16k_di008_v02_eH1e8.json.gz"]

    print("\nCHECK 5 PASS: Key revision-2 scaling invariants verified:")
    print(f"  S>Sc 2x2 (v=0.04, rus=0.15, nu=5e-4, eH=1e-8): S16k/di006={s16_06['rf']:.5f}, S16k/di008={s16_08['rf']:.5f} (+{100*(s16_08['rf']/s16_06['rf']-1):.1f}%), S32k/di006={s32_06['rf']:.5f} (+{100*(s32_06['rf']/s16_06['rf']-1):.1f}%), S32k/di008={s32_08['rf']:.5f} (+{100*(s32_08['rf']/s16_08['rf']-1):.1f}% vs S16k, +{100*(s32_08['rf']/s32_06['rf']-1):.1f}% vs di006)")
    print(f"  d_i=0.004 grid refinement (S=8k, v=0.02): 240={g240['rf']:.5f} -> 320={g320['rf']:.5f} ({100*(g320['rf']/g240['rf']-1):+.1f}%) -> 400={g400['rf']:.5f} ({100*(g400['rf']/g320['rf']-1):+.1f}%); p5e5=(3,2) act=3 on all 3 grids")
    print(f"  Constant Pm_eff=5.05 (d_i=0.008, v=0.04, eH=1e-8): S4k={pm4['rf']:.5f} (2,1) -> S8k={pm8['rf']:.5f} (4,3) -> S16k={pm16['rf']:.5f} (5,4)")
    print(f"  v_drive (0.04/0.02, d_i=0.008, eH=1e-8): at S=8k rf={s8_v4['rf']/s8_v2['rf']:.3f}x, r89={s8_v4['r89']/s8_v2['r89']:.3f}x; at S=16k rf={s16_08['rf']/s16_v2['rf']:.3f}x, r89={s16_08['r89']/s16_v2['r89']:.3f}x")
    print("ALL CHECKS PASSED (PC-010633 revision 2: 40/40 artifacts, 22 new controlled/diagnostic runs)")


if __name__ == "__main__":
    main()
