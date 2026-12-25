#!/usr/bin/env python3
"""Self-contained stdlib verifier for PC-3171 single-sheet reconnection study."""

import gzip
import hashlib
import json
import math
import os
import sys
from typing import List, Tuple

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def trapz(ts: List[float], ys: List[float]) -> float:
    return sum(0.5 * (ys[i] + ys[i + 1]) * (ts[i + 1] - ts[i]) for i in range(len(ts) - 1))


def close(a: float, b: float, tol: float = 1e-6) -> bool:
    return math.isfinite(a) and math.isfinite(b) and abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def mean_std(vals: List[float]) -> Tuple[float, float]:
    n = len(vals)
    if n == 0:
        return 0.0, 0.0
    m = sum(vals) / n
    if n == 1:
        return m, 0.0
    var = max(0.0, (sum(v * v for v in vals) / n - m * m) * n / (n - 1))
    return m, math.sqrt(var)


def ols_slope(xs: List[float], ys: List[float]) -> float:
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)


def max_dphi_dt_late(ser: List[dict]) -> Tuple[float, float]:
    best_v, best_t = -1.0, 0.0
    for i in range(1, len(ser)):
        t = float(ser[i]["t"])
        if t >= 1.0:
            v = (float(ser[i]["Phi_rec"]) - float(ser[i - 1]["Phi_rec"])) / (t - float(ser[i - 1]["t"]))
            if v > best_v:
                best_v, best_t = v, t
    return best_v, best_t


def main() -> None:
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    if not os.path.isfile(manifest_path):
        fail("missing data/manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    if manifest.get("problem_id") != "PC-3171":
        fail("manifest problem_id mismatch")
    if len(manifest.get("files", [])) != 23:
        fail(f"expected 23 archived files in manifest, got {len(manifest.get('files', []))}")

    # 1. Verify byte-level hashes for all .gz files and their decompressed payloads
    for entry in manifest["files"]:
        gz_path = os.path.join(DATA_DIR, entry["file"])
        if not os.path.isfile(gz_path):
            fail(f"missing data file: {entry['file']}")
        with open(gz_path, "rb") as f:
            gz_bytes = f.read()
        if len(gz_bytes) != entry["gz_bytes"]:
            fail(f"gz size mismatch for {entry['file']}: {len(gz_bytes)} != {entry['gz_bytes']}")
        if sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            fail(f"gz sha256 mismatch for {entry['file']}")
        raw_bytes = gzip.decompress(gz_bytes)
        if len(raw_bytes) != entry["raw_bytes"]:
            fail(f"raw size mismatch for {entry['file']}: {len(raw_bytes)} != {entry['raw_bytes']}")
        if sha256_bytes(raw_bytes) != entry["raw_sha256"]:
            fail(f"raw sha256 mismatch for {entry['file']}")

    # 2. Verify problem.json.gz
    with gzip.open(os.path.join(DATA_DIR, "problem.json.gz"), "rt", encoding="utf-8") as f:
        prob = json.load(f)
    if prob.get("id") != "PC-003171" or prob.get("no") != 3171:
        fail("problem.json.gz id/no mismatch")

    # 3. Verify all 8 shards and recompute every summary metric from time series
    expected_seeds = [31710001, 31710098]
    shard_summaries = []
    p_eta_0_ratios = []
    e_b_0_all = []

    print("PC-3171 VERIFICATION SUMMARY")
    print("Manifest: 23/23 gzipped payloads verified (gz + raw SHA-256 exact)")
    print("Scope: Single-sheet 2.5D compressible resistive+Hall MHD (d_i=0.006, bg=0, nx=320, ny=640, t_end=9.0)")
    print("Status: Onset-threshold/onset-time claims WITHDRAWN (640x1280 pending); breakout timing/energy-release conclusions WITHDRAWN.")
    print("Table: task | v_drive | S | eta0 | first_NO (s0,s1) | max_NO (s0,s1) | end_NO | dEB_mean | int_Sin_mean | int_Peta_mean | dEK_mean | Phi_rec_mean | dPhi_max_mean | r49_mean | r89_mean | MR_late_max_mean | Jmax_mean | d_min_mean")

    for task_id in range(8):
        fname = f"results_{task_id}.json.gz"
        with gzip.open(os.path.join(DATA_DIR, fname), "rt", encoding="utf-8") as f:
            d = json.load(f)

        if d.get("pc") != "PC-3171":
            fail(f"{fname}: pc field mismatch: {d.get('pc')}")
        if d.get("task_id") != task_id:
            fail(f"{fname}: task_id mismatch: {d.get('task_id')}")

        pr = d["params"]
        exp_vd = 0.04 if task_id // 4 else 0.012
        exp_eta0 = 0.001 / (1 << (task_id % 4))
        exp_S = 1.0 / exp_eta0

        checks = [
            ("nx", pr["nx"], 320),
            ("ny", pr["ny"], 640),
            ("n_seeds", pr["n_seeds"], 2),
            ("Lx", pr["Lx"], 1.0),
            ("Ly", pr["Ly"], 2.0),
            ("t_end", pr["t_end"], 9.0),
            ("diag_dt", pr["diag_dt"], 0.08),
            ("B0", pr["B0"], 1.0),
            ("bg", pr["bg"], 0.0),
            ("w0", pr["w0"], 0.025),
            ("beta0", pr["beta0"], 0.2),
            ("d_i", pr["d_i"], 0.006),
            ("eta0", pr["eta0"], exp_eta0),
            ("S", pr["S"], exp_S),
            ("eta_anom", pr["eta_anom"], 0.0),
            ("eta_H", pr["eta_H"], 0.0),
            ("nu", pr["nu"], 5.0e-4),
            ("v_drive", pr["v_drive"], exp_vd),
        ]
        for k, got, exp in checks:
            if not close(float(got), float(exp), tol=1e-9):
                fail(f"{fname}: param {k}={got} != {exp}")

        seeds = d.get("seeds", [])
        if len(seeds) != 2:
            fail(f"{fname}: expected 2 seeds, got {len(seeds)}")

        per_seed = []
        for si, s in enumerate(seeds):
            if s.get("seed") != expected_seeds[si]:
                fail(f"{fname} seed[{si}]: unexpected seed {s.get('seed')}")
            if not s.get("converged_ok", False):
                fail(f"{fname} seed[{si}]: converged_ok is false")
            if s.get("steps") != 270900:
                fail(f"{fname} seed[{si}]: unexpected steps {s.get('steps')}")
            if not close(s["final_t"], 9.0, tol=1e-9):
                fail(f"{fname} seed[{si}]: final_t={s['final_t']} != 9.0")

            sr = s.get("series", [])
            if len(sr) != 114:
                fail(f"{fname} seed[{si}]: expected 114 series samples, got {len(sr)}")

            prev_t = -1.0
            prev_eb = None
            for idx, row in enumerate(sr):
                for key in ("t", "E_B", "E_K", "E_th", "P_B", "P_eta", "P_H", "S_in", "M_R", "Phi_rec", "J_max", "delta_eff", "drift"):
                    if not math.isfinite(float(row[key])):
                        fail(f"{fname} seed[{si}] row[{idx}]: non-finite {key}")
                t = float(row["t"])
                if t <= prev_t:
                    fail(f"{fname} seed[{si}] row[{idx}]: non-monotonic t")
                if idx > 0:
                    exp_pb = -(float(row["E_B"]) - prev_eb) / (t - prev_t)
                    if not close(float(row["P_B"]), exp_pb, tol=1e-5):
                        fail(f"{fname} seed[{si}] row[{idx}]: P_B={row['P_B']} != {exp_pb}")
                prev_t = t
                prev_eb = float(row["E_B"])

            if not close(sr[0]["t"], 0.0, tol=1e-12) or not close(sr[-1]["t"], 9.0, tol=1e-9):
                fail(f"{fname} seed[{si}]: series time range mismatch")

            eb0 = sr[0]["E_B"]
            e_b_0_all.append(eb0)
            p_eta_0_ratios.append(sr[0]["P_eta"] / exp_eta0)
            if not close(s["E_B_0"], eb0, tol=1e-6):
                fail(f"{fname} seed[{si}]: E_B_0 mismatch")
            deb = eb0 - sr[-1]["E_B"]
            if not close(s["delta_E_B"], deb, tol=1e-6):
                fail(f"{fname} seed[{si}]: delta_E_B mismatch")
            if not close(s["Phi_rec_final"], sr[-1]["Phi_rec"], tol=1e-6):
                fail(f"{fname} seed[{si}]: Phi_rec_final mismatch")

            pb_peak = 0.0
            t_peak = 0.0
            mr_peak = 0.0
            j_max = 0.0
            d_min = sr[0]["delta_eff"]
            max_no = 0
            max_drift = 0.0
            for row in sr:
                if row["P_B"] > pb_peak:
                    pb_peak = row["P_B"]
                    t_peak = row["t"]
                if row["M_R"] > mr_peak:
                    mr_peak = row["M_R"]
                if row["J_max"] > j_max:
                    j_max = row["J_max"]
                if row["delta_eff"] < d_min:
                    d_min = row["delta_eff"]
                if row["N_O"] > max_no:
                    max_no = row["N_O"]
                if abs(row["drift"]) > max_drift:
                    max_drift = abs(row["drift"])

            if not close(s["P_B_peak"], pb_peak, tol=1e-6):
                fail(f"{fname} seed[{si}]: P_B_peak mismatch")
            if not close(s["t_peak"], t_peak, tol=1e-6) or not close(s["t_peak"], 0.08, tol=1e-6):
                fail(f"{fname} seed[{si}]: t_peak mismatch")
            if not close(s["M_R_peak"], mr_peak, tol=1e-6):
                fail(f"{fname} seed[{si}]: M_R_peak mismatch")
            if not close(s["J_max_overall"], j_max, tol=1e-6):
                fail(f"{fname} seed[{si}]: J_max_overall mismatch")
            if not close(s["delta_eff_min"], d_min, tol=1e-6):
                fail(f"{fname} seed[{si}]: delta_eff_min mismatch")
            if s["max_N_O"] != max_no:
                fail(f"{fname} seed[{si}]: max_N_O mismatch")
            if not close(s["max_energy_drift"], max_drift, tol=1e-6):
                fail(f"{fname} seed[{si}]: max_energy_drift mismatch")

            ts = [float(r["t"]) for r in sr]
            int_sin = trapz(ts, [float(r["S_in"]) for r in sr])
            int_peta = trapz(ts, [float(r["P_eta"]) for r in sr])
            dek = float(sr[-1]["E_K"]) - float(sr[0]["E_K"])
            mr_late = max(float(r["M_R"]) for r in sr if float(r["t"]) >= 1.0)
            dp_max, _ = max_dphi_dt_late(sr)
            r_full = (float(sr[-1]["Phi_rec"]) - float(sr[0]["Phi_rec"])) / float(sr[-1]["t"])
            r_49 = ols_slope([float(r["t"]) for r in sr if r["t"] >= 4.0], [float(r["Phi_rec"]) for r in sr if r["t"] >= 4.0])
            r_89 = ols_slope([float(r["t"]) for r in sr if r["t"] >= 8.0], [float(r["Phi_rec"]) for r in sr if r["t"] >= 8.0])
            no_times = [float(r["t"]) for r in sr if r["N_O"] > 0]
            no2_times = [float(r["t"]) for r in sr if r["N_O"] >= 2]
            first_no = no_times[0] if no_times else None
            first_no2 = no2_times[0] if no2_times else None
            per_seed.append({
                "P_B_peak": pb_peak,
                "t_peak": t_peak,
                "T_50": float(s["T_50"]),
                "delta_E_B": deb,
                "M_R_peak": mr_peak,
                "J_max_overall": j_max,
                "delta_eff_min": d_min,
                "max_N_O": max_no,
                "end_N_O": int(sr[-1]["N_O"]),
                "first_NO": first_no,
                "first_NO2": first_no2,
                "cnt_NO1": sum(1 for r in sr if r["N_O"] == 1),
                "cnt_NO2": sum(1 for r in sr if r["N_O"] == 2),
                "int_Sin": int_sin,
                "int_Peta": int_peta,
                "dEK": dek,
                "Phi_rec_final": float(s["Phi_rec_final"]),
                "M_R_late_max": mr_late,
                "dPhi_max": dp_max,
                "r_full": r_full,
                "r_49": r_49,
                "r_89": r_89,
            })

        es = d["ensemble_summary"]
        for key, getter in [
            ("P_B_peak", lambda x: x["P_B_peak"]),
            ("t_peak", lambda x: x["t_peak"]),
            ("T_50", lambda x: x["T_50"]),
            ("delta_E_B", lambda x: x["delta_E_B"]),
            ("M_R_peak", lambda x: x["M_R_peak"]),
            ("J_max", lambda x: x["J_max_overall"]),
            ("delta_eff_min", lambda x: x["delta_eff_min"]),
            ("max_N_O", lambda x: float(x["max_N_O"])),
        ]:
            m, sd = mean_std([getter(x) for x in per_seed])
            if not close(es[f"{key}_mean"], m, tol=1e-6):
                fail(f"{fname}: ensemble {key}_mean mismatch")
            if not close(es[f"{key}_std"], sd, tol=1e-6):
                fail(f"{fname}: ensemble {key}_std mismatch")

        def fmt_no(v):
            return "none" if v is None else f"{v:.2f}"

        summary = {
            "task_id": task_id,
            "v_drive": exp_vd,
            "S": int(round(exp_S)),
            "eta0": exp_eta0,
            "first_NO": [x["first_NO"] for x in per_seed],
            "first_NO2": [x["first_NO2"] for x in per_seed],
            "cnt_NO1": [x["cnt_NO1"] for x in per_seed],
            "cnt_NO2": [x["cnt_NO2"] for x in per_seed],
            "max_NO": [x["max_N_O"] for x in per_seed],
            "end_NO": [x["end_N_O"] for x in per_seed],
            "dEB_mean": mean_std([x["delta_E_B"] for x in per_seed])[0],
            "int_Sin_mean": mean_std([x["int_Sin"] for x in per_seed])[0],
            "int_Peta_mean": mean_std([x["int_Peta"] for x in per_seed])[0],
            "dEK_mean": mean_std([x["dEK"] for x in per_seed])[0],
            "Phi_rec_mean": mean_std([x["Phi_rec_final"] for x in per_seed])[0],
            "dPhi_max_mean": mean_std([x["dPhi_max"] for x in per_seed])[0],
            "r_full_mean": mean_std([x["r_full"] for x in per_seed])[0],
            "r_49_mean": mean_std([x["r_49"] for x in per_seed])[0],
            "r_89_mean": mean_std([x["r_89"] for x in per_seed])[0],
            "MR_late_max_mean": mean_std([x["M_R_late_max"] for x in per_seed])[0],
            "Jmax_mean": mean_std([x["J_max_overall"] for x in per_seed])[0],
            "d_min_mean": mean_std([x["delta_eff_min"] for x in per_seed])[0],
        }
        shard_summaries.append(summary)
        print(
            f"  {task_id} | {exp_vd:.3f} | {int(round(exp_S)):4d} | {exp_eta0:.6f} | "
            f"({fmt_no(per_seed[0]['first_NO'])},{fmt_no(per_seed[1]['first_NO'])}) | "
            f"({per_seed[0]['max_N_O']},{per_seed[1]['max_N_O']}) | "
            f"({per_seed[0]['end_N_O']},{per_seed[1]['end_N_O']}) | "
            f"{summary['dEB_mean']:+.5f} | {summary['int_Sin_mean']:.5f} | "
            f"{summary['int_Peta_mean']:.5f} | {summary['dEK_mean']:.5f} | "
            f"{summary['Phi_rec_mean']:.5f} | {summary['dPhi_max_mean']:.5f} | "
            f"{summary['r_49_mean']:.5f} | {summary['r_89_mean']:.5f} | "
            f"{summary['MR_late_max_mean']:.5f} | {summary['Jmax_mean']:.2f} | {summary['d_min_mean']:.5f}"
        )

    # 4. Cross-check invariants, corrected task-7 N_O history, and candidate.json
    if max(e_b_0_all) - min(e_b_0_all) > 1e-6:
        fail("initial magnetic energy E_B_0 varies across seeds")
    if max(p_eta_0_ratios) - min(p_eta_0_ratios) > 1e-4:
        fail("initial Ohmic power P_eta(0)/eta0 varies across shards")

    t7 = shard_summaries[7]
    if t7["first_NO"] != [6.0, 6.64] or t7["first_NO2"] != [9.0, 8.72] or t7["cnt_NO1"] != [25, 23] or t7["cnt_NO2"] != [1, 5]:
        fail(f"task 7 O-point timing mismatch: {t7}")

    phi_ratio_s8000 = shard_summaries[7]["Phi_rec_mean"] / shard_summaries[3]["Phi_rec_mean"]
    peta_ratio_s8000 = shard_summaries[7]["int_Peta_mean"] / shard_summaries[3]["int_Peta_mean"]
    dek_ratio_s8000 = shard_summaries[7]["dEK_mean"] / shard_summaries[3]["dEK_mean"]
    dphi_ratio_s8000 = shard_summaries[7]["dPhi_max_mean"] / shard_summaries[3]["dPhi_max_mean"]
    rfull_ratio_s8000 = shard_summaries[7]["r_full_mean"] / shard_summaries[3]["r_full_mean"]
    r49_ratio_s8000 = shard_summaries[7]["r_49_mean"] / shard_summaries[3]["r_49_mean"]
    r89_ratio_s8000 = shard_summaries[7]["r_89_mean"] / shard_summaries[3]["r_89_mean"]
    mr_ratio_s8000 = shard_summaries[7]["MR_late_max_mean"] / shard_summaries[3]["MR_late_max_mean"]

    print(f"Invariants: E_B_0={e_b_0_all[0]:.6f}, P_eta(0)/eta0={p_eta_0_ratios[0]:.4f}")
    print(
        f"S=8000 strong/weak (v_drive 0.04 vs 0.012, 2-seed mean): "
        f"Phi_rec={phi_ratio_s8000:.4f}x, r_full={rfull_ratio_s8000:.4f}x, r_49={r49_ratio_s8000:.4f}x, "
        f"r_89={r89_ratio_s8000:.4f}x, max_dPhi_dt={dphi_ratio_s8000:.4f}x, "
        f"int_Peta={peta_ratio_s8000:.4f}x, dE_K={dek_ratio_s8000:.4f}x "
        f"(legacy motional-contaminated max_M_R={mr_ratio_s8000:.4f}x, NOT used as reconnection rate)"
    )
    print(
        "Legacy 2-cell N_O (320x640, resolution/Rusanov-dependent, NOT physical onset claims): "
        "tasks 0-5 none; task 6 single O-point t=8.40, 8.24 (end_NO=0); "
        "task 7 single O-point from t=6.00 (25 samples) and t=6.64 (23 samples), "
        "second O-point ONLY at t=9.00 (1 sample) and t=8.72..9.00 (5 samples)."
    )

    # 5. Analytical upstream numerical dissipation audit
    cf_up = math.sqrt((5.0 / 3.0) * 0.1 + 1.0)
    print(f"\nNumerical dissipation audit (upstream c_f={cf_up:.6f}, nu=5.0e-4, D_rho=2.0e-4):")
    for nx_g, rus, S_g in [(320, 0.15, 4000), (320, 0.15, 8000), (320, 0.05, 4000), (320, 0.05, 8000), (320, 0.05, 16000), (640, 0.15, 4000), (640, 0.15, 8000)]:
        dx_g = 1.0 / nx_g
        eta_g = 1.0 / S_g
        d_rus = rus * 0.5 * cf_up * dx_g
        d_bz = 0.25 * d_rus
        print(f"  {nx_g:3d}x{2*nx_g:4d} rus={rus:.2f} S={S_g:5d}: d_rus={d_rus:.3e} ({d_rus/eta_g:.2f}*eta0, {d_rus/5e-4:.2f}*nu) d_bz={d_bz:.3e} ({d_bz/eta_g:.2f}*eta0)")

    # 6. Validate 4 extended Rusanov-sensitivity & S=16000 runs (seed 31710001)
    ext_specs = [
        ("ext_320_S4000_rus005.json.gz", 4000, 0.05, 0, 0),
        ("ext_320_S8000_rus005.json.gz", 8000, 0.05, 1, 1),
        ("ext_320_S8000_rus000.json.gz", 8000, 0.00, 1, 1),
        ("ext_320_S16000_rus005.json.gz", 16000, 0.05, 5, 4),
    ]
    print("\nExtended Rusanov-sensitivity and S=16000 runs (320x640, v_drive=0.04, d_i=0.006, nu=5e-4, seed=31710001):")
    for efn, exp_s, exp_r, exp_maxno, exp_endno in ext_specs:
        with gzip.open(os.path.join(DATA_DIR, efn), "rt", encoding="utf-8") as f:
            ed = json.load(f)
        ep = ed["params"]
        if not close(ep["S"], exp_s, 1e-6) or not close(ep["rusanov"], exp_r, 1e-9):
            fail(f"{efn}: param mismatch")
        if not close(ep["d_rus_up"], exp_r * 0.5 * cf_up / 320.0, 1e-6):
            fail(f"{efn}: d_rus_up mismatch")
        es0 = ed["seeds"][0]
        if not es0["converged_ok"] or es0["steps"] != 270900 or len(es0["series"]) != 114:
            fail(f"{efn}: convergence/steps/samples mismatch")
        ser = es0["series"]
        mr_late = max(float(r["M_R"]) for r in ser if float(r["t"]) >= 1.0)
        dp_max, dp_t = max_dphi_dt_late(ser)
        d_ek = float(ser[-1]["E_K"]) - float(ser[0]["E_K"])
        no_ts = [float(r["t"]) for r in ser if r["N_O"] > 0]
        t_on = no_ts[0] if no_ts else None
        if es0["max_N_O"] != exp_maxno or int(ser[-1]["N_O"]) != exp_endno:
            fail(f"{efn}: O-point count mismatch got max={es0['max_N_O']} end={ser[-1]['N_O']}")
        print(f"  {efn:30s} S={exp_s:5d} rus={exp_r:.2f} leg_t_on={fmt_no(t_on):>4s} maxNO={es0['max_N_O']} endNO={ser[-1]['N_O']} Jmax={es0['J_max_overall']:.2f} Phi={es0['Phi_rec_final']:.5f} dPhi_max={dp_max:.5f}@{dp_t:.2f} MR_late={mr_late:.5f} dEB={es0['delta_E_B']:+.5f} dEK={d_ek:.5f}")

    # 7. Verify all 6 bit-identical diagnostic reruns (solve_mhd_diag.cpp.gz): E_z(x_c, y_X), motional decomposition, persistence topology
    diag_pairs = [
        ("diag_S8000_v012_r015.json.gz", "results_3.json.gz"),
        ("diag_S4000_v04_r015.json.gz", "results_6.json.gz"),
        ("diag_S4000_v04_r005.json.gz", "ext_320_S4000_rus005.json.gz"),
        ("diag_S8000_v04_r015.json.gz", "results_7.json.gz"),
        ("diag_S8000_v04_r005.json.gz", "ext_320_S8000_rus005.json.gz"),
        ("diag_S16000_v04_r005.json.gz", "ext_320_S16000_rus005.json.gz"),
    ]
    print("\nDiagnostic reruns (bit-identical to archive, x_c=+0.0015625, dominant X-point E_z & persistence extrema):")
    diag_rates = {}
    for dfn, ref_fn in diag_pairs:
        with gzip.open(os.path.join(DATA_DIR, ref_fn), "rt", encoding="utf-8") as f:
            ref_ser = json.load(f)["seeds"][0]["series"]
        with gzip.open(os.path.join(DATA_DIR, dfn), "rt", encoding="utf-8") as f:
            dd = json.load(f)
        ser = dd["seeds"][0]["series"]
        if len(ser) != len(ref_ser) or len(ser) != 114:
            fail(f"{dfn}: length mismatch")
        for ra, rb in zip(ref_ser, ser):
            for k in ra:
                if not close(float(ra[k]), float(rb[k]), tol=1e-12):
                    fail(f"{dfn}: non-identical field {k} at t={ra['t']}: {rb[k]} != {ra[k]}")
            if abs(rb["N_O_p5e5"] - rb["N_X_p5e5"]) > 1:
                fail(f"{dfn}: persistence topology violated |N_O-N_X|>1 at t={rb['t']}")
        late = [r for r in ser if r["t"] >= 1.0]
        mr = max(late, key=lambda r: r["M_R"])
        dx = max(late, key=lambda r: r["ez_domX"])
        dp_max, dp_t = max_dphi_dt_late(ser)
        mot_pct = 100.0 * abs(mr["ez_mot_mr_max"]) / abs(mr["ez_mr_max"])
        max_px = max(r["N_X_p5e5"] for r in ser)
        max_po = max(r["N_O_p5e5"] for r in ser)
        no_ts = [r["t"] for r in ser if r["N_O"] > 0]
        diag_rates[dfn] = (dx["ez_domX"], dp_max, no_ts[0] if no_ts else None)
        print(
            f"  {dfn:30s} ez_domX={dx['ez_domX']:.5f}@t={dx['t']:.2f},y={dx['y_domX']:+.4f} "
            f"(res={dx['ez_domX_res']:+.4f},hall={dx['ez_domX_hall']:+.4f},mot={dx['ez_domX_mot']:+.4f}) "
            f"dPhi={dp_max:.5f}@{dp_t:.2f} | MR={mr['M_R']:.5f}@t={mr['t']:.2f},y={mr['y_mr_max']:+.4f} "
            f"(mot={mot_pct:.1f}%) | p5e5_max=({max_px},{max_po})"
        )

    ez_s8_sw = diag_rates["diag_S8000_v04_r015.json.gz"][0] / diag_rates["diag_S8000_v012_r015.json.gz"][0]
    dp_s8_sw = diag_rates["diag_S8000_v04_r015.json.gz"][1] / diag_rates["diag_S8000_v012_r015.json.gz"][1]
    ez_16_8 = diag_rates["diag_S16000_v04_r005.json.gz"][0] / diag_rates["diag_S8000_v04_r005.json.gz"][0]
    dp_16_8 = diag_rates["diag_S16000_v04_r005.json.gz"][1] / diag_rates["diag_S8000_v04_r005.json.gz"][1]
    ez_16_4 = diag_rates["diag_S16000_v04_r005.json.gz"][0] / diag_rates["diag_S4000_v04_r005.json.gz"][0]
    dp_16_4 = diag_rates["diag_S16000_v04_r005.json.gz"][1] / diag_rates["diag_S4000_v04_r005.json.gz"][1]
    print(f"Corrected dominant-X / dPhi ratios (seed 31710001):")
    print(f"  S=8000 v=0.04/0.012 (rus=0.15): ez_domX={ez_s8_sw:.4f}x, max_dPhi_dt={dp_s8_sw:.4f}x")
    print(f"  S=16000/S=8000 (v=0.04, rus=0.05): ez_domX={ez_16_8:.4f}x, max_dPhi_dt={dp_16_8:.4f}x")
    print(f"  S=16000/S=4000 (v=0.04, rus=0.05): ez_domX={ez_16_4:.4f}x, max_dPhi_dt={dp_16_4:.4f}x")

    # 8. Check candidate.json matches verified metrics
    with open(os.path.join(ROOT, "candidate.json"), "r", encoding="utf-8") as f:
        cand = json.load(f)
    if cand.get("problem_id") != "PC-3171" or cand.get("status") != "partially_resolved":
        fail("candidate.json problem_id/status mismatch")
    km = cand["key_metrics"]
    for label, got, exp, tol in [
        ("E_B_0", km["E_B_0"], e_b_0_all[0], 1e-5),
        ("P_eta_0_over_eta0", km["P_eta_0_over_eta0"], p_eta_0_ratios[0], 1e-3),
        ("S8000_phi_rec_ratio", km["S8000_phi_rec_ratio_strong_over_weak"], phi_ratio_s8000, 1e-3),
        ("S8000_rfull_ratio", km["S8000_rfull_ratio_strong_over_weak"], rfull_ratio_s8000, 1e-3),
        ("S8000_dPhi_max_ratio_2seed", km["S8000_dPhi_max_ratio_strong_over_weak_2seed"], dphi_ratio_s8000, 1e-3),
        ("S8000_ez_domX_ratio_s0", km["S8000_ez_domX_ratio_strong_over_weak_s0"], ez_s8_sw, 1e-3),
        ("S16k_over_S8k_ez_domX_r005_s0", km["S16k_over_S8k_ez_domX_r005_s0"], ez_16_8, 1e-3),
        ("S16k_over_S8k_dPhi_max_r005_s0", km["S16k_over_S8k_dPhi_max_r005_s0"], dp_16_8, 1e-3),
        ("S8000_int_Peta_ratio", km["S8000_int_Peta_ratio_strong_over_weak"], peta_ratio_s8000, 1e-3),
        ("S8000_dEK_ratio", km["S8000_dEK_ratio_strong_over_weak"], dek_ratio_s8000, 1e-2),
    ]:
        if not close(float(got), float(exp), tol=tol):
            fail(f"candidate.json {label}={got} != {exp}")

    # 9. Matched-inflow (v_drive=0.04, rus=0.05) illustrative sensitivity check (both sheets allowed plasmoids; NOT a claim)
    def run_ode(mb, mf, mpb=None, mpf=None, delay=0.0):
        po, pf, vc, t, tb, tf, tr, th = 0.5, 0.0, 0.0, 0.0, None, None, None, None
        while t < 80.0:
            if mpb is not None:
                if tb is None:
                    tb = t
                ab = (t - tb) >= delay
            else:
                ab = False
            mbr = (mpb if ab else mb) * (1.0 + 2.0 * vc)
            if mpf is not None and vc >= 0.025:
                if tf is None:
                    tf = t
                af = (t - tf) >= delay
            else:
                af = False
            mfl = mpf if af else mf
            po = max(0.0, po - mbr * 0.01)
            pf += mfl * 0.01
            drv = max(0.0, 1.0 - po / 0.25)
            vc = max(0.0, vc + (0.4 * drv + 1.5 * mfl * drv - 0.8 * vc) * 0.01)
            if tr is None and vc >= 0.15:
                tr = t
            if th is None and pf >= 0.5:
                th = t
            t += 0.01
        return tr, th, pf

    print("\nMatched-inflow (v_drive=0.04, rus=0.05) illustrative ODE sensitivity (both sheets; NOT a physical timing claim):")
    r4 = diag_rates["diag_S4000_v04_r005.json.gz"]
    r8 = diag_rates["diag_S8000_v04_r005.json.gz"]
    r16 = diag_rates["diag_S16000_v04_r005.json.gz"]
    for idx, label in [(0, "ez_domX"), (1, "max_dPhi_dt")]:
        tr0, th0, pf0 = run_ode(r4[idx], r4[idx])
        tr1, th1, pf1 = run_ode(r4[idx], r4[idx], r8[idx], r8[idx], r8[2])
        tr2, th2, pf2 = run_ode(r4[idx], r4[idx], r16[idx], r16[idx], r16[2])
        print(f"  {label:11s}: S4k(no-pl) t_rise={tr0:.2f},t_half_E={th0:.2f},Phi={pf0:.4f} | S8k t_rise={tr1:.2f},t_half_E={th1:.2f},Phi={pf1:.4f} | S16k t_rise={tr2:.2f},t_half_E={th2:.2f},Phi={pf2:.4f}")

    print("STATUS: PASS")


if __name__ == "__main__":
    main()
