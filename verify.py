#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-013786 partial result."""
import copy
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "data"

# Model constants matching data/solve.cpp.gz (streams)
PC_NO = 13786
L_PC = 0.05
D_PC = 0.0002
K_NODES = 32
W_MIN = 1e-5
W_MAX = 1e-3
EXPECTED_SHARDS = (0, 1, 2, 3)
EXPECTED_REPS = 1024
EXPECTED_KEYS = ("seed", "streams", "pristine", "bound", "stripped", "stream_avg", "ambient")


def fail(msg: str) -> None:
    raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def load_manifest():
    p = DATA_DIR / "manifest.json"
    if not p.is_file():
        fail("missing data/manifest.json")
    manifest = json.loads(p.read_text(encoding="utf-8"))
    if manifest.get("schema") != "pc-data-manifest-v1" or manifest.get("problem_id") != "PC-013786":
        fail("invalid manifest header")
    if not isinstance(manifest.get("artifacts"), dict) or len(manifest["artifacts"]) != 6:
        fail("manifest must list exactly 6 artifacts")
    return manifest


def verify_manifest_and_load(manifest):
    raw_by_name = {}
    for name, meta in sorted(manifest["artifacts"].items()):
        p = DATA_DIR / name
        if not p.is_file():
            fail(f"missing artifact {name}")
        blob = p.read_bytes()
        digest = hashlib.sha256(blob).hexdigest()
        if len(blob) != meta.get("bytes"):
            fail(f"byte length mismatch for {name}: {len(blob)} != {meta.get('bytes')}")
        if digest != meta.get("sha256"):
            fail(f"sha256 mismatch for {name}")
        raw_by_name[name] = gzip.decompress(blob)
    return raw_by_name


def verify_exact_rational_identities() -> dict:
    # f_p ~ U(1/10, 9/20), f_b ~ U(1/20, 2/5), f_d = 1 - f_p - f_b
    fp_lo, fp_hi = Fraction(1, 10), Fraction(9, 20)
    fb_lo, fb_hi = Fraction(1, 20), Fraction(2, 5)
    delta = fp_hi - fp_lo
    assert fb_hi - fb_lo == delta
    e_fp = (fp_lo + fp_hi) / 2
    e_fb = (fb_lo + fb_hi) / 2
    e_fd = 1 - e_fp - e_fb
    var_fp = delta * delta / 12
    var_fb = delta * delta / 12
    var_fd = var_fp + var_fb
    cov_fp_fd = -var_fp
    e_fd2 = e_fd * e_fd + var_fd
    e_famb = e_fp + e_fd
    assert e_fp == Fraction(11, 40)
    assert e_fb == Fraction(9, 40)
    assert e_fd == Fraction(1, 2)
    assert var_fp == Fraction(49, 4800)
    assert var_fd == Fraction(49, 2400)
    assert cov_fp_fd == -Fraction(49, 4800)
    assert e_fd2 == Fraction(649, 2400)
    assert e_famb == Fraction(31, 40)
    return {
        "E_fp": str(e_fp),
        "E_fb": str(e_fb),
        "E_fd": str(e_fd),
        "E_famb": str(e_famb),
        "Var_fp": str(var_fp),
        "Var_fd": str(var_fd),
        "E_fd2": str(e_fd2),
        "Cov_fp_fd": str(cov_fp_fd),
    }


def simpson_avg(f, a: float, b: float, m: int) -> float:
    if m % 2 != 0:
        raise ValueError("m must be even")
    h = (b - a) / m
    s = f(a) + f(b)
    for i in range(1, m):
        s += (4.0 if i % 2 else 2.0) * f(a + i * h)
    return s * h / (3.0 * (b - a))


def compute_exact_moments(m_quad: int = 800) -> dict:
    lnr = math.log(W_MAX / W_MIN)
    e_inv_w = (1.0 / W_MIN - 1.0 / W_MAX) / lnr
    e_w = (W_MAX - W_MIN) / lnr
    diag = (L_PC / (2.0 * math.sqrt(math.pi))) * e_inv_w

    total = K_NODES * diag
    lo_u, hi_u = math.log(W_MIN), math.log(W_MAX)
    for lag in range(1, K_NODES):
        dt = lag / K_NODES
        val = simpson_avg(
            lambda u, dt=dt: (L_PC / (2.0 * D_PC * dt)) * math.erf(D_PC * dt / (2.0 * math.exp(u))),
            lo_u,
            hi_u,
            m_quad,
        )
        total += 2.0 * (K_NODES - lag) * val

    e_y2 = total / (K_NODES * K_NODES)
    diag_share = (diag / K_NODES) / e_y2
    offdiag_share = 1.0 - diag_share
    var_y = e_y2 - 1.0
    dx = D_PC / K_NODES
    trunc_arg = L_PC / (2.0 * math.sqrt(2.0) * W_MAX)
    trunc_defect = math.erfc(trunc_arg)
    p_cross = (0.5 * D_PC + 2.0 * e_w) / L_PC
    return {
        "E_inv_w": e_inv_w,
        "E_w": e_w,
        "diag": diag,
        "diag_over_K": diag / K_NODES,
        "E_Y2": e_y2,
        "Var_Y1": var_y,
        "diag_share": diag_share,
        "offdiag_share": offdiag_share,
        "dx_pc": dx,
        "dx_over_wmin": dx / W_MIN,
        "trunc_arg": trunc_arg,
        "trunc_defect": trunc_defect,
        "p_cross": p_cross,
    }


def quantile(vals, p):
    s = sorted(vals)
    return s[int((len(s) - 1) * p)]


def validate_shard_data(shard_obj, expected_shard):
    if not isinstance(shard_obj, dict):
        fail(f"shard {expected_shard}: root is not a JSON object")
    if shard_obj.get("pc") != PC_NO:
        fail(f"shard {expected_shard}: bad pc={shard_obj.get('pc')}")
    if shard_obj.get("shard") != expected_shard:
        fail(f"shard {expected_shard}: bad shard={shard_obj.get('shard')}")
    if shard_obj.get("target") != EXPECTED_REPS:
        fail(f"shard {expected_shard}: bad target={shard_obj.get('target')}")
    reps = shard_obj.get("replicas")
    if not isinstance(reps, list) or len(reps) != EXPECTED_REPS:
        fail(f"shard {expected_shard}: expected {EXPECTED_REPS} replicas")

    expected_n = 32 << expected_shard
    seen_seeds = set()
    max_part = 0.0
    max_amb = 0.0
    max_amb_rel = 0.0
    y_vals = []
    amb_vals = []
    prist_share_vals = []
    near_zero = 0

    for i, r in enumerate(reps):
        if not isinstance(r, dict):
            fail(f"shard {expected_shard} row {i}: not an object")
        for k in EXPECTED_KEYS:
            if k not in r:
                fail(f"shard {expected_shard} row {i}: missing key {k}")
        seed = r["seed"]
        if not isinstance(seed, int) or isinstance(seed, bool):
            fail(f"shard {expected_shard} row {i}: non-integer seed")
        exp_seed = PC_NO * 1000000000 + expected_shard * 1000000 + i
        if seed != exp_seed or seed in seen_seeds:
            fail(f"shard {expected_shard} row {i}: bad or duplicate seed {seed}")
        seen_seeds.add(seed)

        if r["streams"] != expected_n:
            fail(f"shard {expected_shard} row {i}: streams={r['streams']} != {expected_n}")

        p = float(r["pristine"])
        b = float(r["bound"])
        d = float(r["stripped"])
        s = float(r["stream_avg"])
        a = float(r["ambient"])
        for name, val in (("pristine", p), ("bound", b), ("stripped", d), ("stream_avg", s), ("ambient", a)):
            if not math.isfinite(val):
                fail(f"shard {expected_shard} row {i}: non-finite {name}")

        if not (0.10 - 1e-9 <= p <= 0.45 + 1e-9):
            fail(f"shard {expected_shard} row {i}: pristine out of bounds ({p})")
        if not (0.05 - 1e-9 <= b <= 0.40 + 1e-9):
            fail(f"shard {expected_shard} row {i}: bound out of bounds ({b})")
        if not (0.15 - 1e-9 <= d <= 0.85 + 1e-9):
            fail(f"shard {expected_shard} row {i}: stripped out of bounds ({d})")
        if s < -1e-12:
            fail(f"shard {expected_shard} row {i}: negative stream_avg ({s})")
        if a < p - 1e-5:
            fail(f"shard {expected_shard} row {i}: ambient < pristine ({a} < {p})")

        part_err = abs((p + b + d) - 1.0)
        if part_err > 2e-6:
            fail(f"shard {expected_shard} row {i}: partition error {part_err}")
        max_part = max(max_part, part_err)

        amb_err = abs(a - (p + s))
        amb_rel = amb_err / max(1.0, a)
        if amb_rel > 2e-5:
            fail(f"shard {expected_shard} row {i}: ambient consistency error {amb_rel}")
        max_amb = max(max_amb, amb_err)
        max_amb_rel = max(max_amb_rel, amb_rel)

        y = s / d
        y_vals.append(y)
        amb_vals.append(a)
        prist_share_vals.append(p / a)
        if y < 1e-6:
            near_zero += 1

    return {
        "shard": expected_shard,
        "streams": expected_n,
        "rows": len(reps),
        "max_part_err": max_part,
        "max_amb_err": max_amb,
        "max_amb_rel": max_amb_rel,
        "Y_mean": statistics.mean(y_vals),
        "Y_median": statistics.median(y_vals),
        "Y_var": statistics.variance(y_vals),
        "Y_max": max(y_vals),
        "near_zero": near_zero,
        "amb_mean": statistics.mean(amb_vals),
        "amb_q25": quantile(amb_vals, 0.25),
        "amb_median": statistics.median(amb_vals),
        "amb_q75": quantile(amb_vals, 0.75),
        "amb_max": max(amb_vals),
        "pristine_share_median": statistics.median(prist_share_vals),
    }


def run_tamper_tests(sample_shard, manifest):
    cases = []

    def expect_fail(name, fn):
        cases.append((name, fn))

    def bad_pc():
        o = copy.deepcopy(sample_shard)
        o["pc"] = 99999
        validate_shard_data(o, 0)

    def bad_shard():
        o = copy.deepcopy(sample_shard)
        o["shard"] = 2
        validate_shard_data(o, 0)

    def missing_row():
        o = copy.deepcopy(sample_shard)
        o["replicas"].pop()
        validate_shard_data(o, 0)

    def bad_seed():
        o = copy.deepcopy(sample_shard)
        o["replicas"][0]["seed"] += 1
        validate_shard_data(o, 0)

    def bad_streams():
        o = copy.deepcopy(sample_shard)
        o["replicas"][0]["streams"] = 64
        validate_shard_data(o, 0)

    def missing_key():
        o = copy.deepcopy(sample_shard)
        del o["replicas"][0]["ambient"]
        validate_shard_data(o, 0)

    def non_finite():
        o = copy.deepcopy(sample_shard)
        o["replicas"][0]["stream_avg"] = float("nan")
        validate_shard_data(o, 0)

    def pristine_oob():
        o = copy.deepcopy(sample_shard)
        o["replicas"][0]["pristine"] = 0.01
        validate_shard_data(o, 0)

    def negative_stream():
        o = copy.deepcopy(sample_shard)
        o["replicas"][0]["stream_avg"] = -0.01
        validate_shard_data(o, 0)

    def bad_partition():
        o = copy.deepcopy(sample_shard)
        o["replicas"][0]["stripped"] += 0.01
        validate_shard_data(o, 0)

    def bad_ambient():
        o = copy.deepcopy(sample_shard)
        o["replicas"][0]["ambient"] += 0.01
        validate_shard_data(o, 0)

    def bad_manifest_sha():
        m = copy.deepcopy(manifest)
        m["artifacts"]["problem.json.gz"]["sha256"] = "0" * 64
        verify_manifest_and_load(m)

    expect_fail("bad_pc", bad_pc)
    expect_fail("bad_shard", bad_shard)
    expect_fail("missing_row", missing_row)
    expect_fail("bad_seed", bad_seed)
    expect_fail("bad_streams", bad_streams)
    expect_fail("missing_key", missing_key)
    expect_fail("non_finite", non_finite)
    expect_fail("pristine_oob", pristine_oob)
    expect_fail("negative_stream", negative_stream)
    expect_fail("bad_partition", bad_partition)
    expect_fail("bad_ambient", bad_ambient)
    expect_fail("bad_manifest_sha", bad_manifest_sha)

    rejected = 0
    for name, fn in cases:
        try:
            fn()
        except RuntimeError:
            rejected += 1
        else:
            fail(f"tamper test '{name}' was NOT rejected")
    return rejected, len(cases)


def main() -> int:
    manifest = load_manifest()
    raw = verify_manifest_and_load(manifest)
    prob = json.loads(raw["problem.json.gz"].decode("utf-8"))
    if prob.get("id") != "PC-013786":
        fail("problem.json id mismatch")

    rat = verify_exact_rational_identities()
    mom_200 = compute_exact_moments(200)
    mom = compute_exact_moments(800)
    quad_diff = abs(mom["E_Y2"] - mom_200["E_Y2"])
    if quad_diff > 1e-6:
        fail(f"quadrature convergence failed: {quad_diff}")

    summaries = []
    shard0_obj = None
    total_rows = 0
    for sh in EXPECTED_SHARDS:
        obj = json.loads(raw[f"results_{sh}.json.gz"].decode("utf-8"))
        if sh == 0:
            shard0_obj = obj
        s = validate_shard_data(obj, sh)
        theo_var = mom["Var_Y1"] / s["streams"]
        z_mean = (s["Y_mean"] - 1.0) / math.sqrt(theo_var / s["rows"])
        if abs(z_mean) > 4.0:
            fail(f"shard {sh}: mean z-score too large ({z_mean})")
        s["theo_var_Y"] = theo_var
        s["z_Y_mean"] = z_mean
        summaries.append(s)
        total_rows += s["rows"]

    rejected, total_tamper = run_tamper_tests(shard0_obj, manifest)

    print("PC-013786 VERIFICATION PASSED")
    print(f"manifest_artifacts: {len(manifest['artifacts'])}/6 verified (SHA-256 + bytes)")
    print(f"exact_rationals: E[f_p]={rat['E_fp']} E[f_b]={rat['E_fb']} E[f_d]={rat['E_fd']} E[f_amb]={rat['E_famb']} Var[f_p]={rat['Var_fp']} Var[f_d]={rat['Var_fd']} E[f_d^2]={rat['E_fd2']}")
    print(
        f"exact_moments: E[Y^2]={mom['E_Y2']:.8f} Var[Y1]={mom['Var_Y1']:.8f} "
        f"quad_diff={quad_diff:.3e} diag_over_K={mom['diag_over_K']:.6f} "
        f"offdiag_share={mom['offdiag_share']:.6f} dx_over_wmin={mom['dx_over_wmin']:.6f} "
        f"erfc_arg={mom['trunc_arg']:.6f} p_cross={mom['p_cross']:.6f}"
    )
    print(f"records_verified: {total_rows} (0 schema errors, 0 bound violations)")
    for s in summaries:
        print(
            f"  shard={s['shard']} n={s['streams']:3d} rows={s['rows']} "
            f"Y_mean={s['Y_mean']:.4f} (z={s['z_Y_mean']:+.2f}) Y_med={s['Y_median']:.4f} "
            f"Y_var={s['Y_var']:.4f}/{s['theo_var_Y']:.4f} near_zero={s['near_zero']}/{s['rows']} "
            f"amb_mean={s['amb_mean']:.4f} amb_med={s['amb_median']:.4f} "
            f"amb_iqr=[{s['amb_q25']:.4f},{s['amb_q75']:.4f}] amb_max={s['amb_max']:.4f} "
            f"prist_share_med={s['pristine_share_median']:.4f} "
            f"max_part={s['max_part_err']:.1e} max_amb_rel={s['max_amb_rel']:.2e}"
        )
    print(f"tamper_tests_rejected: {rejected}/{total_tamper}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
