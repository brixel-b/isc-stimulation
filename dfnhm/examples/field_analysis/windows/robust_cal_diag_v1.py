"""robust_cal_diag_v1.py (2 Jan 2027, DIAGNOSTIC, descriptive): why robust_cal_v1 is invalid.
(1) For each network, which arrays / record keys of C0 differ from out/scen_gk9_v29_link and by how much (max relative difference).
(2) Whether C2 (+3.0/H40/1) differs from C0 (+3.0/H20/1) at all: same test, C2 against C0.
Reads JSON and npz (allow_pickle=False) only. usage (from dfnhm/examples/field_analysis/windows): python3 -I -B robust_cal_diag_v1.py"""
import json
from pathlib import Path
import numpy as np
EX = Path(__file__).resolve().parents[2]; OUT = EX / "out"; R = OUT / "robust_cal_v1"
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]


def flat(d, p=""):
    if isinstance(d, dict):
        for k, v in d.items(): yield from flat(v, f"{p}.{k}" if p else str(k))
    elif isinstance(d, list):
        for i, v in enumerate(d): yield from flat(v, f"{p}[{i}]")
    else: yield p, d


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape: return np.inf
    m = np.isfinite(a) & np.isfinite(b); d = np.abs(a - b)[m] / np.maximum(np.maximum(np.abs(a), np.abs(b))[m], 1e-300)
    nanmis = int(np.sum(np.isfinite(a) != np.isfinite(b)))
    return (float(d.max()) if d.size else 0.0) if nanmis == 0 else np.inf


def compare(A, B, sd):
    za, zb = np.load(A / f"seg_{sd}.npz", allow_pickle=False), np.load(B / f"seg_{sd}.npz", allow_pickle=False)
    arr = {}
    for k in sorted(set(za.files) | set(zb.files)):
        if k not in za.files or k not in zb.files: arr[k] = "missing"; continue
        x, y = za[k], zb[k]
        if x.dtype.kind in "fc": r = rel(x, y)
        else: r = 0.0 if np.array_equal(x, y) else ("differs" if x.shape == y.shape else f"shape {x.shape} vs {y.shape}")
        if r != 0.0: arr[k] = r if isinstance(r, str) else float(r)
    ra, rb = (dict(flat({k: v for k, v in json.loads((d / f"r{sd}.json").read_text(encoding="utf-8")).items() if k not in ("cal", "qc")})) for d in (A, B))
    rec = {}
    for k in sorted(set(ra) | set(rb)):
        a, b = ra.get(k, "MISSING"), rb.get(k, "MISSING")
        if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and not isinstance(b, bool):
            r = rel(a, b)
            if r > 0: rec[k] = r
        elif a != b: rec[k] = f"{a!r} -> {b!r}"[:120]
    return arr, rec


res = {}
for lab, A, B in (("C0_vs_v29", OUT / "scen_gk9_v29_link" / "v16u8", R / "s+3.0_H20_L1" / "v16u8"),
                  ("C2_vs_C0", R / "s+3.0_H20_L1" / "v16u8", R / "s+3.0_H40_L1" / "v16u8"),
                  ("C1_vs_C0", R / "s+3.0_H20_L1" / "v16u8", R / "s+3.5_H20_L1" / "v16u8")):
    res[lab] = {}
    for sd in SEEDS:
        arr, rec = compare(A, B, sd)
        num = [v for v in list(arr.values()) + list(rec.values()) if isinstance(v, float)]
        res[lab][sd] = dict(n_arrays_diff=len(arr), n_record_diff=len(rec), max_rel=(max(num) if num else 0.0),
                            arrays=dict(sorted(arr.items(), key=lambda kv: -kv[1] if isinstance(kv[1], float) else 0)[:6]),
                            record_nonnum=[f"{k}: {v}" for k, v in rec.items() if isinstance(v, str)][:6],
                            record_top=dict(sorted(((k, v) for k, v in rec.items() if isinstance(v, float)), key=lambda kv: -kv[1])[:6]))
print(json.dumps(res, indent=1, default=str))
cal = json.loads((R / "calibrations.json").read_text(encoding="utf-8")); print("calibrations.json:", json.dumps(cal)[:800])
for t in ("s+3.0_H20_L1", "s+3.0_H40_L1", "s+3.5_H20_L1"):
    r = json.loads((R / t / "v16u8" / "r27.json").read_text(encoding="utf-8")); print(t, "record cal:", json.dumps(r.get("cal"))[:300])
