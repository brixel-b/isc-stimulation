"""repro_v16u9_v1 (30 Dec 2026; v16u9_prereg.md part 2, commit 355118f4): reproduction check of the v16u9 reference states. scen_v29 was
re-run for networks 27 and 231 into out/scen_gk9_v29_link_repro; every array of seg_<seed>.npz must be equal (numpy.array_equal) and
every value under 'states' of r<seed>.json equal to out/scen_gk9_v29_link. Reading REPRODUCED / NOT REPRODUCED. QC fields compared too
(reported, not part of the reading). usage: python3 -I -B repro_v16u9_v1.py -> out/repro_v16u9_v1.json"""
import os, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTF = os.path.join(EX, "out", "repro_v16u9_v1.json"); assert not os.path.exists(OUTF)
A, B = (os.path.join(EX, "out", d, "v16u8") for d in ("scen_gk9_v29_link", "scen_gk9_v29_link_repro"))
def diff(a, b, path=""):
    out = []
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b: out.append(f"{path}/{k}: missing"); continue
            out += diff(a[k], b[k], f"{path}/{k}")
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b): out.append(f"{path}: length"); return out
        for i, (x, y) in enumerate(zip(a, b)): out += diff(x, y, f"{path}[{i}]")
    elif isinstance(a, float) and isinstance(b, float):
        if not (a == b or (np.isnan(a) and np.isnan(b))): out.append(f"{path}: {a} != {b}")
    elif a != b: out.append(f"{path}: {a!r} != {b!r}")
    return out
res = {}
for sd in (27, 231):
    za, zb = np.load(os.path.join(A, f"seg_{sd}.npz")), np.load(os.path.join(B, f"seg_{sd}.npz"))
    arr = {k: bool(np.array_equal(za[k], zb[k], equal_nan=za[k].dtype.kind == "f")) for k in za.files}; arr_ok = set(za.files) == set(zb.files) and all(arr.values())
    ra, rb = (json.load(open(os.path.join(d, f"r{sd}.json"), encoding="utf-8")) for d in (A, B))
    ds = diff(ra["states"], rb["states"]); dq = diff(ra.get("qc"), rb.get("qc"))
    res[str(sd)] = dict(arrays_equal=arr_ok, arrays=arr, n_state_differences=len(ds), state_differences=ds[:20], n_qc_differences=len(dq), qc_differences=dq[:20])
ok = all(v["arrays_equal"] and v["n_state_differences"] == 0 for v in res.values())
out = dict(prereg="v16u9_prereg.md part 2 (commit 355118f4)", reading="REPRODUCED" if ok else "NOT REPRODUCED", per_network=res)
json.dump(out, open(OUTF, "x", encoding="utf-8"), indent=1); print(json.dumps(out, indent=1)[:3000])
