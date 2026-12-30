"""xh_fieldmodel_v16u9_v1 (30 Dec 2026; v16u9_prereg.md part 4d, commit 355118f4; descriptive): field-model comparison of the
intermediate-arrival measures per pair (windowed log T, log S, flow dimension n) and of the onset, pre' and GK9o2m, 9-network medians,
for v16u8 (out/scen_gk9_v28) and v16u9 (out/scen_gk9_v29_link). Field values from out/windows/pairs.csv (logT/logS of the registered
windows; Barker n from grf_<camp>_n; onset ton_<camp>), only where the field fit is usable (usable_<camp> and theis_<camp>_ok for
log T/log S, grf_<camp>_ok for n). Model medians over networks with a value (at least 5 networks, as fig_onset_distance_v1).
Per measure and state: median |model - field| over pairs, correlation (Spearman) and the number of pairs; reported for both versions.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B xh_fieldmodel_v16u9_v1.py -> out/xh_fieldmodel_v16u9_v1/*"""
import os, json, hashlib, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
OUT = os.path.join(EX, "out", "xh_fieldmodel_v16u9_v1"); os.makedirs(OUT, exist_ok=True); F_P, F_S = os.path.join(OUT, "pairs.csv"), os.path.join(OUT, "summary.json")
for f in (F_P, F_S): assert not os.path.exists(f), f
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; NMIN = 5
VER = dict(v16u8="scen_gk9_v28", v16u9="scen_gk9_v29_link"); STATES = dict(pre="pre", GK9o2m="post")
FP = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8")
R = {v: {sd: json.load(open(os.path.join(EX, "out", d, "v16u8", f"r{sd}.json"), encoding="utf-8"))["states"] for sd in SEEDS} for v, d in VER.items()}
rows = []
for r in FP.itertuples():
    key = f"{r.source}>{r.obs}"
    for st, camp in STATES.items():
        g = lambda c: getattr(r, f"{c}")
        ok = lambda c: g(c) is True or g(c) == True   # flags are True / False / NaN (NaN is truthy): only True counts
        fld = dict(logT=g(f"logT_{camp}") if (ok(f"usable_{camp}") and ok(f"theis_{camp}_ok")) else np.nan,
                   logS=g(f"logS_{camp}") if (ok(f"usable_{camp}") and ok(f"theis_{camp}_ok")) else np.nan,
                   n=g(f"grf_{camp}_n") if ok(f"grf_{camp}_ok") else np.nan,
                   logton=np.log10(g(f"ton_{camp}")) if (np.isfinite(g(f"ton_{camp}")) and g(f"ton_{camp}") > 0) else np.nan)
        rec = dict(source=r.source, obs=r.obs, state=st, **{f"field_{k}": float(v) if v is not None else np.nan for k, v in fld.items()})
        for v in VER:
            vals = {k: [] for k in ("logT", "logS", "n", "logton")}
            for sd in SEEDS:
                x = R[v][sd][st].get(key, {})
                for k in ("logT", "logS", "n"):
                    if x.get(k) is not None and np.isfinite(x[k]): vals[k].append(x[k])
                t = x.get("ton_on")
                if x.get("resp") and t is not None and np.isfinite(t) and t > 0: vals["logton"].append(np.log10(t))
            for k, a in vals.items(): rec[f"{v}_{k}"] = float(np.median(a)) if len(a) >= NMIN else np.nan; rec[f"{v}_{k}_n"] = len(a)
        rows.append(rec)
P = pd.DataFrame(rows); P.to_csv(F_P, index=False, encoding="utf-8")
S = dict(prereg="v16u9_prereg.md part 4d (commit 355118f4)", n_min_networks=NMIN, results={})
for st in STATES:
    for k in ("logT", "logS", "n", "logton"):
        U = P[P.state == st]; out = {}
        for v in VER:
            m = U[f"{v}_{k}"].notna() & U[f"field_{k}"].notna(); d = (U.loc[m, f"{v}_{k}"] - U.loc[m, f"field_{k}"])
            rho = spearmanr(U.loc[m, f"{v}_{k}"], U.loc[m, f"field_{k}"])[0] if m.sum() >= 5 else np.nan
            out[v] = dict(n_pairs=int(m.sum()), median_abs_misfit=float(d.abs().median()) if m.any() else None, median_bias=float(d.median()) if m.any() else None, spearman=float(rho))
        S["results"][f"{st}|{k}"] = out
S["inputs"] = {p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ["out/windows/pairs.csv"] + [f"out/{d}/v16u8/r{sd}.json" for d in VER.values() for sd in SEEDS]}
json.dump(S, open(F_S, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S["results"], indent=1, default=float))
