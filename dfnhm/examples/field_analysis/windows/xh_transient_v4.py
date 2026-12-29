"""xh_transient_v4 (29 Dec 2026, wsens_prereg.md): xh_transient_v3 on out/scen_gk9_v29d (drained edge); only the input folder and output folder changed.
xh_transient_v3 (29 Dec 2026, gk9c_prereg.md): xh_transient_v2 on the rebuilt states out/scen_gk9_v28 (primary GK9o2m; also G2,
K9o2, GK9o2), with the field onset clamp applied model-side (audit pass 2 mi2): when exactly one of the two onsets is <= 20 s it is set to
20 s before the change is taken, and pairs with both onsets <= 20 s are dropped (field_analysis/onset/onset.py, IMM = 20 s).
Per pair and network: dlogT, dlogS (Theis, both epochs fitted), dlogD = dlogT - dlogS, onset dlogD_app = log10(t_on pre / t_on post).
Per pair: median over networks (kept if >= 3 networks) with min-max; per source and pooled: model and field medians over the pairs that
have both, sign agreement, Spearman rho (>= 4 pairs). Field values as v2 (out/windows/pairs.csv Theis, out/onset/pairs.csv onsets).
Also: the old GK9o (scen_gk9_v26) per-pair medians, for the size of the change. Outputs: out/xh_transient_v3/pairs_<state>.csv,
summary.json. usage (from dfnhm/examples/field_analysis/windows): python3 -I -B xh_transient_v3.py"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "xh_transient_v4")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; SRC = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p3", "inj2p4", "inj2p5", "prp1p1", "prp1p2", "prp1p3", "prp2p2"]
STATES = ["GK9o2m", "K9o2", "GK9o2", "G2"]; IMM = 20.0
W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); W = W[W.theis_pre_ok.astype(bool) & W.theis_post_ok.astype(bool)]
W = W[np.isfinite(W.logT_pre) & np.isfinite(W.logT_post) & np.isfinite(W.logS_pre) & np.isfinite(W.logS_post)]
FT = {f"{s}>{o}": dict(dT=b - a, dS=d - c) for s, o, a, b, c, d in zip(W.source, W.obs, W.logT_pre, W.logT_post, W.logS_pre, W.logS_post)}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = {f"{s}>{o}": float(d) for s, o, d in zip(O.source, O.obs, O.dlog_ton)}
def onset_change(ta, tb):
    if not (ta and tb and np.isfinite(ta) and np.isfinite(tb) and ta > 0 and tb > 0): return None
    if ta <= IMM and tb <= IMM: return None
    return float(np.log10(max(ta, IMM) / max(tb, IMM)))
def model(folder, state):
    rec = {}
    for sd in SEEDS:
        r = json.load(open(os.path.join(EX, "out", folder, "v16u8", f"r{sd}.json"), encoding="utf-8")); p0, p1 = r["states"]["pre"], r["states"][state]
        for p in p0:
            if p.split(">")[0] not in SRC: continue
            a, b = p0[p], p1.get(p, {}); v = {}
            if "logT" in a and "logT" in b: v.update(dT=b["logT"] - a["logT"], dS=b["logS"] - a["logS"]); v["dD"] = v["dT"] - v["dS"]
            oc = onset_change(a.get("ton_on"), b.get("ton_on"))
            if oc is not None: v["on"] = oc
            for k, x in v.items(): rec.setdefault((p, k), []).append(x)
    return rec
OLD = model("scen_gk9_v26", "GK9o"); S = {"definitions": __doc__.split("Outputs:")[0], "states": {}}
for state in STATES:
    M = model("scen_gk9_v29d", state); rows = []
    pairs = sorted({p for p, _ in M} | {p for p in FT if p.split(">")[0] in SRC} | {p for p in FO if p.split(">")[0] in SRC})
    for p in pairs:
        r = dict(pair=p, source=p.split(">")[0], obs=p.split(">")[1])
        for k in ("dT", "dS", "dD", "on"):
            x = M.get((p, k), []); ok = len(x) >= 3
            r.update({f"m_{k}": float(np.median(x)) if ok else np.nan, f"m_{k}_p10": float(np.percentile(x, 10)) if ok else np.nan,
                      f"m_{k}_p90": float(np.percentile(x, 90)) if ok else np.nan, f"m_{k}_lo": float(np.min(x)) if ok else np.nan,
                      f"m_{k}_hi": float(np.max(x)) if ok else np.nan, f"m_{k}_n": len(x)})
            xo = OLD.get((p, k), []); r[f"old_{k}"] = float(np.median(xo)) if len(xo) >= 3 else np.nan
        f = FT.get(p); r["f_dT"], r["f_dS"] = (f["dT"], f["dS"]) if f else (np.nan, np.nan); r["f_dD"] = r["f_dT"] - r["f_dS"]; r["f_on"] = FO.get(p, np.nan)
        rows.append(r)
    T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, f"pairs_{state}.csv"), index=False, encoding="utf-8"); S["states"][state] = {}
    for src in SRC + ["all"]:
        U = T if src == "all" else T[T.source == src]; d = S["states"][state][src] = {}
        for k in ("dT", "dS", "dD", "on"):
            V = U[np.isfinite(U[f"m_{k}"]) & np.isfinite(U[f"f_{k}"])]
            d[k] = dict(n=int(len(V)), n_field=int(np.isfinite(U[f"f_{k}"]).sum()), n_model=int(np.isfinite(U[f"m_{k}"]).sum()),
                        model_median=float(V[f"m_{k}"].median()) if len(V) else None, field_median=float(V[f"f_{k}"].median()) if len(V) else None,
                        sign_agree=int((np.sign(V[f"m_{k}"]) == np.sign(V[f"f_{k}"])).sum()), rho=float(spearmanr(V[f"m_{k}"], V[f"f_{k}"]).correlation) if len(V) >= 4 else None,
                        old_GK9o_median=float(V[f"old_{k}"].median()) if np.isfinite(V[f"old_{k}"]).any() else None)
json.dump(S, open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1)
for state in STATES:
    print(state, {k: {m: (round(v, 3) if isinstance(v, float) else v) for m, v in d.items()} for k, d in S["states"][state]["all"].items()})
