"""CS cross-checks (descriptive, cs_prereg.md): derivative plateau ratio, derivative peak-time ratio, XS t50 and amplitude, XR and v12.
usage (repository root): python3 dfnhm/examples/field_analysis/xhole_shift/cs_crosscheck.py"""
import os, sys, json, numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cs, xr
R = xr.ROOT; O = f"{R}/out/cs"; assert not os.path.exists(f"{O}/crosscheck.csv")
P = pd.read_csv(f"{O}/pairs_main.csv")
def plateau(c):
    lt, d = np.log10(c["t"][c["ud"]]), c["d"][c["ud"]]; best = None
    for i in range(len(d)):
        for j in range(len(d) - 1, i, -1):
            seg = d[i:j + 1]
            if lt[j] - lt[i] >= 0.5 and seg.max() <= 1.1 * np.median(seg) and seg.min() >= 0.9 * np.median(seg):
                if best is None or lt[j] - lt[i] > best[0]: best = (lt[j] - lt[i], float(np.median(seg)))
                break
    return best[1] if best else np.nan
def peak(c):
    t, d = c["t"][c["ud"]], c["d"][c["ud"]]
    if len(d) < 3: return np.nan
    k = int(np.argmax(d)); return float(t[k]) if np.any(d[k + 1:] < 0.8 * d[k]) else np.nan
rows = []
for _, r in P.iterrows():
    row = xr.V[(xr.V.source == r.source) & (xr.V.obs == r.obs)].iloc[0]; C = {}
    for camp in ("pre", "post"):
        t, x = xr.load(camp, r.source, row.pre_test if camp == "pre" else row.post_test, r.obs); C[camp] = cs.prep_xy(t, x, r.Qpre if camp == "pre" else r.Qpost)
    pl = {c: plateau(C[c]) for c in C}; pk = {c: peak(C[c]) for c in C}
    rows.append(dict(source=r.source, obs=r.obs, dlogT_plateau=np.log10(pl["pre"] / pl["post"]), dlogD_peak=-np.log10(pk["post"] / pk["pre"])))
X = pd.DataFrame(rows).merge(P[["source", "obs", "usable", "dlogT", "dlogD", "dlogS"]], on=["source", "obs"])
XS = pd.read_csv(f"{R}/dfnhm/examples/out/xs/pairs_xs.csv")[["source", "obs", "class_3", "dlog_D", "dlog_s"]].rename(columns={"dlog_D": "dlogDa_xs", "dlog_s": "dlogs_xs"})
XR = pd.read_csv(f"{R}/out/xr/pairs_main.csv")[["source", "obs", "usable", "d_T", "d_D"]].rename(columns={"usable": "usable_xr", "d_T": "dlogT_xr", "d_D": "dlogD_xr"})
V = pd.read_csv(f"{R}/data/cri_paired_D_v12.csv")[["source", "obs", "usable", "dlogT_theis", "dlogD_theis"]].rename(columns={"usable": "usable_v12", "dlogT_theis": "dlogT_v12", "dlogD_theis": "dlogD_v12"})
X = X.merge(XS, on=["source", "obs"], how="left").merge(XR, on=["source", "obs"], how="left").merge(V, on=["source", "obs"], how="left")
X.to_csv(f"{O}/crosscheck.csv", index=False); U = X[X.usable]
def sp(a, b, m):
    m = m & U[a].notna() & U[b].notna(); return dict(n=int(m.sum()), rho=float(stats.spearmanr(U.loc[m, a], U.loc[m, b]).statistic) if m.sum() >= 4 else None,
                                                    median_diff=float(np.median(U.loc[m, a] - U.loc[m, b])) if m.sum() else None)
T = np.ones(len(U), bool)
J = {"plateau_T": sp("dlogT", "dlogT_plateau", T), "peak_D": sp("dlogD", "dlogD_peak", T),
     "xs_t50_D": sp("dlogD", "dlogDa_xs", (U.class_3 == "both").values), "xs_amp_T": dict(sp("dlogT", "dlogs_xs", (U.class_3 == "both").values), note="expect negative rho"),
     "xr_T": sp("dlogT", "dlogT_xr", (U.usable_xr == True).values), "xr_D": sp("dlogD", "dlogD_xr", (U.usable_xr == True).values),
     "v12_T": sp("dlogT", "dlogT_v12", (U.usable_v12 == True).values), "v12_D": sp("dlogD", "dlogD_v12", (U.usable_v12 == True).values)}
json.dump(J, open(f"{O}/crosscheck.json", "w"), indent=1); print(json.dumps(J, indent=1))
