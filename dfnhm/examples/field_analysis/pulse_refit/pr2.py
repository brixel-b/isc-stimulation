"""PR-2: compliance-aware refit of all pulse tests (pre-registration pr2_prereg.md, tag pr2-prereg-20261216).
usage (from dfnhm/examples): python3 field_analysis/pulse_refit/pr2.py "<PRE dir>/2 preHS_pt" "<POST dir>/postHS_pt"
-> out/pr2/tests.csv, out/pr2/intervals.csv, out/pr2/result.json (never overwritten)"""
import os, sys, re, glob, json, openpyxl, numpy as np, pandas as pd
from scipy.special import j0, j1, y0, y1
from scipy.optimize import minimize_scalar
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); PRE, POST = sys.argv[1], sys.argv[2]; DA = os.path.join(EX, "..", "..", "data")
OUT = os.path.join(EX, "out", "pr2"); os.makedirs(OUT, exist_ok=True)
for f in ("tests.csv", "intervals.csv", "result.json"): assert not os.path.exists(os.path.join(OUT, f)), f
RHO_G = 1000 * 9.81
ALPHAS = 10.0 ** np.arange(-10, -0.99, 0.5); LB = np.linspace(-7, 5, 1201); lnu = np.linspace(np.log(1e-12), np.log(1e4), 60001); u = np.exp(lnu)
def Fcol(a):
    f = (u * j0(u) - 2 * a * j1(u)) ** 2 + (u * y0(u) - 2 * a * y1(u)) ** 2; out = np.empty(len(LB))
    for i in range(0, len(LB), 50):
        b = 10 ** LB[i:i + 50]; out[i:i + 50] = 8 * a / np.pi ** 2 * np.trapezoid(np.exp(-np.outer(b, u ** 2) / a) / f, lnu, axis=1)
    return np.clip(out, 0, 1)
TAB = {a: Fcol(a) for a in ALPHAS}; assert abs(np.interp(0.0, LB, TAB[ALPHAS[14]]) - 0.5729) < 2e-3
def model(a, t, tau): return np.interp(np.log10(t / tau), LB, TAB[a], left=1.0, right=0.0)
def fit(t, y):
    m = (t > 0) & np.isfinite(y); t, y = t[m], y[m]; k = np.argmax(y < 0.02) if (y < 0.02).any() else len(y); t, y = t[:k], y[:k]
    if len(t) < 3: return None
    best = None
    for a in ALPHAS:
        r = minimize_scalar(lambda lt: np.sum((y - model(a, t, 10 ** lt)) ** 2), bounds=(np.log10(t.min()) - 4, np.log10(t.max()) + 4), method="bounded", options=dict(xatol=1e-4))
        if best is None or r.fun < best[2]: best = (a, 10 ** r.x, r.fun)
    a, tau, sse = best; return dict(alpha=a, tau=tau, r2=1 - sse / np.sum((y - y.mean()) ** 2) if np.var(y) > 0 else np.nan, n=len(t), y0=float(y[0]), y_last=float(y[-1]))
# ---- records (dimensional dp, kPa), same files as PR
REC = {}
for f in sorted(glob.glob(f"{PRE}/preHs_*_raw.txt")):
    m = re.match(r"preHs_(\w+?)_(\d+)_raw\.txt", os.path.basename(f)); d = np.loadtxt(f); REC[("pre", m.group(1), m.group(2))] = (d[:, 0], d[:, 1], os.path.basename(f))
for f in sorted(glob.glob(f"{PRE}/pt_*_*.txt")):
    m = re.match(r"pt_((?:inj\dp\d)|prp3p1)_(\d+)\.txt$", os.path.basename(f))
    if not m: continue
    d = np.loadtxt(f, delimiter="," if "," in open(f).readline() else None)
    if d.shape[1] >= 3: REC[("pre", m.group(1), m.group(2))] = (d[:, 0], d[:, 1], os.path.basename(f))
    else:
        t, p = d[:, 0], d[:, 1]; bl = np.median(p[t >= t.min() + 0.95 * (t.max() - t.min())]); REC[("pre", m.group(1), m.group(2))] = (t - t[0], p - bl, os.path.basename(f))
for f in sorted(glob.glob(f"{POST}/_dp input/*/pt_*.txt")):
    m = re.match(r"pt_(\w+?)_([a-z])\.txt$", os.path.basename(f))
    if m: d = np.loadtxt(f); REC[("post", m.group(1), m.group(2))] = (d[:, 0], d[:, 1], os.path.basename(f))
# drop byte-identical duplicate as PR (preHs_prp1p2_3_raw = _2)
REC.pop(("pre", "prp1p2", "3"), None)
# ---- metadata
META = {}
ws = openpyxl.load_workbook(f"{PRE}/pt_parameters_rev2.xlsx", read_only=True, data_only=True)["preHS_pt"]
for r in ws.iter_rows(values_only=True):
    m = re.match(r"pt_(\w+?)_(\d+)$", str(r[0] or ""))
    if m and isinstance(r[2], (int, float)) and isinstance(r[9], (int, float)): META[("pre", m.group(1), m.group(2))] = dict(dV=float(r[2]), dp=float(r[9]), meta_src=r[0])
S = pd.read_csv(f"{POST}/posths_pt_summary.txt", sep="\t")
INV = pd.read_csv("/mnt/user-data/uploads/9ef2f4e9-ISC_hydraulic_tests_post_stimulation.csv"); INV = INV[INV.test_class == "PT"].copy()
INV["key"] = INV.interval.str.replace(".", "", regex=False).str.lower(); INV["dt"] = pd.to_datetime(INV.date + " " + INV.time.fillna("00:00"))
match = []
for r in S.itertuples():
    c = INV[(abs(INV.P_ini_kPa - r.p_ini) <= 1) & (abs(INV.P_max_kPa - r.p_max) <= 1)]
    match.append(c.index[0] if len(c) == 1 else None)
S["inv_idx"] = match
realign = []
for k, g in INV.sort_values("dt").groupby("key"):
    letters = sorted(x[2] for x in REC if x[0] == "post" and x[1] == k)
    if len(letters) == len(g):
        for lt, (ii, row) in zip(letters, g.iterrows()):
            s = S[S.inv_idx == ii]
            if len(s) == 1: META[("post", k, lt)] = dict(dV=float(s.shut_in_v.iloc[0]), dp=float(s.dp.iloc[0]), meta_src=f"{row.test_id} (summary row '{s.test.iloc[0]}')")
            realign.append(dict(interval=k, letter=lt, test_id=row.test_id, summary_row=s.test.iloc[0] if len(s) == 1 else None))
    else: realign.append(dict(interval=k, letter=None, test_id=f"{len(g)} inventory tests vs {len(letters)} records", summary_row=None))
# ---- fits
rows = []
for key, (t, dp, fn) in sorted(REC.items()):
    camp, k, n = key; d = dict(campaign=camp, interval=k, test=n, file=fn); md = META.get(key)
    if md is None: d["UNMAPPED"] = True; rows.append(d); continue
    d.update(dV=md["dV"], dp0=md["dp"], meta=md["meta_src"]); d["first_dp"] = float(dp[t > 0][0]) if (t > 0).any() else np.nan
    d["META_MISMATCH"] = bool(d["first_dp"] > 1.3 * md["dp"]); C = md["dV"] / (md["dp"] * 1e3); d["C"] = C
    f = fit(t, dp / md["dp"])
    if f: d.update(f); d["T"] = C * RHO_G / (np.pi * f["tau"]); d["POOR"] = f["r2"] < 0.95; d["INCOMPLETE"] = f["y_last"] > 0.1
    rows.append(d)
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, "tests.csv"), index=False)
G = T[T["T"].notna() & (T.META_MISMATCH != True)] if "T" in T else T.iloc[:0]
DK = pd.read_csv(f"{DA}/aperture_all_intervals.csv", index_col=0); PR = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0)
I = []
for k in sorted(set(T.interval)):
    a, b = G[(G.interval == k) & (G.campaign == "pre")], G[(G.interval == k) & (G.campaign == "post")]
    d = dict(interval=k, n_pre=len(a), n_post=len(b), pre_logT=float(np.log10(a["T"]).median()) if len(a) else np.nan, post_logT=float(np.log10(b["T"]).median()) if len(b) else np.nan,
             pre_logC=float(np.log10(a.C).median()) if len(a) else np.nan, post_logC=float(np.log10(b.C).median()) if len(b) else np.nan)
    d["dlogT_C"] = d["post_logT"] - d["pre_logT"]; d["dlogC"] = d["post_logC"] - d["pre_logC"]
    d["dlogk_original"] = float(DK.loc[k, "dlogk"]) if k in DK.index else np.nan; d["dlogT_equalC"] = float(PR.loc[k, "dlogT_refit"]) if k in PR.index else np.nan
    d["stimulated"] = bool(DK.loc[k, "stimulated"]) if k in DK.index else None; I.append(d)
I = pd.DataFrame(I); I.to_csv(os.path.join(OUT, "intervals.csv"), index=False)
def rho(a, b):
    m = np.isfinite(a) & np.isfinite(b); return (float(spearmanr(a[m], b[m]).statistic), int(m.sum())) if m.sum() > 2 else (None, int(m.sum()))
R = json.load(open(os.path.join(EX, "out", "dk_connectivity", "result.json"))); TB = pd.DataFrame(R["table"]).set_index("interval")
J = I.set_index("interval").join(TB[["Dmin", "C2"]]); U = J[J.stimulated == False]; Sx = J[J.stimulated == True].join(DK.logk0)
res = dict(n_records=len(REC), n_with_metadata=int(T.get("dp0", pd.Series(dtype=float)).notna().sum()), n_fitted=int(T.get("T", pd.Series(dtype=float)).notna().sum()),
           n_meta_mismatch=int((T.get("META_MISMATCH") == True).sum()), meta_mismatch=T.loc[T.get("META_MISMATCH") == True, ["campaign", "interval", "test", "first_dp", "dp0"]].to_dict("records"),
           unmapped=T.loc[T.get("UNMAPPED") == True, ["campaign", "interval", "test"]].to_dict("records"), post_realignment=realign,
           validation_pre_logT_vs_original=rho(I.pre_logT.values, (DK.logk0.reindex(I.interval)).values),
           comparisons=dict(rho_TC_vs_original=rho(I.dlogT_C.values, I.dlogk_original.values), rho_TC_vs_equalC=rho(I.dlogT_C.values, I.dlogT_equalC.values),
                            sign_agree_vs_original=int((np.sign(I.dlogT_C) == np.sign(I.dlogk_original)).sum()), n_both=int((I.dlogT_C.notna() & I.dlogk_original.notna()).sum())),
           unstimulated=dict(abs_vs_negDist={v: rho(U[c].abs().values, -U.Dmin.values) for v, c in (("original", "dlogk_original"), ("equalC", "dlogT_equalC"), ("complianceC", "dlogT_C"))},
                             abs_vs_C2={v: rho(U[c].abs().values, U.C2.values) for v, c in (("original", "dlogk_original"), ("equalC", "dlogT_equalC"), ("complianceC", "dlogT_C"))}),
           stimulated_vs_logk0={v: rho(Sx[c].values, Sx.logk0.values) for v, c in (("original", "dlogk_original"), ("equalC", "dlogT_equalC"), ("complianceC", "dlogT_C"))})
json.dump(res, open(os.path.join(OUT, "result.json"), "x"), indent=1, default=str)
print(json.dumps({k: v for k, v in res.items() if k not in ("post_realignment",)}, indent=1, default=str)[:6000]); print(pd.DataFrame(realign).to_string()); print(I.round(2).to_string())
