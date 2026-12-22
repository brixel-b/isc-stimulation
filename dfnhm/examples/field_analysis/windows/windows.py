"""Boundary-free windows and calibration targets (TW), field data only (windows_prereg.md, tag windows-prereg-20261222, approved by
Bernard 22 Dec 23:04, option A). Amendment-1 raw records via fld3.load; pairs, rates, t*, noise and classes from out/fld3_a1/pairs.csv.
Per pair and epoch: rate-normalised pressure p~ (60 s running median, baseline median of the first 10 s, / Q) -> median in 20 log-spaced
bins per decade -> Bourdet derivative (dfnhm.derivfit.bourdet, L = 0.2) -> onset (3 sigma / Q of that epoch, held 60 s) -> window end =
derivative maximum after the onset followed by a >= 30 % drop (15 Dec primary rule), else t* -> Theis and n-free fits in the window
(dfnhm.derivfit.fit_curve, unchanged), with separate RMS on log p~ and log derivative.
usage (from dfnhm/examples): python3 field_analysis/windows/windows.py -> out/windows/pairs.csv, targets.csv, result.json"""
import os, sys, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); os.chdir(EX); sys.path.insert(0, EX)
ROOT = os.path.abspath(os.path.join(EX, "..")); sys.path.insert(0, ROOT)
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
import fld3 as F3
from dfnhm import derivfit as DF
from sitesec import STRUCT
OUT = os.path.join(EX, "out", "windows"); os.makedirs(OUT, exist_ok=True)
FP, FT, FR = (os.path.join(OUT, f) for f in ("pairs.csv", "targets.csv", "result.json")); assert not any(os.path.exists(f) for f in (FP, FT, FR))
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv"))
S1 = {k for k, v in STRUCT.items() if v and v.startswith("S1")}
IC = pd.read_csv(os.path.join(EX, "..", "..", "data", "ISC_interval_coordinates.csv")); IC["key"] = IC.interval.str.replace(".", "", regex=False).str.lower(); IC = IC.set_index("key")
MID = {k: IC.loc[k, ["x_mid", "y_mid", "z_mid"]].values.astype(float) for k in IC.index if IC.loc[k, "kind"] == "monitoring"}   # as xs.py
CACHE = {}
def rec(camp, src, test, ob):
    k = (camp, src, test)
    if k not in CACHE: CACHE[k] = F3.load(camp, src, test)
    return CACHE[k][ob]
def rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
DROP = np.log10(1 / 0.7); QM3 = 1e-6 / 60.0
def process(t, x, Q, sigma, tstar):
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = rmed(x, 60); p = (s - np.median(s[t <= 10])) / Q
    theta = 3 * sigma / Q; ab = (p > theta).astype(int); c = np.convolve(ab, np.ones(60, int), "valid") if len(ab) >= 60 else np.zeros(0)
    j = np.where(c == 60)[0]; ton = float(t[j[0]]) if len(j) else np.nan
    tt = t[t > 0]; pp = p[t > 0]; e = 10 ** np.arange(0, np.log10(tstar) + 0.05, 0.05); k = np.digitize(tt, e)
    tb = np.array([np.exp(np.mean(np.log(tt[k == i]))) for i in np.unique(k)]); pb = np.array([np.median(pp[k == i]) for i in np.unique(k)])
    out = dict(ton=ton, tb=tb, pb=pb)
    if not np.isfinite(ton): return dict(out, tend=np.nan, boundary=False)
    td, d = DF.bourdet(tb, pb); kk = (td >= ton) & (d > 0); tend, bnd = float(tstar), False
    if kk.sum() >= 3:
        tx, lx = td[kk], np.log10(d[kk]); i = int(np.argmax(lx))
        if i < len(lx) - 1 and np.min(lx[i + 1:]) <= lx[i] - DROP: tend, bnd = float(tx[i]), True
    return dict(out, tend=tend, boundary=bnd)
def fit(tb, pb, ts, te, r, nfree):
    f = DF.fit_curve(tb, pb, ts, te, r, nfree)
    if f is None: return None
    m = (tb >= ts) & (tb <= te) & (pb > 0); tf, pf = tb[m], pb[m]; pm = DF.model(tf, f["C_kPa"], f["tc"], f["n"])
    rp = float(np.sqrt(np.mean((np.log10(pm) - np.log10(pf)) ** 2)))
    tdo, do = DF.bourdet(tf, pf); tdm, dm = DF.bourdet(tf, pm); ok = (do > 0) & (dm > 0)
    rd = float(np.sqrt(np.mean((np.log10(dm[ok]) - np.log10(do[ok])) ** 2))) if ok.sum() else np.nan
    return dict(f, rms_p=rp, rms_d=rd)
def r_of(s, o):
    if MID and s in MID and o in MID: return float(np.linalg.norm(MID[s] - MID[o]))
    return np.nan
rows = []
for x in P.itertuples():
    row = dict(source=x.source, obs=x.obs, pre_class=x.pre_3, post_class=x.post_3, fld3=x.class_3, Qpre=x.Qpre, Qpost=x.Qpost, tstar=x.tstar,
               s1=bool(x.source in S1 or x.obs in S1), heldout=bool(x.obs.startswith("prp")), r=r_of(x.source, x.obs))
    for c, test, Q, sg, cls in (("pre", x.source, x.Qpre, x.pre_sigma, x.pre_3), ("post", x.post_test, x.Qpost, x.post_sigma, x.post_3)):
        if cls != "RESPONDS" or not np.isfinite(sg): continue
        t, v = rec(c, x.source, test, x.obs); R = process(t, v, Q, sg, x.tstar)
        row.update({f"ton_{c}": R["ton"], f"tend_{c}": R["tend"], f"boundary_{c}": R["boundary"]})
        if not np.isfinite(R["ton"]): continue
        span = np.log10(R["tend"] / R["ton"]); nwin = int(((R["tb"] >= R["ton"]) & (R["tb"] <= R["tend"])).sum())
        usable = bool(span >= 0.5 and nwin >= 8); row.update({f"span_{c}": span, f"nwin_{c}": nwin, f"usable_{c}": usable})
        if usable and np.isfinite(row["r"]):
            for nm, nf in (("theis", False), ("grf", True)):
                f = fit(R["tb"], R["pb"], R["ton"], R["tend"], row["r"], nf)
                if f is None: continue
                ok = bool(f["rms_p"] <= 0.1 and f["rms_d"] <= 0.2)
                row.update({f"{nm}_{c}_ok": ok, f"{nm}_{c}_rms_p": f["rms_p"], f"{nm}_{c}_rms_d": f["rms_d"], f"{nm}_{c}_n": f["n"], f"{nm}_{c}_tc": f["tc"], f"{nm}_{c}_C": f["C_kPa"]})
                if nm == "theis":
                    T = QM3 / (4 * np.pi * f["C_kPa"] * 1000 / 9810.0); S = 4 * T * f["tc"] / row["r"] ** 2
                    row.update({f"logT_{c}": np.log10(T), f"logS_{c}": np.log10(S), f"logD_{c}": f["logD"]})
    rows.append(row)
D = pd.DataFrame(rows)
resp = D[D.pre_class == "RESPONDS"]; good = resp[resp.get("theis_pre_ok", pd.Series(False, index=resp.index)).fillna(False).astype(bool)]
go = bool(len(good) >= 20 and good.source.nunique() >= 5 and good.s1.sum() >= 4)
T = D[["source", "obs", "pre_class", "heldout", "s1", "r"]].copy()
T["ton"] = D.get("ton_pre"); T["logT"] = np.where(D.get("theis_pre_ok", False) == True, D.get("logT_pre"), np.nan); T["logS"] = np.where(D.get("theis_pre_ok", False) == True, D.get("logS_pre"), np.nan)
both = D[(D.get("theis_pre_ok") == True) & (D.get("theis_post_ok") == True)]
res = dict(prereg_tag="windows-prereg-20261222", reading="GO" if go else "NO GO", n_responding_pre=int(len(resp)),
           n_usable_window=int(resp.get("usable_pre", pd.Series(dtype=bool)).fillna(False).sum()), n_theis_ok=int(len(good)),
           n_sources=int(good.source.nunique()), n_s1=int(good.s1.sum()), n_heldout_ok=int(good.heldout.sum()),
           r_missing=int(D.r.isna().sum()),
           per_source={s: dict(n_resp=int((resp.source == s).sum()), n_ok=int((good.source == s).sum()),
                               boundary_ended=int(resp[resp.source == s].get("boundary_pre", pd.Series(dtype=bool)).fillna(False).sum()),
                               median_span=float(np.nanmedian(resp[resp.source == s].get("span_pre", pd.Series([np.nan])))) if (resp.source == s).any() else np.nan)
                       for s in sorted(D.source.unique())},
           grf_ok_pre=int(resp.get("grf_pre_ok", pd.Series(dtype=bool)).fillna(False).sum()),
           change_on_pairs_ok_both=dict(n=int(len(both)), median_dlogT=float(np.nanmedian(both.logT_post - both.logT_pre)) if len(both) else np.nan,
                                        median_dlogD=float(np.nanmedian(both.logD_post - both.logD_pre)) if len(both) else np.nan))
D.to_csv(open(FP, "x"), index=False); T.to_csv(open(FT, "x"), index=False); json.dump(res, open(FR, "x"), indent=1, default=float)
print(json.dumps(res, indent=1))
