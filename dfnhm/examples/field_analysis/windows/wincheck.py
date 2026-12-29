"""wincheck (30 Dec 2026): pre-registered in wincheck_prereg.md (commit 049133ed, written before this script). Field Theis fits of the
registered windows (windows.py, tag windows-prereg-20261222) refitted over [t_on, min(t_end, t_b)], t_b = model boundary time
(out/bnd_windows_fig_v1.csv). Records: the amendment-1 raw tree rebuilt from the repository in a scratch folder (pre raw with the three
pre_cri_amend1 records in place; post raw unchanged). Reproduction gate: registered windows must reproduce out/windows/pairs.csv.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B wincheck.py -> out/wincheck/windows.csv, summary.json"""
import os, sys, json, shutil, tempfile, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OD = os.path.join(EX, "out", "wincheck"); os.makedirs(OD, exist_ok=True); FS = os.path.join(OD, "summary.json"); assert not os.path.exists(FS)
DATA = os.path.join(ROOT, "isc_in", "src", "data"); SCR = os.path.join(tempfile.gettempdir(), "wincheck_raw_a1")
if not os.path.exists(SCR):
    pre = os.path.join(SCR, "precri", "preCri", "01_raw files"); post = os.path.join(SCR, "postcri", "postCri", "01_raw files")
    shutil.copytree(os.path.join(DATA, "pre_cri", "preCri", "01_raw files"), pre); shutil.copytree(os.path.join(DATA, "post_cri", "postCri", "01_raw files"), post)
    for s in os.listdir(os.path.join(DATA, "pre_cri_amend1")):
        d = os.path.join(DATA, "pre_cri_amend1", s)
        if os.path.isdir(d): shutil.rmtree(os.path.join(pre, s)); shutil.copytree(d, os.path.join(pre, s))
os.environ["FLD3_RAW"] = SCR; sys.path[:0] = [EX, os.path.dirname(EX), WD]
cwd = os.getcwd(); import fld3 as F3; os.chdir(cwd)
import windows_lib as WL
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")); W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); TB = pd.read_csv(os.path.join(EX, "out", "bnd_windows_fig_v1.csv"))
IC = pd.read_csv(os.path.join(ROOT, "data", "ISC_interval_coordinates.csv")); IC["key"] = IC.interval.str.replace(".", "", regex=False).str.lower(); IC = IC.set_index("key")
MID = {k: IC.loc[k, ["x_mid", "y_mid", "z_mid"]].values.astype(float) for k in IC.index if IC.loc[k, "kind"] == "monitoring"}
QM3 = 1e-6 / 60.0; CACHE = {}


def TS(f, r):
    T = QM3 / (4 * np.pi * f["C_kPa"] * 1000 / 9810.0); return np.log10(T), np.log10(4 * T * f["tc"] / r ** 2)


rows, gate = [], []
for t in TB.itertuples():
    x = P[(P.source == t.source) & (P.obs == t.obs)].iloc[0]; w = W[(W.source == t.source) & (W.obs == t.obs)].iloc[0]; c = t.epoch
    test = x.source if c == "pre" else x.post_test; Q = x.Qpre if c == "pre" else x.Qpost; sg = x.pre_sigma if c == "pre" else x.post_sigma
    k = (c, x.source, test)
    if k not in CACHE: CACHE[k] = F3.load(c, x.source, test)
    tt, vv = CACHE[k][t.obs]; R = WL.process(tt, vv, Q, sg, x.tstar); r = float(np.linalg.norm(MID[t.source] - MID[t.obs]))
    rec = dict(source=t.source, obs=t.obs, epoch=c, t_on=R["ton"], t_end=R["tend"], t_b=t.t_b, logT_reg=w.get(f"logT_{c}"), logS_reg=w.get(f"logS_{c}"))
    f0 = WL.fit(R["tb"], R["pb"], R["ton"], R["tend"], r, False)
    if f0 is not None and pd.notna(rec["logT_reg"]):
        lt, ls = TS(f0, r); rec.update(logT_rep=lt, logS_rep=ls); gate.append(max(abs(lt - rec["logT_reg"]), abs(ls - rec["logS_reg"])))
    te = min(R["tend"], t.t_b) if np.isfinite(t.t_b) else R["tend"]; nwin = int(((R["tb"] >= R["ton"]) & (R["tb"] <= te)).sum()); span = np.log10(te / R["ton"])
    if te >= R["tend"]: rec.update(status="UNCHANGED", dlogT=0.0, dlogS=0.0)
    elif span < 0.5 or nwin < 8: rec.update(status="NOT REFITTABLE", span=span, nwin=nwin)
    else:
        f1 = WL.fit(R["tb"], R["pb"], R["ton"], te, r, False)
        if f1 is None or f0 is None: rec.update(status="NO FIT")
        else:
            lt1, ls1 = TS(f1, r); lt0, ls0 = TS(f0, r)
            rec.update(status="REFITTED", span=span, nwin=nwin, dlogT=lt1 - lt0, dlogS=ls1 - ls0, ok_reg=bool(f0["rms_p"] <= 0.1 and f0["rms_d"] <= 0.2), ok_trunc=bool(f1["rms_p"] <= 0.1 and f1["rms_d"] <= 0.2))
    rows.append(rec)
D = pd.DataFrame(rows); D.to_csv(os.path.join(OD, "windows.csv"), index=False, encoding="utf-8")
gmax = float(np.max(gate)) if gate else np.nan
if not (gate and gmax <= 1e-6):
    json.dump(dict(gate="FAILED", n_gate=len(gate), max_dev=gmax), open(FS, "x", encoding="utf-8"), indent=1); print("GATE FAILED", len(gate), gmax); sys.exit(1)
S = dict(gate=dict(status="PASSED", n=len(gate), max_dev=gmax), groups={}, prepost={})
mat_pre = False
for (s, e), g in D.groupby(["source", "epoch"]):
    rf = g[g.status == "REFITTED"]; n = len(rf)
    md = dict(n_windows=int(len(g)), n_refitted=n, n_unchanged=int((g.status == "UNCHANGED").sum()), n_not_refittable=int((g.status == "NOT REFITTABLE").sum()),
              median_abs_dlogT=float(rf.dlogT.abs().median()) if n else None, median_abs_dlogS=float(rf.dlogS.abs().median()) if n else None,
              median_dlogT=float(rf.dlogT.median()) if n else None, median_dlogS=float(rf.dlogS.median()) if n else None,
              n_fit_lost=int((rf.ok_reg & ~rf.ok_trunc).sum()) if n else 0)
    md["reading"] = "TOO FEW" if n < 3 else ("MATERIAL" if (md["median_abs_dlogT"] > 0.1 or md["median_abs_dlogS"] > 0.1) else "MINOR")
    if e == "pre" and md["reading"] == "MATERIAL": mat_pre = True
    S["groups"][f"{s}_{e}"] = md
shift_big = False
for s, g in D.groupby("source"):
    a = g[g.epoch == "pre"].set_index("obs"); b = g[g.epoch == "post"].set_index("obs"); j = a.index.intersection(b.index)
    v = [(b.loc[o, "dlogT"] - a.loc[o, "dlogT"], b.loc[o, "dlogS"] - a.loc[o, "dlogS"]) for o in j if pd.notna(a.loc[o].get("dlogT")) and pd.notna(b.loc[o].get("dlogT"))]
    if v:
        dT, dS = float(np.median([x[0] for x in v])), float(np.median([x[1] for x in v])); S["prepost"][s] = dict(n=len(v), median_shift_dlogT_change=dT, median_shift_dlogS_change=dS)
        shift_big = shift_big or abs(dT) > 0.1 or abs(dS) > 0.1
S["reading"] = "RECALIBRATION WARRANTED" if (mat_pre or shift_big) else "NOT WARRANTED"
json.dump(S, open(FS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
