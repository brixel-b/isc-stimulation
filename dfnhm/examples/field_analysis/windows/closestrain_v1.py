"""Near-field closure vs residual FBG strain (closestrain_prereg.md). usage: python3 -I closestrain_v1.py -> out/closestrain_v1.json"""
import os, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTF = os.path.join(EX, "out", "closestrain_v1.json"); assert not os.path.exists(OUTF)
RF = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0); M = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "interval_midpoints.csv"), index_col=0)
SEN = pd.read_csv(os.path.join(EX, "out", "deform_v1", "sensors.csv")).set_index("sensor"); R = pd.read_csv(os.path.join(EX, "out", "deform_v1", "residual.csv"))
cum = R[R.kept].groupby("sensor").d_eps.sum(); nst = R[R.kept].groupby("sensor").size()
NS = RF[(RF.stimulated == False) & RF.dlogT_refit.notna()]; out = {}
for rad in (5.0, 10.0):
    rows = {}
    for iv, r in NS.iterrows():
        if iv not in M.index: continue
        c = M.loc[iv, ["x", "y", "z"]].values.astype(float); d = np.linalg.norm(SEN[["x", "y", "z"]].values - c, axis=1); near = SEN.index[d <= rad]
        v = cum.reindex(near).dropna()
        rows[iv] = dict(dlogT=float(r.dlogT_refit), closing=bool(r.dlogT_refit <= -0.3), n_sensors=int(len(v)), median_cum=float(v.median()) if len(v) else None,
                        sensors={s: round(float(cum[s]), 2) for s in v.index}, nearest_m=float(d.min()))
    oth = [x["median_cum"] for x in rows.values() if not x["closing"] and x["median_cum"] is not None]; mo = float(np.median(oth)) if oth else None
    cl = [x for x in rows.values() if x["closing"] and x["median_cum"] is not None]
    verdict = "NOT EVALUABLE" if not cl or mo is None else ("CONSISTENT WITH COMPRESSIVE CLOSURE" if all(x["median_cum"] < 0 and x["median_cum"] < mo for x in cl) else
              ("CONTRADICTS" if all(x["median_cum"] > 0 and x["median_cum"] > mo for x in cl) else "INCONCLUSIVE"))
    out[f"r{int(rad)}"] = dict(intervals=rows, median_others=mo, n_closing_evaluable=len(cl), verdict=verdict)
json.dump(out, open(OUTF, "x"), indent=1)
for k, v in out.items():
    print(k, v["verdict"], "median others", None if v["median_others"] is None else round(v["median_others"], 2))
    for iv, x in v["intervals"].items(): print("  ", iv, x["dlogT"], "closing" if x["closing"] else "", x["n_sensors"], x["median_cum"] and round(x["median_cum"], 2), round(x["nearest_m"], 1))
