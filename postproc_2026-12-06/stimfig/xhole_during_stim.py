"""Cross-hole responses during the six stimulations (pre-registered 6 Dec 2026, log rev 277). Run from isc_in/src.
usage: python3 xhole_during_stim.py <hs_x root> <out csv>"""
import sys, glob, numpy as np, pandas as pd, h5py
SRC, OUT = sys.argv[1], sys.argv[2]
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; PRP = ("PRP1_1", "PRP1_2", "PRP1_3", "PRP2_1", "PRP2_2", "PRP3_1", "PRP3_2")
M = pd.read_csv("data/interval_midpoints.csv", index_col=0); H = pd.read_csv("data/hs_injection_points.csv").set_index("hs")
def proc(t, p, tq0):
    s = pd.Series(p).rolling(31, center=True, min_periods=1).median().values if len(p) > 31 else p
    i0 = t < t[0] + 120/86400; base = np.nanmedian(s[i0]); mad = np.nanmedian(np.abs(p[i0] - np.nanmedian(p[i0])))
    thr = max(0.01, 5*mad); dp = s - base; k = np.where(dp > thr)[0]
    tarr = (t[k[0]] - tq0)*1440 if len(k) else np.nan
    return np.nanmax(dp), thr, tarr, 5*mad
rows = []
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0])
    t0, t1 = d.time_datenum.iloc[0], d.time_datenum.iloc[-1]; tq0 = d.time_datenum.values[np.argmax(d.cleaned_flow_lpm.values > 1)]
    dpi, _, _, _ = proc(d.time_datenum.values, d.Injection_Pressure_MPa.values, tq0)
    xi = H.loc[hs, ["x", "y", "z"]].values.astype(float); ivs = H.loc[hs, "interval"]
    with h5py.File(glob.glob(f"{SRC}/{hs}/{hs}/Pressure_monitoring/*.mat")[0], "r") as h:
        tt = h["Data/Datenum"][0]; m = (tt >= t0) & (tt <= t1)
        for k in PRP:
            iv = k.lower().replace("_", "p"); dpm, thr, ta, noise = proc(tt[m], h["Data/" + k][0][m]/1000.0, tq0)
            rows.append((hs, iv, "PRP", np.linalg.norm(M.loc[iv].values - xi), dpm, thr, noise, ta, dpi))
        ti = h["time_inj"][0]; mi = (ti >= t0) & (ti <= t1); dpm, thr, ta, noise = proc(ti[mi], h["pressure_obs"][0][mi], tq0)
        pas = "inj2" if ivs.startswith("inj1") else "inj1"
        dpas = min(np.linalg.norm(M.loc[iv].values - xi) for iv in M.index if iv.startswith(pas))
        rows.append((hs, pas + " (passive)", "INJ", dpas, dpm, thr, noise, ta, dpi))
R = pd.DataFrame(rows, columns=["hs", "interval", "kind", "dist", "dpmax", "thr", "noise5mad", "t_arr_min", "dp_inj"])
R["resp"] = R.dpmax > R.thr; R["r"] = R.dpmax / R.dp_inj
P = R[(R.kind == "PRP") & R.resp]
b = np.polyfit(np.log10(P.dist), np.log10(P.r), 1); R["resid"] = np.where((R.kind == "PRP") & R.resp, np.log10(R.r) - np.polyval(b, np.log10(R.dist)), np.nan)
R.to_csv(OUT, index=False)
print("fit log10 r = %.2f log10 d %+.2f (n=%d)" % (b[0], b[1], len(P)))
print("channels with threshold > 10 kPa:", R[R.thr > 0.0101][["hs", "interval", "thr"]].round(3).values.tolist())
S = R.groupby("hs", sort=False).apply(lambda g: pd.Series({"n_resp_PRP": int(g[(g.kind == "PRP")].resp.sum()), "dp_inj": g.dp_inj.iloc[0],
      "median_resid": np.nanmedian(g.resid), "max_dp_PRP": g[g.kind == "PRP"].dpmax.max(), "passive_dp": g[g.kind == "INJ"].dpmax.iloc[0],
      "passive_dist_proxy": g[g.kind == "INJ"].dist.iloc[0], "min_tarr_PRP": g[(g.kind == "PRP")].t_arr_min.min()}))
print(S.round(3).to_string())
print(R[R.kind == "PRP"].pivot(index="interval", columns="hs", values="dpmax")[ORDER].round(3).to_string())
