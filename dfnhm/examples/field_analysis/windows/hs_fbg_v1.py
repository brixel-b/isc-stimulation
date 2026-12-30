"""hs_fbg_v1 (31 Dec 2026, DESCRIPTIVE; rules hs_constraints_prereg.md part F, committed before running): FBG strain during HS5
(10 Feb 2017) against the HS5 responses at PRP1-2 and PRP2-2. Strain change of each sensor (FBS1-3, 20 sensors each; files: DDk depth,
STRAINk, time) relative to the median of the 15 min before HS5 injection start; noise = SD of the detrended baseline; onset = first
sample with |change| >= 5 SD for 3 consecutive samples. PRP onsets from the same 10 s bins as hs_monitor_v3 (level >= 3 SD above the
level at the start of the first responding period, 3 bins). Units as in the files (strain, not converted).
usage (from dfnhm/examples/field_analysis/windows): HS_RAW=<folder holding hs5_raw_*> python3 -I -B hs_fbg_v1.py
-> out/hs_fbg_v1/sensors.csv, summary.json, traces.npz"""
import os, glob, json, hashlib, numpy as np, pandas as pd, h5py
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "hs_fbg_v1")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
root = sorted(glob.glob(os.path.join(os.environ["HS_RAW"], "hs5_raw_*")))[-1] + "/HS5"
df = glob.glob(root + "/Injection_protocol/*.dat")[0]; assert hashlib.sha256(open(df, "rb").read()).hexdigest()[:12] == "b7c1ead1c682"
mf = glob.glob(root + "/Pressure_monitoring/*.mat")[0]; assert hashlib.sha256(open(mf, "rb").read()).hexdigest()[:12] == "80318b68eb68"
I = pd.read_csv(df, usecols=["time_datenum", "Injection_Pressure_MPa"]); ti, pi = I.time_datenum.values, I.Injection_Pressure_MPa.values; t0 = ti[np.argmax(pi >= 0.3)]
D0 = 736736.0 + 8 / 24; D1 = 736736.0 + 17 / 24   # 10 Feb 2017 08:00-17:00 (datenum 736736 = 10 Feb 2017)
assert abs(t0 - 736736.0) < 1, "date check"
rows, tr, sh = [], {}, {}
for k in (1, 2, 3):
    fn = glob.glob(root + f"/FBG_strain_data/FBG_FBS{k}_strain_all_experiments.mat")[0]; sh[f"FBS{k}"] = hashlib.sha256(open(fn, "rb").read()).hexdigest()[:12]
    f = h5py.File(fn, "r"); t = f["time"][()].ravel(); S = f[f"STRAIN{k}"][()]; dd = f[f"DD{k}"][()].ravel(); assert S.shape == (len(t), len(dd))
    w = (t >= D0) & (t <= D1); t = t[w]; S = S[w]; base = (t >= t0 - 15 / 1440) & (t < t0); dt_s = float(np.median(np.diff(t)) * 86400)
    tr[f"FBS{k}_t"] = (t - t0) * 1440
    for i in range(len(dd)):
        y = S[:, i]; ok = base & np.isfinite(y)
        if ok.sum() < 5: rows.append(dict(fbs=k, sensor=i + 1, depth_m=float(dd[i]), note="no baseline")); continue
        A = np.polyfit(t[ok] - t0, y[ok], 1); sd = float(np.std(y[ok] - np.polyval(A, t[ok] - t0))); c = y - float(np.median(y[ok])); tr[f"FBS{k}_{i + 1}"] = c
        aft = (t >= t0) & np.isfinite(c); above = aft & (np.abs(c) >= 5 * sd); run = np.convolve(above.astype(int), np.ones(3, int), "valid") == 3
        on = float((t[np.argmax(run)] - t0) * 1440) if run.any() else np.nan; ia = np.flatnonzero(aft)
        mx = float(c[ia[np.nanargmax(np.abs(c[ia]))]]) if len(ia) else np.nan
        rows.append(dict(fbs=k, sensor=i + 1, depth_m=float(dd[i]), dt_s=dt_s, noise=sd, max_change=mx, max_over_noise=abs(mx) / sd if sd > 0 else np.nan, onset_min=on))
S_ = pd.DataFrame(rows); S_.to_csv(os.path.join(OUT, "sensors.csv"), index=False, encoding="utf-8")
# PRP onsets in HS5 (first responding period of hs_monitor_v3)
P3 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v3", "periods.csv")); R3 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v3", "responses.csv")); pon = {}
for o in ("prp1p2", "prp2p2"):
    r = R3[(R3.hs == "HS5") & (R3.obs == o)].iloc[0]; p = P3[(P3.hs == "HS5") & (P3.obs == o) & (P3.period == r.first_period)].iloc[0]
    pon[o] = dict(first_period=int(r.first_period), period_start_min=float(p.start_min), onset_min=float(p.start_min + p.onset_min_after_start))
g = h5py.File(mf, "r"); tm = g["Data/Datenum"][()].ravel()
for c in ("PRP1_2", "PRP2_2"): v = g[f"Data/{c}"][()].ravel()[::200]; tr[f"{c}_t"] = (tm[::200] - t0) * 1440; tr[c] = v
tr["pinj_t"] = (ti - t0) * 1440; tr["pinj"] = pi; np.savez(os.path.join(OUT, "traces.npz"), **tr)
top = S_.dropna(subset=["max_over_noise"]).sort_values("max_over_noise", ascending=False).head(8)
Sm = dict(kind="DESCRIPTIVE", rules="hs_constraints_prereg.md F", fbg_sha256_12=sh, sample_interval_s=sorted(S_.dt_s.dropna().unique().tolist())[:3],
          prp_onsets_min=pon, top_sensors=top[["fbs", "sensor", "depth_m", "max_change", "max_over_noise", "onset_min"]].to_dict(orient="records"),
          n_sensors_responding=int(S_.onset_min.notna().sum()), n_sensors=len(S_))
json.dump(Sm, open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
pd.set_option("display.width", 200); print(S_.round(3).to_string()); print(json.dumps(Sm, indent=1, default=float))
