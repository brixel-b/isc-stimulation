"""hs_monitor_v1 (30 Dec 2026, DESCRIPTIVE; rules hs_monitor_prereg.md, committed before running): responses of the monitoring
intervals (PRP1-1 ... SBH4-1) during each of the six stimulations, compared with the January/March repeat cross-hole classes of the
same pair and with the model step states (v16u9, networks 27, 199, 218, 247).
usage (from dfnhm/examples/field_analysis/windows): HS_RAW=<folder holding hs*_raw_*/HS*/...> python3 -I -B hs_monitor_v1.py
-> out/hs_monitor_v1/responses.csv, comparison.csv, summary.json, traces.npz"""
import os, glob, json, hashlib, numpy as np, pandas as pd, h5py
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "hs_monitor_v1")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
RAW = os.environ["HS_RAW"]; ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
SRC = dict(HS2="inj1p1", HS4="inj1p4", HS5="inj1p3", HS3="inj1p2", HS8="inj1p5", HS1="inj2p1")
SHA = dict(HS2=("665451be2468", "dbb9513699ee"), HS4=("fbb35b5fdb70", "ad1c8969ec35"), HS5=("b7c1ead1c682", "80318b68eb68"),
           HS3=("3080d577d437", "743b9ee071f9"), HS8=("92d826bc62b4", "d5de14051763"), HS1=("24c7404ff555", "10839d79a1b1"))
CH = ["PRP1_1", "PRP1_2", "PRP1_3", "PRP2_1", "PRP2_2", "PRP3_1", "PRP3_2", "SBH4_1"]; OBS = {c: c.lower().replace("_", "p") for c in CH}
BIN = 10.0 / 86400; rows, traces = [], {}
for h in ORDER:
    root = sorted(glob.glob(os.path.join(RAW, f"{h.lower()}_raw_*")))[-1]; df = glob.glob(f"{root}/{h}/Injection_protocol/*.dat")[0]; mf = glob.glob(f"{root}/{h}/Pressure_monitoring/*.mat")[0]
    assert hashlib.sha256(open(df, "rb").read()).hexdigest()[:12] == SHA[h][0] and hashlib.sha256(open(mf, "rb").read()).hexdigest()[:12] == SHA[h][1], h
    I = pd.read_csv(df, usecols=["time_datenum", "Injection_Pressure_MPa", "cleaned_flow_lpm"]); ti, pi = I.time_datenum.values, I.Injection_Pressure_MPa.values
    t0 = ti[np.argmax(pi >= 0.3)]; t1 = ti[-1]; pmax = float(np.nanmax(pi[(ti >= t0)]))
    f = h5py.File(mf, "r"); tm = f["Data/Datenum"][()].ravel(); edges = np.arange(t0 - 15 / 1440, t1 + BIN, BIN); tb = 0.5 * (edges[1:] + edges[:-1])
    pib = np.interp(tb, ti, pi); traces[f"{h}_t"] = (tb - t0) * 1440; traces[f"{h}_pinj"] = pib
    for c in CH:
        v = f[f"Data/{c}"][()].ravel(); k = np.digitize(tm, edges) - 1; ok = (k >= 0) & (k < len(tb)) & np.isfinite(v)
        s = np.bincount(k[ok], v[ok], len(tb)); n = np.bincount(k[ok], minlength=len(tb)); pb = np.where(n > 0, s / np.maximum(n, 1), np.nan)
        base = (tb < t0) & np.isfinite(pb); A = np.polyfit(tb[base] - t0, pb[base], 1); r = pb - np.polyval(A, tb - t0); sig = float(np.nanstd(r[base])); thr = max(5 * sig, 2.0)
        win = (tb >= t0) & np.isfinite(r); above = win & (np.abs(r) >= thr); traces[f"{h}_{c}"] = r
        run = np.convolve(above.astype(int), np.ones(3, int), "valid") == 3; onset = int(np.argmax(run)) if run.any() else -1
        if onset < 0: cls, peak, delay, p_on, step = "NONE", float(np.nanmax(np.abs(np.where(win, r, np.nan)))), np.nan, np.nan, np.nan
        else:
            iw = np.flatnonzero(win); kpk = iw[np.nanargmax(np.abs(r[iw]))]; peak = float(r[kpk]); delay = float((tb[onset] - t0) * 1440); p_on = float(pib[onset])
            r1 = r[min(onset + 1, len(r) - 1)]; r30 = r[min(onset + 30, len(r) - 1)]; step = float(r1 / r30) if np.isfinite(r30) and r30 != 0 else np.nan
            cls = "DEFORMATION-LIKE" if (peak < 0 or (np.isfinite(step) and step >= 0.5)) else "HYDRAULIC"
        rows.append(dict(hs=h, source=SRC[h], obs=OBS[c], cls=cls, peak_kPa=peak, sigma_kPa=sig, thr_kPa=thr, onset_delay_min=delay, pinj_at_onset_MPa=p_on, step_ratio=step, peak_over_pinjmax=peak / (pmax * 1000) if cls != "NONE" else np.nan))
        print(h, c, cls, round(peak, 2), "thr", round(thr, 2), "delay", round(delay, 1) if np.isfinite(delay) else "-", flush=True)
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, "responses.csv"), index=False, encoding="utf-8"); np.savez(os.path.join(OUT, "traces.npz"), **traces)
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8").set_index(["source", "obs"])
NETS = [27, 199, 218, 247]; RS = {sd: json.load(open(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", f"r{sd}.json"), encoding="utf-8")) for sd in NETS}
cmp_ = []
for _, x in R.iterrows():
    key = (x.source, x.obs); pre_c, post_c = (P.loc[key, "pre_class"], P.loc[key, "post_class"]) if key in P.index else ("not tested", "not tested")
    during = x.cls == "HYDRAULIC"; k = ORDER.index(x.hs); before = "pre" if k == 0 else f"after_{ORDER[k - 1]}"; after = f"after_{x.hs}"; pk = f"{x.source}>{x.obs}"
    mb = [RS[sd]["states"][before].get(pk, {}).get("resp") for sd in NETS]; ma = [RS[sd]["states"][after].get(pk, {}).get("resp") for sd in NETS]
    if post_c == "RESPONDS": cat = "during and March" if during else "March only"
    elif post_c == "NO RESPONSE": cat = "during only" if during else "neither"
    else: cat = f"during={during}, March {post_c}"
    cmp_.append(dict(hs=x.hs, source=x.source, obs=x.obs, during_cls=x.cls, jan=pre_c, march=post_c, category=cat,
                     model_before=sum(bool(v) for v in mb if v is not None), model_after=sum(bool(v) for v in ma if v is not None), model_n=sum(v is not None for v in ma)))
C = pd.DataFrame(cmp_); C.to_csv(os.path.join(OUT, "comparison.csv"), index=False, encoding="utf-8")
S = dict(kind="DESCRIPTIVE", rules="hs_monitor_prereg.md", classes=R.groupby("hs").cls.value_counts().unstack(fill_value=0).to_dict(orient="index"),
         categories=C.category.value_counts().to_dict(), n_pairs=len(C))
json.dump(S, open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=str); print(json.dumps(S, indent=1, default=str)); print(C.to_string())
