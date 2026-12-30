"""hs_monitor_v4 (31 Dec 2026, DESCRIPTIVE; rules hs_monitor_prereg.md + amend2 rules 1, 2, 5 + hs_monitor_amend3.md): gap-filled boundaries,
drift guard, no fall condition (held vs bled off recorded), SMALL class (>= 5 SD, no 5 kPa floor), PRESSURE DROP renamed.
v3 docstring: hs_monitor_v3 (cycle-by-cycle criterion).
Responses of the monitoring intervals during each stimulation, judged per injection period (rise during injection, fall afterwards);
compared with the January/March repeat cross-hole classes and the model step states (v16u9, networks 27, 199, 218, 247), as v1.
usage (from dfnhm/examples/field_analysis/windows): HS_RAW=<folder holding hs*_raw_*> python3 -I -B hs_monitor_v3.py
-> out/hs_monitor_v3/responses.csv, periods.csv, comparison.csv, summary.json, traces.npz"""
import os, glob, json, hashlib, numpy as np, pandas as pd, h5py
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "hs_monitor_v4")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
RAW = os.environ["HS_RAW"]; ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
SRC = dict(HS2="inj1p1", HS4="inj1p4", HS5="inj1p3", HS3="inj1p2", HS8="inj1p5", HS1="inj2p1")
SHA = dict(HS2=("665451be2468", "dbb9513699ee"), HS4=("fbb35b5fdb70", "ad1c8969ec35"), HS5=("b7c1ead1c682", "80318b68eb68"),
           HS3=("3080d577d437", "743b9ee071f9"), HS8=("92d826bc62b4", "d5de14051763"), HS1=("24c7404ff555", "10839d79a1b1"))
CH = ["PRP1_1", "PRP1_2", "PRP1_3", "PRP2_1", "PRP2_2", "PRP3_1", "PRP3_2", "SBH4_1"]; OBS = {c: c.lower().replace("_", "p") for c in CH}
BIN = 10.0 / 86400; rows, prow, traces = [], [], {}
for h in ORDER:
    root = sorted(glob.glob(os.path.join(RAW, f"{h.lower()}_raw_*")))[-1]; df = glob.glob(f"{root}/{h}/Injection_protocol/*.dat")[0]; mf = glob.glob(f"{root}/{h}/Pressure_monitoring/*.mat")[0]
    assert hashlib.sha256(open(df, "rb").read()).hexdigest()[:12] == SHA[h][0] and hashlib.sha256(open(mf, "rb").read()).hexdigest()[:12] == SHA[h][1], h
    I = pd.read_csv(df, usecols=["time_datenum", "Injection_Pressure_MPa", "cleaned_flow_lpm"]); ti, pi, qi = I.time_datenum.values, I.Injection_Pressure_MPa.values, I.cleaned_flow_lpm.values
    t0 = ti[np.argmax(pi >= 0.3)]; t1 = ti[-1]; edges = np.arange(t0 - 15 / 1440, t1 + BIN, BIN); tb = 0.5 * (edges[1:] + edges[:-1]); nb = len(tb)
    pib = np.interp(tb, ti, pi); qb = np.interp(tb, ti, qi); traces[f"{h}_t"] = (tb - t0) * 1440; traces[f"{h}_pinj"] = pib; traces[f"{h}_q"] = qb
    on = qb >= 0.2; segs = []; i = 0
    while i < nb:
        if on[i]:
            j = i
            while j + 1 < nb and on[j + 1]: j += 1
            if segs and i - segs[-1][1] < 12: segs[-1] = (segs[-1][0], j)
            else: segs.append((i, j))
            i = j + 1
        else: i += 1
    segs = [s for s in segs if s[1] - s[0] >= 30]
    traces[f"{h}_periods"] = np.array([(tb[a] - t0, tb[b] - t0) for a, b in segs]) * 1440
    f = h5py.File(mf, "r"); tm = f["Data/Datenum"][()].ravel()
    for c in CH:
        v = f[f"Data/{c}"][()].ravel(); k = np.digitize(tm, edges) - 1; ok = (k >= 0) & (k < nb) & np.isfinite(v)
        s = np.bincount(k[ok], v[ok], nb); n = np.bincount(k[ok], minlength=nb); pb = np.where(n > 0, s / np.maximum(n, 1), np.nan); traces[f"{h}_{c}"] = pb
        base = (tb < t0) & np.isfinite(pb); A = np.polyfit(tb[base] - t0, pb[base], 1); sig = float(np.std(pb[base] - np.polyval(A, tb[base] - t0))); thr = max(5 * sig, 5.0)
        def lev(i_, end):
            w = pb[max(i_ - 5, 0):i_ + 1] if end else pb[i_:i_ + 6]
            if np.isfinite(w).any(): return float(np.nanmedian(w))
            for d in range(1, 31):
                for j_ in (i_ - d, i_ + d):
                    w = pb[max(j_ - 5, 0):j_ + 1] if end else pb[max(j_, 0):j_ + 6]
                    if 0 <= j_ < nb and np.isfinite(w).any(): return float(np.nanmedian(w))
            return np.nan
        nh = nsm = nd = nheld = 0; first = None
        for kk, (a, b) in enumerate(segs):
            e = min(segs[kk + 1][0] if kk + 1 < len(segs) else nb - 1, b + 180); ls, le = lev(a, False), lev(b, True); rise = le - ls; fall = le - lev(e, True)
            pre = np.arange(max(a - 60, 0), a); okp = np.isfinite(pb[pre])
            drift = float(np.polyfit(pre[okp], pb[pre][okp], 1)[0] * (b - a)) if okp.sum() >= 30 else 0.0
            net = rise - drift; gap = not np.isfinite(net)
            resp = (not gap) and net >= thr; small = (not gap) and (not resp) and net >= 5 * sig; dneg = (not gap) and net <= -thr
            held = resp and not (np.isfinite(fall) and fall >= 0.3 * rise)
            nh += resp; nsm += small; nd += dneg; nheld += held
            above = (pb[a:b + 1] - (ls if np.isfinite(ls) else np.nan)) >= 3 * max(sig, 1e-9); run = np.convolve(above.astype(int), np.ones(3, int), "valid") == 3
            onset = float(np.argmax(run) * 10 / 60) if run.any() else np.nan
            prow.append(dict(hs=h, obs=OBS[c], period=kk + 1, start_min=(tb[a] - t0) * 1440, end_min=(tb[b] - t0) * 1440, pinj_max_MPa=float(np.nanmax(pib[a:b + 1])), q_max_lpm=float(np.nanmax(qb[a:b + 1])),
                             rise_kPa=rise, drift_kPa=drift, net_rise_kPa=net, fall_kPa=fall, gap=gap, responding=bool(resp), small=bool(small), held=bool(held),
                             onset_min_after_start=onset if (resp or small) else np.nan))
            if (resp or small) and first is None: first = (kk + 1, onset, net)
        cls = "HYDRAULIC" if nh >= 2 else ("SMALL" if nh + nsm >= 2 else ("PRESSURE DROP" if nd >= 2 else "NONE"))
        peak = float(np.nanmax(pb[tb >= t0]) - np.nanmedian(pb[base]))
        rows.append(dict(hs=h, source=SRC[h], obs=OBS[c], cls=cls, n_periods=len(segs), n_responding=nh, n_small=nsm, n_held=nheld, n_negative=nd, sigma_kPa=sig, thr_kPa=thr,
                         first_period=first[0] if first else np.nan, first_onset_min=first[1] if first else np.nan, first_rise_kPa=first[2] if first else np.nan, peak_over_base_kPa=peak))
        print(h, c, cls, "periods", len(segs), "resp", nh, "small", nsm, "held", nheld, "neg", nd, "first", first, flush=True)
R = pd.DataFrame(rows); R.to_csv(os.path.join(OUT, "responses.csv"), index=False, encoding="utf-8"); pd.DataFrame(prow).to_csv(os.path.join(OUT, "periods.csv"), index=False, encoding="utf-8")
np.savez(os.path.join(OUT, "traces.npz"), **traces)
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8").set_index(["source", "obs"])
NETS = [27, 199, 218, 247]; RS = {sd: json.load(open(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", f"r{sd}.json"), encoding="utf-8")) for sd in NETS}; cmp_ = []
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
S = dict(kind="DESCRIPTIVE", rules="hs_monitor_prereg.md + hs_monitor_amend2.md (1, 2, 5) + hs_monitor_amend3.md", classes=R.groupby("hs").cls.value_counts().unstack(fill_value=0).to_dict(orient="index"),
         categories=C.category.value_counts().to_dict(), n_pairs=len(C))
json.dump(S, open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=str); print(json.dumps(S, indent=1, default=str)); print(C.to_string())
