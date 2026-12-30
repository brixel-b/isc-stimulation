"""hs_constraints_v2 (31 Dec 2026) = hs_constraints_v1 run on hs_monitor_v4 (hs_monitor_amend3.md rule 7); nothing else changed.
v1 docstring: hs_constraints_v1 (31 Dec 2026, DESCRIPTIVE; rules hs_constraints_prereg.md parts A-E, committed f67b4d38 before running).
A day-to-day starting pressures; B low-pressure responses to the cycle 1.1 steps; C detection limit of the during-stimulation pairs;
D eligibility matrix of lasting changes; E model starting-state contradictions.
usage (from dfnhm/examples/field_analysis/windows): HS_RAW=<folder holding hs*_raw_*> python3 -I -B hs_constraints_v1.py
-> out/hs_constraints_v1/A_start_levels.csv, B_cycle11.csv, C_detection.csv, D_eligibility.csv, E_model.csv, summary.json"""
import os, glob, json, hashlib, numpy as np, pandas as pd, h5py
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUT = os.path.join(EX, "out", "hs_constraints_v2"); os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
RAW = os.environ["HS_RAW"]; ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; DATE = dict(HS2="08 Feb", HS4="09 Feb", HS5="10 Feb", HS3="13 Feb", HS8="14 Feb", HS1="15 Feb")
SRC = dict(HS2="inj1p1", HS4="inj1p4", HS5="inj1p3", HS3="inj1p2", HS8="inj1p5", HS1="inj2p1"); JACK = dict(HS2=4.8, HS4=7.0, HS5=6.5, HS3=4.5, HS8=5.0, HS1=3.8)
SHA = dict(HS2=("665451be2468", "dbb9513699ee"), HS4=("fbb35b5fdb70", "ad1c8969ec35"), HS5=("b7c1ead1c682", "80318b68eb68"),
           HS3=("3080d577d437", "743b9ee071f9"), HS8=("92d826bc62b4", "d5de14051763"), HS1=("24c7404ff555", "10839d79a1b1"))
CH = ["PRP1_1", "PRP1_2", "PRP1_3", "PRP2_1", "PRP2_2", "PRP3_1", "PRP3_2", "SBH4_1"]; OBS = {c: c.lower().replace("_", "p") for c in CH}
V3 = os.path.join(EX, "out", "hs_monitor_v4"); R3 = pd.read_csv(os.path.join(V3, "responses.csv")); P3 = pd.read_csv(os.path.join(V3, "periods.csv"))
BIN = 10.0 / 86400; A_rows, B_rows = [], []; t0lev = {}
for h in ORDER:
    root = sorted(glob.glob(os.path.join(RAW, f"{h.lower()}_raw_*")))[-1]; df = glob.glob(f"{root}/{h}/Injection_protocol/*.dat")[0]; mf = glob.glob(f"{root}/{h}/Pressure_monitoring/*.mat")[0]
    assert hashlib.sha256(open(df, "rb").read()).hexdigest()[:12] == SHA[h][0] and hashlib.sha256(open(mf, "rb").read()).hexdigest()[:12] == SHA[h][1], h
    I = pd.read_csv(df, usecols=["time_datenum", "Injection_Pressure_MPa", "cleaned_flow_lpm"]); ti, pi = I.time_datenum.values, I.Injection_Pressure_MPa.values
    t0 = ti[np.argmax(pi >= 0.3)]; t0lev[h] = float(np.median(pi[(ti >= t0) & (ti <= t0 + 2 / 1440)]))
    f = h5py.File(mf, "r"); tm = f["Data/Datenum"][()].ravel(); edges = np.arange(tm[0], tm[-1] + BIN, BIN); tb = 0.5 * (edges[1:] + edges[:-1]); nb = len(tb)
    pib = np.interp(tb, ti, pi, left=np.nan, right=np.nan)
    first_per = P3[(P3.hs == h) & (P3.period == 1)].start_min.iloc[0]; tw1 = t0 + first_per / 1440
    over = np.flatnonzero((tb >= t0) & (pib > 0.8 * JACK[h])); tj = tb[over[0]] if len(over) else tw1; tend = min(tw1, tj)
    for c in CH:
        v = f[f"Data/{c}"][()].ravel(); k = np.digitize(tm, edges) - 1; ok = (k >= 0) & (k < nb) & np.isfinite(v)
        s = np.bincount(k[ok], v[ok], nb); n = np.bincount(k[ok], minlength=nb); pb = np.where(n > 0, s / np.maximum(n, 1), np.nan)
        base = (tb >= t0 - 15 / 1440) & (tb < t0) & np.isfinite(pb); Afit = np.polyfit(tb[base] - t0, pb[base], 1); sig = float(np.std(pb[base] - np.polyval(Afit, tb[base] - t0))); thr = max(5 * sig, 5.0)
        start = float(np.nanmedian(pb[tb <= tm[0] + 15 / 1440])); end = float(np.nanmedian(pb[tb >= tm[-1] - 30 / 1440]))
        A_rows.append(dict(hs=h, date=DATE[h], obs=OBS[c], start_kPa=start, end_kPa=end, sigma_kPa=sig, thr_kPa=thr))
        w = (tb >= t0) & (tb <= tend); i0 = np.flatnonzero(tb >= t0)[0]; i1 = np.flatnonzero(tb <= tend)[-1]
        l0 = float(np.nanmedian(pb[i0:i0 + 6])); l1 = float(np.nanmedian(pb[max(i1 - 5, i0):i1 + 1])); rise = l1 - l0
        above = w & (pb - l0 >= 3 * sig); run = np.convolve(above.astype(int), np.ones(3, int), "valid") == 3; on = float((tb[np.argmax(run)] - t0) * 1440) if run.any() else np.nan
        B_rows.append(dict(hs=h, source=SRC[h], obs=OBS[c], window_min=(tend - t0) * 1440, pinj_max_MPa=float(np.nanmax(pib[w])), rise_kPa=rise, thr_kPa=thr,
                           responds=bool(rise >= thr and np.isfinite(on)), onset_min=on, ended_by="jacking x 0.8" if tj < tw1 else "first injection period"))
A = pd.DataFrame(A_rows); base8 = A[A.hs == "HS2"].set_index("obs")
A["d_start_vs_8Feb_kPa"] = [r.start_kPa - base8.loc[r.obs, "start_kPa"] for r in A.itertuples()]; A["raised"] = A.d_start_vs_8Feb_kPa > A.thr_kPa
prev = {}; frac = []
for r in A.itertuples():
    p = prev.get(r.obs); frac.append(((r.start_kPa - p[0]) / (p[1] - p[0])) if p and abs(p[1] - p[0]) > r.thr_kPa else np.nan); prev[r.obs] = (r.start_kPa, r.end_kPa)
A["prev_end_excess_remaining"] = frac; A.to_csv(os.path.join(OUT, "A_start_levels.csv"), index=False, encoding="utf-8")
PP = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8").set_index(["source", "obs"])
B = pd.DataFrame(B_rows); B["jan"] = [PP.loc[(r.source, r.obs), "pre_class"] if (r.source, r.obs) in PP.index else "not tested" for r in B.itertuples()]
B.to_csv(os.path.join(OUT, "B_cycle11.csv"), index=False, encoding="utf-8")
# C detection limit
CP = {tag: pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", f"cri_{tag}_responses.csv"), encoding="utf-8") for tag in ("pre", "post")}; C_rows = []
for r in R3[R3.cls == "HYDRAULIC"].itertuples():
    pr = P3[(P3.hs == r.hs) & (P3.obs == r.obs) & (P3.period == r.first_period)].iloc[0]; over = (pr.pinj_max_MPa - t0lev[r.hs]) * 1000; ratio = r.first_rise_kPa / over
    row = dict(hs=r.hs, source=r.source, obs=r.obs, rise_kPa=r.first_rise_kPa, src_overpressure_kPa=over, ratio=ratio)
    for tag, lab in (("pre", "jan"), ("post", "march")):
        d = CP[tag]; s_ = d[(d.source == r.source) & d.is_source.astype(bool)]; o_ = d[(d.source == r.source) & (d.obs == r.obs)]
        if len(s_) and len(o_):
            amp = ratio * float(s_.dp_max_kPa.max()); noise = float(o_.noise_kPa.median()); row.update({f"{lab}_src_dp_kPa": float(s_.dp_max_kPa.max()), f"{lab}_pred_kPa": amp, f"{lab}_noise_kPa": noise, f"{lab}_detectable": bool(amp >= 5 * noise)})
        else: row.update({f"{lab}_detectable": None})
    row["jan_class"] = PP.loc[(r.source, r.obs), "pre_class"] if (r.source, r.obs) in PP.index else "not tested"; row["march_class"] = PP.loc[(r.source, r.obs), "post_class"] if (r.source, r.obs) in PP.index else "not tested"
    C_rows.append(row)
C = pd.DataFrame(C_rows); C.to_csv(os.path.join(OUT, "C_detection.csv"), index=False, encoding="utf-8")
# D eligibility
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"), encoding="utf-8"); OD = {(a, b): d for a, b, d in zip(O.source, O.obs, O.dlog_ton) if np.isfinite(d)}
PPr = PP.reset_index(); lasting = []
for r in PPr.itertuples():
    gained = r.pre_class == "NO RESPONSE" and r.post_class == "RESPONDS"; earlier = OD.get((r.source, r.obs), np.nan) >= 0.1
    if gained or earlier: lasting.append((r.source, r.obs, "gained" if gained else "earlier onset"))
MON = set(OBS.values()); hyd = {(r.hs, r.obs) for r in R3.itertuples() if r.cls == "HYDRAULIC"}
last = {(p.hs, p.obs) for p in P3.itertuples() if p.responding and p.period == P3[P3.hs == p.hs].period.max()}; D_rows = []
for a, b, kind in lasting:
    row = dict(source=a, obs=b, change=kind)
    for h in ORDER:
        ends = (a, b)
        if SRC[h] in ends: e = "ELIGIBLE (stimulated interval)"
        elif any(x in MON and ((h, x) in hyd or (h, x) in last) for x in ends): e = "ELIGIBLE (pressure reached)"
        elif all(x in MON for x in ends): e = "NOT REACHED"
        else: e = "UNKNOWN"
        row[h] = e
    row["n_eligible"] = sum(v.startswith("ELIGIBLE") for k, v in row.items() if k in ORDER); row["n_not_reached"] = sum(v == "NOT REACHED" for k, v in row.items() if k in ORDER); D_rows.append(row)
D = pd.DataFrame(D_rows); D.to_csv(os.path.join(OUT, "D_eligibility.csv"), index=False, encoding="utf-8")
# E model starting state
NETS = [27, 199, 218, 247]; RS = {sd: json.load(open(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", f"r{sd}.json"), encoding="utf-8")) for sd in NETS}; E_rows = []
for r in R3.itertuples():
    key = (r.source, r.obs); jan = PP.loc[key, "pre_class"] if key in PP.index else "not tested"; pk = f"{r.source}>{r.obs}"
    m = [RS[sd]["states"]["pre"].get(pk, {}).get("resp") for sd in NETS]; nm = sum(bool(x) for x in m if x is not None); nn = sum(x is not None for x in m)
    if jan == "NO RESPONSE" and r.cls != "HYDRAULIC" and nm >= 1: kind = "STRONG"
    elif jan == "NO RESPONSE" and r.cls == "HYDRAULIC" and nm >= 1: kind = "WEAK"
    elif jan == "RESPONDS" and nn > 0 and nm == 0: kind = "MODEL MISSES"
    else: kind = ""
    E_rows.append(dict(hs=r.hs, source=r.source, obs=r.obs, jan=jan, during=r.cls, model_pre_connected=nm, model_n=nn, contradiction=kind))
E = pd.DataFrame(E_rows); E.to_csv(os.path.join(OUT, "E_model.csv"), index=False, encoding="utf-8")
S = dict(kind="DESCRIPTIVE", rules="hs_constraints_prereg.md A-E",
         A_raised=A[A.raised].groupby("date").obs.apply(list).to_dict(), B_responding=B[B.responds][["hs", "obs", "rise_kPa", "onset_min", "pinj_max_MPa"]].to_dict(orient="records"),
         C_counts=dict(n=len(C), march_detectable=int((C.march_detectable == True).sum()), march_not_detectable=int((C.march_detectable == False).sum())),
         D_counts=dict(n_lasting=len(D), by_n_eligible=D.n_eligible.value_counts().to_dict()), E_counts=E.contradiction.value_counts().to_dict())
json.dump(S, open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=str)
pd.set_option("display.width", 250)
print(A.round(2).to_string()); print(B.round(2).to_string()); print(C.round(3).to_string()); print(D.to_string()); print(E[E.contradiction != ""].to_string()); print(json.dumps(S, indent=1, default=str)[:3000])
