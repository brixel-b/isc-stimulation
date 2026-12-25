"""Seismic triggering front per stimulation (25 Dec 2026, descriptive; definitions in the running log before running).
D_f = 90th (95th) percentile of r^2/(4 pi t), events with r >= 2 m and 1 min <= t <= 8 h; t from the first sample with f08+f10 > 0.5 L/min.
First cycle: events before the first flow drop below 0.5 L/min lasting > 5 min. Bootstrap 90 % interval over events (2000 draws, seed 0).
usage (from repo root): python3 -I dfnhm/examples/field_analysis/windows/seis_front_v1.py /tmp/hs_x -> dfnhm/examples/out/seis_front_v1.json"""
import sys, os, glob, json, numpy as np, pandas as pd
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
SRC = sys.argv[1]; OUTF = os.path.join(ROOT, "dfnhm", "examples", "out", "seis_front_v1.json"); assert not os.path.exists(OUTF)
cat = pd.read_csv(os.path.join(ROOT, "data", "seismic_catalogue_viewer.csv"), parse_dates=["time_utc"])
cat["dn"] = cat.time_utc.map(pd.Timestamp.toordinal).values + 366 + (cat.time_utc.dt.hour * 3600 + cat.time_utc.dt.minute * 60 + cat.time_utc.dt.second).values / 86400.0
HSI = pd.read_csv(os.path.join(ROOT, "data", "hs_injection_points.csv")).set_index("hs")
ZONE = {"HS2": "S1", "HS3": "S1", "HS8": "S1", "HS1": "S1", "HS4": "S3", "HS5": "S3"}; ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
rng = np.random.default_rng(0)
def dq(v, q):
    if len(v) < 5: return None, None
    b = np.array([np.quantile(rng.choice(v, len(v)), q) for _ in range(2000)]); return float(np.quantile(v, q)), [float(np.quantile(b, 0.05)), float(np.quantile(b, 0.95))]
out = {}
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]); fl = d.flow_meter_f08_lpm.fillna(0).values + d.flow_meter_f10_lmp.fillna(0).values
    tn = d.time_datenum.values; on = fl > 0.5; i0 = int(np.argmax(on)); t0 = tn[i0]
    # first cycle end: first run of off samples lasting > 5 min after i0
    off = ~on; t_end1 = tn[-1]; j = i0
    while j < len(tn):
        if off[j]:
            k = j
            while k < len(tn) and off[k]: k += 1
            if (tn[min(k, len(tn) - 1)] - tn[j]) * 1440 > 5: t_end1 = tn[j]; break
            j = k
        else: j += 1
    xi = HSI.loc[hs, ["x", "y", "z"]].values.astype(float)
    g = cat[cat.hs == hs].copy(); g["t"] = (g.dn - t0) * 86400.0; g["r"] = np.linalg.norm(g[["x", "y", "z"]].values.astype(float) - xi, axis=1)
    g = g[(g.t >= 60) & (g.t <= 8 * 3600)]; s = g[g.r >= 2.0]; s1 = s[s.dn <= t_end1]
    v, v1 = (s.r ** 2 / (4 * np.pi * s.t)).values, (s1.r ** 2 / (4 * np.pi * s1.t)).values
    r = dict(zone=ZONE[hs], t0_datenum=float(t0), cycle1_min=float((t_end1 - t0) * 1440), n_events=int(len(g)), n_used=int(len(s)), n_used_cycle1=int(len(s1)),
             r_max=float(s.r.max()) if len(s) else None)
    for nm, vv in (("all", v), ("cycle1", v1)):
        for q in (0.9, 0.95):
            m, ci = dq(vv, q); r[f"D_{nm}_q{int(q*100)}"] = m; r[f"D_{nm}_q{int(q*100)}_ci90"] = ci
    out[hs] = r
    f = lambda x: "  n/a " if x is None else "%.1e" % x
    print(hs, ZONE[hs], "n", len(g), "used", len(s), "c1", len(s1), "cyc1 %.0f min" % r["cycle1_min"], "| D90 all", f(r["D_all_q90"]), r["D_all_q90_ci90"] and [f(x) for x in r["D_all_q90_ci90"]],
          "| D90 c1", f(r["D_cycle1_q90"]), "| D95 all", f(r["D_all_q95"]))
lg = lambda hss, k: [np.log10(out[h][k]) for h in hss if out[h][k]]
for k in ("D_all_q90", "D_cycle1_q90"):
    out[f"summary_{k}"] = dict(S1_median_log10=float(np.median(lg([h for h in ORDER if ZONE[h] == "S1"], k))), S3_median_log10=float(np.median(lg(["HS4", "HS5"], k))),
                               early_median_log10=float(np.median(lg(ORDER[:3], k))), late_median_log10=float(np.median(lg(ORDER[3:], k))))
    print(k, out[f"summary_{k}"])
json.dump(out, open(OUTF, "x"), indent=1)
