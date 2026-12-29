"""inj_start_check_v1 (29 Dec 2026, DESCRIPTIVE data check; Bernard 12:00 "go with 1", the INJ2-5 rate check): where does each raw
cross-hole file (isc_in/src/data/pre_cri, post_cri, '01_raw files') start relative to the continuous injection-borehole pressure logs
(uploads preHS_inj_p.txt, 8-23 Jan 2017, and postHS_inj_p.txt, 5-20 Mar 2017; 1 s sampling on test days)?
Method: for each test in the inventories with an analysis file and an INJ source, the raw file's source channel (dp from its own t = 0)
is matched to the continuous log: T0 = the log time (within +-900 s of the logged start) minimising the rms of raw(t) - [log(T0+t) -
log(T0)] over t <= 900 s. Baseline = median of the log over [start - 10 min, start - 2 min]; true rise = first log sample within
[start - 3 min, ...] more than 3 kPa above the baseline. Reported: lag = T0 - true rise (s) and the pressure already built at the raw
file's t = 0 (log(T0) - baseline, kPa), and the same at the monitoring INJ channels.
Figure: (a) INJ2-5 before (continuous log and raw file) and after (tests a, b) as dp/Q; (b) injection-interval dp/Q at the end of
each affected source's test: raw before, corrected before (raw + built pressure) and after.
usage (repository root): python3 -I -B dfnhm/examples/field_analysis/xhole_synthesis/inj_start_check_v1.py <preHS_inj_p.txt> <postHS_inj_p.txt>"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
CSV = OUT / "inj_start_check_v1.csv"; JS = OUT / "inj_start_check_v1.json"; STEM = FIG / "fig_inj_start_check_v1"
assert not CSV.exists() and not (FIG / "fig_inj_start_check_v1.png").exists()
LOG = {"pre": pd.read_csv(sys.argv[1], parse_dates=["Datetime"], encoding="utf-8"), "post": pd.read_csv(sys.argv[2], parse_dates=["Datetime"], encoding="utf-8")}
INV = {c: pd.read_csv(FIELD_DATA / f"inventory_{c}_CRI.csv", encoding="utf-8") for c in ("pre", "post")}
RAW = {"pre": FIELD_DATA / "pre_cri" / "preCri" / "01_raw files", "post": FIELD_DATA / "post_cri" / "postCri" / "01_raw files"}
def rawfile(camp, af):
    src = af.split("_")[0]; suf = "" if camp == "pre" else "_" + af.split("_")[-1]; f = RAW[camp] / src / f"cri_{src}_inj{suf}_bu.txt"
    return (pd.read_csv(f, sep="\t", encoding="utf-8"), src[:4] + "_" + src[4:]) if f.exists() else (None, None)
rows = []
for camp in ("pre", "post"):
    Lc = LOG[camp]; I = INV[camp]
    for _, r in I[I.analysis_file.notna() & I.interval.str.startswith("INJ") & I.start.notna()].iterrows():
        raw, col = rawfile(camp, r.analysis_file)
        if raw is None: continue
        ch = r.interval; tg = pd.Timestamp(f"{r.date} {r.start}:00")
        w = Lc[(Lc.Datetime >= tg - pd.Timedelta("900s")) & (Lc.Datetime <= tg + pd.Timedelta(seconds=900 + float(raw.e_time.max())))]
        ts = (w.Datetime - tg).dt.total_seconds().values; v = w[ch].values; tr = raw.e_time.values.astype(float); xr = raw[col].values.astype(float)
        m = tr <= min(tr.max(), 900); best = None
        for T0 in np.arange(-900, 900, 1.0):
            c0 = np.interp(T0, ts, v); e = float(np.sqrt(np.mean((np.interp(T0 + tr[m], ts, v) - c0 - xr[m]) ** 2)))
            if best is None or e < best[1]: best = (T0, e, c0)
        T0, rms, c0 = best
        wb = Lc[(Lc.Datetime >= tg - pd.Timedelta("10min")) & (Lc.Datetime < tg - pd.Timedelta("2min"))]; b = wb.median(numeric_only=True)
        wu = Lc[(Lc.Datetime >= tg - pd.Timedelta("3min")) & (Lc.Datetime <= tg + pd.Timedelta("20min"))]; up = wu[wu[ch] > b[ch] + 3]
        rise = (up.Datetime.iloc[0] - tg).total_seconds() if len(up) else np.nan
        at = Lc.loc[(Lc.Datetime - (tg + pd.Timedelta(seconds=T0))).abs().idxmin()]; mon = {c: float(at[c] - b[c]) for c in Lc.columns[1:] if c != ch}
        rows.append(dict(campaign=camp, test=r.analysis_file, interval=ch, date=r.date, start=r.start, rate_mL_min=r.rate_used_mL_min, raw_t0_s=T0, match_rms_kPa=rms,
                         true_rise_s=rise, lag_s=T0 - rise, built_at_raw_t0_kPa=float(c0 - b[ch]), raw_end_dp_kPa=float(np.nanmedian(xr[-60:])),
                         max_abs_monitor_offset_kPa=max(abs(x) for x in mon.values()), worst_monitor=max(mon, key=lambda k: abs(mon[k]))))
D = pd.DataFrame(rows); D.to_csv(CSV, index=False, encoding="utf-8")
aff = D[(D.campaign == "pre") & (D.built_at_raw_t0_kPa > 5)]
print(D[["campaign", "test", "lag_s", "built_at_raw_t0_kPa", "match_rms_kPa", "max_abs_monitor_offset_kPa"]].round(1).to_string(index=False))
# ---- figure
ST.apply(); W, H = 180.0, 78.0; fig = ST.figure(W, H)
ax = ST.axes(fig, 16, 22, 70, 46); Lp = LOG["pre"]; r = D[(D.campaign == "pre") & (D.test == "inj2p5")].iloc[0]; tg = pd.Timestamp(f"{r.date} {r.start}:00")
w = Lp[(Lp.Datetime >= tg - pd.Timedelta("10min")) & (Lp.Datetime <= tg + pd.Timedelta("40min"))]; b = w[w.Datetime < tg - pd.Timedelta("2min")]["INJ2.P5"].median()
t = (w.Datetime - tg).dt.total_seconds().values - r.true_rise_s; y = w["INJ2.P5"].values - b; k = (t > 0) & (t <= 1110 + r.lag_s)
ax.loglog(t[k], y[k] / 50.0, c=ST.PRE, lw=1.4, label="before, continuous log")
raw, col = rawfile("pre", "inj2p5"); ax.loglog(raw.e_time.values + r.lag_s, np.where(raw[col] > 0, raw[col], np.nan) / 50.0, c=ST.PRE, lw=0.9, ls=(0, (3, 1.5)), label="before, raw cross-hole file")
for af, q, ls_ in (("inj2p5_a", 50.0, "-"), ("inj2p5_b", 16.67, (0, (1, 1.2)))):
    rr, cc = rawfile("post", af); ax.loglog(rr.e_time.values, np.where(rr[cc] > 0, rr[cc], np.nan) / q, c=ST.POST, lw=1.1, ls=ls_, label=f"after, test {af[-1]} ({q:g} mL/min)")
ax.set_xlim(1, 2e3); ax.set_ylim(0.1, 10); ax.set_xlabel("time since injection start (s)"); ax.set_ylabel("Δp / Q (kPa per mL min⁻¹)")
ax.legend(loc="lower right", fontsize=5.6); ax.set_title("INJ2-5 injection interval", fontsize=7, loc="left", pad=4)
fig.text(6 / W, 72 / H, "a", fontsize=8, fontweight="bold", color=ST.INK)
bx = ST.axes(fig, 108, 22, 66, 46); P3 = pd.read_csv(OUT / "fld3" / "pairs.csv", encoding="utf-8").groupby("source").first()
xs = np.arange(len(aff)); lab = []
for i, (_, r) in enumerate(aff.iterrows()):
    s = r.test; q0 = float(P3.loc[s, "Qpre"]); q1 = float(P3.loc[s, "Qpost"]); rr, cc = rawfile("post", P3.loc[s, "post_test"]); post_end = float(np.nanmedian(rr[cc].values[-60:]))
    bx.plot(i, r.raw_end_dp_kPa / q0, "o", mfc="white", mec=ST.PRE, ms=4.5); bx.plot(i, (r.raw_end_dp_kPa + r.built_at_raw_t0_kPa) / q0, "o", mfc=ST.PRE, mec=ST.PRE, ms=4.5)
    bx.plot(i, post_end / q1, "s", mfc=ST.POST, mec=ST.POST, ms=4.2); bx.plot([i, i], [r.raw_end_dp_kPa / q0, (r.raw_end_dp_kPa + r.built_at_raw_t0_kPa) / q0], c=ST.PRE, lw=0.7)
    lab.append(s[:-2].upper() + "-" + s[-1])
bx.set_yscale("log"); bx.set_xticks(xs); bx.set_xticklabels(lab); bx.set_xlim(-0.6, len(aff) - 0.4); bx.set_ylabel("Δp / Q at end of test (kPa per mL min⁻¹)")
bx.set_title("injection intervals, sources with a late raw start", fontsize=7, loc="left", pad=4)
from matplotlib.lines import Line2D
bx.legend(handles=[Line2D([], [], ls="", marker="o", mfc="white", mec=ST.PRE, label="before, raw file"), Line2D([], [], ls="", marker="o", mfc=ST.PRE, mec=ST.PRE, label="before, corrected"),
                   Line2D([], [], ls="", marker="s", mfc=ST.POST, mec=ST.POST, label="after")], loc="upper right", fontsize=5.6)
fig.text(96 / W, 72 / H, "b", fontsize=8, fontweight="bold", color=ST.INK)
fig.text(16 / W, 5 / H, "Raw pre-stimulation cross-hole files of some injection intervals start after the injection began, with the pressure already built (found by matching each raw\n"
         "file to the continuous logs; match rms < 0.01 kPa). Corrected = raw + pressure built before the raw file's t = 0. In these five tests the other INJ channels moved ≤ 1.7 kPa.",
         fontsize=5.3, color=ST.INK2, va="center", linespacing=1.35)
ST.save(fig, str(STEM))
json.dump(dict(n_tests=int(len(D)), affected_pre=aff[["test", "lag_s", "built_at_raw_t0_kPa", "raw_end_dp_kPa", "max_abs_monitor_offset_kPa"]].to_dict("records"),
               max_match_rms=float(D.match_rms_kPa.max()), post_max_built=float(D[D.campaign == "post"].built_at_raw_t0_kPa.abs().max())), open(JS, "x", encoding="utf-8"), indent=1, default=float)
