"""fig_xh_prepost_c1_v3 (2 Jan 2027; Bernard 16:14: show the fitted time range primarily, grey out the other times) = v2 with each
curve coloured only inside the registered fit window of its test (out/windows/pairs.csv ton-tend, where usable) and grey elsewhere; window bars at
the top of each panel (model curves use the field window of the same test). fig_xh_prepost_c1_v2 (2 Jan 2027) = v1 with the panel grid inside the page (v1's fifth column was cut), y from 1e-4 (the field is noise
below that; v1 went to 1e-13), labels above the panels. fig_xh_prepost_c1_v1 (2 Jan 2027, DESCRIPTIVE; Bernard 16:02 "show pre and post cross-hole responses, data and model"): for one source of
the repeat (pre/post) cross-hole tests, one log-log panel per interval that responded in the pre or the post field test: field pressure change
per unit rate, pre and post, and the model (v16u10, C1) in pre' and after HS1, network 27 and the 10-90 % range over 9 networks.
Field: raw 1 Hz records (preCri.zip / postCri.zip, folder 01_raw files, read with fld3.load from FLD3_RAW), the post test of the FLD3
amendment-1 plan; processed as windows_lib.process (60 s running median, baseline = median over t <= 10 s, divided by the rate Qpre / Qpost
of out/windows/pairs.csv, median in 0.05-decade time bins up to t*). INJ1-1 pre: the amendment-1 record (t = 0 at the pressure onset) was cut
from the continuous logs, which are not in this workspace; the original record starts 60 s after the onset, so it is drawn with t + 60 s and
its baseline is the level 60 s after the onset (early-time values are too low at the nearest intervals).
Model: out/xh_prepost_c1_v1 (dp / q with the model's rates).
usage: FLD3_RAW=<extracted raw tree> python3 -I -B fig_xh_prepost_c1_v1.py --source inj1p1 -> figures_out/paper/fig_xh_prepost_<source>_c1_v1.png"""
import os, sys, json, argparse, numpy as np, pandas as pd
from pathlib import Path
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; O = EX / "out"
sys.path[:0] = [str(EX / "field_analysis"), str(EX)]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import isc_style as ST
import fld3 as F3
ap = argparse.ArgumentParser(); ap.add_argument("--source", default="inj1p1"); A = ap.parse_args(); SRC = A.source
PLAN = {"inj1p1": "inj1p1_d", "inj2p4": "inj2p4_b"}   # post tests of the FLD3 amendment-1 plan (out/fld3_a1/run.log)
P = pd.read_csv(O / "windows" / "pairs.csv", encoding="utf-8"); P = P[P.source == SRC]
Z = np.load(O / "xh_prepost_c1_v1" / "curves.npz", allow_pickle=False); SM = json.loads((O / "xh_prepost_c1_v1" / "summary.json").read_text(encoding="utf-8"))
NETS = SM["networks"]; assert SRC in SM["sources"]
OBS = [o for o in P[(P.pre_class == "RESPONDS") | (P.post_class == "RESPONDS")].obs if f"27|pre|{SRC}|{o}" in Z.files]
tstar = float(P.tstar.iloc[0]); Qf = {"pre": float(P.Qpre.iloc[0]), "post": float(P.Qpost.iloc[0])}
rmed = lambda x, n: pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def field(camp, o):
    D = F3.load(camp, SRC, "pre" if camp == "pre" else PLAN[SRC])
    if o not in D: return None
    t, x = D[o]; m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m]))
    if SRC == "inj1p1" and camp == "pre": t = t + 60.0
    s = rmed(x, 60); p = (s - np.median(s[t <= t.min() + 10])) / Qf[camp]
    tt, pp = t[t > 0], p[t > 0]; e = 10 ** np.arange(0, np.log10(tstar) + 0.05, 0.05); k = np.digitize(tt, e)
    tb = np.array([np.exp(np.mean(np.log(tt[k == i]))) for i in np.unique(k)]); pb = np.array([np.median(pp[k == i]) for i in np.unique(k)])
    return tb, pb
def model(tag, o):
    t = Z[f"27|{tag}|{SRC}|t"]; Y = np.array([Z[f"{sd}|{tag}|{SRC}|{o}"] / float(Z[f"{sd}|{tag}|{SRC}|q"]) for sd in NETS])
    return t, Y[NETS.index(27)], np.nanpercentile(Y, 10, 0), np.nanpercentile(Y, 90, 0)
FD = {(c, o): field(c, o) for c in ("pre", "post") for o in OBS}; MD = {(c, o): model(c, o) for c in ("pre", "post") for o in OBS}
cls = {r.obs: (r.pre_class, r.post_class, r.fld3) for r in P.itertuples()}
GREY = "#b8b8b8"
WIN = {}   # registered boundary-free fit window [ton, tend] of out/windows/pairs.csv where usable; otherwise none (curve grey)
for r in P.itertuples():
    for c in ("pre", "post"):
        u = getattr(r, f"usable_{c}"); a_, b_ = getattr(r, f"ton_{c}"), getattr(r, f"tend_{c}")
        WIN[(c, r.obs)] = (float(a_), float(b_)) if (u is True or u == "True") and np.isfinite(a_) and np.isfinite(b_) else (np.nan, np.nan)
print("windows", {f"{c}:{o}": tuple(round(v) if np.isfinite(v) else None for v in WIN[(c, o)]) for o in OBS for c in ("pre", "post")})
vals = np.concatenate([v[1][v[1] > 0] for v in FD.values() if v is not None] + [v[1][v[1] > 0] for v in MD.values()])
YL = (1e-4, 10 ** (np.ceil(np.log10(vals.max()) + 0.05) + 0.5))   # v3: room for the window bars
print(SRC, "observers", OBS, "Q field", Qf, "model rates", SM["rates_q0_q1_tstar"][SRC], "ylim", YL)
for o in OBS:
    f0, f1 = FD[("pre", o)], FD[("post", o)]; m0, m1 = MD[("pre", o)], MD[("post", o)]
    late = lambda tb, pb: float(np.median(pb[tb >= 0.5 * tstar])) if tb is not None else np.nan
    print(o, cls[o][2], "late dp/Q field pre/post", round(late(*f0) if f0 else np.nan, 4), round(late(*f1) if f1 else np.nan, 4),
          "model27 pre/post", round(late(m0[0], m0[1]), 4), round(late(m1[0], m1[1]), 4))
ST.apply(); NC = 5; NR = int(np.ceil(len(OBS) / NC)); pw, ph, gx, gy = 29.0, 24.0, 4.5, 11.0; WF = 183; HF = 22 + NR * (ph + gy) + 8
fig = ST.figure(WF, HF); lab = lambda w: w.upper()[:4] + "-" + w[-1]
TXT = {"both": "responds pre and post", "gained": "added response", "not determinable": "one test not determinable", "neither": "no response"}
for k, o in enumerate(OBS):
    r_, c_ = divmod(k, NC); ax = ST.axes(fig, 14 + c_ * (pw + gx), HF - 20 - (r_ + 1) * ph - r_ * gy, pw, ph); ax.set_xscale("log"); ax.set_yscale("log")
    for c, col in (("pre", ST.PRE), ("post", ST.POST)):
        a_, b_ = WIN[(c, o)]; inw = (lambda tt: (tt >= a_) & (tt <= b_)) if np.isfinite(a_) else (lambda tt: np.zeros_like(tt, bool))
        t, y27, lo, hi = MD[(c, o)]; ok = hi > 0; y27 = np.where(y27 > 0, y27, np.nan)
        ax.fill_between(t[ok], np.clip(lo[ok], YL[0], None), hi[ok], color=GREY, alpha=0.18, lw=0)
        ax.plot(t, y27, color=GREY, lw=0.7, ls=(0, (3, 1.5)))
        w = ok & inw(t)
        if w.any(): ax.fill_between(t[w], np.clip(lo[w], YL[0], None), hi[w], color=col, alpha=0.16, lw=0); ax.plot(t[inw(t)], y27[inw(t)], color=col, lw=1.0, ls=(0, (3, 1.5)))
        f = FD[(c, o)]
        if f is not None:
            fy = np.where(f[1] > 0, f[1], np.nan); ax.plot(f[0], fy, color=GREY, lw=0.8); m_ = inw(f[0])
            if m_.any(): ax.plot(f[0][m_], fy[m_], color=col, lw=1.4)
        if np.isfinite(a_): ax.plot([a_, b_], [YL[1] / 10 ** (0.12 if c == "pre" else 0.32)] * 2, color=col, lw=2.2, solid_capstyle="butt")
    ax.set_xlim(1, tstar); ax.set_ylim(*YL); ax.tick_params(labelsize=5.2, which="both")
    if c_ != 0: ax.set_yticklabels([])
    if r_ != NR - 1 and k + NC < len(OBS): ax.set_xticklabels([])
    ax.text(0.0, 1.16, lab(o), transform=ax.transAxes, ha="left", va="bottom", fontsize=6.0, color=ST.INK)
    ax.text(0.0, 1.03, TXT.get(cls[o][2], cls[o][2]), transform=ax.transAxes, ha="left", va="bottom", fontsize=4.8, color=ST.POST if cls[o][2] == "gained" else ST.INK2)
fig.text((14 + 2.5 * pw + 2 * gx) / WF, 3.0 / HF, "time since injection start (s)", ha="center", va="bottom", fontsize=6.3)
fig.text(3.0 / WF, (HF - 16 - NR * (ph + gy) / 2) / HF, f"pressure change per unit rate (kPa per mL/min)", rotation=90, ha="left", va="center", fontsize=6.3)
h_ = [Line2D([], [], color=ST.PRE, lw=1.2, label="field, pre"), Line2D([], [], color=ST.POST, lw=1.2, label="field, post"),
      Line2D([], [], color=ST.PRE, lw=0.9, ls=(0, (3, 1.5)), label="model pre\u2032, network 27"), Line2D([], [], color=ST.POST, lw=0.9, ls=(0, (3, 1.5)), label="model after HS1, network 27"),
      plt.Rectangle((0, 0), 1, 1, fc=ST.INK2, alpha=0.2, lw=0, label="model, 10\u201390 % of 9 networks"),
      Line2D([], [], color=ST.INK, lw=2.2, solid_capstyle="butt", label="fit window (pre upper, post lower)"), Line2D([], [], color=GREY, lw=1.0, label="outside the fit window")]
fig.legend(handles=h_, loc="upper left", bbox_to_anchor=(14 / WF, (HF - 3.0) / HF), ncol=3, fontsize=5.6, handletextpad=0.4, columnspacing=1.2, borderaxespad=0)
fig.text((WF - 4) / WF, (HF - 3.0) / HF, f"source {lab(SRC)}; Q pre {Qf['pre']:g}, post {Qf['post']:g} mL/min", ha="right", va="top", fontsize=5.8, color=ST.INK)
# Shows: Repeat cross-hole test from the source: field and model pressure change per unit rate vs time, log-log, one panel per responding interval, pre (blue) and post (red); field solid, model network 27 dashed with the 10-90 % band over 9 networks.
# Changed: curves coloured only inside the fit window of their test, grey outside; window bars; legend entries for both.
# Methods:
# 1. Field: raw 1 Hz records of the pre and post tests (post test per the FLD3 amendment-1 plan), 60 s running median, baseline = median of the first 10 s, divided by the test rate, median in 0.05-decade bins up to t*.
# 2. INJ1-1 pre only: original record, which starts 60 s after the pressure onset; drawn at t + 60 s with its baseline at that time (the amendment-1 recut needs logs not in this workspace).
# 3. Model: v16u10 at C1, states pre' and after HS1 (scen_gk9_v30_seq), transient response to the model's pre and post rates (TR-BDF2, QC gated), divided by the rate; network 27 and the 10-90 % range over 9 networks.
# 4. Fit window: the registered boundary-free window [onset, end] of windows.py (out/windows/pairs.csv), only where marked usable; the model is shown in colour over the same field window.
# 5. Intervals shown: those the field classed as responding in the pre or the post test; label = field class change.
ST.save(fig, str(ROOT / "figures_out" / "paper" / f"fig_xh_prepost_{SRC}_c1_v3"))
