"""fig_bnd_windows_v4 (30 Dec 2026; effect figure only: v3 threshold label still touched an INJ1-1 error bar, shortened to "0.02". v3 note follows: v2 still had the example annotation over the curves in panel c and the threshold label over INJ1-4 data: moved to empty corners. v2 note follows: v1 drew the example panels with y axes down to the model's very early values and annotations over the curves, and the effect panel's threshold label on data: v2 redraws the example and effect figures only (bars and CSV stay v1); DESCRIPTIVE figures; Bernard 00:31 "prepare 2-3 figures to illustrate the problem with boundary conditions and the
calibration and fitting windows"). Three figures, display only, from existing outputs:
 (1) fig_bnd_window_example_v1: one pair per source (INJ1-1, INJ1-4, INJ2-4; the most affected usable before-stimulation window), field dp/Q and its
     log-derivative with the model's closed-edge (out/xh_curves_v1, model of record) and drained-edge (out/bnd1) curves (median of the 9 field-like
     networks, state pre'), the registered fit window (out/windows/pairs.csv), and t_b = first time the two model curves differ by more than 0.02 log10.
 (2) fig_bnd_window_bars_v1: every usable fit window of the three sources (before and after) on a log-time axis, the part after t_b highlighted.
 (3) fig_bnd_window_effect_v1: largest |log10(drained / closed)| inside each window (out/bnd_checks_v1/window_check.csv; median and 10-90 % over
     networks) against the 0.02 threshold set in bnd_checks_v1, and the share of each window (in log time) after t_b.
usage (repository root): python3 -I -B dfnhm/examples/field_analysis/xhole_synthesis/fig_bnd_windows_v1.py"""
import sys, glob, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
STEMS = {k: FIG / f"fig_bnd_window_{k}_v4" for k in ("effect",)}; CSV = OUT / "bnd_windows_fig_v4_unused.csv"
for s in STEMS.values(): assert not Path(str(s) + ".png").exists()
SRCS = ["inj1p1", "inj1p4", "inj2p4"]; MS = {"pre": "pre", "post": "GK9o2m"}; TOL = 0.02; CB = "#e08214"   # drained-edge colour (orange), closed = grey
nm = lambda k: k[:-2].upper() + "-" + k[-1]
A = {int(Path(f).stem[1:]): np.load(f) for f in sorted(glob.glob(str(OUT / "xh_curves_v1" / "c*.npz")))}
B = {int(Path(f).stem[1:]): np.load(f) for f in sorted(glob.glob(str(OUT / "bnd1" / "c*.npz")))}; SEEDS = sorted(set(A) & set(B)); assert len(SEEDS) == 9
W = pd.read_csv(OUT / "windows" / "pairs.csv"); WC = pd.read_csv(OUT / "bnd_checks_v1" / "window_check.csv")
RAW = {"pre": FIELD_DATA / "pre_cri" / "preCri" / "01_raw files", "post": FIELD_DATA / "post_cri" / "postCri" / "01_raw files"}; CORR = FIELD_DATA / "pre_cri_corr_v1"


def curve(Cd, sd, st, src, ch):
    z = Cd[sd]; k = f"{st}|{src}|{ch}"
    if k not in z: return None, None
    return np.asarray(z[f"{st}|{src}|t"], float), np.asarray(z[k], float) / float(z[f"{st}|{src}|q_mL_min"])


def tb_of(st, src, ch):
    out = []
    for sd in SEEDS:
        ta, ya = curve(A, sd, st, src, ch); tb, yb = curve(B, sd, st, src, ch)
        if ta is None or tb is None: continue
        yb = np.interp(np.log(ta), np.log(tb), yb); ok = (ya > 0) & (yb > 0); d = np.abs(np.log10(yb[ok] / ya[ok])); t = ta[ok]
        k = np.flatnonzero(d > TOL); out.append(t[k[0]] if len(k) else np.inf)
    return float(np.median(out)) if out else np.nan


def med_curve(Cd, st, src, ch):
    Y = []; t0 = None
    for sd in SEEDS:
        t, y = curve(Cd, sd, st, src, ch)
        if t is None: continue
        t0 = t if t0 is None else t0; Y.append(np.interp(np.log(t0), np.log(t), y))
    return (t0, np.median(Y, axis=0)) if Y else (None, None)


def dlog(t, y, L=0.2):   # Bourdet-type derivative d y / d ln t on a log grid, window L in log10
    g = np.geomspace(max(t[t > 0].min(), 1), t.max(), 120); yy = np.interp(np.log(g), np.log(t), y); lg = np.log10(g); d = np.full_like(g, np.nan)
    for i in range(len(g)):
        lo, hi = np.searchsorted(lg, lg[i] - L), np.searchsorted(lg, lg[i] + L) - 1
        if hi > lo: d[i] = (yy[hi] - yy[lo]) / ((lg[hi] - lg[lo]) * np.log(10))
    return g, d


def field(camp, src, ch, test=None):
    suf = "" if camp == "pre" else "_" + str(test).split("_")[-1]
    for kind in ("mon", "inj"):
        f = (CORR if (camp == "pre" and (CORR / src).exists()) else RAW[camp]) / src / f"cri_{src}_{kind}{suf}_bu.txt"
        if f.exists():
            d = pd.read_csv(f, sep="\t", encoding="utf-8"); cols = {c.replace("_", ""): c for c in d.columns[1:]}
            if ch in cols:
                t = d.e_time.values.astype(float); x = pd.Series(d[cols[ch]].values.astype(float)).rolling(31, center=True, min_periods=1).median().values
                ok = (t > 0) & (x > 0); return t[ok], x[ok]
    return None, None


# ---------------- window table
rows = []
for (src, obs, ep), g in WC.groupby(["source", "obs", "epoch"]):
    w = W[(W.source == src) & (W.obs == obs)].iloc[0]; t0, t1 = float(w[f"ton_{ep}"]), float(w[f"tend_{ep}"]); tb = tb_of(MS[ep], src, obs)
    share = float(np.clip((np.log10(t1) - np.log10(max(t0, tb))) / (np.log10(t1) - np.log10(t0)), 0, 1)) if np.isfinite(tb) else 0.0
    rows.append(dict(source=src, obs=obs, epoch=ep, t0=t0, t1=t1, t_b=tb, share_after_tb=share, field_boundary=bool(w[f"boundary_{ep}"]) if pd.notna(w[f"boundary_{ep}"]) else False,
                     dlog_med=float(g.max_abs_dlog.median()), dlog_p10=float(g.max_abs_dlog.quantile(0.1)), dlog_p90=float(g.max_abs_dlog.quantile(0.9))))
T = pd.DataFrame(rows)
print(T.groupby(["source", "epoch"]).agg(n=("obs", "size"), dlog_med=("dlog_med", "median"), share=("share_after_tb", "median"), above=("dlog_med", lambda x: int((x > TOL).sum()))).round(3).to_string())
print("all: n", len(T), "above 0.02:", int((T.dlog_med > TOL).sum()), "median share after t_b %.2f" % T.share_after_tb.median())
ST.apply()
# ---------------- figure 3: effect size per window
fig = ST.figure(150, 62); a1 = ST.axes(fig, 18, 14, 58, 40); a2 = ST.axes(fig, 90, 14, 52, 40)
groups = [(s, e) for s in SRCS for e in ("pre", "post")]; xl = []
for k, (s, e) in enumerate(groups):
    g = T[(T.source == s) & (T.epoch == e)]; col = ST.PRE if e == "pre" else ST.POST; xs = k + np.linspace(-0.25, 0.25, max(len(g), 1))[: len(g)]
    a1.vlines(xs, g.dlog_p10, g.dlog_p90, color=col, lw=0.6, alpha=0.6); a1.plot(xs, g.dlog_med, "o", ms=2.8, mfc=col, mec="white", mew=0.3)
    a2.plot(xs, 100 * g.share_after_tb, "o", ms=2.8, mfc=col, mec="white", mew=0.3)
    if len(g): a1.plot([k - 0.3, k + 0.3], [g.dlog_med.median()] * 2, c=ST.INK, lw=1.2); a2.plot([k - 0.3, k + 0.3], [100 * g.share_after_tb.median()] * 2, c=ST.INK, lw=1.2)
    xl.append(f"{nm(s)}\n{'before' if e == 'pre' else 'after'}")
a1.axhline(TOL, c=ST.INK2, lw=0.7, ls="--"); a1.text(-0.55, TOL / 1.12, "0.02", fontsize=5.6, color=ST.INK2, ha="left", va="top")
a1.set_yscale("log"); a1.set_ylim(0.001, 2); a1.set_ylabel("largest |log₁₀(drained / closed)|\nin fit window")
a2.set_ylim(-3, 103); a2.set_ylabel("share of window after t$_b$ (%)")
for a in (a1, a2):
    a.set_xticks(range(len(groups))); a.set_xticklabels(xl, fontsize=5.6); a.set_xlim(-0.6, len(groups) - 0.4)
    for s_ in ("top", "right"): a.spines[s_].set_visible(False)
ST.letter(a1, "a"); ST.letter(a2, "b", dx_mm=-13)
# Shows: Boundary effect per fit window by source and epoch: (a) largest log10 difference drained vs closed, (b) share after t_b. INJ1-1 before median 0.49 log and 52 %; others 0.01-0.07 log, <= 13 %.
# Changed: threshold label shortened to 0.02 so it clears the INJ1-1 error bars.
# Methods:
# 1. (a) out/bnd_checks_v1/window_check.csv: per window and network the largest |log10(dp_drained/dp_closed)| inside the window; dots = median over 9 networks, lines = 10-90 %.
# 2. (b) share of the window, in log time, after t_b (median t_b over networks); black ticks = medians per group.
ST.save(fig, str(STEMS["effect"])); plt.close(fig)
