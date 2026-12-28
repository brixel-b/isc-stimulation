"""fig_slowdown_prp1p2_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 12:41): the one solid slower cross-hole response, INJ2-4 -> PRP1-2, from the raw records.
a: INJ2-4 -> PRP1-2, pre (FS_CRI, 20 Jan 2017) and post a (SW_CRI, 13 Mar) and post b (FS_CRI, 16 Mar); dp/q (kPa per mL/min, rolling median 60 s,
   baseline t <= 10 s, as onset.py) vs log t, threshold theta and onsets (onset.py rule, K = 3, hold 60 s).
b: the reverse direction PRP1-2 -> INJ2-4 (pre, post 8 Mar): earlier after stimulation (reciprocity broken).
c: for contrast, INJ2-4 -> INJ1-2 from the same tests: much earlier and larger after stimulation.
usage (from dfnhm/examples): python3 field_analysis/onset/fig_slowdown_prp1p2_v1.py"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
os.chdir(EX); sys.path[:0] = [EX, os.path.join(EX, "field_analysis")]; os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
import fld3 as F3, isc_style as ST
ON = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")).set_index(["source", "obs"]); P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")).set_index(["source", "obs"])
def rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def curve(camp, src, test, ob, Q, tmax):
    t, x = F3.load(camp, src, test)[ob]; m = (t <= tmax) & (t > 0); x = np.nan_to_num(x, nan=np.nanmedian(x)); s = rmed(x, 60); s = s - np.median(s[t <= 10]); return t[m], s[m] / Q
def onset(t, p, th):
    a = (p > th).astype(int); c = np.convolve(a, np.ones(60, int), "valid"); j = np.where(c == 60)[0]; return float(t[j[0]]) if len(j) else np.nan
ST.apply(); INK, GREY = "#222222", "#9a9a9a"; CPRE, CPA, CPB = "#555555", "#56B4E9", "#0072B2"
fig = ST.figure(180, 68); axs = [ST.axes(fig, 13 + i * 57, 14, 44, 40) for i in range(3)]
PAN = [("inj2p4", "prp1p2", "INJ2-4 → PRP1-2 (slower)", True), ("prp1p2", "inj2p4", "PRP1-2 → INJ2-4 (reverse)", False), ("inj2p4", "inj1p2", "INJ2-4 → INJ1-2 (contrast)", True)]
for ax, (src, ob, title, two) in zip(axs, PAN):
    o, p = ON.loc[(src, ob)], P.loc[(src, ob)]; th = o.theta; tmax = 6000.0
    lines = [("pre", src, src, o.Qpre, CPRE, "pre (Jan 2017)")]
    if two: lines += [("post", src, f"{src}_b", o.Qpost, CPB, "post, 16 Mar"), ("post", src, f"{src}_a", o.Qpost, CPA, "post, 13 Mar (21 min)")]
    else: lines += [("post", src, p.post_test, o.Qpost, CPB, "post, 8 Mar")]
    ymax = 0
    for camp, s_, test, Q, col, lab in lines:
        t, y = curve(camp, s_, test, ob, Q, tmax); ax.plot(t, y, c=col, lw=0.9 if col != CPA else 0.8, ls='-' if col != CPA else (0, (3, 1.5)), label=lab, zorder=3 if col == CPA else 2); ymax = max(ymax, np.nanmax(y))
        to = onset(t, y, th)
        if np.isfinite(to): ax.plot([to, to], [0, th], c=col, lw=0.8, ls=":"); ax.plot(to, th, marker="o", ms=3.2, mfc="white", mec=col, mew=0.8, zorder=5)
    ax.axhline(th, c=GREY, lw=0.6, ls="--"); ax.set_xscale("log"); ax.set_xlim(5, tmax); ax.set_ylim(-0.04 * ymax, 1.08 * ymax)
    ax.set_xlabel("time since injection start (s)"); ax.set_title(f"{title}\nΔlog onset {o.dlog_ton:+.2f}", fontsize=6.6); ax.tick_params(labelsize=6)
    ax.legend(loc="upper left", fontsize=5.5, frameon=False, handlelength=1.4)
axs[0].set_ylabel("dp / q (kPa per mL/min)")
for i, ax in enumerate(axs): ST.letter(ax, "abc"[i], dx_mm=-9)
fig.text(0.5, 1.5 / 68, "dashed: onset threshold θ = 3σ/q; circles: onsets (dp/q above θ for 60 s); rolling median 60 s; Δlog onset = log(t_pre / t_post), negative = slower",
         ha="center", va="bottom", fontsize=5.6, color=INK)
ST.save(fig, os.path.join(os.environ.get("XHM_DRYDIR") or os.path.join(ROOT, "figures_out", "paper"), "fig_slowdown_prp1p2_v1")); plt.close(fig)
