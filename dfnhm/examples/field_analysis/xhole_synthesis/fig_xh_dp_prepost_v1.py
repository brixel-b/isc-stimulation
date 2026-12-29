"""fig_xh_dp_prepost_v1 (29 Dec 2026, DESCRIPTIVE, display only; Bernard 09:21): measured pressure change dp before and after stimulation at
the injection interval and at every monitoring interval, for the repeat (pre/post) cross-hole tests from INJ1-1, INJ1-4, INJ2-4, INJ1-5 and
INJ2-5. One figure per source (injection panel + 17 monitoring panels).
Inputs: raw 1 Hz records (isc_in/src/data/pre_cri, post_cri; e_time from injection start, dp in kPa), and the pre/post test pairing, rates and
3-sigma response classes of FLD3 (out/fld3/pairs.csv, fld3-results-2026-12-12, amendment 1 classes).
Display: 31 s centred running median, decimated in log time; values <= 0 not drawn (log axis). Monitoring panels share the y range
0.3-100 kPa; y tick labels on the leftmost monitoring panel of each row. Where the post rate differs from the pre rate (INJ1-1: 200 vs 50 mL/min) the post curve is scaled to the pre rate
(dp x Qpre/Qpost, linearity assumed) and the raw post curve is drawn thin.
usage (repository root): python3 -I -B dfnhm/examples/field_analysis/xhole_synthesis/fig_xh_dp_prepost_v1.py"""
import sys, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
RAW = {"pre": FIELD_DATA / "pre_cri" / "preCri" / "01_raw files", "post": FIELD_DATA / "post_cri" / "postCri" / "01_raw files"}
SRCS = ["inj1p1", "inj1p4", "inj2p4", "inj1p5", "inj2p5"]
ZONE = {"inj1p1": " (S1.2)", "inj1p4": " (S3.1)", "inj1p5": " (S1.0)"}
P = pd.read_csv(OUT / "fld3" / "pairs.csv", encoding="utf-8"); P = P[P.source.isin(SRCS)]
nm = lambda k: k[:-2].upper() + "-" + k[-1]
CLS = {"both": "responds before and after", "gained": "added response", "lost": "lost response", "neither": "no response", "not determinable": "not determinable"}
ORDER = ["both", "gained", "lost", "neither", "not determinable"]
for s in SRCS:
    assert not (FIG / f"fig_xh_dp_prepost_{s}_v1.png").exists()


def load(camp, src, test):
    suf = "" if camp == "pre" else "_" + test.split("_")[-1]; D = {}
    for kind in ("inj", "mon"):
        f = RAW[camp] / src / f"cri_{src}_{kind}{suf}_bu.txt"
        if f.exists():
            d = pd.read_csv(f, sep="\t", encoding="utf-8"); t = d.e_time.values.astype(float)
            for c in d.columns[1:]: D[c.replace("_", "")] = (t, d[c].values.astype(float))
    return D


def smooth(t, x):
    m = pd.Series(x).rolling(31, center=True, min_periods=1).median().values; tb = np.unique(np.round(np.geomspace(1, max(t.max(), 2), 160)))
    i = np.clip(np.searchsorted(t, tb), 0, len(t) - 1); y = m[i].copy(); y[y <= 0] = np.nan; return t[i], y


SUMMARY = []
ST.apply()
for src in SRCS:
    Q = P[P.source == src].copy(); Q["o"] = Q.class_3.map({c: i for i, c in enumerate(ORDER)}); Q = Q.sort_values(["o", "obs"])
    qpre, qpost, post_test = float(Q.Qpre.iloc[0]), float(Q.Qpost.iloc[0]), Q.post_test.iloc[0]; f = qpre / qpost
    D = {"pre": load("pre", src, None), "post": load("post", src, post_test)}
    panels = [src] + Q.obs.tolist(); NC = 6; NR = int(np.ceil(len(panels) / NC))
    W = 180.0; pw, ph = 23.5, 21.0; gx, gy = 2.2, 10.5; x0, ytop = 13.0, 9.0; xg = 7.5; bot = 21.0; H = ytop + NR * (ph + gy) + bot
    fig = ST.figure(W, H)
    for k, ch in enumerate(panels):
        r, c = divmod(k, NC); ax = ST.axes(fig, x0 + c * (pw + gx) + (xg if c else 0), H - ytop - (r + 1) * (ph + gy) + gy - 3.0, pw, ph)
        for camp, col, lw in (("pre", ST.PRE, 1.0), ("post", ST.POST, 1.0)):
            if ch not in D[camp]: continue
            t, x = D[camp][ch]; ts, y = smooth(t, x)
            if camp == "post" and abs(f - 1) > 1e-6:
                ax.loglog(ts, y, c=col, lw=0.5, alpha=0.45); y = y * f
            ax.loglog(ts, y, c=col, lw=lw)
            SUMMARY.append(dict(source=src, channel=ch, campaign=camp, dp_end_kPa=float(np.nanmedian(x[-60:])), t_end_s=float(t.max())))
        ax.set_xlim(1, 3e5)
        if ch != src: ax.set_ylim(0.3, 100)
        if ch != src and not (c == 0 or (r == 0 and c == 1)): ax.set_yticklabels([])
        ax.xaxis.set_major_locator(plt.LogLocator(base=10, numticks=6)); ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.yaxis.set_major_locator(plt.LogLocator(base=10, numticks=5)); ax.yaxis.set_minor_formatter(plt.NullFormatter())
        ax.tick_params(labelsize=5.2)
        for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(1.1 if ch == src else 0.6)
        if r < NR - 1 and k + NC < len(panels): ax.set_xticklabels([])
        if ch == src:
            ttl, sub = f"{nm(src)}{ZONE.get(src, '')}, injection", ""
        else:
            row = Q[Q.obs == ch].iloc[0]; ttl, sub = nm(ch), CLS[row.class_3]
        fig.text(ax.get_position().x0, ax.get_position().y1 + 3.6 / H, ttl, fontsize=6.0, fontweight="bold" if ch == src else "normal", color=ST.INK, va="bottom")
        if sub: fig.text(ax.get_position().x0, ax.get_position().y1 + 0.6 / H, sub, fontsize=5.2, color=ST.INK2, va="bottom")
        if ch != src and row.class_3 in ("neither", "not determinable"): ax.set_facecolor("#f6f6f6")
    fig.text((x0 + xg + 2.5 * (pw + gx) + pw / 2) / W, 13.5 / H, "time since injection start (s)", fontsize=6.8, ha="center", va="center", color=ST.INK)
    fig.text(4.0 / W, (bot + (H - ytop - bot) / 2) / H, "pressure change Δp (kPa)", fontsize=6.8, rotation=90, ha="center", va="center", color=ST.INK)
    rate = (f"Q {qpre:g} mL/min before and after" if abs(f - 1) < 1e-6 else
            f"Q {qpre:g} mL/min before, {qpost:g} after; after curve scaled to the before rate (×{f:g}, linearity assumed), raw after curve thin")
    fig.text(x0 / W, 5.5 / H, f"Blue: before (pre-stimulation test); red: after ({post_test}). {rate}.\n"
             "31 s running median; Δp ≤ 0 not drawn. Response classes: FLD3 (3σ). Grey panels: no response or not determinable. Monitoring panels share the y range.",
             fontsize=5.3, color=ST.INK2, va="center", linespacing=1.35)
    ST.save(fig, str(FIG / f"fig_xh_dp_prepost_{src}_v1"))
    plt.close(fig)
out = OUT / "xh_dp_prepost_v1.csv"; assert not out.exists(); pd.DataFrame(SUMMARY).to_csv(out, index=False, encoding="utf-8")
print(pd.DataFrame(SUMMARY).groupby(["source", "campaign"]).t_end_s.max().unstack())
