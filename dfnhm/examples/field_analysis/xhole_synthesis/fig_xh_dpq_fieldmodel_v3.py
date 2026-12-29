"""fig_xh_dpq_fieldmodel_v3 (29 Dec 2026, Bernard 12:27: v2 with the corrected pre-stimulation records of isc_in/src/data/pre_cri_corr_v1 (INJ1-1, INJ1-4; pre_cri_corr_v1.py) and the drained-edge model curves of out/bnd1 (bnd1 adopted the drained edge for late-time and amplitude comparisons)).
fig_xh_dpq_fieldmodel_v2 (29 Dec 2026, Bernard 09:44: v1 for INJ1-1, INJ1-4, INJ2-4 only, as dp/Q; DESCRIPTIVE, display only; Bernard 09:27): measured vs simulated pressure change before and after
stimulation, injection interval and every monitoring interval, for the repeat cross-hole tests from INJ1-1, INJ1-4, INJ2-4, INJ1-5, INJ2-5.
One figure per source. Field: as fig_xh_dp_prepost_v1 (raw 1 Hz records, 31 s running median, FLD3 test pairing and classes).
Model: out/xh_curves_v1 (states pre' and GK9o2m of scen_gk9_v28): network 27 as lines, the band = 10-90 % range over the networks run.
Field solid (thick), model dashed (network 27); before blue, after red. Where the post rate differs from the pre rate (INJ1-1), field and
model post curves are both scaled to the pre rate (linearity holds exactly in the model; assumed in the field).
usage (repository root): python3 -I -B dfnhm/examples/field_analysis/xhole_synthesis/fig_xh_dp_fieldmodel_v1.py"""
import sys, glob, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIG, FIELD_DATA
import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
RAW = {"pre": FIELD_DATA / "pre_cri" / "preCri" / "01_raw files", "post": FIELD_DATA / "post_cri" / "postCri" / "01_raw files"}; CORR = FIELD_DATA / "pre_cri_corr_v1"
SRCS = ["inj1p1", "inj1p4", "inj2p4"]; ZONE = {"inj1p1": " (S1.2)", "inj1p4": " (S3.1)", "inj1p5": " (S1.0)"}
P = pd.read_csv(OUT / "fld3" / "pairs.csv", encoding="utf-8"); P = P[P.source.isin(SRCS)]
nm = lambda k: k[:-2].upper() + "-" + k[-1]
CLS = {"both": "responds both", "gained": "added", "lost": "lost", "neither": "none", "not determinable": "n.d."}
ORDER = ["both", "gained", "lost", "neither", "not determinable"]
CUR = {int(Path(f).stem[1:]): np.load(f) for f in sorted(glob.glob(str(OUT / "bnd1" / "c*.npz")))}; assert 27 in CUR
NNET = len(CUR); MS = {"pre": "pre", "post": "GK9o2m"}
for s in SRCS: assert not (FIG / f"fig_xh_dpq_fieldmodel_{s}_v3.png").exists()


def load(camp, src, test):
    suf = "" if camp == "pre" else "_" + test.split("_")[-1]; D = {}
    for kind in ("inj", "mon"):
        f = (CORR if (camp == "pre" and (CORR / src).exists()) else RAW[camp]) / src / f"cri_{src}_{kind}{suf}_bu.txt"
        if f.exists():
            d = pd.read_csv(f, sep="\t", encoding="utf-8"); t = d.e_time.values.astype(float)
            for c in d.columns[1:]: D[c.replace("_", "")] = (t, d[c].values.astype(float))
    return D


def smooth(t, x):
    m = pd.Series(x).rolling(31, center=True, min_periods=1).median().values; tb = np.unique(np.round(np.geomspace(1, max(t.max(), 2), 160)))
    i = np.clip(np.searchsorted(t, tb), 0, len(t) - 1); y = m[i].copy(); y[y <= 0] = np.nan; return t[i], y


def pos(y): y = np.asarray(y, float).copy(); y[y <= 0] = np.nan; return y


ST.apply(); ROWS = []
for src in SRCS:
    Q = P[P.source == src].copy(); Q["o"] = Q.class_3.map({c: i for i, c in enumerate(ORDER)}); Q = Q.sort_values(["o", "obs"])
    qpre, qpost, post_test = float(Q.Qpre.iloc[0]), float(Q.Qpost.iloc[0]), Q.post_test.iloc[0]; f = qpre / qpost
    D = {"pre": load("pre", src, None), "post": load("post", src, post_test)}
    panels = [src] + Q.obs.tolist(); NC = 6; NR = int(np.ceil(len(panels) / NC))
    W = 180.0; pw, ph = 23.5, 21.0; gx, gy = 2.2, 10.5; x0, ytop, xg = 13.0, 9.0, 7.5; bot = 33.0; H = ytop + NR * (ph + gy) + bot
    fig = ST.figure(W, H)
    for k, ch in enumerate(panels):
        r, c = divmod(k, NC); ax = ST.axes(fig, x0 + c * (pw + gx) + (xg if c else 0), H - ytop - (r + 1) * (ph + gy) + gy - 3.0, pw, ph)
        for camp, col in (("pre", ST.PRE), ("post", ST.POST)):
            st = MS[camp]; key = f"{st}|{src}|{ch}"
            if key in CUR[27]:
                t = CUR[27][f"{st}|{src}|t"]; qm = float(CUR[27][f"{st}|{src}|q_mL_min"]); fm = qpre / qm
                Y = np.array([CUR[s][key] / float(CUR[s][f"{st}|{src}|q_mL_min"]) for s in CUR if key in CUR[s]])
                if len(Y) >= 3:
                    lo, hi = np.percentile(Y, 10, axis=0), np.percentile(Y, 90, axis=0); yf = 0.3 / qpre; ok = hi > yf
                    ax.fill_between(t[ok], np.maximum(lo[ok], yf), hi[ok], color=col, alpha=0.13, lw=0)
                ax.loglog(t, pos(CUR[27][key] / qm), c=col, lw=0.9, ls=(0, (3, 1.5)))
                ROWS.append(dict(source=src, channel=ch, campaign=camp, model27_end_kPa_per_mLmin=float(CUR[27][key][-1] / qm)))
            if ch in D[camp]:
                tt, x = D[camp][ch]; ts, y = smooth(tt, x)
                y = y / (qpost if camp == "post" else qpre)
                ax.loglog(ts, y, c=col, lw=1.3)
                ROWS.append(dict(source=src, channel=ch, campaign=camp, field_end_kPa_per_mLmin=float(np.nanmedian(x[-60:]) / (qpost if camp == "post" else qpre))))
        ax.set_xlim(1, 3e5)
        if ch != src:
            ax.set_ylim(0.3 / qpre, 200 / qpre)
            if not (c == 0 or (r == 0 and c == 1)): ax.set_yticklabels([])
        else:
            lo_, hi_ = ax.get_ylim(); ax.set_ylim(max(lo_, 0.3 / qpre), hi_)
        ax.xaxis.set_major_locator(plt.LogLocator(base=10, numticks=6)); ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.yaxis.set_major_locator(plt.LogLocator(base=10, numticks=5)); ax.yaxis.set_minor_formatter(plt.NullFormatter()); ax.tick_params(labelsize=5.2)
        for sp in ax.spines.values(): sp.set_visible(True); sp.set_linewidth(1.1 if ch == src else 0.6)
        if r < NR - 1 and k + NC < len(panels): ax.set_xticklabels([])
        if ch == src: ttl, sub = f"{nm(src)}{ZONE.get(src, '')}, injection", ""
        else: row = Q[Q.obs == ch].iloc[0]; ttl, sub = nm(ch), "field: " + CLS[row.class_3]
        bb = ax.get_position(); fig.text(bb.x0, bb.y1 + 3.6 / H, ttl, fontsize=6.0, fontweight="bold" if ch == src else "normal", color=ST.INK, va="bottom")
        if sub: fig.text(bb.x0, bb.y1 + 0.6 / H, sub, fontsize=5.2, color=ST.INK2, va="bottom")
        if ch != src and row.class_3 in ("neither", "not determinable"): ax.set_facecolor("#f6f6f6")
    fig.text((x0 + xg + 2.5 * (pw + gx) + pw / 2) / W, 25.5 / H, "time since injection start (s)", fontsize=6.8, ha="center", va="center", color=ST.INK)
    fig.text(4.0 / W, (bot + (H - ytop - bot) / 2) / H, "Δp / Q (kPa per mL min⁻¹)", fontsize=6.8, rotation=90, ha="center", va="center", color=ST.INK)
    h = [Line2D([], [], c=ST.PRE, lw=1.3, label="field, before"), Line2D([], [], c=ST.POST, lw=1.3, label="field, after"),
         Line2D([], [], c=ST.PRE, lw=0.9, ls=(0, (3, 1.5)), label="pre′, network 27"), Line2D([], [], c=ST.POST, lw=0.9, ls=(0, (3, 1.5)), label="GK9o2m, network 27"),
         Patch(fc=ST.PRE, alpha=0.13, label=f"pre′, {NNET} networks 10–90 %"), Patch(fc=ST.POST, alpha=0.13, label=f"GK9o2m, {NNET} networks 10–90 %")]
    fig.legend(handles=h, loc="lower left", ncol=6, fontsize=5.4, bbox_to_anchor=(x0 / W, 15.0 / H), frameon=False, columnspacing=1.0, handlelength=2.2)
    rate = f" Rates: before {qpre:g}, after {qpost:g} mL/min (field and model); Δp/Q assumes linearity in the field."
    fig.text(x0 / W, 7.0 / H, f"Field: 31 s running median, after test {post_test}. Field class (FLD3, 3σ): responds both / added / lost / none / n.d. = not determinable; grey = none or n.d.\n"
             f"Model: scen_gk9_v28 states pre′ and GK9o2m at field rates, drained 160 m edge (bnd1)." + ("\nBefore-stimulation record corrected for the late raw start (pre_cri_corr_v1)." if (CORR / src).exists() else "") + f"\n{rate.strip()}",
             fontsize=5.2, color=ST.INK2, va="center", linespacing=1.35)
    ST.save(fig, str(FIG / f"fig_xh_dpq_fieldmodel_{src}_v3")); plt.close(fig)
out = OUT / "xh_dpq_fieldmodel_v3.csv"; assert not out.exists()
pd.DataFrame(ROWS).groupby(["source", "channel", "campaign"]).first().reset_index().to_csv(out, index=False, encoding="utf-8")
