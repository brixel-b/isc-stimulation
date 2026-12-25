"""v3 = v2 with a taller figure (v2 failed the layout check after writing its JSON, kept as out/flowdim27_v2.json); JSON now written after the save. v2 (Bernard 19:08): data after the start of boundary effects masked. A value n(t) is kept only if its whole fit window (t x 10^+-0.3)
ends before the boundary onset of that curve. Model onset: first time the closed-edge derivative differs by > 10 % (0.04 decade) from the
same network with a fixed-pressure edge (out/pressure27_edgeref_v1), per curve. Field onset: windows_lib.process boundary flag, i.e. the
derivative maximum followed by a drop >= 30 % (rule used for the field fits); curves without the flag are kept to t*. Onsets in the JSON.
Time-dependent flow dimension n(t), network 27 vs field, pre-stimulation (25 Dec 2026, descriptive; Bernard 19:04-19:05).
n(t) = 2 (1 - nu(t)), nu = d log(t dp/dt) / d log t, the local slope of the Bourdet derivative (generalised radial flow, Barker 1988;
as used in Brixel et al. 2020b, JGR SE, part 2). nu from a running least-squares slope of log10(derivative) against log10(t) over +-0.3 decade
(13 bins at 20 bins/decade), drawn only where the window holds >= 7 bins with a positive derivative.
Model: network 27, G1 pre-stimulation state (160 m, closed edge, shift +3.0, H 20 m, line source), cache out/fig_pressure27_v8 (includes the
injection interval). Field: raw pre-stimulation records (fld3.load, amendment-1 raw set) processed by windows_lib.process; observation
intervals from their onset on; injection interval from 1 s. Observation n(t) is meaningful only after the arrival (early slope > 1 gives n < 0,
off the axis).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flowdim27_v1.py -> figures_out/paper/fig_flowdim27_v1.png + out/flowdim27_v1.json"""
import os, sys, json
import numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1"); sys.path[:0] = [os.path.join(EX, "field_analysis"), EX, WD, os.path.dirname(EX)]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST, fld3 as F3, windows_lib as WL
from sitesec import STRUCT
from dfnhm import derivfit as DF
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flowdim27_v3"); OUTJ = os.path.join(EX, "out", "flowdim27_v3.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(OUTJ)
D = json.load(open(os.path.join(EX, "out", "fig_pressure27_v8", "pressure_r27.json"))); DE = json.load(open(os.path.join(EX, "out", "pressure27_edgeref_v1", "pressure_r27.json")))
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv"))
SRCS = ["inj1p1", "inj1p4", "inj2p4"]; LAB = dict(inj1p1="INJ1-1", inj1p4="INJ1-4", inj2p4="INJ2-4")
COL = dict(S1="#DD8452", S3="#4C72B0", none="#b0b0b0"); HW = 0.3
def fam(o): return (STRUCT.get(o) or "none")[:2] if STRUCT.get(o) else "none"
def binned(t, p):
    e = 10 ** np.arange(0, np.log10(t.max()) + 0.05, 0.05); k = np.digitize(t, e); u = np.unique(k)
    return np.array([np.exp(np.mean(np.log(t[k == i]))) for i in u]), np.array([np.median(p[k == i]) for i in u])
def onset_model(k):
    t = np.asarray(D[k]["t"]); pa = np.asarray(D[k]["dp_per_q"]); pe = np.asarray(DE[k]["dp_per_q"]); assert np.allclose(t, DE[k]["t"])
    m = (t > 0) & (pa > 1e-6) & (pe > 1e-6); ta, da = DF.bourdet(*binned(t[m], pa[m])); tb, db = DF.bourdet(*binned(t[m], pe[m]))
    ok = (da > 0) & (db > 0); j = np.where(np.abs(np.log10(da[ok] / db[ok])) > 0.04)[0]; return float(ta[ok][j[0]]) if len(j) else np.inf
def cut(tn, nn, t1): k = tn * 10 ** HW <= t1; return tn[k], nn[k]
def flowdim(tb, pb, t0=0.0):
    td, d = DF.bourdet(tb, pb); ok = (d > 0) & (td >= t0); lt, ld = np.log10(td[ok]), np.log10(d[ok]); tn, nn = [], []
    for j, x in enumerate(lt):
        w = np.abs(lt - x) <= HW
        if w.sum() >= 7: nu = np.polyfit(lt[w], ld[w], 1)[0]; tn.append(10 ** x); nn.append(2 * (1 - nu))
    return np.array(tn), np.array(nn)
ST.apply(); W, H = 142, 112; fig = ST.figure(W, H); w = 36.8; gap = 7.0; h = 34.0; y0 = 19.0; y1 = y0 + h + 4.0; OUT = {}
for i, src in enumerate(SRCS):
    am = ST.axes(fig, 14 + i * (w + gap), y1, w, h); af = ST.axes(fig, 14 + i * (w + gap), y0, w, h); xmax = 1e4 if src == "inj1p4" else 1e5
    for a in (am, af):
        a.set_xscale("log"); a.set_xlim(1, xmax); a.set_ylim(0, 4)
        for n_, ls in ((1, (0, (1, 1.5))), (2, (0, (4, 2))), (3, (0, (1, 1.5)))): a.axhline(n_, color=ST.INK2, lw=0.5, ls=ls, zorder=1)
        if i > 0: a.tick_params(labelleft=False)
    am.tick_params(labelbottom=False); af.set_xlabel("time since start of injection (s)")
    if i == 0:
        am.set_ylabel("flow dimension n, model"); af.set_ylabel("flow dimension n, field")
        for n_, s in ((1, "linear"), (2, "radial"), (3, "spherical")): am.text(1.3, n_ + 0.08, s, fontsize=5.4, color=ST.INK2, va="bottom")
    OUT[src] = dict(model={}, field={})
    for k in sorted([k for k in D if k.startswith(src + ">")], key=lambda k: (k != f"{src}>{src}", D[k]["r"])):
        o = k.split(">")[1]; t = np.asarray(D[k]["t"]); p = np.asarray(D[k]["dp_per_q"]); m = (t > 0) & (p > 1e-6)
        if m.sum() < 10: continue
        t1 = onset_model(k); tn, nn = cut(*flowdim(*binned(t[m], p[m])), t1); inj = o == src
        if len(tn) < 2: continue
        am.plot(tn, nn, color=ST.INK if inj else COL[fam(o)], lw=2.0 if inj else 0.75, zorder=5 if inj else 2)
        OUT[src]["model"][o] = dict(t=tn.tolist(), n=nn.tolist(), t_boundary=t1 if np.isfinite(t1) else None)
    FR = F3.load("pre", src, None); rows = P[P.source == src]; Q, tstar = float(rows.Qpre.iloc[0]), float(rows.tstar.max())
    for o in [src] + sorted(rows.obs, key=lambda o: o):
        if o not in FR: continue
        r = rows[rows.obs == o]; sig = float(r.pre_sigma.iloc[0]) if len(r) else float(rows.pre_sigma.median())
        tf, vf = FR[o]; R = WL.process(np.asarray(tf), np.asarray(vf), Q, sig, tstar if o == src else float(r.tstar.iloc[0]))
        inj = o == src; t0 = 1.0 if inj else R["ton"]
        if not np.isfinite(t0): continue
        t1 = float(R["tend"]) if R["boundary"] else np.inf; tn, nn = cut(*flowdim(R["tb"], R["pb"], t0), t1)
        if len(tn) < 3: continue
        af.plot(tn, nn, color=ST.INK if inj else COL[fam(o)], lw=2.0 if inj else 0.75, zorder=5 if inj else 2)
        OUT[src]["field"][o] = dict(t=tn.tolist(), n=nn.tolist(), ton=float(t0), t_boundary=t1 if np.isfinite(t1) else None)
    am.set_title(f"Injection at {LAB[src]}", fontsize=6.8, pad=3); ST.letter(am, "abc"[i], dx_mm=1.5, dy_mm=-5.0); ST.letter(af, "def"[i], dx_mm=1.5, dy_mm=-5.0)
fig.legend([plt.Line2D([], [], color=c, lw=1.2) for c in COL.values()] + [plt.Line2D([], [], color=ST.INK, lw=2.0)],
           ["observation interval on S1", "on S3", "on neither (background)", "injection interval"], loc="center", bbox_to_anchor=(0.5, 3.0 / H), ncol=4, fontsize=5.6, frameon=False)
fig.text(14 / W, (H - 2.5) / H, "Flow dimension n = 2(1 − ν), ν = local slope of the Bourdet derivative (±0.3 decade). Top: G1 network 27,\n"
         "pre-stimulation (160 m, closed edge). Bottom: field, pre-stimulation records (observation intervals from their onset).\nMasked after the boundary onset (model: closed and fixed edge differ; field: derivative maximum before a drop).", fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM); json.dump(OUT, open(OUTJ, "x"))
