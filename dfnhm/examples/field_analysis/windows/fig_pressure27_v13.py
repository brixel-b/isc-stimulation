"""v13 (Bernard 18:56, "more pleasing colours"): the project hues are kept (S1 #e66101, S3 #2e8b3a, used in every paper figure), but
each family is drawn as a light-to-dark ramp of its hue by distance to the injection interval (dark = nearest), background lighter grey;
lines slightly thinner. Legend swatches show the mid shade; a note in the caption explains the ramp.
v12 (Bernard 18:55): shared axes - y tick labels only on the left column (same y range per row), x tick labels and label only on the
bottom row (same x range per column; the INJ1-4 column keeps its 1e4 s end, so x is shared within columns, not across them); gaps reduced.
v11 = v10 draft plus: slope-½ line in the INJ1-4 column ends at 2e3 s, legend moved clear of the x labels. v10 (Bernard 18:54): panels 20 % narrower (46 -> 36.8 mm, figure 152 mm wide); INJ1-4 column x axis to 1e4 s. Same cache as v8.
v9 (Bernard 18:53): x axis 1 to 1e5 s (INJ2-4 curves, which run to ~2.5e5 s, are cut at 1e5). Same cache as v8.
v8 (Bernard 18:52): injection-interval pressure added as a thick black line (its derivative thick dashed in the bottom row); model
cache rebuilt into out/fig_pressure27_v8 with the source itself as an extra observation (same simulation call, same state).
v7 (Bernard 18:50): y axes up to 10 (top 1e-5-10, bottom 1e-4-10); derivative curves dashed; slope-½ reference solid black so it stays distinct; same data.
v6 (Bernard 18:49): derivative row y axis 1e-4 to 1; same data.
v5 (Bernard 18:49): derivative row y axis starts at 1e-4; same data.
v4 (Bernard 18:48): model only (field dots removed); slope-½ reference drawn just above the highest simulated derivative curve in
each panel (offset ×1.6 above the upper envelope over 10–10^4 s); same data.
v3 (Bernard 18:43): x axis = time since start of injection (s), not normalised by r^2; same data (model cache of v1).
v2: dfnhm package root added to the import path (v1 stopped at the field step after writing the model cache, which v2 reuses).
Pre-stimulation cross-hole pressure and derivative, field vs model, network 27 (25 Dec 2026; descriptive; Bernard 18:40: 'update with
the best network'). Update of fig_pressure_stepA_v6 (seed 29, model only; field withheld until the baseline check was registered, which it
was on 24 Dec, step D). G1 network 27, same step-A state as step D (160 m, closed edge, shift +3.0, H 20 m, line source, no element
multipliers). Model: fw.simulate at the field rates (as baseline_v1). Field: raw pre-stimulation records (fld3.load, amendment-1 raw set),
processed exactly as the TW analysis (windows_lib.process: 60-sample running median, baseline from t <= 10 s, rate-normalised, binned
20 per decade, record cut at t*), drawn from the field onset on. x = t / r^2 with r the source-observation distance in the model section.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_pressure27_v1.py -> figures_out/paper/fig_pressure27_v1.png"""
import os, sys, json, subprocess, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
CACHE = os.path.join(EX, "out", "fig_pressure27_v8"); SEED = 27; CAL = dict(M14_SHIFT=3.0, H=20.0, LINE=1); L = 160; SRCS = ["inj1p1", "inj1p4", "inj2p4"]
FNc = os.path.join(CACHE, f"pressure_r{SEED}.json")
if len(sys.argv) > 1:
    assert not os.path.exists(FNc); os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", CAL, L); M = C.Model(I, SEED)
    pairs = [p for p in M.pairs if p[0] in SRCS] + [(x, x) for x in SRCS]; sim = M.fw.simulate(np.zeros(9), np.zeros(9), 0.0, False, pairs)
    out = {f"{s}>{o}": dict(t=list(map(float, t)), dp_per_q=list(map(float, np.asarray(dp) / M.q[s])), r=float(rr), q_mlmin=float(M.q[s])) for (s, o), (t, dp, Q, rr) in sim.items()}
    os.makedirs(CACHE, exist_ok=True); json.dump(out, open(FNc, "x")); sys.exit()
if not os.path.exists(FNc):
    r = subprocess.run([sys.executable, os.path.abspath(__file__), "build"], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-3000:]
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_pressure27_v13"); assert not os.path.exists(STEM + ".png")
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1"); sys.path[:0] = [os.path.join(EX, "field_analysis"), EX, WD, os.path.dirname(EX)]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST, fld3 as F3, windows_lib as WL
from sitesec import STRUCT
from dfnhm import derivfit as DF
D = json.load(open(FNc)); P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")).set_index(["source", "obs"]); LAB = dict(inj1p1="INJ1-1", inj1p4="INJ1-4", inj2p4="INJ2-4")
COL = dict(S1="#e66101", S3="#2e8b3a", none="#9a9a9a")
from matplotlib.colors import to_rgb
def shade(hexc, f):   # f in [0, 1]: 0 = darkest (base hue darkened 25 %), 1 = lightest (60 % towards white)
    c = np.array(to_rgb(hexc)); dark = c * 0.75; light = c + (1 - c) * 0.6; return tuple(dark + (light - dark) * f)
def binned(t, p):
    e = 10 ** np.arange(0, np.log10(t.max()) + 0.05, 0.05); k = np.digitize(t, e); u = np.unique(k)
    return np.array([np.exp(np.mean(np.log(t[k == i]))) for i in u]), np.array([np.median(p[k == i]) for i in u])
ST.apply(); W, H = 142, 132; fig = ST.figure(W, H); w = 36.8; gap = 7.0; h = 45.0; y0 = 19.0; y1 = y0 + h + 4.0; nf = 0
for i, src in enumerate(SRCS):
    ax = ST.axes(fig, 14 + i * (w + gap), y1, w, h); ad = ST.axes(fig, 14 + i * (w + gap), y0, w, h)
    for a in (ax, ad): a.set_xscale("log"); a.set_yscale("log")
    ENV = []
    ki = f"{src}>{src}"; t = np.asarray(D[ki]["t"]); p = np.asarray(D[ki]["dp_per_q"]); m = (t > 0) & (p > 1e-6)
    ax.plot(t[m], p[m], color=ST.INK, lw=2.0, zorder=5); tb, pb = binned(t[m], p[m]); td, dd = DF.bourdet(tb, pb); kk = dd > 1e-6
    ad.plot(td[kk], dd[kk], color=ST.INK, lw=2.0, ls=(0, (3, 1.5)), zorder=5)
    KS = sorted([k for k in D if k.startswith(src + ">") and k != ki], key=lambda k: D[k]["r"]); RANK = {}
    for fam_ in ("S1", "S3", "none"):
        kf = [k for k in KS if ((STRUCT.get(k.split(">")[1]) or "none")[:2] if STRUCT.get(k.split(">")[1]) else "none") == fam_]
        for j, k in enumerate(kf): RANK[k] = j / max(len(kf) - 1, 1)
    for k in sorted([k for k in D if k.startswith(src + ">") and k != ki], key=lambda k: D[k]["r"]):
        o = k.split(">")[1]; fam = (STRUCT.get(o) or "none")[:2] if STRUCT.get(o) else "none"; r2 = D[k]["r"] ** 2
        t = np.asarray(D[k]["t"]); p = np.asarray(D[k]["dp_per_q"]); m = (t > 0) & (p > 1e-6)
        if m.sum() >= 2:
            cc = shade(COL[fam], 0.5 if fam == "none" else RANK[k]); ax.plot(t[m], p[m], color=cc, lw=0.75, zorder=3 - RANK[k]); tb, pb = binned(t[m], p[m]); td, dd = DF.bourdet(tb, pb); kk = dd > 1e-6
            ad.plot(td[kk], dd[kk], color=cc, lw=0.75, ls=(0, (3, 1.5)), zorder=3 - RANK[k]); ENV.append((td[kk], dd[kk]))
    for a in (ax, ad): a.set_xlim(1, 1e4 if src == "inj1p4" else 1e5)
    ax.set_ylim(1e-5, 10); ad.set_ylim(1e-4, 10)
    ad.set_xlabel("time since start of injection (s)")
    ax.tick_params(labelbottom=False)
    if i > 0:
        for a in (ax, ad): a.tick_params(labelleft=False)
    if i == 0: ax.set_ylabel("Δp / Q (kPa per ml/min)"); ad.set_ylabel("derivative d(Δp/Q)/d ln t")
    x0, x1 = 10.0, (2e3 if src == "inj1p4" else 1e4); c = max(float(np.max(d[(t >= x0) & (t <= x1)] / (t[(t >= x0) & (t <= x1)] / x0) ** 0.5)) for t, d in ENV if ((t >= x0) & (t <= x1)).any()) * 1.6
    tt = np.array([x0, x1]); ad.plot(tt, c * (tt / x0) ** 0.5, color=ST.INK2, lw=0.9, zorder=4); ad.text(x1 * 1.25, c * (x1 / x0) ** 0.5, "½", fontsize=6.0, color=ST.INK2, va="center")
    ax.set_title(f"Injection at {LAB[src]}", fontsize=6.8, pad=3); ST.letter(ax, "abc"[i], dx_mm=1.5, dy_mm=-5.0); ST.letter(ad, "def"[i], dx_mm=1.5, dy_mm=-5.0)
fig.legend([plt.Line2D([], [], color=shade(c, 0.4), lw=1.2) for c in COL.values()] + [plt.Line2D([], [], color=ST.INK, lw=2.0), plt.Line2D([], [], color=ST.INK2, lw=0.8, ls=(0, (3, 1.5)))],
           ["observation interval on S1", "on S3", "on neither (background)", "injection interval", "derivative (bottom row)"], loc="center", bbox_to_anchor=(0.5, 3.0 / H), ncol=3, fontsize=5.6, frameon=False)
fig.text(14 / W, (H - 2.5) / H, "Top: pressure (thick black: injection interval); bottom: Bourdet derivative (dashed; grey line: slope ½),\nagainst time since the start of injection. "
         f"G1 network {SEED} (best field-like network), pre-stimulation state\nof the registered baseline check (160 m, closed edge, shift +3.0, H 20 m, line source). Model only.\nShades: darker = nearer observation interval.", fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM)
