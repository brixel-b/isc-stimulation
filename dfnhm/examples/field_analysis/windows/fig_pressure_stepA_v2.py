"""Figure (24 Dec 2026; descriptive; MODEL ONLY): simulated rate-normalised pressure at every observation interval for the three field
tests INJ1-1, INJ1-4, INJ2-4, on the G1 network of fig_dfn_stepA_v1 (seed 29, step-A state: 160 m, closed edge, +3.0 / H 20 m / line,
no element multipliers). Field curves are deliberately NOT shown: comparing them is the baseline check (plan 12.D), read only after
registration. Curves coloured by the fault family of the observation interval (sitesec.STRUCT).
usage (from dfnhm/examples/field_analysis/windows): python3 fig_pressure_stepA_v1.py -> figures_out/paper/fig_pressure_stepA_v2.png/.pdf
v2: wider gaps (v1 tick labels touched the neighbouring panels), common y range; same data (cache out/fig_pressure_stepA_v1)."""
import os, sys, json, subprocess, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
CACHE = os.path.join(EX, "out", "fig_pressure_stepA_v1"); SEED = 29; CAL = dict(M14_SHIFT=3.0, H=20.0, LINE=1); L = 160; SRCS = ["inj1p1", "inj1p4", "inj2p4"]
if len(sys.argv) > 1:
    fn = os.path.join(CACHE, f"pressure_r{SEED}.json"); assert not os.path.exists(fn)
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    I = C.setup_env("v16u8", CAL, L); M = C.Model(I, SEED)
    pairs = [p for p in M.pairs if p[0] in SRCS]; sim = M.fw.simulate(np.zeros(9), np.zeros(9), 0.0, False, pairs)
    out = {f"{s}>{o}": dict(t=list(map(float, t)), dp_per_q=list(map(float, np.asarray(dp) / M.q[s])), r=float(rr), q_mlmin=float(M.q[s]))
           for (s, o), (t, dp, Q, rr) in sim.items()}
    os.makedirs(CACHE, exist_ok=True); json.dump(out, open(fn, "x")); sys.exit()
FNc = os.path.join(CACHE, f"pressure_r{SEED}.json")
if not os.path.exists(FNc):
    r = subprocess.run([sys.executable, os.path.join(WD, "fig_pressure_stepA_v1.py"), "build"], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-3000:]
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_pressure_stepA_v2"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis"), EX]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
from sitesec import STRUCT
D = json.load(open(FNc)); LAB = dict(inj1p1="INJ1-1", inj1p4="INJ1-4", inj2p4="INJ2-4")
def nm(k): return k[:3].upper() + k[3] + "-" + k[5]
COL = dict(S1="#e66101", S3="#2e8b3a", none="#9a9a9a")
ST.apply(); W, H = 180, 78; fig = ST.figure(W, H); w = 46.0; gap = 12.0; y0 = 15.0; h = 47.0
for i, src in enumerate(SRCS):
    ax = ST.axes(fig, 14 + i * (w + gap), y0, w, h); ax.set_xscale("log"); ax.set_yscale("log")
    ks = sorted([k for k in D if k.startswith(src + ">")], key=lambda k: D[k]["r"]); ymax = 0
    for k in ks:
        o = k.split(">")[1]; fam = (STRUCT.get(o) or "none")[:2] if STRUCT.get(o) else "none"
        t = np.asarray(D[k]["t"]); p = np.asarray(D[k]["dp_per_q"]); m = (t > 0) & (p > 1e-6)
        if m.sum() < 2: continue
        ax.plot(t[m], p[m], color=COL[fam], lw=0.8 if fam != "none" else 0.6, alpha=0.9); ymax = max(ymax, p[m].max())
    ax.set_xlim(1, 1e5); ax.set_ylim(1e-5, 3)
    ax.set_xlabel("time since start of injection (s)")
    if i == 0: ax.set_ylabel("Δp / Q (kPa per ml/min)")
    ax.set_title(f"Injection at {LAB[src]}", fontsize=6.8, pad=3, loc="center"); ST.letter(ax, "abc"[i], dx_mm=-1.0, dy_mm=1.5)
fig.legend([plt.Line2D([], [], color=c, lw=1.2) for c in COL.values()], ["observation interval on S1", "on S3", "on neither (background)"],
           loc="center", bbox_to_anchor=(0.5, 3.0 / H), ncol=3, fontsize=5.8, frameon=False)
fig.text(14 / W, (H - 2.5) / H, f"Model only (field curves withheld until the baseline check is registered). G1 network, seed {SEED}, step-A conditioned\n"
         "state (160 m, closed edge, shift +3.0, H 20 m, line source).", fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM)
