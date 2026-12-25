"""Field vs model change of the cross-hole responses, per pair (26 Dec 2026, descriptive; Bernard 00:45 'do it as a separate figure').
Field: adopted CS paired estimates, input amendment 1 (audit/inputs_amend1/cs_a1_quick.csv), the 19 usable pairs from 4 sources (curve
shifting). Model: the 9 field-like G1 networks, pre' -> GK9o (out/scen_gk9_v25/v16u8/r<seed>.json), Theis fits to the simulated curves
(logT, logS); Delta log D = Delta log T - Delta log S; a pair counts only if it responds in both model states. Network 27 highlighted; the
other 8 networks as median and range. Caveat: field changes come from curve shifting, model changes from Theis fits (different estimators).
a-c: Delta log T, Delta log S, Delta log D per pair (pairs sorted by field Delta log D). d: field vs network 27 Delta log D.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_cs_model_vs_field_v1.py -> figures_out/paper/fig_cs_model_vs_field_v1.png"""
import os, sys, json
import numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_cs_model_vs_field_v1"); OUTJ = os.path.join(EX, "out", "cs_model_vs_field_v1.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(OUTJ)
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
Q = pd.read_csv(os.path.join(ROOT, "audit", "inputs_amend1", "cs_a1_quick.csv")); Q = Q[Q["shape"].isin(["SAME", "SIMILAR"])].copy()
Q["key"] = Q.source + ">" + Q.obs; Q = Q.sort_values("dlogD").reset_index(drop=True)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; MOD = {}
for sd in SEEDS:
    S = json.load(open(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"r{sd}.json")))["states"]; m = {}
    for k in Q.key:
        a, b = S["pre"].get(k), S["GK9o"].get(k)
        if a and b and a.get("resp") and b.get("resp") and a.get("logT") is not None and b.get("logT") is not None:
            dT, dS = b["logT"] - a["logT"], b["logS"] - a["logS"]; m[k] = dict(dlogT=dT, dlogS=dS, dlogD=dT - dS)
    MOD[sd] = m
LAB = lambda k: "→".join(x.upper().replace("P", "-") for x in k.split(">"))
ST.apply(); W, H = 180, 128; fig = ST.figure(W, H); xs = [14, 74, 134]; w, h = 44.0, 44.0; y1 = 66.0; out = dict(pairs=list(Q.key), field={}, model={str(s): MOD[s] for s in SEEDS})
yy = np.arange(len(Q))
for j, (v, nm) in enumerate((("dlogT", "Δlog T"), ("dlogS", "Δlog S"), ("dlogD", "Δlog D"))):
    ax = ST.axes(fig, xs[j], 44, w, 70)
    oth = np.array([[MOD[s].get(k, {}).get(v, np.nan) for s in SEEDS if s != 27] for k in Q.key])
    lo, hi, md = np.nanmin(oth, 1), np.nanmax(oth, 1), np.nanmedian(oth, 1)
    ax.hlines(yy, lo, hi, color="#c8c8c8", lw=2.2, zorder=1); ax.plot(md, yy, "|", color="#8a8a8a", ms=6, zorder=2)
    m27 = np.array([MOD[27].get(k, {}).get(v, np.nan) for k in Q.key]); ax.plot(m27, yy, "o", ms=3.6, mfc="#e66101", mec="white", mew=0.4, zorder=3)
    ax.plot(Q[v], yy, "D", ms=3.4, mfc=ST.INK, mec="white", mew=0.4, zorder=4); ax.axvline(0, color=ST.INK2, lw=0.5)
    ax.set_yticks(yy); ax.set_yticklabels([LAB(k) for k in Q.key] if j == 0 else [], fontsize=4.8); ax.set_ylim(-0.8, len(Q) - 0.2); ax.set_xlabel(nm + " (post − pre)")
    ax.text(0.97, 0.02, f"field median {Q[v].median():+.2f}\nnetwork 27 median {np.nanmedian(m27):+.2f}", transform=ax.transAxes, fontsize=5.4, ha="right", va="bottom")
    ST.letter(ax, "abc"[j]); out["field"][v] = Q[v].tolist()
r27 = np.array([MOD[27].get(k, {}).get("dlogD", np.nan) for k in Q.key]); ok = np.isfinite(r27); rho, p = spearmanr(Q.dlogD[ok], r27[ok])
fig.legend([plt.Line2D([], [], marker="D", ls="", mfc=ST.INK, mec="white", ms=4), plt.Line2D([], [], marker="o", ls="", mfc="#e66101", mec="white", ms=4.5),
            plt.Line2D([], [], color="#c8c8c8", lw=2.2), plt.Line2D([], [], marker="|", ls="", color="#8a8a8a", ms=6)],
           ["field (CS, amendment 1)", "model, network 27", "model, other 8 networks: range", "median"], loc="center", bbox_to_anchor=(0.5, 33 / H), ncol=4, fontsize=5.8, frameon=False)
fig.text(14 / W, 26 / H, f"19 pairs from 4 sources, sorted by field Δlog D. Model: pre′ → post (local opening + bridges), Theis fits to simulated curves; field: curve shifting.\n"
         f"Network 27 vs field, per pair: Δlog D ρ = {rho:.2f} (p = {p:.2f}, n = {ok.sum()}); pairs without a response in both model states are omitted.", fontsize=5.6, color=ST.INK2, va="top")
fig.text(14 / W, (H - 4) / H, "Change of the cross-hole responses after stimulation: field vs model", fontsize=7, color=ST.INK, va="top", fontweight="bold")
out.update(rho_27_dlogD=float(rho), p=float(p), n=int(ok.sum()), medians={v: dict(field=float(Q[v].median()), net27=float(np.nanmedian([MOD[27].get(k, {}).get(v, np.nan) for k in Q.key])),
           others=float(np.nanmedian([MOD[s].get(k, {}).get(v, np.nan) for s in SEEDS if s != 27 for k in Q.key]))) for v in ("dlogT", "dlogS", "dlogD")})
ST.save(fig, STEM); json.dump(out, open(OUTJ, "x"), default=float); print(out["medians"], rho, p, ok.sum(), {s: len(MOD[s]) for s in SEEDS})
