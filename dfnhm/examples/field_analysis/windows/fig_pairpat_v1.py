"""Pair-by-pair pattern, field vs current model (25 Dec 2026). Data: out/pairpat_v1.json (pre-registered), out/pairpat_k0_v2.json and
the per-network K0 values recomputed here (descriptive null: no opening, post rates and noise). Replaces fig_pair_pattern_v9_v12.
usage (from dfnhm/examples/field_analysis/windows): python3 -I fig_pairpat_v1.py -> figures_out/paper/fig_pairpat_v1.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_pairpat_v1"); assert not os.path.exists(STEM + ".png")
sys.path.insert(0, os.path.dirname(WD)); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P = json.load(open(os.path.join(EX, "out", "pairpat_v1.json"))); K = json.load(open(os.path.join(EX, "out", "pairpat_k0_v2.json")))
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; F = {r["pair"]: r["field"] for r in P["rows_theis"]}; K0 = {}
for sd in SEEDS:
    R = json.load(open(os.path.join(EX, "out", "scen_k9_v18" if sd == 27 else "scen_e1_v24", "v16u8", f"r{sd}.json"))); s0, s1 = R["states"]["pre"], R["states"]["K0"]
    for k in F:
        a, b = s0.get(k, {}), s1.get(k, {})
        if "logT" in a and "logT" in b: K0.setdefault(k, []).append((b["logT"] - a["logT"]) - (b["logS"] - a["logS"]))
k0rows = [dict(field=F[k], med=float(np.median(v)), lo=float(np.percentile(v, 16)), hi=float(np.percentile(v, 84))) for k, v in K0.items() if len(v) >= 3]
ST.apply(); fig = ST.figure(178, 72)
PAN = [(P["rows_theis"], "GK9o (stimulated) Theis Δlog D", "field Theis Δlog D", P["primary_theis"], ST.POST, "pre-registered"),
       (k0rows, "K0 (no opening) Theis Δlog D", "field Theis Δlog D", K["K0_theis"], ST.INK2, "null control, descriptive"),
       (P["rows_onset"], "GK9o onset Δlog D$_{app}$", "field onset Δlog D$_{app}$", P["sec_onset"], ST.PRE, "pre-registered, secondary")]
for j, (rows, yl, xl, st, c, tag) in enumerate(PAN):
    ax = ST.axes(fig, 14 + j * 58, 17, 42, 42); x = np.array([r["field"] for r in rows]); y = np.array([r["med"] for r in rows])
    lo = np.array([r["lo"] for r in rows]); hi = np.array([r["hi"] for r in rows]); lim = (-0.8, 1.6)
    ax.plot(lim, lim, c=ST.SPC, lw=0.6, zorder=0); ax.axhline(0, c=ST.SPC, lw=0.5, zorder=0); ax.axvline(0, c=ST.SPC, lw=0.5, zorder=0)
    ax.errorbar(x, y, yerr=[y - lo, hi - y], fmt="o", ms=2.6, mfc=c, mec="white", mew=0.3, ecolor=c, elinewidth=0.5, alpha=0.85, capsize=0, zorder=2)
    ax.set_xlim(*lim); ax.set_ylim(*lim); ax.set_aspect("equal"); ax.set_xlabel(xl); ax.set_ylabel(yl)
    rho = st["rho"]; txt = f"ρ = {rho:+.2f}, p = {ST.fmt_p(st['p'])}" if rho == rho else "ρ undefined"
    ax.text(0.04, 0.96, f"{txt}\nn = {len(rows)} pairs\n{tag}", transform=ax.transAxes, va="top", fontsize=5.4, bbox=dict(fc="white", ec="none", alpha=0.85, pad=0.5), zorder=5)
    ST.letter(ax, "abc"[j], dy_mm=2)
fig.text(0.02, 0.012, "Median over the 9 field-like networks (bars: 16–84 %); pairs with values in ≥ 3 networks. K0: same post-test rates, noise and record length, no opening.", fontsize=5.0, color=ST.INK2)
ST.save(fig, STEM)
