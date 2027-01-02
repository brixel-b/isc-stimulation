"""fig_model_support_c0c1_v2 (2 Jan 2027) = v1 with layout fixes only: more room between the bottom tick labels and the legend; panel d
limits padded so the field label clears the axis. v1 docstring follows.
fig_model_support_c0c1_v1 (2 Jan 2027, DESCRIPTIVE figure): what the v16u9 model reproduces of the field changes, at calibration C0
(+3.0/20 m/line, the v16u9 reference) and C1 (+3.5/20 m/line, stage-2 choice, the v16u10 calibration), for the three stimulation states:
local opening only (G2), bridges only (K9o2) and both (GK9o2m). Per-network medians over cross-hole pairs of the change from pre', exactly
as robust_cal_summary_v1.readings (gk9c_summary_v3 definitions); filled markers = field-like at that calibration (fieldlike_v2).
Inputs (frozen): out/robust_cal_v1/s+3.0_H20_L1, s+3.5_H20_L1; out/fieldlike_v2_c0, _c1; out/onset/pairs.csv.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_model_support_c0c1_v1.py -> figures_out/paper/fig_model_support_c0c1_v2.png"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path[:0] = [str(WD.parent), str(ROOT)]
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import isc_style as S
from paths import OUT, FIG

O = pd.read_csv(OUT / "onset" / "pairs.csv"); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; STATES = ["G2", "K9o2", "GK9o2m"]; FIELD = dict(dT=0.18, dS=-0.18, dD=0.35, dDapp=0.19)
CALS = [("C0", "s+3.0_H20_L1", "fieldlike_v2_c0"), ("C1", "s+3.5_H20_L1", "fieldlike_v2_c1")]


def readings(D):   # copied from robust_cal_summary_v1.readings (per-network rows only)
    rows = []
    for sd in SEEDS:
        r = json.loads((D / "v16u8" / f"r{sd}.json").read_text(encoding="utf-8")); p0 = r["states"]["pre"]
        for k in STATES:
            st = r["states"][k]; c = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]
            t = np.array([st[p]["logT"] - p0[p]["logT"] for p in c]); s = np.array([st[p]["logS"] - p0[p]["logS"] for p in c]); on = {}
            for p in FO:
                a, b = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
                if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on[p] = np.log10(max(a, 20) / max(b, 20))
            rows.append(dict(seed=sd, state=k, dT=float(np.median(t)), dS=float(np.median(s)), dD=float(np.median(t - s)),
                             dDapp=float(np.median(list(on.values()))) if on else np.nan))
    return pd.DataFrame(rows)


T = {}; FL = {}
for name, tag, fl in CALS:
    T[name] = readings(OUT / "robust_cal_v1" / tag)
    FL[name] = {int(k): v["field_like"] for k, v in json.loads((OUT / fl / "fieldlike.json").read_text(encoding="utf-8"))["per_network"].items()}
    print(name, T[name].groupby("state")[["dT", "dD", "dDapp", "dS"]].median().round(3).to_dict())
# consistency with the frozen summary (robust_cal_v1_summary_v2): medians must agree
SUM = json.loads((OUT / "robust_cal_v1_summary_v2" / "summary.json").read_text(encoding="utf-8"))["per_calibration"]
for name, _, _ in CALS:
    for k in STATES:
        for o in ("dT", "dD", "dDapp", "dS"):
            assert abs(float(np.nanmedian(T[name][T[name].state == k][o])) - SUM[name]["median_networks"][k][o]) < 1e-12, (name, k, o)

# Shows: Model vs field changes: dot plot, state (local, bridges, both) across, change up, calibrations C0 (grey) and C1 (blue), 9 networks each. Every state's median falls short of the field in all four quantities at both calibrations; the combined state's dlog T drops from 0.137 (C0) to 0.078 (C1).
# Methods:
# 1. For each of the 9 networks and each state, the median over cross-hole pairs of the change from pre' (log T, log S, log D = T - S, onset log D_app), as robust_cal_summary_v1.
# 2. Points: one per network; filled = field-like at that calibration (fieldlike_v2: s1 > 0.02 and dS < -0.02 on K9o2), open = not.
# 3. Black tick: median over the 9 networks; vertical line: 10th-90th percentile over networks.
# 4. Dashed line: field value (repeat pre/post cross-hole tests); grey line at zero.
# 5. C0 = +3.0/20 m/line (v16u9 reference), C1 = +3.5/20 m/line (stage-2 choice); states built with scen_v30 (robust_cal_v1).
S.apply()
fig = S.figure(150, 126)
COL = {"C0": "#8a8a8a", "C1": S.QUAL[0]}; FCOL = "#D55E00"
PANELS = [("dT", "Δlog$_{10}$ T (cross-hole)"), ("dD", "Δlog$_{10}$ D = ΔT − ΔS"), ("dDapp", "onset Δlog$_{10}$ D$_{app}$"), ("dS", "Δlog$_{10}$ S (apparent)")]
POS = [(16, 74), (89, 74), (16, 20), (89, 20)]; W, H = 56, 44
rng = np.random.default_rng(0)
for i, ((o, lab), (x0, y0)) in enumerate(zip(PANELS, POS)):
    ax = S.axes(fig, x0, y0, W, H)
    ax.axhline(0, color="#bbbbbb", lw=0.6, zorder=0); ax.axhline(FIELD[o], color=FCOL, lw=0.9, ls=(0, (4, 2)), zorder=1)
    for j, k in enumerate(STATES):
        for dx, (name, _, _) in zip((-0.17, 0.17), CALS):
            V = T[name][T[name].state == k].set_index("seed")[o].reindex(SEEDS); x = j + dx
            jit = np.linspace(-0.07, 0.07, len(SEEDS))
            for (sd, v), jj in zip(V.items(), jit):
                if not np.isfinite(v): continue
                f = FL[name][sd]
                ax.plot(x + jj, v, "o", ms=2.6, mec=COL[name], mfc=COL[name] if f else "white", mew=0.6, zorder=3)
            v = V.values[np.isfinite(V.values)]
            ax.plot([x, x], np.percentile(v, [10, 90]), color=COL[name], lw=1.0, zorder=2)
            ax.plot([x - 0.12, x + 0.12], [np.median(v)] * 2, color="black", lw=1.2, zorder=4)
    ax.set_xticks(range(3)); ax.set_xlim(-0.55, 2.55)
    ax.set_xticklabels(["local\n(G2)", "bridges\n(K9o2)", "both\n(GK9o2m)"] if i >= 2 else ["", "", ""])
    ax.set_ylabel(lab)
    lo = min(FIELD[o], min(T[n][o].min() for n in T)); hi = max(FIELD[o], max(T[n][o].max() for n in T)); pad = 0.08 * (hi - lo)
    ax.set_ylim(lo - (2.5 * pad if o == "dS" else pad), hi + pad)
    ax.text(2.5, FIELD[o], "field", color=FCOL, fontsize=6, ha="right", va="bottom" if o != "dS" else "top")
    S.letter(ax, "abcd"[i])
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", ms=3, mec=COL["C0"], mfc=COL["C0"], label="C0 (+3.0/20 m)"),
     Line2D([], [], marker="o", ls="", ms=3, mec=COL["C1"], mfc=COL["C1"], label="C1 (+3.5/20 m)"),
     Line2D([], [], marker="o", ls="", ms=3, mec="#444444", mfc="white", label="open: not field-like"),
     Line2D([], [], color="black", lw=1.2, label="median of 9 networks"),
     Line2D([], [], color=FCOL, lw=0.9, ls=(0, (4, 2)), label="field")]
fig.legend(handles=h, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.0), fontsize=6, handletextpad=0.4, columnspacing=1.2)
S.save(fig, str(FIG / "fig_model_support_c0c1_v2")); plt.close(fig)
