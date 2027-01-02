"""fig_key_results_c1_v2 (2 Jan 2027) = v1 with |d| in 10^-3 decades (c's label no longer reaches b), short perturbation labels with an
axis title, and room below zero in e (points at zero were clipped). fig_key_results_c1_v1 (2 Jan 2027, DESCRIPTIVE; Bernard 14:37 "can you plot some key results"): one summary figure of the stage-1b results
at the C1 reference (v16u10), from frozen outputs only:
 a  model change after all six stimulations, C0 (4 field-like networks) and C1 (9 networks), against the field (seq_steps_summary_v2_c0/c1.json);
 b  bottleneck check 3: conductance response S to T x 10 on the bottleneck, the path's median segment, an off-path control (bneck_checks_v6_c1);
 c  bottleneck check 4: onset change |d| for the same perturbations (same file; pair-states with a model onset, HS2 and HS4 only);
 d  transient verification: rank correlation field vs model, states before and after each step (verify_transient_v2_c1);
 e  local opening per step against that stimulation's seismic moment (seis_seq_v2_c1).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fig_key_results_c1_v1.py -> figures_out/paper/fig_key_results_c1_v1.png"""
import os, sys, json, numpy as np, pandas as pd
from pathlib import Path
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; O = EX / "out"
sys.path[:0] = [str(EX / "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
import isc_style as ST

J0 = json.loads((O / "seq_steps_summary_v2_c0.json").read_text(encoding="utf-8")); J1 = json.loads((O / "seq_steps_summary_v2_c1.json").read_text(encoding="utf-8"))
BN = pd.read_csv(O / "bneck_checks_v6_c1" / "pairs_v7.csv", encoding="utf-8"); BS = json.loads((O / "bneck_checks_v6_c1" / "summary.json").read_text(encoding="utf-8"))
VT = pd.read_csv(O / "verify_transient_v2_c1" / "metrics.csv", encoding="utf-8"); SS = pd.read_csv(O / "seis_seq_v2_c1" / "steps.csv", encoding="utf-8")
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; K = "after_HS1"
q = lambda v: (float(np.nanmedian(v)), float(np.nanpercentile(v, 25)), float(np.nanpercentile(v, 75)))

# ---- numbers drawn (printed so the figure can be checked against them)
print("a C0", np.round(J0["steps"][K]["median"], 3), "C1", np.round(J1["steps"][K]["median"], 3), "field", np.round(J1["field"]["median"], 3))
Sq = {k: q(BN[f"S_{k}"].dropna()) for k in ("bn", "med", "off")}; E = BN.dropna(subset=["d_bn"]); Dq = {k: q(E[f"d_{k}"].dropna().abs()) for k in ("bn", "med", "off")}; Dqm = {k: tuple(1e3 * np.array(v)) for k, v in Dq.items()}
print("b S", {k: np.round(v, 3) for k, v in Sq.items()}, "n", int(BN.S_bn.notna().sum())); print("c |d|", {k: np.round(v, 4) for k, v in Dq.items()}, "n", len(E), "rho", round(BS["check4"]["spearman_d_S"], 2))
VTq = {(h, s): q(VT[(VT.hs == h) & (VT.state == s)].spearman) for h in ORDER for s in ("before", "after")}
print("d", {f"{h}/{s}": round(v[0], 2) for (h, s), v in VTq.items()})
rho_e = spearmanr(SS.opened_len, SS.M0_sum).correlation; print("e rho opened_len vs M0", round(float(rho_e), 2), "n", len(SS))

ST.apply(); WF, HF = 183, 128; fig = ST.figure(WF, HF)
# ---- a: model vs field after all six
a = ST.axes(fig, 16, 72, 74, 40); QN = ["\u0394log T", "\u0394log S", "\u0394log D", "onset\n\u0394log D$_{app}$"]; x = np.arange(4)
for dx, J, col, mk, lab in ((-0.22, J0, "#8c8c8c", "o", "model C0, 4 networks"), (0.0, J1, "#2a6fdb", "s", "model C1, 9 networks")):
    m = np.array(J["steps"][K]["median"]); ci = np.array(J["steps"][K]["ci"])
    a.errorbar(x + dx, m, yerr=[m - ci[:, 0], ci[:, 1] - m], fmt=mk, ms=3.6, color=col, mfc="white", mew=0.9, elinewidth=0.8, capsize=1.6, label=lab)
fm = np.array(J1["field"]["median"]); fci = np.array(J1["field"]["ci"])
a.errorbar(x + 0.22, fm, yerr=[fm - fci[:, 0], fci[:, 1] - fm], fmt="D", ms=3.6, color="#111111", elinewidth=0.8, capsize=1.6, label="field")
a.axhline(0, color=ST.SPC, lw=0.5); a.set_xticks(x); a.set_xticklabels(QN, fontsize=6.3); a.set_xlim(-0.5, 3.5)
a.set_ylabel("change after all six\nstimulations (log\u2081\u2080)", fontsize=6.6); a.tick_params(labelsize=6)
fig.legend(*a.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(16 / WF, 113.5 / HF), ncol=3, fontsize=5.6, handletextpad=0.3, columnspacing=0.9, borderaxespad=0)
ST.letter(a, "a", dx_mm=-14, dy_mm=3.5)
# ---- b, c: bottleneck checks 3 and 4
XL = ["bottle-\nneck", "path\nmedian", "off-\npath"]; CC = ["#b2182b", "#6b6b6b", "#6b6b6b"]
def medbar(ax, Qd):
    for i, k in enumerate(("bn", "med", "off")):
        m, lo, hi = Qd[k]; ax.vlines(i, lo, hi, color=CC[i], lw=1.6); ax.plot(i, m, "o", ms=4, color=CC[i], mec="white", mew=0.5)
    ax.set_xticks(range(3)); ax.set_xticklabels(XL, fontsize=5.8); ax.set_xlim(-0.6, 2.6); ax.tick_params(labelsize=6); ax.set_xlabel("segment with T \u00d7 10", fontsize=6)
b = ST.axes(fig, 110, 72, 28, 40); medbar(b, Sq); b.axhline(0.5, color="#9a9a9a", lw=0.6, ls=(0, (2, 2))); b.set_ylim(-0.02, 0.6)
b.text(2.55, 0.515, "registered bar", ha="right", va="bottom", fontsize=5.4, color=ST.INK2)
b.set_ylabel("conductance response S\n(change in log\u2081\u2080 C$_{eff}$)", fontsize=6.3); ST.letter(b, "b", dx_mm=-13, dy_mm=3.5)
b.text(0.5, 1.03, "check 3: NOT", transform=b.transAxes, ha="center", va="bottom", fontsize=6, color=ST.INK)
c = ST.axes(fig, 154, 72, 26, 40); medbar(c, Dqm); c.set_ylim(-0.6, max(15.0, Dqm["bn"][2] * 1.25))
c.set_ylabel("onset change |d|\n(10$^{-3}$ decades)", fontsize=6.3); ST.letter(c, "c", dx_mm=-13, dy_mm=3.5)
c.text(0.5, 1.03, f"check 4: NOT (\u03c1 = {BS['check4']['spearman_d_S']:.2f})", transform=c.transAxes, ha="center", va="bottom", fontsize=6, color=ST.INK)
# ---- d: transient verification before vs after
d = ST.axes(fig, 16, 12, 74, 40); xh = np.arange(6)
for dx, s, col in ((-0.13, "before", ST.PRE), (0.13, "after", ST.POST)):
    m = np.array([VTq[(h, s)][0] for h in ORDER]); lo = np.array([VTq[(h, s)][1] for h in ORDER]); hi = np.array([VTq[(h, s)][2] for h in ORDER])
    d.vlines(xh + dx, lo, hi, color=col, lw=1.3); d.plot(xh + dx, m, "o", ms=3.4, color=col, mec="white", mew=0.5, ls="none", label=f"state {s} step")
d.axhline(0, color=ST.SPC, lw=0.5); d.set_xticks(xh); d.set_xticklabels(ORDER, fontsize=6.3); d.set_ylim(-0.45, 1.08); d.set_yticks([0, 0.5, 1])
for tl, h in zip(d.get_xticklabels(), ORDER): tl.set_color(ST.HSC[h] if h != "HS1" else "#c46a9b")
d.set_ylabel("rank correlation, field vs\ntransient model net rise", fontsize=6.3); d.tick_params(labelsize=6)
d.legend(loc="lower left", fontsize=5.6, ncol=2, handletextpad=0.3, columnspacing=1.0, borderaxespad=0.3); ST.letter(d, "d", dx_mm=-14, dy_mm=1.5)
# ---- e: opening vs seismic moment
e = ST.axes(fig, 110, 12, 70, 40)
for h in ORDER:
    g = SS[SS.hs == h]; m0 = float(g.M0_sum.iloc[0]); jit = np.linspace(-0.06, 0.06, len(g))
    e.plot(m0 * 10 ** jit, g.opened_len, "o", ms=2.6, color=ST.HSC[h] if h != "HS1" else "#c46a9b", alpha=0.75, mec="none")
    e.plot([m0 / 10 ** 0.1, m0 * 10 ** 0.1], [g.opened_len.median()] * 2, color=ST.INK, lw=1.1)
    e.text(m0, g.opened_len.max() + 0.6, h, ha="center", va="bottom", fontsize=5.6, color=ST.HSC[h] if h != "HS1" else "#c46a9b")
e.set_xscale("log"); e.set_xlim(8e3, 6e6); e.set_ylim(-1.0, SS.opened_len.max() + 3.5)
e.set_xlabel("seismic moment of the stimulation (N m)", fontsize=6.3); e.set_ylabel("local opening added\nat the step (m)", fontsize=6.3); e.tick_params(labelsize=6)
e.text(0.03, 0.96, f"Spearman \u03c1 = {rho_e:.2f}, n = {len(SS)} network-steps", transform=e.transAxes, ha="left", va="top", fontsize=5.8, color=ST.INK2)
ST.letter(e, "e", dx_mm=-13, dy_mm=1.5)
# Shows: Key stage-1b results at C1. a Model change after six stimulations vs field: C1 gives dlog T 0.095, dlog S -0.023, dlog D 0.116, onset -0.015; field 0.176, -0.181, 0.346, 0.194. b-c Bottleneck checks 3 and 4 both NOT. d Transient rank correlation same before and after steps. e Opening vs moment, rho 0.44.
# Changed: |d| in 10^-3 decades, short perturbation labels with an axis title, y room below zero in e.
# Methods:
# 1. a: medians over model pairs pooled over networks (C0: 27, 199, 218, 247; C1: all 9) in the state after HS1 vs pre'; 95 % intervals by two-stage bootstrap (networks, then sources); field medians of the repeat cross-hole tests with source bootstrap.
# 2. b: two-point steady solves; S = change in log10 effective conductance when one segment's T is raised ten-fold; dot = median, bar = interquartile range over 467 pair-states (9 networks, 12 states each).
# 3. c: change in log10 onset time for the same perturbations, transient model on the pair alone; 154 pair-states with a model onset (HS2, HS4 sources); median and interquartile range of |d|.
# 4. d: Spearman correlation over the monitoring intervals between field and model largest net rise per injection period (model driven by the measured rate history); median and interquartile range over 9 networks, state before and after each step.
# 5. e: length of segments whose aperture rose > 0.1 log units at each step (bridges excluded), one point per network (9), against the moment sum of that stimulation's catalogued events (M0 = 10^(1.5 MA + 9.1)); bar = median.
ST.save(fig, str(ROOT / "figures_out" / "paper" / "fig_key_results_c1_v2"))
