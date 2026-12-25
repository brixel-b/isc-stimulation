"""v2: panel e legend moved off the points, panel f note rewrapped inside the axes. v1 notes follow.
Critical-path and percolation checks on the 9 field-like networks (25 Dec 2026; Bernard 20:29 'plots showing the results').
Displays frozen outputs: out/perc34_fl_v1/summary.json + summary_rows.csv (PERC3/PERC4), out/perc8_2b_fl_summary_v1*.json/csv (PERC8,
PERC2b), out/perc2b_fl_v1/r<seed>.json (dilution curves). Post state = GK9o.
a PERC3 R2: log G(20 m) vs log T*_rad(20 m), pre' and post. b PERC4 T1: Spearman rho with log T_app(20 m), levels and changes.
c PERC3 R1: Delta log T*_rad(20 m) per injection interval (dots = networks). d PERC4 T2b / PERC8 RC: fraction of binding constrictions
relocated (INJ, OBS, random fault-core nodes). e PERC8 S1: t_sep at the source vs r_b*. f PERC2b G: spanning probability vs keep
fraction f (stochastic fractures, cores removed), full 160 m box, per network.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_perc_fl_v1.py -> figures_out/paper/fig_perc_fl_v1.png"""
import os, sys, json, glob
import numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_perc_fl_v2"); assert not os.path.exists(STEM + ".png")
sys.path[:0] = [os.path.join(EX, "field_analysis")]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
S34 = json.load(open(os.path.join(EX, "out", "perc34_fl_v1", "summary.json")))["GK9o"]; D = pd.read_csv(os.path.join(EX, "out", "perc34_fl_v1", "summary_rows.csv"))
S82 = json.load(open(os.path.join(EX, "out", "perc8_2b_fl_summary_v1.json"))); R8 = pd.read_csv(os.path.join(EX, "out", "perc8_2b_fl_summary_v1_perc8_rows.csv"))
STRUCT = dict(inj1p1='S1', inj1p2='S1', inj1p3='S3', inj1p4='S3', inj1p5='S1', inj2p1='S1', inj2p2='S1', inj2p3='S3', inj2p4='none', inj2p5='S3')
COL = dict(S1="#e66101", S3="#2e8b3a", none="#9a9a9a"); PRE, POST = "#9a9a9a", "#222222"
ST.apply(); W, H = 180, 122; fig = ST.figure(W, H); w, h = 44.0, 38.0; xs = [14, 74, 134]; y1, y0 = 72, 16
# a
a = ST.axes(fig, xs[0], y1, w, h); d20 = D[D.R == 20]
for st, c, lab in (("pre", PRE, "pre-stimulation"), ("GK9o", POST, "post")):
    q = d20[d20.st == st]; a.scatter(q.PC, q.logG, s=5, color=c, alpha=0.6, lw=0, label=lab)
a.set_xlabel("critical-path log T*_rad(20 m)"); a.set_ylabel("log radial conductance G(20 m)")
a.text(0.04, 0.96, f"ρ = {S34['R2']['rho_levels']:.2f} (CPA holds)\nchanges ρ = {S34['R2']['rho_changes']:.2f}", transform=a.transAxes, fontsize=5.8, va="top")
a.legend(loc="lower right", fontsize=5.4, frameon=False, handletextpad=0.2, markerscale=1.5); ST.letter(a, "a")
# b
b = ST.axes(fig, xs[1], y1, w, h); P = ["PH", "PG", "PD", "PC"]; NM = ["harmonic", "geometric", "Desbarats", "critical\npath"]
lv = [S34["T1_by_R"]["20"]["levels"][p] for p in P]; chg = [S34["T1_by_R"]["20"]["changes"][p] for p in P]; xx = np.arange(4)
b.bar(xx - 0.19, lv, 0.36, color="#4a4a4a", label="levels"); b.bar(xx + 0.19, chg, 0.36, color="#b0b0b0", label="changes"); b.axhline(0, color=ST.INK2, lw=0.5)
b.set_xticks(xx); b.set_xticklabels(NM, fontsize=5.6); b.set_ylabel("ρ with log T_app(20 m)"); b.set_ylim(-0.3, 1.0)
b.legend(loc="upper left", fontsize=5.4, frameon=False); b.text(0.98, 0.04, "critical path better\n(levels and changes)", transform=b.transAxes, fontsize=5.6, ha="right", va="bottom"); ST.letter(b, "b")
# c
c = ST.axes(fig, xs[2], y1, w, h); ks = sorted(STRUCT); A = d20[d20.st == "pre"].set_index(["seed", "k"]).PC; B = d20[d20.st == "GK9o"].set_index(["seed", "k"]).PC; dlt = (B - A).reset_index()
for i, k in enumerate(ks):
    v = dlt[dlt.k == k].PC.values; c.scatter(np.full(len(v), i) + np.linspace(-0.2, 0.2, len(v)), v, s=5, color=COL[STRUCT[k]], lw=0, alpha=0.8)
    c.plot([i - 0.3, i + 0.3], [np.median(v)] * 2, color=ST.INK, lw=1.0); c.text(i, -0.55, f"{int((v > 0.05).sum())}", fontsize=5.2, ha="center", color=ST.INK2)
c.axhline(0, color=ST.INK2, lw=0.5); c.set_xticks(range(len(ks))); c.set_xticklabels([k[3:].upper().replace("P", "-") for k in ks], rotation=90, fontsize=5.0); c.set_xlabel("injection interval (INJ…)", fontsize=6)
c.set_ylabel("Δ log T*_rad(20 m), post − pre"); c.set_ylim(-0.7, 3.2); c.text(0.02, 0.96, "numbers: networks raised (of 9);\nrule needs 8", transform=c.transAxes, fontsize=5.4, va="top"); ST.letter(c, "c")
# d
d_ = ST.axes(fig, xs[0], y0, w, h); rc = S82["PERC8"]["RC"]; vals = [rc["f_INJ"], rc["f_OBS"], rc["f_RND_core"]]
d_.bar([0, 1, 2], vals, 0.6, color=["#4a4a4a", "#b0b0b0", "#b0b0b0"]); d_.set_xticks([0, 1, 2]); d_.set_xticklabels(["injection\nintervals", "observation\nintervals", "random\nfault-core"], fontsize=5.6)
d_.set_ylabel("binding constriction relocated"); d_.set_ylim(0, 0.8)
d_.text(0.04, 0.96, f"INJ − OBS = {rc['diff']:+.2f}\n95 % CI [{rc['ci'][0]:.2f}, {rc['ci'][1]:.2f}]: no difference", transform=d_.transAxes, fontsize=5.6, va="top"); ST.letter(d_, "d")
# e
e = ST.axes(fig, xs[1], y0, w, h); q = R8[(R8.cls == "INJ") & R8.tsep_src.notna()]; cen = q.tsep_src >= 2e4
e.scatter(q.rb_star[~cen], q.tsep_src[~cen], s=6, color="#4a4a4a", lw=0); e.scatter(q.rb_star[cen], np.full(cen.sum(), 2e4), s=8, marker="^", color="#b0b0b0", lw=0, label="no change (censored)")
e.set_xscale("log"); e.set_yscale("log"); e.set_xlabel("distance to binding constriction r_b* (m)"); e.set_ylabel("t_sep at the source (s)"); e.set_ylim(0.5, 5e4)
s1 = S82["PERC8"]["signature"]["S1_rb"]; e.text(0.04, 0.96, f"ρ = {s1['rho']:.2f}: no single-hole signature", transform=e.transAxes, fontsize=5.6, va="top")
e.legend(loc="upper right", bbox_to_anchor=(1.0, 0.88), fontsize=5.4, frameon=False); ST.letter(e, "e")
# f
f_ = ST.axes(fig, xs[2], y0, w, h); FG = np.round(np.arange(0.20, 1.0001, 0.05), 2)
for fn in sorted(glob.glob(os.path.join(EX, "out", "perc2b_fl_v1", "r*.json"))):
    Sf = np.asarray(json.load(open(fn))["dil"]["160"][0]); f_.plot(FG, Sf[:, 2], color="#4a4a4a", lw=0.7, alpha=0.8)
f_.axhline(0.5, color=ST.INK2, lw=0.5, ls=(0, (3, 2))); f_.set_xlabel("keep fraction f (stochastic fractures)"); f_.set_ylabel("spanning probability")
f_.set_xlim(0.2, 1.0); f_.set_ylim(-0.02, 1.02); g = S82["PERC2b"]["G"]["either"]["160"]
f_.text(0.04, 0.96, f"160 m box, cores removed:\n{100 * g['frac_nospan']:.0f} % of networks never span\n→ below threshold;\nspanning needs the cores", transform=f_.transAxes, fontsize=5.4, va="top"); ST.letter(f_, "f")
ST.save(fig, STEM)
