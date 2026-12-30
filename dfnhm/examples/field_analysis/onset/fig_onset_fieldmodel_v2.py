"""fig_onset_fieldmodel_v2 (30 Dec 2026; v16u9_prereg.md part 4e) = the previous version with the model states of v16u9
(out/scen_gk9_v29_link) instead of v16u8 (out/scen_gk9_v28); everything else unchanged.
--- previous docstring follows ---
fig_onset_fieldmodel_v1 (29 Dec 2026, DESCRIPTIVE, display only; Bernard 10:10): observed vs simulated arrival (onset) times of the
cross-hole pressure responses, every source-monitoring pair with a field onset, before (a: field pre vs model pre') and after
stimulation (b: field post vs model GK9o2m), colour-coded by source.
Field: out/onset/pairs.csv (ON test, onset-prereg-20261222: first time the 60 s running median of dp/Q stays above theta for 60 s).
Model: ton_on of out/scen_gk9_v28/v16u8/r<seed>.json (the same ON rule and the same per-pair theta, applied to the simulated curves),
9 field-like networks: marker = median over the networks that give an arrival, bar = 10-90 % range; pairs where fewer than 5 of the 9
networks give an arrival are drawn as open triangles at the top edge (model: no arrival within t*). Stats: Spearman rho and the median of
log10(t_model / t_field) over pairs with a model median.
usage (from dfnhm/examples): python3 -I -B field_analysis/onset/fig_onset_fieldmodel_v1.py -> figures_out/paper/fig_onset_fieldmodel_v1.png, out/onset_fieldmodel_v1.csv"""
import os, sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path.insert(0, os.path.join(EX, "field_analysis")); import isc_style as ST
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_onset_fieldmodel_v2"); CSV = os.path.join(EX, "out", "onset_fieldmodel_v2.csv")
assert not os.path.exists(STEM + ".png") and not os.path.exists(CSV)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"), encoding="utf-8")
R = {sd: json.load(open(os.path.join(EX, "out", "scen_gk9_v29_link", "v16u8", f"r{sd}.json"), encoding="utf-8"))["states"] for sd in SEEDS}
rows = []
for r in O.itertuples():
    p = f"{r.source}>{r.obs}"
    for camp, st, tf in (("before", "pre", r.ton_pre), ("after", "GK9o2m", r.ton_post)):
        if not (np.isfinite(tf) and tf > 0): continue
        v = [R[sd][st].get(p, {}).get("ton_on") for sd in SEEDS]; v = np.array([x if x is not None else np.nan for x in v], float)
        fin = v[np.isfinite(v) & (v > 0)]
        rows.append(dict(source=r.source, obs=r.obs, campaign=camp, t_field=float(tf), n_model=int(len(fin)), t27=float(v[0]) if np.isfinite(v[0]) else np.nan,
                         t_med=float(np.median(fin)) if len(fin) >= 5 else np.nan, t_p10=float(np.percentile(fin, 10)) if len(fin) >= 5 else np.nan,
                         t_p90=float(np.percentile(fin, 90)) if len(fin) >= 5 else np.nan))
D = pd.DataFrame(rows); D.to_csv(CSV, index=False, encoding="utf-8")
SRC = [s for s in ["inj1p1", "inj1p4", "inj2p4", "inj2p5", "inj1p2", "inj1p3", "prp1p1", "prp1p2", "prp1p3", "prp2p2"] if s in set(D.source)]
COL = ["#e66101", "#2e8b3a", "#0072B2", "#56B4E9", "#CC79A7", "#7b3294", "#999999", "#000000", "#D55E00", "#B8860B"]
ALL = ["inj1p1", "inj1p4", "inj2p4", "inj2p5", "inj1p2", "inj1p3", "prp1p1", "prp1p2", "prp1p3", "prp2p2"]
COL = ["#e66101", "#2e8b3a", "#0072B2", "#56B4E9", "#CC79A7", "#a6761d", "#7b3294", "#999999", "#000000", "#b2182b"]
MK = ["o", "s", "D", "v", "^", "^", "P", "X", "o", "s"]; C = dict(zip(ALL, COL)); M = dict(zip(ALL, MK))
nm = lambda k: k[:-2].upper() + "-" + k[-1]
ST.apply(); W, H = 180.0, 100.0; fig = ST.figure(W, H); LO, HI = 10, 3e5; S = {}
for j, camp in enumerate(("before", "after")):
    ax = ST.axes(fig, 16 + j * 84, 30, 70, 62); U = D[D.campaign == camp]
    ax.plot([LO, HI], [LO, HI], c=ST.INK2, lw=0.7, zorder=1)
    for f_ in (3, 1 / 3): ax.plot([LO, HI], [LO * f_, HI * f_], c=ST.SPC, lw=0.5, ls=(0, (3, 2)), zorder=1)
    for s in SRC:
        V = U[U.source == s]; ok = V[np.isfinite(V.t_med)]; no = V[~np.isfinite(V.t_med)]
        ax.errorbar(ok.t_field, ok.t_med, yerr=[ok.t_med - ok.t_p10, ok.t_p90 - ok.t_med], fmt=M[s], ms=4.2, mfc=C[s], mec="white", mew=0.4, ecolor=C[s], elinewidth=0.6, capsize=0, alpha=0.9, zorder=3)
        ax.plot(no.t_field, np.full(len(no), HI / 1.6), "^", ms=4.5, mfc="none", mec=C[s], mew=0.8, zorder=3)
    ok = U[np.isfinite(U.t_med)]; rho = spearmanr(np.log10(ok.t_field), np.log10(ok.t_med)).correlation; bias = float(np.median(np.log10(ok.t_med / ok.t_field)))
    S[camp] = dict(n=int(len(U)), n_model=int(len(ok)), n_no_model=int(len(U) - len(ok)), rho=float(rho), median_log_ratio=bias, within_x3=int((np.abs(np.log10(ok.t_med / ok.t_field)) <= np.log10(3)).sum()))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(LO, HI); ax.set_ylim(LO, HI)
    ax.set_xlabel("observed arrival time (s)"); ax.set_ylabel("simulated arrival time (s)" if j == 0 else "")
    if j: ax.set_yticklabels([])
    ttl = "before stimulation (model pre′)" if camp == "before" else "after stimulation (model GK9o2m)"
    ax.set_title(ttl, fontsize=7, loc="left", pad=4)
    ST.panel_letter(ax, "ab"[j]) if hasattr(ST, "panel_letter") else fig.text((16 + j * 84 - 10) / W, 94 / H, "ab"[j], fontsize=8, fontweight="bold")
    ax.text(0.97, 0.04, f"n = {len(ok)} (+{len(U) - len(ok)} no model arrival)\nSpearman ρ = {rho:.2f}\nmedian log(sim/obs) = {bias:+.2f}\nwithin ×3: {S[camp]['within_x3']}/{len(ok)}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=5.6, color=ST.INK, linespacing=1.3)
h = [Line2D([], [], ls="", marker=M[s], ms=4.2, mfc=C[s], mec="white", mew=0.4, label=nm(s)) for s in SRC]
h += [Line2D([], [], ls="", marker="^", ms=4.5, mfc="none", mec=ST.INK2, label="model: no arrival"), Line2D([], [], c=ST.INK2, lw=0.7, label="1:1"), Line2D([], [], c=ST.SPC, lw=0.5, ls=(0, (3, 2)), label="×3")]
fig.legend(handles=h, loc="lower left", ncol=7, fontsize=5.8, bbox_to_anchor=(14 / W, 7.5 / H), frameon=False, columnspacing=1.0, handletextpad=0.3)
fig.text(16 / W, 3.5 / H, "Arrival = ON-test onset (same rule and threshold for field and model). Model: median of the 9 field-like networks, bar 10–90 %; triangle: fewer than 5 networks give an arrival.",
         fontsize=5.3, color=ST.INK2, va="center")
ST.save(fig, STEM)
json.dump(S, open(CSV.replace(".csv", ".json"), "x", encoding="utf-8"), indent=1); print(json.dumps(S, indent=1))
