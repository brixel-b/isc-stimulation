"""Figure (24 Dec 2026, descriptive; Bernard 14:23 'like a time series showing the evolution of connectivity'): evolution through the six
stimulations (field order) of the sequential GE reconstruction (gains matched, zone-extended), G1 networks 27, 29, 45.
(a) cross-hole median dlog T, (b) dlog S (field-rate tests, Theis fits in field windows; out/scen_seq_v10); (c) share of field-silent pairs
that respond in the model (ON onset, signature s2); (d) invasion-percolation binding constriction (log T_b, change from pre) from the S1
and S3 stimulated intervals, (e) flow-backbone length (median over field sources, steady flow to the 160 m edge) (out/conn_seq_v1);
(f) during-stimulation proxy, Spearman field vs model PRP pressure ratio for the stimulation of that step (state after the step).
Field values after the whole sequence at the right of a-c. Lines: networks; shading: zone of the stimulation (orange S1, green S3).
v3: legend of d moved to the empty right-centre area (v2: touched the S1 lines); same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seq_v3.py -> figures_out/paper/fig_seq_v3.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seq_v3"); assert not os.path.exists(STEM + ".png"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
SEEDS = (27, 29, 45); ORD = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; ZN = dict(HS2="S1", HS4="S3", HS5="S3", HS3="S1", HS8="S1", HS1="S1"); CZ = dict(S1="#e66101", S3="#2e8b3a")
IV = dict(HS2="inj1p1", HS4="inj1p4", HS5="inj1p3", HS3="inj1p2", HS8="inj1p5", HS1="inj2p1"); IVZ = {"S1": [IV[h] for h in ORD if ZN[h] == "S1"], "S3": [IV[h] for h in ORD if ZN[h] == "S3"]}
FD = pd.read_csv(os.path.join(ROOT, "figures_out", "xhole_during_stim.csv")); FD = FD[FD.kind == "PRP"]
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
FT, FS = float((P.logT_post - P.logT_pre)[ok].median()), float((P.logS_post - P.logS_pre)[ok].median()); FG = json.load(open(os.path.join(EX, "out", "field_gained_on_v1.json")))["share_section"]
R = {sd: json.load(open(os.path.join(EX, "out", "scen_seq_v10", "v16u8", f"r{sd}.json"))) for sd in SEEDS}; SG = json.load(open(os.path.join(EX, "out", "scen_seq_v10", "v16u8_signatures_v3.json")))
CN = {sd: json.load(open(os.path.join(EX, "out", "conn_seq_v1", f"r{sd}.json"))) for sd in SEEDS}; ST_ = ["pre"] + [f"S{j}" for j in range(1, 7)]
def med(sd, k, key):
    pre, st = R[sd]["states"]["pre"], R[sd]["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    return float(np.median([st[p][key] - pre[p][key] for p in c]))
def rho(sd, h):
    f = FD[FD.hs == h].set_index("interval"); q = R[sd]["seq"][h]; ks = [k for k in f.index if k in q["r_after"]]
    return spearmanr(np.log10(f.loc[ks, "r"].clip(lower=1e-5)), np.log10(np.clip([q["r_after"][k] for k in ks], 1e-6, None)))[0]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import isc_style as ST
ST.apply(); W, H = 180, 120; fig = ST.figure(W, H); x = np.arange(7); MK = dict(zip(SEEDS, ["o", "s", "^"]))
pos = [(15, 68), (75, 68), (135, 68), (15, 16), (75, 16), (135, 16)]; AX = [ST.axes(fig, px, py, 41, 38) for px, py in pos]
def frame(ax, lab, field=None):
    for j, h in enumerate(ORD): ax.axvspan(j + 0.5, j + 1.5, color=CZ[ZN[h]], alpha=0.09, lw=0, zorder=0)
    ax.set_xticks(x); ax.set_xticklabels(["pre"] + ORD, fontsize=5.6, rotation=0); ax.set_xlim(-0.35, 6.9); ax.set_ylabel(lab)
    if field is not None: ax.plot([6.6], [field], marker="D", ms=4.5, c="#111111", zorder=4, clip_on=False); ax.text(6.42, field, "field", ha="right", va="center", fontsize=5.6)
def lines(ax, ys):
    for sd in SEEDS: ax.plot(x, ys[sd], c="#555555", lw=0.8, marker=MK[sd], ms=3.0, mfc="white", mew=0.7, zorder=3)
a, b, c, d, e, f = AX
lines(a, {sd: [0.0] + [med(sd, s, "logT") for s in ST_[1:]] for sd in SEEDS}); frame(a, "cross-hole Δlog T", FT); a.set_ylim(-0.05, 0.35)
lines(b, {sd: [0.0] + [med(sd, s, "logS") for s in ST_[1:]] for sd in SEEDS}); frame(b, "cross-hole Δlog S", FS); b.set_ylim(-0.25, 0.12)
lines(c, {sd: [0.0] + [SG[str(sd)][s]["s2"] for s in ST_[1:]] for sd in SEEDS}); frame(c, "share of field-silent\npairs gained", FG); c.set_ylim(-0.01, 0.16)
for z in ("S1", "S3"):
    for sd in SEEDS:
        m5 = lambda s: np.median([CN[sd]["states"][s]["M5"][k]["logT_b"] for k in IVZ[z]])
        d.plot(x, [m5(s) - m5("pre") for s in ST_], c=CZ[z], lw=0.8, marker=MK[sd], ms=3.0, mfc="white", mew=0.7, zorder=3)
frame(d, "invasion binding constriction\nΔlog T$_b$ (from intervals)")
d.legend(handles=[Line2D([], [], c=CZ[z], lw=1.0, label=f"{z} intervals") for z in ("S1", "S3")], loc="center right", bbox_to_anchor=(1.0, 0.42), fontsize=5.6, frameon=False)
lines(e, {sd: [np.median([v["L_flow"] for v in CN[sd]["states"][s]["M2"].values()]) - np.median([v["L_flow"] for v in CN[sd]["states"]["pre"]["M2"].values()]) for s in ST_] for sd in SEEDS})
frame(e, "flow-backbone length\nchange (m)")
for j, h in enumerate(ORD):
    rr = [rho(sd, h) for sd in SEEDS]
    f.scatter(j + 1 + np.array([-0.15, 0, 0.15]), rr, s=11, color=CZ[ZN[h]], edgecolor="white", lw=0.4, zorder=3); f.plot([j + 0.72, j + 1.28], [np.median(rr)] * 2, c=CZ[ZN[h]], lw=1.4)
frame(f, "during stimulation: ρ field vs\nmodel PRP pressure ratio"); f.axhline(0, c=ST.SPC, lw=0.5); f.set_ylim(-0.4, 1.0)
a.legend(handles=[Line2D([], [], c="#555555", lw=0.8, marker=MK[sd], ms=3.0, mfc="white", mew=0.7, label=f"network {sd}") for sd in SEEDS], loc="upper left", fontsize=5.6, frameon=False)
for ax in (d, e, f): ax.set_xlabel("after stimulation (field order)")
for ax, L in zip(AX, "abcdef"): ST.letter(ax, L, dx_mm=-12, dy_mm=1.5)
fig.text(15 / W, 0.8 / H, "Sequential GE: opening fitted to the measured interval gains, extended along the zone (λ 5 m), applied cumulatively.\nf: linear proxy "
         "(1 h constant-rate injection at the stimulated interval).", fontsize=5.6, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
