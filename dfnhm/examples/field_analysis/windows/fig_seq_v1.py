"""Figure (24 Dec 2026, descriptive; Bernard 14:23): sequential reconstruction of the six stimulations (GE, gains matched, zone-extended),
G1 networks 27, 29, 45 (out/scen_seq_v10). (a) cross-hole median dlog T and (b) dlog S after each step (field-rate tests, Theis fits in the
field windows); field values after the whole sequence at the right. (c) during-stimulation proxy: Spearman between field and model log
(dp_PRP / dp_inj) over the 7 PRP intervals, model state after the step (dots = networks, bar = median), coloured by the stimulated zone.
(d, e) example: field vs model log ratio for HS5 (S3) and HS3 (S1), network 27.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_seq_v1.py -> figures_out/paper/fig_seq_v1.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_seq_v1"); assert not os.path.exists(STEM + ".png"); sys.path.insert(0, os.path.join(EX, "field_analysis"))
SEEDS = (27, 29, 45); ORD = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; ZN = dict(HS2="S1", HS4="S3", HS5="S3", HS3="S1", HS8="S1", HS1="S1"); CZ = dict(S1="#e66101", S3="#2e8b3a")
FD = pd.read_csv(os.path.join(ROOT, "figures_out", "xhole_during_stim.csv")); FD = FD[FD.kind == "PRP"]
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
FT, FS = float((P.logT_post - P.logT_pre)[ok].median()), float((P.logS_post - P.logS_pre)[ok].median())
R = {sd: json.load(open(os.path.join(EX, "out", "scen_seq_v10", "v16u8", f"r{sd}.json"))) for sd in SEEDS}
def med(sd, k, key):
    pre, st = R[sd]["states"]["pre"], R[sd]["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    return float(np.median([st[p][key] - pre[p][key] for p in c]))
def lr(sd, h):
    f = FD[FD.hs == h].set_index("interval"); q = R[sd]["seq"][h]; ks = [k for k in f.index if k in q["r_after"]]
    return np.log10(f.loc[ks, "r"].clip(lower=1e-5)).values, np.log10(np.clip([q["r_after"][k] for k in ks], 1e-6, None)), f.loc[ks, "resp"].values.astype(bool)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import isc_style as ST
ST.apply(); W, H = 180, 120; fig = ST.figure(W, H)
a = ST.axes(fig, 15, 70, 46, 38); b = ST.axes(fig, 75, 70, 46, 38); c = ST.axes(fig, 134, 70, 42, 38)
d = ST.axes(fig, 15, 13, 38, 38); e = ST.axes(fig, 75, 13, 38, 38)
x = np.arange(7); MK = dict(zip(SEEDS, ["o", "s", "^"]))
for ax, key, fv, lab in ((a, "logT", FT, "cross-hole Δlog T (median)"), (b, "logS", FS, "cross-hole Δlog S (median)")):
    for sd in SEEDS:
        y = [0.0] + [med(sd, f"S{j}", key) for j in range(1, 7)]; ax.plot(x, y, c="#555555", lw=0.8, marker=MK[sd], ms=3.2, mfc="white", mew=0.7, zorder=3, label=f"network {sd}")
    ax.axhline(0, c=ST.SPC, lw=0.5); ax.plot([6.55], [fv], marker="D", ms=5, c="#111111", zorder=4, clip_on=False); ax.text(6.4, fv, "field ", ha="right", va="center", fontsize=5.8)
    for j, h in enumerate(ORD): ax.axvspan(j + 0.5, j + 1.5, color=CZ[ZN[h]], alpha=0.08, lw=0, zorder=0)
    ax.set_xticks(x); ax.set_xticklabels(["pre"] + ORD, fontsize=5.8); ax.set_xlim(-0.3, 6.8); ax.set_ylabel(lab); ax.set_xlabel("after stimulation (field order)")
a.set_ylim(-0.05, 0.35); b.set_ylim(-0.25, 0.12); a.legend(loc="upper left", fontsize=5.6, frameon=False, handletextpad=0.3)
for j, h in enumerate(ORD):
    rr = [spearmanr(*lr(sd, h)[:2])[0] for sd in SEEDS]
    c.scatter(j + np.array([-0.15, 0, 0.15]), rr, s=11, color=CZ[ZN[h]], edgecolor="white", lw=0.4, zorder=3); c.plot([j - 0.28, j + 0.28], [np.median(rr)] * 2, c=CZ[ZN[h]], lw=1.4)
c.axhline(0, c=ST.SPC, lw=0.5); c.set_xticks(range(6)); c.set_xticklabels(ORD, fontsize=5.8); c.set_ylim(-0.4, 1.0); c.set_xlim(-0.6, 5.6)
c.set_ylabel("Spearman ρ, field vs model\nPRP pressure ratio"); c.set_xlabel("stimulation")
from matplotlib.lines import Line2D
c.legend(handles=[Line2D([], [], ls="", marker="o", ms=4, mfc=CZ[z], mec="white", label=f"{z} stimulation") for z in ("S1", "S3")], loc="lower right", fontsize=5.6, frameon=False, handletextpad=0.2)
for ax, h in ((d, "HS5"), (e, "HS3")):
    fx, my, rs = lr(27, h); ax.scatter(fx[rs], my[rs], s=14, color=CZ[ZN[h]], edgecolor="white", lw=0.4, zorder=3, label="field responds")
    ax.scatter(fx[~rs], my[~rs], s=14, facecolor="white", edgecolor=CZ[ZN[h]], lw=0.7, zorder=3, label="no field response")
    ax.set_xlabel("field log(Δp$_{PRP}$ / Δp$_{inj}$)"); ax.set_ylabel("model log ratio (after step)")
    ax.set_title(f"{h} ({ZN[h]}), network 27: ρ {spearmanr(fx, my)[0]:.2f}", fontsize=6.4, pad=3); ax.legend(loc="upper left", fontsize=5.4, frameon=False, handletextpad=0.2)
    lo_, hi_ = min(fx.min(), my.min()) - 0.3, max(fx.max(), my.max()) + 0.6; ax.set_xlim(lo_, hi_); ax.set_ylim(lo_, hi_)
fig.text(124 / W, 46 / H, "Shading in a, b: stimulated zone\n(orange S1, green S3).\n\nGE: opening fitted to the measured\ninterval gains, extended along the\nzone (λ 5 m); applied cumulatively.\n"
         "c-e: linear proxy (1 h constant-rate\ninjection at the stimulated interval);\nthe stimulations themselves are not\nsimulated.", fontsize=5.8, color=ST.INK2, va="top")
for ax, L in zip((a, b, c, d, e), "abcde"): ST.letter(ax, L, dx_mm=-12 if L in "ad" else -11, dy_mm=1.5)
ST.save(fig, STEM)
