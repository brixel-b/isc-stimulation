"""Figure (25 Dec 2026, descriptive; Bernard 14:03 'use the post-stimulation cross-hole tests ... that's our evidence for the change in
connectivity'; definitions in the running log before computing): field evidence of the repeat (pre/post) cross-hole tests placed on model
routes, G1 network 27. Route of each field pair (out/windows/pairs.csv, 204 pairs): model dipole flow between source (p0 + dp) and observer
(p0), no other boundary (dfnhm.flow.solve), in pre' (sealed closed) and in GK9o (local gain-matched opening + bridges); route share
w = max(q_pre, q_post)/Q, segments used if w >= 1e-3, boreholes excluded. Field change per pair: (a) onset-based dlog D_app (out/onset/pairs.csv,
finite for 50 pairs); (b) response change +1 gained (NO RESPONSE -> RESPONDS), -1 lost, 0 kept (ND excluded). Per segment: sum(w * change) / sum(w)
over the pairs using it; line width = number of pairs. (c) model dipole flux change log10(q_post/q_pre), averaged the same way over all pairs.
(d) per zone (S1, S3, background, bridges): length x weight averaged field onset change, response change and model flux change.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flowchange27_v2.py -> figures_out/paper/fig_flowchange27_v2.png/.pdf, out/flowchange27_v2.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flowchange27_v2"); OUTJ = os.path.join(EX, "out", "flowchange27_v2.json")
assert not os.path.exists(STEM + ".png") and not os.path.exists(OUTJ)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.flow import solve, segment_flux
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; Zm = fw.Z; X = np.asarray(net.nodes)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", "seg_27.npz")); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
bh = np.asarray(fw.S["bh"], bool); L = np.asarray(net.seg_len); SEG = np.stack([X[si], X[sj]], 1); mu = fw.m.fluid.mu; p0 = fw.m.p0
fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; FN = list(Zm.FNAMES); zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone])
b0, b1 = Z["b_pre"], Z["b_GK9o"]; bridged = ((np.log10(Z["b_K9o"]) - np.log10(b0)) > 0.3) & ~bh; local = ((np.log10(b1) - np.log10(b0)) > 0.1) & ~bridged & ~bh
zcat = np.where(bridged, "bridge", zs)
T0, T1 = b0 ** 3 / (12 * mu), b1 ** 3 / (12 * mu)
def dipole(T, a, c):
    p, out = solve(net, T, np.array([a, c]), np.array([p0 + 1e4, p0])); q = segment_flux(net, T, p); Q = abs(out[0]) if np.ndim(out) else abs(out)
    return np.abs(q) / max(Q, 1e-300)
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")).set_index(["source", "obs"])
acc = {k: (np.zeros(len(L)), np.zeros(len(L)), np.zeros(len(L), int)) for k in ("on", "resp", "model")}; nP = dict(on=0, resp=0, model=0)
for s_, o_, pc, qc in zip(P.source, P.obs, P.pre_class, P.post_class):
    if s_ not in net.wells or o_ not in net.wells: continue
    a, c = int(net.wells[s_]), int(net.wells[o_]); q0 = dipole(T0, a, c); q1 = dipole(T1, a, c); w = np.maximum(q0, q1); use = (w >= 1e-3) & ~bh
    vals = {"model": np.log10(np.maximum(q1, 1e-6) / np.maximum(q0, 1e-6))}
    don = O.dlog_ton.get((s_, o_), np.nan) if (s_, o_) in O.index else np.nan
    if np.isfinite(don): vals["on"] = np.full(len(L), float(don))
    if pc in ("RESPONDS", "NO RESPONSE") and qc in ("RESPONDS", "NO RESPONSE"): vals["resp"] = np.full(len(L), float((qc == "RESPONDS") - (pc == "RESPONDS")))
    for k, v in vals.items():
        n_, d_, c_ = acc[k]; n_[use] += w[use] * v[use]; d_[use] += w[use]; c_[use] += 1; nP[k] += 1
print("pairs used", nP)
MEAN = {k: np.where(acc[k][2] > 0, acc[k][0] / np.where(acc[k][1] > 0, acc[k][1], 1), np.nan) for k in acc}
ZC = [("S1", "S1"), ("S3", "S3"), ("bg", "background"), ("bridge", "bridges")]; ZS = {}
for z, lab in ZC:
    ZS[lab] = {}
    for k in acc:
        m = (acc[k][2] > 0) & (zcat == z); wl = L[m] * acc[k][1][m]
        ZS[lab][k] = float(np.sum(wl * MEAN[k][m]) / np.sum(wl)) if wl.sum() > 0 else None
    ZS[lab]["len_used_on"] = float(L[(acc["on"][2] > 0) & (zcat == z)].sum())
print(json.dumps(ZS, indent=0))
json.dump(dict(pairs_used=nP, zones=ZS), open(OUTJ, "x"), indent=1)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import isc_style as ST
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 26.5, c0[0] + 26.5); YL = (c0[1] - 26.5, c0[1] + 26.5)
ST.apply(); W, H = 180, 150; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; yA = 84.0
PAN = [("on", "field: onset Δlog D$_{app}$ on the pair routes", TwoSlopeNorm(0, -0.5, 0.5), "RdBu_r"), ("resp", "field: responses gained (+1) / lost (−1)", TwoSlopeNorm(0, -1, 1), "PuOr_r"),
       ("model", "model: dipole flux change Δlog |flux|", TwoSlopeNorm(0, -1.5, 1.5), "RdBu_r")]
for j, (k, ttl, nrm, cm) in enumerate(PAN):
    ax = ST.axes(fig, x0s[j], yA, s, s); ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    cnt = acc[k][2]; u = cnt > 0; ax.add_collection(LineCollection(SEG[~bh & ~u], colors="#ececec", lw=0.25, zorder=1))
    ax.add_collection(LineCollection(SEG[bridged], colors="#d62728", lw=3.2, alpha=0.45, capstyle="round", zorder=2)); ax.add_collection(LineCollection(SEG[local], colors="#ff7f0e", lw=2.4, alpha=0.45, capstyle="round", zorder=2))
    o = np.where(u)[0]; o = o[np.argsort(cnt[o])]; mx = max(cnt.max(), 2)
    lc = LineCollection(SEG[o], array=MEAN[k][o], cmap=cm, norm=nrm, linewidths=0.3 + 1.7 * (cnt[o] - 1) / (mx - 1), zorder=3); ax.add_collection(lc)
    for w_ in sorted(set(P.source) | set(P.obs)):
        if w_ in net.wells: ax.plot(*X[net.wells[w_]][:2], "o", ms=2.6, mfc="white", mec="#222222", mew=0.5, zorder=5)
    ax.set_title(f"{ttl}\n({nP[k]} pairs; width = pairs using the segment, max {cnt.max()})", fontsize=5.9, pad=3); ST.letter(ax, "abc"[j], dx_mm=-1.0, dy_mm=1.5)
    cb = fig.colorbar(lc, cax=ST.axes(fig, x0s[j] + 6, yA - 6.0, s - 12, 1.8), orientation="horizontal", extend="both" if k != "resp" else "neither"); cb.ax.tick_params(labelsize=5.0); cb.outline.set_edgecolor(ST.SPC)
dax = ST.axes(fig, 16, 18, 160, 42); labs = [l for _, l in ZC]; xx = np.arange(4); wd = 0.26
for i, (k, col, lab) in enumerate((("on", "#b2182b", "field onset Δlog D$_{app}$"), ("resp", "#8c510a", "field response change (gained − lost)"), ("model", "#555555", "model dipole Δlog |flux|"))):
    v = [ZS[l][k] if ZS[l][k] is not None else np.nan for l in labs]; dax.bar(xx + (i - 1) * wd, v, wd, color=col, alpha=0.85 if i < 2 else 0.6, label=lab)
dax.axhline(0, c=ST.SPC, lw=0.6); dax.set_xticks(xx); dax.set_xticklabels(["S1 fault zones", "S3 fault zones", "background fractures", "bridges (reactivated)"], fontsize=5.8)
dax.set_ylabel("route-weighted mean change"); dax.legend(fontsize=5.2, frameon=False, ncol=3, loc="upper left"); dax.set_title("by structure: where the routes of the field pairs run", fontsize=6.2, pad=3); ST.letter(dax, "d", dx_mm=-12, dy_mm=1.5)
fig.legend(handles=[Line2D([], [], c="#d62728", lw=3, alpha=0.45, label="bridge"), Line2D([], [], c="#ff7f0e", lw=2.4, alpha=0.45, label="local opening"), Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec="#222222", label="test interval")],
           loc="lower left", bbox_to_anchor=(4 / W, 6.0 / H), ncol=3, fontsize=5.4, frameon=False, handlelength=1.6)
fig.text(4 / W, 0.8 / H, "Field changes from the repeat (pre/post) cross-hole tests, placed on the model routes of each pair (dipole flow source → observer in network 27, before and after; segments carrying ≥ 0.1 %\n"
         "of the pair flow in either state, weighted by that share). Model routes are one realisation; the field values are the evidence. Boreholes not drawn; view 53 m × 53 m.", fontsize=5.0, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
