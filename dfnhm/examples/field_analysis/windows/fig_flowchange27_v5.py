"""v5 (25 Dec, bug fix): the dipole normalisation took Q from out[0] (node 0, zero flow) instead of the source node, so every route share
was ~1e292 and every connected segment counted for every pair (v2-v4 maps and zone means invalid). Q now = |net flow at the source node|.
Threshold 1e-2 of the pair flow kept from v4.
v4 (25 Dec, amendment after seeing v3, display): route threshold raised from 1e-3 to 1e-2 of the pair flow (v3: the dipole routes
without other boundaries spread over almost the whole network, so every map was saturated and widths uninformative); width ~ sqrt(pairs);
bridge/local outlines drawn above the routes; panel d title corrected.
v3 (Bernard 14:04): per-pair changes from the model's own simulated cross-hole tests, GK9o vs pre' (out/scen_gk9_v25/v16u8/r27.json):
(a) onset-based dlog D_app for all model pairs with onsets in both states, (b) Theis dlog D for pairs fitted in both, (c) field onset change on the
same routes for comparison; the model dipole flux-change panel of v2 is dropped (dominated by the floor on sealed segments).
Original docstring: Figure (25 Dec 2026, descriptive; Bernard 14:03 'use the post-stimulation cross-hole tests ... that's our evidence for the change in
connectivity'; definitions in the running log before computing): field evidence of the repeat (pre/post) cross-hole tests placed on model
routes, G1 network 27. Route of each field pair (out/windows/pairs.csv, 204 pairs): model dipole flow between source (p0 + dp) and observer
(p0), no other boundary (dfnhm.flow.solve), in pre' (sealed closed) and in GK9o (local gain-matched opening + bridges); route share
w = max(q_pre, q_post)/Q, segments used if w >= 1e-3, boreholes excluded. Field change per pair: (a) onset-based dlog D_app (out/onset/pairs.csv,
finite for 50 pairs); (b) response change +1 gained (NO RESPONSE -> RESPONDS), -1 lost, 0 kept (ND excluded). Per segment: sum(w * change) / sum(w)
over the pairs using it; line width = number of pairs. (c) model dipole flux change log10(q_post/q_pre), averaged the same way over all pairs.
(d) per zone (S1, S3, background, bridges): length x weight averaged field onset change, response change and model flux change.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_flowchange27_v5.py -> figures_out/paper/fig_flowchange27_v5.png/.pdf, out/flowchange27_v5.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_flowchange27_v5"); OUTJ = os.path.join(EX, "out", "flowchange27_v5.json")
assert not os.path.exists(STEM + ".png")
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
    p, out = solve(net, T, np.array([a, c]), np.array([p0 + 1e4, p0])); q = segment_flux(net, T, p); Q = abs(out[a])
    return np.abs(q) / max(Q, 1e-300)
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]
FON = {(a_, b_): float(d_) for a_, b_, d_ in zip(O.source, O.obs, O.dlog_ton)}
RR = json.load(open(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", "r27.json"))); s0, s1 = RR["states"]["pre"], RR["states"]["GK9o"]
acc = {k: (np.zeros(len(L)), np.zeros(len(L)), np.zeros(len(L), int)) for k in ("sim_on", "sim_D", "field_on")}; nP = {k: 0 for k in acc}
pairs = sorted({tuple(k.split(">")) for k in s0} | set(FON))
for s_, o_ in pairs:
    if s_ not in net.wells or o_ not in net.wells: continue
    pk = f"{s_}>{o_}"; vals = {}
    t0, t1 = s0.get(pk, {}).get("ton_on"), s1.get(pk, {}).get("ton_on")
    if t0 and t1 and np.isfinite(t0) and np.isfinite(t1) and t0 > 0 and t1 > 0 and not (t0 <= 20 and t1 <= 20): vals["sim_on"] = float(np.log10(t0 / t1))
    if "logT" in s0.get(pk, {}) and "logT" in s1.get(pk, {}): vals["sim_D"] = float((s1[pk]["logT"] - s0[pk]["logT"]) - (s1[pk]["logS"] - s0[pk]["logS"]))
    if (s_, o_) in FON: vals["field_on"] = FON[(s_, o_)]
    if not vals: continue
    a, c = int(net.wells[s_]), int(net.wells[o_]); q0 = dipole(T0, a, c); q1 = dipole(T1, a, c); w = np.maximum(q0, q1); use = (w >= 1e-2) & ~bh
    for k, v in vals.items():
        n_, d_, c_ = acc[k]; n_[use] += w[use] * v; d_[use] += w[use]; c_[use] += 1; nP[k] += 1
print("pairs used", nP)
MEAN = {k: np.where(acc[k][2] > 0, acc[k][0] / np.where(acc[k][1] > 0, acc[k][1], 1), np.nan) for k in acc}
ZC = [("S1", "S1"), ("S3", "S3"), ("bg", "background"), ("bridge", "bridges")]; ZS = {}
for z, lab in ZC:
    ZS[lab] = {}
    for k in acc:
        m = (acc[k][2] > 0) & (zcat == z); wl = L[m] * acc[k][1][m]
        ZS[lab][k] = float(np.sum(wl * MEAN[k][m]) / np.sum(wl)) if wl.sum() > 0 else None
    ZS[lab]["len_used_field"] = float(L[(acc["field_on"][2] > 0) & (zcat == z)].sum())
print(json.dumps(ZS, indent=0))
if not os.path.exists(OUTJ): json.dump(dict(pairs_used=nP, zones=ZS), open(OUTJ, "x"), indent=1)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
import isc_style as ST
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 26.5, c0[0] + 26.5); YL = (c0[1] - 26.5, c0[1] + 26.5)
ST.apply(); W, H = 180, 154; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; yA = 84.0
PAN = [("sim_on", "simulated: onset Δlog D$_{app}$", TwoSlopeNorm(0, -0.6, 0.6), "RdBu_r"), ("sim_D", "simulated: Theis Δlog D", TwoSlopeNorm(0, -1.0, 1.0), "RdBu_r"),
       ("field_on", "field: onset Δlog D$_{app}$", TwoSlopeNorm(0, -0.6, 0.6), "RdBu_r")]
for j, (k, ttl, nrm, cm) in enumerate(PAN):
    ax = ST.axes(fig, x0s[j], yA, s, s); ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    cnt = acc[k][2]; u = cnt > 0; ax.add_collection(LineCollection(SEG[~bh & ~u], colors="#ececec", lw=0.25, zorder=1))
    ax.add_collection(LineCollection(SEG[bridged], colors="#111111", lw=1.0, capstyle="round", zorder=4)); ax.add_collection(LineCollection(SEG[local], colors="#ff7f0e", lw=1.0, capstyle="round", zorder=4))
    o = np.where(u)[0]; o = o[np.argsort(cnt[o])]; mx = max(cnt.max(), 2)
    lc = LineCollection(SEG[o], array=MEAN[k][o], cmap=cm, norm=nrm, linewidths=0.25 + 1.6 * np.sqrt((cnt[o] - 1) / (mx - 1)), zorder=3); ax.add_collection(lc)
    for w_ in sorted(set(P.source) | set(P.obs)):
        if w_ in net.wells: ax.plot(*X[net.wells[w_]][:2], "o", ms=2.6, mfc="white", mec="#222222", mew=0.5, zorder=5)
    ax.set_title(f"{ttl}\n({nP[k]} pairs; width = pairs using the segment, max {cnt.max()})", fontsize=5.9, pad=3); ST.letter(ax, "abc"[j], dx_mm=-1.0, dy_mm=6.0)
    cb = fig.colorbar(lc, cax=ST.axes(fig, x0s[j] + 6, yA - 6.0, s - 12, 1.8), orientation="horizontal", extend="both"); cb.ax.tick_params(labelsize=5.0); cb.outline.set_edgecolor(ST.SPC)
dax = ST.axes(fig, 16, 22, 160, 40); labs = [l for _, l in ZC]; xx = np.arange(4); wd = 0.26
for i, (k, col, lab) in enumerate((("sim_on", "#b2182b", "simulated onset Δlog D$_{app}$"), ("sim_D", "#ef8a62", "simulated Theis Δlog D"), ("field_on", "#222222", "field onset Δlog D$_{app}$"))):
    v = [ZS[l][k] if ZS[l][k] is not None else np.nan for l in labs]; dax.bar(xx + (i - 1) * wd, v, wd, color=col, alpha=0.85, label=lab)
dax.axhline(0, c=ST.SPC, lw=0.6); dax.set_xticks(xx); dax.set_xticklabels(["S1 fault zones", "S3 fault zones", "background fractures", "bridges (reactivated)"], fontsize=5.8)
dax.set_ylabel("route-weighted mean change"); dax.legend(fontsize=5.2, frameon=False, ncol=3, loc="upper left"); dax.set_title("by structure: route-weighted mean change", fontsize=6.2, pad=3); ST.letter(dax, "d", dx_mm=-12, dy_mm=1.5)
fig.legend(handles=[Line2D([], [], c="#111111", lw=1.0, label="bridge"), Line2D([], [], c="#ff7f0e", lw=1.0, label="local opening"), Line2D([], [], ls="", marker="o", ms=3, mfc="white", mec="#222222", label="test interval")],
           loc="lower left", bbox_to_anchor=(4 / W, 6.0 / H), ncol=3, fontsize=5.4, frameon=False, handlelength=1.6)
fig.text(4 / W, 0.8 / H, "Per-pair changes of the simulated cross-hole tests (after all six vs before; local gain-matched opening + bridges) and of the field repeat tests, placed on the model routes\n"
         "of each pair (dipole flow source → observer in network 27, before and after; segments carrying ≥ 1 % of the pair flow in either state, weighted by that share).\n"
         "Model routes are one realisation. Boreholes not drawn; view 53 m × 53 m.", fontsize=5.0, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
