"""v7 (29 Dec 2026): v6 on the post-audit states (out/scen_gk9_v28; after-state GK9o2m, bridges from K9o2) with the gated steady solver of xh_mean_v5; same layout.
Illustration (25 Dec 2026, display only; Bernard 13:39: 'the same figure for the currently best network', after
fig_diversion_examples_v12.py): flow routes before (pre', sealed fractures closed) and after all six stimulations (K9o bridges) for two
pairs of G1 network 27: a 'winner' (largest per-pair dlog D among different-borehole pairs, apparent S down) and a 'left-behind' pair
(lowest dlog D, apparent S up). Steady injection at the source with the 160 m edge drained (dfnhm.backbone.steady_field; current model
boundary, the v12 figure used drained tunnels). Colour = |flux|/Q; kappa = (p_obs - p0)/(p_src - p0); white dashed = minimum diffusive
time-of-flight path (segment weight L / sqrt(T/S), storage per segment from the model's initial sub-cell storage fw.st0 for both states); orange X =
bottleneck of the widest path (boreholes conduits); faint red = segments opened by the bridges. Title values: per-pair Theis changes of
the field-window fits (out/scen_k9abl_v20/v16u8/r27.json), dlog kappa and dlog tau (shortest diffusive time).
v2: fastest-path dashes drawn with a dark outline so they show on the flow colours; source label placed left of the source (v1:
    overlapped the bottleneck cross in a); same data.
v3: source label below-left of the source (v2: covered the bottleneck cross in b); same data.
v4 (Bernard 13:46): row b replaced by INJ1-1 -> INJ2-4, a cross-hole pair whose fastest path changed (path overlap pre/after 0.39,
    kappa 0.36 -> 0.86, onset dlog D_app +0.66; Theis fits not available in both states, so dlog D and dlog S are shown as n/a); title adds the
    onset-based dlog D_app and the share of the fastest path kept.
v5 (Bernard 13:52 'ok'): after-state = GK9o (observed local gains around the stimulated intervals, gain-matched G, plus the K9o bridges;
    out/scen_gk9_v28), so the S1 side carries the local S1 gains; per-pair values from out/scen_gk9_v28/v16u8/r27.json; opened segments split
    into local gain-matched opening (orange) and bridges (red); zone labels at the stimulated intervals (site zones, data/hs_injection_points.csv);
    caption wording for the path overlap fixed.
v6 (Bernard 13:54): borehole/interval traces removed (borehole segments not drawn in any layer, including the fastest-path parts
    that run inside boreholes); same data.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_diversion27_v7.py -> figures_out/paper/fig_diversion27_v7.png/.pdf"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_diversion27_v7"); assert not os.path.exists(STEM + ".png")
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.backbone import steady_field
import dfnhm.backbone as _bb
from dfnhm import steady
from dfnhm.qc import gate, TOL_STEADY, TOL_BAL
QCREC = []
def _solve(net_, T, dn, dv, q=None):
    p, o = steady.solve(net_, T, dn, dv, q=q, t_connect=1e-14); r = steady.steady_qc(net_, T, p, dn, o, q=q, dir_vals=dv, t_connect=1e-14)
    v = np.asarray(dv, float); live = np.isfinite(p); exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / (v.max() - v.min()))
    r.update(max_excursion=exc, ok=bool(r['rel_residual'] <= TOL_STEADY and r['dir_balance'] <= TOL_BAL and exc <= 1e-8)); QCREC.append(r); gate(r); return p, o
_bb.solve = _solve
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra, minimum_spanning_tree, breadth_first_order
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0)
edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]; type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", "seg_27.npz")); R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", "r27.json")))
si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"]); n = len(X); bh = np.asarray(fw.S["bh"], bool)
L = np.maximum(np.asarray(net.seg_len), 1e-6); G = fw.Z.G if hasattr(fw.Z, "G") else None
# segment storage (pre' sub-cell storage aggregated by length, as in scen_v20.props)
Gs = fw.S["sub"]
try:
    st_seg = np.bincount(np.asarray(Gs["sid"]), np.asarray(Gs["l"]) * np.asarray(fw.st0), n_seg := len(L)) / L + fw.S["s_m"]
except Exception:
    st_seg = np.full(len(L), 1e-9); print("storage fallback: uniform (display only)")
b0, b1 = Z["b_pre"], Z["b_GK9o2m"]; bridged = (np.log10(Z["b_K9o2"]) - np.log10(b0)) > 0.3; opened = ((np.log10(b1) - np.log10(b0)) > 0.1) & ~bridged
def path_segments(pred, a, c):
    key = {}
    for k in range(len(si)): key.setdefault((min(si[k], sj[k]), max(si[k], sj[k])), k)
    out, x = [], c
    while x != a and x >= 0:
        p = pred[x]
        if p < 0: return []
        out.append(key[(min(p, x), max(p, x))]); x = p
    return out
def analyse(b, src, obs):
    f = steady_field(fw.m, b, "radial", src); a, c = int(net.wells[src]), int(net.wells[obs]); p0 = fw.m.p0
    q = np.abs(f["q"]) / abs(f["Q"]); q[~f["live"]] = 0; kap = (f["p"][c] - p0) / (f["p"][a] - p0)
    T = b ** 3 / (12 * fw.m.fluid.mu); w = L / np.sqrt(T / np.maximum(st_seg, 1e-300)); w = np.where(bh, 1e-9, w)
    d, pred = dijkstra(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr(), directed=False, indices=a, return_predecessors=True); tt = path_segments(pred, a, c)
    lT = np.log10(T); lTb = np.where(bh, lT.max() + 5, lT); wm = (lTb.max() + 1) - lTb
    Mst = minimum_spanning_tree(coo_matrix((wm, (si, sj)), shape=(n, n)).tocsr()); Mst = (Mst + Mst.T).tocsr(); _, pr = breadth_first_order(Mst, a, directed=False, return_predecessors=True)
    wp = path_segments(pr, a, c); wp = [k for k in wp if not bh[k]]; bn = wp[int(np.argmin(lTb[wp]))] if wp else None
    return q, kap, tt, bn, np.log10(d[c]), a, c
PAIRS = [("prp2p2", "inj1p4", "strengthened route"), ("inj1p1", "inj2p4", "rerouted")]
ZN = {"inj1p1": "S1.2", "inj1p2": "S1.1", "inj1p5": "S1.0", "inj2p1": "S1.3", "inj1p3": "S3.2", "inj1p4": "S3.1"}
NM = lambda k: k[:4].upper() + "-" + k[5:] + (f" ({ZN[k]})" if k in ZN else "")
s0, sK = R["states"]["pre"], R["states"]["GK9o2m"]
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm
import isc_style as ST
SEG = np.stack([X[si], X[sj]], 1); ST.apply(); W, H = 180, 158; fig = ST.figure(W, H); s = 50.0; gx = 4.0; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; rows = [91.0, 16.0]
for r, (pa, pb, kind) in enumerate(PAIRS):
    A0 = analyse(b0, pa, pb); A1 = analyse(b1, pa, pb); a, c = A0[5], A0[6]; pk = f"{pa}>{pb}"
    fit = "logT" in s0.get(pk, {}) and "logT" in sK.get(pk, {})
    dT = sK[pk]["logT"] - s0[pk]["logT"] if fit else np.nan; dS = sK[pk]["logS"] - s0[pk]["logS"] if fit else np.nan
    a_, b_ = s0.get(pk, {}).get("ton_on"), sK.get(pk, {}).get("ton_on"); dA = np.log10(a_ / b_) if a_ and b_ else np.nan
    t0s, t1s = set(A0[2]), set(A1[2]); keep = len(t0s & t1s) / max(len(t0s | t1s), 1)
    f2 = lambda v: "n/a" if not np.isfinite(v) else f"{v:+.2f}"
    P = X[[a, c]]; cx, cy = P.mean(0); half = max(14, 0.75 * np.ptp(P, 0).max() + 6)
    for col, (Aq, ttl) in enumerate(((A0, f"pre':  κ = {A0[1]:.2f}"), (A1, f"after all six (local gains + bridges):  κ = {A1[1]:.2f}"))):
        q, kap, tt, bn = Aq[:4]; ax = ST.axes(fig, x0s[col], rows[r], s, s)
        ax.add_collection(LineCollection(SEG[~bh], colors="#e0e0e0", lw=0.25, zorder=1))
        o = np.argsort(q); o = o[~bh[o]]; v = np.clip(q[o], 1e-4, 1); lc = LineCollection(SEG[o], array=v, cmap="viridis", norm=LogNorm(1e-4, 1), linewidths=0.25 + 1.8 * (np.log10(v) + 4) / 4, zorder=3); ax.add_collection(lc)
        if col == 1:
            ax.add_collection(LineCollection(SEG[opened & ~bh], colors="#ff7f0e", lw=1.6, alpha=0.55, zorder=4)); ax.add_collection(LineCollection(SEG[bridged & ~bh], colors="#d62728", lw=1.8, alpha=0.6, zorder=4))
        tt = [k for k in tt if not bh[k]]
        if tt:
            ax.add_collection(LineCollection(SEG[tt], colors="#222222", lw=2.2, zorder=5)); ax.add_collection(LineCollection(SEG[tt], colors="white", lw=1.1, linestyles=(0, (2.5, 1.5)), zorder=5.1))
        if bn is not None: ax.plot(*SEG[bn].mean(0), "X", ms=7, mfc="#ff9f1c", mec="#222222", mew=0.6, zorder=6)
        ax.plot(*X[a], "o", ms=5, mfc="#d62728", mec="#222222", mew=0.6, zorder=7); ax.plot(*X[c], "s", ms=5, mfc="white", mec="#222222", mew=0.6, zorder=7)
        ax.annotate(NM(pa), X[a], xytext=(-6, -11), ha="right", textcoords="offset points", fontsize=5.6, fontweight="bold", zorder=8, bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.8))
        ax.annotate(NM(pb), X[c], xytext=(5, -9), textcoords="offset points", fontsize=5.6, fontweight="bold", zorder=8, bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.8))
        ax.set_xlim(cx - half, cx + half); ax.set_ylim(cy - half, cy + half); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title(ttl, fontsize=6.4, pad=3)
    ax = ST.axes(fig, x0s[2], rows[r], s, s); q0, q1 = A0[0], A1[0]; dq = np.log10(np.clip(q1, 1e-6, None)) - np.log10(np.clip(q0, 1e-6, None)); sel = (np.maximum(q0, q1) > 1e-3) & ~bh; o = np.argsort(np.abs(dq[sel]))
    ax.add_collection(LineCollection(SEG[~bh], colors="#e8e8e8", lw=0.25, zorder=1))
    lcd = LineCollection(SEG[sel][o], array=dq[sel][o], cmap="RdBu_r", norm=TwoSlopeNorm(0, -1.5, 1.5), linewidths=1.0, zorder=3); ax.add_collection(lcd)
    ax.plot(*X[a], "o", ms=5, mfc="#d62728", mec="#222222", mew=0.6, zorder=7); ax.plot(*X[c], "s", ms=5, mfc="white", mec="#222222", mew=0.6, zorder=7)
    ax.set_xlim(cx - half, cx + half); ax.set_ylim(cy - half, cy + half); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title("change in flow (log |flux|)", fontsize=6.4, pad=3)
    fig.text(4 / W, (rows[r] + s + 7.5) / H, f"{'ab'[r]}.  {NM(pa)} → {NM(pb)} ({kind})\nΔlog D = {f2(dT - dS)},  Δlog S$_{{app}}$ = {f2(dS)},  Δlog D$_{{app}}$ = {f2(dA)},  Δlog κ = {np.log10(A1[1] / A0[1]):+.2f},  Δlog τ = {A1[4] - A0[4]:+.2f},  path kept {keep:.2f}",
             fontsize=6.0, fontweight="bold", va="bottom")
    if r == 0:
        cb = fig.colorbar(lc, cax=ST.axes(fig, x0s[2] + s + 3.5, rows[0] + 6, 2.0, s - 12)); cb.set_label("|flux| / Q (a, b: columns 1-2)", fontsize=5.6); cb.ax.tick_params(labelsize=5.2); cb.outline.set_edgecolor(ST.SPC)
    else:
        cb2 = fig.colorbar(lcd, cax=ST.axes(fig, x0s[2] + s + 3.5, rows[1] + 6, 2.0, s - 12)); cb2.set_label("Δlog |flux| (column 3)", fontsize=5.6); cb2.ax.tick_params(labelsize=5.2); cb2.outline.set_edgecolor(ST.SPC)
fig.text(4 / W, 1.0 / H, "G1 network 27; steady injection at the source (red dot), 160 m edge drained; white dashed: fastest diffusive path to the observer (square;\n"
         "storage held at pre'; parts inside boreholes not drawn); orange X: bottleneck of the widest path; orange: local gain-matched opening at the stimulated intervals;\nred: bridges (best-placed ≤ 5 m per stimulation). Δlog D, Δlog S: per-pair Theis changes; Δlog D$_{app}$: onsets; path kept: fraction of the fastest-path segments shared\nbefore and after. Zones: site labels of the stimulated intervals. Display only.", fontsize=5.0, color=ST.INK2, va="bottom")
ST.save(fig, STEM)
