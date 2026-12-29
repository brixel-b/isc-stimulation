"""v4 (29 Dec 2026): v3 on the post-audit states (out/scen_gk9_v28: pre' vs GK9o2m = bridges + re-matched gain-matched local opening; bridges drawn
from K9o2) with the gated steady solver of xh_mean_v5 (t_connect 1e-14, maximum-principle tolerance 1e-8); caption reads the bridges from r27.json.
Figure (25 Dec 2026, descriptive; Bernard 08:31): what lies behind the network-27 connectivity evolution (fig_seq27_dates_v3), before (pre' =
sealed fractures closed) and after all six stimulations (K9o: best-placed 5 m bridges HS4 -> PRP1-3, HS3 -> PRP1-2, HS1 -> INJ1-2).
Apertures from out/scen_gk9_v28 (seg_27.npz); per-pair fits from its r27.json (the values whose medians end the evolution plot).
Row 1: steady flow from INJ1-1 to the 160 m edge (diagnostic boundary), |q|/Q per segment, before and after, and the change log10(after / before)
       for segments carrying >= 1e-3 of the flow in either state; channelling d_Q and L90 as fig_channel_ip_v2.
Row 2: invasion percolation from INJ1-1 until the cluster reaches 25 m (boreholes conduits; cross = binding constriction), before and after;
       (f) pair bottleneck log T* (maximin path through rock, boreholes conduits, as constriction_v1) for every model pair, before vs after.
Row 3: per-pair changes of the field-window Theis fits (dlog T, dlog S, dlog D = dlog T - dlog S), model network 27 and field; vertical lines = medians.
v3: empty bottom margin removed (all rows 7 mm lower), stray space in the caption removed; same data.
v2: rows raised so the colour bars clear the x label of f; legend of g moved to the upper right (v1: over the bars); caption names the five pieces.
usage (from dfnhm/examples/field_analysis/windows): python3 fig_prepost27_v4.py -> figures_out/paper/fig_prepost27_v4.png/.pdf"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
STEM = os.path.join(ROOT, "figures_out", "paper", "fig_prepost27_v4"); assert not os.path.exists(STEM + ".png")
SEED, SRC = 27, "inj1p1"; os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json")))
I = C.setup_env("v16u8", CAL, 160); M = C.Model(I, SEED); fw = M.fw; net = fw.m.net
cwd = os.getcwd(); import p2m_metrics as PM, perc4_radial_theory as P4; os.chdir(cwd)
from dfnhm.backbone import analyse
import dfnhm.backbone as _bb
from dfnhm import steady
from dfnhm.qc import gate, TOL_STEADY, TOL_BAL
QCREC = []
def _solve(net_, T, dn, dv, q=None):
    p, o = steady.solve(net_, T, dn, dv, q=q, t_connect=1e-14); r = steady.steady_qc(net_, T, p, dn, o, q=q, dir_vals=dv, t_connect=1e-14)
    v = np.asarray(dv, float); live = np.isfinite(p); exc = float(max(0.0, np.max(v.min() - p[live]), np.max(p[live] - v.max())) / (v.max() - v.min()))
    r.update(max_excursion=exc, ok=bool(r['rel_residual'] <= TOL_STEADY and r['dir_balance'] <= TOL_BAL and exc <= 1e-8)); QCREC.append(r); gate(r); return p, o
_bb.solve = _solve
X = np.asarray(net.nodes); lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
type(net).outer_nodes = property(lambda self: edge)
Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{SEED}.npz")); R = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{SEED}.json")))
NB = sum(1 for v in R['k9'].values() if v.get('target'))
si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"]) and np.array_equal(sj, Z["seg_j"])
ln = np.asarray(net.seg_len); bh = np.asarray(fw.S["bh"], bool); n = len(X); SEG = np.stack([X[si], X[sj]], 1)
ST_ = [("pre", "Before (pre')", Z["b_pre"]), ("post", "After all six (GK9o2m)", Z["b_GK9o2m"])]; BR = np.abs(np.log10(Z["b_K9o2"] / Z["b_pre"])) > 1e-6
_, _, _, a_to, a_seg, ptr = PM._graph(net); s0 = int(net.wells[SRC]); dn = np.hypot(*(X - X[s0]).T)
lt = lambda b: np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
def bottleneck(w, pairs):
    o = np.argsort(-w); par = np.arange(n); res = {}; todo = {i: p for i, p in enumerate(pairs)}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for e in o:
        a, b = f(si[e]), f(sj[e])
        if a == b: continue
        par[a] = b
        for i in [i for i, (u, v) in todo.items() if f(u) == f(v)]: res[i] = float(w[e]); del todo[i]
        if not todo: break
    return np.array([res.get(i, np.nan) for i in range(len(pairs))])
PN = [tuple(x) for x in Z["pair_nodes"]]; PK = [str(p).replace("|", ">") for p in Z["pairs"]]
S = {}
for k, _, b in ST_:
    A = analyse(fw.m, b, mode="radial", well=SRC); q = np.abs(A["field"]["q"]) / abs(A["Q"]); live = A["field"]["live"]; q[~live] = 0
    w = ln * q; oo = np.argsort(-w[live]); cum = np.cumsum(w[live][oo]) / w[live].sum(); L90 = ln[live][oo][:np.searchsorted(cum, 0.9) + 1].sum() / ln[live].sum()
    Tl = np.where(bh, lt(b).max() + 5, lt(b)); Tq, rq, sq = P4.invasion_from(n, ptr, a_to, Tl[a_seg], a_seg, s0, dn); k25 = np.searchsorted(rq, 25, side="left") + 1; ib = int(np.argmin(Tq[:k25]))
    Tb = bottleneck(np.where(bh, np.inf, lt(b)), PN); Tb[~np.isfinite(Tb)] = np.nan
    S[k] = dict(q=q, dQ=float(A["d_Q"]), L90=float(L90), sq=sq[:k25], Tb=float(Tq[ib]), sb=int(sq[ib]), rb=float(rq[ib]), Tstar=Tb)
    print(k, "dQ %.3f L90 %.3f | IP logT_b %.2f at %.1f m | pair T* median %.2f" % (S[k]["dQ"], S[k]["L90"], S[k]["Tb"], S[k]["rb"], np.nanmedian(Tb)))
dTs = S["post"]["Tstar"] - S["pre"]["Tstar"]
GF = json.load(open(os.path.join(EX, "out", "field_gained_on_v1.json"))); GAIN = {p["pair"] for p in GF["pairs"] if p.get("gained")}
gm = np.array([p in GAIN for p in PK]); print("pairs", len(PK), "T* up > 0.1:", int(np.nansum(dTs > 0.1)), "of which field-gained", int(np.nansum((dTs > 0.1) & gm)), "| field-gained pairs in model", int(gm.sum()))
pre, post = R["states"]["pre"], R["states"]["GK9o2m"]; c = [p for p in pre if "logT" in pre[p] and "logT" in post.get(p, {})]
mt = np.array([post[p]["logT"] - pre[p]["logT"] for p in c]); ms = np.array([post[p]["logS"] - pre[p]["logS"] for p in c]); MV = [mt, ms, mt - ms]
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
ft, fs = (P.logT_post - P.logT_pre)[ok].values, (P.logS_post - P.logS_pre)[ok].values; FV = [ft, fs, ft - fs]
print("model n %d medians" % len(c), [round(float(np.median(v)), 2) for v in MV], "| field n %d medians" % ok.sum(), [round(float(np.median(v)), 2) for v in FV])
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, Normalize, LinearSegmentedColormap
import isc_style as ST
c0 = np.array([82.0, 92.5]); XL = (c0[0] - 30.5, c0[0] + 30.5); YL = (c0[1] - 30.5, c0[1] + 30.5); k0 = ~bh
cmF = LinearSegmentedColormap.from_list("f", ["#dfe9f6", "#7fb0e0", "#2a6fdb", "#0b2e6b"]); nF = LogNorm(1e-3, 1.0)
cmD = LinearSegmentedColormap.from_list("d", ["#2166ac", "#92c5de", "#e6e6e6", "#f4a582", "#b2182b"]); nD = Normalize(-2, 2)
cmI = LinearSegmentedColormap.from_list("i", ["#4a1486", "#807dba", "#bcbddc"]); CMOD, CFLD = "#2a6fdb", "#222222"
ST.apply(); W, H = 180, 211; fig = ST.figure(W, H); s = 53.0; gx = 5.5; x0s = [4.0, 4.0 + s + gx, 4.0 + 2 * (s + gx)]; rows = [140.0, 71.0]
def base(ax):
    ax.set_xlim(XL); ax.set_ylim(YL); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    ax.add_collection(LineCollection(SEG[k0], colors="#ececec", lw=0.25, zorder=1)); ax.add_collection(LineCollection(SEG[bh], colors="#555555", lw=0.5, zorder=2))
def bridges(ax): ax.add_collection(LineCollection(SEG[BR], colors="#111111", lw=2.6, capstyle="round", zorder=5)); ax.add_collection(LineCollection(SEG[BR], colors="#f0c419", lw=1.3, capstyle="round", zorder=5.1))
def star(ax): ax.plot(*X[s0], "*", ms=6.5, mfc="#e6550d", mec="#222222", mew=0.4, zorder=7)
for j, (k, lab, b) in enumerate(ST_):
    r = S[k]; a = ST.axes(fig, x0s[j], rows[0], s, s); base(a); v = r["q"]; m = k0 & (v >= nF.vmin); o = np.argsort(v[m])
    a.add_collection(LineCollection(SEG[m][o], colors=cmF(nF(np.clip(v[m][o], 1e-3, 1))), lw=0.3 + 1.1 * (np.log10(np.clip(v[m][o], 1e-3, 1)) + 3) / 3, capstyle="butt", zorder=3))
    a.set_title(f"{lab}\nchannelling d$_Q$ {r['dQ']:.3f}, L90 {r['L90']:.3f}", fontsize=6.4, pad=3)
    cc = ST.axes(fig, x0s[j], rows[1], s, s); base(cc); sq = r["sq"]; sq = sq[~bh[sq]]
    cc.add_collection(LineCollection(SEG[sq], colors=cmI(np.linspace(0, 1, len(sq))), lw=0.9, capstyle="butt", zorder=3))
    cc.plot(*SEG[r["sb"]].mean(0), "X", ms=6, mfc="#d7301f", mec="#222222", mew=0.4, zorder=6)
    th = np.linspace(0, 2 * np.pi, 200); cc.plot(X[s0, 0] + 10 * np.cos(th), X[s0, 1] + 10 * np.sin(th), ls=(0, (2, 2)), lw=0.6, c="#777777", zorder=4)
    cc.set_title(f"invasion to 25 m: binding constriction\nlog T$_b$ {r['Tb']:.2f} at {r['rb']:.0f} m", fontsize=6.4, pad=3)
    for ax_ in (a, cc): star(ax_)
    if k == "post": bridges(a); bridges(cc)
    ST.letter(a, "ab"[j], dx_mm=-1.0, dy_mm=1.5); ST.letter(cc, "de"[j], dx_mm=-1.0, dy_mm=1.5)
a = ST.axes(fig, x0s[2], rows[0], s, s); base(a); q0, q1 = S["pre"]["q"], S["post"]["q"]; m = k0 & ((q0 >= 1e-3) | (q1 >= 1e-3))
dl = np.log10(np.maximum(q1[m], 1e-6) / np.maximum(q0[m], 1e-6)); o = np.argsort(np.abs(dl))
a.add_collection(LineCollection(SEG[m][o], colors=cmD(nD(np.clip(dl[o], -2, 2))), lw=0.35 + 0.9 * np.clip(np.abs(dl[o]), 0, 2) / 2, capstyle="butt", zorder=3)); bridges(a); star(a)
a.set_title("change of flow share\nlog$_{10}$(after / before)", fontsize=6.4, pad=3); ST.letter(a, "c", dx_mm=-1.0, dy_mm=1.5)
f = ST.axes(fig, x0s[2] + 9.0, rows[1], s - 9.0, s); t0, t1 = S["pre"]["Tstar"], S["post"]["Tstar"]; lim = (np.nanmin([t0, t1]) - 0.2, np.nanmax([t0, t1]) + 0.2)
f.plot(lim, lim, c=ST.SPC, lw=0.7, zorder=1); f.scatter(t0[~gm], t1[~gm], s=7, c="#9a9a9a", lw=0, zorder=2, label="other model pairs")
f.scatter(t0[gm], t1[gm], s=12, c="#d7301f", ec="#222222", lw=0.4, zorder=3, label="field-gained pairs"); f.set_xlim(lim); f.set_ylim(lim)
f.set_xlabel("pair bottleneck log T* before (m²/s)"); f.set_ylabel("log T* after (m²/s)", labelpad=1.5)
f.set_title(f"{int(np.nansum(dTs > 0.1))} of {int(np.isfinite(dTs).sum())} pairs: T* up > 0.1 log", fontsize=6.4, pad=3); f.legend(loc="lower right", fontsize=5.4, frameon=False, handletextpad=0.2)
ST.letter(f, "f", dx_mm=-9.0, dy_mm=1.5)
NM = ["Δlog T", "Δlog S", "Δlog D"]; hw = 47.0; hx = [13.0, 13.0 + hw + 11.0, 13.0 + 2 * (hw + 11.0)]
for j in range(3):
    h = ST.axes(fig, hx[j], 11.0, hw, 34.0); mv, fv = MV[j], FV[j]; lo_, hi_ = np.floor(min(mv.min(), fv.min()) * 2) / 2, np.ceil(max(mv.max(), fv.max()) * 2) / 2
    bins = np.arange(max(lo_, -3.0), min(hi_, 3.0) + 0.1, 0.2)
    h.hist(np.clip(fv, bins[0], bins[-1]), bins=bins, density=True, histtype="stepfilled", color="#d9d9d9", ec="#8a8a8a", lw=0.6, label=f"field ({len(fv)} pairs)")
    h.hist(np.clip(mv, bins[0], bins[-1]), bins=bins, density=True, histtype="step", color=CMOD, lw=1.1, label=f"model 27 ({len(mv)} pairs)")
    h.axvline(np.median(fv), c=CFLD, lw=0.9, ls=(0, (3, 2))); h.axvline(np.median(mv), c=CMOD, lw=0.9); h.axvline(0, c=ST.SPC, lw=0.6, zorder=0)
    h.set_xlabel(f"{NM[j]} per pair (after − before)"); h.set_ylabel("density" if j == 0 else "")
    h.set_title(f"median: model {np.median(mv):+.2f}, field {np.median(fv):+.2f}", fontsize=6.2, pad=3)
    if j == 0: h.legend(loc="upper right", fontsize=5.4, frameon=False, handlelength=1.2)
    ST.letter(h, "ghi"[j], dx_mm=-10.0, dy_mm=1.5)
c1 = ST.axes(fig, x0s[0] + 4, 57.0, s - 8, 1.8); bar = fig.colorbar(plt.cm.ScalarMappable(nF, cmF), cax=c1, orientation="horizontal", extend="min")
bar.ax.tick_params(labelsize=5.4); bar.outline.set_edgecolor(ST.SPC); fig.text((x0s[0] + 4 + (s - 8) / 2) / W, 52.0 / H, "flow share |q| / Q (a, b)", fontsize=5.6, ha="center", va="top")
c2 = ST.axes(fig, x0s[1] + 4, 57.0, s - 8, 1.8); bar2 = fig.colorbar(plt.cm.ScalarMappable(Normalize(0, 1), cmI), cax=c2, orientation="horizontal")
bar2.set_ticks([0, 1]); bar2.set_ticklabels(["first", "last"]); bar2.ax.tick_params(labelsize=5.4); bar2.outline.set_edgecolor(ST.SPC); fig.text((x0s[1] + 4 + (s - 8) / 2) / W, 52.0 / H, "invasion step (d, e)", fontsize=5.6, ha="center", va="top")
c3 = ST.axes(fig, x0s[2] + 13, 57.0, s - 17, 1.8); bar3 = fig.colorbar(plt.cm.ScalarMappable(nD, cmD), cax=c3, orientation="horizontal", extend="both")
bar3.ax.tick_params(labelsize=5.4); bar3.outline.set_edgecolor(ST.SPC); fig.text((x0s[2] + 13 + (s - 17) / 2) / W, 52.0 / H, "log$_{10}$ flow-share change (c)", fontsize=5.6, ha="center", va="top")
fig.text(x0s[0] / W, (H - 2.5) / H, f"G1 network {SEED}, source INJ1-1 (star) in a-e; after = GK9o2m (bridges + gain-matched local opening). Yellow: the {NB} reactivated bridges\n"
         f"(≤ 5 m per stimulation, {R['k9_length']:.1f} m in total). Boreholes dark grey (conduits). Steady flow to the 160 m edge (diagnostic boundary). View 61 m × 61 m.\n"
         "g-i: per-pair changes of the field-window Theis fits, network 27 (GK9o2m vs pre') and field.", fontsize=5.8, color=ST.INK2, va="top")
ST.save(fig, STEM)
