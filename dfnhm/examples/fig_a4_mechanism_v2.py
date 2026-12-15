"""Figure equivalent to fig4_dfn_v9 (Bernard 15 Dec 11:47) for the A4 Phase 3 runs. DESCRIPTIVE.
a-c: backbone before / after HS2->HS1 / change for one network (best held-out fit), Phase 3 variant VAR (field-equivalent increments,
same masks as p3_model.py). Backbone = union over the six HS intervals of segments carrying >= 1 % of the steady injected flow to the
drained tunnel nodes, after dead-end pruning (dfnhm.backbone, as plot_backbones.py, EPS 0.01).
d: model vs field dlog D per cross-hole link (all admissible networks, best fits; out/a4_linkpath_<model>_<var>).
e: median log change of D, T, S_app on usable field links after each stimulation (median and IQR over networks).
Usage: python3 fig_a4_mechanism.py mb|v15 A|B [seed] -> figures_out/a4_mechanism_<model>_<var>.png
v2 (fig_a4_mechanism_v2.py, 15 Dec ~12:55): the pre and post field campaigns used different test designs (INJ1-1 rate x4 and window
end x0.19; INJ2-4/INJ2-5 window ends x0.56-0.58). Panel e now shows the effect of the design change alone (unstimulated network,
post design; out/a4_linkpath_<model>_BASEPOST) as its own step before HS2; panel d adds the Spearman rho of the design-only and
stimulation-only changes. Output figures_out/a4_mechanism_<model>_<var>_v2.png"""
import os, sys, json, glob, numpy as np, pandas as pd, matplotlib
MODEL, VAR = sys.argv[1], sys.argv[2]; SEED = int(sys.argv[3]) if len(sys.argv) > 3 else None
sys.argv = ['p3_model.py', MODEL, 'steps']; import p3_model as PMOD
P3, PM, I = PMOD.P3, PMOD.PM, PMOD.I
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from scipy.stats import spearmanr
from dfnhm.backbone import steady_field, topological_backbone, flow_backbone
H = PMOD.HERE; FO = os.path.join(H, 'figures_out'); OUTF = os.path.join(FO, f'a4_mechanism_{MODEL}_{VAR}_v2.png'); assert not os.path.exists(OUTF)
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.6, 'axes.edgecolor': '#8a8a8a'})
OR = '#d1651f'; BL = '#257de0'; GR = '#4a8a3a'; EPS = 0.01
S2 = json.load(open(os.path.join(FO, f'p2_{MODEL}_summary.json')))['fits']
SEED = SEED or int(min(S2, key=lambda k: S2[k]['heldout_rms']))
def backbone(model, b, wells):
    net = model.net; inten = np.zeros(len(net.seg_i)); bb = np.zeros(len(net.seg_i), bool)
    for w in wells:
        f = steady_field(model, b, 'radial', w); topo = topological_backbone(net, f['live'], f['terminals'], [net.wells[w]])
        fb = flow_backbone(f['q'], f['Q'], EPS) & topo; bb |= fb; inten = np.maximum(inten, np.where(fb, np.abs(f['q']) / abs(f['Q']), 0))
    return bb, inten
def segs(net, m): return np.stack([net.nodes[net.seg_i[m]], net.nodes[net.seg_j[m]]], axis=1)
# ---- a-c
x = dict((sd, xx) for sd, _, xx in P3.members(False))[SEED]; fw = PM.forward(SEED); MK = P3.masks(fw, VAR); net = fw.m.net
b0 = P3.props(fw, x, np.zeros(len(fw.u['sid'])))[0]; b1 = P3.props(fw, x, P3.increment(fw, MK, 'HS1'))[0]; dlt = 3 * np.log10(b1 / b0)
Z = fw.Z; src = [Z.INJ[h] for h in P3.ORDER]; core = np.asarray(net.fr.is_fault)[np.asarray(net.seg_fid)]
bb0, i0 = backbone(fw.m, b0, src); bb1, i1 = backbone(fw.m, b1, src)
W = np.array([net.nodes[net.wells[w]] for w in net.wells]); Pp = np.array([net.nodes[net.wells[w]] for w in src]); c = W.mean(0) + np.array([1.5, 0]); half = 17
ev = PM.projected_events(fw)[0]
fig = plt.figure(figsize=(7.1, 5.8))
gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 0.95], hspace=0.5, wspace=0.9, left=0.075, right=0.985, top=0.93, bottom=0.08)
axm = [fig.add_subplot(gs[0, 2 * i:2 * i + 2]) for i in range(3)]; axd = fig.add_subplot(gs[1, 0:3]); axe = fig.add_subplot(gs[1, 3:6])
cm = plt.get_cmap('viridis'); lens = []
for col, a in enumerate(axm):
    a.add_collection(LineCollection(segs(net, np.ones(len(net.seg_i), bool)), colors='0.88', lw=0.3, zorder=0))
    a.add_collection(LineCollection(segs(net, core), colors='0.62', lw=0.8, zorder=1))
    if col < 2:
        bb, it = (bb0, i0) if col == 0 else (bb1, i1); v = np.log10(np.maximum(it[bb], 1e-2)); o = np.argsort(v)
        lc = LineCollection(segs(net, bb)[o], array=v[o], cmap=cm, norm=plt.Normalize(-2, 0), lw=0.5 + 2.0 * (v[o] + 2) / 2, zorder=3); a.add_collection(lc)
        lens.append(net.seg_len[bb].sum())
    else:
        keep, new, lost = bb0 & bb1, bb1 & ~bb0, bb0 & ~bb1
        a.add_collection(LineCollection(segs(net, (dlt > 0.05) & ~bb0 & ~bb1), colors='#f6c7a3', lw=0.7, zorder=1))
        a.add_collection(LineCollection(segs(net, (dlt < -0.05) & ~bb0 & ~bb1), colors='#b5cfee', lw=0.7, zorder=1))
        a.add_collection(LineCollection(segs(net, keep), colors='0.35', lw=0.9, zorder=2))
        a.add_collection(LineCollection(segs(net, new), colors=OR, lw=1.8, zorder=3)); a.add_collection(LineCollection(segs(net, lost), colors=BL, lw=1.8, zorder=3))
        if len(ev): a.scatter(*np.asarray(ev).T, s=1.2, color='k', alpha=0.18, lw=0, zorder=2)
        hs = [plt.Line2D([], [], color='0.35', lw=1), plt.Line2D([], [], color=OR, lw=1.8), plt.Line2D([], [], color=BL, lw=1.8),
              plt.Line2D([], [], color='#f6c7a3', lw=1.2), plt.Line2D([], [], color='#b5cfee', lw=1.2), plt.Line2D([], [], marker='.', ls='none', color='0.4')]
        a.legend(hs, [f'kept ({net.seg_len[keep].sum():.0f} m)', f'joined ({net.seg_len[new].sum():.0f} m)', f'left ({net.seg_len[lost].sum():.0f} m)',
                      'opened, off backbone', 'closed, off backbone', 'HS events (±5 m)'],
                 fontsize=5.3, loc='upper left', bbox_to_anchor=(-0.02, -0.01), ncol=2, frameon=False, handlelength=1.4, borderpad=0.2, labelspacing=0.2, columnspacing=0.8)
    a.plot(W[:, 0], W[:, 1], 'o', ms=2.6, mfc='white', mec='k', mew=0.6, zorder=5); a.plot(Pp[:, 0], Pp[:, 1], '*', ms=7, color='#ffd23f', mec='k', mew=0.5, zorder=6)
    a.set_xlim(c[0] - half, c[0] + half); a.set_ylim(c[1] - half, c[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    if col == 0: a.plot([c[0] - half + 1.5, c[0] - half + 6.5], [c[1] + half - 2] * 2, 'k', lw=1.5); a.text(c[0] - half + 4, c[1] + half - 3.3, '5 m', ha='center', va='top', fontsize=6)
axm[0].set_title(f'a  Before stimulation ({lens[0]:.0f} m)', loc='left', fontsize=7.5, weight='bold')
axm[1].set_title(f'b  After HS2→HS1 ({lens[1]:.0f} m)', loc='left', fontsize=7.5, weight='bold')
axm[2].set_title('c  Change', loc='left', fontsize=7.5, weight='bold')
cax = axm[1].inset_axes([0.05, -0.07, 0.5, 0.035]); cb = fig.colorbar(lc, cax=cax, orientation='horizontal'); cb.set_ticks([-2, -1, 0]); cb.set_ticklabels(['1%', '10%', '100%'])
cb.ax.tick_params(labelsize=5.5, length=2); cb.set_label('share of injected flow', fontsize=5.5, labelpad=1)
# ---- d-e
P = pd.read_csv(os.path.join(H, '..', '..', 'data', 'cri_paired_D_v12.csv')); KEYS = [f'{a}>{b}' for a, b in zip(P.source, P.obs)]; U = P.usable.values.astype(bool)
fD, fS, fT = (np.where(U, np.log10(P[q + '1'] / P[q + '0']).values, np.nan) for q in ('D', 'S', 'T'))
R = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(H, 'out', f'a4_linkpath_{MODEL}_{VAR}', 'r*.json')))]; NS = len(R)
for r in R: r['steps']['design'] = json.load(open(os.path.join(H, 'out', f'a4_linkpath_{MODEL}_BASEPOST', f"r{r['seed']}.json")))['steps']['base_postdesign']
def chg2(r, a, b, i):
    a0, a1 = r['steps'][a], r['steps'][b]; out = []
    for k in KEYS:
        if k not in a0 or k not in a1: out.append(np.nan); continue
        f = lambda d: (d[k][0] - d[k][1]) if i == 'D' else d[k][0 if i == 'T' else 1]
        v0, v1 = f(a0), f(a1); out.append(v1 - v0 if np.isfinite(v0) and np.isfinite(v1) else np.nan)
    return np.array(out, float)
def chg(r, step, i):
    a0, a1 = r['steps']['pre'], r['steps'][step]; out = []
    for k in KEYS:
        if k not in a0 or k not in a1: out.append(np.nan); continue
        v0 = (a0[k][0] - a0[k][1]) if i == 'D' else a0[k][0 if i == 'T' else 1]; v1 = (a1[k][0] - a1[k][1]) if i == 'D' else a1[k][0 if i == 'T' else 1]
        out.append(v1 - v0 if np.isfinite(v0) and np.isfinite(v1) else np.nan)
    return np.array(out, float)
A = np.array([chg(r, 'HS1', 'D') for r in R])[:, U]; med = np.nanmedian(A, 0); fD_u = fD[U]; lo, hi = np.nanpercentile(A, [25, 75], 0)
ok = np.isfinite(med) & np.isfinite(fD_u); thr = max(1, int(round(0.5 * NS))); few = ok & (np.sum(np.isfinite(A), 0) < thr); many = ok & ~few
r_, p_ = spearmanr(med[ok], fD_u[ok])
mdes = np.nanmedian(np.array([chg2(r, 'pre', 'design', 'D') for r in R])[:, U], 0); mst = np.nanmedian(np.array([chg2(r, 'design', 'HS1', 'D') for r in R])[:, U], 0)
o2 = ok & np.isfinite(mdes) & np.isfinite(mst); rd, pd_ = spearmanr(mdes[o2], fD_u[o2]); rs, ps = spearmanr(mst[o2], fD_u[o2])
axd.errorbar(fD_u[many], med[many], yerr=[med[many] - lo[many], hi[many] - med[many]], fmt='o', ms=3.5, color=OR, mec='white', mew=0.4, elinewidth=0.6, ecolor='#e9a77b', capsize=0, label=f'connected in ≥ {thr} networks')
axd.plot(fD_u[few], med[few], 'o', ms=3.5, mfc='white', mec=OR, mew=0.8, label=f'connected in < {thr} networks'); axd.legend(fontsize=5.6, loc='lower right', frameon=False)
lim = [-0.75, 2.0]; axd.plot(lim, lim, 'k--', lw=0.8); axd.text(1.33, 1.2, '1:1', fontsize=6.5)
axd.axhline(0, color='0.85', lw=0.6, zorder=0); axd.axvline(0, color='0.85', lw=0.6, zorder=0)
axd.set_xlim(-0.75, 1.5); axd.set_ylim(-0.5, 2.0); axd.set_xlabel('field Δlog D (Theis, pre → post)'); axd.set_ylabel('model Δlog D (median, IQR)')
axd.text(0.03, 0.97, f'{ok.sum()} field links, {NS} networks; Spearman ρ with field:\ntotal {r_:+.2f} (p {p_:.3f}); test design only {rd:+.2f} (p {pd_:.3f})\nstimulation only {rs:+.2f} (p {ps:.3f})\nmedian: model {np.nanmedian(med[ok]):+.2f} (design alone {np.nanmedian(mdes[o2]):+.2f}), field {np.nanmedian(fD_u[ok]):+.2f}', transform=axd.transAxes, va='top', fontsize=6.0)
axd.set_title('d  Diffusivity change per cross-hole link', loc='left', fontsize=7.5, weight='bold')
xs = np.arange(8); lab = ['pre', 'test\ndesign'] + P3.ORDER
for i, nm, col, fv, mk, fx in (('D', 'Δlog D', OR, np.nanmedian(fD), 'D', 7.4), ('T', 'Δlog T', GR, np.nanmedian(fT), '^', 7.68), ('S', 'Δlog S_app', BL, np.nanmedian(fS), 'v', 7.54)):
    v = np.array([[0, 0, 0]] + [np.nanpercentile([np.nanmedian(chg2(r, 'pre', h, i)[U]) for r in R], [25, 50, 75]) for h in ['design'] + P3.ORDER])
    axe.fill_between(xs, v[:, 0], v[:, 2], color=col, alpha=0.13, lw=0); axe.plot(xs, v[:, 1], 'o-', color=col, lw=1.4, ms=3, label=f'model {nm}')
    axe.plot(fx, fv, mk, color=col, mec='k', mew=0.5, ms=6, label=f'field {nm}')
axe.axhline(0, color='0.75', lw=0.6); axe.set_xticks(xs); axe.set_xticklabels(lab); axe.set_xlim(-0.3, 7.95); axe.axvspan(0.6, 1.4, color='0.93', zorder=0)
axe.set_ylabel('median log change on field links (cumulative from pre)'); axe.legend(fontsize=5.6, ncol=2, loc='upper left', handlelength=1.6, columnspacing=0.8, frameon=False)
axe.set_title('e  Path through the six stimulations', loc='left', fontsize=7.5, weight='bold')
for a in (axd, axe):
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
vl = {'A': 'local patches (A, 1.5 m)', 'B': 'Villiger-size patches (B)'}[VAR]
fig.suptitle(f"{'M-B (corrected v13)' if MODEL == 'mb' else 'v15'}, Phase 3 (H-Δb, field-equivalent), {vl}; a–c network {SEED}", x=0.01, ha='left', fontsize=8.5, weight='bold')
fig.savefig(OUTF, dpi=300); print('saved', OUTF, 'seed', SEED, 'rho', round(r_, 2), 'n', int(ok.sum()))
