"""Model schematic for the modelling log (descriptive; builds one network, no flow simulation).
a  geometry of an INV1 network (realisation 35): fracture populations, fault cores, packed intervals, drained tunnel nodes, BCs
b  log T per segment (INV1 stage-1 best fit, PRE state)
c  log T vs distance to the nearest fault core (M14 field trend + scatter; cores and intervals marked)
d  fracture length distributions per population (complementary CDF)
e  hydraulic aperture distribution (cubic law) per population
f  discretisation and time stepping (sketch)
  python fig_model_schematic.py -> figures_out/model_schematic_1.png/.pdf"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import Normalize
import inv1_core as I
from adjoint_loc_v1 import load_state
OUT = 'figures_out/model_schematic_8'  # v7: panel c one point per fracture; panel a shows boundary setups iii and i and the tunnel traces  # v3: legends on every panel; cap/floor marked in c
assert not os.path.exists(OUT + '.png') and not os.path.exists(OUT + '.pdf')
plt.rcParams.update({'font.size': 7, 'axes.linewidth': 0.7, 'axes.edgecolor': '#8a8a8a', 'xtick.color': '#555555', 'ytick.color': '#555555'})
SEED = 35
fw = I.Forward(SEED); net = fw.m.net; S = fw.S; x1, x2 = load_state(SEED); NE = I.NE; mu = fw.m.fluid.mu; rg = fw.m.fluid.rho_g
b, s = fw.properties(x1[:NE], x1[NE:2 * NE], x1[2 * NE]); T = b ** 3 / (12 * mu) * rg; lT = np.log10(T)
core = np.asarray(S['core'], bool); fz = np.asarray(S['fz'], bool); bh = np.asarray(S['bh'], bool)
pop = np.where(bh, 'borehole interval', np.where(core, 'fault core', np.where(fz, 'damage zone', 'background')))
COL = {'background': '#9e9e9e', 'damage zone': '#2c6e9b', 'fault core': '#c0392b', 'borehole interval': '#e0a100'}
xy = net.nodes; seg = np.stack([xy[net.seg_i], xy[net.seg_j]], 1); dr = np.asarray(S['drained'])
mid = 0.5 * (xy[net.seg_i] + xy[net.seg_j])
from scipy.spatial import cKDTree
dcore = cKDTree(mid[core]).query(mid)[0]
fig, ax = plt.subplots(2, 3, figsize=(10.4, 7.0), gridspec_kw=dict(wspace=0.55, hspace=0.62))
a = ax[0, 0]
for p in ('background', 'damage zone', 'fault core'):
    m = pop == p; a.add_collection(LineCollection(seg[m], colors=COL[p], lw={'background': 0.25, 'damage zone': 0.35, 'fault core': 1.4, 'borehole interval': 2.0}[p], label=p))
import sitesec as Z, ch1c_channeling as CC
for sg in Z.TUN:
    q = sg + Z.SHIFT; a.plot(q[:, 0], q[:, 1], color='#7a5195', lw=0.8, zorder=3)
a.plot([], [], color='#7a5195', lw=0.8, label='tunnel traces in the section plane')
a.plot(*xy[dr].T, 's', ms=0.9, color='k', label='setup iii (as fitted): all nodes ≤ 1.5 m from tunnel, Δp = 0')
bi = CC.boundary_nodes(fw, 'i'); a.plot(*xy[bi].T, 'o', ms=2.2, mfc='#f39c12', mec='k', mew=0.3, zorder=6, label=f'setup i: fault-core nodes ≤ 5 m from tunnel, Δp = 0 ({len(bi)} nodes)')
SRC = ['inj1p1', 'inj1p4', 'inj2p4', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3']
for k, v in net.wells.items():
    n = np.atleast_1d(v)[0]; a.plot(*xy[n], 'v' if k in SRC else 'o', ms=3.5 if k in SRC else 2.2, mfc='w', mec='k', mew=0.6, zorder=5)
a.plot([], [], 'v', ms=3.5, mfc='w', mec='k', label='source intervals (7)'); a.plot([], [], 'o', ms=2.2, mfc='w', mec='k', label='monitoring intervals')
a.set_xlim(0, 80); a.set_ylim(0, 80); a.set_aspect('equal'); a.set_xlabel('x in section plane (m)'); a.set_ylabel('y (m)')
a.text(78, 2, 'outer edges: no flow', ha='right', fontsize=5.5, color='0.35')
a.legend(frameon=False, fontsize=5.2, loc='upper left', bbox_to_anchor=(1.0, 1.0)) if False else a.legend(frameon=False, fontsize=5.4, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2)
a.set_title(f'a  Geometry (network {SEED}): {len(np.unique(net.seg_fid))} fractures,\n{len(net.seg_len)} segments, {len(xy)} nodes; 80 × 80 m section', loc='left', fontsize=7.5)
a = ax[0, 1]; o = np.argsort(lT); norm = Normalize(-12, -4)
lc = LineCollection(seg[o], cmap='viridis', norm=norm, lw=0.5); lc.set_array(np.clip(lT[o], -12, -4)); a.add_collection(lc)
a.set_xlim(0, 80); a.set_ylim(0, 80); a.set_aspect('equal'); a.set_xlabel('x (m)'); a.set_yticklabels([])
cb = fig.colorbar(lc, ax=a, fraction=0.046, pad=0.02); cb.set_label('log$_{10}$ T (m$^2$/s), colour scale clipped to −12…−4', fontsize=6); cb.outline.set_linewidth(0.5)
a.set_title('b  Transmissivity per segment (INV1\npre-stimulation best fit)', loc='left', fontsize=7.5)
a = ax[0, 2]
fid = net.seg_fid; ls_ = net.seg_len
def wmed(v, w):
    o = np.argsort(v); c = np.cumsum(w[o]); return v[o][np.searchsorted(c, 0.5 * c[-1])]
for p in ('background', 'damage zone', 'fault core'):
    m = pop == p; X, Y, Ln = [], [], []
    for f in np.unique(fid[m]):
        k = m & (fid == f); X.append(max(np.average(dcore[k], weights=ls_[k]), 0.05)); Y.append(wmed(lT[k], ls_[k])); Ln.append(ls_[k].sum())
    X, Y, Ln = map(np.asarray, (X, Y, Ln))
    a.scatter(X, Y, s=np.clip(Ln, 0.5, 40) * 1.2, color=COL[p], alpha=0.55 if p != 'fault core' else 0.9, edgecolors='k' if p == 'fault core' else 'none', linewidths=0.4, zorder=4 if p == 'fault core' else 2); a.scatter([], [], s=12, color=COL[p], label=f'{p} ({len(X)} fractures' + (', plotted at 0.05 m)' if p == 'fault core' else ')'))
a.axhline(-5.4 + 3.0, color='0.3', lw=0.7, ls='--', label='cap −5.4 + 3 (clipping)'); a.axhline(-13.5 + 3.0, color='0.3', lw=0.7, ls=':', label='floor −13.5 + 3 (clipping)')
xx = np.logspace(np.log10(0.05), np.log10(60), 50); a.plot(xx, -9.4 - 2.4 * np.log10(xx) + 3.0, color='k', lw=1, label='field trend −9.4 − 2.4 log x, + calibrated shift 3.0')
a.set_xscale('log'); a.set_xlabel('Distance to nearest fault core (m, in plane)'); a.set_ylabel('log$_{10}$ T (m$^2$/s)'); a.set_box_aspect(1)
a.legend(frameon=False, fontsize=5.4, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2, title='dot area ∝ fracture length (capped at 40 m)', title_fontsize=5.4)
a.set_title('c  T vs distance to core, one dot per fracture\n(length-weighted median T and mean distance; dot size ∝ length)', loc='left', fontsize=7.5)
a = ax[1, 0]
L = np.hypot(*(net.fr.xy[:, 2:] - net.fr.xy[:, :2]).T); fpop = {}
for p in ('background', 'damage zone'):
    fids = np.unique(net.seg_fid[pop == p]); l = np.sort(L[fids])[::-1]; a.plot(l, np.arange(1, len(l) + 1) / len(l), color=COL[p], lw=1.2, label=f'{p} (n = {len(l)})')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('Fracture trace length (m)'); a.set_ylabel('Fraction longer than'); a.set_box_aspect(1)
a.legend(frameon=False, fontsize=6); a.set_title('d  Power-law lengths: background α = 2.3 (1–40 m),\ndamage zones α = 2.5 (0.5–8 m)', loc='left', fontsize=7.5)
a = ax[1, 1]
for p in ('background', 'damage zone', 'fault core'):
    m = pop == p; a.hist(np.log10(b[m] * 1e6), bins=50, histtype='step', color=COL[p], lw=1.1, density=True, label=p)
a.set_xlabel('log$_{10}$ hydraulic aperture (µm), b = (12 µ T / ρg)$^{1/3}$'); a.set_ylabel('Density'); a.set_box_aspect(1); a.legend(frameon=False, fontsize=6)
a.set_title('e  Apertures from T by the cubic law', loc='left', fontsize=7.5)
a = ax[1, 2]; a.set_xlim(0, 10); a.set_ylim(0, 10); a.axis('off'); a.set_box_aspect(1)
a.plot([1, 5, 8.6], [7.6, 8.6, 6.4], color='#2c6e9b', lw=2); a.plot([5, 6.0], [8.6, 10.0], color='#9e9e9e', lw=1.2)
for (x, y, nm) in ((1, 7.6, 'i'), (5, 8.6, 'j'), (8.6, 6.4, 'k')): a.plot(x, y, 'o', ms=6, mfc='w', mec='k'); a.text(x, y - 0.75, nm, ha='center', fontsize=7)
pass
a.text(0.1, 2.9, 'Segment ij: length l, T = b³/12µ, conductance Cᵢⱼ = T / max(l, 1 cm)\nNode balance (finite volume, two-point flux):\n'
       '  Vᵢ dpᵢ/dt = Σⱼ Cᵢⱼ (pⱼ − pᵢ) + Qᵢ,   Vᵢ = ½ Σ l s  (s = Barton–Bandis\n'
       '  fracture compliance + b c_w + matrix share)\n'
       'Implicit (backward) Euler on a log time grid (12 steps/decade):\n'
       '  (A + V/Δt) pⁿ⁺¹ = V/Δt pⁿ + Q\n'
       'Sparse direct LU (SuperLU), cached per Δt, + ≤3 refinement\n'
       '  sweeps to relative residual 1e-13; Dirichlet nodes eliminated\n'
       'Steady state: A p = Q (Δt → ∞), no storage', fontsize=5.6, va='top', family='DejaVu Sans')
from matplotlib.lines import Line2D
a.legend(handles=[Line2D([], [], color='#2c6e9b', lw=2, label='fracture segment (one conductance)'), Line2D([], [], color='#9e9e9e', lw=1.2, label='intersecting fracture'), Line2D([], [], marker='o', ls='', ms=5, mfc='w', mec='k', label='node (pressure unknown, storage Vᵢ)')], frameon=False, fontsize=5.5, loc='upper left', bbox_to_anchor=(0.0, 0.50))
a.set_title('f  Discretisation and solver', loc='left', fontsize=7.5)
for aa in ax.flat:
    for sp in aa.spines.values(): sp.set_linewidth(0.7); sp.set_color('#8a8a8a')
fig.savefig(OUT + '.png', dpi=220, bbox_inches='tight'); fig.savefig(OUT + '.pdf', bbox_inches='tight'); print('wrote', OUT)
print('T range', np.percentile(lT, [0, 1, 50, 99, 100]).round(2), 'b um', np.percentile(b * 1e6, [1, 50, 99]).round(1), 'seglen', np.percentile(net.seg_len, [0.1, 50, 99.9]).round(4))
print('pop counts', {p: int((pop == p).sum()) for p in COL}, 'n frac per pop', {p: len(np.unique(net.seg_fid[pop == p])) for p in COL})
