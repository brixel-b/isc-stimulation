"""Flowing backbones pre/post stimulation for the best-matching 80 m networks (law mapping, radius of influence, BB storage).
Backbone = union over the six stimulated intervals of segments carrying >= 1% of the steady flow injected at that interval
(outer boundary at p0), after dead-end pruning."""
import os, sys, copy, pickle, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import concept_campaign as cc, kinematic as K, perc_kinematic as PK, concept_model as CM
from dfnhm.model import HMModel
from dfnhm.backbone import steady_field, topological_backbone, flow_backbone
L = 80.0; SEEDS = [int(s) for s in os.environ.get('SEEDS', '8,14,27').split(',')]; EPS = 0.01

def state(sd):
    cfg = copy.deepcopy(CM.CFG); cfg.update(copy.deepcopy(cc.SCENARIOS[K.NET])); cfg['seed'] = sd; cfg['interaction'] = 'local'
    cfg['L'] = L; sh = (L - 40.0) / 2; cfg['S3'] = dict(cfg['S3'], through=(20.0 + sh, 21.0 + sh)); cfg['stress_transfer'] = False; K.R_MAX = L / 2
    wells, kinds, intervals, sources, order = cc.layout(cfg)
    model, _ = CM.build(cfg, wells=wells, verbose=False)
    model = HMModel(model.net, model.stress, model.mech, model.fluid, p0=cfg['p0'], interaction='local', stress_transfer=False, verbose=False)
    net, fl = model.net, model.fluid
    b, _ = model.ambient_state(); b = b.copy()
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); core = net.fr.is_fault[net.seg_fid]
    dist = {p: np.hypot(*(mid - net.nodes[net.wells[p]]).T) for p in order}
    intv = {p: core & (dist[p] <= K.L_INT / 2 + 1e-9) for p in order}
    for p in order: b[intv[p]] = K.T_to_b(10 ** K.FIELD_K[p][0] * fl.rho_g / fl.mu * K.L_INT, fl)
    logT = np.log10(K.b_to_T(b, fl)); logk0 = logT + np.log10(fl.mu / (fl.rho_g * K.L_INT))
    dl = np.maximum(-0.47 * logk0 - 5.9, 0.0); pos = np.zeros(len(b))
    for p in order:
        T1 = 10 ** K.FIELD_K[p][1] * fl.rho_g / fl.mu * K.L_INT; R = min(np.sqrt(2.25 * T1 * K.T_STIM / PK.S_RI), K.R_MAX)
        pos = np.maximum(pos, dl * np.clip(np.log(R / np.maximum(dist[p], 0.5)) / np.log(R / 0.5), 0, 1))
    lt1 = logT + pos
    for p in order: lt1[intv[p]] = np.log10(10 ** K.FIELD_K[p][1] * fl.rho_g / fl.mu * K.L_INT)
    return model, b, K.T_to_b(10 ** lt1, fl), logT, lt1, intervals, order, core

def backbone(model, b, order):
    net = model.net; inten = np.zeros(len(net.seg_i)); bb = np.zeros(len(net.seg_i), bool)
    for w in order:
        f = steady_field(model, b, 'radial', w)
        topo = topological_backbone(net, f['live'], f['terminals'], [net.wells[w]])
        fb = flow_backbone(f['q'], f['Q'], EPS) & topo
        bb |= fb; inten = np.maximum(inten, np.where(fb, np.abs(f['q']) / abs(f['Q']), 0))
    return bb, inten

def segs(net, m): return np.stack([net.nodes[net.seg_i[m]], net.nodes[net.seg_j[m]]], axis=1)

if __name__ == '__main__':
    res = pickle.load(open(f'{cc.OUT}/big_domain_L80.pkl', 'rb'))
    fig, axs = plt.subplots(len(SEEDS), 3, figsize=(16, 5.3 * len(SEEDS)), layout='constrained')
    cmap = plt.get_cmap('viridis')
    for row, sd in enumerate(SEEDS):
        model, b0, b1, lt0, lt1, intervals, order, core = state(sd); net = model.net
        bb0, i0 = backbone(model, b0, order); bb1, i1 = backbone(model, b1, order)
        W = np.array([net.nodes[net.wells[w]] for w in intervals]); S = np.array([net.nodes[net.wells[w]] for w in order])
        c = W.mean(0); half = max(np.ptp(W, 0).max() / 2 + 12, 18)
        m = res[sd]['m']['1d']
        for col, (bb, it, title) in enumerate(((bb0, i0, 'pre-stimulation'), (bb1, i1, 'post-stimulation'), (None, None, 'change'))):
            a = axs[row, col]
            a.add_collection(LineCollection(segs(net, np.ones(len(net.seg_i), bool)), colors='0.88', lw=0.4, zorder=0))
            a.add_collection(LineCollection(segs(net, core), colors='0.6', lw=1.0, zorder=1))
            if bb is not None:
                v = np.log10(np.maximum(it[bb], 1e-2)); o = np.argsort(v)
                lc = LineCollection(segs(net, bb)[o], array=v[o], cmap=cmap, norm=plt.Normalize(-2, 0), lw=0.6 + 2.4 * (v[o] + 2) / 2, zorder=3); a.add_collection(lc)
                a.set_title(f"seed {sd} — {title}: backbone {net.seg_len[bb].sum():.0f} m", loc='left', fontsize=10.5)
                if row == 0 and col == 1: fig.colorbar(lc, ax=axs[:, :2], shrink=0.4, pad=0.01, label='log₁₀ share of injected flow (max over the 6 intervals)')
            else:
                keep, new, lost = bb0 & bb1, bb1 & ~bb0, bb0 & ~bb1
                a.add_collection(LineCollection(segs(net, keep), colors='0.35', lw=1.2, zorder=2, label=f'kept ({net.seg_len[keep].sum():.0f} m)'))
                a.add_collection(LineCollection(segs(net, new), colors='#f47230', lw=2.0, zorder=3, label=f'joined backbone ({net.seg_len[new].sum():.0f} m)'))
                a.add_collection(LineCollection(segs(net, lost), colors='#257de0', lw=2.0, zorder=3, label=f'left backbone ({net.seg_len[lost].sum():.0f} m)'))
                ch = lt1 - lt0 > 0.05
                a.add_collection(LineCollection(segs(net, ch & ~bb1), colors='#f9c49a', lw=0.8, zorder=1, label='stimulated, not on backbone'))
                a.set_title(f"change — new links {m['new']:.2f}, strengthened {m['up']:.2f}, weakened {m['down']:.2f}, Δlog tc {m['dlog_tc_theis']:+.2f}", loc='left', fontsize=10)
                a.legend(fontsize=7.5, loc='lower left', framealpha=0.9)
            a.plot(W[:, 0], W[:, 1], 'o', ms=4, mfc='white', mec='k', mew=0.8, zorder=5)
            a.plot(S[:, 0], S[:, 1], '*', ms=11, color='#ffd23f', mec='k', mew=0.7, zorder=6)
            a.set_xlim(c[0] - half, c[0] + half); a.set_ylim(c[1] - half, c[1] + half); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([])
    fig.suptitle('Flowing backbones of the three best-matching 80 m networks (zoom on the borehole array; ★ stimulated intervals, ○ monitoring intervals, grey = fault cores)', fontsize=11.5)
    fig.savefig(f'{cc.OUT}/backbones_prepost_L80.png', dpi=130)
    print('saved')
