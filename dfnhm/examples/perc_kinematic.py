"""Kinematic stimulation across the percolation threshold.

Background and damage-zone densities are scaled by f; for each network the best kinematic mapping
(field inverse law within the Cooper-Jacob radius, S = 1e-5, storage following apertures) is applied.
Two versions: with the fault cores ('core') and with a sealed S3 core ('nocore').
usage: python perc_kinematic.py NSEEDS
"""
import os, sys, copy, pickle, time
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from multiprocessing import Pool
import concept_campaign as cc
import kinematic as K
from concept_model import build, CFG
from dfnhm.model import HMModel
from dfnhm.geometry import percolation_parameter
from dfnhm.flow import components
from dfnhm.mechanics import barton_bandis, bb_invert

FACTORS = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
VERSIONS = ['core', 'nocore']
OPEN = -12.5          # log T (m2/s) above which a segment counts as hydraulically open
S_RI = 1e-5


def perc_stats(net, logT, L):
    fid = net.seg_fid; core = net.fr.is_fault[fid]
    op = logT > OPEN
    # percolation parameter of open, non-core fractures (open = >50% of trace length open)
    lo = np.bincount(fid, net.seg_len * op, len(net.fr.length)); lt = np.bincount(fid, net.seg_len, len(net.fr.length))
    fo = (lo > 0.5 * np.maximum(lt, 1e-12)) & ~net.fr.is_fault
    p_frac = percolation_parameter(net.fr.length[fo], L)
    # spanning cluster of open segments (fractures only, and including cores)
    def spans(mask):
        lab = components(net, mask); x, y = net.nodes[:, 0], net.nodes[:, 1]; e = 1e-6 * L + 1e-6
        used = np.zeros(len(net.nodes), bool); used[net.seg_i[mask]] = True; used[net.seg_j[mask]] = True
        L_, R_ = set(lab[used & (x <= e)]), set(lab[used & (x >= L - e)])
        B_, T_ = set(lab[used & (y <= e)]), set(lab[used & (y >= L - e)])
        return bool((L_ & R_) or (B_ & T_))
    # largest open cluster length fraction
    lab = components(net, op & ~core); used_len = np.bincount(lab[net.seg_i[op & ~core]], net.seg_len[op & ~core]) if (op & ~core).any() else np.array([0.0])
    return dict(p=p_frac, span_frac=spans(op & ~core), span_all=spans(op),
                largest=float(used_len.max() / max(net.seg_len[~core].sum(), 1e-12)))


def job(a):
    f, ver, sd = a
    t0 = time.time()
    cfg = copy.deepcopy(CFG); cfg.update(copy.deepcopy(cc.SCENARIOS[K.NET])); cfg['seed'] = sd; cfg['interaction'] = 'local'
    K.set_domain(cfg); cfg['bg']['p21'] *= f; cfg['dz']['peak'] = {k: v * f for k, v in cfg['dz']['peak'].items()}
    if ver == 'nocore':
        cfg['S3'] = dict(cfg['S3'], open_frac=0.0, gap_logT=None, logT_tail=None)
    wells, kinds, intervals, sources, order = cc.layout(cfg)
    model, _ = build(cfg, wells=wells, verbose=False)
    model = HMModel(model.net, model.stress, model.mech, model.fluid, p0=cfg['p0'], interaction='local', stress_transfer=False, verbose=False)
    net, fl = model.net, model.fluid
    b, s = model.ambient_state(); b = b.copy(); comp = s - b * fl.c_w
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); core = net.fr.is_fault[net.seg_fid]
    dist = {p: np.hypot(*(mid - net.nodes[net.wells[p]]).T) for p in order}
    intv = {p: core & (dist[p] <= K.L_INT / 2 + 1e-9) for p in order}
    for p in order:
        b[intv[p]] = K.T_to_b(10 ** K.FIELD_K[p][0] * fl.rho_g / fl.mu * K.L_INT, fl)
    s = comp + b * fl.c_w
    logT = np.log10(K.b_to_T(b, fl))
    x0 = K.tests(model, b, s, intervals, sources)
    pos = np.zeros(len(b)); r0 = K.L_INT / 2
    logk0 = logT + np.log10(fl.mu / (fl.rho_g * K.L_INT)); dl_law = np.maximum(-0.47 * logk0 - 5.9, 0.0)
    for p in order:
        T1 = 10 ** K.FIELD_K[p][1] * fl.rho_g / fl.mu * K.L_INT
        R = min(np.sqrt(2.25 * T1 * K.T_STIM / S_RI), K.R_MAX)
        prof = np.clip(np.log(R / np.maximum(dist[p], r0)) / np.log(R / r0), 0, 1)
        pos = np.maximum(pos, dl_law * prof)
    logT1 = logT + pos
    for p in order:
        logT1[intv[p]] = np.log10(10 ** K.FIELD_K[p][1] * fl.rho_g / fl.mu * K.L_INT)
    b1 = K.T_to_b(10 ** logT1, fl)
    s0_ = np.maximum(model.sn_seg - model.p0, 0.0)
    comp1 = np.where(np.abs(b1 - b) > 1e-12, barton_bandis(bb_invert(b1, s0_, model.mech), s0_, model.mech)[1], comp)
    x1 = K.tests(model, b1, comp1 + b1 * fl.c_w, intervals, sources)
    m = K.metrics(x0['1d'], x1['1d'], order)
    ps0, ps1 = perc_stats(net, logT, cfg['L']), perc_stats(net, logT1, cfg['L'])
    return f, ver, sd, dict(m=m, pre=ps0, post=ps1, n_seg=len(b)), time.time() - t0


if __name__ == '__main__':
    ns = int(sys.argv[1]); jobs = [(f, v, s) for v in VERSIONS for f in FACTORS for s in range(3, 3 + ns)]
    T0 = time.time(); res = {}
    with Pool(2) as pool:
        for i, (f, v, sd, out, dt) in enumerate(pool.imap_unordered(job, jobs)):
            res[(f, v, sd)] = out
            if i % 10 == 0: print(f'{i+1}/{len(jobs)}  ({(time.time()-T0)/60:.1f} min)', flush=True)
    pickle.dump(res, open(os.path.join(cc.OUT, 'perc_kinematic' + (f'_L{int(K.LDOM)}' if K.LDOM != 40 else '') + '.pkl'), 'wb'))
    print('done', (time.time() - T0) / 60)
