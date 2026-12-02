"""Conductive-percolation test of the conceptual model (pre-registered 2026-12-01 22:15). No flow runs: re-applies stimulation rules."""
import os, sys, json, pickle, numpy as np, pandas as pd, importlib
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
CH = json.load(open('out/concept_campaign/calib_net_choice.json'))
VAR = {'sparse': dict(BG_P21='0.4', **{k: CH['sparse'][k] for k in ('ALPHA', 'BG')}), 'short': dict(BG_ALPHA='3.0', **{k: CH['short'][k] for k in ('ALPHA', 'BG')}),
       'baseline': dict(ALPHA='1e5', BG='1e3'), 'long': dict(BG_ALPHA='2.0', **{k: CH['long'][k] for k in ('ALPHA', 'BG')}), 'dense': dict(BG_P21='1.2', **{k: CH['dense'][k] for k in ('ALPHA', 'BG')})}
TCS = (1e-10, 1e-9, 1e-8); OUT = 'out/concept_campaign/perc_concept'; os.makedirs(OUT, exist_ok=True)
def metrics(S, bz, Tc):
    import sitesec as Z
    m = S['model']; net = m.net; b, _ = Z.insitu(S, bz); T = m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu); bh = S['bh']; L = net.seg_len
    cond = (T >= Tc) | bh; n = len(net.nodes)
    A = coo_matrix((np.ones(cond.sum()), (net.seg_i[cond], net.seg_j[cond])), shape=(n, n)); _, lab = connected_components(A, directed=False)
    seglab = lab[net.seg_i]; fr = ~bh; clen = np.bincount(seglab[cond & fr], L[cond & fr], lab.max() + 1)
    big = int(np.argmax(clen)); x, y = net.nodes[:, 0], net.nodes[:, 1]; Ld = Z.L
    span = False
    for c in np.unique(lab[np.unique(np.r_[net.seg_i[cond], net.seg_j[cond]])]):
        mk = lab == c
        if (x[mk].min() < 1 and x[mk].max() > Ld - 1) or (y[mk].min() < 1 and y[mk].max() > Ld - 1): span = True; break
    wl = np.array([lab[net.wells[k]] for k in Z.IVS]); grp = np.bincount(wl).max()
    return dict(pfrac=float(L[cond & fr].sum() / L[fr].sum()), span=span, bigshare=float(clen[big] / max(clen.sum(), 1e-12)), ivgroup=int(grp)), (seglab, big, cond)
def run(a):
    v, sd, mode = a; f = f'{OUT}/{v}_{mode}_{sd}.pkl'
    if os.path.exists(f): return
    os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', LINE='1', SEG_RULES='1', OMP_NUM_THREADS='1', BG_P21='', BG_ALPHA='', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OPEN_MODE=mode)
    os.environ.update(VAR[v])
    import sitesec as Z; importlib.reload(Z); Z.OPEN_MODE = mode
    S = Z.setup(sd); bz = S['bz'].copy()
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    out = dict(var=v, seed=sd, mode=mode)
    sid, l = S['sub']['sid'], S['sub']['l']; opened = (bz - S['bz']) > 1e-7; nseg = len(S['model'].net.seg_len)
    oseg = np.bincount(sid, l * opened, nseg)
    for Tc in TCS:
        pre, (lab0, big0, cond0) = metrics(S, S['bz'], Tc); post, _ = metrics(S, bz, Tc); t = f'{np.log10(Tc):.0f}'
        for k in pre: out[f'{k}_pre_{t}'] = pre[k]; out[f'{k}_post_{t}'] = post[k]
        onb = cond0 & (lab0 == big0); out[f'open_on_backbone_{t}'] = float(oseg[onb].sum() / max(oseg.sum(), 1e-12))
    out['opened_len'] = float(oseg.sum())
    pickle.dump(out, open(f, 'wb'))
if __name__ == '__main__':
    jobs = [(v, sd, m) for v in VAR for sd in range(3, 19) for m in ('events', 'events_rot')]
    with Pool(os.cpu_count()) as p: p.map(run, jobs, chunksize=1)
    import glob; df = pd.DataFrame([pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/*.pkl')]); df.to_csv('out/concept_campaign/perc_concept.csv', index=False); print('done', len(df))
