"""Example networks for the concept figure: conductive subnetwork (T >= 1e-8 m2/s) before/after stimulation (real events)."""
import os, json, pickle, importlib, numpy as np, pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import perc_concept as PC
df = pd.read_csv('out/concept_campaign/perc_concept_merged.csv'); e = df[df['mode'] == 'events'].copy(); t = '-8'
e['div'] = e[f'ivgroup_post_{t}'] - e[f'ivgroup_pre_{t}']
out = {}
for v in ('sparse', 'baseline', 'dense'):
    d = e[e['var'] == v]; med = d['div'].median(); sd = int(d.iloc[(d['div'] - med).abs().argsort()].iloc[0].seed)   # representative network
    os.environ.update(SITE_DX='0.5', SUB='1', BC='edge', SITE_L='80', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', LINE='1', SEG_RULES='1', OMP_NUM_THREADS='1', BG_P21='', BG_ALPHA='', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OPEN_MODE='events')
    os.environ.update(PC.VAR[v]); import sitesec as Z; importlib.reload(Z); Z.OPEN_MODE = 'events'
    S = Z.setup(sd); bz = S['bz'].copy()
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    m = S['model']; net = m.net; T = lambda z: m.fluid.rho_g * Z.insitu(S, z)[0] ** 3 / (12 * m.fluid.mu)
    T0, T1 = T(S['bz']), T(bz); bh = S['bh']; c0, c1 = (T0 >= 1e-8) | bh, (T1 >= 1e-8) | bh; n = len(net.nodes)
    def lab(c): return connected_components(coo_matrix((np.ones(c.sum()), (net.seg_i[c], net.seg_j[c])), shape=(n, n)), directed=False)[1]
    l0, l1 = lab(c0), lab(c1); wl0 = np.array([l0[net.wells[k]] for k in Z.IVS]); wl1 = np.array([l1[net.wells[k]] for k in Z.IVS])
    g0 = np.bincount(wl0).argmax(); g1 = np.bincount(wl1).argmax()
    seg = np.stack([net.nodes[net.seg_i], net.nodes[net.seg_j]], 1)
    out[v] = dict(seed=sd, p=dict(sparse=1.8, baseline=5.8, dense=8.2)[v], seg=seg, all=~bh, c0=c0 & ~bh, c1=c1 & ~bh, main1=(l1[net.seg_i] == g1) & c1 & ~bh, main0=(l0[net.seg_i] == g0) & c0 & ~bh, main0b=(l0[net.seg_i] == np.bincount(l0[net.seg_i][c0 & ~bh], net.seg_len[c0 & ~bh]).argmax()) & c0 & ~bh,
                  ivs={k: Z.IVSEG[k] for k in Z.IVS}, in0=dict(zip(Z.IVS, wl0 == g0)), in1=dict(zip(Z.IVS, wl1 == g1)), n0=int((wl0 == g0).sum()), n1=int((wl1 == g1).sum()),
                  faults=S['core'] & ~bh, ev=np.vstack([v_ for v_ in Z.EV.values() if len(v_)]))
    print(v, 'seed', sd, 'intervals linked', out[v]['n0'], '->', out[v]['n1'])
pickle.dump(out, open('out/concept_campaign/perc_examples.pkl', 'wb'))
