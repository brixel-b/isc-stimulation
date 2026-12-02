"""Backbone statistics pre/post for the site DFN (all networks, real event locations vs rotated null)."""
import os, sys, pickle, time, numpy as np
from multiprocessing import Pool
os.environ.setdefault('OMP_NUM_THREADS', '1')
MODE = os.environ['OPEN_MODE']; os.environ.update(ALPHA='1e4', SS_M='1e-7', RATE_FAC='1')
import sitesec as Z, kinematic as K, concept_campaign as cc
from plot_backbones import backbone
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
def stats(net, bb, it, core, fz):
    L = net.seg_len; Lb = L[bb].sum(); i = it[bb]; l = L[bb]
    nodes = np.unique(np.r_[net.seg_i[bb], net.seg_j[bb]]); idx = {n: k for k, n in enumerate(nodes)}
    a = np.array([idx[x] for x in net.seg_i[bb]]); b = np.array([idx[x] for x in net.seg_j[bb]])
    nc = connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(len(nodes),) * 2), directed=False)[0]
    return dict(L=Lb, frac_net=Lb / L.sum(), f_core=L[bb & core].sum() / Lb, f_dz=L[bb & fz & ~core].sum() / Lb, f_bg=L[bb & ~fz].sum() / Lb,
                CI=(np.sum(i * l)) ** 2 / (l.sum() * np.sum(i ** 2 * l)), loops=int(bb.sum() - len(nodes) + nc), n_seg=int(bb.sum()))
def job(sd):
    S = Z.setup(sd); net = S['model'].net; fl = S['model'].fluid; bz = S['bz']
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    b0, _ = Z.insitu(S, S['bz']); b1, _ = Z.insitu(S, bz); src = list(Z.INJ.values())
    bb0, i0 = backbone(S['model'], b0, src); bb1, i1 = backbone(S['model'], b1, src)
    dlt = np.log10(K.b_to_T(b1, fl) / K.b_to_T(b0, fl)); L = net.seg_len
    allev = np.vstack([e for e in Z.EV.values() if len(e)]); host = cKDTree(allev).query(S['mid'])[0] <= 1.0
    new, lost, keep = bb1 & ~bb0, bb0 & ~bb1, bb0 & bb1
    chg = dict(jaccard=L[keep].sum() / L[bb0 | bb1].sum(), joined=L[new].sum(), left=L[lost].sum(),
               joined_opened=L[new & (dlt > 0.05)].sum() / max(L[new].sum(), 1e-9), left_closed=L[lost & (dlt < -0.05)].sum() / max(L[lost].sum(), 1e-9),
               joined_near_events=L[new & host].sum() / max(L[new].sum(), 1e-9), net_near_events=L[host].sum() / L.sum())
    return sd, dict(pre=stats(net, bb0, i0, S['core'], S['fz']), post=stats(net, bb1, i1, S['core'], S['fz']), chg=chg,
                    masks=(np.packbits(bb0), np.packbits(bb1)), i=(i0[bb0].astype(np.float32), i1[bb1].astype(np.float32)))
if __name__ == '__main__':
    s0, ns = int(sys.argv[1]), int(sys.argv[2]); T0 = time.time(); out = {}
    with Pool(2) as p:
        for sd, r in p.imap_unordered(job, range(s0, s0 + ns)): out[sd] = r; print(sd, round(time.time() - T0), flush=True)
    pickle.dump(out, open(f'{cc.OUT}/bbstats_{MODE}_s{s0}.pkl', 'wb'))
