"""PERC1-curves (DESCRIPTIVE, no decision rule; definitions committed before running, 9 Dec 2026 ~00:15).
Conductive percolation curves of the 14 calibrated INV1 networks, PRE vs POST.
Sweep a transmissivity cut-off log10 T_c from high to low; keep fracture segments with T >= T_c
(borehole segments always kept, as in PERC1). For each cut-off:
  x  = p_eff/p_c: Bour & Davy parameter of the KEPT fracture length (retained in-domain length per fracture id,
       p = (sum_{l<L} l^2 + sum_{l>=L} L l)/L^2, L = 80 m), divided by p_c = 6.78. In-domain lengths: the full-set value
       is reported next to PERC1's generated-length value as a check.
  P_tun = fraction of kept fracture length in clusters connected to the drained tunnel nodes (order parameter).
  F_int = fraction of main-cluster test intervals connected to the tunnel.
Also marks the PERC1 critical point T*_tun per state.
  python perc_curves_inv1.py -> figures_out/perc_curves_inv1[_k].npz"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
PC, LB = 6.78, 80.0


def pBD(l):
    l = np.asarray(l, float); l = l[l > 0]
    return (np.sum(l[l < LB] ** 2) + np.sum(LB * l[l >= LB])) / LB ** 2


def main():
    import inv1_core as I; I.configure()
    import adjoint_loc_v1 as J
    FIG = os.path.join(HERE, 'figures_out')
    used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
    P = json.load(open(os.path.join(FIG, 'perc_inv1_summary.json')))['per_realisation']
    out = {}
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net
        si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
        ln, fid = np.asarray(net.seg_len, float), np.asarray(net.seg_fid)
        bh = np.asarray(fw.S['bh'], bool); fr = ~bh; tun = np.array([int(k) for k in net.outer_nodes])
        _, lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)
        W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
        W = np.array([v for v in W0.values() if lab[v] == main_])
        x1, x2 = J.load_state(seed); ne = I.NE
        uf = np.unique(fid[fr]); fidx = np.searchsorted(uf, fid)
        full = pBD(np.bincount(fidx[fr], weights=ln[fr], minlength=len(uf))) / PC
        res = dict(p_full_indomain=full, p_full_generated=P[str(seed)]['geo']['all'])
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne])
            Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
            if st == 'pre':
                lo, hi = np.percentile(Tlog[fr], [0.5, 99.9]); grid = np.linspace(hi + 0.2, lo - 0.2, 90)
            X, Pt, Fi = [], [], []
            for tc in grid:
                keep = bh | (Tlog >= tc)
                kf = keep & fr
                X.append(pBD(np.bincount(fidx[kf], weights=ln[kf], minlength=len(uf))) / PC)
                A = coo_matrix((np.ones(keep.sum()), (si[keep], sj[keep])), shape=(n, n))
                _, lb = connected_components(A, directed=False)
                tl = np.unique(lb[tun]); con = np.isin(lb, tl)
                Pt.append(ln[kf & con[si]].sum() / max(ln[kf].sum(), 1e-12))
                Fi.append(np.mean(con[W]))
            res[st] = dict(grid=grid, x=np.array(X), Ptun=np.array(Pt), Fint=np.array(Fi),
                           Tstar=P[str(seed)][st]['logTstar_tun'])
        out[seed] = res
        print(seed, round(full, 3), round(res['p_full_generated'], 3), flush=True)
    st_ = os.path.join(FIG, 'perc_curves_inv1'); k = 1
    while os.path.exists(st_ + '.npz'): st_ = os.path.join(FIG, f'perc_curves_inv1_{k}'); k += 1
    flat = {}
    for s, r in out.items():
        flat[f'{s}|p_full_indomain'] = r['p_full_indomain']; flat[f'{s}|p_full_generated'] = r['p_full_generated']
        for st in ('pre', 'post'):
            for kk, v in r[st].items(): flat[f'{s}|{st}|{kk}'] = v
    np.savez(st_ + '.npz', **flat); print('written', st_)


if __name__ == '__main__':
    main()
