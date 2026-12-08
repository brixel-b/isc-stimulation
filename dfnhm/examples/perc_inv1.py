"""PERC1: percolation state of the calibrated INV1 networks (pre-registered 8 Dec 2026 ~23:55, Docs log; committed before any result).
Networks: the 14 INV1 G1-used realisations (v11 geometry). States: PRE = stage-1 best, POST = stage 1 + 2 best (INV1 properties).
G (geometric, descriptive): Bour & Davy percolation parameter p = (sum_{l<L} l^2 + sum_{l>=L} L l) / L^2 on the generated fracture lengths
   (L = 80 m), divided by p_c = 6.78 (benchmarks/critical_scaling: power law a = 2.3, L = 80). Background only, and all fractures
   (cores, damage zones, teeth, background). Same for PRE and POST (calibration changes T, not geometry).
C (conductive), per realisation and state, on segment transmissivity T (m2/s, cubic law of the INV1 apertures; borehole segments
   treated as infinitely conductive, as in perc_v9):
   T*_w   = critical T at which all test intervals of the main cluster join one cluster (invasion order, highest T first);
   T*_tun = critical T at which all those intervals connect to the drained tunnel nodes;
   per pair: bottleneck T_b (max-min path) and its distance to threshold d = log10 T_b - log10 T*_tun.
Rules:
   P1 (near-threshold pairs change most): Spearman rho over pairs between d_PRE and the field Delta log10 D (Theis, usable pairs), median over
      realisations. rho <= -0.3 -> SUPPORTED; rho >= 0 -> NOT SUPPORTED; else WEAK. Secondary: the same with field Delta logdp (all pairs).
   P2 (stimulation moves the conductive threshold): Delta log10 T*_tun (POST - PRE) > 0.05 in >= 80 % of realisations -> THRESHOLD RAISED
      (network further above threshold); < -0.05 in >= 80 % -> LOWERED; else UNCHANGED. Same reported for T*_w.
   Descriptive: fraction of fracture length with T >= T*_tun (conductive backbone candidates) PRE and POST.
  python perc_inv1.py -> figures_out/perc_inv1_summary[_k].json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree, breadth_first_order
from scipy.stats import spearmanr
PC = 6.78


def crit(Tlog, si, sj, n, groups):
    """lowest log T at which all node groups are in one cluster (each group = list of nodes that must all join)."""
    order = np.argsort(-Tlog); par = np.arange(n)
    def f(i):
        r = i
        while par[r] != r: r = par[r]
        while par[i] != r: par[i], i = r, par[i]
        return r
    reps = [g[0] for g in groups]
    for g in groups:
        for x in g[1:]: par[f(x)] = f(g[0])
    if len({f(r) for r in reps}) == 1: return np.inf
    for k in order:
        a, b = f(si[k]), f(sj[k])
        if a == b: continue
        par[a] = b
        if len({f(r) for r in reps}) == 1: return float(Tlog[k])
    return np.nan


def bottlenecks(Tlog, si, sj, n, pairs):
    w = (Tlog.max() + 1.0) - Tlog; M = minimum_spanning_tree(coo_matrix((w, (si, sj)), shape=(n, n)).tocsr()); M = (M + M.T).tocsr(); out = {}
    for a, b in pairs:
        order, pred = breadth_first_order(M, a, directed=False, return_predecessors=True)
        if pred[b] < 0: out[(a, b)] = np.nan; continue
        x, mn = b, np.inf
        while x != a: p = pred[x]; mn = min(mn, (Tlog.max() + 1.0) - M[p, x]); x = p
        out[(a, b)] = mn
    return out


def main():
    import inv1_core as I; I.configure()
    import sitesec as Z, concept_model as CM, adjoint_loc_v1 as J
    from dfnhm.geometry import percolation_parameter
    REC = []; _s = CM._seg; _b = CM.build
    def seg(c, strike, l): REC.append(np.asarray(l, float).copy()); return _s(c, strike, l)
    def build(*a, **k): REC.clear(); return _b(*a, **k)
    CM._seg = seg; CM.build = build; Z.CM.build = build
    FIG = os.path.join(HERE, 'figures_out'); used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
    import pandas as pd
    F = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); dD = {(r.source, r.obs): float(r.dlogD_theis) for r in F[F.usable.astype(bool)].itertuples()}
    import run_inv1_field as RF
    O0, O1 = RF.field_obs(False), RF.field_obs(True); dP = {k[0]: O1[k][0] - O0[k][0] for k in O0 if k[1] == 'logdp' and k in O1}
    R = {}
    for seed in used:
        fw = I.Forward(seed); Lb = 80.0
        geo = dict(bg=percolation_parameter(REC[-1], Lb) / PC, all=percolation_parameter(np.concatenate(REC), Lb) / PC, n_calls=len(REC))
        x1, x2 = J.load_state(seed); net = fw.m.net; si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); ln = net.seg_len
        bh = np.asarray(fw.S['bh'], bool); tun = [int(k) for k in net.outer_nodes]
        _, lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)
        W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax(); W = {k: v for k, v in W0.items() if lab[v] == main_}
        res = dict(geo=geo, n_wells=len(W))
        for st in ('pre', 'post'):
            ne = I.NE; mT, mS = x1[:ne] + (x2[:ne] if st == 'post' else 0), x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog)
            Tw = crit(Tlog, si, sj, n, [[v] for v in W.values()]); Tt = crit(Tlog, si, sj, n, [[v] for v in W.values()] + [tun])
            pairs = [(W[a], W[o]) for (a, o) in fw.pairs if a in W and o in W]; bn = bottlenecks(Tlog, si, sj, n, pairs)
            inv = {v: k for k, v in W.items()}; fr = ~bh
            res[st] = dict(logTstar_w=Tw, logTstar_tun=Tt, frac_len_above=float(ln[fr & (Tlog >= Tt)].sum() / ln[fr].sum()),
                           d={f'{inv[a]}>{inv[o]}': float(bn[(a, o)] - Tt) for (a, o) in pairs})
        p1 = [k for k in res['pre']['d'] if tuple(k.split('>')) in dD]
        res['rho_P1'] = float(spearmanr([res['pre']['d'][k] for k in p1], [dD[tuple(k.split('>'))] for k in p1])[0]); res['n_P1'] = len(p1)
        p2 = [k for k in res['pre']['d'] if tuple(k.split('>')) in dP]
        res['rho_P1_dp'] = float(spearmanr([res['pre']['d'][k] for k in p2], [dP[tuple(k.split('>'))] for k in p2])[0])
        R[seed] = res; print(seed, round(geo['bg'], 2), round(geo['all'], 2), res['pre']['logTstar_tun'], res['post']['logTstar_tun'], round(res['rho_P1'], 2), flush=True)
    S = dict(used=used, per_realisation={str(k): v for k, v in R.items()})
    g = lambda key: [R[s]['geo'][key] for s in used]
    S['G'] = {k: dict(median=float(np.median(g(k))), min=float(min(g(k))), max=float(max(g(k)))) for k in ('bg', 'all')}
    m1 = float(np.median([R[s]['rho_P1'] for s in used]))
    S['P1'] = dict(median_rho=m1, median_rho_dp=float(np.median([R[s]['rho_P1_dp'] for s in used])),
                   verdict='SUPPORTED' if m1 <= -0.3 else ('NOT SUPPORTED' if m1 >= 0 else 'WEAK'))
    for key in ('logTstar_tun', 'logTstar_w'):
        d = np.array([R[s]['post'][key] - R[s]['pre'][key] for s in used])
        S[f'P2_{key}'] = dict(median=float(np.median(d)), frac_up=float(np.mean(d > 0.05)), frac_down=float(np.mean(d < -0.05)),
                              verdict='THRESHOLD RAISED' if np.mean(d > 0.05) >= 0.8 else ('LOWERED' if np.mean(d < -0.05) >= 0.8 else 'UNCHANGED'))
    S['frac_len_above'] = {st: float(np.median([R[s][st]['frac_len_above'] for s in used])) for st in ('pre', 'post')}
    st_ = os.path.join(FIG, 'perc_inv1_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc_inv1_summary_{k}'); k += 1
    json.dump(S, open(st_ + '.json', 'w'), indent=1); print(json.dumps({k: v for k, v in S.items() if k not in ('per_realisation', 'used')}, indent=1)); print('written', st_)


if __name__ == '__main__':
    main()
