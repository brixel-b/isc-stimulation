"""PERC2: intrinsic (boundary-condition-independent) percolation state and backbones of the 14 calibrated INV1 networks.
Pre-registered 9 Dec 2026 ~00:40 (Docs log); committed and tagged before any run.  No tunnel, no wells, no field data.
Rationale: PERC1 used the drained tunnel to define connection and (bug) omitted the explicit fault cores from G 'all'.

Fracture populations (from the model build, BEFORE pruning, clipped to the 80 m box): core (6 explicit fault traces),
damage (damage-zone + teeth fractures), background; the packed-interval line sources ('borehole' extras) are excluded.
The tunnel hole is ignored (geometry only); faces = the four edges of the box.

G  Geometry (identical PRE/POST)
 G1 Bour & Davy p/p_c (p_c = 6.78, a = 2.3, L = 80 m, benchmarks/critical_scaling: centres uniform in the box, full lengths):
    computed with the SAME convention = fractures whose centre lies in the box, full generated length; per population and
    'stochastic' (damage + background). Reported, not ruled on: clustered, oriented fault-zone fractures violate the isotropic
    Poisson assumption behind p_c, which is why G2 exists.
 G2 Empirical dilution threshold of the STOCHASTIC network (cores removed): keep each fracture with probability f
    (f = 0.20, 0.25, ..., 1.00; 40 draws each), spanning = one cluster touching left & right (S_LR) / bottom & top (S_TB);
    S(f) = mean of S_LR and S_TB. f_c = linear interpolation of S(f) = 0.5. Distance to threshold p/p_c,emp = 1/f_c.
    Rule G2: median over realisations of p/p_c,emp > 1.25 -> ABOVE THRESHOLD; 0.80-1.25 -> NEAR THRESHOLD;
    < 0.80, or S(1) < 0.5 in >= 50 % of realisations -> BELOW THRESHOLD.
 G3 (descriptive) with cores: fraction of stochastic fracture length in clusters touching a core (f = 1).
C  Conductive (model network as built, borehole extras removed; segment T from INV1 apertures, PRE and POST)
 C1 Invasion (highest T first): log T*_LR, log T*_TB = lowest T at which a cluster first spans the faces; T*_span = mean of the two.
    Rule C1 (as PERC1 P2): Delta log T*_span (POST-PRE) > +0.05 in >= 80 % -> RAISED; < -0.05 in >= 80 % -> LOWERED; else UNCHANGED.
 C2 Flow backbone: steady flow, unit head drop LR and TB (no-flow other faces), on the spanning cluster.
    B90 = smallest set of segments (by descending |q|) carrying 90 % of sum |q| l. Report its length fraction (channelling).
    Backbone overlap J = length-weighted Jaccard of B90 PRE vs POST, per direction, averaged.
    Rule C2: median J >= 0.8 -> SAME BACKBONE; <= 0.5 -> REORGANISED; else PARTLY REORGANISED.
 C3 (descriptive) K_eff (flow per unit head, LR & TB) PRE/POST; Delta log K_eff; critical-path check: K_eff vs T*_span
    across realisations (Spearman) and log(K_eff/T*_span).
 C4 (descriptive) topological backbone at the full network: biconnected component containing a virtual source-sink edge
    (source = left face, sink = right face; then bottom/top), length fraction; identical PRE/POST (geometry), reported once.
  python perc2_intrinsic.py -> figures_out/perc2_summary[_k].json + out/perc2/perc2_r{seed}.npz"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr
PC, LB = 6.78, 80.0
FGRID = np.round(np.arange(0.20, 1.0001, 0.05), 2); NDRAW = 40


def pBD(l):
    l = np.asarray(l, float)
    return (np.sum(l[l < LB] ** 2) + np.sum(LB * l[l >= LB])) / LB ** 2


def comps(n, si, sj, m):
    return connected_components(coo_matrix((np.ones(m.sum()), (si[m], sj[m])), shape=(n, n)), directed=False)[1]


def spans(lab, side):
    s = lambda a, b: np.intersect1d(lab[side[a]], lab[side[b]]).size > 0
    return s('left', 'right'), s('bottom', 'top')


def invasion(Tlog, si, sj, n, A, B):
    order = np.argsort(-Tlog); par = np.arange(n + 2); a, b = n, n + 1
    def f(i):
        r = i
        while par[r] != r: r = par[r]
        while par[i] != r: par[i], i = r, par[i]
        return r
    for x in A: par[f(x)] = f(a)
    for x in B: par[f(x)] = f(b)
    for k in order:
        u, v = f(si[k]), f(sj[k])
        if u == v: continue
        par[u] = v
        if f(a) == f(b): return float(Tlog[k])
    return np.nan


def flow(net_n, si, sj, ln, T, A, B, m):
    lab = comps(net_n, si, sj, m); sp = np.intersect1d(lab[A], lab[B])
    on = m & np.isin(lab[si], sp)
    nodes = np.unique(np.r_[si[on], sj[on]]); idx = -np.ones(net_n, int); idx[nodes] = np.arange(nodes.size)
    i, j = idx[si[on]], idx[sj[on]]; C = T[on] / np.maximum(ln[on], 1e-3); nn = nodes.size
    K = coo_matrix((np.r_[C, C, -C, -C], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(nn, nn)).tocsr()
    h = np.full(nn, np.nan); a = np.isin(nodes, A); b = np.isin(nodes, B); h[a] = 1.0; h[b] = 0.0; fr_ = ~(a | b)
    h[fr_] = spsolve(K[fr_][:, fr_].tocsc(), -K[fr_][:, ~fr_] @ h[~fr_])
    q = np.zeros(len(si)); q[on] = C * (h[i] - h[j]); Q = float((K @ h)[a].sum())
    w = np.abs(q) * ln; o = np.argsort(-w); c = np.cumsum(w[o]); k = np.searchsorted(c, 0.9 * c[-1]) + 1
    B90 = np.zeros(len(si), bool); B90[o[:k]] = True
    return Q, B90


def bicon_frac(n, si, sj, ln, m, A, B):
    import networkx as nx
    G = nx.Graph(); s, t = n, n + 1
    for k in np.flatnonzero(m): G.add_edge(int(si[k]), int(sj[k]), k=int(k))
    for x in A: G.add_edge(s, int(x), k=-1)
    for x in B: G.add_edge(t, int(x), k=-1)
    G.add_edge(s, t, k=-2)
    for comp in nx.biconnected_component_edges(G):
        comp = list(comp)
        if any({u, v} == {s, t} for u, v in comp):
            ks = [G[u][v]['k'] for u, v in comp]; ks = np.array([x for x in ks if x >= 0], int)
            return float(ln[ks].sum() / ln[m].sum())
    return 0.0


def main():
    import inv1_core as I; I.configure()
    import concept_model as CM, sitesec as Z, adjoint_loc_v1 as J
    from dfnhm.geometry import build_network, Fractures
    CAP = {}; _s, _b, _clip = CM._seg, CM.build, CM.clip_xy
    def seg(c, strike, l): CAP['segs'].append((np.asarray(c, float).copy(), np.asarray(l, float).copy())); return _s(c, strike, l)
    def build(*a, **k):
        cfg = a[0] if a else k.get('cfg', CM.CFG); CAP.clear(); CAP['segs'] = []; CAP['n_extra'] = len(cfg.get('extra_fracs', []))
        return _b(*a, **k)
    def clip(xy, L, *a, **k):
        r = _clip(xy, L, *a, **k); CAP['raw'] = np.asarray(xy).copy(); CAP['keep'] = r[1].copy(); CAP['xyc'] = r[0].copy(); return r
    _bn = CM.build_network
    def bn(fr, *a, **k): CAP['fr'] = fr; return _bn(fr, *a, **k)
    CM._seg, CM.build, CM.clip_xy, CM.build_network = seg, build, clip, bn; Z.CM.build = build
    FIG = os.path.join(HERE, 'figures_out'); OUTD = os.path.join(HERE, 'out', 'perc2'); os.makedirs(OUTD, exist_ok=True)
    used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
    R = {}
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net
        # ---------- populations (pre-clip order: cores, _seg calls..., extras)
        raw, keep = CAP['raw'], CAP['keep']; ntot = len(raw); nex = CAP['n_extra']
        ncore = ntot - nex - sum(len(c) for c, _ in CAP['segs'])
        pop = np.array(['core'] * ncore + sum((['damage'] * len(c) for c, _ in CAP['segs'][:-1]), [])
                       + ['background'] * len(CAP['segs'][-1][0]) + ['borehole'] * nex)
        cen = np.r_[0.5 * (raw[:ncore, :2] + raw[:ncore, 2:]), np.concatenate([c for c, _ in CAP['segs']]),
                    0.5 * (raw[ntot - nex:, :2] + raw[ntot - nex:, 2:]) if nex else np.zeros((0, 2))]
        lgen = np.r_[np.hypot(*(raw[:ncore, 2:] - raw[:ncore, :2]).T), np.concatenate([l for _, l in CAP['segs']]),
                     np.hypot(*(raw[ntot - nex:, 2:] - raw[ntot - nex:, :2]).T) if nex else []]
        inbox = (cen >= 0).all(1) & (cen <= LB).all(1)
        G1 = {}
        for k, m in (('background', pop == 'background'), ('damage', pop == 'damage'),
                     ('stochastic', (pop == 'damage') | (pop == 'background')), ('core', pop == 'core')):
            G1[k] = float(pBD(lgen[m & inbox]) / PC)
        G1['stochastic_all_centres'] = float(pBD(lgen[(pop == 'damage') | (pop == 'background')]) / PC)
        # ---------- unpruned clipped network (no extras)
        frA = CAP['fr']; popk = pop[keep]; assert len(popk) == len(frA.b0)
        sel = popk != 'borehole'; frS = frA.subset(sel); popS = popk[sel]
        g = build_network(frS, wells={}, refine=None, prune=False)
        n, si, sj, ln, fid = len(g.nodes), np.asarray(g.seg_i), np.asarray(g.seg_j), np.asarray(g.seg_len), np.asarray(g.seg_fid)
        isc = popS[fid] == 'core'; stoch = ~isc
        rng = np.random.default_rng(1000 + seed); nf = len(popS); S = []
        for f in FGRID:
            s = []
            for _ in range(NDRAW):
                kf = rng.uniform(size=nf) < f
                m = stoch & kf[fid]; lab = comps(n, si, sj, m); a, b = spans(lab, g.side); s.append(0.5 * (a + b))
            S.append(np.mean(s))
        S = np.array(S)
        fc = float(np.interp(0.5, S, FGRID)) if S[-1] >= 0.5 and S[0] < 0.5 else (np.nan if S[-1] < 0.5 else float(FGRID[0]))
        lab = comps(n, si, sj, np.ones(len(si), bool)); corelab = np.unique(lab[si[isc]])
        G3 = float(ln[stoch & np.isin(lab[si], corelab)].sum() / ln[stoch].sum())
        topo = dict(LR=bicon_frac(n, si, sj, ln, np.ones(len(si), bool), g.side['left'], g.side['right']),
                    TB=bicon_frac(n, si, sj, ln, np.ones(len(si), bool), g.side['bottom'], g.side['top']))
        # ---------- conductive on the model network (borehole extras removed)
        kept = np.asarray(net.kept); popn = popk[kept]; mfid = np.asarray(net.seg_fid)
        mm = popn[mfid] != 'borehole'
        msi, msj, mln, mn = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
        x1, x2 = J.load_state(seed); ne = I.NE; res = dict(G1=G1, S=S.tolist(), fc=fc, p_emp=(1 / fc if fc == fc else np.nan),
                                                       S1=float(S[-1]), G3=G3, topo=topo)
        B = {}
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
            Tl = np.where(mm, Tlog, -99.0)
            tLR = invasion(Tl, msi, msj, mn, net.side['left'], net.side['right'])
            tTB = invasion(Tl, msi, msj, mn, net.side['bottom'], net.side['top'])
            T = np.where(mm, 10 ** Tlog, 0.0)
            QLR, BLR = flow(mn, msi, msj, mln, T, net.side['left'], net.side['right'], mm)
            QTB, BTB = flow(mn, msi, msj, mln, T, net.side['bottom'], net.side['top'], mm)
            B[st] = (BLR, BTB)
            res[st] = dict(logTstar_LR=tLR, logTstar_TB=tTB, logTstar_span=0.5 * (tLR + tTB),
                           logK_LR=float(np.log10(QLR)), logK_TB=float(np.log10(QTB)),
                           B90_lenfrac_LR=float(mln[BLR].sum() / mln[mm].sum()), B90_lenfrac_TB=float(mln[BTB].sum() / mln[mm].sum()),
                           frac_len_above_Tspan=float(mln[mm & (Tlog >= 0.5 * (tLR + tTB))].sum() / mln[mm].sum()))
        jac = lambda u, v: float(mln[u & v].sum() / mln[u | v].sum())
        res['J_LR'], res['J_TB'] = jac(B['pre'][0], B['post'][0]), jac(B['pre'][1], B['post'][1]); res['J'] = 0.5 * (res['J_LR'] + res['J_TB'])
        np.savez(os.path.join(OUTD, f'perc2_r{seed}.npz'), B90_pre_LR=B['pre'][0], B90_pre_TB=B['pre'][1],
                 B90_post_LR=B['post'][0], B90_post_TB=B['post'][1], mm=mm, S=S, F=FGRID)
        R[seed] = res
        print(seed, {k: round(v, 2) for k, v in G1.items()}, 'S1', round(S[-1], 2), 'fc', fc, 'G3', round(G3, 2),
              'T*', round(res['pre']['logTstar_span'], 2), round(res['post']['logTstar_span'], 2), 'J', round(res['J'], 2), flush=True)
    med = lambda v: float(np.nanmedian(v)); U = used
    pe = np.array([R[s]['p_emp'] for s in U]); s1 = np.array([R[s]['S1'] for s in U])
    mpe = med(pe)
    vG2 = 'BELOW THRESHOLD' if (np.mean(s1 < 0.5) >= 0.5 or mpe < 0.8) else ('ABOVE THRESHOLD' if mpe > 1.25 else 'NEAR THRESHOLD')
    dT = np.array([R[s]['post']['logTstar_span'] - R[s]['pre']['logTstar_span'] for s in U])
    vC1 = 'RAISED' if np.mean(dT > 0.05) >= 0.8 else ('LOWERED' if np.mean(dT < -0.05) >= 0.8 else 'UNCHANGED')
    Jm = med([R[s]['J'] for s in U]); vC2 = 'SAME BACKBONE' if Jm >= 0.8 else ('REORGANISED' if Jm <= 0.5 else 'PARTLY REORGANISED')
    Ts = np.array([R[s]['pre']['logTstar_span'] for s in U]); Ks = np.array([0.5 * (R[s]['pre']['logK_LR'] + R[s]['pre']['logK_TB']) for s in U])
    dK = np.array([0.5 * (R[s]['post']['logK_LR'] + R[s]['post']['logK_TB'] - R[s]['pre']['logK_LR'] - R[s]['pre']['logK_TB']) for s in U])
    Sm = dict(used=U, per_realisation={str(k): v for k, v in R.items()},
              G1={k: dict(median=med([R[s]['G1'][k] for s in U]), min=float(min(R[s]['G1'][k] for s in U)), max=float(max(R[s]['G1'][k] for s in U)))
                  for k in R[U[0]]['G1']},
              G2=dict(median_p_emp=mpe, min=float(np.nanmin(pe)), max=float(np.nanmax(pe)), frac_S1_below_half=float(np.mean(s1 < 0.5)), verdict=vG2),
              G3=dict(median=med([R[s]['G3'] for s in U])),
              C1=dict(median_dlogT=float(np.median(dT)), frac_up=float(np.mean(dT > 0.05)), frac_down=float(np.mean(dT < -0.05)), verdict=vC1,
                      pre_median=med(Ts)),
              C2=dict(median_J=Jm, B90_lenfrac_pre=med([0.5 * (R[s]['pre']['B90_lenfrac_LR'] + R[s]['pre']['B90_lenfrac_TB']) for s in U]),
                      B90_lenfrac_post=med([0.5 * (R[s]['post']['B90_lenfrac_LR'] + R[s]['post']['B90_lenfrac_TB']) for s in U]), verdict=vC2),
              C3=dict(median_dlogK=float(np.median(dK)), rho_K_Tstar=float(spearmanr(Ks, Ts)[0]), median_logK_minus_Tstar=float(np.median(Ks - Ts))),
              C4=dict(LR=med([R[s]['topo']['LR'] for s in U]), TB=med([R[s]['topo']['TB'] for s in U])))
    st_ = os.path.join(FIG, 'perc2_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc2_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in Sm.items() if k not in ('per_realisation', 'used')}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
