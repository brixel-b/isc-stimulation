"""P2M: connectivity metrics of a network STATE (pre-registered 12 Dec 2026 before any P2M output; Bernard approved 20:18-20:20).
Written as a reusable module: the SAME function (state_metrics) is applied to the phase-2 baseline now and, unchanged, to every step of the
phase-3 mechanistic reconstruction (after HS2, HS4, HS5, HS3, HS8, HS1, chronological), so each metric can be followed through the
stimulation sequence. Definitions are those of the audited analyses PERC1 (thresholds, pair bottlenecks), PERC4 (invasion percolation)
and CH1/backbone (flow backbone, channeling), with the shared flux (dfnhm.flow.segment_flux, L_MIN floor).

Per state (segment apertures b of one network; borehole segments infinitely conductive in the percolation metrics, as PERC1):
 M1 threshold   geometric p/pc (Bour & Davy, all fractures, L 80 m, pc 6.78; geometry only, identical for all states of a network);
                logT*_w (all main-cluster test intervals in one cluster, invasion order) and logT*_tun (... and connected to the drained
                tunnel nodes); pair bottleneck (max-min path) and d = log T_b - log T*_tun for the 36 field pairs; fraction of fracture length
                with T >= T*_tun.
 M2 backbone    for each of the 7 field sources: steady flow to the drained nodes (dfnhm.backbone.analyse, radial, eps 0.01): backbone length,
                channeling d_Q (Maillot), L90 = fraction of live fracture length carrying 90 % of sum(l|q|).
 M3 seismic     (S1) share of sum(l|q|) on segments whose midpoint lies within 2 m (in the section plane) of an HS event (HS1-5, HS8 catalogue
                of fs8_moment, events within 5 m of the section plane, projected); the same for 48 rotated clouds (fs8_moment.rotated);
                per source; statistic = median over sources of (observed share - null median) and the observed rank in the null.
                For phase-3 states the clouds are the CUMULATIVE events of the stimulations performed so far.
 M4 local       for each HS interval (HS2 inj1p1, HS3 inj1p2, HS5 inj1p3, HS4 inj1p4, HS8 inj1p5, HS1 inj2p1): widest-path bottleneck to the
                drained nodes, d_int = log T_b - log T*_tun; steady conductance to the drained nodes (Q per unit dp).
 M5 IP          from each of the 10 injection intervals (PERC4): T*_IP(R) for R = 5, 10, 15, 20, 25 m; binding constriction (min T before the
                invaded cluster reaches 25 m): r_b, log T_b; next constriction = min log T among segments invaded after the cluster passes
                5 m, up to 25 m.
Readings on the BASELINE (phase 2; primary = best fit of each of the 10 admissible networks; RML samples give bands, no verdict):
 R1 near threshold: median p/pc in [1.0, 1.5] AND median over networks of the pair-d spread (p90 - p10) < 1 log -> NEAR THRESHOLD; else
    report the values (NOT NEAR / MIXED).
 R2 S1 (model counterpart of S2c): observed share above the null p95 (median over sources) in >= 8/10 networks -> MODEL REPRODUCES;
    <= 2/10 -> DOES NOT; else PARTIAL.
 R3 local (Krietsch/Villiger prediction): median d_int of the S1 intervals (HS2, HS3, HS8, HS1) < median d_int of the S3 intervals (HS4,
    HS5) in >= 8/10 networks -> SUPPORTED; <= 2/10 -> NOT SUPPORTED; else MIXED.
 R4 P1 rerun (PERC1 rule): Spearman over usable pairs of d_PRE vs field dlogD (Theis), median over networks: rho <= -0.3 SUPPORTED,
    rho >= 0 NOT SUPPORTED, else WEAK. Secondary: field dlogdp.
 R5 IP-a: median r_b of the S1 HS intervals < that of the S3 HS intervals in >= 8/10 networks -> SUPPORTED; <= 2/10 NOT; else MIXED.
 R6 IP-b (descriptive, n = 6, direction stated: rho > 0): Spearman over the 6 HS intervals between Krietsch's post-stimulation interval
    log T and the baseline next-constriction log T (median over networks).
  python p2m_metrics.py baseline   -> out/p2m/baseline_r{seed}_{state}.json, figures_out/p2m_summary.json (refuses to overwrite)"""
import os, sys, json, glob, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
OUT, SUM = os.path.join(HERE, 'out', 'p2m'), os.path.join(HERE, 'figures_out', 'p2m_summary.json')
HSI = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1'); S1HS, S3HS = ('HS2', 'HS3', 'HS8', 'HS1'), ('HS4', 'HS5')
INTERVALS = ['inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1', 'inj2p2', 'inj2p3', 'inj2p4', 'inj2p5']
RAD = [5, 10, 15, 20, 25]; NROT = 48; DIST = 2.0; OOP = 5.0
_REC = []


def setup_env():
    os.environ.update(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed',
                      CAL_FILE=os.path.join(HERE, 'out', 'concept_campaign', 'v13_calibration.json'), ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'}))
    import concept_model as CM                               # record generated fracture lengths for the geometric p (PERC1 hook)
    _s, _b = CM._seg, CM.build
    def seg(c, strike, l): _REC.append(np.asarray(l, float).copy()); return _s(c, strike, l)
    def build(*a, **k): _REC.clear(); return _b(*a, **k)
    CM._seg, CM.build = seg, build


def forward(seed):
    import inv1_core as I
    fw = I.Forward(seed)
    from dfnhm.geometry import percolation_parameter
    fw.geo_ppc = float(percolation_parameter(np.concatenate(_REC), 80.0) / 6.78) if _REC else np.nan
    return fw


def _graph(net):
    si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]; a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]
    return si, sj, n, a_to, a_seg, np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]


def state_metrics(fw, b, events=None, rot_events=None):
    """fw: inv1_core.Forward; b: segment apertures of the state; events: (N,2) projected event coordinates (model frame) or None;
    rot_events: list of (N,2) arrays (null clouds)."""
    import perc_inv1 as P1, perc3_radial as P3, perc4_radial_theory as P4
    from dfnhm.backbone import analyse
    net, m = fw.m.net, fw.m; si, sj, n, a_to, a_seg, ptr = _graph(net); ln = net.seg_len; X = np.asarray(net.nodes)
    bh = np.asarray(fw.S['bh'], bool); tun = [int(k) for k in net.outer_nodes]
    Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog)
    lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
    W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax(); W = {k: v for k, v in W0.items() if lab[v] == main_}
    out = dict(p_pc=getattr(fw, 'geo_ppc', np.nan), n_wells_main=len(W))
    Tt = P1.crit(Tlog, si, sj, n, [[v] for v in W.values()] + [tun]); out['logTstar_w'] = P1.crit(Tlog, si, sj, n, [[v] for v in W.values()]); out['logTstar_tun'] = Tt
    pairs = [(a, o) for (a, o) in fw.pairs if a in W and o in W]; bn = P1.bottlenecks(Tlog, si, sj, n, [(W[a], W[o]) for a, o in pairs])
    out['pair_d'] = {f'{a}>{o}': float(bn[(W[a], W[o])] - Tt) for a, o in pairs}
    fr = ~bh; out['frac_len_above'] = float(ln[fr & (Tlog >= Tt)].sum() / ln[fr].sum())
    mid = 0.5 * (X[si] + X[sj]); tree = cKDTree(events) if events is not None and len(events) else None
    trees = [cKDTree(e) for e in rot_events] if rot_events else []
    near = lambda tr: (tr.query(mid, k=1, distance_upper_bound=DIST)[0] <= DIST) if tr is not None else np.zeros(len(mid), bool)
    nobs = near(tree); nrot = [near(t) for t in trees]; out['M2'] = {}; out['M3'] = {}
    srcs = sorted({a for a, _ in fw.pairs})
    for s in srcs:
        if s not in W: continue
        A = analyse(m, b, mode='radial', well=s); q = np.abs(A['field']['q']); w = ln * q; live = A['field']['live']; tot = w[live].sum()
        oo = np.argsort(-w[live]); cum = np.cumsum(w[live][oo]) / max(tot, 1e-300); L90 = float(ln[live][oo][:np.searchsorted(cum, 0.9) + 1].sum() / ln[live].sum())
        out['M2'][s] = dict(L_flow=float(A['L_flow']), d_Q=float(A['d_Q']), L90=L90, Q=float(A['Q']))
        if tree is not None:
            sh = float(w[nobs].sum() / tot); nul = np.array([w[r].sum() / tot for r in nrot])
            out['M3'][s] = dict(share=sh, null_median=float(np.median(nul)) if len(nul) else None, null_p95=float(np.percentile(nul, 95)) if len(nul) else None,
                                rank=float(np.mean(nul < sh)) if len(nul) else None)
    adj_w = Tlog[a_seg]; out['M4'] = {}
    for h, k in HSI.items():
        if k not in W: continue
        bw = P3.widest(n, ptr, a_to, adj_w, W[k]); bt = float(np.max(bw[tun])); A = analyse(m, b, mode='radial', well=k)
        out['M4'][h] = dict(interval=k, logTb_tun=bt, d_int=bt - Tt, Q_per_dp=float(A['Q']) / 1e4)
    out['M5'] = {}
    for k in INTERVALS:
        if k not in W: continue
        s = W[k]; d = np.hypot(*(X - X[s]).T); Tq, rq, sq = P4.invasion_from(n, ptr, a_to, adj_w, a_seg, s, d)
        tr = {str(R): float(np.min(Tq[:np.searchsorted(rq, R, side='left') + 1])) if (rq >= R).any() else None for R in RAD}
        k25 = np.searchsorted(rq, 25, side='left') + 1 if (rq >= 25).any() else len(Tq); i_b = int(np.argmin(Tq[:k25]))
        sb = sq[i_b]; rb = float(np.hypot(*(0.5 * (X[si[sb]] + X[sj[sb]]) - X[s])))
        beyond = (rq > 5) & (np.arange(len(Tq)) < k25)
        out['M5'][k] = dict(TstarIP=tr, r_b=rb, logT_b=float(Tq[i_b]), next_constriction=float(np.min(Tq[beyond])) if beyond.any() else None)
    return out


def projected_events(fw, hs=None):
    """HS events (fs8_moment catalogue) within OOP m of the section plane, in model coordinates; hs = list of HS names (cumulative) or None."""
    import fs8_moment as F
    Z = fw.Z; G = Z.G; c0, Vt = np.array(G['c0']), np.array(G['Vt'])
    def proj(P, m_):
        Pm = P[m_]; oop = np.abs((Pm - c0) @ Vt[2]); xy = Z._pr(Pm) + Z.SHIFT; return xy[oop <= OOP]
    msk = np.isin(F.HSv, hs) if hs else np.ones(len(F.HSv), bool)
    return proj(F.P0, msk), [proj(F.rotated(sd), msk) for sd in range(NROT)]


def baseline():
    assert not os.path.exists(SUM); os.makedirs(OUT, exist_ok=True); setup_env()
    P2 = os.path.join(HERE, 'out', 'p2_baseline'); adm = json.load(open(os.path.join(P2, 'select.json')))['admissible']
    import inv1_core as I, run_inv1_field as RF
    rows = {}
    for sd in adm:
        fw = forward(sd); ev, rot = projected_events(fw)
        fits = [json.load(open(f)) for f in glob.glob(os.path.join(P2, f'fit_r{sd}_*.json'))]; best = min(fits, key=lambda r: r['cost'])
        states = [('best', np.array(best['x']))] + [(os.path.basename(f)[:-5], np.array(json.load(open(f))['x'])) for f in sorted(glob.glob(os.path.join(P2, f'rml_r{sd}_k*.json')))]
        for nm, x in states:
            fn = os.path.join(OUT, f'baseline_r{sd}_{nm}.json')
            if os.path.exists(fn): rows[(sd, nm)] = json.load(open(fn)); continue
            b, _ = fw.properties(x[:I.NE], x[I.NE:2 * I.NE], x[2 * I.NE]); r = state_metrics(fw, b, ev, rot); r.update(seed=sd, state=nm)
            json.dump(r, open(fn, 'x'), indent=1, default=float); rows[(sd, nm)] = r; print(sd, nm, flush=True)
    B = {sd: rows[(sd, 'best')] for sd in adm}; S = dict(admissible=adm)
    ppc = np.median([B[s]['p_pc'] for s in adm]); spread = np.median([np.subtract(*np.percentile(list(B[s]['pair_d'].values()), [90, 10])) for s in adm])
    S['R1'] = dict(p_pc_median=float(ppc), pair_d_spread_median=float(spread), verdict='NEAR THRESHOLD' if (1.0 <= ppc <= 1.5 and spread < 1) else ('MIXED' if (1.0 <= ppc <= 1.5 or spread < 1) else 'NOT NEAR'))
    above = [np.median([v['share'] > v['null_p95'] for v in B[s]['M3'].values()]) > 0.5 for s in adm]; k = int(sum(above))
    S['R2'] = dict(n_networks_above_p95=k, verdict='MODEL REPRODUCES' if k >= 8 else ('DOES NOT' if k <= 2 else 'PARTIAL'))
    c = [np.median([B[s]['M4'][h]['d_int'] for h in S1HS if h in B[s]['M4']]) < np.median([B[s]['M4'][h]['d_int'] for h in S3HS if h in B[s]['M4']]) for s in adm]; k = int(sum(c))
    S['R3'] = dict(n_networks=k, verdict='SUPPORTED' if k >= 8 else ('NOT SUPPORTED' if k <= 2 else 'MIXED'))
    F = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); dD = {f'{r.source}>{r.obs}': float(r.dlogD_theis) for r in F[F.usable.astype(bool)].itertuples()}
    O0, O1 = RF.field_obs(False), RF.field_obs(True); dP = {f'{k[0][0]}>{k[0][1]}': O1[k][0] - O0[k][0] for k in O0 if k[1] == 'logdp' and k in O1}
    rh = lambda s, ref: spearmanr([B[s]['pair_d'][p] for p in B[s]['pair_d'] if p in ref], [ref[p] for p in B[s]['pair_d'] if p in ref])[0]
    m1 = float(np.median([rh(s, dD) for s in adm])); S['R4'] = dict(median_rho=m1, median_rho_dp=float(np.median([rh(s, dP) for s in adm])),
                                                                      verdict='SUPPORTED' if m1 <= -0.3 else ('NOT SUPPORTED' if m1 >= 0 else 'WEAK'))
    rb = lambda s, hs: np.median([B[s]['M5'][HSI[h]]['r_b'] for h in hs if HSI[h] in B[s]['M5']]); k = int(sum(rb(s, S1HS) < rb(s, S3HS) for s in adm))
    S['R5'] = dict(n_networks=k, verdict='SUPPORTED' if k >= 8 else ('NOT SUPPORTED' if k <= 2 else 'MIXED'))
    K = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'villiger2020', 'hs_krietsch_table6_1.csv'), comment='#').set_index('experiment')
    nc = {h: np.median([B[s]['M5'][HSI[h]]['next_constriction'] for s in adm if HSI[h] in B[s]['M5'] and B[s]['M5'][HSI[h]]['next_constriction'] is not None]) for h in HSI}
    S['R6'] = dict(rho=float(spearmanr([np.log10(K.loc[h, 'T1_m2s']) for h in HSI], [nc[h] for h in HSI])[0]), next_constriction=nc, direction_expected='rho > 0', n=6)
    json.dump(S, open(SUM, 'x'), indent=1, default=float); print(json.dumps({k: v for k, v in S.items() if k != 'admissible'}, indent=1, default=float))


if __name__ == '__main__':
    if sys.argv[1:] == ['baseline']: baseline()
