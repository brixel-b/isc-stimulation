"""CH1: did stimulation channelise flow in the calibrated INV1 networks? Implements the Docs-log pre-registration of 11 Dec 2026
(approved by Bernard 13:57). Steady flow; Maillot et al. (2016) participation ratio d_Q (2D, length-weighted); C = 1/d_Q; L90.
States: PRE (stage-1 best), POST (stage 1+2 best), POST-S3.1 (PRE + S3.1 stage-2 change only), and 100 permutations of the stage-2
T multipliers among the 9 elements (storage multipliers do not enter steady flow).
Fields: primary = +10 kPa at each of the 7 INV1 source intervals, drained tunnel nodes at 0, other edges no-flow (INV1 BC);
secondary = permeameter left->right and top->bottom (box sides; the S1/S3 traces run diagonally in the section, so neither is
exactly along or across strike: implementation detail fixed before running, logged as such).
Reading exactly as pre-registered (median over networks of the per-network median over sources of dlogC, threshold +/-0.05, >= 11/14).
  python ch1_channeling.py -> out/ch1/ch1_r{seed}.json (never overwritten), figures_out/ch1_summary.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
OUT = os.path.join(HERE, 'out', 'ch1'); SUM = 'figures_out/ch1_summary_1.json'  # v1: NaN-safe medians (sources with no flow excluded), correction logged 11 Dec after the first run
SEEDS = [27, 31, 32, 33, 35, 36, 39, 40, 41, 43, 45, 46, 47, 49]
SOURCES = ['inj1p1', 'inj1p4', 'inj2p4', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3']
NPERM, DP = 100, 1e4
IS31 = 4  # index of S3.1 in inv1_core.ELEM

def metrics(net, q, live):
    l, a = net.seg_len[live], np.abs(q[live])
    if a.sum() == 0: return np.nan, np.nan
    dQ = (np.sum(l * a)) ** 2 / np.sum(l * a ** 2) / l.sum()
    o = np.argsort(-a); cum = np.cumsum((l * a)[o]) / np.sum(l * a); L90 = l[o][:np.searchsorted(cum, 0.9) + 1].sum() / l.sum()
    return float(dQ), float(L90)

def field(net, T, dn, dv):
    from dfnhm.flow import solve
    p, _ = solve(net, T, dn, dv); live = ~(np.isnan(p[net.seg_i]) | np.isnan(p[net.seg_j]))
    pp = np.where(np.isnan(p), 0.0, p); q = T / net.seg_len * (pp[net.seg_i] - pp[net.seg_j]); q[~live] = 0.0
    return q, live

def run(seed):
    import inv1_core as I
    from adjoint_loc_v1 import load_state
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'ch1_r{seed}.json')
    if os.path.exists(fn): return json.load(open(fn))
    fw = I.Forward(seed); net = fw.m.net; mu = fw.m.fluid.mu; x1, x2 = load_state(seed); NE = I.NE
    dr = np.asarray(fw.S['drained'])
    FIELDS = {s: (np.r_[dr, net.wells[s]], np.r_[np.zeros(len(dr)), DP]) for s in SOURCES}
    FIELDS['perm_LR'] = (np.r_[net.side['left'], net.side['right']], np.r_[np.full(len(net.side['left']), DP), np.zeros(len(net.side['right']))])
    FIELDS['perm_TB'] = (np.r_[net.side['top'], net.side['bottom']], np.r_[np.full(len(net.side['top']), DP), np.zeros(len(net.side['bottom']))])
    def Tof(mT): b, _ = fw.properties(mT, x1[NE:2 * NE], x1[2 * NE]); return b ** 3 / (12 * mu)
    def allf(mT, keys):
        T = Tof(mT); r = {}
        for k in keys: q, live = field(net, T, *FIELDS[k]); r[k] = metrics(net, q, live)
        return r
    pre_mT = x1[:NE]; post_mT = x1[:NE] + x2[:NE]; s31 = pre_mT.copy(); s31[IS31] += x2[IS31]
    keys = list(FIELDS)
    R = dict(seed=seed, PRE=allf(pre_mT, keys), POST=allf(post_mT, keys), POST_S31=allf(s31, keys))
    rng = np.random.default_rng(seed); perm = []
    for _ in range(NPERM):
        mp = pre_mT + rng.permutation(x2[:NE]); r = allf(mp, SOURCES)
        perm.append({k: v[0] for k, v in r.items()})
    R['PERM_dQ'] = perm
    json.dump(R, open(fn + '.part', 'w')); os.replace(fn + '.part', fn); print('written', fn, flush=True); return R

def dlogC(Rs, state, keys):
    # C = 1/dQ -> dlogC = log10(dQ_pre / dQ_state)
    return np.array([[np.log10(r['PRE'][k][0] / r[state][k][0]) for k in keys] for r in Rs])

def reading(v):
    med = float(np.median(v)); npos = int(np.sum(v > 0)); nneg = int(np.sum(v < 0))
    if med > 0.05 and npos >= 11: return 'CHANNELISED'
    if med < -0.05 and nneg >= 11: return 'DE-CHANNELISED'
    return 'NO CLEAR CHANGE'

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'run':
        from multiprocessing import Pool
        with Pool(2) as p: p.map(run, [int(s) for s in sys.argv[2:]] or SEEDS)
        sys.exit()
    assert not os.path.exists(SUM)
    Rs = [run(s) for s in SEEDS]
    S = {}
    for state in ('POST', 'POST_S31'):
        M = dlogC(Rs, state, SOURCES); per = np.nanmedian(M, axis=1)
        S[state] = dict(per_network_median_dlogC=dict(zip(map(str, SEEDS), np.round(per, 4).tolist())), median=float(np.median(per)),
                        n_pos=int(np.sum(per > 0)), n_neg=int(np.sum(per < 0)), reading=reading(per),
                        per_source_median=dict(zip(SOURCES, np.round(np.nanmedian(M, axis=0), 4).tolist())))
        Mp = dlogC(Rs, state, ['perm_LR', 'perm_TB'])
        S[state]['secondary'] = {k: dict(median=float(np.median(Mp[:, i])), n_pos=int(np.sum(Mp[:, i] > 0)), reading=reading(Mp[:, i])) for i, k in enumerate(['perm_LR', 'perm_TB'])}
        L = np.array([[np.log10(r[state][k][1] / r['PRE'][k][1]) for k in SOURCES] for r in Rs])
        S[state]['L90_median_dlog'] = float(np.nanmedian(np.nanmedian(L, axis=1)))
    # permutation null: per network, |median over sources of dlogC_perm| >= |real|
    frac = []
    for r, real in zip(Rs, np.nanmedian(dlogC(Rs, 'POST', SOURCES), axis=1)):
        pv = [np.nanmedian([np.log10(r['PRE'][k][0] / pp[k]) if pp[k] == pp[k] and pp[k] > 0 else np.nan for k in SOURCES]) for pp in r['PERM_dQ']]
        frac.append(float(np.mean(np.abs(pv) >= abs(real))))
    S['permutation_null'] = dict(per_network_fraction_ge_real=dict(zip(map(str, SEEDS), np.round(frac, 3).tolist())), median_fraction=float(np.median(frac)))
    S['n_undefined_source_network'] = int(sum(np.isnan(r[st][k][0]) for r in Rs for st in ('PRE','POST','POST_S31') for k in SOURCES))
    S['dQ_values'] = {str(r['seed']): {st: {k: round(v[0], 4) for k, v in r[st].items()} for st in ('PRE', 'POST', 'POST_S31')} for r in Rs}
    json.dump(S, open(SUM, 'w'), indent=1); print(json.dumps({k: v for k, v in S.items() if k != 'dQ_values'}, indent=1))
