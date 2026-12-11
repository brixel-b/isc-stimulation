"""CH1b: corrected re-run of CH1 (pre-registered in the Docs log 11 Dec 2026, approved by Bernard 14:10).
Correction: CH1 computed d_Q per segment with q = T/l * dp; sub-mm segments amplify solver round-off (network 35, INJ1.P4: a 0.9 um
segment carried 36 % of sum l q^2), and drained tunnel-tunnel segments counted as connected length. CH1 is superseded, kept as run.
Changes (fixed before running):
  1. d_Q and L90 per FRACTURE (seg_fid): S_f = sum of live segment lengths, Q_f = sum(l|q|)/S_f; d_Q = (sum S_f Q_f)^2/(sum S_f Q_f^2)/sum S_f.
     Check variant: per segment with segments < 1 mm dropped.
  2. Segments with both nodes drained (tunnel) excluded from connected length.
  3. Rerouting: w_f = S_f Q_f / sum(S_f Q_f) (share of flow carried by fracture f). Overlap O = sum_f min(w_pre, w_state) (1 = same
     fractures carry the same shares; 1-O = share of flow that moved to other fractures). Backbone Jaccard J90 between the sets of
     fractures carrying 90 % of the flow.
Everything else as CH1: steady flow, 7 sources at +10 kPa with drained tunnel nodes at 0 (other edges no-flow), permeameter fields
secondary, states PRE / POST / POST_S31, 100 permutations of the stage-2 T multipliers.
Readings (as CH1 for concentration): median over networks of per-network median over sources of dlogC; CHANNELISED if > +0.05 and
>= 11/14 positive (mirror for DE-CHANNELISED), else NO CLEAR CHANGE.
Rerouting: REROUTED BEYOND RANDOM if the per-network median-over-sources O is below the 5th percentile of that network's permutation O
in >= 11/14 networks; else NOT BEYOND RANDOM. Magnitude reported descriptively (median 1-O, J90).
  python ch1b_channeling.py run [seeds] -> out/ch1b/ch1b_r{seed}.json ; python ch1b_channeling.py -> figures_out/ch1b_summary.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
OUT = os.path.join(HERE, 'out', 'ch1b'); SUM = 'figures_out/ch1b_summary.json'
SEEDS = [27, 31, 32, 33, 35, 36, 39, 40, 41, 43, 45, 46, 47, 49]
SOURCES = ['inj1p1', 'inj1p4', 'inj2p4', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3']
NPERM, DP, IS31, LMIN = 100, 1e4, 4, 1e-3

def field(net, T, dn, dv, tun):
    from dfnhm.flow import solve
    p, _ = solve(net, T, dn, dv); live = ~(np.isnan(p[net.seg_i]) | np.isnan(p[net.seg_j])) & ~tun
    pp = np.where(np.isnan(p), 0.0, p); q = T / net.seg_len * (pp[net.seg_i] - pp[net.seg_j]); q[~live] = 0.0
    return q, live

def frac_metrics(net, q, live):
    l = net.seg_len; nf = int(net.seg_fid.max()) + 1
    S = np.bincount(net.seg_fid[live], l[live], nf); F = np.bincount(net.seg_fid[live], (l * np.abs(q))[live], nf)  # F = S_f Q_f
    k = S > 0; S, F = S[k], F[k]; ids = np.flatnonzero(k)
    if F.sum() <= 0: return dict(dQ=np.nan, L90=np.nan, dQseg=np.nan), None
    Q = F / S; dQ = F.sum() ** 2 / np.sum(S * Q ** 2) / S.sum()
    o = np.argsort(-Q); cum = np.cumsum(F[o]) / F.sum(); n90 = np.searchsorted(cum, 0.9) + 1; L90 = S[o][:n90].sum() / S.sum()
    ls = live & (l >= LMIN); a = np.abs(q[ls]); dQseg = (np.sum(l[ls] * a)) ** 2 / np.sum(l[ls] * a ** 2) / l[ls].sum() if a.sum() > 0 else np.nan
    w = np.zeros(nf); w[ids] = F / F.sum(); bb = np.zeros(nf, bool); bb[ids[o[:n90]]] = True
    return dict(dQ=float(dQ), L90=float(L90), dQseg=float(dQseg)), (w, bb)

def compare(A, B):
    if A is None or B is None: return np.nan, np.nan
    O = float(np.minimum(A[0], B[0]).sum()); J = float((A[1] & B[1]).sum() / max((A[1] | B[1]).sum(), 1)); return O, J

def run(seed):
    import inv1_core as I
    from adjoint_loc_v1 import load_state
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'ch1b_r{seed}.json')
    if os.path.exists(fn): return json.load(open(fn))
    fw = I.Forward(seed); net = fw.m.net; mu = fw.m.fluid.mu; x1, x2 = load_state(seed); NE = I.NE
    dr = np.asarray(fw.S['drained']); tun = np.isin(net.seg_i, dr) & np.isin(net.seg_j, dr)
    FIELDS = {s: (np.r_[dr, net.wells[s]], np.r_[np.zeros(len(dr)), DP]) for s in SOURCES}
    FIELDS['perm_LR'] = (np.r_[net.side['left'], net.side['right']], np.r_[np.full(len(net.side['left']), DP), np.zeros(len(net.side['right']))])
    FIELDS['perm_TB'] = (np.r_[net.side['top'], net.side['bottom']], np.r_[np.full(len(net.side['top']), DP), np.zeros(len(net.side['bottom']))])
    def Tof(mT): b, _ = fw.properties(mT, x1[NE:2 * NE], x1[2 * NE]); return b ** 3 / (12 * mu)
    def allf(mT, keys):
        T = Tof(mT); r = {}
        for k in keys: q, live = field(net, T, *FIELDS[k], tun); r[k] = frac_metrics(net, q, live)
        return r
    pre_mT = x1[:NE]; s31 = pre_mT.copy(); s31[IS31] += x2[IS31]; keys = list(FIELDS)
    PRE = allf(pre_mT, keys); R = dict(seed=seed, n_tunnel_segments=int(tun.sum()), PRE={k: v[0] for k, v in PRE.items()})
    for st, mT in (('POST', pre_mT + x2[:NE]), ('POST_S31', s31)):
        r = allf(mT, keys); R[st] = {k: dict(**v[0], O=compare(PRE[k][1], v[1])[0], J90=compare(PRE[k][1], v[1])[1]) for k, v in r.items()}
    rng = np.random.default_rng(seed); perm = []
    for _ in range(NPERM):
        r = allf(pre_mT + rng.permutation(x2[:NE]), SOURCES)
        perm.append({k: dict(dQ=v[0]['dQ'], O=compare(PRE[k][1], v[1])[0]) for k, v in r.items()})
    R['PERM'] = perm
    json.dump(R, open(fn + '.part', 'w')); os.replace(fn + '.part', fn); print('written', fn, flush=True); return R

def reading(v):
    med = float(np.median(v)); npos = int(np.sum(v > 0)); nneg = int(np.sum(v < 0))
    if med > 0.05 and npos >= 11: return 'CHANNELISED'
    if med < -0.05 and nneg >= 11: return 'DE-CHANNELISED'
    return 'NO CLEAR CHANGE'

def lg(a, b): return np.log10(a / b) if (a == a and b == b and a > 0 and b > 0) else np.nan

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'run':
        from multiprocessing import Pool
        with Pool(2) as p: p.map(run, [int(s) for s in sys.argv[2:]] or SEEDS)
        sys.exit()
    assert not os.path.exists(SUM)
    Rs = [run(s) for s in SEEDS]; S = {}
    for st in ('POST', 'POST_S31'):
        M = np.array([[lg(r['PRE'][k]['dQ'], r[st][k]['dQ']) for k in SOURCES] for r in Rs]); per = np.nanmedian(M, 1)
        Ms = np.array([[lg(r['PRE'][k]['dQseg'], r[st][k]['dQseg']) for k in SOURCES] for r in Rs]); pers = np.nanmedian(Ms, 1)
        O = np.array([[r[st][k]['O'] for k in SOURCES] for r in Rs]); J = np.array([[r[st][k]['J90'] for k in SOURCES] for r in Rs])
        L = np.array([[lg(r[st][k]['L90'], r['PRE'][k]['L90']) for k in SOURCES] for r in Rs])
        S[st] = dict(per_network_median_dlogC=dict(zip(map(str, SEEDS), np.round(per, 4).tolist())), median=float(np.median(per)),
                     n_pos=int(np.sum(per > 0)), n_neg=int(np.sum(per < 0)), reading=reading(per),
                     check_segment_lmin1mm=dict(median=float(np.median(pers)), n_pos=int(np.sum(pers > 0)), reading=reading(pers)),
                     L90_median_dlog=float(np.nanmedian(np.nanmedian(L, 1))),
                     overlap_per_network=dict(zip(map(str, SEEDS), np.round(np.nanmedian(O, 1), 4).tolist())), overlap_median=float(np.median(np.nanmedian(O, 1))),
                     moved_share_median=float(1 - np.median(np.nanmedian(O, 1))), J90_median=float(np.median(np.nanmedian(J, 1))),
                     secondary={k: dict(dlogC=float(np.median(v := np.array([lg(r['PRE'][k]['dQ'], r[st][k]['dQ']) for r in Rs]))), n_pos=int(np.sum(v > 0)), reading=reading(v),
                                        overlap_median=float(np.median([r[st][k]['O'] for r in Rs]))) for k in ('perm_LR', 'perm_TB')})
    # permutation nulls (POST)
    fC, below, p5 = [], [], []
    realC = np.nanmedian(np.array([[lg(r['PRE'][k]['dQ'], r['POST'][k]['dQ']) for k in SOURCES] for r in Rs]), 1)
    realO = np.nanmedian(np.array([[r['POST'][k]['O'] for k in SOURCES] for r in Rs]), 1)
    for r, c, o in zip(Rs, realC, realO):
        pc = np.array([np.nanmedian([lg(r['PRE'][k]['dQ'], pp[k]['dQ']) for k in SOURCES]) for pp in r['PERM']])
        po = np.array([np.nanmedian([pp[k]['O'] for k in SOURCES]) for pp in r['PERM']])
        fC.append(float(np.mean(np.abs(pc) >= abs(c)))); q5 = float(np.nanpercentile(po, 5)); p5.append(q5); below.append(bool(o < q5))
    S['permutation_null'] = dict(dlogC_fraction_ge_real=dict(zip(map(str, SEEDS), np.round(fC, 3).tolist())), dlogC_median_fraction=float(np.median(fC)),
                                 overlap_p5=dict(zip(map(str, SEEDS), np.round(p5, 4).tolist())), n_networks_overlap_below_p5=int(sum(below)),
                                 rerouting_reading='REROUTED BEYOND RANDOM' if sum(below) >= 11 else 'NOT BEYOND RANDOM')
    S['n_undefined'] = int(sum(np.isnan(r[st][k]['dQ']) for r in Rs for st in ('PRE', 'POST', 'POST_S31') for k in SOURCES))
    S['dQ_PRE_quantiles_10_50_90'] = np.nanpercentile([r['PRE'][k]['dQ'] for r in Rs for k in SOURCES], [10, 50, 90]).round(4).tolist()
    json.dump(S, open(SUM, 'w'), indent=1); print(json.dumps(S, indent=1))
