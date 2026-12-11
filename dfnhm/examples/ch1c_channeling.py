"""CH1c: channeling and rerouting in the flow the cross-hole tests actually moved (pre-registered in the Docs log 11 Dec 2026;
design agreed by Bernard 14:21-14:27, boundary variants i-iii).
Per network (14 INV1 realisations) and source (7), each test is simulated as in INV1: constant-rate injection at the field rate
(pre rate for PRE, post rate for POST/POST_S31/permutations), field duration, INV1 best-fit T and storage, LinearTransient.
Flow per segment l|q| = T |dp| (no 1/l amplification). Per fracture f: F_f = sum over its segments of l|q|, S_f = segment length.
  Primary quantity: time-integrated flow over the test, V_f = int F_f dt (trapezoid on the INV1 time grid).
  Secondary: end-of-test flow F_f(te).
  Region: segments whose two nodes have dp(te) >= 1 % of the source dp(te) in the PRE test (what the pre test reached), fixed for all
  states of that source; check variant: whole connected network.
Metrics (as CH1b): d_Q = (sum V_f)^2 / (sum V_f^2 / S_f) / sum S_f, C = 1/d_Q; L90; overlap O = sum min(w_pre, w_state), w = V_f / sum V;
J90. Tunnel (boundary) share: flow into Dirichlet nodes at te / injection rate.
Boundary variants: iii = INV1 as fitted (drained tunnel nodes within 1.5 m of the in-plane tunnel traces), i = drained only where the
S1/S3 fault-core traces come within 5 m of the tunnel traces (in-plane), ii = no tunnel, dp = 0 on all four domain edges.
T and S stay at the INV1 fit (made with iii); i and ii are boundary sensitivities, not refits.
Null: permutations of the stage-2 T multipliers among the 9 elements (storage multipliers kept), 100 for iii, 50 for i and ii.
Readings per variant (as CH1b): concentration CHANNELISED / DE-CHANNELISED / NO CLEAR CHANGE (median +/-0.05, >= 11/14);
rerouting REROUTED BEYOND RANDOM if per-network median O < permutation p5 in >= 11/14. BOUNDARY-ROBUST if i, ii, iii give the same
reading for both concentration and rerouting.
  python ch1c_channeling.py run [seeds] -> out/ch1c/ch1c_r{seed}.json ; python ch1c_channeling.py -> figures_out/ch1c_summary.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
OUT = os.path.join(HERE, 'out', 'ch1c'); SUM = 'figures_out/ch1c_summary.json'
SEEDS = [27, 31, 32, 33, 35, 36, 39, 40, 41, 43, 45, 46, 47, 49]
SOURCES = ['inj1p1', 'inj1p4', 'inj2p4', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3']
IS31, FREG, FAULT_BUF = 4, 0.01, 5.0
NPERM = {'iii': 100, 'i': 50, 'ii': 50}

def seg_dist_to_traces(P, segs):
    d = np.full(len(P), np.inf)
    for a, b in segs:
        ab = b - a; t = np.clip(((P - a) @ ab) / max(ab @ ab, 1e-12), 0, 1); d = np.minimum(d, np.linalg.norm(P - (a + t[:, None] * ab), axis=1))
    return d

def boundary_nodes(fw, variant):
    import sitesec as Z
    net = fw.m.net; S = fw.S
    if variant == 'iii': return np.asarray(S['drained'])
    if variant == 'ii': return np.unique(np.r_[[np.asarray(net.side[k]) for k in ('left', 'right', 'top', 'bottom')]].ravel()) if False else np.unique(np.concatenate([np.asarray(net.side[k]) for k in ('left', 'right', 'top', 'bottom')]))
    segs = [s + Z.SHIFT for s in Z.TUN]; core = np.asarray(S['core'], bool)
    cn = np.unique(np.r_[net.seg_i[core], net.seg_j[core]]); d = seg_dist_to_traces(net.nodes[cn], [(sg[0], sg[1]) for sg in segs])
    return cn[d <= FAULT_BUF]

def run(seed):
    import inv1_core as I
    from adjoint_loc_v1 import load_state
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'ch1c_r{seed}.json')
    if os.path.exists(fn): return json.load(open(fn))
    fw = I.Forward(seed); net = fw.m.net; x1, x2 = load_state(seed); NE = I.NE; mu = fw.m.fluid.mu
    l = net.seg_len; fid = net.seg_fid; nf = int(fid.max()) + 1
    R = dict(seed=seed)
    for var in ('iii', 'i', 'ii'):
        bn = boundary_nodes(fw, var); R[f'{var}_n_boundary_nodes'] = int(len(bn))
        if len(bn) == 0: R[var] = None; continue
        net._drained = bn  # outer_nodes property of the site network class returns _drained
        assert set(np.asarray(net.outer_nodes).tolist()) == set(bn.tolist())
        bset = np.zeros(len(net.nodes), bool); bset[bn] = True
        def tests(mT, post):
            b, s = fw.properties(mT, x1[NE:2 * NE], x1[2 * NE]); T = b ** 3 / (12 * mu); sol = fw.LT(fw.m, b=b, s=s); out = {}
            for src in SOURCES:
                q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
                t = np.asarray(fw.grid(1.0, dur, 12)); _, rec = sol.run(t, q={net.wells[src]: Q}, record=list(sol.free))
                P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
                G = T[None, :] * np.abs(P[:, net.seg_i] - P[:, net.seg_j])          # l|q| per segment and time
                Vint = np.trapezoid(G, t, axis=0); Fend = G[-1]
                pe = P[-1]; ps = pe[net.wells[src]]
                fl = T * (pe[net.seg_i] - pe[net.seg_j]) / l                          # signed flow i->j at te, boundary share
                into = np.sum(np.where(bset[net.seg_j] & ~bset[net.seg_i], fl, 0)) - np.sum(np.where(bset[net.seg_i] & ~bset[net.seg_j], fl, 0))
                out[src] = dict(V=Vint, F=Fend, pe=pe, ps=ps, bshare=float(into / Q))
            return out
        pre_mT = x1[:NE]; s31 = pre_mT.copy(); s31[IS31] += x2[IS31]
        PRE = tests(pre_mT, False)
        reg = {src: (PRE[src]['pe'][net.seg_i] >= FREG * PRE[src]['ps']) & (PRE[src]['pe'][net.seg_j] >= FREG * PRE[src]['ps']) for src in SOURCES}
        allc = np.ones(len(l), bool)
        def met(x, mask):
            S = np.bincount(fid[mask], l[mask], nf); V = np.bincount(fid[mask], x[mask], nf); k = S > 0; S, V = S[k], V[k]; ids = np.flatnonzero(k)
            if V.sum() <= 0: return dict(dQ=np.nan, L90=np.nan), None
            dQ = V.sum() ** 2 / np.sum(V ** 2 / S) / S.sum(); o = np.argsort(-(V / S)); cum = np.cumsum(V[o]) / V.sum(); n90 = np.searchsorted(cum, 0.9) + 1
            w = np.zeros(nf); w[ids] = V / V.sum(); bb = np.zeros(nf, bool); bb[ids[o[:n90]]] = True
            return dict(dQ=float(dQ), L90=float(S[o][:n90].sum() / S.sum())), (w, bb)
        def cmp(A, B):
            if A is None or B is None: return np.nan, np.nan
            return float(np.minimum(A[0], B[0]).sum()), float((A[1] & B[1]).sum() / max((A[1] | B[1]).sum(), 1))
        def summarise(ST, ref=None):
            r = {}
            for src in SOURCES:
                e = {}
                for qn in ('V', 'F'):
                    for rn, mask in (('reg', reg[src]), ('all', allc)):
                        m, w = met(ST[src][qn], mask); e[f'{qn}_{rn}'] = m
                        if ref is not None:
                            O, J = cmp(ref[src][f'{qn}_{rn}_w'], w); e[f'{qn}_{rn}'].update(O=O, J90=J)
                        else: e[f'{qn}_{rn}_w'] = w
                e['bshare'] = ST[src]['bshare']; e['region_segments'] = int(reg[src].sum()); r[src] = e
            return r
        Pm = summarise(PRE)
        res = {'PRE': {s: {k: v for k, v in e.items() if not k.endswith('_w')} for s, e in Pm.items()}}
        res['POST'] = summarise(tests(pre_mT + x2[:NE], True), Pm); res['POST_S31'] = summarise(tests(s31, True), Pm)
        rng = np.random.default_rng(seed); perm = []
        for _ in range(NPERM[var]):
            pr = summarise(tests(pre_mT + rng.permutation(x2[:NE]), True), Pm)
            perm.append({s: dict(dQ=e['V_reg']['dQ'], O=e['V_reg']['O']) for s, e in pr.items()})
        res['PERM'] = perm; R[var] = res
    json.dump(R, open(fn + '.part', 'w')); os.replace(fn + '.part', fn); print('written', fn, flush=True); return R

def lg(a, b): return float(np.log10(a / b)) if (a == a and b == b and a > 0 and b > 0) else np.nan
def reading(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]; med = float(np.median(v)); npos = int(np.sum(v > 0)); nneg = int(np.sum(v < 0))
    if med > 0.05 and npos >= 11: return 'CHANNELISED'
    if med < -0.05 and nneg >= 11: return 'DE-CHANNELISED'
    return 'NO CLEAR CHANGE'

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'run':
        from multiprocessing import Pool
        with Pool(2) as p: p.map(run, [int(s) for s in sys.argv[2:]] or SEEDS)
        sys.exit()
    assert not os.path.exists(SUM)
    Rs = [run(s) for s in SEEDS]; S = {}
    for var in ('iii', 'i', 'ii'):
        rr = [r for r in Rs if r.get(var)]; seeds = [r['seed'] for r in rr]; V = {}
        if not rr: S[var] = None; continue
        for st in ('POST', 'POST_S31'):
            out = {}
            for key in ('V_reg', 'V_all', 'F_reg', 'F_all'):
                M = np.array([[lg(r[var]['PRE'][k][key]['dQ'], r[var][st][k][key]['dQ']) for k in SOURCES] for r in rr]); per = np.nanmedian(M, 1)
                O = np.nanmedian(np.array([[r[var][st][k][key]['O'] for k in SOURCES] for r in rr]), 1)
                J = np.nanmedian(np.array([[r[var][st][k][key]['J90'] for k in SOURCES] for r in rr]), 1)
                L = np.nanmedian(np.array([[lg(r[var][st][k][key]['L90'], r[var]['PRE'][k][key]['L90']) for k in SOURCES] for r in rr]), 1)
                out[key] = dict(per_network_dlogC=dict(zip(map(str, seeds), np.round(per, 4).tolist())), median=float(np.nanmedian(per)), n_pos=int(np.sum(per > 0)),
                                n_neg=int(np.sum(per < 0)), reading=reading(per), overlap_per_network=dict(zip(map(str, seeds), np.round(O, 4).tolist())),
                                overlap_median=float(np.nanmedian(O)), moved_share_median=float(1 - np.nanmedian(O)), J90_median=float(np.nanmedian(J)), L90_median_dlog=float(np.nanmedian(L)))
            V[st] = out
        below, p5, fC = [], [], []
        for r in rr:
            realC = np.nanmedian([lg(r[var]['PRE'][k]['V_reg']['dQ'], r[var]['POST'][k]['V_reg']['dQ']) for k in SOURCES])
            realO = np.nanmedian([r[var]['POST'][k]['V_reg']['O'] for k in SOURCES])
            pc = np.array([np.nanmedian([lg(r[var]['PRE'][k]['V_reg']['dQ'], pp[k]['dQ']) for k in SOURCES]) for pp in r[var]['PERM']])
            po = np.array([np.nanmedian([pp[k]['O'] for k in SOURCES]) for pp in r[var]['PERM']])
            q5 = float(np.nanpercentile(po, 5)); p5.append(q5); below.append(bool(realO < q5)); fC.append(float(np.mean(np.abs(pc) >= abs(realC))))
        V['permutation_null'] = dict(overlap_p5=dict(zip(map(str, seeds), np.round(p5, 4).tolist())), n_below_p5=int(sum(below)), n_networks=len(rr),
                                     rerouting_reading='REROUTED BEYOND RANDOM' if sum(below) >= 11 else 'NOT BEYOND RANDOM',
                                     dlogC_median_fraction_ge_real=float(np.median(fC)))
        V['boundary_share_PRE_median_by_source'] = {k: float(np.median([r[var]['PRE'][k]['bshare'] for r in rr])) for k in SOURCES}
        V['n_boundary_nodes_median'] = float(np.median([r[f'{var}_n_boundary_nodes'] for r in rr]))
        V['dQ_PRE_V_reg_q10_50_90'] = np.nanpercentile([r[var]['PRE'][k]['V_reg']['dQ'] for r in rr for k in SOURCES], [10, 50, 90]).round(4).tolist()
        S[var] = V
    rd = [(S[v]['POST']['V_reg']['reading'], S[v]['permutation_null']['rerouting_reading']) for v in ('iii', 'i', 'ii') if S.get(v)]
    S['boundary_robust'] = len(rd) == 3 and len(set(rd)) == 1
    json.dump(S, open(SUM, 'w'), indent=1); print(json.dumps({v: (S[v]['POST']['V_reg'] | {'null': S[v]['permutation_null']}) if S.get(v) else None for v in ('iii', 'i', 'ii')} | {'boundary_robust': S['boundary_robust']}, indent=1, default=str))
