"""AUDIT COPY v5 (adds the parallel-sum interval gain of sitesec_v15.interval_T); (adds AUDIT_G: G / GK9o gain diagnostics and Barton-Bandis round-trip error); (28 Dec 2026) of scen_v26.py: adds AUDIT_PERTURB (ULP noise on logT), AUDIT_QUANT (round logT), AUDIT_CANDS (dump all K9o candidates). Use only with DRY=1."""
"""v26 (28 Dec 2026, gk9b_prereg.md): scen_v25 with the G gain targets taken from out/gains_prepost_v1.csv ("all"; same-method
pulse-test refits, measured compliance): inj1p1 1.006, inj1p2 2.578, inj1p3 1.065, inj1p4 0.850, inj1p5 2.415, inj2p1 1.373. Nothing else changed.
Framework v2 step E: kinematic scenarios (scenarios_prereg.md). Per network of a screened ensemble (160 m, closed edge, step-A scaling,
element multipliers 0):
  pre state: as the baseline check; post states after the six stimulations in field order (sitesec.ORDER), openings combined by their
  maximum, boreholes never opened, opening 46 um field-equivalent = 46e-6 x 10^(shift/3) in model apertures:
    K1    patch within 1.5 m of each stimulated interval on its host structure (sitesec._v8_inc, R_NEAR 1.5, LAM 0; Phase 3 variant A)
    K2    sub-cells within EV_DIST (1 m) of each stimulation's located events (sitesec.EV, events projected onto the section)
    K2rot K2 with each event cloud rotated about its injection point by an angle drawn from rng([seed, 99, stimulation index])
    K3    K1 plus the sub-cells of the segments on the widest (maximum-bottleneck log T) path from each stimulated interval to the
          fault-core node it reaches with the highest bottleneck (ties: fewest segments); core and borehole segments are not opened
  Openings are applied through the Barton-Bandis state: new hydraulic aperture b0 + inc -> zero-stress aperture by bb_invert at the
  sub-cell's effective stress -> aperture and compliance by barton_bandis -> storage comp + b c_w (storage coupled to opening).
  Post-stimulation tests at the field post rates (Qpost), same record length t* as pre (Model.fw.src), field post noise sigma.
Per pair and state: onset (windows_lib.process), Theis logT/logS and Barker n in the field window of that state (TW windows; fits
accepted at rms_p <= 0.1 and rms_d <= 0.2).
v2 (24 Dec, descriptive discrimination checks, Bernard 09:02): adds
    K3x   K1 plus the widest path from each stimulated interval to the nearest fault-core trace of the OTHER family (S1 <-> S3)
    K0    null control: post rates and post noise, no opening
    K1u, K2u, K3xu  the same openings with storage NOT coupled (aperture only, storage kept at its pre-stimulation value; old Phase 3 path)
v3 (24 Dec): adds the ON-test onset per pair and state (field_analysis/onset/onset.py definition, copied unchanged: 60 s running
median, baseline = median of the first 10 s, threshold theta = 3 x max(sigma_pre/Q_pre, sigma_post/Q_post), the SAME in both epochs,
onset = first time above theta for >= 60 s within the pair's common duration t* = min(pre, post record length); censored = inf).
Signatures 1, 3, 4 use this onset, as the field values do; v1/v2 used epoch-specific thresholds (FLD3 rule), which is not the
field's onset definition and creates spurious changes when sigma/Q differs between epochs (e.g. INJ1-1, rate 50 -> 200 mL/min).
v4 (24 Dec, descriptive check; Bernard 11:17; defined in the running log before any run): adds
    K5    K1 plus, for each stimulation h, the widest path from the stimulated interval to every other interval in the section within
          R90[h] (2D distance) of it; core and borehole segments not opened (boreholes are conduits in the path search, as K3x)
v5 (24 Dec, descriptive check; Bernard 11:30; closure rule C defined in the running log before any run):
    C     for each stimulation h: fractures with sub-cells within R90[h] (2D) of the stimulated interval, not opened by any stimulation,
          not borehole or core, closed with probability 0.3 per fracture (rng([seed, 77, h index])), T reduced by U[0.30, 0.70] log
          per fracture (field pulse-test evidence), through Barton-Bandis; largest closure over stimulations; opening wins over closure
    Kc = C only; K2c = K2 + C; K5c = K5 + C
v6 (24 Dec, descriptive checks A and B, defined in the running log before running): Kcs = rule C, same fractures and draws, fixed 2.0 log
    T reduction (sealing bound, exploratory); K5cs = K5 + that sealing; per network, segment apertures of every state saved to seg_<seed>.npz
v8 (24 Dec, descriptive; definitions in the running log before running): gain-matched states G (K1 patch shape) and GE (zone shape, lambda 5 m),
    per-stimulation amplitudes by bisection so that each stimulated interval's in-situ model gain equals the pulse-refit (PR) gain
v9 (24 Dec, amendment after the v8 gains, descriptive): in v8 only ~11 of the 45-155 interval sub-cells lay in the patch, so the interval
    aperture (harmonic cubic mean) could not reach the targets (5 of 6 capped at ~0); v9 adds every interval sub-cell (S['ivcell']) to each
    stimulation's shape at weight 1 (G: K1 patch + interval cells; GE: zone shape + interval cells)
v14 (24 Dec, descriptive 'shortcut' test; definitions in the running log before running): pre' = sealed fractures (generator flag) closed to
    log T -15; K6 = sealed sub-cells within R90 of a stimulated interval restored to their G1 aperture; K6o = K6 + field opening on them
v15 (24 Dec, descriptive; Bernard 17:38 budget 5 m): K7o = per stimulation the closest sealed sub-cells (within R90) up to 5 m summed length,
    restored + field opening; relative to pre' (sealed closed) as v14
v16 (24 Dec, descriptive UPPER BOUND; definitions in the running log before running): K8o = per stimulation the sealed sub-cells on the
    shortest geometric path to another borehole's interval that needs 0 < sealed length <= 5 m (shortest such path), restored + field opening
v17 (24 Dec; v17c: a bridge must shorten the route to its target (path shorter than the shortest all-open path), and the bridge with the
    largest shortening is chosen; v17b: borehole segments allowed as conduits in the path search, DRY=1 prints the chosen bridges only; amendment after v16 reactivated nothing: on the purely geometric shortest paths the sealed length was never in (0, 5] m):
    paths searched with cost = length + lambda x sealed length, lambda in {0, 1, 3, 10, 30, 100}; eligible 0 < sealed <= 5 m; shortest total
    length among eligible paths over all lambdas and targets; diagnostics of the lambda = 0 paths saved
v18 (24 Dec, descriptive UPPER BOUND; definitions in the running log before running): K9o = per stimulation the sealed sub-cells on the
    full-reactivation widest path to the other-borehole interval with the largest bottleneck gain, if their length is <= 5 m; restored + opening
v19 (25 Dec, descriptive sensitivity): K9o sealed-length budget per stimulation from K9_BUDGET (default 10 m; v18 = 5 m)
v20 (25 Dec, descriptive ablation): states 'K9o:HS4+HS3' = K9o bridges of the listed stimulations only
v25 (25 Dec, descriptive; gk9_prereg.md): state GK9o = local gain-matched opening G (each stimulated interval's model gain = its pulse-refit
    gain: S1 intervals 0.83-2.10, S3 0.25-0.29 log) combined with the K9o bridges by the maximum of the two increments; requires G in SCEN.
usage (from dfnhm/examples/field_analysis/windows): python3 scen_v26.py <v16u8|mb> --seeds a,b,c --np 2 [--out DIR]
  -> <out>/<model>/r<seed>.json (per-pair features for pre and each scenario, opened length per scenario)"""
import os, sys, json, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
A = argparse.ArgumentParser(); A.add_argument('model', choices=['v16u8', 'mb']); A.add_argument('--np', type=int, default=2)
A.add_argument('--seeds', default=''); A.add_argument('--out', default=''); a = A.parse_args()
WD = '/home/claude/audit_clone_20261228/dfnhm/examples/field_analysis/windows'; EX = os.path.abspath(os.path.join(WD, '..', '..')); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(a.out or os.path.join(EX, 'out', 'scen_v20'), a.model); os.makedirs(OUT, exist_ok=True)
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', f'{a.model}_L160_noflow', '2a_choice.json')))
ENS = json.load(open(os.path.join(EX, 'out', 'edge_check_v1', f'{a.model}_L160_noflow', 'summary.json')))['pass_seeds']
SCEN = [v for v in os.environ.get('SCEN', 'K0,K9o').split(',')]
ON_K, ON_HOLD, ON_SMOOTH, ON_BASE = 3.0, 60, 60, 10
def _rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def on_onset(t, x, Q, theta, tstar):   # copied from field_analysis/onset/onset.py (onset), unchanged
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = _rmed(x, ON_SMOOTH)
    p = (s - np.median(s[t <= ON_BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < ON_HOLD: return np.nan
    c = np.convolve(above, np.ones(ON_HOLD, int), "valid"); j = np.where(c == ON_HOLD)[0]
    return float(t[j[0]]) if len(j) else np.inf
DB_FIELD = 46e-6

def widest_path_to_node(net, logT, src, dst):
    """segment ids of the maximum-bottleneck path from node src to node dst (ties: fewest segments)."""
    import heapq
    n = len(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); adj = [[] for _ in range(n)]
    for k, (i, j) in enumerate(zip(si, sj)): adj[i].append((j, k)); adj[j].append((i, k))
    best = np.full(n, -np.inf); hops = np.full(n, 1 << 30); prev = np.full(n, -1); best[src] = np.inf; hops[src] = 0; pq = [(-np.inf, 0, src)]
    while pq:
        nb, h, u = heapq.heappop(pq); nb = -nb
        if nb < best[u] or (nb == best[u] and h > hops[u]): continue
        for v, k in adj[u]:
            w = min(nb, logT[k])
            if w > best[v] or (w == best[v] and h + 1 < hops[v]): best[v] = w; hops[v] = h + 1; prev[v] = k; heapq.heappush(pq, (-w, h + 1, v))
    if not np.isfinite(best[dst]) or src == dst: return []
    path = []; t = dst
    while t != src:
        k = prev[t]; path.append(int(k)); t = si[k] if sj[k] == t else sj[k]
    return path

def widest_tree(net, logT, src):
    """maximum-bottleneck tree from node src: best bottleneck per node and predecessor segment (ties: fewest segments)."""
    import heapq
    n = len(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); adj = [[] for _ in range(n)]
    for k, (i, j) in enumerate(zip(si, sj)): adj[i].append((j, k)); adj[j].append((i, k))
    best = np.full(n, -np.inf); hops = np.full(n, 1 << 30); prev = np.full(n, -1); best[src] = np.inf; hops[src] = 0; pq = [(-np.inf, 0, src)]
    while pq:
        nb, h, u = heapq.heappop(pq); nb = -nb
        if nb < best[u] or (nb == best[u] and h > hops[u]): continue
        for v, k in adj[u]:
            w = min(nb, logT[k])
            if w > best[v] or (w == best[v] and h + 1 < hops[v]): best[v] = w; hops[v] = h + 1; prev[v] = k; heapq.heappush(pq, (-w, h + 1, v))
    return best, prev
def tree_path(net, prev, src, dst):
    si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); path = []; t = dst
    while t != src:
        k = prev[t]
        if k < 0: return None
        path.append(int(k)); t = si[k] if sj[k] == t else sj[k]
    return path
def widest_to_core(net, logT, src, coremask):   # coremask: target segments
    """maximum-bottleneck path from node src; returns the segment ids of the path to the core node with the highest bottleneck."""
    import heapq
    n = len(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); adj = [[] for _ in range(n)]
    for k, (i, j) in enumerate(zip(si, sj)): adj[i].append((j, k)); adj[j].append((i, k))
    corenode = np.zeros(n, bool); corenode[si[coremask]] = True; corenode[sj[coremask]] = True
    if corenode[src]: return []
    best = np.full(n, -np.inf); hops = np.full(n, 1 << 30); prev = np.full(n, -1); best[src] = np.inf; hops[src] = 0; pq = [(-np.inf, 0, src)]
    while pq:
        nb, h, u = heapq.heappop(pq); nb = -nb
        if nb < best[u] or (nb == best[u] and h > hops[u]): continue
        for v, k in adj[u]:
            w = min(nb, logT[k])
            if w > best[v] or (w == best[v] and h + 1 < hops[v]): best[v] = w; hops[v] = h + 1; prev[v] = k; heapq.heappush(pq, (-w, h + 1, v))
    cand = np.where(corenode & np.isfinite(best))[0]
    if not len(cand): return []
    t = cand[np.lexsort((hops[cand], -best[cand]))[0]]; path = []
    while t != src:
        k = prev[t]; path.append(int(k)); t = si[k] if sj[k] == t else sj[k]
    return path

def job(sd):
    fn = os.path.join(OUT, f'r{sd}.json')
    if os.path.exists(fn): return
    os.environ['P2N_BC'] = 'noflow'
    import p2n_core as C
    I = C.setup_env(a.model, CAL, 160); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Z = fw.Z; S = fw.S; G = S['sub']; mech = fw.m.mech
    from dfnhm.mechanics import barton_bandis, bb_invert
    P = C.P; WP = pd.read_csv(os.path.join(EX, 'out', 'windows', 'pairs.csv')).set_index(['source', 'obs'])
    sig_post = {(r.source, r.obs): float(r.post_sigma) for r in P.itertuples()}
    THETA = {(r.source, r.obs): ON_K * max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost) for r in P.itertuples()}
    TSTAR = {(r.source, r.obs): float(r.tstar) for r in P.itertuples()}
    q_post = {s: float(x.Qpost.iloc[0]) for s, x in P.groupby('source')}
    FAC = 10.0 ** (float(CAL['M14_SHIFT']) / 3); inc_m = DB_FIELD * FAC; nb = ~np.asarray(G['bh'], bool)
    # opening masks per stimulation
    r0, l0 = Z.R_NEAR, Z.LAM
    try:
        Z.R_NEAR, Z.LAM = 1.5, 0.0; mk1 = {h: Z._v8_inc(S, h, 1.0, 'real') > 0 for h in Z.ORDER}
    finally:
        Z.R_NEAR, Z.LAM = r0, l0
    from scipy.spatial import cKDTree
    def ev_mask(h, rot):
        E = Z.EV[h]
        if not len(E): return np.zeros(len(G['sid']), bool)
        if rot:
            th = np.random.default_rng([sd, 99, Z.ORDER.index(h)]).uniform(0, 2 * np.pi); c0 = Z.XY[Z.INJ[h]]
            R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]); E = (E - c0) @ R.T + c0
        dd, _ = cKDTree(E).query(G['mid']); return (dd <= Z.EV_DIST) & nb
    b0seg, _ = fw.properties(np.zeros(9), np.zeros(9), 0.0); logT = np.log10(fw.m.fluid.rho_g * b0seg ** 3 / (12 * fw.m.fluid.mu))
    bhseg = np.asarray(S['bh'], bool); core_sub = np.asarray(G['core'], bool); coreseg = np.bincount(G['sid'], G['l'] * core_sub, len(b0seg)) > 0.5 * np.asarray(net.seg_len)
    logT_w = np.where(bhseg, logT.max() + 5, logT)
    mk3 = {}
    for h in Z.ORDER:
        path = widest_to_core(net, logT_w, int(net.wells[Z.INJ[h]]), coreseg & ~bhseg)
        ps = np.zeros(len(b0seg), bool); ps[path] = True; ps &= ~coreseg & ~bhseg
        mk3[h] = mk1[h] | (ps[G['sid']] & nb)
    segfam = np.array([Z.FNAMES[z][:2] if z >= 0 else '' for z in np.asarray(net.fr.zone)[np.asarray(net.seg_fid)]])
    mk3x = {}
    for h in Z.ORDER:
        other = 'S3' if Z.STRUCT[Z.INJ[h]].startswith('S1') else 'S1'
        path = widest_to_core(net, logT_w, int(net.wells[Z.INJ[h]]), coreseg & ~bhseg & (segfam == other))
        ps = np.zeros(len(b0seg), bool); ps[path] = True; ps &= ~coreseg & ~bhseg
        mk3x[h] = mk1[h] | (ps[G['sid']] & nb)
    mk5 = {}; XYn = np.asarray(net.nodes); W = net.wells
    for h in Z.ORDER:
        s0 = Z.INJ[h]; ps = np.zeros(len(b0seg), bool)
        for k in W:
            if k == s0 or np.hypot(*(XYn[W[k]] - XYn[W[s0]])) > Z.R90[h]: continue
            ps[widest_path_to_node(net, logT_w, int(W[s0]), int(W[k]))] = True
        ps &= ~coreseg & ~bhseg; mk5[h] = mk1[h] | (ps[G['sid']] & nb)
    MK = dict(K5=mk5, K1=mk1, K2={h: ev_mask(h, False) for h in Z.ORDER}, K2rot={h: ev_mask(h, True) for h in Z.ORDER}, K3=mk3, K3x=mk3x)
    seal_sub = np.asarray(net.fr.sealed, bool)[np.asarray(G['fid'])] & nb
    b0_orig = np.array(fw.b0, float, copy=True); bs = (12 * fw.m.fluid.mu * 1e-15 / fw.m.fluid.rho_g) ** (1 / 3)
    bsz = bb_invert(np.full(int(seal_sub.sum()), bs), np.asarray(G['sn'])[seal_sub], mech); bsb, csb = barton_bandis(bsz, np.asarray(G['sn'])[seal_sub], mech)
    b0n = b0_orig.copy(); b0n[seal_sub] = bsb; st0n = np.array(fw.st0, float, copy=True); st0n[seal_sub] = csb + bsb * fw.m.fluid.c_w
    fw.b0, fw.st0 = b0n, st0n
    react = np.zeros(len(G['sid']), bool)
    for h in Z.ORDER: react |= seal_sub & (np.hypot(*(np.asarray(G['mid']) - Z.XY[Z.INJ[h]]).T) <= Z.R90[h])
    BUDGET = float(os.environ.get('K7_BUDGET', '5.0')); r7 = np.zeros(len(G['sid']), bool); Lsub = np.asarray(G['l'])
    for h in Z.ORDER:
        d = np.hypot(*(np.asarray(G['mid']) - Z.XY[Z.INJ[h]]).T); cand = np.where(seal_sub & (d <= Z.R90[h]))[0]; cand = cand[np.argsort(d[cand])]
        n_ = int(np.searchsorted(np.cumsum(Lsub[cand]), BUDGET) + 1); r7[cand[:n_]] = True
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra
    si_, sj_ = np.asarray(net.seg_i), np.asarray(net.seg_j); sl_ = np.asarray(net.seg_len); nn_ = len(net.nodes); okseg = np.ones(len(sl_), bool)   # v17b: borehole segments allowed as conduits (sealed length 0), as bottleneck_location_v10; the interval nodes connect to fractures only through them
    sealseg = np.bincount(G['sid'], np.where(seal_sub, Lsub, 0.0), len(sl_)); emap = {}
    for e in np.where(okseg)[0]:
        key = (min(si_[e], sj_[e]), max(si_[e], sj_[e]))
        if key not in emap or sl_[e] < sl_[emap[key]]: emap[key] = e
    ee = np.array(list(emap.values()))
    eo = ee[sealseg[ee] == 0]; WOPEN = coo_matrix((np.tile(sl_[eo], 2), (np.r_[si_[eo], sj_[eo]], np.r_[sj_[eo], si_[eo]])), shape=(nn_, nn_)).tocsr()
    WG = {lam: coo_matrix((np.tile(sl_[ee] + lam * sealseg[ee], 2), (np.r_[si_[ee], sj_[ee]], np.r_[sj_[ee], si_[ee]])), shape=(nn_, nn_)).tocsr() for lam in (0, 1, 3, 10, 30, 100)}
    bore = lambda name: name[:4]; r8 = np.zeros(len(G['sid']), bool); K8INFO = {}
    for h in Z.ORDER:
        src = int(net.wells[Z.INJ[h]]); best = None; diag0 = []
        dopen = dijkstra(WOPEN, indices=src)
        for lam, Wg in WG.items():
            dist_, pred = dijkstra(Wg, indices=src, return_predecessors=True)
            for w, nd in net.wells.items():
                if bore(w) == bore(Z.INJ[h]) or not np.isfinite(dist_[nd]): continue
                path = []; cur = int(nd)
                while cur != src: p_ = int(pred[cur]); path.append(emap[(min(p_, cur), max(p_, cur))]); cur = p_
                sL = float(sealseg[path].sum()); L = float(sl_[path].sum())
                if lam == 0: diag0.append((w, round(L, 1), round(sL, 1)))
                if 0 < sL <= 5.0 and L < dopen[nd] and (best is None or dopen[nd] - L > best[5]): best = (w, L, sL, path, lam, float(min(dopen[nd], 1e9) - L))
        if best: r8 |= np.isin(G['sid'], best[3]) & seal_sub; K8INFO[h] = dict(target=best[0], path_len=best[1], sealed_len=best[2], lam=best[4], shortening=best[5], diag_lambda0=diag0)
        else: K8INFO[h] = dict(target=None, diag_lambda0=diag0)
    if False: print(sd, json.dumps({h: (v['target'], round(v.get('path_len') or 0, 1), round(v.get('sealed_len') or 0, 1), v.get('lam'), v['diag_lambda0'][:4]) for h, v in K8INFO.items()})); return None
    INC6 = dict(K6=np.where(react, b0_orig - b0n, 0.0)); INC6['K6o'] = np.where(react, b0_orig - b0n + inc_m, 0.0); INC6['K7o'] = np.where(r7, b0_orig - b0n + inc_m, 0.0); INC6['K8o'] = np.where(r8, b0_orig - b0n + inc_m, 0.0)
    SEALINFO = dict(sealed_length=float(np.sum(G['l'][seal_sub])), reactivated_length=float(np.sum(G['l'][react])), k7_length=float(np.sum(Lsub[r7])), k8_length=float(np.sum(Lsub[r8])), k8=K8INFO, n_sealed_fr=int(np.sum(net.fr.sealed)))
    _GP = pd.read_csv(os.path.join(EX, 'out', 'gains_prepost_v1.csv'))   # v26: values of record (28 Dec)
    _GP = _GP[_GP.selection == 'all'].set_index('interval')
    TGT = {k: float(_GP.loc[k, 'G']) for k in ['inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1']}
    HS = {h: Z.INJ[h] for h in Z.ORDER}; assert set(HS.values()) == set(TGT), HS
    CELLS = {h: np.concatenate([np.asarray(v, int) for v in S['ivcell'][HS[h]].values()]) for h in Z.ORDER}
    def ivb(inc):
        bz = bb_invert(np.where(nb, fw.b0 + inc, fw.b0), G['sn'], mech); b = np.where(nb, barton_bandis(bz, G['sn'], mech)[0], fw.b0)
        return {h: float(np.sum(G['l'][c]) / np.sum(G['l'][c] / b[c] ** 3)) ** (1 / 3) for h, c in CELLS.items()}
    IV0 = ivb(np.zeros(len(G['sid'])))
    def gains(inc): iv = ivb(inc); return {h: 3 * np.log10(iv[h] / IV0[h]) for h in Z.ORDER}
    def matched(shapes):
        a = {h: 0.0 for h in Z.ORDER}; build = lambda a: np.max([a[h] * shapes[h] for h in Z.ORDER], 0)
        for sweep in range(6):
            for h in Z.ORDER:
                lo, hi = 0.0, 5e-3; b_ = dict(a); b_[h] = hi
                if gains(build(b_))[h] < TGT[HS[h]]: a[h] = hi; continue
                for _ in range(40):
                    b_[h] = 0.5 * (lo + hi)
                    if gains(build(b_))[h] < TGT[HS[h]]: lo = b_[h]
                    else: hi = b_[h]
                a[h] = hi
            g = gains(build(a))
            if max(abs(g[h] - TGT[HS[h]]) for h in Z.ORDER) <= 0.01: break
        return build(a), {h: float(v) for h, v in a.items()}, sweep + 1
    def zone_shape(h):
        r0, l0 = Z.R_NEAR, Z.LAM
        try:
            Z.R_NEAR, Z.LAM = 1.5, 5.0; return np.where(nb, Z._v8_inc(S, h, 1.0, 'real'), 0.0)
        finally: Z.R_NEAR, Z.LAM = r0, l0
    ivm = {h: np.isin(np.arange(len(G['sid'])), CELLS[h]) & nb for h in Z.ORDER}
    INCG = {}
    if 'G' in SCEN: INCG['G'] = matched({h: np.where(mk1[h] | ivm[h], 1.0, 0.0) for h in Z.ORDER})
    if 'GE' in SCEN: INCG['GE'] = matched({h: np.where(ivm[h], 1.0, zone_shape(h)) for h in Z.ORDER})
    def props(inc, coupled=True, clos=None):
        if clos is not None and coupled:   # closure: aperture x 10^(-clos/3) on closed sub-cells (inc == 0 there), then Barton-Bandis
            b_new = np.where(nb & (inc == 0), fw.b0 * 10.0 ** (-clos / 3), np.where(nb, fw.b0 + inc, fw.b0))
            bz = bb_invert(b_new, G['sn'], mech); b, comp = barton_bandis(bz, G['sn'], mech)
            b = np.where(nb, b, fw.b0); st = np.where(nb, comp + b * fw.m.fluid.c_w, fw.st0); ls = net.seg_len; n = len(ls)
            return (np.bincount(G['sid'], G['l'] * b ** -3.0, n) / ls) ** (-1 / 3), np.bincount(G['sid'], G['l'] * st, n) / ls + S['s_m']
        if not coupled:
            b = np.where(nb, fw.b0 + inc, fw.b0); ls = net.seg_len; n = len(ls)
            return (np.bincount(G['sid'], G['l'] * b ** -3.0, n) / ls) ** (-1 / 3), np.bincount(G['sid'], G['l'] * fw.st0, n) / ls + S['s_m']
        b_new = np.where(nb, fw.b0 + inc, fw.b0); bz = bb_invert(b_new, G['sn'], mech); b, comp = barton_bandis(bz, G['sn'], mech)
        b = np.where(nb, b, fw.b0); st = np.where(nb, comp + b * fw.m.fluid.c_w, fw.st0); ls = net.seg_len; n = len(ls)
        bseg = (np.bincount(G['sid'], G['l'] * b ** -3.0, n) / ls) ** (-1 / 3); sseg = np.bincount(G['sid'], G['l'] * st, n) / ls + S['s_m']
        return bseg, sseg
    def run(bseg, sseg, post):
        sol = fw.LT(fw.m, b=bseg, s=sseg); out = {}
        for src in sorted({p[0] for p in M.pairs}):
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; obs = [o for (s_, o) in M.pairs if s_ == src]
            t = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
            for o in obs: out[(src, o)] = (t, np.asarray(xh['dp_obs'][o]) / 1e3, dur)
        feats = {}
        for p, (t, dp, dur) in out.items():
            q = q_post[p[0]] if post else M.q[p[0]]; sg = sig_post[p] if post else M.sig[p]
            t1 = np.arange(0.0, np.floor(dur) + 1.0); x1 = np.interp(t1, np.r_[0.0, t[t > 0]], np.r_[0.0, dp[t > 0]])
            R = M.WL.process(t1, x1, q, sg, dur); f = dict(resp=bool(np.isfinite(R['ton'])), log_ton=float(np.log10(R['ton'])) if np.isfinite(R['ton']) else None)
            th_on = THETA.get(p, np.nan); f['ton_on'] = on_onset(t1, x1, q, th_on, TSTAR.get(p, dur)) if np.isfinite(th_on) else None
            c = 'post' if post else 'pre'
            if p in WP.index and bool(WP.loc[p].get(f'usable_{c}', False)) and np.isfinite(WP.loc[p][f'ton_{c}']):
                ts, te = float(WP.loc[p][f'ton_{c}']), float(WP.loc[p][f'tend_{c}'])
                th = M.WL.fit(R['tb'], R['pb'], ts, te, M.r[p], False); g = M.WL.fit(R['tb'], R['pb'], ts, te, M.r[p], True)
                if th is not None and th['rms_p'] <= 0.1 and th['rms_d'] <= 0.2:
                    T = M.WL.QM3 / (4 * np.pi * th['C_kPa'] * 1000 / 9810.0); Sx = 4 * T * th['tc'] / M.r[p] ** 2; f.update(logT=float(np.log10(T)), logS=float(np.log10(Sx)))
                if g is not None and g['rms_p'] <= 0.1 and g['rms_d'] <= 0.2: f['n'] = float(g['n'])
            feats[f'{p[0]}>{p[1]}'] = f
        return feats
    res = dict(model=a.model, seed=sd, cal=CAL, inc_model_m=inc_m, states={}, opened_length={}, seal=SEALINFO)
    lt_ = lambda bseg: np.where(bhseg, 1e9, np.log10(fw.m.fluid.rho_g * bseg ** 3 / (12 * fw.m.fluid.mu)))
    LTp = lt_(props(np.zeros(len(G['sid'])))[0]); LTf = lt_(props(np.where(seal_sub, b0_orig - b0n + inc_m, 0.0))[0]); r9 = np.zeros(len(G['sid']), bool); K9INFO = {}; r9h = {}
    _pk = int(os.environ.get('AUDIT_PERTURB', '0')); CANDS = {}
    if _pk:
        _rg = np.random.default_rng(_pk); LTp = np.where(bhseg, LTp, LTp * (1 + _rg.integers(-4, 5, LTp.size) * 2.0**-52)); LTf = np.where(bhseg, LTf, LTf * (1 + _rg.integers(-4, 5, LTf.size) * 2.0**-52))
    _Q = int(os.environ.get('AUDIT_QUANT', '0'))
    if _Q: LTp = np.where(bhseg, LTp, np.round(LTp, _Q)); LTf = np.where(bhseg, LTf, np.round(LTf, _Q))
    for h in Z.ORDER:
        src = int(net.wells[Z.INJ[h]]); bp_, _ = widest_tree(net, LTp, src); bf_, pf_ = widest_tree(net, LTf, src); best = None
        for w, nd in net.wells.items():
            if bore(w) == bore(Z.INJ[h]) or not np.isfinite(bf_[nd]): continue
            gain = float(bf_[nd] - bp_[nd]) if np.isfinite(bp_[nd]) else float('inf'); path = tree_path(net, pf_, src, int(nd))
            if path is None or gain <= 0: continue
            sL = float(sealseg[path].sum()); CANDS.setdefault(h, []).append((w, gain, sL, float(bf_[nd]), float(bp_[nd]), int(path[int(np.argmin(LTf[path]))]) if path else -1, len(path)))
            if 0 < sL <= float(os.environ.get('K9_BUDGET', '10.0')) and (best is None or gain > best[1] or (gain == best[1] and sL < best[2])): best = (w, gain, sL, path)
        if best: r9h[h] = np.isin(G['sid'], best[3]) & seal_sub; r9 |= r9h[h]; K9INFO[h] = dict(target=best[0], gain=best[1], sealed_len=best[2])
        else: K9INFO[h] = dict(target=None)
    INC6['K9o'] = np.where(r9, b0_orig - b0n + inc_m, 0.0)
    for k_ in SCEN:
        if k_.startswith('K9o:'):
            m_ = np.zeros(len(G['sid']), bool)
            for h_ in k_[4:].split('+'): m_ |= r9h.get(h_, np.zeros(len(G['sid']), bool))
            INC6[k_] = np.where(m_, b0_orig - b0n + inc_m, 0.0)
    res['seal'].update(k9_length=float(np.sum(Lsub[r9])), k9=K9INFO)
    if os.environ.get('AUDIT_G'):
        _incG = INCG['G'][0] if 'G' in INCG else np.zeros(len(G['sid'])); _inc9 = INC6['K9o']; _incGK = np.maximum(_incG, _inc9)
        _bz = bb_invert(fw.b0, G['sn'], mech); _brt = barton_bandis(_bz, G['sn'], mech)[0]; _rt = np.abs(_brt - fw.b0) / fw.b0
        _bz2 = bb_invert(fw.b0 + _incGK, G['sn'], mech); _rt2 = np.abs(barton_bandis(_bz2, G['sn'], mech)[0] - (fw.b0 + _incGK)) / (fw.b0 + _incGK)
        _d = dict(bb_roundtrip_max_rel=float(_rt[nb].max()), bb_roundtrip_max_rel_GK9o=float(_rt2[nb].max()), per_h={})
        for h in Z.ORDER:
            c = CELLS[h]; L_ = G['l'][c]; sl_c = seal_sub[c]
            _d['per_h'][h] = dict(interval=HS[h], n_cells=int(len(c)), length=float(L_.sum()), sealed_share=float(L_[sl_c].sum() / L_.sum()), b_min=float(fw.b0[c].min()), b_med=float(np.median(fw.b0[c])),
                                   IV0=float(IV0[h]), amp=INCG['G'][1][h] if 'G' in INCG else None, n_cells_in_K9o=int((_inc9[c] > 0).sum()), len_cells_in_K9o=float(L_[_inc9[c] > 0].sum()),
                                   gain_G=gains(_incG)[h], gain_GK9o=gains(_incGK)[h], gain_K9o_only=gains(_inc9)[h], target=TGT[HS[h]])
        def _par(inc):
            bz_ = bb_invert(np.where(nb, fw.b0 + inc, fw.b0), G['sn'], mech); b_ = np.where(nb, barton_bandis(bz_, G['sn'], mech)[0], fw.b0)
            return {h: float(np.sum([np.median(b_[c] ** 3) for c in S['ivcell'][HS[h]].values() if len(c)])) for h in Z.ORDER}
        _p0, _pG, _pGK = _par(np.zeros(len(G['sid']))), _par(_incG), _par(_incGK)
        for h in Z.ORDER:
            _d['per_h'][h].update(parallel_gain_G=float(np.log10(_pG[h] / _p0[h])), parallel_gain_GK9o=float(np.log10(_pGK[h] / _p0[h])), n_fractures=int(sum(1 for c in S['ivcell'][HS[h]].values() if len(c))),
                                  sealed_fractures=int(sum(1 for c in S['ivcell'][HS[h]].values() if len(c) and seal_sub[c].all())))
        open(os.environ['AUDIT_G'] + f'_{sd}.json', 'x', encoding='utf-8').write(json.dumps(_d, indent=1, default=float))
    if os.environ.get('AUDIT_CANDS'): open(os.environ['AUDIT_CANDS'] + f'_{sd}.json', 'x', encoding='utf-8').write(json.dumps(dict(k9=K9INFO, cands=CANDS)))
    if os.environ.get('DRY') == '1': print(sd, json.dumps({h: (v['target'], round(v.get('gain', 0), 2), round(v.get('sealed_len', 0), 1)) for h, v in K9INFO.items()})); return None
    bp, sp = props(np.zeros(len(G['sid']))); res['states']['pre'] = run(bp, sp, False); SEG = {'pre': bp}
    for k in SCEN:
        inc = np.zeros(len(G['sid']))
        kk = {'Kc': 'K0', 'K2c': 'K2', 'K5c': 'K5', 'Kcs': 'K0', 'K5cs': 'K5'}.get(k, k[:-1] if k.endswith('u') else k)
        if k == 'GK9o': inc = np.maximum(INCG['G'][0], INC6['K9o']); res.setdefault('gm', {})[k] = dict(gains=gains(inc), targets={h: TGT[HS[h]] for h in Z.ORDER})
        elif k in INC6: inc = INC6[k]
        elif k in INCG: inc = INCG[k][0]; res.setdefault('gm', {})[k] = dict(amp=INCG[k][1], sweeps=INCG[k][2], gains=gains(inc), targets={h: TGT[HS[h]] for h in Z.ORDER})
        elif kk != 'K0':   # K0: null control, post rates and post noise with no opening
            for h in Z.ORDER: inc = np.maximum(inc, np.where(MK[kk][h], inc_m, 0.0))
        clos = None
        if k in ('Kc', 'K2c', 'K5c', 'Kcs', 'K5cs'):
            opened_any = (inc > 0) | np.any([mk1[h] for h in Z.ORDER], axis=0); clos = np.zeros(len(G['sid'])); fidc = np.asarray(G['fid']); nf = int(fidc.max()) + 1
            for h in Z.ORDER:
                d = np.hypot(*(np.asarray(G['mid']) - Z.XY[Z.INJ[h]]).T); cand = (d <= Z.R90[h]) & nb & ~core_sub & ~opened_any
                rng = np.random.default_rng([sd, 77, Z.ORDER.index(h)]); pick = rng.uniform(size=nf) < 0.3; mag = rng.uniform(0.30, 0.70, size=nf)
                if k in ('Kcs', 'K5cs'): mag = np.full(nf, 2.0)
                clos = np.maximum(clos, np.where(cand & pick[fidc], mag[fidc], 0.0))
            res.setdefault('closed_length', {})[k] = float(np.sum(G['l'][clos > 0]))
        res['opened_length'][k] = float(np.sum(G['l'][inc > 0])); bk, sk = props(inc, coupled=not k.endswith('u'), clos=clos); res['states'][k] = run(bk, sk, True); SEG[k] = bk
    res['check_pre_matches_baseline_props'] = float(np.max(np.abs(np.log10(bp) - np.log10(b0seg))))
    with open(fn, 'x') as h: json.dump(res, h)
    pk = sorted({p for p in M.pairs}); np.savez(os.path.join(OUT, f'seg_{sd}.npz'), seg_i=np.asarray(net.seg_i), seg_j=np.asarray(net.seg_j), bh=bhseg,
             rho_g=fw.m.fluid.rho_g, mu=fw.m.fluid.mu, pairs=np.array([f'{p[0]}|{p[1]}' for p in pk]), pair_nodes=np.array([[int(net.wells[p[0]]), int(net.wells[p[1]])] for p in pk]), **{f'b_{k}': v for k, v in SEG.items()})
    print(a.model, sd, 'done', {k: round(v, 1) for k, v in res['opened_length'].items()}, 'closed', {k: round(v, 1) for k, v in res.get('closed_length', {}).items()}, 'pre-props check', round(res['check_pre_matches_baseline_props'], 6), flush=True)

if __name__ == '__main__':
    seeds = [int(v) for v in a.seeds.split(',') if v] or ENS
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    with Pool(a.np, maxtasksperchild=1) as p: p.map(job, seeds, chunksize=1)
