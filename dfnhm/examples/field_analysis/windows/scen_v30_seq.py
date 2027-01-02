"""scen_v30_seq (2 Jan 2027; v16u10 rebuild, audit_c1_v1 fixes B1, item 5, item 6) = scen_v29_seq with these changes only:
  1. calibration from --cal-file (required) instead of the hardcoded out/p2n/v16u8_L160_noflow/2a_choice.json (C0);
  2. --ref-states (required): the final states built by scen_v30 at the same calibration (e.g. out/robust_cal_v1/s+3.5_H20_L1). The run
     stops unless pre equals its b_pre/s_pre and the state after the last stimulation equals its b_GK9o2m/s_GK9o2m BITWISE (run on the
     machine that built the reference); stored as qc.ref_states_equal;
  3. transient mass-balance QC on EVERY source (was 4 sources), gated;
  4. provenance record (rebuild_io_v2: calibration, input hashes, git commit, environment, library versions) stored as key `provenance`;
  5. default output out/scen_gk9_v30_seq/s<SHIFT>_H<H>_L<LINE>/<model>; outputs refused if they exist (as before).
usage (from dfnhm/examples/field_analysis/windows):
  K9_BUDGET=5 LINK_FILE=$PWD/../../out/link_inj2p4_v1.json python3 -I -B scen_v30_seq.py v16u8 --cal-file ../../out/p2n_pp_v16u9_s2/2a_choice.json \
      --ref-states ../../out/robust_cal_v1/s+3.5_H20_L1 --seeds 27,59,87,194,199,202,218,231,247 --np 4
--- scen_v29_seq docstring follows ---
scen_v29_seq (30 Dec 2026, DESCRIPTIVE; plan "Flow paths, critical paths, seismicity and step-by-step states on the v16u9 reference",
approved 13:10): step-by-step kinematic reconstruction of the v16u9 reference state GK9o2m. Everything up to the GK9o2m matching is scen_v29
unchanged; then the states after each stimulation in field order (Z.ORDER) are built from the GK9o2m increments of the stimulations
applied so far: max(bridges of those stimulations (K9o2 rule, per-stimulation bridge masks), amp[h] x shape[h] of those stimulations),
with the final GK9o2m amplitudes (not re-matched per step). Check: the state after the last stimulation equals GK9o2m exactly (stored
as qc.final_equals_GK9o2m; the run stops if not). States run: pre and after_<HS> for each step (transient features and QC as scen_v29).
Also stored per step: interval gains, opened length, the bridges added at that step (segment mask in the npz).
usage (from dfnhm/examples/field_analysis/windows): K9_BUDGET=5 LINK_FILE=../../out/link_inj2p4_v1.json python3 -I -B scen_v29_seq.py v16u8 --seeds 27,218,199 --np 2
--- scen_v29 docstring ---
scen_v29 (30 Dec 2026; v16u9 descriptive first look, Bernard 08:49) = scen_v28 with ONE change: the network is built with sitesec_v17
and LINK_FILE (required), i.e. v16u8 plus the fixed S3.1-S3.2 linking fracture of inj2p4. Calibration, states, conditioning, QC and
features exactly as scen_v28. Default output out/scen_gk9_v29_link. The LINK_FILE hash is stored in each record's qc.
--- scen_v28 docstring follows ---
scen_v28 (29 Dec 2026, gk9c_prereg.md): G and GK9o states rebuilt after the two code audits (audit/code_audit_20261228, C1, M1;
audit/code_audit2_20261229, MA2, MA3, MA4). New script; scen_v26/v27 stay frozen. Only the states below are built (none of K1-K8).

Network set-up (sitesec_v16 with IV_T0=refit_v2, otherwise v16u8 as before): the six stimulated intervals are conditioned on the
same-method pulse refits (out/gains_prepost_v2.csv, rule, measured compliance), the other intervals on the JGR values (MA3).
States (all relative to pre'):
  pre'    generator-sealed fractures closed (T = 1e-15, as v14+), then the interval conditioning renormalised over the OPEN crossing
          fractures, each conditioning-zone cell of an open fracture getting T0 x 10^shift / n_open (MA2). If every crossing fracture
          of an interval is sealed, its zone cells are left open at their G1 value (reported).
  G2      local opening, shape = K1 patch (R_NEAR 1.5 m on the host structure) + every interval sub-cell (scen_v9 shape); one amplitude
          per stimulation, combined by the maximum, matched by bisection so that each stimulated interval's gain equals its target
          within GTOL; gain = log10 of the parallel-sum interval transmissivity (sum over crossing fractures of the median T of their
          interval cells, sitesec_v15.interval_T definition) in the state over pre' (C1).
  K9o2    K9o bridges (widest path from the stimulated interval to another borehole's interval under full reactivation; sealed length
          0 < sL <= K9_BUDGET) with the tie-robust rule (M1): segment log T rounded to 9 decimals before the widest-path trees, a bridge
          needs a gain > 1e-9, choice by the smallest key (-gain, sealed length rounded to 1e-9, well name).
  GK9o2m  (PRIMARY) bridges K9o2 in place, then the local amplitudes re-matched so that each interval's FINAL gain equals its target
          within GTOL (combination by the maximum of the increments). Where the bridges alone already exceed a target the amplitude is
          0 and the case is flagged 'bridge_exceeds_target'.
  GK9o2   maximum of the G2 and K9o2 increments (the old GK9o definition), for continuity.
Openings are added to the hydraulic aperture (exact through Barton-Bandis, b -> b0 -> b). Storage (MA4): every state's sub-cell storage =
G1 storage + the change of Barton-Bandis compliance and of fluid volume evaluated on FIELD-EQUIVALENT apertures (model aperture /
10^(shift/3)); the pre-stimulation (G1) storage stays as calibrated.
QC (standing rule): every state's transient solves store dfnhm.qc.transient_qc for sources inj1p1, inj1p4, inj2p4, prp1p2 and are gated;
the run stores dfnhm.qc.settings(), the literal time grid (t_min 1 s, 12 steps per decade, t_max = t*), SITE_DX, L_MIN, scheme, the
conditioning check of pre' and the matching convergence. Existing outputs are refused (json and npz).
Features per pair and state exactly as scen_v26 (windows_lib onset, ON-test onset, Theis logT/logS, Barker n in the field windows).
usage (from dfnhm/examples/field_analysis/windows):
  K9_BUDGET=5 python3 -I -B scen_v28.py v16u8 --seeds 27,59 --np 1 [--out DIR] [--states-only] [--gains rule|fixed]
  --states-only builds the states and writes the checks and apertures (no transient run): development check before the tag."""
import os, sys, json, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
A = argparse.ArgumentParser(); A.add_argument('model', choices=['v16u8']); A.add_argument('--np', type=int, default=1)
A.add_argument('--seeds', default=''); A.add_argument('--out', default=''); A.add_argument('--states-only', action='store_true')
A.add_argument('--gains', default='rule', choices=['rule', 'fixed']); A.add_argument('--cal-file', required=True); A.add_argument('--ref-states', required=True); a = A.parse_args()
if 'K9_BUDGET' not in os.environ: sys.exit('K9_BUDGET must be set explicitly (audit m9)')
K9_BUDGET = float(os.environ['K9_BUDGET']); GTOL = 0.01; QC_SOURCES = ('inj1p1', 'inj1p4', 'inj2p4', 'prp1p2')
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, '..', '..')); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
_CF = os.path.abspath(a.cal_file); _c = json.load(open(_CF, encoding='utf-8'))
CAL = dict(M14_SHIFT=float(_c['M14_SHIFT']), H=float(_c['H']), LINE=int(_c['LINE']), source=_CF); CALTAG = f"s{CAL['M14_SHIFT']:+.1f}_H{CAL['H']:g}_L{CAL['LINE']}"
REF = os.path.join(os.path.abspath(a.ref_states), a.model); assert os.path.isdir(REF), REF
OUT = os.path.join(a.out or os.path.join(EX, 'out', 'scen_gk9_v30_seq' + ('_dev' if a.states_only else ''), CALTAG), a.model); os.makedirs(OUT, exist_ok=True)
GP = pd.read_csv(os.path.join(EX, 'out', 'gains_prepost_v2.csv'))
GP = GP[(GP.selection == 'rule') & (GP.compliance == ('measured' if a.gains == 'rule' else 'fixed'))].set_index('interval')
TGT = {k: float(GP.loc[k, 'G']) for k in ['inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1']}
DB_FIELD = 46e-6
STATES = ('G2', 'K9o2', 'GK9o2m', 'GK9o2')
ON_K, ON_HOLD, ON_SMOOTH, ON_BASE = 3.0, 60, 60, 10
def _rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def on_onset(t, x, Q, theta, tstar):   # copied from field_analysis/onset/onset.py (onset), unchanged (as scen_v26)
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = _rmed(x, ON_SMOOTH)
    p = (s - np.median(s[t <= ON_BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < ON_HOLD: return np.nan
    c = np.convolve(above, np.ones(ON_HOLD, int), "valid"); j = np.where(c == ON_HOLD)[0]
    return float(t[j[0]]) if len(j) else np.inf

def widest_tree(net, logT, src):
    """maximum-bottleneck tree from node src (ties: fewest segments), as scen_v26; logT must already be rounded (M1)."""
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

def job(sd):
    fn = os.path.join(OUT, f'r{sd}.json'); fz = os.path.join(OUT, f'seg_{sd}.npz')
    assert not os.path.exists(fn) and not os.path.exists(fz), f'outputs for {sd} exist: never overwritten'
    os.environ['P2N_BC'] = 'noflow'; os.environ['OVR_SITESEC'] = 'sitesec_v17'; os.environ['IV_T0'] = 'refit_v2'
    import p2n_core as C
    I = C.setup_env(a.model, CAL, 160); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Z = fw.Z; S = fw.S; G = S['sub']; mech = fw.m.mech; fl = fw.m.fluid
    assert Z.__name__ == 'sitesec_v17' and os.environ.get('LINK_FILE') and all(S['T0_SOURCE'][k] == 'refit_v2' for k in TGT), (Z.__name__, S['T0_SOURCE'])
    from dfnhm.mechanics import barton_bandis, bb_invert
    from dfnhm.qc import transient_qc, settings, gate
    from dfnhm.flow import L_MIN
    P = C.P; WP = pd.read_csv(os.path.join(EX, 'out', 'windows', 'pairs.csv')).set_index(['source', 'obs'])
    sig_post = {(r.source, r.obs): float(r.post_sigma) for r in P.itertuples()}
    THETA = {(r.source, r.obs): ON_K * max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost) for r in P.itertuples()}
    TSTAR = {(r.source, r.obs): float(r.tstar) for r in P.itertuples()}
    q_post = {s: float(x.Qpost.iloc[0]) for s, x in P.groupby('source')}
    SH = float(CAL['M14_SHIFT']); FAC = 10.0 ** (SH / 3); inc_m = DB_FIELD * FAC; nb = ~np.asarray(G['bh'], bool); sn = np.asarray(G['sn'])
    Lsub = np.asarray(G['l']); sid = np.asarray(G['sid']); nseg = len(net.seg_len); ls = np.asarray(net.seg_len)
    HS = {h: Z.INJ[h] for h in Z.ORDER}; assert set(HS.values()) == set(TGT), HS
    # ---- K1 patch shape per stimulation (scen_v26 mk1)
    r0, l0 = Z.R_NEAR, Z.LAM
    try:
        Z.R_NEAR, Z.LAM = 1.5, 0.0; mk1 = {h: Z._v8_inc(S, h, 1.0, 'real') > 0 for h in Z.ORDER}
    finally:
        Z.R_NEAR, Z.LAM = r0, l0
    # ---- pre': sealed sub-cells closed to T = 1e-15, then conditioning renormalised over the open fractures (MA2)
    sealed_fr = np.asarray(net.fr.sealed, bool); seal_sub = sealed_fr[np.asarray(G['fid'])] & nb
    b0_orig = np.array(fw.b0, float, copy=True); st0_orig = np.array(fw.st0, float, copy=True)
    bs = (12 * fl.mu * 1e-15 / fl.rho_g) ** (1 / 3)
    b0n = b0_orig.copy(); b0n[seal_sub] = bs
    cond = {}
    for k, zone in S['ivzone'].items():
        if k not in S['T0_IV'] or not zone: continue
        fo = [f for f in zone if not sealed_fr[f]]; T0s = S['T0_IV'][k] * 10 ** SH
        if fo:
            bt = (12 * fl.mu * (T0s / len(fo)) / fl.rho_g) ** (1 / 3)
            for f in fo: b0n[zone[f]] = bt
            cond[k] = dict(n_frac=len(zone), n_open=len(fo), all_sealed=False)
        else:
            for f in zone: b0n[zone[f]] = b0_orig[zone[f]]
            cond[k] = dict(n_frac=len(zone), n_open=0, all_sealed=True)
    def Tcell(b): return fl.rho_g * b ** 3 / (12 * fl.mu)
    def ivT(bc, keys=None):
        T = Tcell(bc); return {k: float(np.sum([np.median(T[c]) for c in cf.values() if len(c)])) for k, cf in S['ivcell'].items() if cf and (keys is None or k in keys)}
    ivpre = ivT(b0n)
    for k in cond:
        if k in ivpre: cond[k].update(logT_target=float(np.log10(S['T0_IV'][k] * 10 ** SH)), logT_pre_prime=float(np.log10(ivpre[k])),
                                       dev=float(np.log10(ivpre[k]) - np.log10(S['T0_IV'][k] * 10 ** SH)))
    # ---- storage rule (MA4): G1 storage + field-equivalent change of compliance and fluid volume
    def comp_f(b_model):
        bf = b_model / FAC; return barton_bandis(bb_invert(bf, sn, mech), sn, mech)[1]
    comp0 = comp_f(b0_orig)
    def cell_state(inc):
        b = np.where(nb, b0n + inc, b0n)
        st = np.where(nb, st0_orig + (comp_f(b) - comp0) + (b - b0_orig) / FAC * fl.c_w, st0_orig)
        return b, st
    def seg_props(b, st):
        bseg = (np.bincount(sid, Lsub * b ** -3.0, nseg) / ls) ** (-1 / 3); sseg = np.bincount(sid, Lsub * st, nseg) / ls + S['s_m']
        return bseg, sseg
    CELLS = {h: np.concatenate([np.asarray(v, int) for v in S['ivcell'][HS[h]].values()]) for h in Z.ORDER}
    ivm = {h: np.isin(np.arange(len(sid)), CELLS[h]) & nb for h in Z.ORDER}
    IVK = set(HS.values())
    def gains(inc):
        b = np.where(nb, b0n + inc, b0n); iv = ivT(b, IVK); return {h: float(np.log10(iv[HS[h]] / ivpre[HS[h]])) for h in Z.ORDER}
    # ---- K9o2 bridges (tie-robust, M1)
    bhseg = np.asarray(S['bh'], bool); sealseg = np.bincount(sid, np.where(seal_sub, Lsub, 0.0), nseg)
    lt_ = lambda bseg: np.where(bhseg, 1e9, np.round(np.log10(fl.rho_g * bseg ** 3 / (12 * fl.mu)), 9))
    INC_K9 = np.where(seal_sub, b0_orig - b0n + inc_m, 0.0)
    LTp = lt_(seg_props(*cell_state(np.zeros(len(sid))))[0]); LTf = lt_(seg_props(*cell_state(INC_K9))[0])
    bore = lambda name: name[:4]; r9 = np.zeros(len(sid), bool); K9INFO = {}; R9H = {}
    for h in Z.ORDER:
        src = int(net.wells[Z.INJ[h]]); bp_, _ = widest_tree(net, LTp, src); bf_, pf_ = widest_tree(net, LTf, src); best = None; bkey = None
        for w in sorted(net.wells):
            nd = net.wells[w]
            if bore(w) == bore(Z.INJ[h]) or not np.isfinite(bf_[nd]): continue
            gain = round(float(bf_[nd] - bp_[nd]), 9) if np.isfinite(bp_[nd]) else float('inf'); path = tree_path(net, pf_, src, int(nd))
            if path is None or gain <= 1e-9: continue
            sL = round(float(sealseg[path].sum()), 9); key = (-gain, sL, w)
            if 0 < sL <= K9_BUDGET and (best is None or key < bkey): best, bkey = (w, gain, sL, path), key
        if best: R9H[h] = np.isin(sid, best[3]) & seal_sub; r9 |= R9H[h]; K9INFO[h] = dict(target=best[0], gain=best[1], sealed_len=best[2])
        else: K9INFO[h] = dict(target=None)
    INC = {'K9o2': np.where(r9, b0_orig - b0n + inc_m, 0.0)}
    # ---- gain matching (G2 without bridges, GK9o2m with bridges in place)
    def matched(base):
        amp = {h: 0.0 for h in Z.ORDER}; shape = {h: np.where(mk1[h] | ivm[h], 1.0, 0.0) for h in Z.ORDER}; flags = {}
        build = lambda am: np.maximum(base, np.max([am[h] * shape[h] for h in Z.ORDER], 0))
        g0 = gains(base); conv = False
        for sweep in range(12):
            for h in Z.ORDER:
                t = TGT[HS[h]]; b_ = dict(amp); b_[h] = 0.0; gnow = gains(build(b_))[h]
                if gnow >= t - GTOL:
                    amp[h] = 0.0
                    flags[h] = ('bridge_exceeds_target' if base.any() and g0[h] > t + GTOL else 'exceeds_without_own_opening') if gnow > t + GTOL else ''
                    continue
                lo, hi = 0.0, 5e-3; b_[h] = hi
                if gains(build(b_))[h] < t: amp[h] = hi; flags[h] = 'amplitude_cap'; continue
                for _ in range(50):
                    b_[h] = 0.5 * (lo + hi)
                    if gains(build(b_))[h] < t: lo = b_[h]
                    else: hi = b_[h]
                amp[h] = 0.5 * (lo + hi); flags[h] = ''
            g = gains(build(amp)); err = {h: g[h] - TGT[HS[h]] for h in Z.ORDER}
            if all(abs(err[h]) <= GTOL or flags[h] in ('bridge_exceeds_target', 'exceeds_without_own_opening', 'amplitude_cap') for h in Z.ORDER): conv = True; break
        return build(amp), dict(amp=amp, sweeps=sweep + 1, converged=conv, gains=g, targets={h: TGT[HS[h]] for h in Z.ORDER},
                                err=err, flags={h: f for h, f in flags.items() if f}, gains_base=g0)
    INC['G2'], GM_G2 = matched(np.zeros(len(sid)))
    INC['GK9o2m'], GM_GKm = matched(INC['K9o2'])
    INC['GK9o2'] = np.maximum(INC['G2'], INC['K9o2'])
    # ---- step-by-step states (seq): increments of the stimulations applied so far, final GK9o2m amplitudes
    SHAPE = {h: np.where(mk1[h] | ivm[h], 1.0, 0.0) for h in Z.ORDER}; SEQ = []; br_prev = np.zeros(len(sid), bool); STEPINFO = {}
    for k, h in enumerate(Z.ORDER):
        done = Z.ORDER[:k + 1]; brk = np.zeros(len(sid), bool)
        for hh in done:
            if hh in R9H: brk |= R9H[hh]
        inc = np.maximum(np.where(brk, b0_orig - b0n + inc_m, 0.0), np.max([GM_GKm['amp'][hh] * SHAPE[hh] for hh in done], 0))
        nm = f'after_{h}'; INC[nm] = inc; SEQ.append(nm)
        STEPINFO[nm] = dict(step=k + 1, hs=h, gains=gains(inc), opened_length=float(Lsub[inc > 0].sum()), bridge_length=float(Lsub[brk].sum()),
                            new_bridge_length=float(Lsub[brk & ~br_prev].sum()), amp=float(GM_GKm['amp'][h]))
        INC[f'newbr_{h}'] = brk & ~br_prev; br_prev = brk
    FINAL_OK = bool(np.array_equal(INC[SEQ[-1]], INC['GK9o2m'])); assert FINAL_OK, 'last step differs from GK9o2m'
    gm = dict(G2=GM_G2, GK9o2m=GM_GKm, K9o2=dict(gains=gains(INC['K9o2'])), GK9o2=dict(gains=gains(INC['GK9o2'])))
    res = dict(model=a.model, seed=sd, cal=CAL, gains_set=a.gains, targets=TGT, gtol=GTOL, k9_budget=K9_BUDGET, inc_model_m=inc_m, fac=FAC,
               conditioning=cond, T0_source=S['T0_SOURCE'], k9=K9INFO, gm=gm, opened_length={k: float(Lsub[v > 0].sum()) for k, v in INC.items()},
               sealed_length=float(Lsub[seal_sub].sum()), k9_length=float(Lsub[r9].sum()),
               qc=dict(link_file=os.environ['LINK_FILE'], link_sha256=__import__('hashlib').sha256(open(os.environ['LINK_FILE'], 'rb').read()).hexdigest(), settings=settings(), SITE_DX=os.environ.get('SITE_DX'), L_MIN=float(L_MIN), scheme=os.environ.get('TIME_SCHEME'),
                       time_grid=dict(t_min=1.0, per_decade=12, t_max='t* per source'), transient={}), states={})
    SEG = {}; STO = {}
    bp, sp = seg_props(*cell_state(np.zeros(len(sid)))); SEG['pre'] = bp; STO['pre'] = sp
    for k in SEQ: SEG[k], STO[k] = seg_props(*cell_state(INC[k]))
    _rr = json.load(open(os.path.join(REF, f'r{sd}.json'), encoding='utf-8'))['cal']
    assert (float(_rr['M14_SHIFT']), float(_rr['H']), int(_rr['LINE'])) == (CAL['M14_SHIFT'], CAL['H'], CAL['LINE']), ('reference built at', _rr)
    _zr = np.load(os.path.join(REF, f'seg_{sd}.npz'), allow_pickle=False)
    REF_EQ = dict(b_pre=bool(np.array_equal(SEG['pre'], _zr['b_pre'])), s_pre=bool(np.array_equal(STO['pre'], _zr['s_pre'])),
                  b_final=bool(np.array_equal(SEG[SEQ[-1]], _zr['b_GK9o2m'])), s_final=bool(np.array_equal(STO[SEQ[-1]], _zr['s_GK9o2m'])))
    res['qc']['ref_states'] = REF; res['qc']['ref_states_equal'] = REF_EQ
    assert all(REF_EQ.values()), f'{sd}: states differ from the reference {REF}: {REF_EQ}'
    import rebuild_io_v2 as RIO
    res['provenance'] = RIO.provenance([_CF, os.path.join(REF, f'r{sd}.json'), os.path.join(REF, f'seg_{sd}.npz'), os.environ['LINK_FILE']],
                                       dict(M14_SHIFT=CAL['M14_SHIFT'], H=CAL['H'], LINE=CAL['LINE']), cal_file=_CF, states=REF, networks=[sd])
    if a.states_only:
        with open(fn, 'x', encoding='utf-8') as h: json.dump(res, h)
        with open(fz, 'xb') as h: np.savez(h, **{f'b_{k}': v for k, v in SEG.items()}, **{f's_{k}': v for k, v in STO.items()})
        print(sd, 'states only', json.dumps({k: {h: round(v, 3) for h, v in gm[k]['gains'].items()} for k in gm}), 'flags', GM_GKm['flags'],
              'cond max|dev|', round(max(abs(c.get('dev', 0)) for c in cond.values()), 6), flush=True); return
    def run(state, bseg, sseg, post):
        sol = fw.LT(fw.m, b=bseg, s=sseg); out = {}; qcs = []
        for src in sorted({p[0] for p in M.pairs}):
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; obs = [o for (s_, o) in M.pairs if s_ == src]
            t = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
            for o in obs: out[(src, o)] = (t, np.asarray(xh['dp_obs'][o]) / 1e3, dur)
            if True:   # scen_v30_seq: every source gated (was QC_SOURCES)
                r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(src=src, n_steps=int(len(t)), t_max=float(t[-1])); qcs.append(r)
        res['qc']['transient'][state] = gate(*qcs)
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
    res['states']['pre'] = run('pre', SEG['pre'], STO['pre'], False)
    res['seq'] = dict(order=list(Z.ORDER), steps=STEPINFO); res['qc']['final_equals_GK9o2m'] = FINAL_OK
    for k in SEQ: res['states'][k] = run(k, SEG[k], STO[k], True)
    with open(fn, 'x', encoding='utf-8') as h: json.dump(res, h)
    pk = sorted({p for p in M.pairs})
    with open(fz, 'xb') as h:
        np.savez(h, seg_i=np.asarray(net.seg_i), seg_j=np.asarray(net.seg_j), bh=bhseg, rho_g=fl.rho_g, mu=fl.mu, pairs=np.array([f'{p[0]}|{p[1]}' for p in pk]),
                 pair_nodes=np.array([[int(net.wells[p[0]]), int(net.wells[p[1]])] for p in pk]), **{f'b_{k}': v for k, v in SEG.items()}, **{f's_{k}': v for k, v in STO.items()},
                 **{f'newbr_{h}': (np.bincount(sid, np.where(INC[f'newbr_{h}'], Lsub, 0.0), nseg) > 0) for h in Z.ORDER})
    print(a.model, sd, 'done', {k: round(v, 1) for k, v in res['opened_length'].items()}, 'max mass err',
          max(q['rel_mass_error'] for v in res['qc']['transient'].values() for q in v), flush=True)

if __name__ == '__main__':
    seeds = [int(v) for v in a.seeds.split(',') if v] or [27, 59, 87, 194, 199, 202, 218, 231, 247]
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    with Pool(max(1, a.np), maxtasksperchild=1) as p: p.map(job, seeds, chunksize=1)   # scen_v30_seq: one process per network, always (audit item 6)
