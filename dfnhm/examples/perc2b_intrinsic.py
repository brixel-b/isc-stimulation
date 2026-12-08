"""PERC2b: amendment to PERC2 after the literature audit (approved by the user 9 Dec 2026 00:28; pre-registered before any run).
Changes vs PERC2 (PERC2 outputs stay frozen; PERC2b supersedes C1/C2 and the direction-averaged G2):
  1. Spanning measured PER DIRECTION (standard: crossing probabilities per direction, 'either', 'both'), not averaged.
  2. Flow channelling by the participation-ratio indicator d_Q (Davy et al.; Maillot et al. 2016; Hyman 2020), 2D form:
       Q_f = 1/2 sum over nodes on fracture f of |net flow leaving f at that node| (exchange with neighbours and boundary),
       d_Q = (sum_f l_f Q_f)^2 / (A sum_f l_f Q_f^2),  A = L^2;  reported as d_Q/P21 (P21 = sum l_f / A, flowing network) =
       fraction of fracture length carrying significant flow. Replaces the ad-hoc B90 (kept only as frozen PERC2 descriptive).
  3. Finite-size check of the dilution threshold: windows W = 40 m (4 disjoint quadrants), 60 m (4 corner windows),
     80 m (full box); fractures clipped to each window, faces = window edges.
METHOD NOTE (stated in the paper): the 'direct dilution test' is OUR construction, not a named DFN method. Each stochastic
  fracture (cores removed) is kept independently with probability f (random thinning, classic site-dilution idea of percolation
  theory applied to the calibrated networks). It lowers density while preserving lengths, orientations and fault-zone clustering,
  so f_c is the threshold of THIS geometry. The literature-standard alternative (regenerate networks at lower density with the
  same generator) is the cross-check if needed. Limits: finite size (lengths up to 40 m in an 80 m box), independent removal,
  one geometry per realisation (between-geometry spread = the 14 realisations).
Definitions: f = 0.20..1.00 step 0.05, 40 draws (seeded). For each direction d in {LR, TB, either, both}: S_d(f); f_c,d = linear
  interpolation at S = 0.5; p/p_c,emp,d = 1/f_c,d. If S_d(1) < 0.5: 'does not span' (p_emp < 1, not estimable). If S_d(0.20) >= 0.5:
  p_emp >= 5 (censored).
Rules (same thresholds as PERC2 G2), applied separately to 'either' and 'both' at W = 80 m:
  median p_emp > 1.25 -> ABOVE; 0.80-1.25 -> NEAR; < 0.80 or 'does not span' in >= 50 % -> BELOW.
  Conductive per direction (replaces PERC2 C1): Delta log T*_d (POST-PRE) > +0.05 in >= 80 % -> RAISED; < -0.05 in >= 80 % -> LOWERED;
  else UNCHANGED; a direction whose T* equals the sealed floor (log T <= -10.45) in >= 50 % of realisations PRE is reported
  'SEALED-CONTROLLED' instead.
  Channelling: Delta(d_Q/P21) (POST-PRE, relative) < -10 % in >= 80 % -> MORE CHANNELLED; > +10 % in >= 80 % -> LESS CHANNELLED;
  else UNCHANGED. Per direction; LR is primary (open network spans LR only, PERC2).
  Finite size: descriptive (median f_c,either and f_c,both per W).
  python perc2b_intrinsic.py -> figures_out/perc2b_summary[_k].json + out/perc2b/perc2b_r{seed}.npz"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from perc2_intrinsic import comps, invasion
FGRID = np.round(np.arange(0.20, 1.0001, 0.05), 2); NDRAW = 40; FLOOR = -10.45


def fc_of(S):
    S = np.asarray(S)
    if S[-1] < 0.5: return np.nan, 'nospan'
    if S[0] >= 0.5: return float(FGRID[0]), 'censored'
    k = np.flatnonzero(S >= 0.5)[0]
    return float(np.interp(0.5, [S[k - 1], S[k]], [FGRID[k - 1], FGRID[k]])), 'ok'


def span4(lab, side):
    s = lambda a, b: np.intersect1d(lab[side[a]], lab[side[b]]).size > 0
    lr, tb = s('left', 'right'), s('bottom', 'top')
    return lr, tb, lr or tb, lr and tb


def dilution(g, stoch_seg, nf, fid, rng):
    n, si, sj = len(g.nodes), np.asarray(g.seg_i), np.asarray(g.seg_j)
    S = np.zeros((len(FGRID), 4))
    for i, f in enumerate(FGRID):
        acc = np.zeros(4)
        for _ in range(NDRAW):
            kf = rng.uniform(size=nf) < f
            acc += span4(comps(n, si, sj, stoch_seg & kf[fid]), g.side)
        S[i] = acc / NDRAW
    return S


def dQ(n, si, sj, ln, fid, T, A, B, m, L):
    lab = comps(n, si, sj, m); sp = np.intersect1d(lab[A], lab[B]); on = m & np.isin(lab[si], sp)
    nodes = np.unique(np.r_[si[on], sj[on]]); idx = -np.ones(n, int); idx[nodes] = np.arange(nodes.size)
    i, j = idx[si[on]], idx[sj[on]]; C = T[on] / np.maximum(ln[on], 1e-3); nn = nodes.size
    K = coo_matrix((np.r_[C, C, -C, -C], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(nn, nn)).tocsr()
    h = np.full(nn, np.nan); a = np.isin(nodes, A); b = np.isin(nodes, B); h[a] = 1.0; h[b] = 0.0; fr_ = ~(a | b)
    h[fr_] = spsolve(K[fr_][:, fr_].tocsc(), -K[fr_][:, ~fr_] @ h[~fr_])
    q = C * (h[i] - h[j]); f_on = fid[on]
    # net flow leaving fracture f at node v: sum over f's segments at v of outward flow
    uf, fi = np.unique(f_on, return_inverse=True)
    key_i = fi * nn + i; key_j = fi * nn + j
    keys = np.r_[key_i, key_j]; vals = np.r_[q, -q]          # q leaves node i along segment -> counts as flow from v=i into the fracture
    uk, inv = np.unique(keys, return_inverse=True); net = np.bincount(inv, weights=vals)
    Qf = 0.5 * np.bincount(uk // nn, weights=np.abs(net), minlength=len(uf))
    lf = np.bincount(fi, weights=ln[on], minlength=len(uf))
    Aa = L * L; d = (np.sum(lf * Qf)) ** 2 / (Aa * np.sum(lf * Qf ** 2))
    P21 = ln[m].sum() / Aa
    return float(d), float(d / P21)


def main():
    import inv1_core as I; I.configure()
    import concept_model as CM, sitesec as Z, adjoint_loc_v1 as J
    from dfnhm.geometry import build_network, Fractures, clip_xy
    CAP = {}; _s, _b, _clip, _bn = CM._seg, CM.build, CM.clip_xy, CM.build_network
    def seg(c, strike, l): CAP['segs'].append(len(np.atleast_1d(l))); return _s(c, strike, l)
    def build(*a, **k):
        cfg = a[0] if a else k.get('cfg', CM.CFG); CAP.clear(); CAP['segs'] = []; CAP['n_extra'] = len(cfg.get('extra_fracs', []))
        return _b(*a, **k)
    def clip(xy, L, *a, **k):
        r = _clip(xy, L, *a, **k); CAP['ntot'] = len(xy); CAP['keep'] = r[1].copy(); return r
    def bn(fr, *a, **k): CAP['fr'] = fr; return _bn(fr, *a, **k)
    CM._seg, CM.build, CM.clip_xy, CM.build_network = seg, build, clip, bn; Z.CM.build = build
    FIG = os.path.join(HERE, 'figures_out'); OUTD = os.path.join(HERE, 'out', 'perc2b'); os.makedirs(OUTD, exist_ok=True)
    used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
    WIN = {40: [(0, 0), (40, 0), (0, 40), (40, 40)], 60: [(0, 0), (20, 0), (0, 20), (20, 20)], 80: [(0, 0)]}
    R = {}
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net
        ntot, nex, keep = CAP['ntot'], CAP['n_extra'], CAP['keep']; ncore = ntot - nex - sum(CAP['segs'])
        pop = np.array(['core'] * ncore + ['stoch'] * sum(CAP['segs']) + ['borehole'] * nex)
        frA = CAP['fr']; popk = pop[keep]; assert len(popk) == len(frA.b0)
        frS = frA.subset(popk != 'borehole'); popS = popk[popk != 'borehole']
        rng = np.random.default_rng(2000 + seed); res = dict(dil={})
        for W, origins in WIN.items():
            out = []
            for (ox, oy) in origins:
                xy, kp = clip_xy(frS.xy, W, origin=(ox, oy)); sub = frS.subset(kp); sub.xy = xy[kp] - np.array([ox, oy, ox, oy]); sub.L = float(W)
                ps = popS[kp]
                g = build_network(sub, wells={}, refine=None, prune=False); fid = np.asarray(g.seg_fid)
                S = dilution(g, ps[fid] == 'stoch', len(ps), fid, rng)
                out.append(S)
            res['dil'][W] = np.array(out)
        # conductive (model network, borehole extras removed)
        kept = np.asarray(net.kept); mfid = np.asarray(net.seg_fid); mm = popk[kept][mfid] != 'borehole'
        msi, msj, mln, mn = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
        x1, x2 = J.load_state(seed); ne = I.NE
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
            Tl = np.where(mm, Tlog, -99.0); T = np.where(mm, 10 ** Tlog, 0.0); r = {}
            for d, (A, B) in (('LR', ('left', 'right')), ('TB', ('bottom', 'top'))):
                r[f'Tstar_{d}'] = invasion(Tl, msi, msj, mn, net.side[A], net.side[B])
                try:
                    r[f'dQ_{d}'], r[f'dQP21_{d}'] = dQ(mn, msi, msj, mln, mfid, T, net.side[A], net.side[B], mm, 80.0)
                except Exception:
                    r[f'dQ_{d}'], r[f'dQP21_{d}'] = np.nan, np.nan
            res[st] = r
        R[seed] = res
        S80 = res['dil'][80][0]; print(seed, 'S80(f=1)', S80[-1], 'fc either/both', fc_of(S80[:, 2])[0], fc_of(S80[:, 3])[0],
                                       'dQ/P21 LR', round(res['pre']['dQP21_LR'], 3), round(res['post']['dQP21_LR'], 3), flush=True)
        np.savez(os.path.join(OUTD, f'perc2b_r{seed}.npz'), **{f'dil{W}': v for W, v in res['dil'].items()})
    # ---------------- summary + rules
    U = used; Sm = dict(used=U, method_note='direct dilution test = our construction (random thinning of the calibrated networks); see docstring')
    G = {}
    for j, d in enumerate(('LR', 'TB', 'either', 'both')):
        G[d] = {}
        for W in (40, 60, 80):
            fcs = [fc_of(R[s]['dil'][W][w][:, j]) for s in U for w in range(len(R[s]['dil'][W]))]
            fv = np.array([x[0] for x in fcs]); fl = [x[1] for x in fcs]
            G[d][W] = dict(median_fc=float(np.nanmedian(fv)) if np.isfinite(fv).any() else np.nan,
                           median_p_emp=float(np.nanmedian(1 / fv)) if np.isfinite(fv).any() else np.nan,
                           frac_nospan=float(np.mean([x == 'nospan' for x in fl])), frac_censored=float(np.mean([x == 'censored' for x in fl])), n=len(fl))
    def verdict(g):
        if g['frac_nospan'] >= 0.5 or not (g['median_p_emp'] >= 0.8): return 'BELOW THRESHOLD'
        return 'ABOVE THRESHOLD' if g['median_p_emp'] > 1.25 else 'NEAR THRESHOLD'
    Sm['G'] = G; Sm['G_rule_80'] = {d: verdict(G[d][80]) for d in ('either', 'both')}
    C = {}
    for d in ('LR', 'TB'):
        t0 = np.array([R[s]['pre'][f'Tstar_{d}'] for s in U], float); t1 = np.array([R[s]['post'][f'Tstar_{d}'] for s in U], float)
        dT = t1 - t0; sealed = np.mean(np.nan_to_num(t0, nan=-99) <= FLOOR) >= 0.5
        v = 'SEALED-CONTROLLED' if sealed else ('RAISED' if np.mean(dT > 0.05) >= 0.8 else ('LOWERED' if np.mean(dT < -0.05) >= 0.8 else 'UNCHANGED'))
        q0 = np.array([R[s]['pre'][f'dQP21_{d}'] for s in U], float); q1 = np.array([R[s]['post'][f'dQP21_{d}'] for s in U], float); rq = q1 / q0 - 1
        vq = 'MORE CHANNELLED' if np.mean(rq < -0.10) >= 0.8 else ('LESS CHANNELLED' if np.mean(rq > 0.10) >= 0.8 else 'UNCHANGED')
        C[d] = dict(median_dlogT=float(np.nanmedian(dT)), frac_up=float(np.mean(dT > 0.05)), frac_down=float(np.mean(dT < -0.05)), Tstar_verdict=v,
                    dQP21_pre=float(np.nanmedian(q0)), dQP21_post=float(np.nanmedian(q1)), median_rel_change=float(np.nanmedian(rq)),
                    frac_more=float(np.mean(rq < -0.10)), frac_less=float(np.mean(rq > 0.10)), channel_verdict=vq)
    Sm['C'] = C
    Sm['per_realisation'] = {str(s): dict(pre=R[s]['pre'], post=R[s]['post']) for s in U}
    st_ = os.path.join(FIG, 'perc2b_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc2b_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in Sm.items() if k not in ('per_realisation', 'used')}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
