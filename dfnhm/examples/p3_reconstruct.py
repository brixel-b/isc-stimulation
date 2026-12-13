"""Phase 3: kinematic reconstruction of the stimulation sequence (pre-registration p3_prereg.md, tag p3-prereg-20261213).
Parts (resumable; one file per unit of work; never overwrites):
  steps  : 10 best fits x variants A, B: P2M state_metrics after each stimulation (cumulative events for M3)
  loo    : 50 states (10 best + 40 RML) x variants A, B: primary metric C for the full sequence and for each leave-one-out
  field  : 10 best fits x variants A, B, A+C4, replay-A: post-stimulation test design on the final state vs field
  summary: verdicts (attribution rule, field test, predictions P1-P4) -> figures_out/p3_summary.json
usage: python p3_reconstruct.py steps|loo|field|summary"""
import os, sys, json, glob, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import p2m_metrics as PM
OUT = os.path.join(HERE, 'out', 'p3'); SUM = os.path.join(HERE, 'figures_out', 'p3_summary.json')
P2 = os.path.join(HERE, 'out', 'p2_baseline')
DB = 46e-6                                                          # H-dB, fixed by the pre-registration
AREA = dict(HS2=68.5, HS4=210.8, HS5=284.7, HS3=97.9, HS8=112.8, HS1=137.4)   # Villiger (2020) Table 3.1, activated area [m2]
RB = {h: float(np.sqrt(a / np.pi)) for h, a in AREA.items()}
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
C4_BMAX = 1e-4; C4_DIST = 0.5
ART = {17024, 17253, 17497, 18649}                                  # FBS2 artefact events (eno), excluded from the C4 trace


def save(fn, d):
    with open(fn, 'x') as f: json.dump(d, f, indent=1, default=float)


def members(with_rml):
    adm = json.load(open(os.path.join(P2, 'select.json')))['admissible']; out = []
    for sd in adm:
        best = min([json.load(open(f)) for f in glob.glob(os.path.join(P2, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])
        out.append((sd, 'best', np.array(best['x'])))
        if with_rml:
            for f in sorted(glob.glob(os.path.join(P2, f'rml_r{sd}_k*.json'))): out.append((sd, os.path.basename(f)[:-5], np.array(json.load(open(f))['x'])))
    return out


def masks(fw, variant):
    """per stimulation: sub-cell selection (bool) of the audited v8 patch rule; variant A: R_NEAR 1.5 m; B: R_NEAR = r_B (Villiger area)."""
    Z = fw.Z; r0 = Z.R_NEAR; lam0 = Z.LAM; out = {}
    try:
        Z.LAM = 0.0
        for h in ORDER:
            Z.R_NEAR = 1.5 if variant in ('A', 'A+C4', 'replayA') else RB[h]
            out[h] = Z._v8_inc(fw.S, h, 1.0, 'real') > 0
    finally:
        Z.R_NEAR, Z.LAM = r0, lam0
    return out


def c4_mask(fw):
    """sub-cells within C4_DIST of the C4 trace (C4 plane 38/37 cut by the model section, limited to the projected extent of the C4 events)."""
    V = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'seismic_catalogue_viewer.csv')); V = V[V.hs == 'HS4']
    if 'eno' in V.columns: V = V[~V.eno.isin(ART)]
    dd, dp = np.radians(38), np.radians(37); n = np.array([np.sin(dp) * np.sin(dd), np.sin(dp) * np.cos(dd), np.cos(dp)]); off = 79.96
    X = V[['x', 'y', 'z']].values; C4 = X[(V.y.values < 102.5) & (np.abs(X @ n - off) < 0.3)]
    Z = fw.Z; G = Z.G; Vt = np.array(G['Vt']); P = Z._pr(C4) + Z.SHIFT           # projected C4 events (model frame)
    c = P.mean(0); u_ = np.linalg.svd(P - c)[2][0]                                 # trace direction in the section = main axis of the projected events
    s = (P - c) @ u_; a, b = c + s.min() * u_, c + s.max() * u_
    M = fw.u['mid']; ab = b - a; t = np.clip(((M - a) @ ab) / (ab @ ab), 0, 1); d = np.linalg.norm(M - (a + t[:, None] * ab), axis=1)
    return (d <= C4_DIST) & ~fw.u['bh'], dict(n_events=int(len(C4)), trace=[a.tolist(), b.tolist()])


def props(fw, x, inc):
    """properties() of inv1_core.Forward with an added hydraulic aperture increment per sub-cell (b = b0 * fT^(1/3) + inc)."""
    import inv1_core as I
    mT, mS, tun = x[:I.NE], x[I.NE:2 * I.NE], x[2 * I.NE]; u, m = fw.u, fw.m; e = fw.el; fT = np.ones(len(e)); fS = np.ones(len(e)); k = e >= 0
    fT[k] = 10.0 ** np.asarray(mT)[e[k]]; fS[k] = 10.0 ** np.asarray(mS)[e[k]]
    ls = m.net.seg_len; n = len(ls); b = fw.b0 * fT ** (1 / 3) + np.where(u['bh'], 0.0, inc)
    bseg = (np.bincount(u['sid'], u['l'] * b ** -3.0, n) / ls) ** (-1 / 3); bseg = np.where(fw.tun_seg, bseg * 10.0 ** (tun / 3), bseg)
    sseg = np.bincount(u['sid'], u['l'] * fw.st0 * fS, n) / ls + fw.S['s_m']
    return bseg, sseg, b


def increment(fw, MK, upto, skip=None, db=None, c4=None):
    """cumulative increment after the stimulations in ORDER up to `upto` (max over stimulations), optionally without `skip`."""
    inc = np.zeros(len(fw.u['sid']))
    for h in ORDER:
        if h != skip: inc = np.maximum(inc, np.where(MK[h], (db or {}).get(h, DB), 0.0))
        if h == 'HS4' and c4 is not None and skip != 'HS4': inc = np.where(c4, np.maximum(inc, C4_BMAX), inc)   # C4 raises b to >= 0.1 mm
        if h == upto: break
    return inc


def c_metric(fw, b):
    """primary metric C: median over the 10 injection intervals of T*_IP(25 m) (P2M M5 definition)."""
    import perc4_radial_theory as P4
    net, m = fw.m.net, fw.m; si, sj, n, a_to, a_seg, ptr = PM._graph(net); X = np.asarray(net.nodes); bh = np.asarray(fw.S['bh'], bool)
    Tlog = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); Tlog = np.where(bh, Tlog.max() + 5, Tlog); adj_w = Tlog[a_seg]; vals = {}
    for k in PM.INTERVALS:
        s = net.wells.get(k)
        if s is None: continue
        s = int(s); d = np.hypot(*(X - X[s]).T); Tq, rq, sq = P4.invasion_from(n, ptr, a_to, adj_w, a_seg, s, d)
        vals[k] = float(np.min(Tq[:np.searchsorted(rq, 25, side='left') + 1])) if (rq >= 25).any() else np.nan
    return float(np.nanmedian(list(vals.values()))), vals


def part_steps():
    for sd, nm, x in members(False):
        fw = None
        for var in ('A', 'B'):
            for step in ['base'] + ORDER:
                fn = os.path.join(OUT, f'steps_r{sd}_{var}_{step}.json')
                if os.path.exists(fn): continue
                if fw is None: fw = PM.forward(sd); MKS = {v: masks(fw, v) for v in ('A', 'B')}
                inc = np.zeros(len(fw.u['sid'])) if step == 'base' else increment(fw, MKS[var], step)
                b, _, _ = props(fw, x, inc); done = ORDER[:ORDER.index(step) + 1] if step != 'base' else []
                ev, rot = PM.projected_events(fw, done) if done else (None, None)
                r = PM.state_metrics(fw, b, ev, rot); r['C'], r['C_iv'] = c_metric(fw, b)
                r.update(seed=sd, variant=var, step=step, opened_len={h: float(fw.u['l'][MKS[var][h]].sum()) for h in ORDER}); save(fn, r); print(fn, flush=True)


def part_loo():
    cur = None
    for sd, nm, x in members(True):
        for var in ('A', 'B'):
            fn = os.path.join(OUT, f'loo_r{sd}_{nm}_{var}.json')
            if os.path.exists(fn): continue
            if cur != sd: fw = PM.forward(sd); MKS = {v: masks(fw, v) for v in ('A', 'B')}; cur = sd
            b0, _, _ = props(fw, x, np.zeros(len(fw.u['sid']))); C0 = c_metric(fw, b0)[0]
            bF, _, _ = props(fw, x, increment(fw, MKS[var], 'HS1')); CF = c_metric(fw, bF)[0]; loo = {}
            for h in ORDER:
                bh_, _, _ = props(fw, x, increment(fw, MKS[var], 'HS1', skip=h)); loo[h] = CF - c_metric(fw, bh_)[0]
            steps, prev = {}, C0
            for h in ORDER:
                bs, _, _ = props(fw, x, increment(fw, MKS[var], h)); c = c_metric(fw, bs)[0]; steps[h] = c - prev; prev = c
            save(fn, dict(seed=sd, state=nm, variant=var, C_base=C0, C_full=CF, loo=loo, step_inc=steps)); print(fn, flush=True)


def part_field():
    import inv1_core as I
    FL = pd.read_csv(os.path.join(HERE, 'out', 'fld3', 'pairs.csv'))
    for sd, nm, x in members(False):
        fw = None
        for var in ('A', 'B', 'A+C4', 'replayA'):
            fn = os.path.join(OUT, f'field_r{sd}_{var}.json')
            if os.path.exists(fn): continue
            if fw is None:
                fw = PM.forward(sd); MKA, MKB = masks(fw, 'A'), masks(fw, 'B'); c4m, c4info = c4_mask(fw)
                Z = fw.Z; wells = set(fw.m.net.wells); srcs = set(fw.src)
                pairs = [(s, o) for s, o in zip(FL.source, FL.obs) if s in srcs and s in wells and o in wells]
                Ai = Z.A; dbrep = {h: max(float(Ai.loc[Z.INJ[h], 'b1_um'] - Ai.loc[Z.INJ[h], 'b0_um']) * 1e-6, 0.0) for h in ORDER}
            MK = MKB if var == 'B' else MKA
            if var == 'A+C4' and not c4m.any():
                save(fn, dict(seed=sd, variant=var, representable=False, c4=c4info)); continue
            inc = increment(fw, MK, 'HS1', db=dbrep if var == 'replayA' else None, c4=c4m if var == 'A+C4' else None)
            res = {}
            for tag, ii, post in (('pre', np.zeros(len(fw.u['sid'])), False), ('post', inc, True)):
                b, s, bsub = props(fw, x, ii); sol = fw.LT(fw.m, b=b, s=s); out = {}
                for src in sorted({p[0] for p in pairs}):
                    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
                    obs = [o for (s_, o) in pairs if s_ == src]; t = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
                    for o in obs: out[(src, o)] = float(np.asarray(xh['dp_obs'][o])[-1] / 1e3)
                ivb = {}
                for h in ORDER:
                    cf = fw.S['ivcell'].get(Z.INJ[h], {}); cells = np.concatenate([np.asarray(c, int) for c in cf.values()]) if cf else np.zeros(0, int)
                    ivb[h] = float(np.sum(fw.u['l'][cells]) / np.sum(fw.u['l'][cells] / bsub[cells] ** 3)) ** (1 / 3) if len(cells) else np.nan
                sim = fw.simulate if False else None
                res[tag] = dict(dp_end=out, iv_b=ivb)
            # existing-pair diffusivity change on the paired links (features of the transient curves, as INV1)
            dD = {}
            for tag, ii, post in (('pre', np.zeros(len(fw.u['sid'])), False), ('post', inc, True)):
                b, s, _ = props(fw, x, ii); sol = fw.LT(fw.m, b=b, s=s); simd = {}
                for src in sorted({p[0] for p in fw.pairs}):
                    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
                    obs = [o for (s_, o) in fw.pairs if s_ == src]; t = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
                    P = fw.m.net.nodes[fw.m.net.wells[src]]
                    for o in obs: simd[(src, o)] = (t, np.asarray(xh['dp_obs'][o]) / 1e3, Q, float(np.hypot(*(fw.m.net.nodes[fw.m.net.wells[o]] - P))))
                feat = I.features(simd, fw.F, post, fw.H, fw.m.fluid.rho_g)
                dD[tag] = {f'{p[0]}>{p[1]}': (v['logT'] - v['logS']) for p, v in feat.items()}
            save(fn, dict(seed=sd, variant=var, representable=True, c4=c4info if var == 'A+C4' else None,
                          dp_end_pre={f'{a}>{b}': v for (a, b), v in res['pre']['dp_end'].items()}, dp_end_post={f'{a}>{b}': v for (a, b), v in res['post']['dp_end'].items()},
                          iv_b_pre=res['pre']['iv_b'], iv_b_post=res['post']['iv_b'], logD_pre=dD['pre'], logD_post=dD['post'], db_replay=dbrep)); print(fn, flush=True)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True); PM.setup_env(); part = sys.argv[1]
    {'steps': part_steps, 'loo': part_loo, 'field': part_field}[part]()
