"""baseline_v3 (1 Jan 2027, DESCRIPTIVE, decided after the stepd9 results; Bernard approved 10:30): step D on the OLD G1 baseline
(multipliers 0: generator-sealed fractures CARRY FLOW as decided for v16u8 on 23 Dec (SEALED_IMP 0), and share the interval conditioning;
sitesec_v16, IV_T0=refit_v2, no link). pre' instead closes every sealed sub-cell outside the borehole (T = 1e-15) and renormalises the
conditioning over the open fractures for the same 9 networks, to separate the effect of pre'
(stepd9 v16u8ctl) from the ensemble effect (24 Dec step D). New script; baseline_v2.py stays frozen. Rest as baseline_v2:
Step D baseline on the registered pre-stimulation states of v16u9 and of a v16u8 control, 9 field-like networks
(registration stepd_v16u9_prereg.md, approved by Bernard 1 Jan 2027 02:35). Measures D1-D4 exactly as baseline_v1.py (frozen);
the only change is the state: b_pre, s_pre are read from the frozen scen outputs instead of being rebuilt from multipliers 0.
New: model switches per set, explicit seeds, pathlib paths, qc record gated with dfnhm.qc.gate().
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B baseline_v2.py <v16u9|v16u8ctl> --seeds 27,59 --np 2 [--summary]
  -> out/stepd_v16u9_v1/<set>/r<seed>.json ; --summary -> summary.json
  --smoke <seed>: one ensemble network up to and including the model run (state, topology check, QC, features); writes nothing and
  prints only ok and the QC mass error, no measure (states exist only for the 9 networks, so no seed outside them can be used)."""
import os, sys, json, argparse, hashlib
from pathlib import Path
import numpy as np, pandas as pd
from multiprocessing import Pool

WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT as OUTROOT  # noqa: E402

A = argparse.ArgumentParser(); A.add_argument('set', choices=['v16u8g1']); A.add_argument('--np', type=int, default=2)
A.add_argument('--summary', action='store_true'); A.add_argument('--seeds', default=''); A.add_argument('--smoke', type=int, default=None)
a = A.parse_args()
ENS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
SETS = dict(v16u9=dict(scen='scen_gk9_v29_link', env=dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2',
                                                          LINK_FILE=str(OUTROOT / 'link_inj2p4_v1.json'))),
            v16u8ctl=dict(scen='scen_gk9_v28', env=dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v16', IV_T0='refit_v2')),
            v16u8g1=dict(scen='scen_gk9_v28', env=dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v16', IV_T0='refit_v2')))   # topology check against v28; state = G1
CFG = SETS[a.set]
OUT = OUTROOT / 'stepd_g1_v1' / a.set
if a.smoke is None: OUT.mkdir(parents=True, exist_ok=True)
CAL = json.loads((OUTROOT / 'p2n' / 'v16u8_L160_noflow' / '2a_choice.json').read_text(encoding='utf-8'))
BARS = dict(D1=0.5, D2=0.6, D3=2.0, D4=0.10); SRC3 = ['inj1p1', 'inj1p4', 'inj2p4']; QC_SOURCES = ('inj1p1', 'inj1p4', 'inj2p4', 'prp1p2')
LB = 1.001   # channelling measure: accepted fit at the lower bound n = 1 (registration)


def job(sd, smoke=False):
    fn = OUT / f'r{sd}.json'
    assert smoke or not fn.exists(), f'{fn} exists: never overwritten'
    for k in ('LINK_FILE',): os.environ.pop(k, None)
    os.environ.update(CFG['env'])
    import p2n_core as C
    I = C.setup_env('v16u8', CAL, 160); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    assert fw.Z.__name__ == CFG['env']['OVR_SITESEC'], fw.Z.__name__
    from dfnhm.qc import transient_qc, settings, gate
    from dfnhm.flow import L_MIN
    z = np.load(OUTROOT / CFG['scen'] / 'v16u8' / f'seg_{sd}.npz', allow_pickle=False)
    # the stored state must belong to exactly this network
    assert np.array_equal(np.asarray(z['seg_i']), np.asarray(net.seg_i)) and np.array_equal(np.asarray(z['seg_j']), np.asarray(net.seg_j)), 'topology differs'
    b_pre, s_pre = np.asarray(z['b_pre'], float), np.asarray(z['s_pre'], float)
    b0, s0 = fw.properties(np.zeros(9), np.zeros(9), 0.0)
    rebuilt_dev = float(np.max(np.abs(np.log10(np.asarray(b0, float)) - np.log10(b_pre))))   # descriptive: stored vs rebuilt
    bpp = np.asarray(z['b_pre'], float); bmin = float(bpp.min())
    closed = bpp <= bmin * (1 + 1e-6); L = np.asarray(net.seg_len, float) if hasattr(net, 'seg_len') else np.ones(len(bpp))
    descr = dict(n_seg=int(len(bpp)), closed_in_pre_prime=int(closed.sum()), closed_in_G1=int((np.asarray(b0, float) <= bmin * (1 + 1e-6)).sum()),
                 closed_share_length_pre_prime=float(L[closed].sum() / L.sum()))
    b_pre, s_pre = np.asarray(b0, float), np.asarray(s0, float)                                 # G1: the state from multipliers 0 (as 24 Dec)
    # QC on the state used
    sol = fw.LT(fw.m, b=b_pre, s=s_pre); qcs = []
    for src in QC_SOURCES:
        q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
        r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(src=src, n_steps=int(len(t)), t_max=float(t[-1])); qcs.append(r)
    qc = dict(settings=settings(), SITE_DX=os.environ.get('SITE_DX'), L_MIN=float(L_MIN), scheme=os.environ.get('TIME_SCHEME'),
              time_grid=dict(t_min=1.0, per_decade=12, t_max='t* per source'), env={k: os.environ.get(k) for k in ('P2N_BC', 'OVR_SITESEC', 'IV_T0', 'LINK_FILE')},
              state_file='G1 (fw.properties, multipliers 0); topology checked against ' + f"{CFG['scen']}/v16u8/seg_{sd}.npz", state_sha256=hashlib.sha256((OUTROOT / CFG['scen'] / 'v16u8' / f'seg_{sd}.npz').read_bytes()).hexdigest(),
              rebuilt_vs_stored_max_dlogb=rebuilt_dev, sealed_closure=descr, transient=gate(*qcs))
    if os.environ.get('LINK_FILE'): qc['link_sha256'] = hashlib.sha256(Path(os.environ['LINK_FILE']).read_bytes()).hexdigest()
    # ---- D1-D4 exactly as baseline_v1.job
    f = M.features(np.zeros(18)); avail = set(f)
    if smoke:
        print('smoke: state, topology, QC and model run ok; QC max rel mass error', max(q['rel_mass_error'] for q in qcs), 'link dev', round(rebuilt_dev, 6)); return None
    TG = C.TG; WP = pd.read_csv(OUTROOT / 'windows' / 'pairs.csv').set_index(['source', 'obs'])
    res, d2 = {}, {}
    for r in TG.itertuples():
        p = (r.source, r.obs)
        if p not in avail: continue
        if r.pre_class == 'RESPONDS' and np.isfinite(r.ton):
            m = f[p]; res[p] = (m['log_ton'] - np.log10(r.ton)) if (m['resp'] and np.isfinite(m['log_ton'])) else 1.0
        elif r.pre_class == 'NO RESPONSE':
            d2[p] = not f[p]['resp']
    held = {(r.source, r.obs) for r in TG.itertuples() if bool(r.heldout)}
    rms = lambda v: float(np.sqrt(np.mean(np.square(v)))) if len(v) else None
    D1 = dict(all=rms([v for v in res.values()]), heldout=rms([v for p, v in res.items() if p in held]), n_all=len(res),
              n_heldout=sum(p in held for p in res), n_model_silent=int(sum(1 for p in res if not f[p]['resp'])))
    D2 = dict(all=float(np.mean(list(d2.values()))) if d2 else None, heldout=float(np.mean([v for p, v in d2.items() if p in held])) if any(p in held for p in d2) else None,
              n_all=len(d2), n_heldout=sum(p in held for p in d2))
    sim = M.fw.simulate(np.zeros(9), np.zeros(9), 0.0, False, M.pairs); nfit = {}
    for p, (t, dp, Q, rr) in sim.items():
        if p not in res or p not in WP.index or not bool(WP.loc[p].get('usable_pre', False)): continue
        ts, te = float(WP.loc[p].ton_pre), float(WP.loc[p].tend_pre)
        q0 = M.q[p[0]]; tst = M.fw.src[p[0]][2]; t1 = np.arange(0.0, np.floor(tst) + 1.0)
        x1 = np.interp(t1, np.r_[0.0, t[t > 0]], np.r_[0.0, dp[t > 0]]); R = M.WL.process(t1, x1, q0, M.sig[p], tst)
        g = M.WL.fit(R['tb'], R['pb'], ts, te, M.r[p], True)
        nfit[f'{p[0]}>{p[1]}'] = dict(ok=bool(g is not None and g['rms_p'] <= 0.1 and g['rms_d'] <= 0.2), n=float(g['n']) if g is not None else None)
    D3 = {}
    for s in SRC3:
        v = [x['n'] for k, x in nfit.items() if k.startswith(s + '>') and x['ok']]
        D3[s] = dict(median_n=float(np.median(v)) if v else None, n_fits=len(v))
    win = sorted(set(q for q, k, y in C.rows(False, M.pairs) + C.rows(True, M.pairs)))
    FUP = {tuple(v) for v in json.loads((OUTROOT / 'field_up_check_v1.json').read_text(encoding='utf-8'))['flagged']}
    D4 = dict(edge_share=float(np.mean([f[q]['bnd_early'] for q in win])), up_excess=float(np.mean([f[q]['up_early'] and (q[0], q[1], 'pre') not in FUP for q in win])))
    out = dict(set=a.set, seed=sd, cal=CAL, prereg='none (descriptive, baseline_v3)', D1=D1, D2=D2, D3=D3, D4=D4, grf_fits=nfit, qc=qc,
               residuals={f'{p[0]}>{p[1]}': v for p, v in res.items()}, silent_agree={f'{p[0]}>{p[1]}': bool(v) for p, v in d2.items()})
    with open(fn, 'x', encoding='utf-8') as h: json.dump(out, h, indent=1)
    print(a.set, sd, 'done; QC max rel mass error', max(q['rel_mass_error'] for q in qcs), flush=True)
    return fn.name


def summary():
    fn = OUT / 'summary.json'; assert not fn.exists()
    R = [json.loads((OUT / f'r{s}.json').read_text(encoding='utf-8')) for s in ENS]
    med = lambda v: float(np.median([x for x in v if x is not None])) if any(x is not None for x in v) else None
    S = dict(set=a.set, ensemble=ENS, n_networks=len(R), cal=CAL, bars=BARS, prereg='none (descriptive, baseline_v3)',
             D1_all=med([r['D1']['all'] for r in R]), D1_heldout=med([r['D1']['heldout'] for r in R]),
             D2_all=med([r['D2']['all'] for r in R]), D2_heldout=med([r['D2']['heldout'] for r in R]),
             D3={s: med([r['D3'][s]['median_n'] for r in R]) for s in SRC3},
             D4_edge=med([r['D4']['edge_share'] for r in R]), D4_up=med([r['D4']['up_excess'] for r in R]),
             n_model_silent_median=med([r['D1']['n_model_silent'] for r in R]))
    S['pass'] = dict(D1=S['D1_all'] is not None and S['D1_all'] <= BARS['D1'], D2=S['D2_all'] is not None and S['D2_all'] >= BARS['D2'],
                     D3=all(S['D3'][s] is not None and S['D3'][s] < BARS['D3'] for s in SRC3), D4=S['D4_edge'] <= BARS['D4'] and S['D4_up'] <= BARS['D4'])
    S['heldout_pass'] = dict(D1=S['D1_heldout'] is not None and S['D1_heldout'] <= BARS['D1'], D2=S['D2_heldout'] is not None and S['D2_heldout'] >= BARS['D2'])
    S['verdict'] = 'BASELINE ADEQUATE' if all(S['pass'].values()) else 'BASELINE NOT ADEQUATE: ' + ', '.join(k for k, v in S['pass'].items() if not v)
    ns = np.array([x['n'] for r in R for x in r['grf_fits'].values() if x['ok'] and x['n'] is not None])
    S['channelling'] = dict(n_fits=int(ns.size), share_at_lower_bound=float(np.mean(ns <= LB)) if ns.size else None,
                            median_n=float(np.median(ns)) if ns.size else None, cut=LB, field=dict(at_bound='7/37', median_n=1.29))
    S['qc_all_passed'] = all(all(q['ok'] for q in r['qc']['transient']) for r in R)
    with open(fn, 'x', encoding='utf-8') as h: json.dump(S, h, indent=1)
    print(json.dumps(S, indent=1))


if __name__ == '__main__':
    if a.summary: summary(); sys.exit()
    if a.smoke is not None:
        assert a.smoke in ENS
        try: job(a.smoke, smoke=True)
        except Exception as e: print('smoke failed:', type(e).__name__, str(e)[:300])
        sys.exit()
    seeds = [int(v) for v in a.seeds.split(',') if v] or ENS
    assert set(seeds) <= set(ENS)
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    with Pool(a.np, maxtasksperchild=1) as p: print(p.map(job, seeds, chunksize=1))
