"""Framework v2 step D: baseline check (registration baseline_prereg.md, approved by Bernard 24 Dec 2026 08:18).
Per network of the screened ensemble (160 m, closed edge, step-A scaling, multipliers 0):
  D1 onset RMS over field-responding pairs in the section: log10 t_on(model) - log10 t_on(field); model-silent pair = 1.0 log; all / held-out
  D2 share of field-silent pairs (NO RESPONSE) also silent in the model; all / held-out
  D3 Barker n (free in [1, 3]) fitted to the model record in the field window [ton_pre, tend_pre] of each responding pair with a usable
     field window (TW: span >= 0.5 log, >= 8 bins), fit accepted if rms_p <= 0.1 and rms_d <= 0.2 (as TW); per-source median
  D4 downward flag share and upward excess share (as step B)
usage (from dfnhm/examples/field_analysis/windows): python3 baseline_v1.py <v16u8|mb> --np 2 [--summary]
  -> out/baseline_v1/<model>/r<seed>.json ; --summary -> out/baseline_v1/<model>/summary.json (readings against the bars)"""
import os, sys, json, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
A = argparse.ArgumentParser(); A.add_argument('model', choices=['v16u8', 'mb']); A.add_argument('--np', type=int, default=2)
A.add_argument('--summary', action='store_true'); A.add_argument('--seeds', default=''); a = A.parse_args()
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, '..', '..')); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(os.environ.get('BASE_OUT', os.path.join(EX, 'out', 'baseline_v1')), a.model); os.makedirs(OUT, exist_ok=True)
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', f'{a.model}_L160_noflow', '2a_choice.json')))
ENS = json.load(open(os.path.join(EX, 'out', 'edge_check_v1', f'{a.model}_L160_noflow', 'summary.json')))['pass_seeds']
BARS = dict(D1=0.5, D2=0.6, D3=2.0, D4=0.10); SRC3 = ['inj1p1', 'inj1p4', 'inj2p4']

def job(sd):
    fn = os.path.join(OUT, f'r{sd}.json')
    if os.path.exists(fn): return json.load(open(fn))
    os.environ['P2N_BC'] = 'noflow'
    import p2n_core as C
    I = C.setup_env(a.model, CAL, 160); M = C.Model(I, sd); f = M.features(np.zeros(18)); avail = set(f)
    TG = C.TG; WP = pd.read_csv(os.path.join(EX, 'out', 'windows', 'pairs.csv')).set_index(['source', 'obs'])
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
    # D3: Barker fit to the model record inside the field window (same processing as Model.features)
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
    FUP = {tuple(v) for v in json.load(open(os.path.join(EX, 'out', 'field_up_check_v1.json')))['flagged']}
    D4 = dict(edge_share=float(np.mean([f[q]['bnd_early'] for q in win])), up_excess=float(np.mean([f[q]['up_early'] and (q[0], q[1], 'pre') not in FUP for q in win])))
    out = dict(model=a.model, seed=sd, cal=CAL, D1=D1, D2=D2, D3=D3, D4=D4, grf_fits=nfit,
               residuals={f'{p[0]}>{p[1]}': v for p, v in res.items()}, silent_agree={f'{p[0]}>{p[1]}': bool(v) for p, v in d2.items()})
    with open(fn, 'x') as h: json.dump(out, h, indent=1)
    print(a.model, sd, 'done', flush=True); return out

def summary():
    fn = os.path.join(OUT, 'summary.json'); assert not os.path.exists(fn)
    R = [json.load(open(os.path.join(OUT, f'r{s}.json'))) for s in ENS]; med = lambda v: float(np.median([x for x in v if x is not None])) if any(x is not None for x in v) else None
    S = dict(model=a.model, ensemble=ENS, n_networks=len(R), cal=CAL, bars=BARS,
             D1_all=med([r['D1']['all'] for r in R]), D1_heldout=med([r['D1']['heldout'] for r in R]),
             D2_all=med([r['D2']['all'] for r in R]), D2_heldout=med([r['D2']['heldout'] for r in R]),
             D3={s: med([r['D3'][s]['median_n'] for r in R]) for s in SRC3},
             D4_edge=med([r['D4']['edge_share'] for r in R]), D4_up=med([r['D4']['up_excess'] for r in R]))
    S['pass'] = dict(D1=S['D1_all'] is not None and S['D1_all'] <= BARS['D1'], D2=S['D2_all'] is not None and S['D2_all'] >= BARS['D2'],
                     D3=all(S['D3'][s] is not None and S['D3'][s] < BARS['D3'] for s in SRC3), D4=S['D4_edge'] <= BARS['D4'] and S['D4_up'] <= BARS['D4'])
    S['heldout_pass'] = dict(D1=S['D1_heldout'] is not None and S['D1_heldout'] <= BARS['D1'], D2=S['D2_heldout'] is not None and S['D2_heldout'] >= BARS['D2'])
    S['verdict'] = 'BASELINE ADEQUATE' if all(S['pass'].values()) else 'BASELINE NOT ADEQUATE: ' + ', '.join(k for k, v in S['pass'].items() if not v)
    with open(fn, 'x') as h: json.dump(S, h, indent=1)
    print(json.dumps(S, indent=1))

if __name__ == '__main__':
    if a.summary: summary(); sys.exit()
    seeds = [int(v) for v in a.seeds.split(',') if v] or ENS
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    with Pool(a.np, maxtasksperchild=1) as p: p.map(job, seeds, chunksize=1)
