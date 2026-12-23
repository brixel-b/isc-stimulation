"""Step 2 (P2N) runner (p2n_prereg.md, tag p2n-prereg-20261222). Run from dfnhm/examples/field_analysis/windows.

  python p2n_run.py --part gate  --model mb                 reproducibility gate (~1 min): must print PASS before anything else
  python p2n_run.py --part 2a    --model mb  --np N         Phase 2a grid (scaling factor x H x line x seeds 3-8), prior centre
  python p2n_run.py --part 2b    --model mb  --np N         select admissible networks (27-50), then fit (Phase 2b)
  python p2n_run.py --part summary --model mb               acceptance readings -> out/p2n/<model>/summary.json
  (same with --model v15; --site_l 160 only if the boundary check fails at 80 m, as registered)
Resumable: every finished unit is one file, skipped on restart; nothing is ever overwritten. Writes out/p2n/<model>/..."""
import os, sys, json, glob, time, pickle, argparse, itertools, numpy as np
from multiprocessing import Pool
WD = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, WD)
A = argparse.ArgumentParser(); A.add_argument('--part', required=True); A.add_argument('--model', required=True, choices=['mb', 'v15', 'v16u8'])
A.add_argument('--np', type=int, default=2); A.add_argument('--site_l', type=int, default=80); A.add_argument('--make_reference', action='store_true')
a = A.parse_args()
EX = os.path.abspath(os.path.join(WD, '..', '..')); OUT = os.path.join(os.environ.get('P2N_OUT', os.path.join(EX, 'out', 'p2n')), (a.model if a.site_l == 80 else f'{a.model}_L{a.site_l}') + ('' if os.environ.get('P2N_BC', 'edge') == 'edge' else '_' + os.environ['P2N_BC']))
REF = os.path.join(WD, 'p2n_gate_reference.json')
SHIFTS = [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]; HS = (5, 10, 20, 40, 60, 80, 120); LINES = (0, 1); SEEDS_2A = range(3, 9)
if os.environ.get('P2N_2A_SEEDS'): SEEDS_2A = [int(v) for v in os.environ['P2N_2A_SEEDS'].split(',')]   # framework v2 (23 Dec): screened spare seeds; unset = registered 3-8
CAND = list(range(27, 51)); NADM = {'mb': 10, 'v15': 8, 'v16u8': 10}[a.model]; MULTI = 8; NSTART = 2; MAXNO = 2; RNG = 20261222; H_FD = 0.05; BOUND = 3.0; MAX_NFEV = 30
if os.environ.get('P2N_TEST'):   # smoke test only (writes to P2N_OUT, never to out/p2n): one cell, one network, one start, 1 iteration
    SHIFTS, HS, LINES, SEEDS_2A, CAND, NADM, MULTI, MAX_NFEV, MAXNO = [2.0], (20,), (0,), range(3, 4), [36], 1, 1, 1, 99
    assert os.environ.get('P2N_OUT'), 'P2N_TEST needs P2N_OUT'

def save(fn, obj):
    assert not os.path.exists(fn), fn; os.makedirs(os.path.dirname(fn), exist_ok=True); tmp = fn + '.part'
    (pickle.dump(obj, open(tmp, 'wb')) if fn.endswith('.pkl') else json.dump(obj, open(tmp, 'w'), indent=1, default=float)); os.replace(tmp, fn)

# ------------------------------------------------------------------ worker side (one model per process)
_M = {}
def _init(model, cal, seed, site_l):
    import p2n_core as C
    I = C.setup_env(model, cal, site_l); _M['C'] = C; _M['M'] = C.Model(I, seed)
def _feat(x): return _M['M'].features(x)
def _meta(_):
    M = _M['M']; return dict(pairs=M.pairs, missing=M.missing)

def _grid_job(job):
    model, sh, H, ln, sd, fn = job
    if os.path.exists(fn): return
    _init(model, dict(M14_SHIFT=sh, H=H, LINE=ln), sd, a.site_l); C, M = _M['C'], _M['M']; f = M.features(np.zeros(18)); rw = C.rows(False, M.pairs)
    r = C.residuals(f, rw); save(fn, dict(shift=sh, H=H, line=ln, seed=sd, obj=float(np.mean(r ** 2)), n=len(r),
                                          noresp=int(sum(1 for p, k, y in rw if k == 'log_ton' and not f[p]['resp']))))

def cal_choice():
    fn = os.path.join(OUT, '2a_choice.json'); assert os.path.exists(fn), 'run --part 2a first'; return json.load(open(fn))

# ------------------------------------------------------------------ parts
def part_gate():
    """fixed configuration, prior centre: features must match the reference made in the cloud workspace to 1e-6"""
    import subprocess
    code = ("import sys,json,numpy as np; sys.path.insert(0,%r); import p2n_core as C; I=C.setup_env('mb',dict(M14_SHIFT=2.0,H=20.0,LINE=0));"
            "M=C.Model(I,36); f=M.features(np.zeros(18)); print(json.dumps({'%%s>%%s'%%p:[v['log_ton'],v['logT'],v['logS']] for p,v in f.items()}))") % WD
    out = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, cwd=WD); d = json.loads(out.stdout.strip().splitlines()[-1])
    if a.make_reference: save(REF, d); print('reference written', len(d)); return
    ref = json.load(open(REF)); worst = 0.0; bad = []
    for k, v in ref.items():
        w = d.get(k)
        for x, y in zip(v, w if w else [np.nan] * 3):
            if (x is None) != (y is None) or (x is not None and np.isfinite(x) != np.isfinite(y)): bad.append(k); continue
            if x is not None and np.isfinite(x): worst = max(worst, abs(x - y))
    ok = not bad and worst < 1e-6 and set(ref) == set(d); print('max abs diff', worst, 'mismatched', bad[:5]); print('PASS' if ok else 'FAIL')

def part_2a():
    if os.path.exists(os.path.join(OUT, '2a_choice.json')):   # resumed run: first stage already finished; keep its choice
        print('choice', json.load(open(os.path.join(OUT, '2a_choice.json'))), '(kept)'); return
    os.makedirs(os.path.join(OUT, '2a'), exist_ok=True); sh = list(SHIFTS); ext = []
    def run(shifts):
        jobs = [(a.model, s, H, ln, sd, os.path.join(OUT, '2a', f'{s:+.1f}_{H}_{ln}_{sd}.pkl')) for s, H, ln, sd in itertools.product(shifts, HS, LINES, SEEDS_2A)]
        with Pool(a.np, maxtasksperchild=1) as p: p.map(_grid_job, jobs, chunksize=1)
    def choose():
        import pandas as pd
        D = pd.DataFrame([pickle.load(open(f, 'rb')) for f in glob.glob(os.path.join(OUT, '2a', '*.pkl'))])
        g = D.groupby(['line', 'shift', 'H']).agg(obj=('obj', 'median'), noresp=('noresp', 'median'), n=('seed', 'size')).reset_index().sort_values('obj')
        return g.iloc[0], g
    run(sh)
    for _ in range(4):
        b, g = choose()
        if b['shift'] >= max(sh): new = max(sh) + 0.5
        elif b['shift'] <= min(sh): new = min(sh) - 0.5
        else: break
        sh.append(new); ext.append(new); print('edge -> extend to', new, flush=True); run([new])
    b, g = choose(); g.to_csv(os.path.join(OUT, '2a_summary.csv'), index=False)
    save(os.path.join(OUT, '2a_choice.json'), dict(M14_SHIFT=float(b['shift']), H=float(b.H), LINE=int(b.line), obj=float(b.obj), grid_extensions=ext,
                                                   H_edge=bool(b.H in (min(HS), max(HS))), model=a.model, site_l=a.site_l))
    print('choice', json.load(open(os.path.join(OUT, '2a_choice.json'))))

def part_2b():
    from scipy.optimize import least_squares
    cal = cal_choice(); import p2n_core as C
    sel_fn = os.path.join(OUT, '2b', 'select.json')
    if os.path.exists(sel_fn): sel = json.load(open(sel_fn))
    else:
        sel = dict(rule='<= 2 fitted responding pairs without a simulated onset at the prior centre', checked={}, admissible=[])
        for sd in CAND:
            with Pool(1, initializer=_init, initargs=(a.model, cal, sd, a.site_l)) as p:
                f = p.map(_feat, [np.zeros(18)])[0]; meta = p.map(_meta, [0])[0]
            rw = C.rows(False, meta['pairs']); n0 = int(sum(1 for q, k, y in rw if k == 'log_ton' and not f[q]['resp']))
            sel['checked'][str(sd)] = n0
            if n0 <= MAXNO: sel['admissible'].append(sd)
            if len(sel['admissible']) >= NADM: break
        sel['missing_pairs'] = meta['missing']; save(sel_fn, sel)
    print('admissible', sel['admissible'], flush=True)
    for i, sd in enumerate(sel['admissible']):
        nst = MULTI if i < 2 else NSTART; rng = np.random.default_rng(RNG + sd)
        x0s = [np.zeros(18)] + [np.clip(rng.normal(0, 1, 18), -BOUND + 0.1, BOUND - 0.1) for _ in range(nst - 1)]
        with Pool(a.np, initializer=_init, initargs=(a.model, cal, sd, a.site_l)) as pool:
            meta = pool.map(_meta, [0])[0]; rw = C.rows(False, meta['pairs']); rh = C.rows(True, meta['pairs'])
            for k, x0 in enumerate(x0s):
                fn = os.path.join(OUT, '2b', f'fit_r{sd}_s{k}.json')
                if os.path.exists(fn): continue
                cache = {}
                def resid(x):
                    key = tuple(np.round(x, 12))
                    if key not in cache: cache[key] = pool.map(_feat, [x])[0]
                    return np.concatenate([C.residuals(cache[key], rw), np.asarray(x)])
                def jac(x):
                    X = [np.array(x, float) + H_FD * np.eye(18)[j] for j in range(18)]
                    F = pool.map(_feat, X, chunksize=1); r0 = resid(x)
                    return np.column_stack([(np.concatenate([C.residuals(F[j], rw), X[j]]) - r0) / H_FD for j in range(18)])
                t0 = time.time()
                s = least_squares(resid, x0, jac=jac, bounds=(-BOUND, BOUND), method='trf', max_nfev=MAX_NFEV, ftol=1e-4, xtol=1e-3, gtol=1e-6)
                f = pool.map(_feat, [s.x])[0]; rf, rhv = C.residuals(f, rw), C.residuals(f, rh)
                win = [q for q in f if q in set(p for p, k, y in rw + rh)]
                save(fn, dict(seed=sd, start=k, x=s.x.tolist(), cost=float(2 * s.cost), nfev=int(s.nfev), status=int(s.status), minutes=(time.time() - t0) / 60,
                              fitted_rms=float(np.sqrt(np.mean(rf ** 2))), heldout_rms=float(np.sqrt(np.mean(rhv ** 2))), n_fitted=len(rf), n_heldout=len(rhv),
                              kappa_heldout=C.kappa(f, True), kappa_fitted=C.kappa(f, False),
                              boundary_early_share=float(np.mean([f[q]['bnd_early'] for q in win])) if win else np.nan, cal=cal, site_l=a.site_l))
                print(f'r{sd} s{k}: cost {2 * s.cost:.1f} fitted {np.sqrt(np.mean(rf ** 2)):.2f} heldout {np.sqrt(np.mean(rhv ** 2)):.2f} ({(time.time() - t0) / 60:.1f} min)', flush=True)

def part_summary():
    sel = json.load(open(os.path.join(OUT, '2b', 'select.json'))); best = {}
    for sd in sel['admissible']:
        fs = [json.load(open(f)) for f in glob.glob(os.path.join(OUT, '2b', f'fit_r{sd}_s*.json'))]
        if fs: best[sd] = min(fs, key=lambda r: r['cost'])
    hr = [b['heldout_rms'] for b in best.values()]; kp = [b['kappa_heldout'] for b in best.values()]; be = [b['boundary_early_share'] for b in best.values()]
    ra = len(sel['admissible']) >= NADM; rb = bool(np.median(hr) <= 1.5 and np.nanmedian(kp) >= 0.4); rc = bool(np.median(be) <= 0.10)
    S = dict(model=a.model, site_l=a.site_l, n_admissible=len(sel['admissible']), n_fitted=len(best), heldout_rms={k: v['heldout_rms'] for k, v in best.items()},
             kappa_heldout={k: v['kappa_heldout'] for k, v in best.items()}, boundary_early_share={k: v['boundary_early_share'] for k, v in best.items()},
             a=ra, b=rb, c=rc, ACCEPTED=bool(ra and rb and rc), best_networks=[k for k, v in best.items() if v['heldout_rms'] <= 1.2],
             note='check (d) S1 < S3 connectivity is computed in a separate step on the accepted networks')
    save(os.path.join(OUT, 'summary.json'), S); print(json.dumps(S, indent=1, default=float))

if __name__ == '__main__':
    {'gate': part_gate, '2a': part_2a, '2b': part_2b, 'summary': part_summary}[a.part]()
