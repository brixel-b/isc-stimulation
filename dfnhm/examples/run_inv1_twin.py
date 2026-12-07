"""INV1 twin test (synthetic recovery), pre-registered in the Docs log on 7 Dec 2026. Uses the field TEST DESIGN only (rates, durations,
fit windows, noise levels), never field pressure values.

  python run_inv1_twin.py --check          portability check (~10 s): forward features of the truth model vs the archived reference
  python run_inv1_twin.py --stage 1 --np 6 stage-1 twin (natural state, 19 unknowns), variants A (all 36 pairs) and B (PRP-observed pairs held out)
  python run_inv1_twin.py --stage 2 --np 6 stage-2 twin (stimulation change, 18 unknowns), from the best stage-1 start of each variant

Resumable: finished inversions (one JSON each in out/inv1_twin/) are skipped. Never overwrites an existing result file."""
import os, sys, json, time, argparse, numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import inv1_core as I

SEED = 27; RNG_TRUTH = 20261207; RNG_NOISE = 20261208; RNG_START = 20261209
H_FD = 0.05; BOUND = 3.0; MAX_NFEV = 30
DELTA_TRUE = {'dlogT_S3.1': 1.0, 'dlogS_S3.1': -0.3, 'dlogT_S1.2': 1.0, 'dlogT_interval': 0.5}
OUT = os.path.join(HERE, 'out', 'inv1_twin'); REF = os.path.join(HERE, 'out', 'inv1_twin_reference.json')
VARIANTS = {'A_all36': lambda p: True, 'B_holdPRP': lambda p: not p[1].startswith('prp')}

_FW = None
def _init():
    global _FW; _FW = I.Forward(SEED)

def unpack(x, stage, base=None):
    x = np.asarray(x, float)
    if stage == 1: return x[:I.NE], x[I.NE:2 * I.NE], float(x[2 * I.NE])
    mT, mS, tun = unpack(base, 1); return mT + x[:I.NE], mS + x[I.NE:2 * I.NE], tun

def feats(x, stage, base=None, fw=None):
    fw = fw or _FW; mT, mS, tun = unpack(x, stage, base); post = stage == 2
    return I.features(fw.simulate(mT, mS, tun, post), fw.F, post, fw.H, fw.m.fluid.rho_g)

def _job(a):
    x, stage, base = a; return feats(x, stage, base)

def truth():
    rng = np.random.default_rng(RNG_TRUTH)
    m1 = np.clip(rng.normal(0, 0.5, len(I.NAMES1)), -1, 1)
    d2 = np.array([DELTA_TRUE.get(n, 0.0) for n in I.NAMES2])
    return m1, d2

def synth(fw, stage, m1, d2):
    """noisy synthetic observations for all 36 pairs: (pair, kind) -> (value, sigma_data)"""
    post = stage == 2; f = feats(m1 if stage == 1 else d2, stage, m1, fw)
    rows = I.data_layout(fw.F, post, set(fw.pairs)); rng = np.random.default_rng(RNG_NOISE + stage); obs = {}; dropped = []
    for p, k, sd in rows:
        v = f[p][k]
        if k == 'logdp': sd = I.dp_sigma_log(f[p]['dp_end'])
        if not np.isfinite(v): dropped.append((p, k)); continue
        obs[(p, k)] = (float(v + rng.normal(0, sd)), float(sd))
    return obs, dropped, f

def invert(pool, fw, stage, obs, rows, x0, base=None, log=print):
    n = len(x0); prior = np.zeros(n)
    def resid_from(f, x): return np.concatenate([I.residuals(f, obs, rows), (np.asarray(x) - prior) / I.PRIOR_SD])
    cache = {}
    def fun(x):
        key = tuple(np.round(x, 12))
        if key not in cache: cache[key] = resid_from(pool.map(_job, [(x, stage, base)])[0], x)
        return cache[key]
    def jac(x):
        X = [np.array(x, float)] + [np.array(x, float) + H_FD * np.eye(n)[i] for i in range(n)]
        R = [resid_from(f, xx) for f, xx in zip(pool.map(_job, [(xx, stage, base) for xx in X], chunksize=1), X)]
        return np.column_stack([(R[i + 1] - R[0]) / H_FD for i in range(n)])
    from scipy.optimize import least_squares
    t0 = time.time()
    sol = least_squares(fun, x0, jac=jac, bounds=(-BOUND, BOUND), method='trf', x_scale=1.0, max_nfev=MAX_NFEV, ftol=1e-4, xtol=1e-3, gtol=1e-6)
    J = jac(sol.x); C = np.linalg.pinv(J.T @ J); sd = np.sqrt(np.clip(np.diag(C), 0, None))
    nd = len(rows)
    return dict(x=sol.x.tolist(), sd=sd.tolist(), cost=float(2 * sol.cost), chi2_data=float(np.sum(sol.fun[:nd] ** 2)), n_data=nd, nfev=int(sol.nfev),
                njev=int(sol.njev or 0), status=int(sol.status), message=str(sol.message), minutes=(time.time() - t0) / 60,
                singular_values=np.linalg.svd(J, compute_uv=False).tolist())

def heldout(fw, stage, x, base, obs_all, keep):
    f = feats(x, stage, base, fw); rows = [(p, k, None) for (p, k) in obs_all if not keep(p)]
    if not rows: return None
    r = I.residuals(f, obs_all, rows); return dict(n=len(rows), rms_whitened=float(np.sqrt(np.mean(r ** 2))))

def check():
    fw = I.Forward(SEED); m1, d2 = truth(); out = {}
    for st in (1, 2):
        f = feats(m1 if st == 1 else d2, st, m1, fw); out[st] = {f'{p[0]}>{p[1]}': {k: v for k, v in d.items()} for p, d in f.items()}
    if not os.path.exists(REF):
        json.dump(out, open(REF, 'w'), indent=1, default=float); print('reference written', REF); return
    R = json.load(open(REF)); worst = 0.0; nan_mismatch = 0
    for st in ('1', '2'):
        for p, d in R[st].items():
            for k, v in d.items():
                w = out[int(st)][p][k]
                if (v is None or not np.isfinite(v)) != (w is None or not np.isfinite(w)): nan_mismatch += 1; continue
                if v is not None and np.isfinite(v): worst = max(worst, abs(w - v) if k != 'dp_end' else abs(w - v) / max(abs(v), 1e-12))
    print('max abs diff (log units; dp relative)', worst, 'fit-availability mismatches', nan_mismatch)
    print('PASS' if worst < 1e-3 and nan_mismatch == 0 else 'FAIL: do not start the runs; report these lines')

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--check', action='store_true'); ap.add_argument('--stage', type=int); ap.add_argument('--np', type=int, default=6)
    ap.add_argument('--variants', default='A_all36,B_holdPRP'); ap.add_argument('--max-nfev', type=int, default=MAX_NFEV); ap.add_argument('--out', default=None)
    a = ap.parse_args(); MAX_NFEV = a.max_nfev
    if a.out: OUT = os.path.join(HERE, 'out', a.out); assert 'smoke' in a.out, 'alternative output folders are for smoke tests only'
    if a.check: check(); sys.exit()
    os.makedirs(OUT, exist_ok=True); LOG = open(os.path.join(HERE, 'run_inv1_twin.log'), 'a')
    def say(s): print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
    say(f'start {time.ctime()} stage {a.stage} np {a.np} python {sys.version.split()[0]} numpy {np.__version__}')
    fw = I.Forward(SEED); m1, d2 = truth()
    tf = os.path.join(OUT, 'truth.json')
    if not os.path.exists(tf): json.dump(dict(names1=I.NAMES1, m1=m1.tolist(), names2=I.NAMES2, d2=d2.tolist(), seed=SEED, len_share=fw.len_share), open(tf, 'w'), indent=1)
    obs, dropped, _ = synth(fw, a.stage, m1, d2)
    say(f'synthetic stage {a.stage}: {len(obs)} observations, dropped (no Theis fit on the truth) {len(dropped)}')
    rng = np.random.default_rng(RNG_START + a.stage); n = len(I.NAMES1 if a.stage == 1 else I.NAMES2)
    starts = {'s0_prior_centre': np.zeros(n), 's1_prior_draw': np.clip(rng.normal(0, I.PRIOR_SD, n), -2, 2)}
    with Pool(a.np, initializer=_init) as pool:
        for vname in a.variants.split(','):
            keep = VARIANTS[vname]; base = None
            if a.stage == 2:
                c = [json.load(open(os.path.join(OUT, f'{vname}_stage1_{s}.json'))) for s in starts]
                base = np.array(min(c, key=lambda r: r['cost'])['x'])
            rows = [(p, k, sd) for (p, k), (_, sd) in obs.items() if keep(p)]
            for sname, x0 in starts.items():
                f = os.path.join(OUT, f'{vname}_stage{a.stage}_{sname}.json')
                if os.path.exists(f): say(f'{vname} stage {a.stage} {sname}: exists, skipped'); continue
                say(f'{vname} stage {a.stage} {sname}: {len(rows)} data, {n} unknowns ...')
                r = invert(pool, fw, a.stage, obs, rows, x0, base)
                r.update(variant=vname, stage=a.stage, start=sname, x0=x0.tolist(), names=I.NAMES1 if a.stage == 1 else I.NAMES2,
                         truth=(m1 if a.stage == 1 else d2).tolist(), base=None if base is None else base.tolist(), heldout=heldout(fw, a.stage, r['x'], base, obs, keep),
                         python=sys.version.split()[0], numpy=np.__version__)
                tmp = f + '.part'; json.dump(r, open(tmp, 'w'), indent=1); os.replace(tmp, f)
                say(f'{vname} stage {a.stage} {sname}: done in {r["minutes"]:.1f} min, cost {r["cost"]:.1f}, data chi2 {r["chi2_data"]:.1f} / {r["n_data"]}')
    say(f'ALL DONE stage {a.stage} {time.ctime()}')
