"""INV1 FIELD RUN (pre-registered in the Docs log on 7 Dec 2026, rev 364). Variant B: the 9 PRP-observed pairs are held out (predicted, never fitted).

  python run_inv1_field.py --check                 portability check (~10 s) against out/inv1_field_reference.json
  python run_inv1_field.py --part main1 --np 6     stage 1, 10 connected realisations 27, 31-36, 39-41 (8 starts on 27, 31; 2 on the others)
  python run_inv1_field.py --part main2 --np 6     stage 2 from the best stage-1 start of each realisation
  python run_inv1_field.py --part dd --np 6        check c1: double difference (all 10)
  python run_inv1_field.py --part indep --np 6     check c2: independent post-stimulation fit (all 10)
  python run_inv1_field.py --part priorC --np 6    check c3: stage 2 with the pre state free under N(m_hat, sd^2) (first 5 connected: 27, 31-34)
  python run_inv1_field.py --part floor --np 6     check c4: model-error floor 0.05 and 0.2, both stages (first 5 connected: 27, 31-34)
Resumable: finished inversions (one JSON each in out/inv1_field/) are skipped. Never overwrites a result file."""
import os, sys, json, time, pickle, argparse, numpy as np, pandas as pd
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import inv1_core as I

# amendment approved by the user 7 Dec 16:25 (Docs log rev 365-367): only CONNECTED realisations (<= 2 fitted pairs without a v11 response, pre),
# the first 10 of 27-50; 28, 29, 30, 37, 38 are split networks. Early set for R1 and the sensitivity checks = first 5.
SEEDS = [27, 31, 32, 33, 34, 35, 36, 39, 40, 41]; SEEDS_SENS = SEEDS[:5]; MULTI = {27: 8, 31: 8}; NSTART = 2; MAX_NORESP = 2
RNG_START = 20261210; H_FD = 0.05; BOUND = 3.0; MAX_NFEV = 30
OUT = os.path.join(HERE, 'out', 'inv1_field'); REF = os.path.join(HERE, 'out', 'inv1_field_reference.json')
DATA = os.path.join(HERE, '..', '..', 'data')
KEEP = lambda p: not p[1].startswith('prp')          # variant B
MLMIN = 1e-6 / 60.0

_FWS = {}
def fwd(seed):
    if seed not in _FWS: _FWS[seed] = I.Forward(seed)
    return _FWS[seed]

def model_feats(seed, mode, x, base=None):
    """mode: pre (x = 19 stage-1 unknowns) | post2 (base 19 + x = 18 changes) | postind (x = 19, post data) | c3 (x = 19 + 18, post)"""
    fw = fwd(seed); x = np.asarray(x, float); ne = I.NE
    if mode in ('pre', 'postind'): mT, mS, tun = x[:ne], x[ne:2 * ne], x[2 * ne]
    elif mode == 'post2': b = np.asarray(base, float); mT, mS, tun = b[:ne] + x[:ne], b[ne:2 * ne] + x[ne:2 * ne], b[2 * ne]
    else: mT, mS, tun = x[:ne] + x[2 * ne + 1:3 * ne + 1], x[ne:2 * ne] + x[3 * ne + 1:4 * ne + 1], x[2 * ne]
    post = mode != 'pre'
    return I.features(fw.simulate(mT, mS, tun, post), fw.F, post, fw.H, fw.m.fluid.rho_g)

def _job(a): return model_feats(*a)

def field_obs(post):
    """(pair, kind) -> (value, sigma_data) for all 36 pairs (both kept and held-out)"""
    F = pd.read_csv(os.path.join(DATA, 'cri_paired_D_v12.csv')); diag = pickle.load(open(os.path.join(DATA, 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
    camp = 'post' if post else 'pre'; Tc, Sc = ('T1', 'S1') if post else ('T0', 'S0'); tec = 'te_post' if post else 'te_pre'; qc = 'Qpost' if post else 'Qpre'
    obs = {}
    for (p, k, sd) in I.data_layout(F, post, set(zip(F.source, F.obs))):
        r = F[(F.source == p[0]) & (F.obs == p[1])].iloc[0]
        if k == 'logT': obs[(p, k)] = (float(np.log10(r[Tc])), sd)
        elif k == 'logS': obs[(p, k)] = (float(np.log10(r[Sc])), sd)
        else:
            g = diag.get((f'{p[0]}-{p[1]}', camp))
            if g is None: continue
            tb, pb = np.asarray(g['tb'], float), np.asarray(g['pb'], float); ok = (tb > 0) & np.isfinite(pb)
            dpe = float(np.interp(np.log(float(r[tec])), np.log(tb[ok]), pb[ok]))
            if not dpe > 0: continue
            obs[(p, k)] = (float(np.log10(max(dpe, I.DP_MIN_KPA) / (float(r[qc]) * MLMIN))), float(I.dp_sigma_log(dpe)))
    return obs

def lsq(pool, jobs_of, resid_of, x0, lb=-BOUND, ub=BOUND):
    """least squares with a parallel forward-difference Jacobian. jobs_of(x) -> job tuple; resid_of(feats, x) -> whitened residuals"""
    from scipy.optimize import least_squares
    n = len(x0); cache = {}
    def fun(x):
        k = tuple(np.round(x, 12))
        if k not in cache: cache[k] = resid_of(pool.map(_job, [jobs_of(x)])[0], x)
        return cache[k]
    def jac(x):
        X = [np.array(x, float)] + [np.array(x, float) + H_FD * np.eye(n)[i] for i in range(n)]
        R = [resid_of(f, xx) for f, xx in zip(pool.map(_job, [jobs_of(xx) for xx in X], chunksize=1), X)]
        return np.column_stack([(R[i + 1] - R[0]) / H_FD for i in range(n)])
    t0 = time.time()
    s = least_squares(fun, x0, jac=jac, bounds=(lb, ub), method='trf', x_scale=1.0, max_nfev=MAX_NFEV, ftol=1e-4, xtol=1e-3, gtol=1e-6)
    J = jac(s.x); C = np.linalg.pinv(J.T @ J)
    return dict(x=s.x.tolist(), sd=np.sqrt(np.clip(np.diag(C), 0, None)).tolist(), cost=float(2 * s.cost), nfev=int(s.nfev), njev=int(s.njev or 0),
                status=int(s.status), message=str(s.message), minutes=(time.time() - t0) / 60, singular_values=np.linalg.svd(J, compute_uv=False).tolist()), s

def std_resid(obs, rows, prior_c, prior_sd):
    def r(f, x): return np.concatenate([I.residuals(f, obs, rows), (np.asarray(x) - prior_c) / prior_sd])
    return r

def rows_of(obs, keep): return [(p, k, sd) for (p, k), (_, sd) in obs.items() if keep(p)]

def evaluate(f, obs, rows):
    r = I.residuals(f, obs, rows) if rows else np.zeros(0); return dict(n=len(rows), chi2=float(np.sum(r ** 2)), rms_whitened=float(np.sqrt(np.mean(r ** 2))) if len(r) else None)

def save(fn, r):
    tmp = fn + '.part'; json.dump(r, open(tmp, 'w'), indent=1); os.replace(tmp, fn)

def best(prefix):
    import glob
    R = [json.load(open(f)) for f in glob.glob(os.path.join(OUT, prefix + '_*.json'))]
    return min(R, key=lambda r: r['cost']) if R else None

def starts(seed, n, k):
    rng = np.random.default_rng([RNG_START, seed, n]); out = {'s0_prior_centre': np.zeros(n)}
    for j in range(1, k): out[f's{j}_prior_draw'] = np.clip(rng.normal(0, I.PRIOR_SD, n), -2, 2)
    return out

def check():
    fw = fwd(27); out = {}
    for mode, x in (('pre', np.full(19, 0.2)), ('post2', np.full(18, -0.1))):
        f = model_feats(27, mode, x, np.full(19, 0.2)); out[mode] = {f'{p[0]}>{p[1]}': d for p, d in f.items()}
    out['field_pre'] = {f'{p[0]}>{p[1]}|{k}': v for (p, k), v in field_obs(False).items()}; out['field_post'] = {f'{p[0]}>{p[1]}|{k}': v for (p, k), v in field_obs(True).items()}
    if not os.path.exists(REF): json.dump(out, open(REF, 'w'), indent=1, default=float); print('reference written', REF); return
    R = json.load(open(REF)); worst = 0.0; bad = 0
    for m in ('pre', 'post2'):
        for p, d in R[m].items():
            for k, v in d.items():
                w = out[m][p][k]; fv, fw_ = v is not None and np.isfinite(v), w is not None and np.isfinite(w)
                if fv != fw_: bad += 1
                elif fv: worst = max(worst, abs(w - v) if k != 'dp_end' else abs(w - v) / max(abs(v), 1e-12))
    for m in ('field_pre', 'field_post'):
        if set(R[m]) != set(out[m]): bad += 1
        else: worst = max([worst] + [abs(out[m][k][0] - R[m][k][0]) for k in R[m]])
    print('max abs diff', worst, 'mismatches', bad); print('PASS' if worst < 1e-3 and bad == 0 else 'FAIL: do not start the runs; report these lines')

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--check', action='store_true'); ap.add_argument('--part'); ap.add_argument('--np', type=int, default=6)
    ap.add_argument('--seeds', default=None); ap.add_argument('--max-nfev', type=int, default=MAX_NFEV); ap.add_argument('--out', default=None)
    a = ap.parse_args(); MAX_NFEV = a.max_nfev
    if a.out: OUT = os.path.join(HERE, 'out', a.out); assert 'smoke' in a.out, 'alternative output folders are for smoke tests only'
    if a.check: check(); sys.exit()
    os.makedirs(OUT, exist_ok=True); LOG = open(os.path.join(HERE, 'run_inv1_field.log'), 'a')
    def say(s): print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
    say(f'start {time.ctime()} part {a.part} np {a.np} python {sys.version.split()[0]} numpy {np.__version__}')
    O1, O2 = field_obs(False), field_obs(True); R1, R2 = rows_of(O1, KEEP), rows_of(O2, KEEP); H1, H2 = rows_of(O1, lambda p: not KEEP(p)), rows_of(O2, lambda p: not KEEP(p))
    say(f'field data: pre {len(R1)} fitted / {len(H1)} held out; post {len(R2)} fitted / {len(H2)} held out')
    seeds = [int(s) for s in a.seeds.split(',')] if a.seeds else (SEEDS_SENS if a.part in ('priorC', 'floor') else SEEDS)
    n1, n2 = len(I.NAMES1), len(I.NAMES2)
    with Pool(a.np) as pool:
        for sd in seeds * (2 if a.part == 'floor' else 1):   # floor: second pass runs stage 2 from the stage-1 result
            # v11 baseline (no inversion): held-out and fitted misfit, stored once per realisation
            fb = os.path.join(OUT, f'baseline_r{sd}.json')
            if not os.path.exists(fb):
                f1 = pool.map(_job, [(sd, 'pre', np.zeros(n1))])[0]; f2 = pool.map(_job, [(sd, 'post2', np.zeros(n2), np.zeros(n1))])[0]
                nr = int(sum(1 for (p, k, _) in R1 if k == 'logdp' and f1[p]['dp_end'] < I.DP_MIN_KPA))
                save(fb, dict(seed=sd, pre_fit=evaluate(f1, O1, R1), pre_heldout=evaluate(f1, O1, H1), post_fit=evaluate(f2, O2, R2), post_heldout=evaluate(f2, O2, H2), len_share=fwd(sd).len_share,
                              no_response_pre=nr, admissible=nr <= MAX_NORESP))
            if not json.load(open(fb)).get('admissible', True): say(f'r{sd}: NOT admissible (split network), skipped'); continue
            jobs = []
            if a.part == 'main1':
                for sn, x0 in starts(sd, n1, MULTI.get(sd, NSTART)).items(): jobs.append((f'main1_r{sd}_{sn}', 'pre', x0, None, O1, R1, H1, I.SIG_FLOOR_MODEL))
            elif a.part in ('main2', 'dd', 'indep', 'priorC'):
                b1 = best(f'main1_r{sd}')
                if b1 is None: say(f'r{sd}: stage 1 missing, run --part main1 first'); continue
                base = np.array(b1['x'])
                if a.part == 'main2':
                    for sn, x0 in starts(sd, n2, MULTI.get(sd, NSTART)).items(): jobs.append((f'main2_r{sd}_{sn}', 'post2', x0, base, O2, R2, H2, I.SIG_FLOOR_MODEL))
                elif a.part == 'indep': jobs.append((f'indep_r{sd}_s0', 'postind', np.zeros(n1), None, O2, R2, H2, I.SIG_FLOOR_MODEL))
                elif a.part == 'dd': jobs.append((f'dd_r{sd}_s0', 'dd', np.zeros(n2), base, None, None, None, I.SIG_FLOOR_MODEL))
                else: jobs.append((f'priorC_r{sd}_s0', 'c3', np.r_[base, np.zeros(n2)], base, O2, R2, H2, I.SIG_FLOOR_MODEL))
            elif a.part == 'floor':
                for fl in (0.05, 0.2):
                    tag = f'floor{fl:g}'.replace('.', 'p')
                    if not os.path.exists(os.path.join(OUT, f'{tag}1_r{sd}_s0.json')): jobs.append((f'{tag}1_r{sd}_s0', 'pre', np.zeros(n1), None, O1, R1, H1, fl))
                    else:
                        b = np.array(json.load(open(os.path.join(OUT, f'{tag}1_r{sd}_s0.json')))['x']); jobs.append((f'{tag}2_r{sd}_s0', 'post2', np.zeros(n2), b, O2, R2, H2, fl))
            for name, mode, x0, base, O, R, Hh, floor in jobs:
                fn = os.path.join(OUT, name + '.json')
                if os.path.exists(fn): say(f'{name}: exists, skipped'); continue
                I.SIG_FLOOR_MODEL = floor
                if mode == 'dd':
                    fpre = pool.map(_job, [(sd, 'pre', base)])[0]; rows = [(p, k, None) for (p, k) in O2 if (p, k) in O1 and KEEP(p)]
                    def resid(f, x, fpre=fpre, rows=rows):
                        r = []
                        for p, k, _ in rows:
                            y = O2[(p, k)][0] - O1[(p, k)][0]; s_ = np.sqrt(O2[(p, k)][1] ** 2 + O1[(p, k)][1] ** 2 + I.SIG_FLOOR_MODEL ** 2)
                            v = f[p][k] - fpre[p][k]; r.append((v - y) / s_ if np.isfinite(v) else I.FAIL_RESID_LOG / s_)
                        return np.concatenate([r, np.asarray(x) / I.PRIOR_SD])
                    res, s = lsq(pool, lambda x, base=base: (sd, 'post2', x, base), resid, x0); res.update(n_data=len(rows), heldout=None, fitted=None)
                else:
                    if mode == 'c3':
                        sd1 = np.maximum(np.array(best(f'main1_r{sd}')['sd']), 0.05); pc = np.r_[base, np.zeros(n2)]; ps = np.r_[sd1, np.full(n2, I.PRIOR_SD)]
                        lb = np.r_[np.full(n1, -BOUND), np.full(n2, -BOUND)]; ub = -lb; jobs_of = lambda x: (sd, 'c3', x)
                    else:
                        pc = np.zeros(len(x0)); ps = I.PRIOR_SD; lb, ub = -BOUND, BOUND; jobs_of = (lambda x, base=base, mode=mode: (sd, mode, x, base))
                    res, s = lsq(pool, jobs_of, std_resid(O, R, pc, ps), x0, lb, ub)
                    fx = pool.map(_job, [jobs_of(np.array(res['x']))])[0]; res.update(n_data=len(R), fitted=evaluate(fx, O, R), heldout=evaluate(fx, O, Hh),
                                                                                  features={f'{p[0]}>{p[1]}': d for p, d in fx.items()})
                I.SIG_FLOOR_MODEL = 0.1
                res.update(name=name, seed=sd, mode=mode, part=a.part, floor=floor, x0=np.asarray(x0).tolist(), base=None if base is None else np.asarray(base).tolist(),
                           names=(I.NAMES1 if mode in ('pre', 'postind') else I.NAMES2 if mode in ('post2', 'dd') else I.NAMES1 + I.NAMES2), python=sys.version.split()[0], numpy=np.__version__)
                save(fn, res); say(f'{name}: done in {res["minutes"]:.1f} min, cost {res["cost"]:.1f}, n data {res["n_data"]}, status {res["status"]}')
    say(f'ALL DONE part {a.part} {time.ctime()}')
