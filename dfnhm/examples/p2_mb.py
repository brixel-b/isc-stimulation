"""PHASE 2b on corrected v13 (M-B): sitesec_v15 with GEN=v13, SEALED_IMP=0, IV_COND=shifted, IV_NEAREST=1, calibration A2 Phase 2a (F +2.0, H 20 m, point source).
Amendment A2 (tag v15-A2-prereg-20261213): identical to p2_baseline.py except the model environment, calibration file, output folder,
summary and portability reference. Original docstring follows.
"""
"""PHASE 2 - baseline inversion against PRE-stimulation data (pre-registered 12 Dec 2026, before any phase-2 output; Bernard 18:19-18:22:
study architecture 1) field observations -> hypotheses, 2) pre-stimulation inversion -> baseline network + connectivity metrics,
3) step-by-step mechanistic reconstruction; the stage-2 change inversion is demoted to a supplementary negative result (RML1)).

Model (frozen v13, no further tuning): sitesec_v13 (M14 scatter on 0.5 m bins), SITE_DX 0.25, TIME_SCHEME trbdf2, FEAT_GRID fixed,
v13 calibration (shift +3.5, H 5 m, point source), tunnel boundary B0 (BC1).
Fit: INV1 stage 1 unchanged in form (19 unknowns: log T and log S multipliers of the 9 elements + tunnel; prior N(0, 1); bounds +-3;
TRF, MAX_NFEV 30; field features logT, logS, logdp; variant B = the 9 PRP-observed pairs held out, predicted only), with ONE change:
  model-error floor SIG_FLOOR_MODEL = 0.35 log (was 0.1): the size of the structured residuals of the frozen model against the field
  curves (v13_curve_residuals_1, median RMS 0.38-0.76 log) - an honest error model instead of further tuning.
Realisations: the first 10 ADMISSIBLE of 27-50 under v13 (admissible = <= 2 fitted pairs without a model response at the prior centre,
the INV1 rule). Starts: 8 on the first two, 2 on the others (prior centre + prior draws, INV1 scheme).
Uncertainty (RML, as RML1 but stage 1): first 4 admissible realisations, 10 samples each: data perturbed by s_chi x sigma x N(0,1)
(s_chi = sqrt(chi2 / n) of that realisation's best fit, >= 1), prior centre perturbed N(0, 1), refit from the best fit with a
CENTRAL-difference Jacobian (RML1 Jacobian check). Twin validity: network 47, synthetic data from a known truth (legacy INV1 x1 of 47)
+ noise, 10 RML samples; VALID if the 80 % intervals cover >= 70 % of the 19 true values.
Readings (pre-registered): per element, pooled RML median, p10-p90, SD; RESOLVED if SD <= 0.3 (RML1 rule); principal combinations
likewise; fitted and held-out whitened RMS per realisation. Connectivity metrics on the baseline are a separate pre-registration (P2M).
Parts:  --part check | select | fit | rml | twin | summary   (check: portability gate vs out/p2_baseline_reference.json, must PASS)   [--np N]     resumable; never overwrites a result file
Outputs: out/p2_baseline/*.json, figures_out/p2_baseline_summary.json"""
import os, sys, json, glob, time, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
os.environ.update(SITESEC='sitesec_v15', GEN='v13', SEALED_IMP='0', IV_COND='shifted', IV_NEAREST='1', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed',
                  CAL_FILE=os.path.join(HERE, 'out', 'concept_campaign', 'mb_calibration.json'), ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'}))
import run_inv1_field as R
I = R.I
OUT = os.path.join(HERE, 'out', 'p2_mb'); SUM = os.path.join(HERE, 'figures_out', 'p2_mb_summary.json')
FLOOR = 0.35; CAND = list(range(27, 51)); NADM = 10; NRML = 4; KRML = 10; TWIN = 47; H_FD = 0.05; MAX_NFEV = 30


def save(fn, r):
    assert not os.path.exists(fn), fn; tmp = fn + '.part'; json.dump(r, open(tmp, 'w'), indent=1); os.replace(tmp, fn)


def lsq_ctr(pool, jobs_of, resid_of, x0):
    """R.lsq with a central-difference Jacobian"""
    from scipy.optimize import least_squares
    n = len(x0); cache = {}
    def fun(x):
        k = tuple(np.round(x, 12))
        if k not in cache: cache[k] = resid_of(pool.map(R._job, [jobs_of(x)])[0], x)
        return cache[k]
    def jac(x):
        X = [np.array(x, float) + s * H_FD * np.eye(n)[i] for i in range(n) for s in (1, -1)]
        F = pool.map(R._job, [jobs_of(xx) for xx in X], chunksize=1); Rr = [resid_of(f, xx) for f, xx in zip(F, X)]
        return np.column_stack([(Rr[2 * i] - Rr[2 * i + 1]) / (2 * H_FD) for i in range(n)])
    t0 = time.time(); s = least_squares(fun, x0, jac=jac, bounds=(-R.BOUND, R.BOUND), method='trf', max_nfev=MAX_NFEV, ftol=1e-4, xtol=1e-3, gtol=1e-6)
    return dict(x=s.x.tolist(), cost=float(2 * s.cost), nfev=int(s.nfev), status=int(s.status), minutes=(time.time() - t0) / 60)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--part', required=True); ap.add_argument('--np', type=int, default=6); a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True); I.SIG_FLOOR_MODEL = FLOOR; R.OUT = OUT; R.MAX_NFEV = MAX_NFEV
    O1 = R.field_obs(False); R1 = R.rows_of(O1, R.KEEP); H1 = R.rows_of(O1, lambda p: not R.KEEP(p)); n1 = len(I.NAMES1)
    from multiprocessing import Pool
    sel_f = os.path.join(OUT, 'select.json')
    with Pool(a.np) as pool:
        if a.part == 'check':
            ref_f = os.path.join(HERE, 'out', 'p2_mb_reference.json'); f = pool.map(R._job, [(27, 'pre', np.full(n1, 0.2))])[0]
            cur = {f'{p[0]}>{p[1]}|{k}': v for p, d in f.items() for k, v in d.items()}
            if not os.path.exists(ref_f): json.dump(cur, open(ref_f, 'w'), indent=1); print('reference written'); return
            ref = json.load(open(ref_f)); bad = sum(np.isfinite(ref[k]) != np.isfinite(cur[k]) for k in ref)
            worst = max(abs(cur[k] - ref[k]) / (max(abs(ref[k]), 1e-12) if k.endswith('dp_end') else 1) for k in ref if np.isfinite(ref[k]) and np.isfinite(cur[k]))
            print('max diff', worst, 'mismatches', bad); print('PASS' if worst < 1e-3 and bad == 0 else 'FAIL: do not start; report these lines'); return
        if a.part == 'select':
            adm = []
            for sd in CAND:
                f = pool.map(R._job, [(sd, 'pre', np.zeros(n1))])[0]; nr = int(sum(1 for (p, k, _) in R1 if k == 'logdp' and f[p]['dp_end'] < I.DP_MIN_KPA))
                print(sd, 'no-response fitted pairs', nr, flush=True); adm += [sd] if nr <= R.MAX_NORESP else []
                if len(adm) == NADM: break
            save(sel_f, dict(admissible=adm, rule='<= 2 fitted pairs without response at the prior centre (INV1 rule), first 10 of 27-50')); return
        adm = json.load(open(sel_f))['admissible']
        if a.part == 'fit':
            for j, sd in enumerate(adm):
                for sn, x0 in R.starts(sd, n1, 8 if j < 2 else 2).items():
                    fn = os.path.join(OUT, f'fit_r{sd}_{sn}.json')
                    if os.path.exists(fn): continue
                    res, _ = R.lsq(pool, lambda x, sd=sd: (sd, 'pre', x, None), R.std_resid(O1, R1, np.zeros(n1), I.PRIOR_SD), x0)
                    fx = pool.map(R._job, [(sd, 'pre', np.array(res['x']))])[0]
                    res.update(seed=sd, start=sn, floor=FLOOR, fitted=R.evaluate(fx, O1, R1), heldout=R.evaluate(fx, O1, H1), names=I.NAMES1); save(fn, res)
                    print(f'fit r{sd} {sn}: cost {res["cost"]:.1f} heldout rms {res["heldout"]["rms_whitened"]}', flush=True)
        elif a.part in ('rml', 'twin'):
            seeds = adm[:NRML] if a.part == 'rml' else [TWIN]
            for sd in seeds:
                if a.part == 'rml':
                    b = min([json.load(open(f)) for f in glob.glob(os.path.join(OUT, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])
                    xb = np.array(b['x']); s_chi = max(1.0, np.sqrt(b['fitted']['chi2'] / b['fitted']['n'])); obs = O1
                else:
                    from adjoint_loc_v1 import load_state
                    xt = np.asarray(load_state(TWIN)[0], float); ft = pool.map(R._job, [(TWIN, 'pre', xt)])[0]; rng0 = np.random.default_rng([20261212, 47])
                    obs = {}
                    for (p, k), (y, sdat) in O1.items():
                        v = ft[p][k]
                        if np.isfinite(v): obs[(p, k)] = (float(v + np.hypot(sdat, FLOOR) * rng0.normal()), sdat)
                    xb = xt.copy(); s_chi = 1.0
                Rw = R.rows_of(obs, R.KEEP)
                for k in range(KRML):
                    fn = os.path.join(OUT, f'{a.part}_r{sd}_k{k:02d}.json')
                    if os.path.exists(fn): continue
                    rng = np.random.default_rng([20261212, sd, k]); pert = {}
                    for (p, kk), (y, sdat) in obs.items(): pert[(p, kk)] = (y + s_chi * np.hypot(sdat, FLOOR) * rng.normal(), sdat)
                    pc = rng.normal(0, I.PRIOR_SD, n1)
                    res = lsq_ctr(pool, lambda x, sd=sd: (sd, 'pre', x, None), R.std_resid(pert, Rw, pc, I.PRIOR_SD), xb)
                    res.update(seed=sd, k=k, s_chi=s_chi, prior_centre=pc.tolist(), names=I.NAMES1, truth=xb.tolist() if a.part == 'twin' else None); save(fn, res)
                    print(f'{a.part} r{sd} k{k}: cost {res["cost"]:.1f} {res["minutes"]:.1f} min', flush=True)
        elif a.part == 'summary':
            assert not os.path.exists(SUM)
            X = np.array([json.load(open(f))['x'] for f in sorted(glob.glob(os.path.join(OUT, 'rml_r*_k*.json')))])
            el = {n: dict(median=float(np.median(X[:, i])), p10=float(np.percentile(X[:, i], 10)), p90=float(np.percentile(X[:, i], 90)), sd=float(X[:, i].std()),
                          RESOLVED=bool(X[:, i].std() <= 0.3)) for i, n in enumerate(I.NAMES1)}
            ev, V = np.linalg.eigh(np.cov(X.T)); pcs = [dict(sd=float(np.sqrt(max(e, 0))), RESOLVED=bool(np.sqrt(max(e, 0)) <= 0.3),
                    top={I.NAMES1[j]: round(float(V[j, i]), 3) for j in np.argsort(-np.abs(V[:, i]))[:4]}) for i, e in enumerate(ev)]
            T = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(OUT, 'twin_r*_k*.json')))]; XT = np.array([t['x'] for t in T]); tr = np.array(T[0]['truth'])
            cov = float(np.mean((np.percentile(XT, 10, 0) <= tr) & (tr <= np.percentile(XT, 90, 0))))
            fits = {}
            for sd in adm:
                b = min([json.load(open(f)) for f in glob.glob(os.path.join(OUT, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])
                fits[str(sd)] = dict(cost=b['cost'], fitted_rms=b['fitted']['rms_whitened'], heldout_rms=b['heldout']['rms_whitened'], x=b['x'])
            out = dict(floor=FLOOR, admissible=adm, fits=fits, elements=el, principal=pcs, n_resolved=int(sum(e['RESOLVED'] for e in el.values())),
                       twin=dict(coverage_80=cov, VALID=bool(cov >= 0.7)), n_rml=len(X))
            json.dump(out, open(SUM, 'w'), indent=1); print(json.dumps(dict(n_resolved=out['n_resolved'], twin=out['twin'], admissible=adm), indent=1))


if __name__ == '__main__':
    main()
