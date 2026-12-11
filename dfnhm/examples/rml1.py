"""RML1: randomised maximum likelihood for the INV1 stage-2 change (pre-registered in the Docs log 11 Dec 2026 19:15; approved by Bernard
19:17 with the default choices). Stage 2 only: pre state fixed at the stage-1 best fit (stage-1 uncertainty not sampled).

Refit k of network s:
  perturbed data   y*_i = y_i + e_i, e_i = s_chi * sigma_i * (sqrt(1 - rho) z_i + sqrt(rho) z_block(i)),
                   sigma_i = hypot(sigma_data_i, SIG_FLOOR_MODEL) as in INV1, s_chi = sqrt(chi2_fitted / n_fitted) of the network's best main2 fit,
                   blocks = (source, feature kind), rho = one-way ANOVA intraclass correlation of the best-fit whitened residuals over blocks,
                   pooled over the 4 networks; rho < 0.1 -> 0 (no shared part)
  perturbed prior  m* ~ N(0, PRIOR_SD^2) per element
  objective        sum((g(x) - y*) / (s_chi sigma))^2 + sum(((x - m*) / PRIOR_SD)^2)   (consistent RML: the inflated data covariance is used in
                   both the perturbation and the objective; this and the total-variance-preserving split of e are implementation choices fixed
                   here before any run)
  fit              scipy least_squares TRF from the network's best main2 x, bounds +-3, max_nfev 60, ftol 1e-4, xtol 1e-3, gtol 1e-6,
                   finite-difference Jacobian with H_FD = 0.05 (forward, or central after the check below)
  rejection        a refit that stops at max_nfev (status 0) is rejected and counted; > 20 % rejected -> network UNRELIABLE
Jacobian check     phase A: refits k = 0..4 of each network are run with forward AND central differences on the same perturbation; if any element
                   of any pair differs by > 0.1 log, central differences are used for all (phase B reruns nothing from phase A of the chosen variant)
Networks           the 4 of the 14 primary INV1 networks ranked 1, 5, 10 and 14 by their best main2 S3.1 dlogT; N = 30 refits each.
Twin               the network ranked 7: truth = its best main2 x; synthetic data = g(truth) + one draw of the same error model; 30 RML refits;
                   coverage check: the 10-90 % RML interval covers the truth for >= 70 % of the 18 elements, else intervals are 'approximate'.
Readings (pre-registered): an element or principal combination of the pooled samples (4 networks, equal weights) is RESOLVED if its pooled SD
  <= 0.3, and its CHANGE IS CLEAR if in addition its 10-90 % range excludes 0.
Usage: python rml1.py --phase A|B|twin|summary|all --np N   (outputs out/rml1/, never overwritten; existing refits are skipped, so a crashed
run can be restarted; summary -> figures_out/rml1_summary.json, refuses to overwrite)"""
import os, sys, json, time, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import run_inv1_field as RF, inv1_core as I
OUT = os.path.join(HERE, 'out', 'rml1'); SUM = os.path.join(HERE, 'figures_out', 'rml1_summary.json')
PRIMARY = [27, 31, 32, 33, 35, 36, 39, 40, 41, 43, 45, 46, 47, 49]
N_REFIT = 30; N_CHECK = 5; MAX_NFEV = 60; H_FD = RF.H_FD; BOUND = RF.BOUND; RHO_MIN = 0.1; JAC_TOL = 0.1; SEED0 = 20261212


def s31_index():
    return [i for i, n in enumerate(I.NAMES2) if 'S3.1' in n and 'T' in n.split('S3.1')[0]][0]


def pick_networks():
    j = s31_index(); v = {s: RF.best(f'main2_r{s}')['x'][j] for s in PRIMARY}
    order = sorted(PRIMARY, key=lambda s: (v[s], s))
    return [order[r - 1] for r in (1, 5, 10, 14)], order[7 - 1], {s: v[s] for s in order}


def setup(seed):
    b1, b2 = RF.best(f'main1_r{seed}'), RF.best(f'main2_r{seed}')
    O2 = RF.field_obs(True); R2 = RF.rows_of(O2, RF.KEEP)
    return dict(base=np.array(b1['x']), x_best=np.array(b2['x']), O=O2, R=R2, s_chi=float(np.sqrt(b2['fitted']['chi2'] / b2['fitted']['n'])),
                feats={tuple(k.split('>')): d for k, d in b2['features'].items()})


def sig(O, R): return np.array([np.hypot(O[(p, k)][1], I.SIG_FLOOR_MODEL) for p, k, _ in R])
def blocks(R):
    keys = sorted({(p[0], k) for p, k, _ in R}); idx = {b: i for i, b in enumerate(keys)}
    return np.array([idx[(p[0], k)] for p, k, _ in R]), len(keys)


def estimate_rho(nets):
    """one-way ANOVA ICC(1) of the best-fit whitened residuals over (source, kind) blocks, pooled over networks (blocks per network kept apart)"""
    groups = []
    for s in nets:
        S = setup(s); r = I.residuals(S['feats'], S['O'], S['R']); b, nb = blocks(S['R'])
        groups += [r[b == i] for i in range(nb) if np.sum(b == i) >= 2]
    k = np.array([len(g) for g in groups]); N = k.sum(); a = len(groups); gm = np.concatenate(groups).mean()
    msb = sum(len(g) * (g.mean() - gm) ** 2 for g in groups) / (a - 1); msw = sum(((g - g.mean()) ** 2).sum() for g in groups) / (N - a)
    k0 = (N - (k ** 2).sum() / N) / (a - 1); icc = (msb - msw) / (msb + (k0 - 1) * msw)
    return float(icc), int(a), int(N)


def perturbation(S, rho, seed, k, synthetic=None):
    rng = np.random.default_rng([SEED0, seed, k]); R, O = S['R'], S['O']; sg = sig(O, R); b, nb = blocks(R)
    zi = rng.standard_normal(len(R)); zb = rng.standard_normal(nb); e = S['s_chi'] * sg * (np.sqrt(1 - rho) * zi + np.sqrt(rho) * zb[b])
    base_obs = synthetic if synthetic is not None else O
    Ostar = dict(O); Ostar.update({(p, kk): (base_obs[(p, kk)][0] + e[i], O[(p, kk)][1]) for i, (p, kk, _) in enumerate(R)})
    mstar = rng.normal(0, I.PRIOR_SD, len(I.NAMES2))
    return Ostar, mstar


def refit(job):
    seed, k, jacmode, rho, tag, synth = job
    fn = os.path.join(OUT, f'{tag}_r{seed}_k{k:02d}_{jacmode}.json')
    if os.path.exists(fn): return fn
    from scipy.optimize import least_squares
    S = setup(seed); base = S['base']; R = S['R']; sc = S['s_chi']
    syn = None
    if synth is not None: syn = {tuple(kk.split('|')[0].split('>')) + (kk.split('|')[1],): v for kk, v in synth.items()}
    syn_obs = None if syn is None else {((a, b_), kd): (v, S['O'][((a, b_), kd)][1]) for (a, b_, kd), v in syn.items()}
    Ostar, mstar = perturbation(S, rho, seed, k, syn_obs)
    cache = {}
    def g(x):
        key = tuple(np.round(x, 12))
        if key not in cache: cache[key] = RF.model_feats(seed, 'post2', x, base)
        return cache[key]
    def fun(x): return np.concatenate([I.residuals(g(x), Ostar, R) / sc, (x - mstar) / I.PRIOR_SD])
    def jac(x):
        n = len(x); f0 = fun(x); J = np.empty((len(f0), n))
        for i in range(n):
            e = np.zeros(n); e[i] = H_FD
            J[:, i] = (fun(x + e) - f0) / H_FD if jacmode == 'fwd' else (fun(x + e) - fun(x - e)) / (2 * H_FD)
        return J
    t0 = time.time(); x0 = np.clip(S['x_best'], -BOUND + 1e-9, BOUND - 1e-9)
    s = least_squares(fun, x0, jac=jac, bounds=(-BOUND, BOUND), method='trf', x_scale=1.0, max_nfev=MAX_NFEV, ftol=1e-4, xtol=1e-3, gtol=1e-6)
    res = dict(seed=seed, k=k, tag=tag, jac=jacmode, rho=rho, s_chi=sc, x=s.x.tolist(), cost=float(2 * s.cost), status=int(s.status),
               rejected=bool(s.status == 0), nfev=int(s.nfev), njev=int(s.njev or 0), minutes=(time.time() - t0) / 60, names=I.NAMES2,
               x_best=S['x_best'].tolist(), mstar=mstar.tolist(), python=sys.version.split()[0], numpy=np.__version__)
    tmp = fn + '.part'; json.dump(res, open(tmp, 'w'), indent=1); os.replace(tmp, fn); return fn


def run_jobs(jobs, npr):
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); t0 = time.time()
    with Pool(npr) as p:
        for i, fn in enumerate(p.imap_unordered(refit, jobs, chunksize=1)):
            print(f'[{i + 1}/{len(jobs)}] {os.path.basename(fn)}  {(time.time() - t0) / 60:.1f} min', flush=True)


def plan():
    os.makedirs(OUT, exist_ok=True); fp = os.path.join(OUT, 'plan.json')
    if os.path.exists(fp): return json.load(open(fp))
    nets, twin, ranking = pick_networks(); rho, nblk, nres = estimate_rho(nets); rho_used = rho if rho >= RHO_MIN else 0.0
    P = dict(networks=nets, twin=twin, s31_ranking={str(k): v for k, v in ranking.items()}, rho_icc=rho, rho_used=rho_used, n_blocks=nblk, n_residuals=nres,
             s_chi={str(s): setup(s)['s_chi'] for s in nets + [twin]})
    json.dump(P, open(fp, 'x'), indent=1); print(json.dumps(P, indent=1)); return P


def jac_decision(P):
    fp = os.path.join(OUT, 'jacobian_check.json')
    if os.path.exists(fp): return json.load(open(fp))['mode']
    worst = 0.0; rows = []
    for s in P['networks']:
        for k in range(N_CHECK):
            a = json.load(open(os.path.join(OUT, f'main_r{s}_k{k:02d}_fwd.json'))); c = json.load(open(os.path.join(OUT, f'main_r{s}_k{k:02d}_ctr.json')))
            d = float(np.max(np.abs(np.array(a['x']) - np.array(c['x'])))); worst = max(worst, d); rows.append(dict(seed=s, k=k, max_abs_diff=d))
    mode = 'ctr' if worst > JAC_TOL else 'fwd'
    json.dump(dict(mode=mode, worst=worst, tol=JAC_TOL, rows=rows), open(fp, 'x'), indent=1); print('Jacobian check: worst', round(worst, 3), '->', mode); return mode


def twin_synth(P):
    fp = os.path.join(OUT, 'twin_truth.json')
    if os.path.exists(fp): return json.load(open(fp))
    s = P['twin']; S = setup(s); f = RF.model_feats(s, 'post2', S['x_best'], S['base'])
    rng = np.random.default_rng([SEED0, s, 999]); sg = sig(S['O'], S['R']); b, nb = blocks(S['R']); rho = P['rho_used']
    e = S['s_chi'] * sg * (np.sqrt(1 - rho) * rng.standard_normal(len(sg)) + np.sqrt(rho) * rng.standard_normal(nb)[b])
    synth = {f'{p[0]}>{p[1]}|{k}': float(f[p][k] + e[i]) for i, (p, k, _) in enumerate(S['R'])}
    T = dict(seed=s, truth=S['x_best'].tolist(), names=I.NAMES2, synthetic=synth); json.dump(T, open(fp, 'x'), indent=1); return T


def summary(P):
    assert not os.path.exists(SUM), f'{SUM} exists'
    mode = json.load(open(os.path.join(OUT, 'jacobian_check.json')))['mode']; names = I.NAMES2; out = dict(plan=P, jacobian=mode, networks={})
    pooled = []
    for s in P['networks']:
        R = [json.load(open(os.path.join(OUT, f'main_r{s}_k{k:02d}_{mode}.json'))) for k in range(N_REFIT)]
        ok = [r for r in R if not r['rejected']]; X = np.array([r['x'] for r in ok]); rej = 1 - len(ok) / len(R)
        out['networks'][str(s)] = dict(n=len(R), n_rejected=len(R) - len(ok), UNRELIABLE=bool(rej > 0.2), median_minutes=float(np.median([r['minutes'] for r in R])),
                                       median={n: float(v) for n, v in zip(names, np.median(X, 0))}, sd={n: float(v) for n, v in zip(names, X.std(0, ddof=1))})
        w = np.full(len(X), 1.0 / len(X)); pooled.append((X, w))
    X = np.vstack([x for x, _ in pooled]); W = np.concatenate([w for _, w in pooled]); W = W / W.sum()
    def wq(v, q): o = np.argsort(v); c = np.cumsum(W[o]); return float(v[o][np.searchsorted(c, q)])
    mu = W @ X; C = (X - mu).T @ np.diag(W) @ (X - mu) * len(X) / (len(X) - 1)
    el = {}
    for j, n in enumerate(names):
        sd = float(np.sqrt(C[j, j])); p10, p50, p90 = wq(X[:, j], .1), wq(X[:, j], .5), wq(X[:, j], .9)
        el[n] = dict(median=p50, p10=p10, p90=p90, sd=sd, RESOLVED=bool(sd <= 0.3), CHANGE_CLEAR=bool(sd <= 0.3 and (p10 > 0 or p90 < 0)))
    ev, V = np.linalg.eigh(C); o = np.argsort(ev); pcs = []
    for i in o:
        proj = X @ V[:, i]; sd = float(np.sqrt(max(ev[i], 0))); p10, p90 = wq(proj, .1), wq(proj, .9)
        top = sorted(zip(names, V[:, i]), key=lambda t: -abs(t[1]))[:4]
        pcs.append(dict(sd=sd, median=wq(proj, .5), p10=p10, p90=p90, RESOLVED=bool(sd <= 0.3), CHANGE_CLEAR=bool(sd <= 0.3 and (p10 > 0 or p90 < 0)),
                        top_loadings={a: round(float(b), 3) for a, b in top}))
    out['elements'] = el; out['principal_combinations'] = pcs
    out['counts'] = dict(elements_resolved=sum(e['RESOLVED'] for e in el.values()), elements_change_clear=sum(e['CHANGE_CLEAR'] for e in el.values()),
                         combinations_resolved=sum(p['RESOLVED'] for p in pcs), combinations_change_clear=sum(p['CHANGE_CLEAR'] for p in pcs))
    T = json.load(open(os.path.join(OUT, 'twin_truth.json'))); RT = [json.load(open(os.path.join(OUT, f'twin_r{T["seed"]}_k{k:02d}_{mode}.json'))) for k in range(N_REFIT)]
    XT = np.array([r['x'] for r in RT if not r['rejected']]); lo, hi = np.percentile(XT, 10, 0), np.percentile(XT, 90, 0); tr = np.array(T['truth'])
    cov = float(np.mean((tr >= lo) & (tr <= hi)))
    out['twin'] = dict(seed=T['seed'], n_ok=len(XT), coverage_80=cov, intervals='VALID' if cov >= 0.7 else 'APPROXIMATE',
                       per_element={n: dict(truth=float(t), p10=float(a), p90=float(b)) for n, t, a, b in zip(names, tr, lo, hi)})
    json.dump(out, open(SUM, 'x'), indent=1); print(json.dumps(dict(counts=out['counts'], twin={k: out['twin'][k] for k in ('coverage_80', 'intervals')},
                                                                    networks={s: {k: v for k, v in d.items() if k in ('n_rejected', 'UNRELIABLE')} for s, d in out['networks'].items()}), indent=1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--phase', default='all'); ap.add_argument('--np', type=int, default=2)
    ap.add_argument('--smoke', action='store_true', help='one refit, output to out/rml1_smoke (never used for results)')
    a = ap.parse_args()
    if a.smoke:
        OUT = os.path.join(HERE, 'out', 'rml1_smoke'); os.makedirs(OUT, exist_ok=True)
        nets, twin, _ = pick_networks(); t = time.time(); print('networks', nets, 'twin', twin)
        refit((nets[0], 99, 'fwd', 0.0, 'smoke', None)); print('smoke refit %.1f min' % ((time.time() - t) / 60)); sys.exit()
    P = plan(); rho = P['rho_used']
    if a.phase in ('A', 'all'):
        run_jobs([(s, k, j, rho, 'main', None) for s in P['networks'] for k in range(N_CHECK) for j in ('fwd', 'ctr')], a.np)
        mode = jac_decision(P)
    if a.phase in ('B', 'all'):
        mode = jac_decision(P); run_jobs([(s, k, mode, rho, 'main', None) for s in P['networks'] for k in range(N_REFIT)], a.np)
    if a.phase in ('twin', 'all'):
        mode = jac_decision(P); T = twin_synth(P); run_jobs([(T['seed'], k, mode, rho, 'twin', T['synthetic']) for k in range(N_REFIT)], a.np)
    if a.phase in ('summary', 'all'): summary(P)
