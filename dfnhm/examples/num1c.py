"""NUM1c: time-step convergence of the model features with a step-independent feature extraction (pre-registered 12 Dec 2026, before any
NUM1c output; Bernard approved 13:20).
Change (inv1_core.features, FEAT_GRID=fixed; unset = legacy, unchanged): the simulated curve is evaluated at fixed log-time points
(DF.NBIN = 20 per decade, bin centres, 1 s .. te) by PCHIP interpolation in log t, instead of averaging solver points per log bin.
Model: the NUM1b model (SITESEC=sitesec_v13, M14_EPS_LAMBDA=0.5) at the converged mesh SITE_DX 0.25; floor 1 cm; INV1 x1/x2 per network.
Variants: X0 DT 12, X1 DT 24, X2 DT 48, X3 DT 96 per decade; networks 27, 36, 46.
Readings (tolerance 0.02 log, p95 |delta| for logdp, logT, logS and the three changes; no fit-status mismatch):
  - primary: X2 vs X0 -> TIME PASS at DT 12.
  - production time step (pre-registered rule): the smallest DT in (12, 24, 48) whose comparison with 2xDT passes; if none, NONE (fix
    the fitting procedure before refits).
  python num1c.py run -> out/num1c/{X}_r{seed}.json     python num1c.py -> figures_out/num1c_summary.json"""
import os, sys, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import num1, num1b
OUT, SUM, SEEDS = os.path.join(HERE, 'out', 'num1c'), 'figures_out/num1c_summary.json', [27, 36, 46]
X = dict(X0_dt12=dict(SITE_DX='0.25', DT='12'), X1_dt24=dict(SITE_DX='0.25', DT='24'), X2_dt48=dict(SITE_DX='0.25', DT='48'), X3_dt96=dict(SITE_DX='0.25', DT='96'))
ENV = dict(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5', FEAT_GRID='fixed')


def run():
    os.makedirs(OUT, exist_ok=True)
    for x in X:
        for sd in SEEDS:
            fn = os.path.join(OUT, f'{x}_r{sd}.json'); assert not os.path.exists(fn), fn
            subprocess.run([sys.executable, __file__, 'child', x, str(sd), fn], check=True, env={**os.environ, **ENV}); print(x, sd, flush=True)


def child(x, sd, fn):
    num1.VAR[x] = X[x]; r = num1.child(x, sd); r['env'] = {k: os.environ.get(k) for k in ENV}
    assert not os.path.exists(fn); json.dump(r, open(fn, 'w'))


def summary():
    assert not os.path.exists(SUM)
    L = {x: {sd: json.load(open(os.path.join(OUT, f'{x}_r{sd}.json'))) for sd in SEEDS} for x in X}
    num1b.SEEDS = SEEDS; C = lambda a, b: num1b.compare(L[a], L[b])
    out = dict(primary_X2_vs_X0=C('X0_dt12', 'X2_dt48'), pairs=dict(dt12_vs_24=C('X0_dt12', 'X1_dt24'), dt24_vs_48=C('X1_dt24', 'X2_dt48'),
               dt48_vs_96=C('X2_dt48', 'X3_dt96')), qc_max_mass_error=max(q['rel_mass_error'] for x in L for r in L[x].values() for q in r['qc']))
    out['VERDICT'] = 'TIME PASS' if out['primary_X2_vs_X0']['converged'] else 'TIME FAIL'
    out['production_DT'] = next((d for d, k in ((12, 'dt12_vs_24'), (24, 'dt24_vs_48'), (48, 'dt48_vs_96')) if out['pairs'][k]['converged']), 'NONE')
    json.dump(out, open(SUM, 'w'), indent=1)
    sh = lambda c: {k: round(v['p95'], 3) for k, v in c['stats'].items()} | dict(mism=c['n_status_mismatch'])
    print(json.dumps(dict(VERDICT=out['VERDICT'], production_DT=out['production_DT'], X2_vs_X0=sh(out['primary_X2_vs_X0']),
                          **{k: sh(v) for k, v in out['pairs'].items()}, qc=out['qc_max_mass_error']), indent=1))


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'child': child(a[1], int(a[2]), a[3])
    elif a and a[0] == 'run': run()
    else: summary()
