"""NUM1d: time-step convergence with second-order time stepping (pre-registered 12 Dec 2026 before any NUM1d output; Bernard approved
option 1 at 13:44).
Change (dfnhm/model.py LinearTransient, TIME_SCHEME=trbdf2; unset = 'be', legacy, reproduced exactly): TR-BDF2, gamma = 2 - sqrt(2),
both stages on the matrix Aff + Cf/h (h = gamma dt / 2), one LU per distinct dt; scheme-consistent discrete mass balance in
run_mass / dfnhm.qc.transient_qc. Pre-test (12 Dec, network 27, inj1p1, observer curves where dp > 1 % of final): p95 |dlog dp| between
successive doublings 6..96 steps/decade: BE 0.137 / 0.084 / 0.047 / 0.025 (first order), TR-BDF2 0.0039 / 0.0012 / 0.0002 / 0.0001.
Model: as NUM1c (sitesec_v13, M14_EPS_LAMBDA 0.5, SITE_DX 0.25, FEAT_GRID fixed), + TIME_SCHEME trbdf2. Networks 27, 36, 46.
Variants: Y0 DT 12, Y1 DT 24, Y2 DT 48; Y3 DT 24 at SITE_DX 0.125 (descriptive mesh re-check with the new scheme).
Readings (tolerance 0.02 log, p95 |delta| for logdp, logT, logS and the three changes; no fit-status mismatch):
  - primary: Y2 vs Y0 -> TIME PASS at DT 12.
  - production time step: the smallest DT in (12, 24) whose comparison with 2xDT passes; else NONE.
  python num1d.py run -> out/num1d/{Y}_r{seed}.json     python num1d.py -> figures_out/num1d_summary.json"""
import os, sys, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import num1, num1b
OUT, SUM, SEEDS = os.path.join(HERE, 'out', 'num1d'), 'figures_out/num1d_summary.json', [27, 36, 46]
Y = dict(Y0_dt12=dict(SITE_DX='0.25', DT='12'), Y1_dt24=dict(SITE_DX='0.25', DT='24'), Y2_dt48=dict(SITE_DX='0.25', DT='48'),
         Y3_dx0125_dt24=dict(SITE_DX='0.125', DT='24'))
ENV = dict(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5', FEAT_GRID='fixed', TIME_SCHEME='trbdf2')


def run():
    os.makedirs(OUT, exist_ok=True)
    for y in Y:
        for sd in SEEDS:
            fn = os.path.join(OUT, f'{y}_r{sd}.json'); assert not os.path.exists(fn), fn
            subprocess.run([sys.executable, __file__, 'child', y, str(sd), fn], check=True, env={**os.environ, **ENV}); print(y, sd, flush=True)


def child(y, sd, fn):
    num1.VAR[y] = Y[y]; r = num1.child(y, sd); r['env'] = {k: os.environ.get(k) for k in ENV}
    assert not os.path.exists(fn); json.dump(r, open(fn, 'w'))


def summary():
    assert not os.path.exists(SUM)
    L = {y: {sd: json.load(open(os.path.join(OUT, f'{y}_r{sd}.json'))) for sd in SEEDS} for y in Y}
    num1b.SEEDS = SEEDS; C = lambda a, b: num1b.compare(L[a], L[b])
    out = dict(primary_Y2_vs_Y0=C('Y0_dt12', 'Y2_dt48'), pairs=dict(dt12_vs_24=C('Y0_dt12', 'Y1_dt24'), dt24_vs_48=C('Y1_dt24', 'Y2_dt48')),
               descriptive_mesh_dx0125_vs_025_dt24=C('Y1_dt24', 'Y3_dx0125_dt24'),
               qc_max_mass_error=max(q['rel_mass_error'] for y in L for r in L[y].values() for q in r['qc']),
               minutes={y: sum(L[y][s]['minutes'] for s in SEEDS) / 3 for y in Y})
    out['VERDICT'] = 'TIME PASS' if out['primary_Y2_vs_Y0']['converged'] else 'TIME FAIL'
    out['production_DT'] = next((d for d, k in ((12, 'dt12_vs_24'), (24, 'dt24_vs_48')) if out['pairs'][k]['converged']), 'NONE')
    json.dump(out, open(SUM, 'w'), indent=1)
    sh = lambda c: {k: round(v['p95'], 3) for k, v in c['stats'].items()} | dict(mism=c['n_status_mismatch'])
    print(json.dumps(dict(VERDICT=out['VERDICT'], production_DT=out['production_DT'], Y2_vs_Y0=sh(out['primary_Y2_vs_Y0']),
                          **{k: sh(v) for k, v in out['pairs'].items()}, mesh=sh(out['descriptive_mesh_dx0125_vs_025_dt24']),
                          qc=out['qc_max_mass_error'], minutes=out['minutes']), indent=1))


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'child': child(a[1], int(a[2]), a[3])
    elif a and a[0] == 'run': run()
    else: summary()
