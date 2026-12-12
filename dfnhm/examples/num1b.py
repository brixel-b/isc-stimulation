"""NUM1b: mesh convergence after making the M14 scatter mesh-independent (pre-registered 12 Dec 2026, before any NUM1b output;
Bernard approved option 1 at 12:59: fixed correlation length along each fracture, lambda = 0.5 m first, 1-2 m later as a sensitivity).

Model change (sitesec_v13.py, selected with SITESEC=sitesec_v13): M14_EPS_LAMBDA = 0.5 -> the M14 scatter (sigma 1.9 log10 background,
core sigma as before) is constant on 0.5 m arc-length bins along each fracture, seeded per (network, fracture); unset reproduces the
legacy per-segment draw exactly (checked: max |delta logdp| = 0 on network 27, PRE).
Pre-test (12 Dec, before tagging): per-fracture sub-cell resistance with lambda 0.5 differs between dx 0.5 and 0.25/0.125 by
p1-p99 -0.06..+0.07 / -0.08..+0.11 log (legacy: p5-p95 -1.6..+2.7).

Variants (num1.child, otherwise identical to NUM1 V0: DT 12, floor 1 cm; INV1 x1/x2 of each network):
  W0 dx 0.5    W1 dx 0.25    W2 dx 0.125        networks 27, 36, 46
Readings (as NUM1): mesh axis converged if W1 vs W0 has p95 |delta| <= 0.02 log for logdp, logT, logS and the three changes, and no
fit-status mismatch. Also reported (descriptive): W2 vs W1 (is the remaining difference shrinking?), and W0 vs NUM1 V0 (legacy field,
same parameters) = how far the lambda-0.5 field moves the fitted model away from the INV1 calibration.
Time axis (NUM1 FAIL in the Theis-fit features) is not addressed here (NUM1c, feature extraction on a fixed time grid).

  python num1b.py run   -> out/num1b/{W}_r{seed}.json      python num1b.py   -> figures_out/num1b_summary.json"""
import os, sys, json, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import num1
OUT, SUM, SEEDS = os.path.join(HERE, 'out', 'num1b'), 'figures_out/num1b_summary.json', [27, 36, 46]
W = dict(W0_dx05=dict(SITE_DX='0.5'), W1_dx025=dict(SITE_DX='0.25'), W2_dx0125=dict(SITE_DX='0.125'))
ENV = dict(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5')


def run():
    os.makedirs(OUT, exist_ok=True)
    for w in W:
        for sd in SEEDS:
            fn = os.path.join(OUT, f'{w}_r{sd}.json'); assert not os.path.exists(fn), fn
            subprocess.run([sys.executable, __file__, 'child', w, str(sd), fn], check=True, env={**os.environ, **ENV}); print(w, sd, flush=True)


def child(w, sd, fn):
    num1.VAR[w] = W[w]; r = num1.child(w, sd); r['env'] = {k: os.environ.get(k) for k in ENV}
    assert not os.path.exists(fn); json.dump(r, open(fn, 'w'))


def compare(A, B):
    d = {k: [] for k in num1.FEAT + tuple('d' + f for f in num1.FEAT)}; mm = 0
    for sd in SEEDS:
        a, b = A[sd]['feat'], B[sd]['feat']
        for p in a['PRE']:
            for f in num1.FEAT:
                a0, a1, b0, b1 = a['PRE'][p][f], a['POST'][p][f], b['PRE'][p][f], b['POST'][p][f]
                for x, y in ((a0, b0), (a1, b1)):
                    if np.isfinite(x) and np.isfinite(y): d[f].append(abs(y - x))
                    elif np.isfinite(x) != np.isfinite(y): mm += 1
                if all(np.isfinite([a0, a1, b0, b1])): d['d' + f].append(abs((b1 - b0) - (a1 - a0)))
    st = {k: dict(p95=float(np.percentile(v, 95)), median=float(np.median(v)), max=float(np.max(v))) for k, v in d.items()}
    return dict(stats=st, n_status_mismatch=mm, converged=bool(mm == 0 and all(x['p95'] <= num1.TOL for x in st.values())))


def summary():
    assert not os.path.exists(SUM)
    L = {w: {sd: json.load(open(os.path.join(OUT, f'{w}_r{sd}.json'))) for sd in SEEDS} for w in W}
    V0 = {sd: json.load(open(os.path.join(num1.OUT, f'V0_base_r{sd}.json'))) for sd in SEEDS}
    out = dict(mesh_W1_vs_W0=compare(L['W0_dx05'], L['W1_dx025']), descriptive=dict(W2_vs_W1=compare(L['W1_dx025'], L['W2_dx0125']),
               W0_vs_legacy_V0=compare(V0, L['W0_dx05'])), qc_max_mass_error=max(q['rel_mass_error'] for w in L for r in L[w].values() for q in r['qc']))
    out['VERDICT'] = 'MESH PASS' if out['mesh_W1_vs_W0']['converged'] else 'MESH FAIL'
    json.dump(out, open(SUM, 'w'), indent=1)
    sh = lambda c: {k: round(v['p95'], 3) for k, v in c['stats'].items()} | dict(mism=c['n_status_mismatch'])
    print(json.dumps(dict(VERDICT=out['VERDICT'], W1_vs_W0=sh(out['mesh_W1_vs_W0']), W2_vs_W1=sh(out['descriptive']['W2_vs_W1']),
                          W0_vs_legacy=sh(out['descriptive']['W0_vs_legacy_V0']), qc=out['qc_max_mass_error']), indent=1))


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'child': child(a[1], int(a[2]), a[3])
    elif a and a[0] == 'run': run()
    else: summary()
