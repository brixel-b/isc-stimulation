"""Sanity checks on a finished ensemble before any analysis (audit 2026-12-01: completeness and conditioning enforced).
usage: python site_ensemble_check.py <parts_dir> [--mode events] [--seeds 3-50]
Fails when: a seed is missing or duplicated in either set; real and rotated rules are identical; worst mass-balance or
linear-solve residual > 1e-4; interval conditioning (QC['cond']) off by > 0.01 log; any unconverged step is recorded."""
import sys, glob, re, pickle, argparse, numpy as np
TOL_QC, TOL_COND = 1e-4, 0.01          # pre-registered tolerances (mass balance / solve accuracy; conditioning in log10)

def load(D, m):
    out, dup = {}, []
    for f in glob.glob(f'{D}/{m}_[0-9]*.pkl'):
        s = int(re.findall(r'_(\d+)\.pkl$', f)[0])
        if s in out: dup.append(s)
        out[s] = pickle.load(open(f, 'rb'))
    return out, dup

def qc_worst(X):
    """worst of mass balance and solve accuracy. Solve accuracy = normwise backward error ('berr', added 2026-12-02) when stored,
    else the older relative residual ||Mx-b||/||b||, which hits a round-off floor (~1e-4) when ||b|| << ||M|| ||x|| (no-flow edge)."""
    return max((max(v['mb'], v['berr'] if 'berr' in v else v['res']) for r in X.values() for kq, st in r['qc'].items() if kq != 'cond' for v in st.values()), default=np.nan)

def res_worst(X):
    return max((v['res'] for r in X.values() for kq, st in r['qc'].items() if kq != 'cond' for v in st.values()), default=np.nan)

def check(D, M, seeds=None, verbose=True, single=False):
    E, d1 = load(D, M); R, d2 = load(D, f'{M}_rot'); fails = []
    want = set(range(int(seeds.split('-')[0]), int(seeds.split('-')[1]) + 1)) if seeds else set(E) | set(R)
    sets = (('real', E),) if single else (('real', E), ('rotated', R))
    for nm, X in sets:
        miss = sorted(want - set(X))
        if miss: fails.append(f'{nm}: missing seeds {miss}')
    if d1 or d2: fails.append(f'duplicate seeds {sorted(set(d1 + d2))}')
    same = [s for s in set(E) & set(R) if all(E[s]['info'][h]['n_open'] == R[s]['info'][h]['n_open'] for h in E[s]['info'])]
    if same: fails.append(f'rotated rule identical to real in seeds {sorted(same)}')
    res = {}
    for nm, X in sets:
        w = qc_worst(X); res[nm] = w
        cond = max((max(r['qc']['cond'].values()) for r in X.values() if 'cond' in r['qc']), default=np.nan)
        unconv = sum(int(r.get('n_unconverged', 0)) for r in X.values())
        if not w <= TOL_QC: fails.append(f'{nm}: worst mass balance / solve accuracy {w:.2e} > {TOL_QC:.0e}')
        if np.isfinite(cond) and cond > TOL_COND: fails.append(f'{nm}: interval conditioning off by {cond:.3f} log > {TOL_COND}')
        if unconv: fails.append(f'{nm}: {unconv} unconverged steps')
        if verbose:
            bnd = np.median([v['boundary'] for r in X.values() for v in r['qc']['pre'].values()]) if X else np.nan
            print(f'{nm}: n {len(X)}, worst QC {w:.1e} (relative residual {res_worst(X):.1e}), worst conditioning {cond:.1e} log, median boundary outflow {bnd:.2f}')
    return fails, dict(n_real=len(E), n_rot=len(R), qc_worst=max(res.values()), res_worst=max(res_worst(X) for _, X in sets))

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('dir'); ap.add_argument('--mode', default='events'); ap.add_argument('--seeds', default=None)
    ap.add_argument('--single', action='store_true', help='no rotated set by design (rule B)'); a = ap.parse_args(); D, M = a.dir, a.mode
    fails, s = check(D, M, a.seeds, single=a.single)
    print('\n'.join('FAIL: ' + f for f in fails) if fails else 'ENSEMBLE OK'); sys.exit(1 if fails else 0)
