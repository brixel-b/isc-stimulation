"""Compare feat27_time outputs: per feature p95/max |delta| vs the finest grid, status mismatches; sanity vs frozen r27.json (DT 12)."""
import json, sys, numpy as np
D = '/home/claude/audit_clone_20261228/audit/code_audit_20261228/feat27/'
FR = json.load(open('/home/claude/audit_clone_20261228/dfnhm/examples/out/scen_gk9_v26/v16u8/r27.json'))['states']
L = lambda st, dt, sc='trbdf2': json.load(open(f'{D}{st}_{sc}_dt{dt}.json'))
FEAT = ('log_ton', 'ton_on', 'logT', 'logS', 'n', 'log_dp_end')
def val(f, k):
    v = f.get(k)
    if v is None: return None
    if k == 'ton_on': return float(np.log10(v)) if np.isfinite(v) and v > 0 else ('inf' if v == np.inf else None)
    return float(v)
def cmp(A, B):
    r = {}
    for k in FEAT:
        d = []; mm = 0
        for p in A['feats']:
            a, b = val(A['feats'][p], k), val(B['feats'][p], k)
            if a is None and b is None: continue
            if isinstance(a, float) and isinstance(b, float): d.append(abs(a - b))
            elif a != b: mm += 1
        d = np.array(d); r[k] = dict(n=len(d), p95=float(np.percentile(d, 95)) if len(d) else None, max=float(d.max()) if len(d) else None, n_gt_002=int((d > 0.02).sum()), status_mismatch=mm)
    return r
res = {}
for st in ('pre', 'GK9o'):
    A12 = L(st, 12)
    # sanity: DT 12 equals the frozen r27.json state values
    fz = FR['pre' if st == 'pre' else 'GK9o']; dm = 0
    for p, f in A12['feats'].items():
        for k in ('log_ton', 'ton_on', 'logT', 'logS', 'n'):
            a, b = f.get(k), fz[p].get(k)
            if (a is None) != (b is None) or (a is not None and abs(a - b) > 1e-6 * max(1, abs(b))): dm += 1
    res[f'{st}_dt12_vs_frozen_mismatches'] = dm
    for a, b in ((12, 24), (24, 48), (48, 96), (12, 96)): res[f'{st}_{a}_vs_{b}'] = cmp(L(st, a), L(st, b))
    res[f'{st}_be12_vs_trbdf2_96'] = cmp(L(st, 12, 'be'), L(st, 96))
    # order of accuracy on raw dp at fixed check times that are on all grids
    errs = {}
    F96 = L(st, 96)['curves']
    for dt in (12, 24, 48):
        C = L(st, dt)['curves']; e = []
        for p, c in C.items():
            for t, x, y, og in zip(c['t'], c['dp'], F96[p]['dp'], c['on_grid']):
                if og and abs(y) > 1e-2 * max(abs(np.array(F96[p]['dp']))) and y > 0: e.append(abs(np.log10(x / y)))
        errs[dt] = float(np.percentile(e, 95))
    res[f'{st}_dp_p95_err_vs_96'] = errs
json.dump(res, open(sys.argv[1], 'x'), indent=1)
for k, v in res.items():
    if isinstance(v, dict) and 'log_ton' in v: print(k, {f: (None if x['p95'] is None else round(x['p95'], 4), None if x['max'] is None else round(x['max'], 3), x['n_gt_002'], x['status_mismatch'], x['n']) for f, x in v.items()})
    else: print(k, v)
