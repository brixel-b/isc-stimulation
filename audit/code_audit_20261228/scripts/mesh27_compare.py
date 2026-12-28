"""Compare pre' and K9o features of network 27 at SITE_DX 0.5 / 0.25 / 0.125 (scen_v26 audit copy runs)."""
import json, sys, numpy as np
D = '/home/claude/audit_clone_20261228/audit/code_audit_20261228/mesh27/'
R = {dx: json.load(open(f'{D}dx{dx}/v16u8/r27.json')) for dx in ('0.5', '0.25', '0.125')}
N = {dx: len(np.load(f'{D}dx{dx}/v16u8/seg_27.npz')['seg_i']) for dx in R}
out = dict(n_seg=N, k9={dx: {h: (v['target'], round(v.get('gain', 0), 3), round(v.get('sealed_len', 0), 2)) for h, v in R[dx]['seal']['k9'].items()} for dx in R}, opened={dx: R[dx]['opened_length'] for dx in R})
def val(f, k):
    v = f.get(k)
    if v is None: return None
    if k == 'ton_on': return float(np.log10(v)) if np.isfinite(v) and v > 0 else 'inf'
    return float(v)
def cmp(a, b, st):
    A, B = R[a]['states'][st], R[b]['states'][st]; r = {}
    for k in ('log_ton', 'ton_on', 'logT', 'logS', 'n'):
        d = []; mm = 0
        for p in A:
            x, y = val(A[p], k), val(B[p], k)
            if x is None and y is None: continue
            if isinstance(x, float) and isinstance(y, float): d.append(abs(x - y))
            elif x != y: mm += 1
        d = np.array(d); r[k] = dict(n=len(d), p95=round(float(np.percentile(d, 95)), 4), median=round(float(np.median(d)), 4), max=round(float(d.max()), 3), n_gt_002=int((d > 0.02).sum()), status_mismatch=mm)
    # change K9o - pre for logT/logS/log_ton
    for k in ('log_ton', 'logT', 'logS'):
        d = []
        for p in A:
            xs = [val(R[a]['states'][s][p], k) for s in ('pre', 'K9o')] + [val(R[b]['states'][s][p], k) for s in ('pre', 'K9o')]
            if all(isinstance(x, float) for x in xs): d.append(abs((xs[1] - xs[0]) - (xs[3] - xs[2])))
        if st == 'K9o' and d: r['d_' + k] = dict(n=len(d), p95=round(float(np.percentile(d, 95)), 4), max=round(float(np.max(d)), 3))
    return r
for st in ('pre', 'K9o'):
    out[f'{st}_0.5_vs_0.25'] = cmp('0.5', '0.25', st); out[f'{st}_0.25_vs_0.125'] = cmp('0.25', '0.125', st)
json.dump(out, open(sys.argv[1], 'x'), indent=1)
for k, v in out.items(): print(k, v)
