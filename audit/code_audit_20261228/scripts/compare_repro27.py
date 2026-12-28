"""Compare reproduced network-27 scen_v26 outputs with the frozen ones (arrays exact / allclose; JSON leaves)."""
import sys, json, numpy as np
fz, nz, fj, nj = sys.argv[1:5]
A, B = np.load(fz), np.load(nz)
print('npz keys equal:', sorted(A.files) == sorted(B.files))
for k in sorted(A.files):
    a, b = A[k], B[k]
    eq = a.shape == b.shape and np.array_equal(a, b)
    ac = a.dtype.kind in 'fiub' and a.shape == b.shape and np.allclose(a, b, rtol=1e-12, atol=0)
    md = float(np.max(np.abs(a.astype(float) - b.astype(float)))) if a.dtype.kind in 'fiub' and a.size and a.shape == b.shape else None
    print(f'{k:8s} shape {a.shape} exact {eq} allclose(1e-12) {ac} max|d| {md}')
def leaves(x, p=''):
    if isinstance(x, dict):
        for k, v in x.items(): yield from leaves(v, f'{p}/{k}')
    elif isinstance(x, list):
        for i, v in enumerate(x): yield from leaves(v, f'{p}[{i}]')
    else: yield p, x
JA, JB = json.load(open(fj, encoding='utf-8')), json.load(open(nj, encoding='utf-8'))
LA, LB = dict(leaves(JA)), dict(leaves(JB))
print('json leaves', len(LA), len(LB), 'only frozen', len(set(LA) - set(LB)), 'only new', len(set(LB) - set(LA)))
nd = 0; worst = (0, None)
for k in LA.keys() & LB.keys():
    a, b = LA[k], LB[k]
    if a != b and not (isinstance(a, float) and isinstance(b, float) and np.isnan(a) and np.isnan(b)):
        nd += 1
        if isinstance(a, (int, float)) and isinstance(b, (int, float)): worst = max(worst, (abs(a - b), k))
        if nd <= 10: print('DIFF', k, a, b)
print('differing leaves', nd, 'worst numeric', worst)
st = [k for k in LA if k.startswith('/states')]; print('state leaves', len(st), 'differing', sum(1 for k in st if k in LB and LA[k] != LB[k]))
print('k9', json.dumps(JB['seal']['k9']))
print('gm', json.dumps(JB.get('gm'))[:1500])
