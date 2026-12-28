"""Sensitivity of xh_mean_v2 steady metrics (Lh1, Lh10, head maps) to the steady-solver accuracy (audit 1, M2), network 27:
backbone.steady_field radial solve (flow.solve, as xh_mean_v2 l.69-98) vs the same matrix with diagonal scaling + refinement."""
import os, sys, json, numpy as np
REPO = '/home/claude/audit_clone_20261228'; EX = os.path.join(REPO, 'dfnhm', 'examples'); WD = os.path.join(EX, 'field_analysis', 'windows')
os.environ['P2N_BC'] = 'noflow'; os.environ['P2N_TMP'] = sys.argv[1]; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, 'field_analysis')]
import p2n_core as C
from dfnhm import flow
from scipy.sparse import diags
from scipy.sparse.linalg import splu
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', 'v16u8_L160_noflow', '2a_choice.json'), encoding='utf-8')); I = C.setup_env('v16u8', CAL, 160)
M = C.Model(I, 27); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
Z = np.load(os.path.join(EX, 'out', 'scen_v27_store', 'v16u8', 'seg_27.npz')); bh = np.asarray(fw.S['bh'], bool); L = np.asarray(net.seg_len); p0 = fw.m.p0; mu = fw.m.fluid.mu
lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
def ref(T, dn, dv):
    A = flow.laplacian(net, T); lab = flow.components(net); live = np.isin(lab, np.unique(lab[dn])); isd = np.zeros(n, bool); isd[dn] = True
    fr = np.flatnonzero(live & ~isd); p = np.full(n, np.nan); p[dn] = dv; Aff = A[fr][:, fr].tocsc(); b = -(A[fr][:, dn] @ p[dn])
    d = 1 / np.sqrt(Aff.diagonal()); As = (diags(d) @ Aff @ diags(d)).tocsc(); lu = splu(As); y = lu.solve(d * b)
    for _ in range(5): y = y + lu.solve(d * b - As @ y)
    p[fr] = d * y; return p
out = {}
for st in ('pre', 'GK9o'):
    T = Z[f'b_{st}'] ** 3 / (12 * mu)
    for src in ('inj1p4', 'inj1p1', 'inj2p4'):
        w = int(net.wells[src]); dn = np.append(edge, w); dv = np.append(np.full(len(edge), p0), p0 + 1e4)
        pa, _ = flow.solve(net, T, dn, dv); pb = ref(T, dn, dv)
        r = {}
        for nm, p in (('solve', pa), ('ref', pb)):
            h = (p - p0) / 1e4; h = np.where((h >= -1e-9) & (h <= 1 + 1e-9), h, np.nan)
            r[nm] = dict(Lh1=float(L[~bh & (h[si] >= 0.01) & (h[sj] >= 0.01)].sum()), Lh10=float(L[~bh & (h[si] >= 0.1) & (h[sj] >= 0.1)].sum()), n_nan=int(np.isnan(h).sum()))
        ha, hb = (pa - p0) / 1e4, (pb - p0) / 1e4; ok = np.isfinite(ha) & np.isfinite(hb)
        r['max_abs_dh'] = float(np.max(np.abs(ha[ok] - hb[ok]))); r['n_nodes_dh_gt_0.01'] = int((np.abs(ha[ok] - hb[ok]) > 0.01).sum()); r['n_live'] = int(ok.sum())
        out[f'{st}_{src}'] = r; print(st, src, json.dumps(r), flush=True)
json.dump(out, open(sys.argv[2], 'x', encoding='utf-8'), indent=1)
