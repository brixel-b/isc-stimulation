"""Audit (28 Dec 2026): accuracy of the steady solver flow.solve on network 27 (pre', GK9o; scen_v27_store apertures).
Dipole solves as flowchange_multi_v2 (p = p0 + 1e4 at a, p0 at c) and edge-drained radial solves; compares with a reference solution from
the same matrix after symmetric diagonal scaling + 5 sweeps of iterative refinement. Reports steady_qc and flux-share errors."""
import os, sys, json, numpy as np
REPO = '/home/claude/audit_clone_20261228'; EX = os.path.join(REPO, 'dfnhm', 'examples'); WD = os.path.join(EX, 'field_analysis', 'windows')
OUTF = sys.argv[1]; assert not os.path.exists(OUTF)
os.environ['P2N_BC'] = 'noflow'; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, 'field_analysis')]
import p2n_core as C
from dfnhm import flow
from dfnhm.qc import steady_qc
from scipy.sparse import diags
from scipy.sparse.linalg import splu
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', 'v16u8_L160_noflow', '2a_choice.json'), encoding='utf-8')); I = C.setup_env('v16u8', CAL, 160)
M = C.Model(I, 27); net = M.fw.m.net; mu = M.fw.m.fluid.mu; Z = np.load(os.path.join(EX, 'out', 'scen_v27_store', 'v16u8', 'seg_27.npz'))
def ref_solve(T, dn, dv):
    n = len(net.nodes); A = flow.laplacian(net, T); lab = flow.components(net); live = np.isin(lab, np.unique(lab[dn]))
    isd = np.zeros(n, bool); isd[dn] = True; fr = np.flatnonzero(live & ~isd); p = np.full(n, np.nan); p[dn] = dv
    Aff = A[fr][:, fr].tocsc(); b = -(A[fr][:, dn] @ p[dn]); d = 1 / np.sqrt(Aff.diagonal()); D = diags(d); As = (D @ Aff @ D).tocsc(); lu = splu(As)
    y = lu.solve(d * b)
    for _ in range(5): y = y + lu.solve(d * b - As @ y)
    p[fr] = d * y; return p
out = []
W = net.wells; pairs = [('inj1p1', 'prp1p2'), ('inj2p4', 'inj1p5'), ('inj1p4', 'prp2p2')]
for st in ('pre', 'GK9o'):
    T = Z[f'b_{st}'] ** 3 / (12 * mu)
    for a, c in pairs:
        dn = np.array([W[a], W[c]]); dv = np.array([1e4, 0.0])
        p, o = flow.solve(net, T, dn, dv); r = steady_qc(net, T, p, dn, o); pr = ref_solve(T, dn, dv); rr = steady_qc(net, T, pr, dn)
        q = flow.segment_flux(net, T, p); qr = flow.segment_flux(net, T, pr); Q = abs(o[W[a]])
        free = np.isfinite(p); free[dn] = False
        rel = np.abs(np.bincount(net.seg_i, q, len(p)) - np.bincount(net.seg_j, q, len(p)))
        out.append(dict(state=st, a=a, c=c, solve_qc=r, ref_qc=rr, max_dp_Pa=float(np.nanmax(np.abs(p - pr))), Q=Q, Q_ref=float(abs(np.bincount(net.seg_i, qr, len(p))[W[a]] - np.bincount(net.seg_j, qr, len(p))[W[a]])),
                        max_flux_share_err=float(np.max(np.abs(np.abs(q) - np.abs(qr))) / Q), n_share_gt_1pct_differ=int(np.sum((np.abs(q) / Q > 0.01) != (np.abs(qr) / Q > 0.01))),
                        n_free=int(free.sum()), n_nodes_bwerr_gt_1e8=None))
        print(st, a, c, 'solve rel_res %.2e ok %s | ref rel_res %.2e ok %s | max|dp| %.2e Pa | max share err %.2e | share>1%% flips %d' % (r['rel_residual'], r['ok'], rr['rel_residual'], rr['ok'], out[-1]['max_dp_Pa'], out[-1]['max_flux_share_err'], out[-1]['n_share_gt_1pct_differ']), flush=True)
json.dump(out, open(OUTF, 'x', encoding='utf-8'), indent=1, default=float)
