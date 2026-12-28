"""Audit (28 Dec 2026): transient mass balance of network 27, states pre' and GK9o (scen_v27_store), set-up of qc_fieldlike_v1.py,
for TR-BDF2 (production) and backward Euler; all sources; plus steady_qc on steady radial solves. Writes one new JSON (refuses to overwrite)."""
import os, sys, json, time, numpy as np
REPO = '/home/claude/audit_clone_20261228'; EX = os.path.join(REPO, 'dfnhm', 'examples'); WD = os.path.join(EX, 'field_analysis', 'windows')
OUTF = sys.argv[1]; assert not os.path.exists(OUTF)
os.environ['P2N_BC'] = 'noflow'; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, 'field_analysis')]
import p2n_core as C
from dfnhm.model import LinearTransient
from dfnhm.qc import transient_qc, steady_qc, TOL_MASS, settings
from dfnhm import flow
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', 'v16u8_L160_noflow', '2a_choice.json'), encoding='utf-8')); I = C.setup_env('v16u8', CAL, 160)
sd = 27; M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Z = np.load(os.path.join(EX, 'out', 'scen_v27_store', 'v16u8', f'seg_{sd}.npz'))
Zf = np.load(os.path.join(EX, 'out', 'scen_gk9_v26', 'v16u8', f'seg_{sd}.npz'))
res = dict(settings=settings(), n_nodes=len(net.nodes), n_seg=len(net.seg_len), n_outer=int(len(net.outer_nodes)),
           b_store_equals_gk9_v26={k: bool(np.array_equal(Z[k], Zf[k])) for k in ('b_pre', 'b_G', 'b_K9o', 'b_GK9o')}, runs=[], steady=[])
mu = fw.m.fluid.mu
for st in ('pre', 'GK9o'):
    b, s = Z[f'b_{st}'], Z[f's_{st}']; post = st != 'pre'
    T = b ** 3 / (12 * mu); Cn = flow.conductance(net, T)
    res.setdefault('conductance', {})[st] = dict(min=float(Cn.min()), median=float(np.median(Cn)), max=float(Cn.max()), ratio_max_median=float(Cn.max() / np.median(Cn)),
                                               n_floored=int((net.seg_len < flow.L_MIN).sum()), logT_field_min=float(np.log10(T.min() * fw.m.fluid.rho_g)), logT_field_max=float(np.log10(T.max() * fw.m.fluid.rho_g)))
    for scheme in ('trbdf2', 'be'):
        os.environ['TIME_SCHEME'] = scheme; lt = LinearTransient(fw.m, b=b, s=s)
        colsum = np.asarray(lt.Aff.sum(axis=0)).ravel(); diag = lt.Aff.diagonal()
        for src in sorted(fw.src):
            if src not in net.wells: continue
            q0, q1, tst = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H; t0 = time.time()
            r = transient_qc(lt, np.asarray(fw.grid(1.0, tst, 12)), {int(net.wells[src]): Q})
            r.update(state=st, src=src, scheme=scheme, Q=Q, tstar=tst, seconds=time.time() - t0, max_abs_colsum_over_diag=float(np.max(np.abs(colsum) / diag)))
            res['runs'].append(r); print(st, scheme, src, f"{r['rel_mass_error']:.3e}", r['ok'], flush=True)
    # steady radial solves: fixed p = 0 on nodes within 0.5 m of the domain bounding box; (a) unit source at a well (free node), (b) well as Dirichlet p = 1
    xy = np.asarray(net.nodes); lo, hi = xy.min(0), xy.max(0); edge = np.flatnonzero(np.any((xy - lo < 0.5) | (hi - xy < 0.5), axis=1))
    for src in ('inj1p1', 'inj2p4'):
        w = int(net.wells[src]); q = np.zeros(len(xy)); q[w] = 1e-7
        try:
            p, out = flow.solve(net, T, edge, np.zeros(len(edge)), q=q); ra = steady_qc(net, T, p, edge, out)
            ra.update(variant='source_at_free_well_node', src=src, state=st, sum_out_dir=float(out[edge].sum()), Q=1e-7)
        except Exception as e: ra = dict(variant='source_at_free_well_node', src=src, state=st, error=repr(e))
        dn = np.r_[edge, w]; dv = np.r_[np.zeros(len(edge)), 1e5]
        p, out = flow.solve(net, T, dn, dv); rb = steady_qc(net, T, p, dn, out); rb.update(variant='well_dirichlet_1e5Pa', src=src, state=st, n_edge=int(len(edge)), n_live=int(np.isfinite(p).sum()))
        res['steady'] += [ra, rb]; print('steady', st, src, {k: ra.get(k) for k in ('rel_residual', 'dir_balance', 'ok', 'error')}, {k: rb.get(k) for k in ('rel_residual', 'dir_balance', 'out_vs_flux', 'ok')}, flush=True)
json.dump(res, open(OUTF, 'x', encoding='utf-8'), indent=1, default=float)
