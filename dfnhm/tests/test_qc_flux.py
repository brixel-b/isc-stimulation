"""12 Dec: shared conductance / flux and the QC gate. Run: python -m pytest -q tests/test_qc_flux.py (from dfnhm/)."""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, os.path.join(HERE, '..', 'examples'))


def _site(seed=27):
    import inv1_core as I
    from adjoint_loc_v1 import load_state
    fw = I.Forward(seed); x1, _ = load_state(seed); NE = I.NE
    b, s = fw.properties(x1[:NE], x1[NE:2 * NE], x1[2 * NE]); return fw, b, s


def test_conductance_floor_matches_laplacian():
    from dfnhm.flow import conductance, laplacian, L_MIN
    fw, b, _ = _site(); net = fw.m.net; T = b ** 3 / (12 * fw.m.fluid.mu)
    C = conductance(net, T); A = laplacian(net, T)
    n = len(net.nodes); diag = np.bincount(net.seg_i, C, n) + np.bincount(net.seg_j, C, n)
    assert np.allclose(A.diagonal(), diag) and np.allclose(A @ np.ones(n), 0, atol=1e-12 * diag.max())
    assert np.all(C <= T / L_MIN * (1 + 1e-12)) and (net.seg_len < L_MIN).any()


def test_backbone_flux_conserves():
    """steady_field now returns fluxes that balance at every free node (old T/l*dp did not where l < L_MIN)."""
    from dfnhm.backbone import steady_field
    from dfnhm.qc import steady_qc
    fw, b, _ = _site(); m = fw.m; net = m.net; T = b ** 3 / (12 * m.fluid.mu)
    f = steady_field(m, b, mode='linear')
    dn = np.r_[net.side['left'], net.side['right']]
    r = steady_qc(net, T, f['p'], dn); assert r['ok'], r
    # the old expression violates conservation on this network
    p = np.where(np.isnan(f['p']), m.p0, f['p']); q_old = T / net.seg_len * (p[net.seg_i] - p[net.seg_j]); q_old[~f['live']] = 0
    n = len(net.nodes); div = np.bincount(net.seg_i, q_old, n) - np.bincount(net.seg_j, q_old, n)
    free = ~np.isnan(f['p']); free[dn] = False
    assert np.abs(div[free]).max() / np.abs(q_old).max() > 1e-6


def test_transient_mass_balance():
    from dfnhm.qc import transient_qc
    fw, b, s = _site(); sol = fw.LT(fw.m, b=b, s=s); net = fw.m.net
    t = np.asarray(fw.grid(1.0, 3600.0, 12)); r = transient_qc(sol, t, {net.wells['inj1p1']: 1e-7}); assert r['ok'], r


def test_range_check():
    from dfnhm.qc import range_check, gate
    assert range_check('x', [0, 0.5, 1])['ok'] and not range_check('x', [0, 27])['ok']
    try: gate(range_check('x', [2])); assert False
    except RuntimeError: pass
