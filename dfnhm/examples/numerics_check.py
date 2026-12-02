import os, sys, numpy as np
os.environ.update(BC='edge', SITE_L='80', ALPHA='1e5', BG='1e4', R_INT='0.5', LINE='1', SS_M='1e-7', RATE_FAC='1', OPEN_MODE='events')
import sitesec as Z, proto_domain as PD, concept_model as CM
from dfnhm.model import decade_grid, LinearTransient
from dfnhm.flow import laplacian
G0 = decade_grid
def state(sd):
    S = Z.setup(sd); bz = S['bz']
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    return S, bz
def links(S, bz, post):
    x = Z.tests(S, bz, post); return {k: (x[k]['D_theis'], x[k]['S']) for k in zip(Z.LINKS.source, Z.LINKS.obs) if x.get(k) and x[k]['resp']}
def cmp(A, B):
    c = set(A) & set(B); d = [abs(np.log10(B[k][0] / A[k][0])) for k in c]; s = [abs(np.log10(B[k][1] / A[k][1])) for k in c]
    return len(A), len(B), len(c), np.median(d), np.max(d), np.median(s), np.max(s)
def massbal(S, bz):
    m = S['model']; net = m.net; b, s = Z.insitu(S, bz); sol = LinearTransient(m, b=b, s=s); A = laplacian(net, b ** 3 / (12 * m.fluid.mu))
    dirn = np.asarray(net.outer_nodes); res = []
    for src, (nm, q0, q1, dur) in Z.SRC.items():
        Q = q0 * PD.MLMIN / Z.cc.H; t = G0(1.0, dur, 12); w = sol.pos[net.wells[src]]
        x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[w] = Q; out = 0.0; rel = 0.0
        for k in range(1, len(t)):
            dt = t[k] - t[k - 1]; M = sol.Aff + __import__('scipy.sparse', fromlist=['diags']).diags(sol.Cf / dt)
            xn = sol.solve(dt, sol.Cf / dt * x + qv); rel = max(rel, np.linalg.norm(M @ xn - (sol.Cf / dt * x + qv)) / np.linalg.norm(sol.Cf / dt * x + qv))
            p = np.zeros(len(net.nodes)); p[sol.free] = xn; out += dt * np.sum(-(A[dirn] @ p)); x = xn
        inj = Q * t[-1]; stored = np.sum(sol.Cf * x)
        res.append((src, abs(inj - stored - out) / inj, out / inj, rel))
    return res
if __name__ == '__main__':
    for sd in (3, 4):
        S, bz = state(sd); base = {p: links(S, z, p) for p, z in ((False, S['bz']), (True, bz))}
        PD.decade_grid = lambda a, b, n=12: G0(a, b, 48); fine_t = {p: links(S, z, p) for p, z in ((False, S['bz']), (True, bz))}; PD.decade_grid = G0
        PD.decade_grid = lambda a, b, n=12: G0(a, b, 6); coarse_t = {p: links(S, z, p) for p, z in ((False, S['bz']), (True, bz))}; PD.decade_grid = G0
        for p in (False, True):
            print(sd, 'post' if p else 'pre', 'dt x4 finer: n_resp %d->%d common %d | med/max |dlogD| %.3f/%.3f | med/max |dlogS| %.3f/%.3f' % cmp(base[p], fine_t[p]))
            print(sd, 'post' if p else 'pre', 'dt x2 coarser: n_resp %d->%d common %d | med/max |dlogD| %.3f/%.3f | med/max |dlogS| %.3f/%.3f' % cmp(base[p], coarse_t[p]))
        # change pre->post robust to dt?
        cb = set(base[False]) & set(base[True]) & set(fine_t[False]) & set(fine_t[True])
        dD = [np.log10(base[True][k][0] / base[False][k][0]) - np.log10(fine_t[True][k][0] / fine_t[False][k][0]) for k in cb]
        print(sd, 'dlogD(pre->post) difference base vs fine dt: median abs %.3f max %.3f (n=%d)' % (np.median(np.abs(dD)), np.max(np.abs(dD)), len(cb)))
        for r in massbal(S, S['bz']): print(sd, 'mass balance', r[0], 'rel error %.1e' % r[1], 'boundary outflow fraction %.2f' % r[2], 'LU rel residual %.1e' % r[3])
        CM.CFG['refine'] = 0.25; S2, bz2 = state(sd); CM.CFG['refine'] = 1.0
        fine_x = {p: links(S2, z, p) for p, z in ((False, S2['bz']), (True, bz2))}
        print(sd, 'nodes', len(S['model'].net.nodes), '->', len(S2['model'].net.nodes))
        for p in (False, True): print(sd, 'post' if p else 'pre', 'dx 1.0->0.25 m: n_resp %d->%d common %d | med/max |dlogD| %.3f/%.3f | med/max |dlogS| %.3f/%.3f' % cmp(base[p], fine_x[p]))
        sys.stdout.flush()
