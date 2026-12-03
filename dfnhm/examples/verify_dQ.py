"""Verification of the 2D d_Q implementation (plan logged 3 Dec 2026 23:35). Uses the functions of q2b_backbone_v9.py verbatim
(exec of its definitions, without its main loop). V2: benchmarks with known answers; V3: alternative boundary convention."""
import os, sys, numpy as np, pandas as pd, types
SRC = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'q2b_backbone_v9.py')).read().split('rows = []')[0]
exec(SRC)   # defines SS (sitesec), steady, indicators, run with the same settings as Q2b
A80 = SS.L ** 2
def mknet(polys):
    """polys: list of (fracture id, [(x,y), ...]) polylines; nodes merged by coordinates (intersections must be shared vertices)."""
    key = {}; nodes = []; si, sj, fid = [], [], []
    def nid(p):
        k = (round(p[0], 9), round(p[1], 9))
        if k not in key: key[k] = len(nodes); nodes.append(p)
        return key[k]
    for f, pts in polys:
        for a, b in zip(pts[:-1], pts[1:]): si.append(nid(a)); sj.append(nid(b)); fid.append(f)
    nodes = np.array(nodes, float); si, sj = np.array(si), np.array(sj)
    return types.SimpleNamespace(nodes=nodes, seg_i=si, seg_j=sj, seg_fid=np.array(fid), seg_len=np.hypot(*(nodes[sj] - nodes[si]).T))
def line(x0, y0, x1, y1, n): return [(x0 + (x1 - x0) * k / n, y0 + (y1 - y0) * k / n) for k in range(n + 1)]
def b1x(net, T):
    x = net.nodes[:, 0]; lo, hi = np.where(np.isclose(x, 0))[0], np.where(np.isclose(x, 80))[0]
    C = T / net.seg_len; p, qe, _ = steady(net, C, np.r_[lo, hi], np.r_[np.ones(len(lo)), np.zeros(len(hi))], np.zeros(len(net.nodes)))
    Qin = np.sum(np.abs(qe[np.isin(net.seg_i, lo) | np.isin(net.seg_j, lo)])); return qe, Qin
out = []; chk = lambda name, got, exp: out.append((name, got, exp, abs(got - exp) < 1e-9 * max(1, abs(exp))))
# (a) five equal parallel spanning fractures
net = mknet([(k, line(0, 10 + 15 * k, 80, 10 + 15 * k, 8)) for k in range(5)]); bh = np.zeros(len(net.seg_i), bool)
qe, Q = b1x(net, np.ones(len(net.seg_i))); chk('(a) equal parallel channels', indicators(net, qe, Q, bh)['dQ_P21'], 1.0)
# (a') unequal T per fracture
Tf = np.array([1, 2, 4, 8, 16.]); qe, Q = b1x(net, Tf[net.seg_fid]); Qk = Tf / 80
chk("(a') unequal channels", indicators(net, qe, Q, bh)['dQ_P21'], Qk.sum() ** 2 / (5 * (Qk ** 2).sum()))
# (b) one spanning fracture + 4 dead-end branches (vertical, from the main line upward, 20 m long)
polys = [(0, line(0, 40, 80, 40, 8))] + [(k + 1, line(10 * (2 * k + 1), 40, 10 * (2 * k + 1), 60, 2)) for k in range(4)]
net = mknet(polys); bh = np.zeros(len(net.seg_i), bool); qe, Q = b1x(net, np.ones(len(net.seg_i)))
chk('(b) one channel + dead ends', indicators(net, qe, Q, bh)['dQ_P21'], 80 / (80 + 4 * 20))
# (c) regular grid 5 x 5, uniform T, head drop in x, no flow top/bottom
ys = [10, 25, 40, 55, 70]; polys = [(k, [(x, y) for x in [0] + ys + [80]]) for k, y in enumerate(ys)] + [(5 + k, [(x, y) for y in [0] + ys + [80]]) for k, x in enumerate(ys)]
net = mknet(polys); bh = np.zeros(len(net.seg_i), bool); qe, Q = b1x(net, np.ones(len(net.seg_i)))
chk('(c) regular grid', indicators(net, qe, Q, bh)['dQ_P21'], 0.5)
# (d) two fractures in series: Q_f = Q for each
net = mknet([(0, line(0, 40, 40, 40, 4)), (1, line(40, 40, 80, 40, 4))]); bh = np.zeros(len(net.seg_i), bool)
qe, Q = b1x(net, np.ones(len(net.seg_i))); r = indicators(net, qe, Q, bh); chk('(d) series, d_Q/P21', r['dQ_P21'], 1.0)
fid, i, j = net.seg_fid, net.seg_i, net.seg_j; s = {}
for e in range(len(fid)): s[(fid[e], i[e])] = s.get((fid[e], i[e]), 0) - qe[e]; s[(fid[e], j[e])] = s.get((fid[e], j[e]), 0) + qe[e]
for f in (0, 1): chk(f'(d) series, Q_f{f} / Q', 0.5 * sum(abs(v) for (ff, n), v in s.items() if ff == f) / Q, 1.0)
# (e) invariances on v9 realisation 27
S = SS.setup(27); m = S['model']; netr = m.net; b, _ = SS.insitu(S, S['bz']); bh = S['bh']; Cb = b ** 3 / (12 * m.fluid.mu) / np.maximum(netr.seg_len, 1e-6)
o = np.asarray(netr.outer_nodes); x = netr.nodes[:, 0]; lo, hi = o[x[o] < 1e-6], o[x[o] > SS.L - 1e-6]
def dq(C, hl, hr, q=None, dn=None, dv=None):
    if q is None: p, qe, _ = steady(netr, C, np.r_[lo, hi], np.r_[np.full(len(lo), hl), np.full(len(hi), hr)], np.zeros(len(netr.nodes)))
    else: p, qe, _ = steady(netr, C, dn, dv, q)
    return indicators(netr, qe, max(np.abs(qe).max(), 1e-300), bh)['dQ_P21']
d0 = dq(Cb, 1, 0); chk('(e) T x 10', dq(10 * Cb, 1, 0), d0); chk('(e) head drop reversed', dq(Cb, 0, 1), d0)
q1 = np.zeros(len(netr.nodes)); w = netr.wells['inj2p5']; q1[w] = 1.0
e1 = dq(Cb, 0, 0, q1, o, np.zeros(len(o))); chk('(e) injection rate x 10', dq(Cb, 0, 0, 10 * q1, o, np.zeros(len(o))), e1)
R = pd.DataFrame(out, columns=['test', 'computed', 'expected', 'pass']); print(R.to_string(index=False))
R.to_csv('out/concept_campaign/verify_dQ_benchmarks.csv', index=False)
# V3: alternative convention, exchanges only at nodes where >= 2 fractures (non-borehole) meet
def dq_alt(net, qe, bh):
    ok = ~bh; fid = net.seg_fid[ok]; i, j = net.seg_i[ok], net.seg_j[ok]; q = qe[ok]; N = len(net.nodes) + 1
    nf = pd.DataFrame(dict(n=np.r_[i, j], f=np.r_[fid, fid])).drop_duplicates().groupby('n').f.size().reindex(range(len(net.nodes)), fill_value=0).values
    keys = np.r_[fid * N + i, fid * N + j]; val = np.r_[-q, q]; uk, inv = np.unique(keys, return_inverse=True); sv = np.bincount(inv, weights=val)
    node = uk % N; keep = nf[node] >= 2; f_of = uk // N; uf, finv = np.unique(f_of, return_inverse=True); Qf = 0.5 * np.bincount(finv, weights=np.abs(sv) * keep)
    L = net.seg_len[ok]; Lf = pd.Series(np.bincount(np.unique(fid, return_inverse=True)[1], weights=L), index=np.unique(fid)).reindex(uf).values
    A = SS.L ** 2; P21 = L.sum() / A; den = np.sum(Lf * Qf ** 2); return float((np.sum(Lf * Qf)) ** 2 / den / A / P21) if den > 0 else np.nan
def both(S, bz):
    m = S['model']; net = m.net; b, _ = SS.insitu(S, bz); C = b ** 3 / (12 * m.fluid.mu) / np.maximum(net.seg_len, 1e-6); bh = S['bh']
    x, y = net.nodes[:, 0], net.nodes[:, 1]; o = np.asarray(net.outer_nodes); res = {}
    for d, (lo, hi) in {'x': (o[x[o] < 1e-6], o[x[o] > SS.L - 1e-6]), 'y': (o[y[o] < 1e-6], o[y[o] > SS.L - 1e-6])}.items():
        p, qe, _ = steady(net, C, np.r_[lo, hi], np.r_[np.ones(len(lo)), np.zeros(len(hi))], np.zeros(len(net.nodes)))
        Qin = float(np.sum(np.abs(qe[np.isin(net.seg_i, lo) | np.isin(net.seg_j, lo)]))) or 1e-300
        res[f'B1{d}'] = (indicators(net, qe, Qin, bh)['dQ_P21'], dq_alt(net, qe, bh))
    for src in SS.SRC:
        q = np.zeros(len(net.nodes)); w = net.wells[src]; q[w] = 1.0; p, qe, act = steady(net, C, o, np.zeros(len(o)), q)
        if act[w]: res[f'B2_{src}'] = (indicators(net, qe, 1.0, bh)['dQ_P21'], dq_alt(net, qe, bh))
    return res
rows = []
for sd in range(27, 51):
    S = SS.setup(sd); dl, _ = SS.v8_solve(S); r0 = both(S, S['bz'])
    for place, key in (('real', 'v9'), ('misplaced', 'C1')):
        r1 = both(S, SS.v8_apply(S, dl, place, upto='HS1'))
        for k in r0:
            if k in r1: rows.append(dict(seed=sd, model=key, problem=k, main_pre=r0[k][0], main_post=r1[k][0], alt_pre=r0[k][1], alt_post=r1[k][1]))
D = pd.DataFrame(rows); D.to_csv('out/concept_campaign/verify_dQ_convention.csv', index=False); L = []
for g in ('B1', 'B2'):
    for key in ('v9', 'C1'):
        G = D[D.problem.str.startswith(g) & (D.model == key)]
        for c in ('main', 'alt'):
            ch = (G[f'{c}_post'] - G[f'{c}_pre']) / G[f'{c}_pre'] * 100
            L.append(f'{g} {key} {c}: pre {G[f"{c}_pre"].median():.3f}; change median {ch.median():+.2f} %; up {int((ch > 0).sum())}/{len(ch)}')
print('\n'.join(L)); open('out/concept_campaign/verify_dQ_convention.txt', 'w').write('\n'.join(L) + '\n')
