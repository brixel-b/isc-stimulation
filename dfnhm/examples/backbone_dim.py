"""Fractal dimension of the model's flowing backbone (counterpart of Brixel et al. 2020b, d_f = 2.23 from cross-hole flow dimensions).
Pre-stimulation state, in-situ apertures (cubic law). Long-time (dt = 1e7 s, effectively steady) injection at each of the 7 field sources, constant-pressure edge;
segment flux |q| = T/l |dp|. Backbone = union over sources of segments carrying >= f of the injection rate (f = 1% and 10%),
packed intervals excluded. D2 from points every 0.25 m along backbone segments, edge-corrected correlation integral,
fit 1-16 m (as corr_dim.py). 3D-equivalent = D2 + 1. usage: python backbone_dim.py VARIANT"""
import os, sys, json, numpy as np
VAR = {'sparse': dict(BG_P21='0.4'), 'short': dict(BG_ALPHA='3.0'), 'baseline': {}, 'long': dict(BG_ALPHA='2.0'), 'dense': dict(BG_P21='1.2')}
v = sys.argv[1]; os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', LINE='1', SEG_RULES='1', ALPHA='1e5', BG='1e3',
                                    BC='edge', TAPER_R='0', OMP_NUM_THREADS='1', **VAR[v])
import sitesec as Z, proto_domain as PD, concept_model as CM
from dfnhm.model import LinearTransient
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
CAP = {}; _b = CM.build
def build(*a, **k):
    m, info = _b(*a, **k); CAP['info'] = info; return m, info
CM.build = build; Z.CM.build = build; PD.FAC = Z.FAC
R = np.geomspace(0.5, 32, 25); FIT = (R >= 1) & (R <= 16); RMAX = 16.0
def corr(P, L):
    P = P[((P >= 0) & (P <= L)).all(1)]; ref = P[((P >= RMAX) & (P <= L - RMAX)).all(1)]
    if len(ref) < 20: return None
    t = cKDTree(P); n = np.array([t.query_ball_point(ref, r, return_length=True).sum() - len(ref) for r in R], float); return n / (len(ref) * (len(P) - 1))
def points(xy):
    return np.vstack([a + np.linspace(0, 1, max(2, int(np.ceil(np.linalg.norm(b - a) / 0.25)) + 1))[:, None] * (b - a) for a, b in xy.reshape(-1, 2, 2)])
res = {f: [] for f in (0.01, 0.1)}; frac = {f: [] for f in res}
for sd in range(3, 19):
    S = Z.setup(sd); m = S['model']; net = m.net; L = net.L; b, s = Z.insitu(S, S['bz']); sol = LinearTransient(m, b=b, s=s); lu = sol._factor(1e7)                     # dt = 1e7 s: steady where flow reaches the edge; regularises clusters with no path to it
    T = b ** 3 / (12 * m.fluid.mu); pop = np.asarray(CAP['info']['pop'])[net.seg_fid]; nb = pop != 'borehole'
    on = {f: np.zeros(len(T), bool) for f in res}
    for src in Z.SRC:
        if src not in net.wells: continue
        q = np.zeros(len(sol.free)); q[sol.pos[net.wells[src]]] = 1.0; x = lu.solve(q)
        p = np.zeros(len(net.nodes)); p[sol.free] = x
        flux = np.abs(T / net.seg_len * (p[net.seg_i] - p[net.seg_j]))
        for f in res: on[f] |= (flux >= f) & nb
    for f in res:
        xy = np.c_[net.nodes[net.seg_i[on[f]]], net.nodes[net.seg_j[on[f]]]]
        frac[f].append(float(net.seg_len[on[f]].sum() / net.seg_len[nb].sum()))
        if len(xy) == 0: continue
        C = corr(points(xy), L)
        if C is not None and (C[FIT] > 0).all(): res[f].append(np.polyfit(np.log10(R[FIT]), np.log10(C[FIT]), 1)[0])
out = {}
for f, d in res.items():
    d = np.array(d); out[str(f)] = dict(D2=float(np.median(d)), p10=float(np.percentile(d, 10)), p90=float(np.percentile(d, 90)), n=int(len(d)), length_fraction=float(np.median(frac[f])))
    print(f'{v:9s} backbone >= {f:.0%} of Q: D2 = {np.median(d):.2f} [{np.percentile(d, 10):.2f}, {np.percentile(d, 90):.2f}] (3D-eq {np.median(d) + 1:.2f}); '
          f'{np.median(frac[f]):.1%} of natural trace length; n {len(d)}', flush=True)
json.dump(out, open(f'out/concept_campaign/corr_dim/backbone_{v}.json', 'w'))
