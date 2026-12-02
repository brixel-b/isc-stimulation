"""Model counterpart of borehole_corr_dim.py: fracture positions along the five projected boreholes (INJ1, INJ2, PRP1-3) in the
v6 site sections (line through each borehole's projected interval end points, clipped to the 80 m domain). Natural fractures only
(background + damage zones); generated DFN and flow network (isolated fractures pruned). Same estimator and fit range (0.3-8 m).
usage: python borehole_corr_dim_model.py VARIANT"""
import os, sys, json, numpy as np
VAR = {'sparse': dict(BG_P21='0.4'), 'short': dict(BG_ALPHA='3.0'), 'baseline': {}, 'long': dict(BG_ALPHA='2.0'), 'dense': dict(BG_P21='1.2')}
v = sys.argv[1]; os.environ.update(SITE_L='80', LINE='1', SEG_RULES='1', ALPHA='1e5', BG='1e3', RATE_FAC='2', **VAR[v])
import sitesec as Z, concept_model as CM
from dfnhm.geometry import clip_xy
CAP = {}; _b = CM.build; _s = CM._seg; REC = []
def seg(c, strike, l):
    xy = _s(c, strike, l); REC.append(xy.copy()); return xy
def build(*a, **k):
    REC.clear(); m, info = _b(*a, **k); CAP['info'] = info; CAP['rec'] = list(REC); return m, info
CM._seg = seg; CM.build = build; Z.CM.build = build
R = np.geomspace(0.1, 20, 30); FIT = (R >= 0.3) & (R <= 8)
BH = {}
for b in ('inj1', 'inj2', 'prp1', 'prp2', 'prp3'):
    P = np.vstack([np.vstack(Z.IVSEG[k]) for k in Z.IVSEG if k.startswith(b)]); c = P.mean(0)
    u = np.linalg.svd(P - c)[2][0]; BH[b] = (c, u)
def hits(xy, c, u, L):
    """positions along the borehole line of segment crossings, inside the domain."""
    a, bb = xy[:, :2], xy[:, 2:]; d = bb - a; n = np.array([-u[1], u[0]])
    da, db = (a - c) @ n, (bb - c) @ n; m = (da * db) < 0
    t = da[m] / (da[m] - db[m]); p = a[m] + t[:, None] * d[m]; s = (p - c) @ u
    ok = ((p >= 0) & (p <= L)).all(1); return np.sort(s[ok])
def C_of(z):
    z = np.sort(z); dd = np.abs(z[:, None] - z[None])[np.triu_indices(len(z), 1)]; n = len(dd)
    return np.array([(dd < r).sum() for r in R]), n
out = {'generated': [], 'flow_network': []}; pool = {k: [np.zeros(len(R)), 0] for k in out}; counts = []
for sd in range(3, 19):
    S = Z.setup(sd); net = S['model'].net; L = net.L; pop = np.asarray(CAP['info']['pop'])
    raw = np.vstack(CAP['rec']); gen, keep = clip_xy(raw, L); gen = gen[keep]
    nat = np.isin(pop, ['background', 'damage']); flow = net.fr.xy[nat]
    for k, XY in (('generated', gen), ('flow_network', flow)):
        for b, (c, u) in BH.items():
            z = hits(XY, c, u, L)
            if len(z) < 5: continue
            cc, n = C_of(z); pool[k][0] += cc; pool[k][1] += n
            if k == 'generated': counts.append(len(z))
res = dict(variant=v, r=R.tolist(), fit=[0.3, 8], median_hits_per_borehole=float(np.median(counts)))
for k, (cc, n) in pool.items():
    C = cc / n; res[k] = dict(D1=float(np.polyfit(np.log10(R[FIT]), np.log10(C[FIT]), 1)[0]), C=C.tolist())
    print(f"{v:9s} {k:13s} pooled D1 = {res[k]['D1']:.2f}  (3D-equivalent {res[k]['D1'] + 2:.2f}); median crossings per borehole {np.median(counts):.0f}", flush=True)
json.dump(res, open(f'out/concept_campaign/corr_dim/boreholes_model_{v}.json', 'w'))
