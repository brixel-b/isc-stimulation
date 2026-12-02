"""Fracture frequency along the boreholes: model sections vs ISC logs (classic DFN validation).
Model: natural fractures (background + damage zones, generated set incl. sealed and isolated, as logged in the core/televiewer) crossing
each projected borehole line (INJ1, INJ2, PRP1-3) in the 80 m section; positions along the line mapped to borehole depth with the
projected packed-interval end points (linear map). Field: logged fracture depths (data/borehole_fractures). Both counted over the
depth range that lies inside the model domain; 2 m bins. 16 networks per type.
usage: python p10_check.py VARIANT"""
import os, sys, json, numpy as np, pandas as pd
VAR = {'sparse': dict(BG_P21='0.4'), 'short': dict(BG_ALPHA='3.0'), 'baseline': {}, 'long': dict(BG_ALPHA='2.0'), 'dense': dict(BG_P21='1.2')}
v = sys.argv[1]; os.environ.update(SITE_L='80', LINE='1', SEG_RULES='1', ALPHA='1e5', BG='1e3', RATE_FAC='2', **VAR[v])
import sitesec as Z, concept_model as CM
from dfnhm.geometry import clip_xy
H = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(H))
CAP = {}; _b = CM.build; _s = CM._seg; REC = []
def seg(c, strike, l):
    xy = _s(c, strike, l); REC.append(xy.copy()); return xy
def build(*a, **k):
    REC.clear(); m, info = _b(*a, **k); CAP['rec'] = list(REC); return m, info
CM._seg = seg; CM.build = build; Z.CM.build = build
IC = pd.read_csv(f'{ROOT}/data/ISC_interval_coordinates.csv'); IC['key'] = IC.interval.str.lower().str.replace('.', '', regex=False)
F = pd.read_csv(f'{ROOT}/data/borehole_fractures/fracture_depths.csv')
BINS = np.arange(0, 50.01, 2.0); out = {}
MAP = {}
for b in ('inj1', 'inj2', 'prp1', 'prp2', 'prp3'):
    ks = [k for k in Z.IVSEG if k.startswith(b)]; P = np.vstack([np.vstack(Z.IVSEG[k]) for k in ks]); c = P.mean(0); u = np.linalg.svd(P - c)[2][0]
    s = np.r_[[(Z.IVSEG[k][0] - c) @ u for k in ks], [(Z.IVSEG[k][1] - c) @ u for k in ks]]
    dep = np.r_[[IC.set_index('key').loc[k, 'top_m'] for k in ks], [IC.set_index('key').loc[k, 'bottom_m'] for k in ks]]
    fit = np.polyfit(s, dep, 1); MAP[b] = (c, u, fit)                                         # depth = fit[0] * s + fit[1]
def crossings(xy, c, u, L):
    a, bb = xy[:, :2], xy[:, 2:]; n = np.array([-u[1], u[0]]); da, db = (a - c) @ n, (bb - c) @ n; m = (da * db) < 0
    t = da[m] / (da[m] - db[m]); p = a[m] + t[:, None] * (bb - a)[m]; ok = ((p >= 0) & (p <= L)).all(1); return ((p - c) @ u)[ok]
def domain_depths(c, u, fit, L):
    """depth range of the borehole line inside the domain"""
    ts = []
    for i in range(2):
        if abs(u[i]) > 1e-12: ts += [(0 - c[i]) / u[i], (L - c[i]) / u[i]]
    ts = np.sort(ts)[1:3]; d = np.sort(np.polyval(fit, ts)); return max(d[0], 0.0), d[1]
counts = {b: [] for b in MAP}
for sd in range(3, 19):
    S = Z.setup(sd); L = S['model'].net.L; gen, keep = clip_xy(np.vstack(CAP['rec']), L); gen = gen[keep]
    for b, (c, u, fit) in MAP.items():
        z = np.polyval(fit, crossings(gen, c, u, L)); counts[b].append(np.histogram(z, BINS)[0])
for b, (c, u, fit) in MAP.items():
    d0, d1 = domain_depths(c, u, fit, L); Lb = float(F[F.borehole == b.upper()].borehole_length_m.iloc[0]); d1 = min(d1, Lb)
    zf = F[F.borehole == b.upper()].depth_m.values; inside = (BINS[:-1] >= d0) & (BINS[1:] <= d1)
    cm = np.array(counts[b]); m_p10 = cm[:, inside].sum(1) / (inside.sum() * 2.0); f_p10 = np.histogram(zf, BINS)[0][inside].sum() / (inside.sum() * 2.0)
    out[b] = dict(depth_range=[float(BINS[:-1][inside].min()), float(BINS[1:][inside].max())], field_P10=float(f_p10),
                  model_P10=[float(np.percentile(m_p10, 10)), float(np.median(m_p10)), float(np.percentile(m_p10, 90))],
                  field_bins=np.histogram(zf, BINS)[0].tolist(), model_bins_median=np.median(cm, 0).tolist(), model_bins_p90=np.percentile(cm, 90, 0).tolist(),
                  model_bins_p10=np.percentile(cm, 10, 0).tolist(), inside=inside.tolist(), depth_per_s=float(fit[0]))
    print(f"{v:9s} {b}: depth {out[b]['depth_range']} m  field P10 {f_p10:.2f}/m  model {np.median(m_p10):.2f} [{np.percentile(m_p10, 10):.2f}, {np.percentile(m_p10, 90):.2f}]  (depth per section m {fit[0]:.2f})", flush=True)
json.dump(dict(bins=BINS.tolist(), boreholes=out), open(f'out/concept_campaign/p10_{v}.json', 'w'))
