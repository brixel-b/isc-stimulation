"""Correlation dimension D2 of the v6 site DFNs (Bonnet et al. 2001; Bour & Davy 1999).
C(r) = fraction of point pairs closer than r, edge-corrected by using as reference points only those at least r_max from the domain edge.
Point sets (natural fractures = background + fault damage zones; cores and packed intervals excluded), using generation centres:
  generated DFN: all fractures whose centre lies in the domain (bg = background only; dz = damage only);
  flow network: only fractures kept after pruning isolated ones (what the flow model sees);
  traces: points every 0.25 m along the flow-network traces (mass dimension of the trace set).
D2 = slope of log C vs log r over 2-16 m (above l_min = 1 m, below L/5). 16 networks per type."""
import os, sys, json, numpy as np
from scipy.spatial import cKDTree
VAR = {'sparse': dict(BG_P21='0.4'), 'short': dict(BG_ALPHA='3.0'), 'baseline': {}, 'long': dict(BG_ALPHA='2.0'), 'dense': dict(BG_P21='1.2')}
v = sys.argv[1]
os.environ.update(SITE_L='80', LINE='1', SEG_RULES='1', ALPHA='1e5', BG='1e3', RATE_FAC='2', **VAR[v])
import sitesec as Z, concept_model as CM
from dfnhm.geometry import clip_xy
CAP = {}; _b = CM.build; _s = CM._seg; REC = []
def seg(c, strike, l):
    xy = _s(c, strike, l); REC.append((np.atleast_2d(np.asarray(c, float)).copy(), xy.copy())); return xy
def build(*a, **k):
    REC.clear(); m, info = _b(*a, **k); CAP['info'] = info; CAP['rec'] = list(REC); return m, info
CM._seg = seg; CM.build = build; Z.CM.build = build
R = np.geomspace(0.5, 32, 25); FIT = (R >= 2) & (R <= 16); RMAX = 16.0

def corr(P, L):
    """edge-corrected correlation integral: reference points >= RMAX from the edge, partners anywhere."""
    P = P[((P >= 0) & (P <= L)).all(1)]
    ref = P[((P >= RMAX) & (P <= L - RMAX)).all(1)]; t = cKDTree(P)
    if len(ref) < 10: return None
    n = np.array([t.query_ball_point(ref, r, return_length=True).sum() - len(ref) for r in R], float)
    return n / (len(ref) * (len(P) - 1))

KEYS = ('generated', 'generated_bg', 'generated_dz', 'flow_network', 'traces'); out = {k: [] for k in KEYS}; stat = []
for sd in range(3, 19):
    S = Z.setup(sd); net = S['model'].net; fr = net.fr; pop = np.asarray(CAP['info']['pop']); L = net.L
    cs, raw, lab = [], [], []
    for i, (c, xy) in enumerate(CAP['rec']):
        cs.append(c); raw.append(xy); lab += ['background' if i == len(CAP['rec']) - 1 else 'damage'] * len(c)
    C = np.vstack(cs); RAW = np.vstack(raw); lab = np.array(lab)
    _, keep = clip_xy(RAW, L); inside = ((C >= 0) & (C <= L)).all(1)
    n_core = int((pop == 'core').sum())
    post = np.r_[np.full(n_core, -1), np.flatnonzero(keep)]          # post-clip order: cores first, then generated fractures in order
    kept_gen = post[net.kept[net.kept < len(post)]]; kept_gen = kept_gen[kept_gen >= 0]
    fl = np.zeros(len(C), bool); fl[kept_gen] = True
    assert (lab[fl] == pop[(pop == 'background') | (pop == 'damage')]).all(), 'alignment'
    nat = np.isin(pop, ['background', 'damage']); xy = fr.xy.reshape(-1, 2, 2)[nat]
    pts = np.vstack([a + np.linspace(0, 1, max(2, int(np.ceil(np.linalg.norm(b - a) / 0.25)) + 1))[:, None] * (b - a) for a, b in xy])
    sets = dict(generated=C[inside], generated_bg=C[inside & (lab == 'background')], generated_dz=C[inside & (lab == 'damage')],
                flow_network=C[fl & inside], traces=pts)
    for k, P in sets.items():
        Cr = corr(P, L)
        if Cr is not None and (Cr[FIT] > 0).all(): out[k].append(Cr.tolist())
    stat.append(dict(seed=sd, n_generated=int(inside.sum()), n_flow=int((fl & inside).sum()), frac_kept=float((fl & inside).sum() / inside.sum())))
print(v, 'fraction of generated fractures kept in the flow network: %.2f' % np.median([x['frac_kept'] for x in stat]))
res = dict(variant=v, r=R.tolist(), fit=[2, 16], C=out, counts=stat)
for k, Cs in out.items():
    Cs = np.array(Cs); sl = [np.polyfit(np.log10(R[FIT]), np.log10(C[FIT]), 1)[0] for C in Cs]
    res[f'D2_{k}'] = [float(np.median(sl)), float(np.percentile(sl, 10)), float(np.percentile(sl, 90))]
    print(f'{v:9s} {k:10s} D2 = {np.median(sl):.2f} [{np.percentile(sl, 10):.2f}, {np.percentile(sl, 90):.2f}]  (n {len(sl)})', flush=True)
os.makedirs('out/concept_campaign/corr_dim', exist_ok=True); json.dump(res, open(f'out/concept_campaign/corr_dim/{v}.json', 'w'))
