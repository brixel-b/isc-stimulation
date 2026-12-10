"""B1 step 0 (geometry only; no strain data are read): identifiability of the opening/slip split from FBG axial strain.
Implements step 0 of B1 in the Docs-log entry '2026-12-11 - PRE-REGISTRATION (not yet run): bridges B1-B4, B6' (approved 00:30).
For each HS: the stimulated zone (interval -> zone from hs_injection.csv), its crossings in FBS1-FBS3 (model intersection with the
GTS viewer fault mid-surfaces, matched to logged S1/S3 picks; rawcri/geol/sz_crossings.csv; picks > 2 m from the model are rejected),
angle between borehole axis and fault plane (n.b from the logged pick at the crossing; azimuth column = dip direction, F9),
distance crossing -> injection point (viewer frame), and the HS cloud radius (90 % of events, log 9 Dec).
Identifiability: two crossings of the same zone inside the cloud radius, and the 2x2 system [n.b_i, |s.b|_i] has condition number < 5.
|s.b| is taken at its maximum (slip direction aligned with the projected borehole axis), the most favourable case: any other slip
direction lowers the shear row. Reading: B1 proceeds only if >= 4 HS are identifiable; otherwise 'NOT RESOLVED' (pre-registered).
  python b1_step0.py <gts_boreholes html> -> figures_out/b1_step0[_k].json"""
import os, sys, re, json, base64, glob, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
html = sys.argv[1]
h = open(html, encoding='utf8').read(); data = json.loads(re.search(r'Plotly\.newPlot\(\s*"[^"]+",\s*(\[.*?\])\s*,\s*\{', h, re.S).group(1))
def arr(v):
    if isinstance(v, dict): return np.frombuffer(base64.b64decode(v['bdata']), dtype=np.dtype(v['dtype'])).astype(float)
    return np.array(v, float)
T = {t['name']: t for t in data if 'name' in t}
def poly(b):
    t = T[b]; P = np.c_[[arr(t[k]).ravel() for k in 'xyz']].T; P = P[np.isfinite(P).all(1)]
    return P, np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
def at(b, d):
    P, L = poly(b); i = min(np.searchsorted(L, d) - 1, len(P) - 2); i = max(i, 0); f = (d - L[i]) / (L[i + 1] - L[i])
    return P[i] + f * (P[i + 1] - P[i]), (P[i + 1] - P[i]) / np.linalg.norm(P[i + 1] - P[i])
def normal(dipdir, dip): a, d = np.radians(dipdir), np.radians(dip); return np.array([np.sin(a) * np.sin(d), np.cos(a) * np.sin(d), np.cos(d)])
X = pd.read_csv('/home/claude/rawcri/geol/sz_crossings.csv'); X = X[X.borehole.str.startswith('FBS') & (X.miss_m.abs() <= 2)]
C = pd.read_csv('../../data/ISC_interval_coordinates.csv'); C = C[C.kind == 'stimulation']
HS = {'HS2': ('inj1p1', 'S1.2'), 'HS3': ('inj1p2', 'S1.1'), 'HS5': ('inj1p3', 'S3.2'), 'HS4': ('inj1p4', 'S3.1'), 'HS8': ('inj1p5', 'S1.0'), 'HS1': ('inj2p1', 'S1.3')}
RAD = {'HS2': 10.5, 'HS3': 10.5, 'HS5': 10.5, 'HS4': 3.1, 'HS8': 10.5, 'HS1': 10.5}   # 90 % event radius; log 9 Dec: 9-10.5 m except HS4 3.1 m (upper value used: favourable)
Z = pd.read_csv('../../data/fs9/hs_injection.csv'); zmap = dict(zip(Z.interval, Z.shear_zone))
rows, out = [], {}
for hs, (iv, zone) in HS.items():
    assert zmap[iv] == zone
    c = C[C.interval.str.startswith(hs + ' ')].iloc[0]; inj = np.array([c.x_mid, c.y_mid, c.z_mid])
    cr = []
    for _, x in X[X.zone == zone].iterrows():
        S = pd.read_csv(glob.glob(f'/mnt/user-data/uploads/*{x.borehole}_structures.txt')[0], sep='\t', skiprows=[1]); S['Type'] = S.Type.astype(str)
        pk = S[S.Type.str.contains('Shear')]; r = pk.loc[(pk.Depth - x.log_depth).abs().idxmin()]
        p, bvec = at(x.borehole, x.model_depth); nb = abs(normal(r.Azimuth, r.Dip) @ bvec)
        cr.append(dict(hs=hs, zone=zone, borehole=x.borehole, log_depth=float(x.log_depth), pick_dipdir=float(r.Azimuth), pick_dip=float(r.Dip),
                       n_dot_b=round(float(nb), 3), angle_bh_to_plane_deg=round(float(np.degrees(np.arcsin(min(nb, 1)))), 1), shear_proj_max=round(float(np.sqrt(1 - nb ** 2)), 3),
                       dist_to_injection_m=round(float(np.linalg.norm(p - inj)), 2), within_cloud=bool(np.linalg.norm(p - inj) <= RAD[hs])))
    rows += cr; ok = [q for q in cr if q['within_cloud']]
    cond = None
    if len(ok) >= 2:
        best = None
        for i in range(len(ok)):
            for j in range(i + 1, len(ok)):
                M = np.array([[ok[i]['n_dot_b'], ok[i]['shear_proj_max']], [ok[j]['n_dot_b'], ok[j]['shear_proj_max']]]); k = float(np.linalg.cond(M))
                best = k if best is None or k < best else best
        cond = best
    out[hs] = dict(zone=zone, n_crossings=len(cr), n_within_cloud=len(ok), best_condition_number=cond,
                   identifiable=bool(cond is not None and cond < 5))
n_id = sum(v['identifiable'] for v in out.values())
res = dict(crossings=rows, per_hs=out, n_identifiable=n_id, reading='PROCEED' if n_id >= 4 else 'NOT RESOLVED',
           note='FBS2 crossing of S1.0 rejected (pick 10 m from model). Cloud radius: upper value (favourable).')
os.makedirs('figures_out', exist_ok=True); st = 'figures_out/b1_step0'; j = 1
while os.path.exists(st + '.json'): st = f'figures_out/b1_step0_{j}'; j += 1
json.dump(res, open(st + '.json', 'w'), indent=1); print('written', st)
print(pd.DataFrame(rows).to_string(index=False)); print(json.dumps(out, indent=1)); print(res['reading'], n_id)
