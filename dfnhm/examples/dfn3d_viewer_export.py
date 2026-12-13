"""Export the illustrative 3D disc rendering of v15 network 27 (same construction as fig_dfn3d_v5-v13: disc diameter = trace length,
out-of-section tilt from logged picks with the same in-section angle, seed 27) as meshes for the Plotly GTS borehole viewer.
Coordinates are GTS local (CH1903 - (667400, 158800, 1700) m), the frame of site_geom.json and ISC_interval_coordinates.csv.
Writes out/dfn3d/v15_r27_viewer_meshes.npz (full in-section window and box-clipped versions, section plane). For illustration only."""
import os, json, numpy as np, pandas as pd, pyvista as pv
H = os.path.dirname(os.path.abspath(__file__))
d = np.load(os.path.join(H, 'out', 'dfn3d', 'v15_r27_fractures.npz')); G = json.load(open(os.path.join(H, '..', 'field', 'site_geom.json')))
c0, Vt = np.array(G['c0']), np.array(G['Vt']); S = d['SHIFT']
P = pd.read_csv(os.path.join(H, '..', '..', 'field_analysis', 'gen_v15', 'out', 'picks_projected.csv'))
def pole(dd, dip): dd, dip = np.radians(dd), np.radians(dip); return np.c_[np.sin(dip) * np.sin(dd), np.sin(dip) * np.cos(dd), np.cos(dip)]
def to3(p): return c0 + (p[..., 0:1] - S[0]) * Vt[1] - (p[..., 1:2] - S[1]) * Vt[0]
nat = P[P.type.isin(['Fracture', 'Quartz'])]; Nn = pole(nat.dd.values, nat.dip.values); An = nat.ang.values
FAM = np.array([str(n)[:2] for n in d['FNAMES']]); rng = np.random.default_rng(27)
xy = d['xy']; A3, B3 = to3(xy[:, :2]), to3(xy[:, 2:]); mid2 = 0.5 * (xy[:, :2] + xy[:, 2:])
ang = np.degrees(np.arctan2(xy[:, 2] - xy[:, 0], xy[:, 3] - xy[:, 1])) % 180
# crop: in-section window around the array (same as the 2D figures)
ch = np.load(os.path.join(H, 'out', 'v15_char', 'v15_r27.npz')); X = ch['nodes']; W = json.loads(str(ch['wells'])); Pw = np.array([X[v] for v in W.values()])
lo, hi = Pw.min(0) - 14, Pw.max(0) + 14; inwin = (mid2 >= lo).all(1) & (mid2 <= hi).all(1)
lt = d['logT']; nf = ~d['fault'] & ~d['bh'] & inwin
cond_m, seal_m = pv.MultiBlock(), pv.MultiBlock(); vals = []
for k in np.where(nf)[0]:
    t = B3[k] - A3[k]; L = np.linalg.norm(t); t /= L
    dif = np.abs(((An - ang[k]) + 90) % 180 - 90); cand = np.where(dif <= 5)[0]; cand = cand if len(cand) else np.argsort(dif)[:5]
    n = Nn[rng.choice(cand)]; n = n - (n @ t) * t; n /= np.linalg.norm(n)
    disc = pv.Disc(center=0.5 * (A3[k] + B3[k]), inner=0.0, outer=L / 2, normal=n, r_res=1, c_res=36)
    disc.cell_data['logT'] = np.full(disc.n_cells, lt[k]); disc.cell_data['fid'] = np.full(disc.n_cells, k)
    if d['sealed'][k]: seal_m.append(disc)
    else: disc.cell_data['logT'] = np.full(disc.n_cells, lt[k]); cond_m.append(disc)
cond = cond_m.combine().extract_surface(); seal = seal_m.combine().extract_surface()
OUTN = os.path.join(H, 'out', 'dfn3d', 'v15_r27_viewer_meshes.npz'); assert not os.path.exists(OUTN)
IC = pd.read_csv(os.path.join(H, '..', '..', 'data', 'ISC_interval_coordinates.csv')); IC = IC[IC.interval.str.match(r'(INJ|PRP)\d\.P')]
BP = np.r_[IC[['x_top', 'y_top', 'z_top']].values, IC[['x_bot', 'y_bot', 'z_bot']].values]; bmin, bmax = BP.min(0), BP.max(0)
box = [bmin[0], bmax[0], bmin[1], bmax[1], bmin[2], bmax[2]]
clip = lambda m: m.clip_box(box, invert=False).extract_surface(algorithm='dataset_surface').triangulate() if m.n_points else m
def tri(m):
    m = m.triangulate(); f = m.faces.reshape(-1, 4)[:, 1:]; return m.points, f, m.cell_data['logT'], m.cell_data['fid']
out = {}
for tag, m in (('cond_full', cond), ('seal_full', seal), ('cond_box', clip(cond)), ('seal_box', clip(seal))):
    p, f, lt_, fid = tri(m); out[tag + '_p'], out[tag + '_f'], out[tag + '_logT'], out[tag + '_fid'] = p, f, lt_, fid
    e = m.clean().extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False, non_manifold_edges=False)
    ls = e.lines.reshape(-1, 3)[:, 1:]; out[tag + '_edges'] = e.points[ls]; print(tag, len(f), 'triangles', len(ls), 'edge segments')
corn2 = np.array([lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]]); out['section_window'] = to3(corn2)
nsec = np.array(G['Vt'][2]); nsec = nsec / np.linalg.norm(nsec)
sec = clip(pv.Plane(center=tuple(c0), direction=tuple(nsec), i_size=200, j_size=200, i_resolution=1, j_resolution=1))
out['section_box_p'] = sec.points; out['section_box_f'] = sec.faces.reshape(-1, 4)[:, 1:]
e = sec.extract_feature_edges(boundary_edges=True, feature_edges=False, manifold_edges=False, non_manifold_edges=False); out['section_box_edges'] = e.points[e.lines.reshape(-1, 3)[:, 1:]]
out['box'] = np.array(box); np.savez(OUTN, **out); print('saved', OUTN, 'box', np.round(box, 2))
