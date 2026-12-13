"""v7: conducting discs opaque again (0.9 muddied the colours through the fault planes); fault planes fainter (0.13). v6: fault planes drawn over the full fault trace and +-40 m out of section, then cut at the box faces (in v5 they stopped inside the box);
conducting discs opacity 0.9; colour-bar title moved clear of the labels. v5: block = axis-aligned box spanned by the instrumented borehole intervals (INJ1, INJ2, PRP1-3 packer intervals, min/max of top/bottom
coordinates, ISC_interval_coordinates.csv): about 25 x 20 x 27 m; discs and fault planes cut exactly at the box faces; finer disc radial resolution for clean cut edges. v4: camera framed on the block (reset_camera after the direction), flat shading (no radial streaks), finer discs. v3: everything clipped to a block around the array (block-diagram view, 36 x 36 x 30 m, axis-aligned in E-N-Up), fainter
fault planes, view a from the strike + 45 deg diagonal. v2: explicit cameras with vertical up-axis (v1 used camera_position xy + azimuth/elevation, which tilted the view so steep faults
looked flat); fault strips more transparent. Illustrative 3D rendering of v15 network 27 (calibrated, prior centre). The model is 2D: each fracture trace in the section becomes a
disc (diameter = trace length, centred on the trace midpoint); its out-of-section tilt is taken from a logged fracture (ISC structure
logs) with the same in-section angle (+-5 deg, seeded random choice). Fault cores are drawn as planar strips (+-W m out of section)
oriented like the logged S1 / S3 shear-zone picks. Colour = calibrated log T (conducting); sealed fractures translucent grey.
No tunnel, no boreholes. For illustration only - not a 3D model."""
import os, json, numpy as np, pandas as pd, pyvista as pv
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'figures_out', 'dfn3d_v15_r27_7'); assert not os.path.exists(OUT + '.png')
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
    disc = pv.Disc(center=0.5 * (A3[k] + B3[k]), inner=0.0, outer=L / 2, normal=n, r_res=6, c_res=64)
    if d['sealed'][k]: seal_m.append(disc)
    else: disc.cell_data['logT'] = np.full(disc.n_cells, lt[k]); cond_m.append(disc)
cond = cond_m.combine().extract_surface(); seal = seal_m.combine().extract_surface()
# fault cores as strips
SZ = P[P.type.str.match(r'S[13] Shear')]; NF = {f: pole(SZ[SZ.type.str.startswith(f)].dd.values, SZ[SZ.type.str.startswith(f)].dip.values) for f in ('S1', 'S3')}
NF = {f: (lambda N: (lambda m: m / np.linalg.norm(m))(np.sign(N @ N.mean(0))[:, None].__mul__(N).mean(0)))(N) for f, N in NF.items()}
WOUT = 40.0; faults = []
for k in np.where(d['fault'])[0]:
    fam = FAM[d['zone'][k]]; a2, b2 = xy[k, :2].copy(), xy[k, 2:].copy(); dv = b2 - a2; L2 = np.linalg.norm(dv); dv /= L2
    s0, s1 = 0.0, L2; _unused = [(np.clip(((np.array([lo, [lo[0], hi[1]], hi, [hi[0], lo[1]]]) - a2) @ dv), 0, L2)).min(), (np.clip(((np.array([lo, [lo[0], hi[1]], hi, [hi[0], lo[1]]]) - a2) @ dv), 0, L2)).max()]
    p0, p1 = to3((a2 + s0 * dv)[None])[0], to3((a2 + s1 * dv)[None])[0]; t = p1 - p0; t /= np.linalg.norm(t)
    n = NF[fam] - (NF[fam] @ t) * t; n /= np.linalg.norm(n); u = np.cross(n, t)
    pts = np.array([p0 - WOUT * u, p1 - WOUT * u, p1 + WOUT * u, p0 + WOUT * u]); faults.append((pv.PolyData(pts, faces=[4, 0, 1, 2, 3]).triangulate().subdivide(3), fam))
pv.OFF_SCREEN = True
pl = pv.Plotter(shape=(1, 2), window_size=(2600, 1300), off_screen=True, lighting='light_kit'); pl.set_background('white')
IC = pd.read_csv(os.path.join(H, '..', '..', 'data', 'ISC_interval_coordinates.csv')); IC = IC[IC.interval.str.match(r'(INJ|PRP)\d\.P')]
BP = np.r_[IC[['x_top', 'y_top', 'z_top']].values, IC[['x_bot', 'y_bot', 'z_bot']].values]; bmin, bmax = BP.min(0), BP.max(0)
fc = 0.5 * (bmin + bmax); HB = 0.5 * (bmax - bmin); box = [bmin[0], bmax[0], bmin[1], bmax[1], bmin[2], bmax[2]]; print('box', np.round(box, 2))
# check: every box corner projects inside the 2D window used for the fractures
Cn = np.array([[x, y, z] for x in box[0:2] for y in box[2:4] for z in box[4:6]]); pc = np.c_[(Cn - c0) @ Vt[1] + S[0], -((Cn - c0) @ Vt[0]) + S[1]]
print('corners in window', bool(((pc >= lo) & (pc <= hi)).all()))
clip = lambda m: m.clip_box(box, invert=False).extract_surface(algorithm='dataset_surface') if m.n_points else m
cond, seal = clip(cond), clip(seal); faults = [(clip(f), fam) for f, fam in faults]; R = 4.2 * np.linalg.norm(HB)
outline = pv.Box(bounds=box).extract_all_edges()
st = np.radians(169 - 90); strike = np.array([np.sin(st), np.cos(st), 0.0])          # S1 dip direction ~169 deg -> strike ~79 deg
def cam(hdir_deg, elev_deg):
    h = np.radians(hdir_deg); e = np.radians(elev_deg); v = np.array([np.sin(h) * np.cos(e), np.cos(h) * np.cos(e), np.sin(e)])
    return [tuple(fc + R * v), tuple(fc), (0, 0, 1)]
views = [cam(169 - 90 + 45, 28), cam(169 - 90, 4)]                                  # a: oblique from above (SSE-ish); b: along the S1 strike
for j, cp in enumerate(views):
    pl.subplot(0, j)
    pl.add_mesh(seal, color='#bdbdbd', opacity=0.28, smooth_shading=False, specular=0.2)
    pl.add_mesh(cond, scalars='logT', cmap='viridis', clim=(-11, -5), smooth_shading=False, specular=0.45, specular_power=25, ambient=0.18, diffuse=0.85,
                show_scalar_bar=(j == 1), scalar_bar_args=dict(title='fracture log T (m²/s)', color='#333333', vertical=False, position_x=0.25, position_y=0.06, width=0.5, height=0.06, title_font_size=26, n_labels=4, label_font_size=22, fmt='%.0f'))
    for f, fam in faults: pl.add_mesh(f, color='#e66101' if fam == 'S1' else '#2e8b3a', opacity=0.13, smooth_shading=False, specular=0.3)
    pl.add_mesh(outline, color='#9a9a9a', line_width=1.2)
    pl.enable_anti_aliasing('ssaa'); pl.camera_position = cp; pl.reset_camera(bounds=box); pl.camera.zoom(1.15)
    pl.add_text(('a  oblique block view (up = vertical)' if j == 0 else 'b  looking along the fault strike (up = vertical)'), position='upper_left', font_size=14, color='#222222')
pl.add_text('S1 fault cores (orange)   S3 fault cores (green)   sealed fractures (grey)', position='lower_left', font_size=10, color='#444444')
pl.screenshot(OUT + '.png'); print('saved', OUT, 'discs', cond.n_cells and len(cond_m), len(seal_m))
