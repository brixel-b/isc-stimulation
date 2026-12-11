"""B3 quick upper bound on elastic clamping at the monitoring intervals. Implements the Docs-log entry
'2026-12-11 - B3 AMENDMENT (before any B3 computation): quick upper bound first' (rev 492). Every choice errs toward more clamping.
Patches: circular, uniform slip, centre = HS interval midpoint, plane = logged S1/S3 pick nearest the injection depth,
radius 1.3 x 90 % event radius, slip 1.5 x Krietsch mid-range (HS5: 1.5 x 1.25 mm). Rake: max over 0-345 deg in 15 deg steps
(superset of the logged 0-180: a sign flip of slip flips the stress, so 0-345 is the conservative reading of 'free rake').
Full space, G 25 GPa, nu 0.25; point displacement-discontinuity sources (moment density G(s n + n s)) on a 0.1 m grid, Kelvin
Green's function second derivatives (sympy). Clamping = largest compressive principal stress change at top/mid/bottom of each
monitoring interval, max over rake, |.| summed over the six HS. Conversion: Rice-type exponential (sigma* = 1 MPa) and
Barton-Bandis (v12; sigma_n' 3/5/8 MPa, b from pre-stimulation T, one fracture over the packer length); larger closure kept.
Code checks (printed, stored): mesh halving < 2 %, far field vs single point source < 2 % at r = 10a, equilibrium.
  python b3_bound.py -> figures_out/b3_bound[_k].json"""
import os, sys, json, glob, numpy as np, pandas as pd, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, '..')
from dfnhm.mechanics import FractureMechanics, barton_bandis, bb_invert
G, NU = 25e9, 0.25; LAM = 2 * G * NU / (1 - 2 * NU)
# ---- Kelvin Green's function and its second derivatives --------------------------------------------------------------
X = sp.symbols('x0:3', real=True); r = sp.sqrt(sum(x ** 2 for x in X))
Gk = [[((3 - 4 * NU) * (1 if i == j else 0) + X[i] * X[j] / r ** 2) / (16 * sp.pi * G * (1 - NU) * r) for j in range(3)] for i in range(3)]
D2 = sp.lambdify(X, [[[[sp.diff(Gk[i][p], X[q], X[k]) for k in range(3)] for q in range(3)] for p in range(3)] for i in range(3)], 'numpy')
def strain_kernel(R):
    """R: (n,3) obs - src. Returns K[n,i,k,p,q] = d/dx_k d/dxi_q G_ip = -d2G_ip/dx_q dx_k (displacement gradient per unit moment)."""
    A = D2(R[:, 0], R[:, 1], R[:, 2])
    A = np.array([[[[np.broadcast_to(np.asarray(A[i][p][q][k], float), (len(R),)) for k in range(3)] for q in range(3)] for p in range(3)] for i in range(3)])
    return -np.moveaxis(A, -1, 0).transpose(0, 1, 4, 2, 3)          # (n, i, k, p, q)
def stress_from_moments(obs, src, M):
    """obs (3,), src (n,3), M (n,3,3) moment per source -> stress (3,3), tension positive."""
    K = strain_kernel(obs[None, :] - src); gradu = np.einsum('nikpq,npq->ik', K, M)
    eps = 0.5 * (gradu + gradu.T); return LAM * np.trace(eps) * np.eye(3) + 2 * G * eps
def normal(dipdir, dip): a, d = np.radians(dipdir), np.radians(dip); return np.array([np.sin(a) * np.sin(d), np.cos(a) * np.sin(d), np.cos(d)])
def frame(n):
    st = np.cross([0, 0, 1.0], n); st = st / np.linalg.norm(st) if np.linalg.norm(st) > 1e-9 else np.array([1.0, 0, 0]); dp = np.cross(n, st)
    return st, dp
def patch(c, n, a, h):
    st, dp = frame(n); g = np.arange(-a + h / 2, a, h); U, V = np.meshgrid(g, g); m = U ** 2 + V ** 2 <= a ** 2
    return c + U[m][:, None] * st + V[m][:, None] * dp, h * h
def unit_stresses(obs, c, n, a, h, slip):
    """stress at obs for unit-rake components (strike slip, dip slip), each with |slip| = slip."""
    src, dA = patch(c, n, a, h); st, dp = frame(n); out = []
    for s in (st, dp):
        Mi = G * slip * dA * (np.outer(s, n) + np.outer(n, s)); out.append(stress_from_moments(obs, src, np.broadcast_to(Mi, (len(src), 3, 3))))
    return out
RAKES = np.radians(np.arange(0, 360, 15))
def max_clamp(S1, S2):
    best = 0.0
    for rk in RAKES:
        S = np.cos(rk) * S1 + np.sin(rk) * S2; e = np.linalg.eigvalsh(S).min(); best = max(best, -e)
    return best
# ---- code checks ---------------------------------------------------------------------------------------------------------
checks = {}
n0 = normal(0, 0); c0 = np.zeros(3); a0 = 2.0
for name, obs in (('near', np.array([0.5, 0.3, 1.0])), ('edge', np.array([2.4, 0.0, 0.6]))):
    s1 = unit_stresses(obs, c0, n0, a0, 0.1, 1e-3)[0]; s2 = unit_stresses(obs, c0, n0, a0, 0.05, 1e-3)[0]
    checks[f'mesh_halving_{name}'] = float(np.abs(s1 - s2).max() / np.abs(s2).max())
obs = np.array([12.0, 9.0, 14.0]); Sp = unit_stresses(obs, c0, n0, a0, 0.1, 1e-3)[0]
st, _ = frame(n0); A0 = np.pi * a0 ** 2; Mpt = G * 1e-3 * A0 * (np.outer(st, n0) + np.outer(n0, st))
Spt = stress_from_moments(obs, c0[None, :], Mpt[None]); checks['farfield_vs_point'] = float(np.abs(Sp - Spt).max() / np.abs(Spt).max())
def div_check(o, hstep=1e-3):
    d = np.zeros(3)
    for k in range(3):
        e = np.zeros(3); e[k] = hstep
        Sp_ = stress_from_moments(o + e, c0[None, :], Mpt[None]); Sm_ = stress_from_moments(o - e, c0[None, :], Mpt[None]); d += (Sp_[:, k] - Sm_[:, k]) / (2 * hstep)
    return float(np.linalg.norm(d) / (np.abs(stress_from_moments(o, c0[None, :], Mpt[None])).max() / np.linalg.norm(o)))
checks['equilibrium_rel'] = div_check(np.array([3.0, 2.0, 4.0]))
Sl = unit_stresses(np.array([0, 0, 0.05]), c0, n0, a0, 0.02, 1e-3)[0]; st0, _ = frame(n0)
checks['loop_centre_rel_err'] = float(abs(abs(st0 @ Sl @ n0) / (G * 1e-3 / a0) - (2 - NU) / (4 * (1 - NU))) / ((2 - NU) / (4 * (1 - NU))))   # Hirth & Lothe: tau = G b (2-nu) / (4 (1-nu) a)
print('checks', checks)
if os.environ.get('CHECKS_ONLY'): sys.exit(0)
assert checks['mesh_halving_near'] < 0.02 and checks['farfield_vs_point'] < 0.02 and checks['equilibrium_rel'] < 1e-3 and checks['loop_centre_rel_err'] < 0.02, checks
# ---- field geometry ------------------------------------------------------------------------------------------------------
C = pd.read_csv('../../data/ISC_interval_coordinates.csv')
def pick(bh, depth):
    S = pd.read_csv(glob.glob(f'/mnt/user-data/uploads/*{bh}_structures.txt')[0], sep='\t', skiprows=[1]); S['Type'] = S.Type.astype(str)
    s = S[S.Type.str.contains('Shear-zone') & S.Type.str.match(r'S[13]')]; r = s.loc[(s.Depth - depth).abs().idxmin()]; return float(r.Azimuth), float(r.Dip), float(r.Depth), r.Type
HS = dict(HS2=1.5 * 0.975, HS3=1.5 * 1.25, HS5=1.5 * 1.25, HS4=1.5 * 1.1, HS8=1.5 * 0.5, HS1=1.5 * 0.755)
RAD = {k: 1.3 * (3.1 if k == 'HS4' else 10.5) for k in HS}
patches = {}
for hs in HS:
    row = C[C.interval.str.startswith(hs + ' ')].iloc[0]; bh = row.interval.split('(')[1].strip(')')
    dd, dip, dep, typ = pick(bh, (row.top_m + row.bottom_m) / 2)
    patches[hs] = dict(c=np.array([row.x_mid, row.y_mid, row.z_mid]), n=normal(dd, dip), a=RAD[hs], slip_mm=HS[hs], pick=f'{bh} {typ} {dep} m, {dd}/{dip}')
T = pd.read_csv('figures_out/fs9_inputs_rows.csv', index_col=0); mon = T[T.role == 'monitoring']
Cm = C[C.kind == 'monitoring'].copy(); Cm['key'] = Cm.interval.str.replace('.', '', regex=False).str.lower(); Cm = Cm.set_index('key')
m = FractureMechanics(); RG, MU = 1000 * 9.82, 0.00089; rows = []
for iv, r in mon.iterrows():
    q = Cm.loc[iv]; pts = [np.array([q[f'x_{s}'], q[f'y_{s}'], q[f'z_{s}']]) for s in ('top', 'mid', 'bot')]
    per = {}
    for hs, P in patches.items():
        per[hs] = max(max_clamp(*unit_stresses(p, P['c'], P['n'], P['a'], 0.1, P['slip_mm'] * 1e-3)) for p in pts) / 1e6
    ds = sum(per.values())                                                     # MPa, summed bound
    dlog_exp = -ds / (1.0 * np.log(10))
    b = (12 * MU * 10 ** r.logT0 / RG) ** (1 / 3)                             # hydraulic aperture of one fracture carrying interval T
    dbb = []
    for s in (3e6, 5e6, 8e6):
        bz = float(bb_invert(np.array([b]), np.array([s]), m)[0]); b1 = float(barton_bandis(np.array([bz]), np.array([s + ds * 1e6]), m)[0][0])
        dbb.append(3 * np.log10(b1 / b))
    se = np.sqrt(r.se0 ** 2 + r.se1 ** 2); dl = r.logT1 - r.logT0
    rows.append(dict(interval=iv, clamp_bound_MPa=round(ds, 4), per_hs_MPa={k: round(v, 4) for k, v in per.items()}, dlogT_bound_exp=round(dlog_exp, 4),
                     dlogT_bound_bb=round(min(dbb), 4), dlogT_bound=round(min(dlog_exp, min(dbb)), 4), observed_dlogT=round(dl, 3),
                     sig_decrease=bool(dl < -2 * se)))
R = pd.DataFrame(rows).set_index('interval'); dec = R[R.sig_decrease]
reading = {iv: ('CLAMPING INSUFFICIENT (BOUND)' if abs(x.dlogT_bound_exp) < 0.5 * abs(x.observed_dlogT) and abs(x.dlogT_bound_bb) < 0.5 * abs(x.observed_dlogT) else 'MARGINAL')
           for iv, x in dec.iterrows()}
res = dict(checks=checks, patches={k: dict(centre=v['c'].round(2).tolist(), normal=v['n'].round(3).tolist(), radius_m=v['a'], slip_mm=v['slip_mm'], pick=v['pick']) for k, v in patches.items()},
           rows=R.reset_index().to_dict('records'), reading_per_decrease=reading,
           overall='FULL B3 NOT NEEDED: elastic stress shadowing cannot explain the losses' if all(v.startswith('CLAMPING') for v in reading.values()) else 'RUN FULL B3 (at least one marginal)')
st = 'figures_out/b3_bound'; j = 1
while os.path.exists(st + '.json'): st = f'figures_out/b3_bound_{j}'; j += 1
json.dump(res, open(st + '.json', 'w'), indent=1, default=float); print('written', st)
print(R.drop(columns=['per_hs_MPa']).to_string()); print(json.dumps(reading, indent=1)); print(res['overall'])
