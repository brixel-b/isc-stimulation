"""DESCRIPTIVE derivation of DFN generator inputs from the ISC borehole structure logs (13 Dec 2026, route B, before any v15 decision).
Boreholes INJ1, INJ2, PRP1-3 (structure logs, Krietsch/ISC televiewer picks: Depth, Azimuth = dip direction, Dip, Type).
Standard stereology: Terzaghi weight w = 1/max(|n.b|, sin(ALPHA_MIN)) (borehole axis b, unit pole n); P32 = sum(w)/L;
in-section trace intensity P21 = sum(w |n x ns|)/L (ns = section-plane normal); in-section trace angle uses the model convention of
concept_model._seg (direction (sin a, cos a) in model x, y; x = d.Vt1, y = -d.Vt0). Orientation distribution of traces in the section
is weighted by w |n x ns| (frequency of traces per unit area). Fault-related intensity: perpendicular distance of each pick to the
nearest logged S1/S3 shear-zone pick in the same borehole. Usage: python3 -I gen_v15_inputs.py OUTDIR"""
import sys, os, glob, json, numpy as np, pandas as pd
OUT = sys.argv[1]; assert not os.path.exists(os.path.join(OUT, 'gen_v15_inputs.json'))
ROOT = '/home/claude/audited'; UP = '/mnt/user-data/uploads'
G = json.load(open(f'{ROOT}/dfnhm/field/site_geom.json')); Vt = np.array(G['Vt']); ns = Vt[2] / np.linalg.norm(Vt[2])
IC = pd.read_csv(f'{ROOT}/data/ISC_interval_coordinates.csv')
def pole(dd, dip):
    dd, dip = np.radians(dd), np.radians(dip); return np.c_[np.sin(dip) * np.sin(dd), np.sin(dip) * np.cos(dd), np.cos(dip)]
def angle2d(n):
    t = np.cross(n, ns); x, y = t @ Vt[1], -(t @ Vt[0]); return np.degrees(np.arctan2(x, y)) % 180
def bh_axis(b):
    r = IC[IC.interval.str.upper().str.startswith(b)]; P = np.r_[r[['x_top', 'y_top', 'z_top']].values, r[['x_bot', 'y_bot', 'z_bot']].values]
    d = np.r_[r.top_m.values, r.bottom_m.values]; u = np.linalg.svd(P - P.mean(0))[2][0]
    if np.corrcoef((P - P.mean(0)) @ u, d)[0, 1] < 0: u = -u
    return u
res = {}; rows = []
for A in (10.0, 5.0):   # ALPHA_MIN: Terzaghi cap (10 deg = weight <= 5.8, the usual choice; 5 deg sensitivity)
    rows = []
    for b in ('INJ1', 'INJ2', 'PRP1', 'PRP2', 'PRP3'):
        S = pd.read_csv(glob.glob(f'{UP}/*-{b}_structures.txt')[0], sep='\t', skiprows=[1]); S = S[np.isfinite(S.Depth)]
        u = bh_axis(b); n = pole(S.Azimuth.values, S.Dip.values); c = np.abs(n @ u)
        w = 1 / np.maximum(c, np.sin(np.radians(A))); sx = np.linalg.norm(np.cross(n, ns), axis=1)
        Fz = S[S.Type.str.match(r'S[13] Shear')]; nF = pole(Fz.Azimuth.values, Fz.Dip.values)
        dperp = np.full(len(S), np.nan); fam = np.array([''] * len(S), dtype=object)
        if len(Fz):
            D = np.abs((S.Depth.values[:, None] - Fz.Depth.values[None]) * np.abs(nF @ u)[None])
            j = D.argmin(1); dperp = D[np.arange(len(S)), j]; fam = Fz.Type.str[:2].values[j]
        ang_f = angle2d(nF) if len(Fz) else np.array([])
        for k, r in enumerate(S.itertuples()):
            rows.append(dict(bh=b, depth=r.Depth, type=r.Type, dd=r.Azimuth, dip=r.Dip, alpha=float(np.degrees(np.arcsin(min(c[k], 1)))), w=w[k], sx=sx[k],
                             ang=float(angle2d(n[k:k + 1])[0]), dperp=dperp[k], fam=fam[k]))
        res.setdefault('bh', {})[b] = dict(L=float(S.Depth.max() - S.Depth.min()), dmin=float(S.Depth.min()), dmax=float(S.Depth.max()), axis=u.tolist(),
                                           fault_angles={t: [round(float(a), 1) for a, tt in zip(ang_f, Fz.Type) if tt.startswith(t)] for t in ('S1', 'S3')})
    D = pd.DataFrame(rows); Ltot = sum(v['L'] for v in res['bh'].values())
    op, qz = D[D.type == 'Fracture'], D[D.type == 'Quartz']; nat = D[D.type.isin(['Fracture', 'Quartz'])]
    def wq(x, wt, q): i = np.argsort(x); c = np.cumsum(wt[i]) / wt.sum(); return float(np.interp(q, c, x[i]))
    wt = (op.w * op.sx).values; a = op.ang.values
    bins = np.arange(0, 181, 15); h = np.histogram(a, bins, weights=wt)[0]; h0 = np.histogram(a, bins)[0]
    def frac(lo, hi, wts): m = (a >= lo) & (a < hi); return float(wts[m].sum() / wts.sum())
    out = dict(alpha_min_deg=A, n_open=len(op), n_quartz=len(qz), L_total_m=Ltot,
               sealed_frac_count=len(qz) / len(nat), sealed_frac_terzaghi=float(qz.w.sum() / nat.w.sum()),
               P10_open=len(op) / Ltot, P32_open=float(op.w.sum() / Ltot), P21_open_section=float((op.w * op.sx).sum() / Ltot),
               P32_all_natural=float(nat.w.sum() / Ltot), P21_all_natural_section=float((nat.w * nat.sx).sum() / Ltot),
               angle_hist_bins=bins.tolist(), angle_hist_weighted=(h / h.sum()).round(4).tolist(), angle_hist_raw=(h0 / h0.sum()).round(4).tolist(),
               frac_45_75_weighted=frac(45, 75, wt), frac_90_150_weighted=frac(90, 150, wt), frac_125_155_weighted=frac(125, 155, wt),
               median_angle_weighted=wq(a, wt, 0.5), quartiles_weighted=[wq(a, wt, 0.25), wq(a, wt, 0.75)], mean_alpha_open=float(op.alpha.mean()))
    # fault-related intensity: P32 of open fractures vs perpendicular distance to nearest logged S1/S3 pick (sampling length per bin from a 5 cm depth grid)
    edges = np.array([0, 0.5, 1, 2, 3, 5, 8, 12, 20]); prof = {}
    for famk in ('S1', 'S3', 'any'):
        Lb = np.zeros(len(edges) - 1); Nb = np.zeros(len(edges) - 1)
        for b in res['bh']:
            S = pd.read_csv(glob.glob(f'{UP}/*-{b}_structures.txt')[0], sep='\t', skiprows=[1]); S = S[np.isfinite(S.Depth)]
            Fz = S[S.Type.str.match(r'S[13] Shear')]; u = np.array(res['bh'][b]['axis']); nF = pole(Fz.Azimuth.values, Fz.Dip.values)
            z = np.arange(S.Depth.min(), S.Depth.max(), 0.05); Dz = np.abs((z[:, None] - Fz.Depth.values[None]) * np.abs(nF @ u)[None]); j = Dz.argmin(1)
            dz = Dz[np.arange(len(z)), j]; fz = Fz.Type.str[:2].values[j]; sel = (fz == famk) if famk != 'any' else np.ones(len(z), bool)
            Lb += np.histogram(dz[sel], edges)[0] * 0.05
            o = op[(op.bh == b) & ((op.fam == famk) if famk != 'any' else True)]; Nb += np.histogram(o.dperp.values, edges, weights=o.w.values)[0]
        prof[famk] = dict(edges=edges.tolist(), L=Lb.round(2).tolist(), P32=(Nb / np.maximum(Lb, 1e-9)).round(3).tolist())
    out['P32_vs_dperp'] = prof
    res[f'alpha{int(A)}'] = out
    if A == 10.0: D.to_csv(os.path.join(OUT, 'picks_projected.csv'), index=False)
json.dump(res, open(os.path.join(OUT, 'gen_v15_inputs.json'), 'x'), indent=1)
r = res['alpha10']; print(json.dumps({k: v for k, v in r.items() if k not in ('P32_vs_dperp',)}, indent=0)[:2500])
for k, v in r['P32_vs_dperp'].items(): print(k, 'L', v['L'], '\n   P32', v['P32'])
print('fault trace angles', {b: v['fault_angles'] for b, v in res['bh'].items()})
print('alpha5 P32_open', res['alpha5']['P32_open'], 'P21', res['alpha5']['P21_open_section'])
