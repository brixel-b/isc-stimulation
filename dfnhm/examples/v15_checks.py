"""v15 pre-registered checks (v15_prereg.md section 2, tag v15-prereg-20261213), run before Phase 2a. Usage: python3 v15_checks.py PART [SEED]
  geom SEED : (i) KS distance of generated open trace angles vs the log input (background / S1 / S3 populations); (ii) generated P21
              (all natural fractures, before removal of isolated clusters) by distance to the nearest S1 / S3 core vs the specified profile,
              central region only (> 10 m from the domain edge); (iii) open-fracture crossings per metre along the five projected boreholes
              (interval hull) vs logged open P10 over the same depths (report only; a 2D line count is not the 3D log P10).
  conn VER SEED : (v) stop rule: calib_v15.run at the v13 calibrated settings (F +3.5, H 5 m, point source, prior centre), model response
              over the 36 field-responding links of table v12 (the calibration's own detection rule: field-noise detection + Theis fit).
              VER v15 = defaults; VER v13 = GEN v13, SEALED_IMP 0, IV_COND raw, IV_NEAREST 0, R_INT 0.5 (= the frozen v13 calibration).
  summary   : verdicts. Outputs out/v15_checks/ (never overwritten)."""
import os, sys, json, glob, pickle, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
OUT = os.path.join(HERE, 'out', 'v15_checks'); os.makedirs(OUT, exist_ok=True); SEEDS = range(3, 19); GA = os.path.join(HERE, '..', '..', 'field_analysis', 'gen_v15', 'out')
ENV = dict(SITE_DX='0.25', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', PROTO_DOMAIN='proto_domain_v13', SUB='1', BC='tunnel', TUN_BUF='1.5', SITE_L='80',
           R_INT='2', SS_M='1e-7', RATE_FAC='4', OPEN_MODE='patch', LINE='0', TSTRUCT='m14', M14_SHIFT='3.5', FIT_PROTO='v13', SEG_RULES='1', MATCH_SRC_DP='0', TAPER_R='0')
part = sys.argv[1]
def wcdf(x, w, g): i = np.argsort(x); c = np.cumsum(w[i]) / w.sum(); return np.interp(g, x[i], c, left=0, right=1)
if part == 'geom':
    sd = int(sys.argv[2]); fn = os.path.join(OUT, f'geom_r{sd}.json'); assert not os.path.exists(fn)
    os.environ.update(ENV); import sitesec_v15 as Z
    rec = {}; _bn = Z.CM.build_network
    def bn(fr, *a, **k): rec['fr'] = fr; return _bn(fr, *a, **k)
    Z.CM.build_network = bn; S = Z.setup(sd); fr = rec['fr']; L = Z.L; FAM = np.array([n[:2] for n in Z.FNAMES])
    xy = fr.xy; ln = fr.length; nat = ~fr.is_fault & (ln > 0); ang = np.degrees(np.arctan2(xy[:, 2] - xy[:, 0], xy[:, 3] - xy[:, 1])) % 180
    zone = fr.zone; cores = [(xy[k], FAM[zone[k]]) for k in np.where(fr.is_fault)[0]]
    P = pd.read_csv(os.path.join(GA, 'picks_projected.csv')); P = P[P.type == 'Fracture']; w = (P.w * P.sx).values
    inp = dict(bg=P.dperp.values > 2, S1=((P.dperp <= 2) & (P.fam == 'S1')).values, S3=((P.dperp <= 2) & (P.fam == 'S3')).values)
    g = np.linspace(0, 180, 721); res = dict(seed=sd)
    popmask = dict(bg=nat & (zone < 0), S1=nat & (zone >= 0) & (FAM[np.clip(zone, 0, None)] == 'S1'), S3=nat & (zone >= 0) & (FAM[np.clip(zone, 0, None)] == 'S3'))
    res['KS'] = {k: float(np.max(np.abs(wcdf(ang[m & ~fr.sealed], np.ones((m & ~fr.sealed).sum()), g) - wcdf(P.ang.values[inp[k]], w[inp[k]], g)))) for k, m in popmask.items()}
    # (ii) P21 profile, central region
    def dist(Pp):
        out = np.full((len(Pp), 2), np.inf)
        for c, fm in cores:
            a, b = c[:2], c[2:]; ab = b - a; t = np.clip(((Pp - a) @ ab) / (ab @ ab), 0, 1); dd = np.hypot(*(Pp - (a + t[:, None] * ab)).T); j = 0 if fm == 'S1' else 1; out[:, j] = np.minimum(out[:, j], dd)
        return out
    gg = np.arange(10.125, L - 10, 0.25); X, Y = np.meshgrid(gg, gg); dg = dist(np.c_[X.ravel(), Y.ravel()])
    x = xy[nat]; l = ln[nat]; ns = np.maximum((l / 0.05).astype(int), 1); t = np.concatenate([(np.arange(n) + 0.5) / n for n in ns]); idx = np.repeat(np.arange(len(x)), ns)
    sp = x[idx, :2] + t[:, None] * (x[idx, 2:] - x[idx, :2]); lw = (l / ns)[idx]; cen = ((sp >= 10) & (sp <= L - 10)).all(1); ds = dist(sp[cen]); lw = lw[cen]
    edges = np.array([0, 0.5, 1, 2, 3, 6]); V = json.load(open(os.path.join(HERE, 'v15_spec.json'))) if os.path.exists(os.path.join(HERE, 'v15_spec.json')) else None
    from concept_model_v15 import V15
    bgT = V15['bg']['p21']; prof = {}
    for j, fam in enumerate(('S1', 'S3')):
        ng = (dg[:, j] <= dg[:, 1 - j]) if fam == 'S3' else (dg[:, j] < dg[:, 1 - j]); nsp = (ds[:, j] <= ds[:, 1 - j]) if fam == 'S3' else (ds[:, j] < ds[:, 1 - j])
        area = np.histogram(dg[ng, j], edges)[0] * 0.0625; got = np.histogram(ds[nsp, j], edges, weights=lw[nsp])[0] / np.maximum(area, 1e-9)
        A, be = V15['dz']['peak'][fam], V15['dz']['beta'][fam]
        spec = bgT + A * be * (np.exp(-edges[:-1] / be) - np.exp(-edges[1:] / be)) / np.diff(edges)
        prof[fam] = dict(edges=edges.tolist(), got=got.tolist(), spec=spec.tolist(), area=area.tolist())
    res['P21'] = prof
    # (iii) borehole line counts (open natural fractures)
    IC = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'ISC_interval_coordinates.csv')); IC['key'] = IC.interval.str.replace('.', '', regex=False).str.lower()
    p10 = {}
    for b in ('inj1', 'inj2', 'prp1', 'prp2', 'prp3'):
        ks = [k for k in Z.IVSEG if k.startswith(b)]; Pp = np.vstack([np.vstack(Z.IVSEG[k]) for k in ks]); c0 = Pp.mean(0); u = np.linalg.svd(Pp - c0)[2][0]; s_ = (Pp - c0) @ u
        A0, B0 = c0 + s_.min() * u, c0 + s_.max() * u; Lb = float(s_.max() - s_.min())
        m = nat & ~fr.sealed; a, bb = xy[m, :2], xy[m, 2:]
        def cr(o, d_, e): return (o[:, 0] - e[0]) * d_[1] - (o[:, 1] - e[1]) * d_[0]
        d1 = cr(a, B0 - A0, A0); d2 = cr(bb, B0 - A0, A0); e1 = cr(A0[None], bb - a, a) if False else None
        s1 = np.sign(d1) != np.sign(d2); da = bb - a; s3 = np.sign((A0[0] - a[:, 0]) * da[:, 1] - (A0[1] - a[:, 1]) * da[:, 0]) != np.sign((B0[0] - a[:, 0]) * da[:, 1] - (B0[1] - a[:, 1]) * da[:, 0])
        r = IC[IC.key.str.startswith(b)]; lo, hi = r.top_m.min(), r.bottom_m.max(); Fl = P[(P.bh == b.upper()) & (P.depth >= lo) & (P.depth <= hi)]
        p10[b] = dict(model=float((s1 & s3).sum() / Lb), log_open=float(len(Fl) / (hi - lo)), L_model=Lb, depth=[float(lo), float(hi)])
    res['P10'] = p10
    json.dump(res, open(fn, 'x'), indent=1); print(sd, 'KS', {k: round(v, 3) for k, v in res['KS'].items()}, flush=True)
elif part == 'conn':
    ver, sd = sys.argv[2], int(sys.argv[3]); d = os.path.join(OUT, f'conn_{ver}'); os.makedirs(d, exist_ok=True)
    import calib_v15 as C
    extra = dict(BC='tunnel', TUN_BUF='1.5')
    if ver == 'v13': extra.update(GEN='v13', SEALED_IMP='0', IV_COND='raw', IV_NEAREST='0', R_INT='0.5')
    C.run((d, extra, 3.5, 5, 0, sd)); r = pickle.load(open(os.path.join(d, f'+3.5_5_0_{sd}.pkl'), 'rb')); print(ver, sd, 'resp', round(r['resp'], 3), 'cond', round(r['cond'], 3), flush=True)
elif part == 'summary':
    fn = os.path.join(OUT, 'summary.json'); assert not os.path.exists(fn)
    G = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(OUT, 'geom_r*.json')))]
    ks = {k: float(np.median([g['KS'][k] for g in G])) for k in ('bg', 'S1', 'S3')}
    rat = {fam: np.median([np.array(g['P21'][fam]['got']) / np.array(g['P21'][fam]['spec']) for g in G], 0).tolist() for fam in ('S1', 'S3')}
    p10 = {b: dict(model=float(np.median([g['P10'][b]['model'] for g in G])), log_open=G[0]['P10'][b]['log_open']) for b in G[0]['P10']}
    C = {v: [pickle.load(open(f, 'rb')) for f in sorted(glob.glob(os.path.join(OUT, f'conn_{v}', '*.pkl')))] for v in ('v13', 'v15')}
    resp = {v: dict(median=float(np.median([c['resp'] for c in C[v]])), per_seed={int(c['seed']): float(c['resp']) for c in C[v]}, cond_max=float(max(c['cond'] for c in C[v]))) for v in C}
    out = dict(n_geom=len(G), KS_median=ks, KS_pass=bool(max(ks.values()) < 0.10), P21_ratio_median=rat,
               P21_pass=bool(all(abs(x - 1) <= 0.15 for fam in rat for x in rat[fam])), P10=p10, response=resp,
               STOP=bool(resp['v15']['median'] < 0.5))
    json.dump(out, open(fn, 'x'), indent=1); print(json.dumps(out, indent=1))
