"""calib_v15 (13 Dec 2026; v15_prereg.md, tag v15-prereg-20261213) = calib_v13.py with two changes only: model module sitesec_v15
(GEN, SEALED_IMP, IV_COND from the environment / KEY=VAL; defaults = v15) and R_INT 2 m (as in Phase 2b; v13 used 0.5 m). Original docstring:
"""
"""v13 recalibration (12 Dec 2026): calib_v9.py (frozen) unchanged except the model module (sitesec_v13) and the v13 numerics
(defaults below, overridable by KEY=VAL): SITE_DX 0.25, M14_EPS_LAMBDA 0.5, TIME_SCHEME trbdf2, FEAT_GRID fixed, PROTO_DOMAIN proto_domain_v13.
PROTOCOL v9 stage 1 (and sensitivity re-calibrations): pre-stimulation calibration of the M14 network. Same objective, data and fitting as v7
(calib_HL_v7.py): median over seeds 3-8 of dlogT^2 + dlogS^2 + logdp^2 + 4 (1 - resp)^2, link table v12 (usable links for T/S), response over all 36 links.
Free: M14_SHIFT (overall log10 shift), H (rate per metre = 20/H) and source type (line/point). Usage: python calib_v9.py OUTDIR [--np N] [--fix H LINE] [KEY=VAL ...]"""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, glob, json, pickle, itertools, numpy as np, pandas as pd
from multiprocessing import Pool
F = pd.read_csv(str(_ROOT / 'data') + '/cri_paired_D_v12.csv')
SHIFTS = (-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0); HS = (5, 10, 20, 40); LINES = (1, 0); SEEDS = range(3, 9)
def run(a):
    out, extra, sh, H, line, sd = a; f = f'{out}/{sh:+.1f}_{H}_{line}_{sd}.pkl'
    if os.path.exists(f): return
    os.environ.update({**dict(SITE_DX='0.25', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', PROTO_DOMAIN='proto_domain_v13', SUB='1', BC='edge', SITE_L='80', R_INT='2', SS_M='1e-7', RATE_FAC=str(20 / H), OPEN_MODE='patch', FIT_WINDOWS='1', LINE=str(line),
                      OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', FIT_PROTO='v13', TAPER_R='0', SEG_RULES='1', MATCH_SRC_DP='0', TSTRUCT='m14', M14_SHIFT=str(sh)), **extra})   # v11: extra may override defaults (e.g. BC=tunnel); unchanged for v9
    import importlib, sitesec_v15 as sitesec; importlib.reload(sitesec)
    _, o, _ = sitesec.job(sd, full=False); L = o['links0']; r, t, s, d = [], [], [], []
    for _, x in F.iterrows():
        v = L[(x.source, x.obs)]; r.append(v[0])
        if x.usable and v[0] and v[3] > 0: t.append(np.log10(v[3] * H / x.T0)); s.append(np.log10(v[2] * H / x.S0)); d.append(np.log10(v[1] / x.D0))
    dp = [np.log10(v / sitesec.SRCDP[k][0]) for k, v in o['dpw']['pre'].items()]
    pickle.dump(dict(shift=sh, H=H, line=line, seed=sd, resp=np.mean(r), dlogT=np.median(t) if t else np.nan, dlogS=np.median(s) if s else np.nan, dlogD=np.median(d) if d else np.nan,
                     logdp=np.median(dp), nTS=len(t), cond=max(o['qc']['cond'].values()), m14_iv=o['qc'].get('m14_iv')), open(f, 'wb'))
def summarise(out):
    df = pd.DataFrame([pickle.load(open(f, 'rb')) for f in glob.glob(f'{out}/*.pkl')])
    g = df.groupby(['line', 'shift', 'H'])[['resp', 'dlogT', 'dlogS', 'dlogD', 'logdp', 'nTS']].median(); g['n'] = df.groupby(['line', 'shift', 'H']).size()
    g['score'] = g.dlogT ** 2 + g.dlogS ** 2 + g.logdp ** 2 + 4 * (1 - g.resp) ** 2; g = g.reset_index().sort_values('score'); g.to_csv(f'{out}_summary.csv', index=False)
    best = g.dropna(subset=['score']).iloc[0]; ch = dict(M14_SHIFT=float(best['shift']), H=float(best.H), LINE=int(best.line), score=float(best.score))
    json.dump(ch, open(f'{out}_choice.json', 'w')); return ch, g
if __name__ == '__main__':
    out = sys.argv[1]; os.makedirs(out, exist_ok=True); args = sys.argv[2:]
    NP = int(args[args.index('--np') + 1]) if '--np' in args else max(2, (os.cpu_count() or 4) // 2)
    fix = (float(args[args.index('--fix') + 1]), int(args[args.index('--fix') + 2])) if '--fix' in args else None
    extra = dict(a.split('=', 1) for a in args if '=' in a)
    shifts = tuple(float(x) for x in args[args.index('--shifts') + 1].split(',')) if '--shifts' in args else SHIFTS   # v11 (6 Dec 2026): grid extension; default unchanged
    grid = [(out, extra, sh, H, ln, sd) for sh, H, ln, sd in itertools.product(shifts, (fix[0],) if fix else HS, (fix[1],) if fix else LINES, SEEDS)]
    with Pool(NP) as p: p.map(run, grid, chunksize=1)
    ch, g = summarise(out); print('choice', ch); print(g.head(6).round(2).to_string(index=False))
