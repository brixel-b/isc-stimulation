"""audit_p2npp_v1.py (1 Jan 2027, audit before stage 2 of p2npp; Bernard 19:07). DESCRIPTIVE checks of the recalibration on pre′:
 check 1  the new code path, with the 23 Dec set-up (sitesec_v15, JGR interval T, no link) and the G1 state, must reproduce the 23 Dec
          Phase 2a medians at +3.0/H 20 (2.174712) and +3.5/H 20 (2.175904), line source, networks 4 7 9 12 13 17 19 20;
 check 5  attribution of the stage-1 move: the same two combinations with (B) + refit interval T (sitesec_v16, IV_T0=refit_v2), G1;
          (C) + inj2p4 link (sitesec_v17), G1; (D) + pre′ = the stage-1 cells (out/p2n_pp_v16u9_s1, read, not rerun).
Cells are computed exactly as p2n_run_v2.grid_job (same features, rows, residuals, objective), without the pre′ override for A-C.
usage (from dfnhm/examples/field_analysis/windows): OMP_NUM_THREADS=1 python3 -I -B audit_p2npp_v1.py --np 2 [--summary]
  -> out/audit_p2npp_v1/<config>/<shift>_<H>_1_<seed>.json ; --summary -> out/audit_p2npp_v1/summary.json"""
import os, sys, json, glob, argparse, itertools
from pathlib import Path
import numpy as np
from multiprocessing import Pool
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT as OUTROOT  # noqa: E402
A = argparse.ArgumentParser(); A.add_argument('--np', type=int, default=2); A.add_argument('--summary', action='store_true'); a = A.parse_args()
SEEDS = [4, 7, 9, 12, 13, 17, 19, 20]; COMBOS = [(3.0, 20), (3.5, 20)]
CFG = dict(A_dec23=dict(P2N_BC='noflow'),
           B_refit=dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v16', IV_T0='refit_v2'),
           C_link=dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2', LINK_FILE=str(OUTROOT / 'link_inj2p4_v1.json')))
O = OUTROOT / 'audit_p2npp_v1'


def cell(job):
    cfg, sh, H, sd = job; fn = O / cfg / f'{sh:+.1f}_{H}_1_{sd}.json'
    if fn.exists(): return 'kept'
    for k in ('OVR_SITESEC', 'IV_T0', 'LINK_FILE'): os.environ.pop(k, None)
    os.environ.update(CFG[cfg])
    import p2n_core as C
    I = C.setup_env('v16u8', dict(M14_SHIFT=sh, H=H, LINE=1), 160); M = C.Model(I, sd); fw = M.fw
    f = M.features(np.zeros(18)); rw = C.rows(False, M.pairs); r = C.residuals(f, rw)
    out = dict(config=cfg, shift=sh, H=H, line=1, seed=sd, obj=float(np.mean(r ** 2)), n=len(r), sitesec=fw.Z.__name__,
               T0_source=dict(fw.S.get('T0_SOURCE', {})), link=bool(os.environ.get('LINK_FILE')),
               noresp=int(sum(1 for p, k, y in rw if k == 'log_ton' and not f[p]['resp'])))
    fn.parent.mkdir(parents=True, exist_ok=True)
    with open(fn, 'x', encoding='utf-8') as h: json.dump(out, h, indent=1)
    return 'done'


if __name__ == '__main__':
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    if not a.summary:
        jobs = list(itertools.product(CFG, [c[0] for c in COMBOS], [20], SEEDS))
        with Pool(a.np, maxtasksperchild=1) as p: print(p.map(cell, jobs, chunksize=1)); sys.exit()
    fs = O / 'summary.json'; assert not fs.exists()
    S = {}
    for cfg in CFG:
        for sh, H in COMBOS:
            v = [json.loads(Path(f).read_text(encoding='utf-8')) for f in sorted(glob.glob(str(O / cfg / f'{sh:+.1f}_{H}_1_*.json')))]
            S[f'{cfg}|{sh}|{H}'] = dict(n=len(v), median_obj=float(np.median([x['obj'] for x in v])), median_noresp=float(np.median([x['noresp'] for x in v])),
                                        sitesec=sorted({x['sitesec'] for x in v}), link=sorted({x['link'] for x in v}))
    for sh, H in COMBOS:
        v = [json.loads(Path(f).read_text(encoding='utf-8')) for f in sorted(glob.glob(str(OUTROOT / 'p2n_pp_v16u9_s1' / '2a' / f'{sh:+.1f}_{H}_1_*.json')))]
        S[f'D_preprime|{sh}|{H}'] = dict(n=len(v), median_obj=float(np.median([x['obj'] for x in v])), median_noresp=float(np.median([x['noresp'] for x in v])))
    S['dec23_reference'] = {'3.0|20': 2.174712296060466, '3.5|20': 2.175904144111091}
    S['check1_pass'] = all(abs(S[f'A_dec23|{sh}|{H}']['median_obj'] - S['dec23_reference'][f'{sh}|{H}']) < 1e-6 for sh, H in COMBOS)
    with open(fs, 'x', encoding='utf-8') as h: json.dump(S, h, indent=1)
    print(json.dumps(S, indent=1))
