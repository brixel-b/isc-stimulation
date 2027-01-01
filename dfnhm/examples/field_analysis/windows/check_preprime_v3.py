"""check_preprime_v3.py (1 Jan 2027, amendment 3 of p2npp): replaces check (b) of check_preprime_v2.py, which was ill-posed.
With point sources (line 0) the site model represents the boreholes differently: no borehole sub-cells, fewer fractures, and each interval
conditioned on one element (n_open = 1), so pre′ cannot be array-identical to line 1. The check is instead, per network (4, 7, 9, 12), +3.0:
 - line 0: pre′ conditioning exact (max |dev| <= 1e-12 log; with n_open = 1 no closed fracture enters the diagnostic sum);
 - closed (sealed) length share of line 0 within 0.01 of line 1;
 - every interval keeps at least one open element in both (no all-sealed case).
Writes out/preprime_check_v3.json (refused if it exists). usage: python3 -I -B check_preprime_v3.py --np 2"""
import os, sys, json, argparse
from pathlib import Path
import numpy as np
from multiprocessing import Pool
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT  # noqa: E402
A = argparse.ArgumentParser(); A.add_argument('--np', type=int, default=2); a = A.parse_args()
FN = OUT / 'preprime_check_v3.json'
ENVV = dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2', LINK_FILE=str(OUT / 'link_inj2p4_v1.json'))


def job(j):
    ln, sd = j; os.environ.update(ENVV)
    import p2n_core as C, preprime_v2
    I = C.setup_env('v16u8', dict(M14_SHIFT=3.0, H=20, LINE=ln), 160); fw = C.Model(I, sd).fw; P = preprime_v2.build(fw, 3.0); G = fw.S['sub']
    return dict(line=ln, seed=sd, nseg=len(P['b']), n_bh_sub=int(np.sum(G['bh'])), n_frac=int(len(fw.m.net.fr.sealed)), dev=P['max_abs_dev'],
                closed=P['closed_length_share'], min_open=int(min(c['n_open'] for c in P['cond'].values())), any_all_sealed=any(c['all_sealed'] for c in P['cond'].values()),
                min_cell_storage=P['min_cell_storage'])


if __name__ == '__main__':
    assert not FN.exists(), FN
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    with Pool(a.np, maxtasksperchild=1) as p: R = p.map(job, [(ln, sd) for sd in (4, 7, 9, 12) for ln in (0, 1)], chunksize=1)
    per = {}
    for sd in (4, 7, 9, 12):
        r0 = next(r for r in R if r['seed'] == sd and r['line'] == 0); r1 = next(r for r in R if r['seed'] == sd and r['line'] == 1)
        per[str(sd)] = dict(line0=r0, line1=r1, ok=bool(r0['dev'] <= 1e-12 and abs(r0['closed'] - r1['closed']) <= 0.01 and r0['min_open'] >= 1 and r1['min_open'] >= 1
                                                   and not r0['any_all_sealed'] and not r1['any_all_sealed'] and r0['min_cell_storage'] > 0))
    out = dict(per_network=per, all_ok=all(v['ok'] for v in per.values()))
    with open(FN, 'x', encoding='utf-8') as h: json.dump(out, h, indent=1)
    for sd, v in per.items(): print(sd, v['ok'], 'dev0', v['line0']['dev'], 'closed', round(v['line0']['closed'], 4), round(v['line1']['closed'], 4), 'nseg', v['line0']['nseg'], v['line1']['nseg'])
    print('ALL OK' if out['all_ok'] else 'FAILED')
