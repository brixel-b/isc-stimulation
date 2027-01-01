"""check_preprime_v2.py (1 Jan 2027, amendment 2 of p2npp, audit code_audit3 F9): checks before stage 2. Each configuration runs in its
own process (p2n_core.setup_env fixes the calibration per process, as in the grid runs).
 (a) preprime_v2.build returns arrays identical to preprime.build (b, s), at +3.0 and +3.5, on the 8 calibration and 9 field-like networks;
 (b) pre′ does not depend on the source type: line source 0 and 1 give identical b and s at +3.0 (networks 4, 7, 9, 12);
 (c) at +3.0, line 0, the transient mass balance passes for every source that carries a fitted row (networks 4, 7, 9, 12);
 (d) storage minimum and conditioning deviation per shift, -0.5 to +4.0, network 4 (where MA4 gives negative storage; F2).
Writes out/preprime_check_v2.json (refused if it exists).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B check_preprime_v2.py --np 2"""
import os, sys, json, argparse, itertools
from pathlib import Path
import numpy as np
from multiprocessing import Pool
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT  # noqa: E402
A = argparse.ArgumentParser(); A.add_argument('--np', type=int, default=2); a = A.parse_args()
FN = OUT / 'preprime_check_v2.json'
ENVV = dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2', LINK_FILE=str(OUT / 'link_inj2p4_v1.json'))


def job(j):
    kind, sh, ln, sd = j
    os.environ.update(ENVV)
    import p2n_core as C, preprime, preprime_v2
    from dfnhm.qc import transient_qc
    I = C.setup_env('v16u8', dict(M14_SHIFT=sh, H=20, LINE=ln), 160); M = C.Model(I, sd); fw = M.fw
    P2 = preprime_v2.build(fw, sh); out = dict(kind=kind, shift=sh, line=ln, seed=sd)
    if kind == 'a':
        P1 = preprime.build(fw, sh); out['identical'] = bool(np.array_equal(P1['b'], P2['b']) and np.array_equal(P1['s'], P2['s']))
    if kind == 'b':
        out['b'] = P2['b'].tolist(); out['s'] = P2['s'].tolist()
        if ln == 0:
            rw = C.rows(False, M.pairs); srcs = sorted({p[0] for p, k, y in rw}); sol = fw.LT(fw.m, b=P2['b'], s=P2['s']); q = []
            for src in srcs:
                q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
                r = transient_qc(sol, t, {int(fw.m.net.wells[src]): Q}); q.append(dict(src=src, ok=bool(r['ok']), rel=float(r['rel_mass_error'])))
            out['qc'] = q
    if kind == 'd':
        out.update({k: P2[k] for k in ('min_cell_storage', 'min_seg_storage', 'n_neg_cells', 'n_neg_sealed_cells', 'max_abs_dev')})
    return out


if __name__ == '__main__':
    assert not FN.exists(), FN
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    J = [('a', sh, 1, sd) for sd in [4, 7, 9, 12, 13, 17, 19, 20, 27, 59, 87, 194, 199, 202, 218, 231, 247] for sh in (3.0, 3.5)]
    J += [('b', 3.0, ln, sd) for sd in [4, 7, 9, 12] for ln in (1, 0)]
    J += [('d', sh, 1, 4) for sh in (-0.5, 0.0, 0.5, 1.0, 2.0, 3.0, 4.0)]
    with Pool(a.np, maxtasksperchild=1) as p: R = p.map(job, J, chunksize=1)
    res = dict(a={f"{r['seed']}|{r['shift']}": r['identical'] for r in R if r['kind'] == 'a'}, b={}, c={},
               d={str(r['shift']): {k: r[k] for k in ('min_cell_storage', 'min_seg_storage', 'n_neg_cells', 'n_neg_sealed_cells', 'max_abs_dev')} for r in R if r['kind'] == 'd'})
    for sd in [4, 7, 9, 12]:
        r1 = next(r for r in R if r['kind'] == 'b' and r['seed'] == sd and r['line'] == 1); r0 = next(r for r in R if r['kind'] == 'b' and r['seed'] == sd and r['line'] == 0)
        res['b'][str(sd)] = bool(r1['b'] == r0['b'] and r1['s'] == r0['s']); res['c'][str(sd)] = r0['qc']
    res['all_ok'] = bool(all(res['a'].values()) and all(res['b'].values()) and all(x['ok'] for v in res['c'].values() for x in v))
    with open(FN, 'x', encoding='utf-8') as h: json.dump(res, h, indent=1)
    print('a', all(res['a'].values()), '| b', all(res['b'].values()), '| c', all(x['ok'] for v in res['c'].values() for x in v))
    print('c max rel mass error', max(x['rel'] for v in res['c'].values() for x in v))
    print('d', json.dumps(res['d'], indent=1)); print('ALL OK' if res['all_ok'] else 'FAILED')
