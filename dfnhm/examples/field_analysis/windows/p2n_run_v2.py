"""p2n_run_v2.py (1 Jan 2027, registration p2n_pp_prereg.md): Phase 2a global calibration (shift x H x line x networks) of the v16u9
reference ON ITS pre' BASELINE. New script; p2n_run.py stays frozen. Identical to p2n_run.py part 2a except:
  - model set-up = v16u9: v16u8 generator with sitesec_v17, IV_T0=refit_v2, LINK_FILE=out/link_inj2p4_v1.json, P2N_BC=noflow, site 160 m;
  - each cell is scored on pre' (preprime.build at the cell's shift) instead of G1 (multipliers 0);
  - every cell stores a QC record (dfnhm.qc.settings(), transient_qc for inj1p1, inj1p4, inj2p4, prp1p2 on pre'), gated: a failed check
    stops that cell (no file written, the run reports it);
  - outputs are JSON (no pickles), one file per cell, never overwritten; resumable;
  - the choice breaks ties deterministically: objective rounded to 1e-9, then line, shift, H ascending (standing rule 2).
Grid, networks, objective and edge-extension rule as registered on 22-23 Dec (p2n_prereg.md, p2n_v16u8_prereg.md).
usage (from dfnhm/examples/field_analysis/windows):  OMP_NUM_THREADS=1 python3 -I -B p2n_run_v2.py --np N [--smoke]
  --smoke: one cell (+3.0, H 20, line 1, network 4) into out/p2n/_smoke_v2/ (not part of the results), prints only QC and ok."""
import os, sys, json, glob, argparse, itertools
from pathlib import Path
import numpy as np
from multiprocessing import Pool

WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT as OUTROOT  # noqa: E402

A = argparse.ArgumentParser(); A.add_argument('--np', type=int, default=2); A.add_argument('--smoke', action='store_true'); a = A.parse_args()
SHIFTS = [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]; HS = (5, 10, 20, 40, 60, 80, 120); LINES = (0, 1)
SEEDS_2A = [4, 7, 9, 12, 13, 17, 19, 20]      # the screened networks of the 23 Dec v16u8 calibration (out/p2n/v16u8_L160_noflow/2a)
ENVV = dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2', LINK_FILE=str(OUTROOT / 'link_inj2p4_v1.json'))
QC_SOURCES = ('inj1p1', 'inj1p4', 'inj2p4', 'prp1p2')
OUT = OUTROOT / ('p2n_pp_smoke' if a.smoke else 'p2n_pp_v16u9')   # top-level in out/, so that extract_results.py can place the server archive
(OUT / '2a').mkdir(parents=True, exist_ok=True)


def save(fn, obj):
    fn = Path(fn); assert not fn.exists(), fn; tmp = fn.with_suffix(fn.suffix + '.part')
    with open(tmp, 'w', encoding='utf-8') as h: json.dump(obj, h, indent=1, default=float)
    os.replace(tmp, fn)


def cell_name(sh, H, ln, sd): return OUT / '2a' / f'{sh:+.1f}_{H}_{ln}_{sd}.json'


def grid_job(job):
    sh, H, ln, sd = job; fn = cell_name(sh, H, ln, sd)
    if fn.exists(): return 'kept'
    os.environ.update(ENVV)
    import p2n_core as C, preprime
    from dfnhm.qc import transient_qc, settings, gate
    from dfnhm.flow import L_MIN
    I = C.setup_env('v16u8', dict(M14_SHIFT=sh, H=H, LINE=ln), 160); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    assert fw.Z.__name__ == 'sitesec_v17' and os.environ.get('LINK_FILE'), fw.Z.__name__
    P = preprime.build(fw, sh); b, s = P['b'], P['s']
    sol = fw.LT(fw.m, b=b, s=s); qcs = []
    for src in QC_SOURCES:
        q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
        r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(src=src, n_steps=int(len(t)), t_max=float(t[-1])); qcs.append(r)
    try:
        qcg = gate(*qcs)
    except Exception as e:
        print('QC FAILED', sh, H, ln, sd, type(e).__name__, str(e)[:200], flush=True); return 'qc_failed'
    fw.properties = lambda *args, **kw: (b, s)                       # score the cell on pre'
    f = M.features(np.zeros(18)); rw = C.rows(False, M.pairs); r = C.residuals(f, rw)
    out = dict(shift=sh, H=H, line=ln, seed=sd, obj=float(np.mean(r ** 2)), n=len(r),
               noresp=int(sum(1 for p, k, y in rw if k == 'log_ton' and not f[p]['resp'])),
               preprime=dict(max_abs_dev_log=P['max_abs_dev'], closed_length_share=P['closed_length_share'], n_sealed_sub=P['n_sealed_sub']),
               qc=dict(settings=settings(), SITE_DX=os.environ.get('SITE_DX'), L_MIN=float(L_MIN), scheme=os.environ.get('TIME_SCHEME'),
                       time_grid=dict(t_min=1.0, per_decade=12, t_max='t* per source'), env={k: os.environ.get(k) for k in ENVV}, transient=qcg))
    save(fn, out)
    if a.smoke: print('smoke ok; QC max rel mass error', max(q['rel_mass_error'] for q in qcs), '; pre\' max |dev|', P['max_abs_dev'], flush=True)
    return 'done'


def choose(paths):
    import pandas as pd
    D = pd.DataFrame([json.loads(Path(f).read_text(encoding='utf-8')) for f in paths])
    D = D[['shift', 'H', 'line', 'seed', 'obj', 'noresp']]
    g = D.groupby(['line', 'shift', 'H']).agg(obj=('obj', 'median'), noresp=('noresp', 'median'), n=('seed', 'size')).reset_index()
    g['obj_r'] = g['obj'].round(9); g = g.sort_values(['obj_r', 'line', 'shift', 'H']).reset_index(drop=True)
    return g.iloc[0], g


def run(shifts):
    jobs = list(itertools.product(shifts, HS, LINES, SEEDS_2A))
    with Pool(a.np, maxtasksperchild=1) as p: st = p.map(grid_job, jobs, chunksize=1)
    if 'qc_failed' in st: sys.exit(f"{st.count('qc_failed')} cells failed QC: stopped before the choice")


if __name__ == '__main__':
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    if a.smoke:
        print(grid_job((3.0, 20, 1, 4))); sys.exit()
    fc = OUT / '2a_choice.json'; assert not fc.exists(), 'choice exists: never overwritten'
    sh = list(SHIFTS); ext = []
    run(sh)
    for _ in range(4):                                             # edge-extension rule as registered (p2n_run.part_2a)
        b, g = choose(sorted(glob.glob(str(OUT / '2a' / '*.json'))))
        if b['shift'] >= max(sh): new = max(sh) + 0.5
        elif b['shift'] <= min(sh): new = min(sh) - 0.5
        else: break
        sh.append(new); ext.append(new); print('edge -> extend to', new, flush=True); run([new])
    cells = sorted(glob.glob(str(OUT / '2a' / '*.json'))); assert len(cells) == len(sh) * len(HS) * len(LINES) * len(SEEDS_2A), len(cells)
    b, g = choose(cells); g.to_csv(OUT / '2a_summary.csv', index=False)
    old = g[(g['shift'] == 3.0) & (g['H'] == 20) & (g['line'] == 1)]
    save(fc, dict(M14_SHIFT=float(b['shift']), H=float(b.H), LINE=int(b.line), obj=float(b.obj), grid_extensions=ext, H_edge=bool(b.H in (min(HS), max(HS))),
                  model='v16u9_pp', site_l=160, n_cells=len(cells), runner_up=g.iloc[1][['line', 'shift', 'H', 'obj']].to_dict(),
                  rank_of_23dec_choice=int(old.index[0]) + 1 if len(old) else None, prereg='p2n_pp_prereg.md'))
    print('choice', fc.read_text(encoding='utf-8'))
