"""p2n_run_v4.py (1 Jan 2027; p2n_pp_prereg.md + p2n_pp_amend1.md + p2n_pp_amend2.md): STAGE 2 of the recalibration on pre′ of v16u9
= the full registered Phase 2a grid, with the fixes of the 1 Jan audit (audit/code_audit3_20270101, audit_p2npp_v1). p2n_run_v2.py and
p2n_run_v3.py stay frozen. Cell computation as p2n_run_v2.grid_job, with these changes (amendment 2):
  F2  pre′ from preprime_v2 (identical arrays to preprime), which also records the minimum sub-cell and segment storage; a combination with
      any cell of negative sub-cell storage is reported but excluded from the choice;
  F3  transient QC on EVERY source that carries a fitted row (9 sources), gated;
  F5  each cell records the settings the modules actually resolved (model environment after setup_env, CAL file, H, rate factor, site
      module, interval-T source), the SHA-256 of the link file and the git commit and dirty state of the repository;
  F6  cross-machine gate: the 96 stage-1 window cells are computed first and compared with out/p2n_pp_v16u9_s1 (objective within 1e-6
      relative, identical noresp); any difference stops the run before the rest of the grid;
  F10 the run refuses to start if any model switch (or OVR_*) other than the registered ones is set in the launching environment.
Grid, networks, objective, median choice, edge-extension rule and tie rule as registered.
usage (from dfnhm/examples/field_analysis/windows): OMP_NUM_THREADS=1 python3 -I -B p2n_run_v4.py --np N [--smoke]
  --smoke: two cells (+3.0/H 20/network 4, line 1 and line 0) into out/p2n_pp_smoke_v4/ (not results); prints QC, storage and ok only.
  -> out/p2n_pp_v16u9_s2/2a/<shift>_<H>_<line>_<seed>.json, gate.json, 2a_summary.csv, 2a_choice.json"""
import os, sys, json, glob, argparse, itertools, hashlib, subprocess
from pathlib import Path
import numpy as np
from multiprocessing import Pool

WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT as OUTROOT  # noqa: E402

A = argparse.ArgumentParser(); A.add_argument('--np', type=int, default=2); A.add_argument('--smoke', action='store_true'); a = A.parse_args()
SHIFTS = [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]; HS = (5, 10, 20, 40, 60, 80, 120); LINES = (0, 1)
SEEDS_2A = [4, 7, 9, 12, 13, 17, 19, 20]
WIN = dict(shifts=[2.5, 3.0, 3.5, 4.0], H=(10, 20, 40), lines=(1,)); S1 = OUTROOT / 'p2n_pp_v16u9_s1' / '2a'; GATE_REL = 1e-6
LINK = OUTROOT / 'link_inj2p4_v1.json'
ENVV = dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2', LINK_FILE=str(LINK))
# every environment switch read by the model code (p2n_core, inv1_core, sitesec_v15-17, concept models, dfnhm), 1 Jan 2027
MODEL_KEYS = ('ALPHA BC BG BG_ALPHA BG_BUFFER BG_P21 BG_SEMICORR BH_STORE BRIDGE_FILE CAL_FILE COND C_IV DELTA DFN_LMIN DSCALE DT_PER_DEC '
              'DZ_ALPHA DZ_LMAX ENV_OVERRIDE EV_DIST FEAT_GRID FIT_WINDOWS F_CLOSE F_OPEN GEN HS1Z IV_COND IV_NEAREST IV_T0 LAM LINE LINK_FILE '
              'M14_A M14_B M14_CORE_S1 M14_CORE_S3 M14_CORE_SIG M14_EPS_LAMBDA M14_SHIFT M14_SIG NP OPEN_MODE P2N_BC P2N_SITE_L P2N_TMP '
              'PROTO_DOMAIN RATE_FAC R_INT SAVE_CURVES SEALED_IMP SEG_RULES SITESEC SITE_DX SITE_L SKIN_W SM_CELL SM_DIST SS_M SUB SUB_DS TAG '
              'TAPER_R TIME_SCHEME TSTRUCT TUN_BUF TUN_SKIN T_INJ2P4 V15_BG_P21 V15_DZ_PEAK_S1 V15_DZ_PEAK_S3 V15_DZ_SEAL_S1').split()
ALLOWED_AT_LAUNCH = set(ENVV) | {'P2N_TMP'}
OUT = OUTROOT / ('p2n_pp_smoke_v4' if a.smoke else 'p2n_pp_v16u9_s2'); (OUT / '2a').mkdir(parents=True, exist_ok=True)


def git_state():
    try:
        c = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        d = subprocess.run(['git', 'status', '--porcelain', '--untracked-files=no'], cwd=ROOT, capture_output=True, text=True).stdout.strip()
        return dict(commit=c, dirty=bool(d))
    except OSError as e:
        return dict(commit=None, dirty=None, error=type(e).__name__)


GIT = git_state(); LINK_SHA = hashlib.sha256(LINK.read_bytes()).hexdigest()


def save(fn, obj):
    fn = Path(fn); assert not fn.exists(), fn; tmp = fn.with_suffix(fn.suffix + '.part')
    with open(tmp, 'w', encoding='utf-8') as h: json.dump(obj, h, indent=1, default=float)
    os.replace(tmp, fn)


def cell_name(sh, H, ln, sd): return OUT / '2a' / f'{sh:+.1f}_{H}_{ln}_{sd}.json'


def grid_job(job):
    sh, H, ln, sd = job; fn = cell_name(sh, H, ln, sd)
    if fn.exists(): return 'kept'
    os.environ.update(ENVV)
    import p2n_core as C, preprime_v2
    from dfnhm.qc import transient_qc, settings, gate
    from dfnhm.flow import L_MIN
    I = C.setup_env('v16u8', dict(M14_SHIFT=sh, H=H, LINE=ln), 160); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    assert fw.Z.__name__ == 'sitesec_v17' and os.environ.get('LINK_FILE') == str(LINK), fw.Z.__name__
    cal = json.loads(Path(os.environ['CAL_FILE']).read_text(encoding='utf-8'))
    assert (cal['M14_SHIFT'], cal['H'], cal['LINE']) == (float(sh), float(H), int(ln)), cal
    P = preprime_v2.build(fw, sh); b, s = P['b'], P['s']
    rw = C.rows(False, M.pairs); srcs = sorted({p[0] for p, k, y in rw})
    sol = fw.LT(fw.m, b=b, s=s); qcs = []
    for src in srcs:
        q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12))
        r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(src=src, n_steps=int(len(t)), t_max=float(t[-1])); qcs.append(r)
    try:
        qcg = gate(*qcs)
    except Exception as e:
        print('QC FAILED', sh, H, ln, sd, type(e).__name__, str(e)[:200], flush=True); return 'qc_failed'
    fw.properties = lambda *args, **kw: (b, s)                       # score the cell on pre′
    f = M.features(np.zeros(18)); r = C.residuals(f, rw)
    resolved = {k: os.environ[k] for k in MODEL_KEYS if k in os.environ}
    out = dict(shift=sh, H=H, line=ln, seed=sd, obj=float(np.mean(r ** 2)), n=len(r),
               noresp=int(sum(1 for p, k, y in rw if k == 'log_ton' and not f[p]['resp'])),
               preprime={k: P[k] for k in ('max_abs_dev', 'closed_length_share', 'n_sealed_sub', 'min_cell_storage', 'min_seg_storage', 'n_neg_cells', 'n_neg_sealed_cells')},
               negative_storage=bool(P['n_neg_cells'] > 0),
               qc=dict(settings=settings(), L_MIN=float(L_MIN), time_grid=dict(t_min=1.0, per_decade=12, t_max='t* per source'),
                       sources_checked=srcs, transient=qcg),
               resolved=dict(env=resolved, cal=cal, H_model=float(fw.cc.H), rate_factor=float(fw.PD.FAC), site_module=fw.Z.__name__,
                             T0_source=dict(fw.S.get('T0_SOURCE', {})), link_sha256=LINK_SHA, git=GIT))
    save(fn, out)
    if a.smoke:
        print('smoke cell ok', dict(line=ln, qc_max_rel=max(q['rel_mass_error'] for q in qcs), n_sources=len(srcs), min_cell_storage=P['min_cell_storage'],
                                    max_abs_dev=P['max_abs_dev']), flush=True)
    return 'done'


def choose(paths):
    import pandas as pd
    D = pd.DataFrame([{k: c[k] for k in ('shift', 'H', 'line', 'seed', 'obj', 'noresp', 'negative_storage')}
                      for c in (json.loads(Path(f).read_text(encoding='utf-8')) for f in paths)])
    g = D.groupby(['line', 'shift', 'H']).agg(obj=('obj', 'median'), noresp=('noresp', 'median'), n=('seed', 'size'),
                                             negative_storage=('negative_storage', 'any')).reset_index()
    g['obj_r'] = g['obj'].round(9); g = g.sort_values(['obj_r', 'line', 'shift', 'H']).reset_index(drop=True)
    eligible = g[~g['negative_storage']].reset_index(drop=True)
    return eligible.iloc[0], g, eligible


def run(jobs):
    with Pool(a.np, maxtasksperchild=1) as p: st = p.map(grid_job, jobs, chunksize=1)
    if 'qc_failed' in st: sys.exit(f"{st.count('qc_failed')} cells failed QC: stopped")


if __name__ == '__main__':
    bad = sorted(k for k in os.environ if (k in MODEL_KEYS or k.startswith('OVR_')) and k not in ALLOWED_AT_LAUNCH)
    if bad: sys.exit(f'model switches set in the launching environment (F10), unset them first: {bad}')
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    if a.smoke:
        for ln in (1, 0): print(grid_job((3.0, 20, ln, 4)))
        sys.exit()
    fc = OUT / '2a_choice.json'; assert not fc.exists(), 'choice exists: never overwritten'
    # ---- F6: cross-machine gate on the stage-1 window first
    wjobs = list(itertools.product(WIN['shifts'], WIN['H'], WIN['lines'], SEEDS_2A)); run(wjobs); diffs = []
    for sh, H, ln, sd in wjobs:
        n = json.loads(cell_name(sh, H, ln, sd).read_text(encoding='utf-8')); o = json.loads((S1 / f'{sh:+.1f}_{H}_{ln}_{sd}.json').read_text(encoding='utf-8'))
        diffs.append(dict(cell=f'{sh:+.1f}_{H}_{ln}_{sd}', rel=abs(n['obj'] - o['obj']) / abs(o['obj']), noresp_equal=n['noresp'] == o['noresp']))
    gate_ok = all(d['rel'] <= GATE_REL and d['noresp_equal'] for d in diffs)
    gfn = OUT / 'gate.json'
    if not gfn.exists(): save(gfn, dict(passed=gate_ok, max_rel=max(d['rel'] for d in diffs), tol=GATE_REL, n=len(diffs), cells=diffs, git=GIT))
    if not gate_ok: sys.exit('cross-machine gate FAILED: stage 2 stopped before the rest of the grid (see gate.json)')
    print('gate passed, max relative difference', max(d['rel'] for d in diffs), flush=True)
    # ---- the full grid, then the registered edge rule
    sh = list(SHIFTS); ext = []
    run(list(itertools.product(sh, HS, LINES, SEEDS_2A)))
    for _ in range(4):
        b, g, e = choose(sorted(glob.glob(str(OUT / '2a' / '*.json'))))
        if b['shift'] >= max(sh): new = max(sh) + 0.5
        elif b['shift'] <= min(sh): new = min(sh) - 0.5
        else: break
        sh.append(new); ext.append(new); print('edge -> extend to', new, flush=True); run(list(itertools.product([new], HS, LINES, SEEDS_2A)))
    cells = sorted(glob.glob(str(OUT / '2a' / '*.json'))); assert len(cells) == len(sh) * len(HS) * len(LINES) * len(SEEDS_2A), len(cells)
    b, g, e = choose(cells); g.to_csv(OUT / '2a_summary.csv', index=False)
    old = g[(g['shift'] == 3.0) & (g['H'] == 20) & (g['line'] == 1)]
    save(fc, dict(M14_SHIFT=float(b['shift']), H=float(b.H), LINE=int(b.line), obj=float(b.obj), grid_extensions=ext, H_edge=bool(b.H in (min(HS), max(HS))),
                  model='v16u9_pp', site_l=160, n_cells=len(cells), runner_up=e.iloc[1][['line', 'shift', 'H', 'obj']].to_dict(),
                  rank_of_23dec_choice=int(old.index[0]) + 1 if len(old) else None, obj_23dec_choice=float(old.obj.iloc[0]) if len(old) else None,
                  excluded_negative_storage=g[g['negative_storage']][['line', 'shift', 'H']].to_dict('records'),
                  qc_all_passed=all(all(q['ok'] for q in json.loads(Path(f).read_text(encoding='utf-8'))['qc']['transient']) for f in cells),
                  prereg='p2n_pp_prereg.md + p2n_pp_amend1.md + p2n_pp_amend2.md', git=GIT))
    print('choice', fc.read_text(encoding='utf-8'))
