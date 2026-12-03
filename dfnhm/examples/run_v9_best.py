"""Re-run, check and plot the v9 BEST MODEL (designated 3 Dec 2026, git tag v9-best). See README_v9_best.md.

Run from dfnhm/examples:
  python run_v9_best.py verify                      rebuild held-out networks from seed and check them against the archived run (minutes)
  python run_v9_best.py simulate --tag _v9_rerun    re-simulate the held-out ensemble (real zones + C1 control) with the fixed v9 parameters
                         [--seeds 27 24] [--np 8]   (about 1-1.5 h on 8 cores; never overwrites: a new tag is required)
  python run_v9_best.py analyse [--tag _v9_test]    pre-registered held-out tests T1-T4 + reported statistics
  python run_v9_best.py figures [--tag _v9_test]    all v9 key figures into figures_out/
  python run_v9_best.py all --tag _v9_rerun         simulate + analyse + figures
  python run_v9_best.py recalibrate                 the FULL original pipeline (calibration, lambda grid, held-out, sensitivities): run_v9.py, ~8 h

Parameters, assumptions and procedures: v9_best_config.json and README_v9_best.md. Nothing here changes them."""
import os, sys, json, time, glob, pickle, argparse, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
CFG = json.load(open('v9_best_config.json')); OUT = 'out/concept_campaign'
ENV = {**CFG['network_env'], **CFG['stimulation_env'], 'OMP_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'}
PY = sys.executable
def sh(args, extra=None):
    e = {**os.environ, **ENV, **(extra or {}), 'PYTHONPATH': HERE + os.pathsep + os.environ.get('PYTHONPATH', '')}
    print('>', ' '.join(args), {k: v for k, v in (extra or {}).items()}, flush=True); subprocess.run(args, env=e, check=True)
def ctag(tag): return tag + 'C1' if tag != CFG['tags']['real'] else CFG['tags']['C1']
def simulate(tag, s0, n, np_):
    if tag in (CFG['tags']['real'], CFG['tags']['C1']) or glob.glob(f'{OUT}/site{tag}_parts/*.pkl') or glob.glob(f'{OUT}/site{ctag(tag)}_parts/*.pkl'):
        sys.exit(f'tag {tag} already has results (or is the archived run): choose a new --tag')
    for t, mode in ((tag, CFG['modes']['real']), (ctag(tag), CFG['modes']['C1_misplaced'])):
        sh([PY, 'sitesec.py', str(s0), str(n)], {'TAG': t, 'OPEN_MODE': mode, 'NP': str(np_)})
def analyse(tag):
    sh([PY, 'analyse_v9.py', tag, ctag(tag), 'v9' if tag == CFG['tags']['real'] else tag.strip('_')])
def figures(tag):
    ex = {'V9TAG': tag, 'V9C1TAG': ctag(tag), 'SITE_TAG': tag, 'FTAG': tag}
    for f in ('fig_v9_key.py', 'fig4_dfn_v9.py', 'plot_interval_T_stim_v9.py', 'fig_fits_vs_model_v8.py', 'fig_v9_D0.py', 'fig_v9_Tmaps.py', 'fig_v9_transects_fit.py'):
        sh([PY, f], ex)
    if tag == CFG['tags']['real']: sh([PY, 'fig_v9_lam_backbone.py'])   # archived calibration curves and post-hoc backbone diagnostic
    print('figures in', os.path.abspath('../../figures_out'), '(note: fig_v9_key, fig_v9_D0, fig_v9_Tmaps overwrite the archived PNG names; use git to restore)')
def verify(nseed=4):
    os.environ.update(ENV); sys.argv = ['x']; sys.path.insert(0, HERE)
    import sitesec as SS
    bad = 0
    for sd in range(CFG['seeds']['held_out'][0], CFG['seeds']['held_out'][0] + nseed):
        f = f"{OUT}/site{CFG['tags']['real']}_parts/patch_{sd}.pkl"
        if not os.path.exists(f): print('missing archived result', f); bad += 1; continue
        d = pickle.load(open(f, 'rb')); S = SS.setup(sd); it = SS.interval_T(S, S['bz']); dl, q = SS.v8_solve(S); bz = SS.v8_apply(S, dl, 'real', upto='HS1')
        e = max(abs(np.log10(it[k] / d['ivT0'][k])) for k in it); same = q['delta_um'] == d['qc']['v8']['delta_um'] and int(np.sum(bz > S['bz'])) == d['info']['HS1']['n_open']
        print(f'seed {sd}: interval T max |dlog| {e:.1e}; openings identical: {same}'); bad += (e > 1e-9) or not same
    print('VERIFY', 'OK' if not bad else f'FAILED ({bad})')
if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('step', choices=['verify', 'simulate', 'analyse', 'figures', 'all', 'recalibrate'])
    ap.add_argument('--tag', default=CFG['tags']['real']); ap.add_argument('--seeds', nargs=2, type=int, default=[27, 24]); ap.add_argument('--np', type=int, default=8)
    a = ap.parse_args(); t0 = time.time()
    if a.step == 'verify': verify()
    if a.step in ('simulate', 'all'): simulate(a.tag, *a.seeds, a.np)
    if a.step in ('analyse', 'all'): analyse(a.tag)
    if a.step in ('figures', 'all'): figures(a.tag)
    if a.step == 'recalibrate': sh([PY, 'run_v9.py', '--np', str(a.np)])
    print(f'done in {(time.time() - t0) / 60:.1f} min')
