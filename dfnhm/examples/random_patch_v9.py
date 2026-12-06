"""POST-HOC (pre-registered 6 Dec 2026, log rev 283): random-patch test of pre-stimulation predictors, v9 held-out networks 27-50.
Resumable: appends one row per patch to out/concept_campaign/v9_random_patch.csv. Usage: python3 random_patch_v9.py [NPROC] [MAXJOBS]"""
import os, sys, glob, re, pickle, time, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_rp', OMP_NUM_THREADS='1'))
NPROC = int(sys.argv[1]) if len(sys.argv) > 1 else 2; MAXJ = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
sys.argv = ['random_patch_v9.py']
OUT = 'out/concept_campaign'; CSV = f'{OUT}/v9_random_patch.csv'; NP, DELTA, RN, LAM, R15, R10 = 15, 110e-6, 1.5, 5.0, 15.0, 10.0
def anchors(S, sd):
    import sitesec as SS
    G = S['sub']; fz = (G['zone'] >= 0) & ~np.asarray(G['bh'], bool)
    C = np.array(list(SS.XY.values())); dmin = np.min(np.hypot(G['mid'][:, None, 0] - C[None, :, 0], G['mid'][:, None, 1] - C[None, :, 1]), 1)
    cand = np.where(fz & (dmin <= R15))[0]; return np.random.default_rng([sd, 2026]).choice(cand, NP, replace=False)
def run(job):
    sd, i = job
    import sitesec as SS
    S = SS.setup(sd); G = S['sub']; a_idx = anchors(S, sd)[i]; a = G['mid'][a_idx]; zn = G['zone'][a_idx]; nb = ~np.asarray(G['bh'], bool)
    d = np.hypot(*(G['mid'] - a).T); on = (G['zone'] == zn) & nb
    inc = np.where(on & (d <= RN), DELTA, 0.0); inc = np.where(on & (d > RN), DELTA * np.exp(-(d - RN) / LAM), inc)
    t0 = time.time(); xk = SS.tests(S, S['bz'] + inc, True, f'rp{i}'); L1 = SS.fieldlinks(xk)
    return dict(seed=sd, i=i, a_idx=int(a_idx), ax=float(a[0]), ay=float(a[1]), zone=SS.FNAMES[zn], L1=L1, sec=time.time() - t0)
if __name__ == '__main__':
    from multiprocessing import Pool
    done = set(map(tuple, pd.read_csv(CSV)[['seed', 'i']].values)) if os.path.exists(CSV) else set()
    jobs = [(sd, i) for sd in range(27, 51) for i in range(NP) if (sd, i) not in done][:MAXJ]
    print(len(done), 'done,', len(jobs), 'to run', flush=True)
    import analyse_v7 as V
    X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, "rb")) for f in glob.glob(f"{OUT}/site_v9_test_parts/patch_[0-9]*.pkl")}
    K, U = V.K, V.U
    with Pool(NPROC) as pool:
        for r in pool.imap_unordered(run, jobs):
            L0 = X[r['seed']]['links0']; L1 = r.pop('L1'); dD, dS = [], []
            for j, k in enumerate(K):
                if U[j] and L0[k][0] and L1[k][0] and L0[k][1] > 0 and L1[k][1] > 0:
                    dD.append(np.log10(L1[k][1]/L0[k][1])); dS.append(np.log10(L1[k][2]/L0[k][2]))
            r.update(step_D=np.mean(dD) if dD else np.nan, step_S=np.mean(dS) if dS else np.nan, n_pairs=len(dD))
            pd.DataFrame([r]).to_csv(CSV, mode='a', header=not os.path.exists(CSV), index=False); print(r['seed'], r['i'], round(r['step_D'], 3), round(r['sec']), flush=True)
