"""Protocol v12 decision rule (pre-registered 7 Dec 2026, Docs log): criteria 1-5 exactly as v11 (analyse_v11.py) plus
 6 control: rho(v12) - rho(random-target control) >= 0.10 on the pairs with finite medians in both.
Candidate: v12 (_v12_test). Reported: random-target control (_v12_ctrl), no-path control (_v12_nopath), v11, v9 (reference). Held-out realisations 27-50, after HS1.
Criteria (each candidate):
 1 coverage: share of realisation x usable-pair with a dlog D (D pre and post) >= 0.5
 2 pair rho on the pairs common to the candidate and v9 (finite ensemble medians) >= rho_v9(same pairs) - 0.10
 3 |median-over-realisations of mean dlog D over usable pairs - 0.427| <= 0.10 and the same for dlog S_app (field mean -0.190)
 4 INJ1.1 coverage: share of realisation x usable pairs with source INJ1.1 having a dlog D >= 0.5
 5 boundary timing (protocol v1.3 fit-end cut, te = window when not cut; median over realisations and usable pairs of the source, detected curves):
   where the field cuts (INJ2.4 pre, INJ1.1 post, INJ2.4 post): model median within a factor of 3 of the field median cut time;
   where the field shows no cut (INJ1.1 pre, INJ1.4 pre and post): model median te >= 0.5 x window.
 QC: realisations with any QC value > 1e-2 are flagged; criteria are computed with and without them; disagreement -> inconclusive.
Writes figures_out/v11_decision.json (never overwrites)."""
import os, sys, json, glob, re, pickle, warnings
import numpy as np, pandas as pd; warnings.filterwarnings('ignore')
C = json.load(open('v9_best_config.json')); os.environ.update({**C['network_env'], **C['stimulation_env'], 'TAG': '_a11'}); sys.argv = ['x']
import sitesec as Z, proto_domain as PD, analyse_v7 as V
from dfnhm import derivfit as DF
from scipy.stats import spearmanr
OUT = 'out/concept_campaign'; FO = '/home/claude/audited/figures_out/v12_decision.json'; assert not os.path.exists(FO), FO
U = V.U; KU = [k for k, u in zip(V.K, U) if u]; fD = V.fD[U]; fS = V.F.dlogS_theis.values[U]; FD, FS = 0.427, float(np.nanmean(fS))
def load(tag, mode):
    X = {int(re.findall(r'_(\d+)\.pkl', f)[0]): f for f in glob.glob(f'{OUT}/site{tag}_parts/{mode}_[0-9]*.pkl')}
    return {s: pickle.load(open(X[s], 'rb')) for s in sorted(X) if 27 <= s <= 50}
def qcmax(r):
    v = []
    def walk(x):
        if isinstance(x, dict): [walk(y) for k, y in x.items() if k in ('mb', 'res') or isinstance(y, dict)]
        elif isinstance(x, (float, int, np.floating)): v.append(float(x))
    for k in ('pre', 'post'): walk(r['qc'].get(k, {}))
    return max(v) if v else np.nan
# field boundary times
FB = {}
for st in ('pre', 'post'):
    for src in ('inj1p1', 'inj1p4', 'inj2p4'):
        m = np.array([s == src for s, o in KU]); ts, te = V.F[f'ts_{st}'].values[U][m], V.F[f'te_{st}'].values[U][m]
        w = np.array([PD.WINDOWS.get(k) for k, mm in zip(KU, m) if mm], float); cut = te < 0.999 * w
        FB[(src, st)] = dict(cut_share=float(cut.mean()), te_cut=float(np.median(te[cut])) if cut.any() else None, window=float(np.median(w)))
def boundary(R):
    rows = []
    for s, r in R.items():
        if not r.get('curves'): continue
        for st, key in (('pre', 'pre'), ('post', 'HS1')):
            cur = r['curves'][key]
            for (src, o) in KU:
                if src not in ('inj1p1', 'inj1p4', 'inj2p4') or src not in cur: continue
                t, obs = cur[src]; t = np.asarray(t)
                if o not in obs: continue
                w = PD.WINDOWS.get((src, o)); k = t <= w * (1 + 1e-9)
                g = DF.diagnose(t[k], np.asarray(obs[o])[k] / 1e3, w, sigma=PD.SIGMA.get((src, o, st), 0.03))
                if g['ok']: rows.append(dict(seed=s, src=src, stage=st, te=float(g['te']), window=w))
    return pd.DataFrame(rows)
def evaluate(R, ref_med):
    s = sorted(R); D = V.arr(R, s, 'HS1', 1)[:, U]; S = V.arr(R, s, 'HS1', 2)[:, U]; med = np.nanmedian(D, 0)
    cov = float(np.isfinite(D).mean()); m11 = np.array([k[0] == 'inj1p1' for k in KU]); cov11 = float(np.isfinite(D[:, m11]).mean())
    mD = float(np.nanmedian(np.nanmean(D, 1))); mS = float(np.nanmedian(np.nanmean(S, 1)))
    c = np.isfinite(med) & np.isfinite(ref_med); rho_c = spearmanr(med[c], fD[c])[0]; rho_ref = spearmanr(ref_med[c], fD[c])[0]
    ok = np.isfinite(med); rho_own = spearmanr(med[ok], fD[ok])[0]
    B = boundary(R); bt = {}
    for (src, st), f in FB.items():
        b = B[(B.src == src) & (B.stage == st)]; mt = float(b.te.median()) if len(b) else np.nan
        if (src, st) in (('inj2p4', 'pre'), ('inj1p1', 'post'), ('inj2p4', 'post')):
            ref = f['te_cut']; passed = bool(ref and np.isfinite(mt) and ref / 3 <= mt <= ref * 3); rule = 'factor 3 of field cut'
        elif (src, st) in (('inj1p1', 'pre'), ('inj1p4', 'pre'), ('inj1p4', 'post')):
            ref = f['window']; passed = bool(np.isfinite(mt) and mt >= 0.5 * ref); rule = 'no cut before 0.5 window'
        else: continue
        bt[f'{src} {st}'] = dict(model_median_te=mt, n_curves=int(len(b)), field=f, rule=rule, passed=passed)
    cc = np.isfinite(med) & np.isfinite(ctrl_med); rho_v = spearmanr(med[cc], fD[cc])[0]; rho_k = spearmanr(ctrl_med[cc], fD[cc])[0]
    crit = {'1 coverage >= 0.5': cov >= 0.5, '2 rho_common >= rho_v9 - 0.10': bool(rho_c >= rho_ref - 0.10),
            '3 |dD| and |dS| <= 0.10': bool(abs(mD - FD) <= 0.10 and abs(mS - FS) <= 0.10), '4 INJ1.1 coverage >= 0.5': cov11 >= 0.5,
            '5 boundary timing': bool(all(v['passed'] for v in bt.values())) if bt else None, '6 rho - rho_control >= 0.10': bool(rho_v - rho_k >= 0.10)}
    return dict(n=len(s), coverage=cov, cov_inj1p1=cov11, mean_dlogD=mD, mean_dlogS=mS, rho_own=float(rho_own), n_own=int(ok.sum()), rho_common=float(rho_c), rho_v9_common=float(rho_ref),
                n_common=int(c.sum()), rho_vs_control=dict(rho=float(rho_v), rho_control=float(rho_k), n=int(cc.sum())), inj1p1_pair_dlogD=float(np.nanmedian(np.nanmean(D[:, m11], 1))) if np.isfinite(D[:, m11]).any() else None, boundary=bt, criteria=crit,
                passes_all=bool(all(v for v in crit.values() if v is not None) and all(v is not None for v in crit.values())))
R9 = load('_v9_test', 'patch'); ref_med = np.nanmedian(V.arr(R9, sorted(R9), 'HS1', 1)[:, U], 0)
RUNS = {'v12': ('_v12_test', 'patch'), 'v12 random-target control': ('_v12_ctrl', 'patch'), 'v12 no-path control': ('_v12_nopath', 'patch'), 'v11 (reference)': ('_v11_test', 'patch'), 'v9 (reference)': ('_v9_test', 'patch')}
RC = load('_v12_ctrl', 'patch'); ctrl_med = np.nanmedian(V.arr(RC, sorted(RC), 'HS1', 1)[:, U], 0)
res = {'field': dict(mean_dlogD=FD, mean_dlogS=FS, boundary={f'{a} {b}': v for (a, b), v in FB.items()})}
for nm, (tag, mode) in RUNS.items():
    R = load(tag, mode); q = {s: qcmax(r) for s, r in R.items()}; flag = [s for s, v in q.items() if v > 1e-2]
    e = evaluate(R, ref_med); e.update(qc_max=float(np.nanmax(list(q.values()))), n_qc_over_1em4=int(sum(v > 1e-4 for v in q.values())), flagged=flag)
    if flag:
        e2 = evaluate({s: r for s, r in R.items() if s not in flag}, ref_med); e['without_flagged'] = dict(criteria=e2['criteria'], passes_all=e2['passes_all'])
        e['verdict'] = 'inconclusive' if e2['passes_all'] != e['passes_all'] else ('pass' if e['passes_all'] else 'fail')
    else: e['verdict'] = 'pass' if e['passes_all'] else 'fail'
    res[nm] = e
    print(f"\n== {nm}: n={e['n']} coverage {e['coverage']:.2f} INJ1.1 {e['cov_inj1p1']:.2f} | mean dD {e['mean_dlogD']:.3f} dS {e['mean_dlogS']:.3f} | rho own {e['rho_own']:+.2f} ({e['n_own']}) common {e['rho_common']:+.2f} vs v9 {e['rho_v9_common']:+.2f} ({e['n_common']}) | QC max {e['qc_max']:.1e} flagged {flag} -> {e['verdict'].upper()}")
    for k, v in e['criteria'].items(): print('   ', k, v)
    for k, v in e['boundary'].items(): print('    boundary', k, f"model {v['model_median_te']:.0f} s (n {v['n_curves']})", 'field', v['field']['te_cut'] or f"none (window {v['field']['window']:.0f})", v['passed'])
json.dump(res, open(FO, 'w'), indent=1, default=float); print('\nwrote', FO)
