"""Impact of the interval-conditioning fix: same seeds, v4 (old conditioning) vs fixed conditioning."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import glob, re, pickle, numpy as np, pandas as pd
from scipy.stats import spearmanr
import analyse_v4 as A
OLD = str(_ROOT / "dfnhm/examples") + '/out/concept_campaign/site_v4_parts'; NEW = 'out/concept_campaign/impact_parts'
ld = lambda d, m: {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{d}/{m}_[0-9]*.pkl')}
rows = []; spread = {}
for m in ('events', 'events_rot'):
    O, N = ld(OLD, m), ld(NEW, m); seeds = sorted(set(O) & set(N))
    allO = sorted(O); spread[m] = np.nanstd(np.nanmean(A.arr(O, allO, 'HS1', 1), 1))
    aO, aN = A.arr(O, seeds, 'HS1', 1), A.arr(N, seeds, 'HS1', 1)
    for i, s in enumerate(seeds):
        d0 = [np.log10(N[s]['links0'][k][1] / O[s]['links0'][k][1]) for k in A.K if O[s]['links0'][k][0] and N[s]['links0'][k][0] and O[s]['links0'][k][1] > 0 and N[s]['links0'][k][1] > 0]
        ok = np.isfinite(aO[i]) & np.isfinite(aN[i])
        rows.append(dict(rule=m, seed=s, resp_pre_old=np.mean([O[s]['links0'][k][0] for k in A.K]), resp_pre_new=np.mean([N[s]['links0'][k][0] for k in A.K]),
                         med_abs_shift_logD0=np.median(np.abs(d0)), dlogD_old=np.nanmean(aO[i]), dlogD_new=np.nanmean(aN[i]),
                         r_links_old_new=spearmanr(aO[i][ok], aN[i][ok])[0] if ok.sum() > 3 else np.nan,
                         qc_new=max(max(v['mb'], v['res']) for kq, st in N[s]['qc'].items() if kq != 'cond' for v in st.values()), cond_new=max(N[s]['qc']['cond'].values())))
df = pd.DataFrame(rows); df.to_csv('out/concept_campaign/impact_cond.csv', index=False)
pd.set_option('display.width', 250); print(df.round(3).to_string(index=False))
for m in spread: print(m, f'v4 network-to-network SD of dlogD (48 nets): {spread[m]:.2f}; mean change new-old here: {(df[df.rule==m].dlogD_new - df[df.rule==m].dlogD_old).mean():+.2f}')
g = df.pivot(index='seed', columns='rule', values=['dlogD_old', 'dlogD_new'])
print('real - rotated gain, old:', (g['dlogD_old']['events'] - g['dlogD_old']['events_rot']).round(2).tolist(), ' new:', (g['dlogD_new']['events'] - g['dlogD_new']['events_rot']).round(2).tolist())
