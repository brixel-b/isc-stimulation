import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import glob, pickle, json, os, re, numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
TAG = os.environ.get('SITE_TAG', '_v3'); D = f'out/concept_campaign/site{TAG}_parts'
F = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D.csv'); K = list(zip(F.source, F.obs))
fD, fS, fT = (np.log10(F[a + '1'] / F[a + '0']).values for a in ('D', 'S', 'T'))
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
def load(m):
    R = {}
    for f in glob.glob(f'{D}/{m}_[0-9]*.pkl'):
        sd = int(re.findall(r'_(\d+)\.pkl', f)[0]); R[sd] = pickle.load(open(f, 'rb'))
    return R
def arr(R, seeds, h, i):
    A = np.full((len(seeds), len(K)), np.nan)
    for a, s in enumerate(seeds):
        L0, L1 = R[s]['links0'], R[s]['snaps'][h]['links']
        for j, k in enumerate(K):
            if L0[k][0] and L1[k][0] and L0[k][i] > 0 and L1[k][i] > 0: A[a, j] = np.log10(L1[k][i] / L0[k][i])
    return A
def rho(A, f):
    med = np.nanmedian(A, 0); ok = np.isfinite(med); return spearmanr(med[ok], f[ok]), ok.sum()
RE, RR = load('events'), load('events_rot'); seeds = sorted(set(RE) & set(RR)); out = {}
for nm, R in (('events', RE), ('events_rot', RR)):
    AD, AS, AT = arr(R, seeds, 'HS1', 1), arr(R, seeds, 'HS1', 2), arr(R, seeds, 'HS1', 3)
    (rD, pD), n = rho(AD, fD); (rS, pS), _ = rho(AS, fS); (rT, pT), _ = rho(AT, fT)
    resp0 = np.array([[R[s]['links0'][k][0] for k in K] for s in seeds])
    out[nm] = dict(n=len(seeds), links=int(n), resp_pre=float(resp0.mean()), mean_dlogD=float(np.nanmean(AD)), mean_dlogS=float(np.nanmean(AS)), mean_dlogT=float(np.nanmean(AT)),
                   rho_D=float(rD), p_D=float(pD), rho_S=float(rS), p_S=float(pS), rho_T=float(rT), p_T=float(pT),
                   path={h: float(np.nanmean(arr(R, seeds, h, 1))) for h in ORDER})
    out[nm]['A'] = AD
e, r = out['events']['A'], out['events_rot']['A']
rng = np.random.default_rng(0); obs = rho(e, fD)[0][0] - rho(r, fD)[0][0]; null = []
for _ in range(2000):
    sw = rng.random(len(seeds)) < 0.5; null.append(rho(np.where(sw[:, None], r, e), fD)[0][0] - rho(np.where(sw[:, None], e, r), fD)[0][0])
B = {}
for nm in ('events', 'events_rot'):
    A = out[nm]['A']; b = []
    for _ in range(2000): i = rng.integers(0, len(A), len(A)); b.append(rho(A[i], fD)[0][0])
    B[nm] = np.array(b)
x, y = np.nanmean(e, 1), np.nanmean(r, 1)
summ = dict(field=dict(mean_dlogD=float(fD.mean()), mean_dlogS=float(fS.mean()), mean_dlogT=float(fT.mean())),
            swap_delta_rho=float(obs), swap_p=float(np.mean(np.array(null) >= obs)), P_boot=float(np.mean(B['events'] > B['events_rot'])),
            boot={k: [float(np.nanmedian(v)), *map(float, np.nanpercentile(v, [5, 95]))] for k, v in B.items()},
            magnitude=dict(real_larger=int(np.sum(x > y)), n=len(x), p=float(wilcoxon(x, y)[1]), real_med=float(np.median(x)), rot_med=float(np.median(y))))
for nm in ('events', 'events_rot'): out[nm].pop('A')
summ.update(out); json.dump(summ, open(f'out/concept_campaign/site{TAG}_summary.json', 'w'), indent=1)
np.save(f'out/concept_campaign/site{TAG}_boot.npy', np.vstack([B['events'], B['events_rot']]))
for nm in ('events', 'events_rot'): print(nm, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in out[nm].items() if k != 'path'}, 'path', {h: round(v, 2) for h, v in out[nm]['path'].items()})
print('field', summ['field']); print({k: v for k, v in summ.items() if k in ('swap_delta_rho', 'swap_p', 'P_boot', 'boot', 'magnitude')})
