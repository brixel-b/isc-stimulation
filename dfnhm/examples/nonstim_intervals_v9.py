"""Pre-registered 6 Dec 2026 (log rev 308): v9 at the non-stimulated intervals vs pulse tests."""
import glob, re, pickle, numpy as np, pandas as pd
from scipy.stats import spearmanr
A = pd.read_csv('/home/claude/isc_in/src/data/aperture_all_intervals.csv', index_col=0)
STIM = ['inj1p1', 'inj1p4', 'inj1p3', 'inj1p2', 'inj1p5', 'inj2p1']; NS = [i for i in A.index if i not in STIM]; LAMI = ['inj2p2', 'inj2p3', 'inj2p5']
def load(tag): return {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'out/concept_campaign/site{tag}_parts/patch_[0-9]*.pkl')}
rows = []
for nm, tag in (('v9', '_v9_test'), ('v9P', '_v9P50')):
    X = load(tag); X = {s: X[s] for s in X if 27 <= s <= 50}
    for iv in A.index:
        d = np.array([np.log10(X[s]['snaps']['HS1']['ivT'][iv] / X[s]['ivT0'][iv]) for s in X if iv in X[s]['ivT0'] and iv in X[s]['snaps']['HS1']['ivT']]); d = d if len(d) else np.array([np.nan])
        rows.append(dict(model=nm, interval=iv, stim=iv in STIM, field=A.loc[iv, 'dlogk'], med=np.median(d), p5=np.percentile(d, 5), p95=np.percentile(d, 95)))
R = pd.DataFrame(rows); R.to_csv('/home/claude/audited/figures_out/nonstim_intervals_v9.csv', index=False)
sgn = lambda v: 0 if abs(v) <= 0.1 else int(np.sign(v))
for nm in ('v9', 'v9P'):
    Q = R[R.model == nm]; N = Q[~Q.stim]
    print(f'\n== {nm}'); print(Q[['interval', 'stim', 'field', 'med', 'p5', 'p95']].round(2).to_string(index=False))
    for lab, M in (('all 10', N), ('without INJ2 P2/P3/P5', N[~N.interval.isin(LAMI)])):
        r = spearmanr(M.field, M.med)[0]; agree = sum(sgn(a) == sgn(b) for a, b in zip(M.field, M.med))
        print(f'{lab}: n {len(M)}, rho {r:+.2f}, sign agreement {agree}/{len(M)}, median |error| {np.median(np.abs(M.field - M.med)):.2f}')
