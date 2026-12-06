"""Pre-registered 6 Dec 2026 (log rev 298, part B): field tighter-end test."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import analyse_v7 as V
A = pd.read_csv('/home/claude/isc_in/src/data/aperture_all_intervals.csv', index_col=0); F = V.F[V.F.usable.astype(bool)].copy()
F = F[F.source.isin(A.index) & F.obs.isin(A.index)].copy()
F['dmin'] = [min(A.loc[a, 'logk1'], A.loc[b, 'logk1']) - min(A.loc[a, 'logk0'], A.loc[b, 'logk0']) for a, b in zip(F.source, F.obs)]
F['dmean'] = [0.5 * (A.loc[a, 'dlogk'] + A.loc[b, 'dlogk']) for a, b in zip(F.source, F.obs)]
F = F[F.dlogD_theis.notna()]; y = F.dlogD_theis.values; rng = np.random.default_rng(298)
out = {}
for c in ('dmin', 'dmean'):
    x = F[c].values; r = spearmanr(x, y)[0]; null = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(10000)]); out[c] = (r, np.mean(null >= r))
print('n', len(F)); print(F[['source', 'obs', 'dmin', 'dmean', 'dlogD_theis']].round(2).to_string(index=False))
for c, (r, p) in out.items(): print(f'{c}: rho {r:+.2f}, one-sided p {p:.3f}')
ok = out['dmin'][0] > 0 and out['dmin'][1] < 0.05 and out['dmin'][0] > out['dmean'][0]; print('SUPPORTED' if ok else 'NOT SUPPORTED')
F.to_csv('/home/claude/audited/figures_out/field_tighter_end.csv', index=False)
