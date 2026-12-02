# PROTOCOL v7 copy of calib_HL_analyse.py (inputs/outputs _v7 only)
import glob, pickle, numpy as np, pandas as pd
df = pd.DataFrame([pickle.load(open(f, 'rb')) for f in glob.glob('out/concept_campaign/calib_HL_v7/*.pkl')])
print('runs', len(df), '| conditioning err max', f"{df.cond.max():.1e}", '| QC worst', f"{df.qc.max():.1e}")
g = df.groupby(['line', 'alpha', 'bg', 'H'])[['resp', 'dlogT', 'dlogS', 'dlogD', 'logdp']].median()
g['n'] = df.groupby(['line', 'alpha', 'bg', 'H']).size()
g['score'] = g.dlogT ** 2 + g.dlogS ** 2 + g.logdp ** 2 + 4 * (1 - g.resp) ** 2
g = g.reset_index(); g.to_csv('out/concept_campaign/calib_HL_v7_summary.csv', index=False)
pd.set_option('display.width', 200)
for ln in (1, 0):
    print('\n', 'LINE source' if ln else 'POINT source', '- best 8'); print(g[g.line == ln].sort_values('score').head(8).round(2).to_string(index=False))
v4 = g[(g.line == 1) & (g.alpha == 1e5) & (g.bg == 1e4) & (g.H == 20)]; print('\nv4 setting with the fix:\n', v4.round(2).to_string(index=False))
