"""Check (registered as a reported, independent check in the v10 draft, 3 Dec 10:35; definition fixed 17:15 before computing):
for each stimulation, 3D distance of its catalogue events (GRIMSEL_seismic_catalog_v09, column exp) to its injection interval
(segment top-bottom, ISC_interval_coordinates.csv), compared with the reach of the fitted v9 opening profile:
R50 = 1.5 + lambda ln 2 (opening at half of delta), R10 = 1.5 + lambda ln 10 (10 % of delta), lambda = 5 m (main) and 6 m (sensitivities).
Caveat: model distance is along the fault trace in the 2D section; event distance is 3D Euclidean. Location uncertainty not propagated."""
import sys, numpy as np, pandas as pd
cat = pd.read_csv(sys.argv[1]); IC = pd.read_csv(sys.argv[2]).set_index('interval')
INJ = dict(HS2='INJ1.P1', HS3='INJ1.P2', HS5='INJ1.P3', HS4='INJ1.P4', HS8='INJ1.P5', HS1='INJ2.P1')
def dseg(P, a, b):
    ab = b - a; t = np.clip((P - a) @ ab / (ab @ ab), 0, 1); return np.linalg.norm(P - (a + t[:, None] * ab), axis=1)
rows = []
for h in ('HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1'):
    r = IC.loc[INJ[h]]; e = cat[cat.exp == h]; P = e[['sx', 'sy', 'sz']].values
    d = dseg(P, r[['x_top', 'y_top', 'z_top']].values.astype(float), r[['x_bot', 'y_bot', 'z_bot']].values.astype(float))
    rows.append(dict(stim=h, interval=INJ[h], n=len(d), d50=np.median(d), d84=np.percentile(d, 84), d95=np.percentile(d, 95), dmax=d.max(), within_1p5=np.mean(d <= 1.5)))
T = pd.DataFrame(rows).round(2)
for lam in (5, 6): print(f'lambda {lam} m: R50 = {1.5 + lam * np.log(2):.1f} m, R10 = {1.5 + lam * np.log(10):.1f} m')
print(T.to_string(index=False)); print('events per exp:', cat.exp.value_counts().to_dict())
T.to_csv('out/concept_campaign/v9_seis_reach.csv', index=False)
