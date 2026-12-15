"""POST HOC, DESCRIPTIVE (15 Dec 2026, Bernard 14:42): per stimulation, the seismic share of total deformation and the seismogenic
index (Villiger et al. 2020, Table 3.1) against field and model connectivity changes at the stimulated interval. n = 6 stimulations
(5 with a seismic share; HS5 has none): rank correlations are reported as descriptive only, no p values.
Field: Krietsch local dlogT; gained/lost cross-hole couplings with an end at the interval (FLD3 class_3); median dlogD over identical
windows of usable pairs with an end at the interval (out/field_window_check); seismic marking of gained paths (FLD3 seis_share).
Model (Phase 3 frozen outputs, M-B and v15, variants A and B, median over the best fits): change of the invasion-percolation T*_IP at
10 m and 25 m from the interval (tunnel-independent), distance to the binding constriction r_b, d_int (tunnel-dependent), all after the
full sequence vs base; and the stimulation's own step increment and leave-one-out effect on C. -> figures_out/seismic_share_vs_connectivity.json/.csv"""
import os, glob, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(EX)
FJ, FC = 'figures_out/seismic_share_vs_connectivity.json', 'figures_out/seismic_share_vs_connectivity.csv'; assert not os.path.exists(FJ)
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']; INJ = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1')
ZONE = dict(HS2='S1', HS4='S3', HS5='S3', HS3='S1', HS8='S1', HS1='S1')
SHARE = dict(HS2=1.5e-3, HS4=7.7e-3, HS5=np.nan, HS3=1.3e-3, HS8=3.7e-3, HS1=1.8e-2)          # Villiger 2020 Table 3.1
SI = dict(HS2=-5.8, HS4=-3.0, HS5=-2.4, HS3=-7.6, HS8=-4.9, HS1=-6.6); EV = dict(HS2=63, HS4=3103, HS5=632, HS3=53, HS8=450, HS1=56)
DLT = dict(HS2=1.94, HS4=0.0, HS5=0.66, HS3=2.68, HS8=2.43, HS1=3.26)                          # Krietsch thesis Table 6.1
JACK = dict(HS2=-0.7, HS4=0.0, HS5=0.0, HS3=-0.3, HS8=-0.3, HS1=-2.2)
FL = pd.read_csv('out/fld3/pairs.csv'); RC = pd.read_csv('out/field_window_check/refit.csv')
rows = []
for h in ORDER:
    i = INJ[h]; at = (FL.source == i) | (FL.obs == i); r = dict(stim=h, zone=ZONE[h], interval=i, seismic_share=SHARE[h], seismogenic_index=SI[h], located_events=EV[h],
        field_dlogT_local=DLT[h], field_djacking_MPa=JACK[h], field_gained=int((at & (FL.class_3 == 'gained')).sum()), field_lost=int((at & (FL.class_3 == 'lost')).sum()),
        field_both=int((at & (FL.class_3 == 'both')).sum()), field_gained_seis_share_median=float(FL[at & (FL.class_3 == 'gained')].seis_share.median()) if (at & (FL.class_3 == 'gained')).any() else np.nan)
    rc = RC[RC.usable & np.isfinite(RC.dlogD_common) & RC.pair.str.contains(i)]; r['field_dlogD_common_median'] = float(rc.dlogD_common.median()) if len(rc) else np.nan; r['field_n_dlogD'] = len(rc)
    for M in ('mb', 'v15'):
        for v in ('A', 'B'):
            seeds = sorted({int(os.path.basename(f).split('_')[1][1:]) for f in glob.glob(f'out/p3_{M}/steps_r*_{v}_base.json')})
            B0 = [json.load(open(f'out/p3_{M}/steps_r{s}_{v}_base.json')) for s in seeds]; B1 = [json.load(open(f'out/p3_{M}/steps_r{s}_{v}_HS1.json')) for s in seeds]
            k = f'{M}_{v}'
            for rad in ('10', '25'):
                r[f'{k}_dTstarIP{rad}'] = float(np.nanmedian([b['M5'][i]['TstarIP'][rad] - a['M5'][i]['TstarIP'][rad] for a, b in zip(B0, B1) if i in a['M5'] and i in b['M5']]))
            r[f'{k}_r_b_pre'] = float(np.nanmedian([a['M5'][i]['r_b'] for a in B0 if i in a['M5']])); r[f'{k}_r_b_post'] = float(np.nanmedian([b['M5'][i]['r_b'] for b in B1 if i in b['M5']]))
            r[f'{k}_d_dint'] = float(np.nanmedian([b['M4'][h]['d_int'] - a['M4'][h]['d_int'] for a, b in zip(B0, B1) if h in a['M4'] and h in b['M4']]))
            L = [json.load(open(f)) for f in glob.glob(f'out/p3_{M}/loo_r*_{v}.json')]
            r[f'{k}_loo_median'] = float(np.median([x['loo'][h] for x in L])); r[f'{k}_step_median'] = float(np.median([x['step_inc'][h] for x in L]))
    rows.append(r)
T = pd.DataFrame(rows); T.to_csv(FC, index=False)
cols = [c for c in T.columns if c not in ('stim', 'zone', 'interval', 'seismic_share', 'seismogenic_index', 'located_events')]
cor = {}
for x in ('seismic_share', 'seismogenic_index'):
    cor[x] = {}
    for c in cols:
        m = np.isfinite(T[x]) & np.isfinite(T[c].astype(float))
        if m.sum() >= 4 and T[c][m].nunique() > 1: cor[x][c] = dict(rho=float(spearmanr(T[x][m], T[c][m])[0]), n=int(m.sum()))
json.dump(dict(note='post hoc, descriptive, n = 5-6 stimulations; no p values', table=rows, spearman=cor), open(FJ, 'x'), indent=1, default=float)
pd.set_option('display.width', 250); print(T[['stim', 'zone', 'seismic_share', 'seismogenic_index', 'field_dlogT_local', 'field_djacking_MPa', 'field_gained', 'field_lost', 'field_both', 'field_dlogD_common_median', 'field_n_dlogD', 'field_gained_seis_share_median']].round(3).to_string())
print(T[['stim'] + [c for c in T.columns if c.startswith(('mb_', 'v15_'))]].round(2).T.to_string())
for x in cor: print(x, {c: round(v['rho'], 2) for c, v in cor[x].items()})
