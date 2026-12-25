"""Correction (25 Dec 2026): model dlog D as the median of per-pair dlog D (= dlog T - dlog S), from the frozen scenario outputs, next to the
difference of medians used in the 24-25 Dec summaries. usage: python3 field_analysis/windows/recompute_dD_v1.py -> out/recompute_dD_v1.csv"""
import os, glob, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')); OUTF = os.path.join(EX, 'out', 'recompute_dD_v1.csv'); assert not os.path.exists(OUTF)
DIRS = ['scen_v3', 'scen_discrim_v4', 'scen_discrim_v5', 'scen_discrim_v6', 'scen_discrim_v8', 'scen_discrim_v9', 'scen_seq_v10', 'scen_bc_v12', 'scen_storage_v13', 'scen_seal_v14', 'scen_seal_v14_all',
        'scen_k7_v15', 'scen_k8_v17', 'scen_k9_v18', 'scen_n1_v18', 'scen_n2_v18', 'scen_b10_v19', 'scen_n3_v19', 'scen_k9abl_v20', 'scen_kb_v21', 'scen_k10_v22']
rows = []
for d in DIRS:
    for f in sorted(glob.glob(os.path.join(EX, 'out', d, '*', 'r*.json'))):
        R = json.load(open(f)); pre = R['states'].get('pre', {}); sd = int(os.path.basename(f)[1:-5])
        for k, st in R['states'].items():
            if k == 'pre' or not isinstance(st, dict) or not st: continue
            c = [p for p in pre if 'logT' in pre[p] and 'logT' in st.get(p, {}) and np.isfinite(pre[p]['logT']) and np.isfinite(st[p]['logT'])]
            if not c: continue
            t = np.array([st[p]['logT'] - pre[p]['logT'] for p in c]); s = np.array([st[p]['logS'] - pre[p]['logS'] for p in c])
            rows.append(dict(dir=d, model=os.path.basename(os.path.dirname(f)), seed=sd, state=k, n=len(c), dT=np.median(t), dS=np.median(s), dD_diff_of_medians=np.median(t) - np.median(s), dD_per_pair=np.median(t - s)))
D = pd.DataFrame(rows); D.to_csv(OUTF, index=False); print(len(D), 'rows')
P = pd.read_csv(os.path.join(EX, 'out', 'windows', 'pairs.csv')); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
ft, fs = (P.logT_post - P.logT_pre)[ok].values, (P.logS_post - P.logS_pre)[ok].values; print('field', ok.sum(), 'dD diff %.3f per-pair %.3f' % (np.median(ft) - np.median(fs), np.median(ft - fs)))
