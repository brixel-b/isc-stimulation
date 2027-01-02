import json, sys, numpy as np, pandas as pd
from pathlib import Path
EX = Path(sys.argv[1]); R = EX/'out'
O = pd.read_csv(R/'onset'/'pairs.csv'); BOTH = [f"{s}>{o}" for s, o, d in zip(O.source, O.obs, O.dlog_ton) if np.isfinite(d)]
ok = lambda v: v is not None and np.isfinite(v) and v > 0
for tag in ('scen_gk9_v29_link', 'robust_cal_v1/s+3.0_H20_L1', 'robust_cal_v1/s+3.5_H20_L1'):
    res = {}
    for sd in [27,59,87,194,199,202,218,231,247]:
        r = json.loads((R/tag/'v16u8'/f'r{sd}.json').read_text()); pre, st = r['states']['pre'], r['states']['K9o2']
        d = [np.log10(pre[k]['ton_on']/st[k]['ton_on']) for k in BOTH if k in pre and ok(pre[k].get('ton_on')) and ok(st[k].get('ton_on')) and not (pre[k]['ton_on']<=20 and st[k]['ton_on']<=20)]
        s1 = float(np.median(d)) if d else None
        c = [p for p in pre if 'logS' in pre[p] and 'logS' in st.get(p, {})]; dS = float(np.median([st[p]['logS']-pre[p]['logS'] for p in c]))
        res[sd] = (round(s1,4), round(dS,4), bool(s1 is not None and s1 > 0.02 and dS < -0.02))
    print(tag, 'field-like:', [k for k,v in res.items() if v[2]]); print('   ', res)
ref = json.loads((R/'gk9c_summary_v3_signatures.json').read_text()); print('ref s1 (C0):', {k: round(v['K9o2']['s1'],4) for k,v in ref.items()})
