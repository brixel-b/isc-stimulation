import json, sys, numpy as np
from pathlib import Path
R = Path(sys.argv[1])
for tag in ('scen_gk9_v29_link', 'robust_cal_v1/s+3.0_H20_L1', 'robust_cal_v1/s+3.5_H20_L1'):
    out = {}
    for sd in [27,59,87,194,199,202,218,231,247]:
        r = json.loads((R/tag/'v16u8'/f'r{sd}.json').read_text()); pre, st = r['states']['pre'], r['states']['K9o2']
        c = [p for p in pre if 'logS' in pre[p] and 'logS' in st.get(p, {})]
        out[sd] = round(float(np.median([st[p]['logS']-pre[p]['logS'] for p in c])), 4)
    print(tag, out)
