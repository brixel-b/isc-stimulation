import sys, json, numpy as np
from pathlib import Path
R = Path(sys.argv[1])/'robust_cal_v1'; SEEDS=[27,59,87,194,199,202,218,231,247]
c0,c1,c2=[R/t/'v16u8' for t in ('s+3.0_H20_L1','s+3.5_H20_L1','s+3.0_H40_L1')]
for sd in SEEDS:
    a,b=np.load(c0/f'seg_{sd}.npz',allow_pickle=False),np.load(c2/f'seg_{sd}.npz',allow_pickle=False)
    eq=all(np.array_equal(a[k],b[k]) for k in a.files)
    ra,rb,r1=(json.loads((d/f'r{sd}.json').read_text()) for d in (c0,c2,c1))
    same_gm = json.dumps(ra['gm'],sort_keys=True)==json.dumps(rb['gm'],sort_keys=True)
    k9 = {h:(ra['k9'][h].get('target'), r1['k9'][h].get('target'), round(ra['k9'][h].get('gain',0) or 0,3), round(r1['k9'][h].get('gain',0) or 0,3)) for h in ra['k9']}
    fl0={k:v.get('flags') for k,v in ra['gm'].items() if 'flags' in v}; fl1={k:v.get('flags') for k,v in r1['gm'].items() if 'flags' in v}
    print(sd,'C2==C0 arrays',eq,'gm equal',same_gm,'| k9 C0 vs C1 differ:',{h:v for h,v in k9.items() if v[0]!=v[1]}, '| flags C0',fl0,'C1',fl1)
q=json.loads((c1/'r27.json').read_text())['qc']; print({k:v for k,v in q.items() if k!='transient'}); print(list(q['transient']), list(q['transient']['pre'][0].keys()))
