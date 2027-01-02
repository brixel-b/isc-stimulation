import sys, json, numpy as np
from pathlib import Path
OUT = Path(sys.argv[1]); SEEDS=[27,59,87,194,199,202,218,231,247]
A = OUT/'scen_gk9_v29_link'/'v16u8'; R = OUT/'robust_cal_v1'
def walk(a,b,path,diffs):
    if isinstance(a,dict) and isinstance(b,dict):
        for k in set(a)|set(b):
            if k not in a or k not in b: diffs.append((path+'/'+str(k),'missing')); continue
            walk(a[k],b[k],path+'/'+str(k),diffs)
    elif isinstance(a,list) and isinstance(b,list):
        if len(a)!=len(b): diffs.append((path,'len')); return
        for i,(x,y) in enumerate(zip(a,b)): walk(x,y,path+f'[{i}]',diffs)
    elif isinstance(a,(int,float)) and isinstance(b,(int,float)) and not isinstance(a,bool):
        if a!=b and not (np.isnan(a) and np.isnan(b)):
            diffs.append((path, abs(a-b), abs(a-b)/max(abs(a),abs(b),1e-300)))
    elif a!=b: diffs.append((path, repr(a)[:40], repr(b)[:40]))
for tag in ['s+3.0_H20_L1','s+3.0_H40_L1','s+3.5_H20_L1']:
    B = R/tag/'v16u8'; print('==',tag)
    for sd in SEEDS:
        za, zb = np.load(A/f'seg_{sd}.npz',allow_pickle=False), np.load(B/f'seg_{sd}.npz',allow_pickle=False)
        arr = {}
        for k in za.files:
            x,y = za[k], zb[k]
            if x.dtype.kind=='f': arr[k]=float(np.max(np.abs(x-y)/np.maximum(np.maximum(abs(x),abs(y)),1e-300))) if x.shape==y.shape else 'shape'
            else: arr[k]= bool(np.array_equal(x,y))
        ra, rb = (json.loads((d/f'r{sd}.json').read_text(encoding='utf-8')) for d in (A,B))
        diffs=[]; walk({k:v for k,v in ra.items() if k not in ('cal','qc')},{k:v for k,v in rb.items() if k not in ('cal','qc')},'',diffs)
        num=[d for d in diffs if len(d)==3 and isinstance(d[1],float)]
        oth=[d for d in diffs if d not in num]
        big=[d for d in num if d[2]>1e-6]
        bigabs=[d for d in big if d[1]>1e-9]
        print(sd,'maxrel_arr',{k:(f'{v:.1e}' if isinstance(v,float) else v) for k,v in arr.items() if k.startswith('b_') or k.startswith('s_')}.__len__(),
              'arr_max',max(v for v in arr.values() if isinstance(v,float) and not isinstance(v,bool)), 'ndiff',len(diffs),'rel>1e-6',len(big),'and abs>1e-9',len(bigabs),'nonnum',len(oth))
        if tag=='s+3.0_H20_L1':
            for d in bigabs[:4]: print('   ',d)
            for d in oth[:4]: print('   ',d)
            for d in big[:3]: print('   small:',d)
