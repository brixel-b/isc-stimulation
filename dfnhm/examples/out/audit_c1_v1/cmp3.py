import sys, json, numpy as np
from pathlib import Path
O=Path(sys.argv[1]); S=O/'scen_gk9_v29_seq'/'v16u8'; L=O/'scen_gk9_v29_link'/'v16u8'
for f in sorted(S.glob('seg_*.npz')):
    sd=f.stem.split('_')[1]; a=np.load(f,allow_pickle=False); b=np.load(L/f'seg_{sd}.npz',allow_pickle=False)
    ra=json.loads((S/f'r{sd}.json').read_text()); rb=json.loads((L/f'r{sd}.json').read_text())
    same_pre = np.array_equal(a['b_pre'],b['b_pre']); same_fin=np.array_equal(a['b_after_HS1'],b['b_GK9o2m']) and np.array_equal(a['s_after_HS1'],b['s_GK9o2m'])
    fe = ra['states']['after_HS1']==rb['states']['GK9o2m']
    print(sd, 'pre equal',same_pre,'after_HS1==GK9o2m arrays',same_fin,'features equal',fe, 'k9 equal', ra['k9']==rb['k9'], 'qc keys', sorted(ra['qc'].keys()))
