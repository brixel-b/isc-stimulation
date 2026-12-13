"""DESCRIPTIVE diagnostic (13 Dec 2026, after the Phase 3 verdicts; not pre-registered, no rule change). Why the Phase 2 interval
multiplier is +1.3 to +2.1 log: per interval, model interval T (= measured pulse T, conditioning without M14_SHIFT) vs the same
fractures 2-4 m from the well (trend + shift) and vs the trend-generated T at the well. Usage: python3 p3_diag_interval_choke.py SEED"""
import os,sys,json,numpy as np
HERE='/home/claude/audited/dfnhm/examples'; os.chdir(HERE); sys.path.insert(0,HERE)
os.environ.update(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed',
  CAL_FILE=os.path.join(HERE,'out','concept_campaign','v13_calibration.json'), ENV_OVERRIDE=json.dumps({'SITE_DX':'0.25'}))
import inv1_core as I
seed=int(sys.argv[1]); fw=I.Forward(seed); u=fw.u; Z=fw.Z; S=fw.S
from dfnhm import model as K0
K=Z.K; fl=fw.m.fluid
T=K.b_to_T(fw.b0, fl)
it=Z.interval_T(S,S['bz'])
res={}
for k,cf in S['ivcell'].items():
    if not cf or k not in Z.T0_IV: continue
    ring=0.0; ok=True
    for f,c in cf.items():
        sel=np.where((u['fid']==f)&~u['bh']&(u['dist'][k]>2.0)&(u['dist'][k]<=4.0))[0]
        if len(sel): ring+=np.median(T[sel])
    tr=S['m14_iv'][k][0] if S['m14_iv'] and k in S['m14_iv'] else np.nan
    res[k]=(np.log10(it[k]),np.log10(Z.T0_IV[k]),np.log10(ring) if ring>0 else np.nan,tr)
import json as J; J.dump({k:list(map(float,v)) for k,v in res.items()}, open(f"out/p3_diag_choke/ivc_{seed}.json","w"))
a=np.array(list(res.values())); print('median (ring - IV)', np.nanmedian(a[:,2]-a[:,0]).round(2), ' median (trend - measured)', np.nanmedian(a[:,3]-a[:,1]).round(2))
