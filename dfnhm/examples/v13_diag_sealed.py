"""DESCRIPTIVE check (13 Dec 2026, 16:20): in sitesec_v13 (TSTRUCT m14, since v9) the transmissivity trend overwrites every non-borehole sub-cell, so
fractures flagged sealed by the generator carry the same T as open ones (the sealed flag only affects cohesion in the mechanics). Network 27."""
import os,sys,json,numpy as np
HERE='/home/claude/audited/dfnhm/examples'; os.chdir(HERE); sys.path.insert(0,HERE)
os.environ.update(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed',
  CAL_FILE=os.path.join(HERE,'out','concept_campaign','v13_calibration.json'), ENV_OVERRIDE=json.dumps({'SITE_DX':'0.25'}))
import inv1_core as I
fw=I.Forward(27); u=fw.u; net=fw.S['model'].net
sealed_f=net.fr.sealed; fid=u['fid']; s=sealed_f[fid]&~u['bh']; o=~sealed_f[fid]&~u['bh']&~u['core']
lT=np.log10(fw.b0**3*1000*9.81/(12*fw.m.fluid.mu))
print('n fractures',len(sealed_f),'sealed frac (by count)',sealed_f.mean().round(3))
print('sub-cells sealed',s.sum(),'open',o.sum())
print('logT sealed cells p10/50/90',np.percentile(lT[s],[10,50,90]).round(2))
print('logT open non-core cells p10/50/90',np.percentile(lT[o],[10,50,90]).round(2))
