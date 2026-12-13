"""Illustrative 3D rendering input (13-14 Dec 2026, Bernard 00:29): v15 network 27 at its calibrated settings (F +2.0, H 40 m, point
source, prior centre). Per fracture of the flow network: 2D trace, sealed/fault flags, zone, median log T over its segments.
Usage: python3 dfn3d_extract.py  -> out/dfn3d/v15_r27_fractures.npz"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
os.environ.update(SITESEC='sitesec_v15', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed',
                  CAL_FILE=os.path.join(HERE, 'out', 'concept_campaign', 'v15_calibration.json'), ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'}))
import inv1_core as I
fw = I.Forward(27); z = np.zeros(I.NE); b, _ = fw.properties(z, z, 0.0); m = fw.m; net = m.net; fr = net.fr
lt = np.log10(m.fluid.rho_g * b ** 3 / (12 * m.fluid.mu)); fid = np.asarray(net.seg_fid)
lt_f = np.array([np.median(lt[fid == k]) if (fid == k).any() else np.nan for k in range(len(fr.sealed))])
os.makedirs('out/dfn3d', exist_ok=True)
np.savez('out/dfn3d/v15_r27_fractures.npz', xy=fr.xy, sealed=fr.sealed, fault=fr.is_fault, zone=fr.zone, logT=lt_f, bh=np.isin(np.arange(len(fr.sealed)), np.unique(fid[np.asarray(fw.S['bh'], bool)])),
         SHIFT=np.asarray(fw.Z.SHIFT, float), FNAMES=np.array(fw.Z.FNAMES))
print('fractures', len(fr.sealed), 'faults', int(fr.is_fault.sum()), 'sealed', int(fr.sealed.sum()))
