"""INV1 scoping (7 Dec 2026, exploratory, not a pre-registered result): data sensitivity of realisation 27 (v11 settings, pre-stimulation)
to x10 / /10 T multipliers on background vs fault-zone (core+damage) sub-cells."""
import os, sys, json, numpy as np
C = json.load(open('v9_best_config.json')); cal = json.load(open('out/concept_campaign/v11_calibration.json'))
os.environ.update({**C['network_env'], 'BC': 'tunnel', 'TUN_BUF': '1.5', 'M14_SHIFT': str(cal['M14_SHIFT']), 'RATE_FAC': str(20 / cal['H']), 'LINE': str(cal['LINE']), 'TAG': '_inv1scr', 'SAVE_CURVES': '0'})
sys.argv = ['x']; import sitesec as Z
from dfnhm.mechanics import barton_bandis
S = Z.setup(27); u = S['sub']; m = S['model']
fz = S['fz'][u['sid']]; bg = ~fz & ~u['bh'] & ~u['core']; flt = (fz | u['core']) & ~u['bh']
print('sub-cell length share: background %.2f, fault zone %.2f' % (u['l'][bg].sum() / u['l'][~u['bh']].sum(), u['l'][flt].sum() / u['l'][~u['bh']].sum()))
MUL = np.ones(len(u['sid']))
orig = Z.insitu
def insitu(S_, bz):
    b, comp = barton_bandis(bz, u['sn'], m.mech); b = np.where(u['bh'], S_['B_BH'], b); comp = np.where(u['bh'], 0.0, comp)
    st_c = comp + b * m.fluid.c_w; b = b * MUL ** (1 / 3)
    ls = m.net.seg_len; n = len(ls)
    return (np.bincount(u['sid'], u['l'] * b ** -3.0, n) / ls) ** (-1 / 3), np.bincount(u['sid'], u['l'] * st_c, n) / ls + S_['s_m']
Z.insitu = insitu
def run(lab):
    x = Z.tests(S, S['bz'], False); return {k: v for k, v in x.items() if k in set(zip(Z.LINKS.source, Z.LINKS.obs))}
base = run('base')
for lab, mask, f in [('bg x10', bg, 10), ('bg /10', bg, 0.1), ('fault x10', flt, 10), ('fault /10', flt, 0.1)]:
    MUL[:] = 1; MUL[mask] = f; x = run(lab); dT, dS, nd = [], [], 0
    for k, v in base.items():
        w = x[k]
        if v['resp'] != w['resp']: nd += 1
        if np.isfinite(v['D_theis']) and np.isfinite(w['D_theis']):
            dT.append(np.log10(w['S'] * w['D_theis'] / (v['S'] * v['D_theis']))); dS.append(np.log10(w['S'] / v['S']))
    dT, dS = np.abs(dT), np.abs(dS)
    print(f'{lab:10s} pairs fitted both {len(dT):2d}  |dlogT| median {np.median(dT):.2f} max {dT.max():.2f}  |dlogS| median {np.median(dS):.2f} max {dS.max():.2f}  detection changes {nd}')
