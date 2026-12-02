"""Percolation parameter of the v6 site networks, same definition as benchmarks/critical_scaling.py (Bour & Davy; percolation_parameter
on generated lengths, L = 80 m) and p_c = 6.78 for the a = 2.3 power law. Background only and all natural fractures (+ damage zones)."""
import os, sys, json, numpy as np
VAR = {'sparse': dict(BG_P21='0.4'), 'short': dict(BG_ALPHA='3.0'), 'baseline': {}, 'long': dict(BG_ALPHA='2.0'), 'dense': dict(BG_P21='1.2'), 'above': dict(BG_P21='1.2')}
v = sys.argv[1]; os.environ.update(SITE_L='80', LINE='1', SEG_RULES='1', ALPHA='1e5', BG='1e3', RATE_FAC='2', **VAR[v])
import sitesec as Z, concept_model as CM
from dfnhm.geometry import percolation_parameter
REC = []; _s = CM._seg; _b = CM.build
def seg(c, strike, l): REC.append(np.asarray(l, float).copy()); return _s(c, strike, l)
def build(*a, **k): REC.clear(); return _b(*a, **k)
CM._seg = seg; CM.build = build; Z.CM.build = build
PC = 6.78; bg, al = [], []
for sd in range(3, 19):
    S = Z.setup(sd); L = S['model'].net.L; bg.append(percolation_parameter(REC[-1], L) / PC); al.append(percolation_parameter(np.concatenate(REC), L) / PC)
print(f'{v:9s} p/p_c background {np.median(bg):.2f} [{min(bg):.2f}-{max(bg):.2f}]   with damage zones {np.median(al):.2f} [{min(al):.2f}-{max(al):.2f}]')
json.dump(dict(bg=bg, all=al), open(f'out/concept_campaign/p_over_pc_{v}.json', 'w'))
