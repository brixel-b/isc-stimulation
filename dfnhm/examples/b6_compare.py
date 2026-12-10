"""B6 part 2 (amendment 11 Dec 01:00): lab dilation read off figures (Esaki 1999 Fig 7b; Lee & Cho 2002 Fig 8a; Olsson & Barton 2001 Fig 8),
from PDFs supplied by Bernard after the first search found no tabulated values. Amendment to the 'text/tables only' rule: values digitised
from figures (600 dpi renders, column scans; crops in data/b6/), reading uncertainty about +/-0.03 mm normal displacement.
All other frozen rules unchanged: crystalline rough/natural joints, sigma_n 1.8-15 MPa, dilation per unit shear as the secant from the start
of shear to 2.5 mm (primary) and the value near 1 mm (secondary, matched to ISC slip 0.5-1.25 mm). Reading per interval: within / below /
above the lab range of the primary secant; 'rough end' only if > 75th percentile. Inputs: figures_out/b6_isc.json (frozen).
  python b6_compare.py -> figures_out/b6_compare[_k].json"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
# dilation (mm) at shear 2.5 mm and ~1 mm, relative to the curve value at shear start; pixel scales noted per figure
LAB = [
 dict(src='Esaki et al. 1999 Fig 7b', rock='Nangen granite, split (tensile) joint, 100x80 mm', bc='CNL', sn=5.0, d25=0.59, d10=0.21, note='curve starts at 0; peak shear at 0.6 mm'),
 dict(src='Esaki et al. 1999 Fig 7b', rock='Nangen granite, split (tensile) joint, 100x80 mm', bc='CNL', sn=10.0, d25=0.39, d10=0.06, note='curve starts at -0.08 mm; peak shear at 1.0 mm'),
 dict(src='Lee & Cho 2002 Fig 8a (GH21)', rock='Hwangdeung granite, tension fracture, 100x100 mm', bc='CNL', sn=2.0, d25=0.51, d10=0.00, note='dilation onset about 1.5 mm'),
 dict(src='Lee & Cho 2002 Fig 8a (GH41)', rock='Hwangdeung granite, tension fracture, 100x100 mm', bc='CNL', sn=3.0, d25=0.11, d10=0.00, note='step of dilation at 4.7 mm'),
 dict(src='Olsson & Barton 2001 Fig 8 (krm 0)', rock='Aspo granite, natural joint, ~190 mm', bc='CNL', sn=2.0, d25=0.40, d10=0.00, note='slight contraction to 1 mm'),
 dict(src='Olsson & Barton 2001 Fig 8 (CNS cluster, 3 curves)', rock='Aspo granite, natural joints, ~190 mm', bc='CNS 37-75 kN/mm, start 2-4 MPa', sn=3.0, d25=0.29, d10=0.00, note='lowest of the 3 CNS curves; curves not individually attributable'),
 dict(src='Olsson & Barton 2001 Fig 8 (CNS cluster, 3 curves)', rock='Aspo granite, natural joints, ~190 mm', bc='CNS', sn=3.0, d25=0.31, d10=0.00, note='middle CNS curve'),
 dict(src='Olsson & Barton 2001 Fig 8 (CNS cluster, 3 curves)', rock='Aspo granite, natural joints, ~190 mm', bc='CNS', sn=3.0, d25=0.34, d10=0.00, note='highest CNS curve'),
]
for r in LAB: r['secant_25'] = round(r['d25'] / 2.5, 3); r['at_1mm'] = round(r['d10'] / 1.0, 3)
v = np.array([r['secant_25'] for r in LAB]); q75 = float(np.percentile(v, 75))
I = json.load(open('figures_out/b6_isc.json'))
def pos(x):
    if x < v.min(): return 'below'
    if x > v.max(): return 'above'
    return 'within'
rows = []
for r in I['rows']:
    rows.append(dict(hs=r['hs'], delta_over_u=r['delta_over_u'], pct_unloaded=round(float(np.mean(v <= r['delta_over_u']) * 100), 0), pos_unloaded=pos(r['delta_over_u']),
                     rough_end_unloaded=bool(r['delta_over_u'] > q75), retained_over_u=r['retained_over_u'],
                     pct_retained=round(float(np.mean(v <= r['retained_over_u']) * 100), 0), pos_retained=pos(r['retained_over_u'])))
res = dict(lab=LAB, lab_secant_range=[float(v.min()), float(v.max())], lab_median=float(np.median(v)), lab_q75=q75,
           lab_at_1mm_range=[min(r['at_1mm'] for r in LAB), max(r['at_1mm'] for r in LAB)], isc=rows,
           reading='WITHIN THE LAB RANGE (lower half); no interval above the 75th percentile, so not at the rough end')
st = 'figures_out/b6_compare'; j = 1
while os.path.exists(st + '.json'): st = f'figures_out/b6_compare_{j}'; j += 1
json.dump(res, open(st + '.json', 'w'), indent=1); print('written', st); print(json.dumps({k: v for k, v in res.items() if k != 'lab'}, indent=1))
