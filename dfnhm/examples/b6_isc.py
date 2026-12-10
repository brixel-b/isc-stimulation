"""B6 part 1 (ISC side, fixed before the literature search): opening per unit slip at the six stimulated intervals.
Docs-log entry '2026-12-11 - PRE-REGISTRATION (not yet run): bridges B1-B4, B6', section B6 (approved 00:30).
Inputs (all from the frozen single-fracture fit, mechanism/final_fit.py, rev 235 of the log):
  delta_U = 81 um [61-110] zero-stress opening, uniform across intervals (Monte Carlo 95 % range)
  slip u = mid of Krietsch et al. (2020) Table 1 ranges (mm): HS2 0.975, HS4 1.1, HS3 1.25, HS8 0.5, HS1 0.755; HS5 not given (excluded)
  in-situ effective normal stress after stimulation = C4 jacking pressure - 0.3 MPa
  retained opening at in-situ stress = Barton-Bandis aperture(b0 + delta) - aperture(b0), v12 parameters (Kni 20 GPa/m, Vm 0.9 b0),
  b0 from the pre-stimulation interval k (one flowing fracture, L = monitoring interval length)
Outputs per interval: delta/u (unloaded), psi = atan(delta/u), retained/u, sigma_n'. Matching rules for lab values (fixed here):
  - rock: granite, granodiorite or similar crystalline rock; natural or tensile (rough) joints; not saw-cut
  - normal stress within a factor 2 of the ISC range (1.8-15 MPa)
  - dilation over the first 0.5-2.5 mm of shear (mean dilation per unit shear, or the mobilised dilation angle at that displacement);
    peak dilation angles are used only if the peak lies at <= 2.5 mm, and flagged
  - each value cited with source, normal stress and displacement; values only from text/tables found, never from memory
  - comparison quantity: ISC delta/u (unloaded) and retained/u (at in-situ stress) bracket the lab dilation under load
  python b6_isc.py -> figures_out/b6_isc[_k].json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, '..')
from dfnhm.mechanics import FractureMechanics, barton_bandis, bb_invert
BK = dict(HS8=(-17.15, -14.85), HS3=(-16.45, -14.61), HS1=(-16.47, -14.70), HS5=(-15.00, -13.95), HS2=(-14.28, -13.49), HS4=(-14.07, -13.27))
MON = dict(HS4=('INJ1.P4', 2.0), HS5=('INJ1.P3', 3.0), HS3=('INJ1.P2', 3.0), HS2=('INJ1.P1', 7.0), HS8=('INJ1.P5', 6.0), HS1=('INJ2.P1', 12.5))
PJ2 = dict(HS2=4.9, HS4=7.1, HS5=6.9, HS3=4.8, HS8=5.4, HS1=5.6); PJ4 = dict(HS2=4.9, HS4=6.8, HS5=7.75, HS3=4.7, HS8=5.2, HS1=3.9)
SLIP = dict(HS2=0.975, HS4=1.1, HS3=1.25, HS8=0.5, HS1=0.755)
P0, DELTA, DLO, DHI = 0.3e6, 81e-6, 61e-6, 110e-6
m = FractureMechanics(); rows = []
for hs in ('HS8', 'HS3', 'HS1', 'HS2', 'HS4'):
    L = MON[hs][1]; b_h0 = (12 * 10 ** BK[hs][0] * L) ** (1 / 3)
    s2, s4 = PJ2[hs] * 1e6 - P0, PJ4[hs] * 1e6 - P0
    bz0 = float(bb_invert(np.array([b_h0]), np.array([s2]), m)[0])
    ret = {d: float(barton_bandis(np.array([bz0 + d]), np.array([s4]), m)[0][0] - barton_bandis(np.array([bz0]), np.array([s4]), m)[0][0]) for d in (DLO, DELTA, DHI)}
    u = SLIP[hs] * 1e-3
    rows.append(dict(hs=hs, interval=MON[hs][0], slip_mm=SLIP[hs], sigma_n_eff_MPa=round(s4 / 1e6, 2),
                     delta_over_u=round(DELTA / u, 4), delta_over_u_range=[round(DLO / u, 4), round(DHI / u, 4)],
                     psi_deg=round(float(np.degrees(np.arctan(DELTA / u))), 2),
                     retained_um=round(ret[DELTA] * 1e6, 1), retained_over_u=round(ret[DELTA] / u, 4),
                     retained_over_u_range=[round(ret[DLO] / u, 4), round(ret[DHI] / u, 4)]))
res = dict(rows=rows, sigma_range_MPa=[min(r['sigma_n_eff_MPa'] for r in rows), max(r['sigma_n_eff_MPa'] for r in rows)],
           lab_sigma_window_MPa=[1.8, 15.0], note='HS5 excluded: no slip given in Krietsch Table 1 (final_fit.py SLIP).')
st = 'figures_out/b6_isc'; j = 1
while os.path.exists(st + '.json'): st = f'figures_out/b6_isc_{j}'; j += 1
json.dump(res, open(st + '.json', 'w'), indent=1); print('written', st); print(json.dumps(res, indent=1))
