"""EGS Collab lab hydroshearing (Meng et al. 2022, JGR Solid Earth 127, e2021JB023000, Table as pasted by Bernard 26 Dec 2026) in the
additive-aperture frame (DESCRIPTIVE). 'Pre' = fracture permeability after mechanical shear, 'post' = after hydroshear.
Specimens: 25 mm diameter, 25 mm long; reported bulk permeability k = 4 Q mu L/(pi D^2 dP) (whole cross-section).
For one fracture of width D and length L carrying all the flow: Q = b^3 D dP/(12 mu L)  =>  k = b^3/(3 pi D),  b = (3 pi D k)^(1/3),
fracture transmissivity T = rho g b^3/(12 mu) = rho g pi D k/(4 mu). Matrix flow neglected (intact k 1e-4 to 1e-3 mD; 0.2-0.35 mD for
PS01-11 and YA02-05, comparable to their fracture values: flagged). Ranges: lower and upper bounds used; '0' lower bound -> 1 uD floor.
Point value = geometric mean of the bounds. usage: python3 -I additive_lab_v1.py -> out/additive_lab_v1.json"""
import os, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
OUTF = os.path.join(EX, "out", "additive_lab_v1.json"); assert not os.path.exists(OUTF)
MD = 9.869233e-16; D = 0.025; RG = 9810.0; MU = 1.0e-3; FLOOR = 1e-3   # mD
# specimen: (pre_lo, pre_hi, post_lo, post_hi, phyllosilicate %, hydroshear occurred, intact k range mD)
L = {"PS01-03": (0.2, 0.4, 0.0, 5.0, 30.5, True, "<1e-4"), "PS01-06": (0.01, 0.1, 0.1, 1.0, 18.4, True, "<1e-4"),
     "PS01-08": (0.3, 1.2, 4.0, 7.0, 11.8, True, "<1e-3"), "PS01-09": (0.002, 0.008, 0.001, 0.56, 21.1, False, "1e-4-1e-3"),
     "PS01-11": (0.02, 0.03, 0.002, 0.01, 77.3, True, "0.2-0.3"), "YA02-05": (0.6, 6.0, 0.3, 0.9, None, True, "0.3-0.35")}
bk = lambda k_md: (3*np.pi*D*max(k_md, FLOOR)*MD)**(1/3)*1e6          # um
Tk = lambda k_md: RG*np.pi*D*max(k_md, FLOOR)*MD/(4*MU)                 # m2/s
gm = lambda a, b: np.sqrt(max(a, FLOOR)*max(b, FLOOR))
out = {"source": "Meng et al. 2022 JGR Solid Earth, table pasted by user", "D_m": D, "mu": MU, "floor_mD": FLOOR, "specimens": {}}
for s, (a, b, c, d, ph, hs, ik) in L.items():
    k0, k1 = gm(a, b), gm(c, d); b0, b1 = bk(k0), bk(k1)
    out["specimens"][s] = {"phyllosilicate_pct": ph, "hydroshear_occurred": hs, "intact_k_mD": ik,
        "k0_mD": round(k0, 4), "k1_mD": round(k1, 4), "logT0": round(float(np.log10(Tk(k0))), 2), "logT0_range": [round(float(np.log10(Tk(a))), 2), round(float(np.log10(Tk(b))), 2)],
        "G": round(float(np.log10(k1/k0)), 2), "G_range": [round(float(np.log10(max(c, FLOOR)/b)), 2), round(float(np.log10(d/max(a, FLOOR))), 2)],
        "b0_um": round(b0, 2), "b1_um": round(b1, 2), "db_um": round(b1 - b0, 2), "db_range_um": [round(bk(c) - bk(b), 2), round(bk(d) - bk(a), 2)]}
json.dump(out, open(OUTF, "x"), indent=1)
for s, r in out["specimens"].items(): print(s, r["logT0"], r["logT0_range"], "G", r["G"], r["G_range"], "b0", r["b0_um"], "db", r["db_um"], r["db_range_um"], "phyl", r["phyllosilicate_pct"])
