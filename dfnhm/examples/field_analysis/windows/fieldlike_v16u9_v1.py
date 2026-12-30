"""fieldlike_v16u9_v1 (30 Dec 2026; v16u9_prereg.md part 3, commit 355118f4; descriptive, no exclusion): field-like criterion of the 9
networks (ensemble_e1_summary rule: s1 > 0.02 and dS < -0.02) on state K9o2, for v16u8 (out/scen_gk9_v28; signatures
out/scen_gk9_v28/v16u8_signatures_v3.json) and v16u9 (out/scen_gk9_v29_link; signatures out/gk9c_summary_v3_signatures.json, written by
gk9c_summary_v3). s1 from scen_sig_v3; dS = median logS change K9o2 - pre over pairs with Theis fits in both.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B fieldlike_v16u9_v1.py -> out/fieldlike_v16u9_v1.json"""
import os, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTF = os.path.join(EX, "out", "fieldlike_v16u9_v1.json"); assert not os.path.exists(OUTF)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
V = dict(v16u8=("scen_gk9_v28", os.path.join(EX, "out", "scen_gk9_v28", "v16u8_signatures_v3.json")), v16u9=("scen_gk9_v29_link", os.path.join(EX, "out", "gk9c_summary_v3_signatures.json")))
res = {}
for var, (d, sigf) in V.items():
    SG = json.load(open(sigf, encoding="utf-8")); res[var] = {}
    for sd in SEEDS:
        r = json.load(open(os.path.join(EX, "out", d, "v16u8", f"r{sd}.json"), encoding="utf-8")); pre, st = r["states"]["pre"], r["states"]["K9o2"]
        c = [p for p in pre if "logS" in pre[p] and "logS" in st.get(p, {})]; dS = float(np.median([st[p]["logS"] - pre[p]["logS"] for p in c])) if c else None
        s1 = SG[str(sd)]["K9o2"]["s1"]
        res[var][str(sd)] = dict(s1=s1, dS=dS, n_theis=len(c), field_like=bool(s1 is not None and dS is not None and s1 > 0.02 and dS < -0.02))
out = dict(prereg="v16u9_prereg.md part 3 (commit 355118f4)", rule="s1 > 0.02 and dS < -0.02 on K9o2", per_variant=res,
           n_field_like={v: int(sum(x["field_like"] for x in r.values())) for v, r in res.items()},
           changed=[sd for sd in map(str, SEEDS) if res["v16u8"][sd]["field_like"] != res["v16u9"][sd]["field_like"]])
json.dump(out, open(OUTF, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
