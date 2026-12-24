"""Readings of step E (scenarios_prereg.md, tag scenarios-prereg-20261224), applying exactly the registered rules to the signature files
of scen_sig_v3.py. Per state and signature (1-4, 6): CONSISTENT if the field value lies inside the 10-90 % range of the network values,
otherwise NOT CONSISTENT (model too small / too large). A state reproduces the field change only if CONSISTENT on 1, 2 and 4.
Paired comparison: each scenario against K0 and between scenarios, per signature, sign test over the networks (two-sided, ties dropped).
usage (from dfnhm/examples): python3 field_analysis/windows/scen_read_v1.py <signatures.json> <model> -> prints, writes out/scen_v3/<model>_readings.json"""
import os, sys, json, itertools, numpy as np
from scipy.stats import binomtest
SIGF, MODEL = sys.argv[1], sys.argv[2]; EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
FIELD = dict(s1=0.19, s2=15 / 110, s3=0.12, s4=0.43, s6=-0.18); DECIDE = ("s1", "s2", "s4")
FIELD["s1"] = float(json.load(open(os.path.join(EX, "out", "onset", "result.json")))["median_dlog_ton"])   # exact registered field values
FIELD["s2"] = float(json.load(open(os.path.join(EX, "out", "field_gained_on_v1.json")))["share_section"])
S = json.load(open(SIGF)); seeds = sorted(S, key=int); states = [k for k in S[seeds[0]] if k != "opened_length"]
res = dict(model=MODEL, networks=[int(s) for s in seeds], field=FIELD, states={}, paired={})
for st in states:
    r = dict(opened_length_median=float(np.median([S[s]["opened_length"][st] for s in seeds])))
    for g in ("s1", "s2", "s3", "s4", "s6"):
        v = np.array([S[s][st][g] for s in seeds if S[s][st][g] is not None], float); lo, hi = np.percentile(v, [10, 90]); f = FIELD[g]
        r[g] = dict(median=float(np.median(v)), p10=float(lo), p90=float(hi), n=len(v),
                    reading="CONSISTENT" if lo <= f <= hi else ("NOT CONSISTENT (model too small)" if hi < f else "NOT CONSISTENT (model too large)"))
    v5 = [S[s][st].get("s5_rel") for s in seeds if S[s][st].get("s5_rel") is not None]; r["s5_rel_median"] = float(np.median(v5)) if v5 else None
    r["reproduces_field_change"] = all(r[g]["reading"] == "CONSISTENT" for g in DECIDE); res["states"][st] = r
for a, b in itertools.combinations(states, 2):
    for g in ("s1", "s2", "s3", "s4", "s6"):
        d = [S[s][a][g] - S[s][b][g] for s in seeds if S[s][a][g] is not None and S[s][b][g] is not None]; d = [x for x in d if abs(x) > 1e-12]
        k = sum(x > 0 for x in d); p = binomtest(k, len(d), 0.5).pvalue if d else None
        res["paired"][f"{a}-{b}:{g}"] = dict(n=len(d), n_pos=k, median=float(np.median(d)) if d else 0.0, p_sign=p)
json.dump(res, open(os.path.join(EX, "out", "scen_v3", f"{MODEL}_readings.json"), "x"), indent=1)
print(MODEL, "networks", len(seeds), "field", {k: round(v, 3) for k, v in FIELD.items()})
for st, r in res["states"].items():
    print(f"  {st:6s} opened {r['opened_length_median']:6.1f} m | " + " | ".join(f"{g} {r[g]['median']:+.2f} [{r[g]['p10']:+.2f},{r[g]['p90']:+.2f}] {r[g]['reading'].replace('NOT CONSISTENT', 'NOT')}" for g in ("s1", "s2", "s4"))
          + f" || s3 {r['s3']['median']:+.2f} {r['s3']['reading'][:3]} s6 {r['s6']['median']:+.2f} {r['s6']['reading'][:3]} | REPRODUCES: {r['reproduces_field_change']}")
for k in [f"{x}-K0:s1" for x in states if x != "K0"] + [f"K0-{x}:s1" for x in states if x != "K0"]:
    if k in res["paired"]: print("  paired", k, res["paired"][k])
