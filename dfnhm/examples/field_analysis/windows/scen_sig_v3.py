"""v3 (24 Dec, registered form; Bernard 09:42): signature 2 also from the ON onset (common threshold): share of the FLD3-silent-before
pairs with no ON onset before and an ON onset after (field value: out/field_gained_on_v1.json, 15/110 in the section); signature 5 is
reported relative to the null control K0 of the same network (s5 - s5[K0]), descriptive only.
v2 (24 Dec): signatures 1, 3, 4 from the ON-test onset (common threshold, as the field values; scen_v3 outputs); pairs with
both onsets <= 20 s dropped (as ON). Signature 2 keeps the FLD3 classification (epoch-specific threshold), as the field count.
Signatures of the kinematic scenarios (scenarios_prereg.md) from scen_v1.py outputs. MODEL ONLY: uses the field pair sets (which pairs
responded before and after, which were silent, S1 involvement) but never the field signature values.
  s1 median log10(t_on,pre / t_on,post) over the pairs responding before and after in the field (ON test, 53), where the model responds in both
  s2 share of field-silent-before pairs that are silent in the model before and respond in the model after
  s3 s1 over S1-involved pairs minus s1 over the others
  s4 per-source median of the s1 terms at INJ1-1 minus at INJ2-4
  s5 share of pairs with a Barker fit before and after whose n rises (n at a limit counted by direction, i.e. as is)
  s6 median (logS_post - logS_pre) over pairs with a Theis fit before and after
usage (from dfnhm/examples): python3 field_analysis/windows/scen_sig_v1.py <dir with <model>/r*.json> <model>  [out.json] -> prints, writes out.json (default <dir>/<model>_signatures_v3.json)"""
import os, sys, json, glob, numpy as np, pandas as pd
D, MODEL = sys.argv[1], sys.argv[2]; EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, EX)
from sitesec import STRUCT
S1 = {k for k, v in STRUCT.items() if v and v.startswith("S1")}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); BOTH = [f"{s}>{o}" for s, o, d in zip(O.source, O.obs, O.dlog_ton) if np.isfinite(d)]
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")); SIL = [f"{s}>{o}" for s, o in zip(P.source[P.pre_3 == "NO RESPONSE"], P.obs[P.pre_3 == "NO RESPONSE"])]
def s1in(k): s, o = k.split(">"); return s in S1 or o in S1
def sigs(pre, post):
    ok = lambda v: v is not None and np.isfinite(v) and v > 0
    d = {k: float(np.log10(pre[k]["ton_on"] / post[k]["ton_on"])) for k in BOTH if k in pre and ok(pre[k].get("ton_on")) and ok(post[k].get("ton_on"))
         and not (pre[k]["ton_on"] <= 20 and post[k]["ton_on"] <= 20)}
    sil = [k for k in SIL if k in pre]; add = [k for k in sil if not ok(pre[k].get("ton_on")) and ok(post[k].get("ton_on"))]
    ps = lambda src: [v for k, v in d.items() if k.startswith(src + ">")]
    nn = [(pre[k]["n"], post[k]["n"]) for k in pre if "n" in pre[k] and "n" in post.get(k, {})]
    ss = [post[k]["logS"] - pre[k]["logS"] for k in pre if "logS" in pre[k] and "logS" in post.get(k, {})]
    med = lambda v: float(np.median(v)) if len(v) else None
    a, b = med([v for k, v in d.items() if s1in(k)]), med([v for k, v in d.items() if not s1in(k)])
    i1, i2 = med(ps("inj1p1")), med(ps("inj2p4"))
    return dict(s1=med(list(d.values())), n1=len(d), s2=len(add) / len(sil) if sil else None, n2=len(sil), s3=(a - b) if a is not None and b is not None else None,
                s4=(i1 - i2) if i1 is not None and i2 is not None else None, s5=float(np.mean([y > x for x, y in nn])) if nn else None, n5=len(nn), s6=med(ss), n6=len(ss))
out = {}
for f in sorted(glob.glob(os.path.join(D, MODEL, "r*.json"))):
    R = json.load(open(f)); sd = R["seed"]; out[sd] = {k: sigs(R["states"]["pre"], R["states"][k]) for k in R["states"] if k != "pre"}
    if "K0" in out[sd]:
        for k in out[sd]:
            if out[sd][k]["s5"] is not None and out[sd]["K0"]["s5"] is not None: out[sd][k]["s5_rel"] = out[sd][k]["s5"] - out[sd]["K0"]["s5"]
    out[sd]["opened_length"] = R["opened_length"]
json.dump(out, open(sys.argv[3] if len(sys.argv) > 3 else os.path.join(D, f"{MODEL}_signatures_v3.json"), "x"), indent=1)
for sd, v in out.items():
    print("network", sd)
    for k, s in v.items():
        if k == "opened_length": continue
        print(f"  {k:6s} opened {v['opened_length'][k]:6.1f} m | s1 {s['s1']:+.2f} (n {s['n1']}) s2 {s['s2']:.2f} s3 {s['s3']:+.2f} s4 {s['s4']:+.2f} s5-K0 {s.get('s5_rel', float('nan')):+.2f} (n {s['n5']}) s6 {s['s6']:+.2f} (n {s['n6']})")
