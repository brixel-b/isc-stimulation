"""connectivity_seq_v2 (30 Dec 2026, DESCRIPTIVE; Bernard 15:57: connectivity evolution with the post-stimulation survey of March 2017).
Like-for-like cross-hole metrics for the field surveys (pre-stimulation survey and post-stimulation survey of March 2017) and for the
model step states of the v16u9 reference (pre', after each stimulation; networks 27, 218, 199). Defined before running:
 - pair set: field pairs of out/windows/pairs.csv that the model records and whose response class is determinable (not ND) both pre
   and post;
 - responding pairs: field pre_class / post_class == RESPONDS; model 'resp' of the step record;
 - median cross-hole log10 T over responding pairs with a Theis fit (field theis_pre_ok / theis_post_ok with logT_pre / logT_post;
   model 'logT', present only where its Theis fit succeeded, same feature code as the field windows);
 - median log10 onset time over responding pairs with an onset (field ton_pre / ton_post of out/onset/pairs.csv; model ton_on), onsets
   floored at 20 s as in seis_seq_v16u9_v1.
The model has no state for the time between the end of HS1 and the March survey: its last step (GK9o2m) is the state matched to the
March survey, so model "after HS1" and model "post survey" are the same state.
Also carries the model-only metrics of connectivity_seq_v1 (out/connectivity_seq_v1.json) for the figure.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B connectivity_seq_v2.py -> out/connectivity_seq_v2.json"""
import os, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); FN = os.path.join(EX, "out", "connectivity_seq_v2.json"); assert not os.path.exists(FN)
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"), encoding="utf-8"); O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"), encoding="utf-8")
R27 = json.load(open(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", "r27.json"), encoding="utf-8"))
P["key"] = P.source + ">" + P.obs; O["key"] = O.source + ">" + O.obs
P = P[P.key.isin(R27["states"]["pre"].keys()) & (P.pre_class != "ND") & (P.post_class != "ND")].copy(); KEYS = list(P.key)
fl = lambda t: np.log10(np.maximum(t, 20.0))
OT = O.set_index("key")
def field(tag):
    resp = P[f"{tag}_class"] == "RESPONDS"; th = resp & P[f"theis_{tag}_ok"].astype(bool) & np.isfinite(P[f"logT_{tag}"])
    on = [fl(OT.loc[k, f"ton_{tag}"]) for k in P.key[resp] if k in OT.index and np.isfinite(OT.loc[k, f"ton_{tag}"]) and OT.loc[k, f"ton_{tag}"] > 0]
    return dict(n_resp=int(resp.sum()), median_logT=float(P[f"logT_{tag}"][th].median()), n_logT=int(th.sum()), median_log_ton=float(np.median(on)), n_ton=len(on))
res = dict(kind="DESCRIPTIVE", n_pairs=len(KEYS), field={"pre": field("pre"), "post": field("post")}, model={})
print("pairs", len(KEYS), "field", res["field"], flush=True)
C1 = json.load(open(os.path.join(EX, "out", "connectivity_seq_v1.json"), encoding="utf-8"))
for sd in (27, 218, 199):
    R = json.load(open(os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8", f"r{sd}.json"), encoding="utf-8")); recs = []
    for nm in ["pre"] + [f"after_{h}" for h in R["seq"]["order"]]:
        st = R["states"][nm]; v = [st[k] for k in KEYS]; rs = [x for x in v if x.get("resp")]
        lt = [x["logT"] for x in rs if "logT" in x and x["logT"] is not None and np.isfinite(x["logT"])]
        on = [fl(x["ton_on"]) for x in rs if x.get("ton_on") and np.isfinite(x["ton_on"]) and x["ton_on"] > 0]
        recs.append(dict(state=nm, n_resp=len(rs), median_logT=float(np.median(lt)) if lt else None, n_logT=len(lt), median_log_ton=float(np.median(on)) if on else None, n_ton=len(on)))
        print(sd, recs[-1], flush=True)
    res["model"][str(sd)] = recs
res["model_only_v1"] = C1["networks"]; res["field_pairs_earlier"] = C1["field_pairs_earlier"]
json.dump(res, open(FN, "x", encoding="utf-8"), indent=1)
