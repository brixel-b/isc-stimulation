"""v2: network 27 read from out/scen_k9_v18 (first ensemble; v1 failed, r27 not in E1).
K0 null control (no opening; post rates, post noise, same record length) from the E1 run for the 9 field-like seeds, descriptive, post hoc.
Descriptive check after pairpat_v1 (25 Dec 2026, post hoc): same per-pair Theis/onset statistic for states G (local gain-matched opening only,
tuned to field single-hole gains) and K9o (bridges only), to see where the pair pattern comes from. Also: share of field pairs touching a stimulated interval.
usage (from dfnhm/examples/field_analysis/windows): python3 -I pairpat_k0_v2.py -> out/pairpat_k0_v2.json"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D = os.path.join(EX, "out", "scen_e1_v24", "v16u8")
OUT = os.path.join(EX, "out", "pairpat_k0_v2.json"); assert not os.path.exists(OUT)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; RNG = np.random.default_rng(20261225); NP = 10000
STIM = {"inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"}
W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"))
W = W[(W.theis_pre_ok == True) & (W.theis_post_ok == True) & W[["logT_pre", "logT_post", "logS_pre", "logS_post"]].notna().all(1)]
FT = {f"{s}>{o}": float((a - b) - (c - d)) for s, o, a, b, c, d in zip(W.source, W.obs, W.logT_post, W.logT_pre, W.logS_post, W.logS_pre)}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = {f"{s}>{o}": float(v) for s, o, v in zip(O.source, O.obs, O.dlog_ton)}
res = {}
for st in ("K0", "K9o"):
    MT, MO = {}, {}
    for sd in SEEDS:
        R = json.load(open(os.path.join(EX, "out", "scen_k9_v18" if sd == 27 else "scen_e1_v24", "v16u8", f"r{sd}.json"))); s0, s1 = R["states"]["pre"], R["states"][st]
        for k in set(s0) & set(s1):
            a, b = s0[k], s1[k]
            if "logT" in a and "logT" in b: MT.setdefault(k, []).append((b["logT"] - a["logT"]) - (b["logS"] - a["logS"]))
            u, v = a.get("ton_on"), b.get("ton_on")
            if u and v and np.isfinite(u) and np.isfinite(v) and u > 0 and v > 0 and not (u <= 20 and v <= 20): MO.setdefault(k, []).append(np.log10(u / v))
    for nm, F, M in (("theis", FT, MT), ("onset", FO, MO)):
        ks = [k for k in F if len(M.get(k, [])) >= 3]; f = np.array([F[k] for k in ks]); m_ = np.array([np.median(M[k]) for k in ks]); r0 = spearmanr(f, m_)[0]
        p = (sum(spearmanr(RNG.permutation(f), m_)[0] >= r0 for _ in range(NP)) + 1) / (NP + 1)
        res[f"{st}_{nm}"] = dict(n=len(ks), rho=float(r0), p=float(p), med_model=float(np.median(m_)))
ks = [k for k in FT]; touch = [any(x in STIM for x in k.split(">")) for k in ks]
res["theis_pairs_touching_stimulated"] = dict(n=len(ks), touching=int(sum(touch)))
src = {k: k.split(">")[0] for k in ks}; res["theis_pairs_by_source"] = pd.Series(src).value_counts().to_dict()
json.dump(res, open(OUT, "x"), indent=1); print(json.dumps(res, indent=1))
