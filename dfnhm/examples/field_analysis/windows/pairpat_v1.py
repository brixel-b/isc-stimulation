"""Pair-by-pair pattern, field vs 9 GK9o networks (25 Dec 2026), as pre-registered in pairpat_prereg.md.
usage (from dfnhm/examples/field_analysis/windows): python3 -I pairpat_v1.py -> out/pairpat_v1.json"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D = os.path.join(EX, "out", "scen_gk9_v25", "v16u8")
OUT = os.path.join(EX, "out", "pairpat_v1.json"); assert not os.path.exists(OUT)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; NP = 10000; RNG = np.random.default_rng(20261225)
W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"))
m = (W.theis_pre_ok == True) & (W.theis_post_ok == True) & W[["logT_pre", "logT_post", "logS_pre", "logS_post"]].notna().all(1); W = W[m]
FT = {f"{s}>{o}": float((a - b) - (c - d)) for s, o, a, b, c, d in zip(W.source, W.obs, W.logT_post, W.logT_pre, W.logS_post, W.logS_pre)}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = {f"{s}>{o}": float(v) for s, o, v in zip(O.source, O.obs, O.dlog_ton)}
MT, MO = {}, {}
for sd in SEEDS:
    R = json.load(open(os.path.join(D, f"r{sd}.json"))); s0, s1 = R["states"]["pre"], R["states"]["GK9o"]
    for k in set(s0) & set(s1):
        a, b = s0[k], s1[k]
        if "logT" in a and "logT" in b: MT.setdefault(k, {})[sd] = float((b["logT"] - a["logT"]) - (b["logS"] - a["logS"]))
        u, v = a.get("ton_on"), b.get("ton_on")
        if u and v and np.isfinite(u) and np.isfinite(v) and u > 0 and v > 0 and not (u <= 20 and v <= 20): MO.setdefault(k, {})[sd] = float(np.log10(u / v))
def table(F, M):
    rows = []
    for k, f in F.items():
        v = M.get(k, {})
        if len(v) >= 3: x = np.array(list(v.values())); rows.append(dict(pair=k, field=f, med=float(np.median(x)), lo=float(np.percentile(x, 16)), hi=float(np.percentile(x, 84)), n=len(x), per={str(s): v[s] for s in v}))
    return rows
def test(rows):
    f = np.array([r["field"] for r in rows]); m_ = np.array([r["med"] for r in rows]); r0 = spearmanr(f, m_)[0]
    p = (sum(spearmanr(RNG.permutation(f), m_)[0] >= r0 for _ in range(NP)) + 1) / (NP + 1)
    return dict(n=len(rows), rho=float(r0), p=float(p), bias=float(np.median(m_ - f)))
def pernet(F, M):
    out = {}
    for sd in SEEDS:
        ks = [k for k in F if sd in M.get(k, {})]
        if len(ks) >= 5: out[str(sd)] = float(spearmanr([F[k] for k in ks], [M[k][sd] for k in ks])[0])
    return out
def net27p(F, M):
    ks = [k for k in F if 27 in M.get(k, {})]; f = np.array([F[k] for k in ks]); m_ = np.array([M[k][27] for k in ks]); r0 = spearmanr(f, m_)[0]
    return dict(n=len(ks), rho=float(r0), p=float((sum(spearmanr(RNG.permutation(f), m_)[0] >= r0 for _ in range(NP)) + 1) / (NP + 1)))
TT, TO = table(FT, MT), table(FO, MO); res = dict(primary_theis=test(TT), sec_onset=test(TO))
for nm, F, M in (("theis", FT, MT), ("onset", FO, MO)):
    pn = pernet(F, M); v = np.array(list(pn.values())); res[f"pernet_{nm}"] = dict(rho=pn, median=float(np.median(v)), n_pos=int((v > 0).sum()), n=len(v)); res[f"net27_{nm}"] = net27p(F, M)
res["primary_theis"]["reproduced"] = bool(res["primary_theis"]["p"] < 0.05); res["rows_theis"] = TT; res["rows_onset"] = TO
json.dump(res, open(OUT, "x"), indent=1); print(json.dumps({k: v for k, v in res.items() if not k.startswith("rows")}, indent=1))
