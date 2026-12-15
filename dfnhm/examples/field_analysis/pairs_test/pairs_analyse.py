"""Pair-by-pair coupling test, ANALYSIS step (pairs_prereg.md, tag pairs-prereg-20261215). Reads out/pairs_test/<model>_r<seed>.json
and the frozen FLD3 field classes; writes out/pairs_test/results.json (never overwritten).
P1: Cohen's kappa field vs model, pre-stimulation, determinable pairs, out-of-sample (not in cri_paired_D_v12); null = model labels permuted
within source (10 000, seed 20261215). P2: Spearman rho of per-interval gained counts (a pair counts at source and receiver), variant A;
null = model gained labels permuted among the model's pre NO RESPONSE pairs. Secondary: variant B, recall/precision of field-gained pairs,
S1 vs S3 share, 2 and 5 sigma, accepted-network ensembles (descriptive)."""
import os, sys, json, glob, numpy as np, pandas as pd
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUTD = os.path.join(EX, "out", "pairs_test")
FN = os.path.join(OUTD, "results.json"); assert not os.path.exists(FN)
SEED, NPERM = 20261215, 10000
F = pd.read_csv(os.path.join(EX, "out", "fld3", "pairs.csv")); F["pair"] = F.source + ">" + F.obs
CAL = pd.read_csv(os.path.join(EX, "..", "..", "data", "cri_paired_D_v12.csv")); CALP = set(CAL.source + ">" + CAL.obs)
S1I, S3I = {"inj1p1", "inj1p2", "inj1p5", "inj2p1"}, {"inj1p3", "inj1p4"}
def cls(A, sig, q, k):
    if A > k*sig + q: return "R"
    if A < sig + q: return "N"
    return "ND"
def kappa(a, b):
    a, b = np.asarray(a), np.asarray(b); po = np.mean(a == b); pe = np.mean(a == "R")*np.mean(b == "R") + np.mean(a == "N")*np.mean(b == "N")
    return float((po - pe)/(1 - pe)) if pe < 1 else np.nan
def table(res, k=3.0):
    rows = []
    for p, v in res["pairs"].items():
        f = F[F.pair == p].iloc[0]
        r = dict(pair=p, source=f.source, obs=f.obs, cal=p in CALP, f_pre={"RESPONDS": "R", "NO RESPONSE": "N"}.get(f[f"pre_{int(k)}"], "ND"),
                 f_post={"RESPONDS": "R", "NO RESPONSE": "N"}.get(f[f"post_{int(k)}"], "ND"), f_cls=f[f"class_{int(k)}"])
        r["m_pre"] = cls(v["A_pre"], f.pre_sigma, f.pre_q, k)
        for vv in ("A", "B"): r[f"m_{vv}"] = cls(v[f"A_{vv}"], f.post_sigma, f.post_q, k)
        rows.append(r)
    return pd.DataFrame(rows)
def p1(T, rng, oos=True):
    D = T[(T.f_pre != "ND") & (T.m_pre != "ND") & (~T.cal if oos else True)]
    if len(D) < 5: return dict(n=len(D), kappa=None, p=None)
    k0 = kappa(D.f_pre, D.m_pre); nul = np.empty(NPERM); g = [np.where(D.source.values == s)[0] for s in D.source.unique()]; m = D.m_pre.values.copy()
    for i in range(NPERM):
        mm = m.copy()
        for ix in g: mm[ix] = m[rng.permutation(ix)]
        nul[i] = kappa(D.f_pre.values, mm)
    return dict(n=int(len(D)), kappa=k0, p=float((np.sum(nul >= k0) + 1)/(NPERM + 1)),
                confusion={f"field {a} / model {b}": int(((D.f_pre == a) & (D.m_pre == b)).sum()) for a in "RN" for b in "RN"})
def counts(T, gained):
    iv = sorted(set(T.source) | set(T.obs)); c = dict.fromkeys(iv, 0)
    for s, o in zip(T.source[gained], T.obs[gained]): c[s] += 1; c[o] += 1
    return np.array([c[k] for k in iv]), iv
def p2(T, var, rng):
    fg = (T.f_cls == "gained").values; mg = ((T.m_pre == "N") & (T[f"m_{var}"] == "R")).values
    cf, iv = counts(T, fg); cm, _ = counts(T, mg)
    out = dict(n_field_gained=int(fg.sum()), n_model_gained=int(mg.sum()), per_interval={k: [int(a), int(b)] for k, a, b in zip(iv, cf, cm)})
    if mg.sum() == 0 or np.std(cm) == 0: out.update(rho=None, p=None, reading="NOT SUPPORTED (model gains no couplings)" if mg.sum() == 0 else "NOT SUPPORTED (no spread)"); return out
    r0 = spearmanr(cf, cm).statistic; elig = np.where((T.m_pre == "N").values)[0]; nul = np.empty(NPERM)
    for i in range(NPERM):
        g = np.zeros(len(T), bool); g[rng.choice(elig, int(mg.sum()), replace=False)] = True; c2, _ = counts(T, g)
        nul[i] = spearmanr(cf, c2).statistic if np.std(c2) > 0 else 0.0
    p = float((np.sum(nul >= r0) + 1)/(NPERM + 1)); out.update(rho=float(r0), p=p, reading="SUPPORTED" if (r0 > 0 and p < 0.05) else "NOT SUPPORTED")
    tp = int((fg & mg).sum()); out.update(recall=tp/max(fg.sum(), 1), precision=tp/max(mg.sum(), 1), tp=tp)
    tch = lambda m_, I: int(sum(1 for s, o in zip(T.source[m_], T.obs[m_]) if s in I or o in I))
    out["touch_S1_S3"] = dict(field=[tch(fg, S1I), tch(fg, S3I)], model=[tch(mg, S1I), tch(mg, S3I)]); return out
R = {"prereg_tag": "pairs-prereg-20261215", "models": {}}
for model in ("mb", "v15"):
    fs = sorted(glob.glob(os.path.join(OUTD, f"{model}_r*.json"))); M = {}
    for f in fs:
        res = json.load(open(f)); seed = res["seed"]; rng = np.random.default_rng(SEED); T = table(res)
        e = dict(excluded_receivers=res["excluded_receivers"], n_pairs=len(T), P1=p1(T, rng), P1_all_pairs=p1(T, rng, oos=False), P2_A=p2(T, "A", rng), P2_B=p2(T, "B", rng))
        e["P1"]["reading"] = "SUPPORTED" if (e["P1"]["kappa"] is not None and e["P1"]["kappa"] > 0 and e["P1"]["p"] < 0.05) else "NOT SUPPORTED"
        e["model_classes_A"] = {c: int(n) for c, n in pd.Series(np.where(T.m_pre == "R", np.where(T.m_A == "R", "both", "lost"), np.where(T.m_A == "R", "gained", "neither"))).value_counts().items()}
        if seed == 36:
            e["sens"] = {}
            for k in (2.0, 5.0):
                Tk = table(res, k); rk = np.random.default_rng(SEED); e["sens"][f"{int(k)}sigma"] = dict(P1=p1(Tk, rk), P2_A=p2(Tk, "A", rk))
        M[str(seed)] = e; print(model, seed, "P1", e["P1"].get("kappa"), e["P1"].get("p"), "| P2_A", e["P2_A"].get("rho"), e["P2_A"].get("p"), e["P2_A"]["n_model_gained"], flush=True)
    R["models"][model] = M
json.dump(R, open(FN, "x"), indent=1, default=float); print("saved", FN)
