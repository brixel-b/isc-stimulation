"""Anomalous-diffusion check (24 Dec 2026; DESCRIPTIVE; Bernard 01:08). Scaling of response time with distance, t = a r^dw: dw = 2 for
normal (Fickian) diffusion, dw > 2 for sub-diffusion (fractal / channelled networks), dw < 2 for super-diffusion.
Field: onsets of the TW analysis (out/windows/pairs.csv, ton_pre / ton_post, 3D interval distance r), responding pairs only.
Model: G1 seed 29 at the step-A state (cache of fig_pressure_stepA_v1), time at which dp/Q first exceeds fixed thresholds
(1e-4 and 1e-3 kPa per ml/min; NOT the field noise thresholds, which belong to the baseline check), r = distance in the 2D section.
Fits: OLS of log10 t on log10 r, per source (>= 5 pairs) and pooled with one intercept per source; 95 % interval from 2000 bootstrap
resamples of pairs (within source for the pooled fit).
usage (from dfnhm/examples): python3 field_analysis/windows/anomalous_v1.py -> out/anomalous_v1.json"""
import os, sys, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); os.chdir(EX)
FN = os.path.join(EX, "out", "anomalous_v1.json"); assert not os.path.exists(FN)
rng = np.random.default_rng(20261224)
def pooled(df):
    S = sorted(df.src.unique()); X = np.column_stack([np.log10(df.r)] + [(df.src == s).astype(float) for s in S]); y = np.log10(df.t)
    return float(np.linalg.lstsq(X, y, rcond=None)[0][0])
def single(df): return float(np.polyfit(np.log10(df.r), np.log10(df.t), 1)[0])
def boot(df, f, by_src):
    v = []
    for _ in range(2000):
        b = pd.concat([g.sample(len(g), replace=True, random_state=int(rng.integers(1 << 31))) for _, g in df.groupby("src")]) if by_src else df.sample(len(df), replace=True, random_state=int(rng.integers(1 << 31)))
        try: v.append(f(b))
        except Exception: pass
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
def analyse(df):
    out = dict(n=len(df), pooled=pooled(df), pooled_ci=boot(df, pooled, True), per_source={})
    for s, g in df.groupby("src"):
        if len(g) >= 5 and g.r.nunique() >= 3: out["per_source"][s] = dict(n=len(g), dw=single(g), ci=boot(g, single, False))
    return out
res = dict(method=__doc__.split("\n")[1:3])
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv"))
for ep in ("pre", "post"):
    k = (P[f"{ep}_class"] == "RESPONDS") & np.isfinite(P[f"ton_{ep}"]) & np.isfinite(P.r) & (P.r > 0)
    res[f"field_{ep}"] = analyse(pd.DataFrame(dict(src=P.source[k], r=P.r[k], t=P[f"ton_{ep}"][k])))
both = P[(P.pre_class == "RESPONDS") & (P.post_class == "RESPONDS") & np.isfinite(P.ton_pre) & np.isfinite(P.ton_post) & (P.r > 0)]
res["field_both_pairs"] = dict(n=len(both), pre=pooled(both.assign(src=both.source, t=both.ton_pre)), post=pooled(both.assign(src=both.source, t=both.ton_post)))
D = json.load(open(os.path.join(EX, "out", "fig_pressure_stepA_v1", "pressure_r29.json")))
for th in (1e-4, 1e-3):
    rows = []
    for key, v in D.items():
        t, p = np.asarray(v["t"]), np.asarray(v["dp_per_q"]); j = np.where(p >= th)[0]
        if len(j) and j[0] > 0: rows.append(dict(src=key.split(">")[0], r=v["r"], t=float(t[j[0]])))
    res[f"model_seed29_th{th:g}"] = analyse(pd.DataFrame(rows))
json.dump(res, open(FN, "x"), indent=1)
for k, v in res.items():
    if isinstance(v, dict) and "pooled" in v:
        print(k, "n", v["n"], "dw pooled", round(v["pooled"], 2), np.round(v["pooled_ci"], 2), {s: (round(x["dw"], 2), np.round(x["ci"], 2).tolist(), x["n"]) for s, x in v["per_source"].items()})
print("field both-epoch pairs", res["field_both_pairs"])
