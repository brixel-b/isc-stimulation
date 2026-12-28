"""xh_drain_closure_summary_v1 (28 Dec 2026, DESCRIPTIVE): pools out/xh_drain_closure_v2 over the 9 networks and compares with the field.
Per pair and state: median over networks of dlog onset = log10(ton_pre / ton_state) (positive = earlier, as the field dlog_ton), of
dlog A = log10(A_state / A_pre) and of dlog r1200. Field: out/onset/pairs.csv (dlog_ton, dlogA); dp at 1200 s for INJ2-4 from
out/onset_robust_v1/inj2p4_amplitudes.csv (pre vs post b). Per source and state: Spearman rho with the field, sign agreement, RMS.
usage (from dfnhm/examples/field_analysis/windows): python3 xh_drain_closure_summary_v1.py"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); IN = os.path.join(EX, "out", "xh_drain_closure_v2")
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; J = {s: json.load(open(os.path.join(IN, f"s{s}.json"), encoding="utf-8")) for s in SEEDS}
ON = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")).set_index(["source", "obs"])
AM = pd.read_csv(os.path.join(EX, "out", "onset_robust_v1", "inj2p4_amplitudes.csv")).pivot(index="obs", columns="test", values="dp_1200")
ST = ["post", "post_D", "post_C", "post_DC"]; SRC = ["inj2p4", "prp1p2", "inj1p4", "inj1p1"]
def lg(a, b): return np.log10(a / b) if (np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0) else np.nan
rows = []
for src in SRC:
    obs = [k for k in J[27]["states"]["pre"][src] if isinstance(J[27]["states"]["pre"][src][k], dict)]
    for o in obs:
        r = dict(source=src, obs=o, f_on=ON.dlog_ton.get((src, o), np.nan), f_A=ON.dlogA.get((src, o), np.nan),
                 f_r1200=(lg(AM.loc[o, "inj2p4_b"], AM.loc[o, "pre"]) if (src == "inj2p4" and o in AM.index) else np.nan))
        for st in ST:
            v = {k: [] for k in ("on", "A", "r")}
            for s in SEEDS:
                p, q = J[s]["states"]["pre"][src][o], J[s]["states"][st][src][o]
                v["on"].append(lg(p["ton"], q["ton"])); v["A"].append(lg(q["A"], p["A"])); v["r"].append(lg(q["r1200"], p["r1200"]))
            for k, a in v.items():
                a = np.array(a, float); r[f"{st}_{k}"] = float(np.nanmedian(a)) if np.isfinite(a).any() else np.nan
            r[f"{st}_on_nslower"] = int(np.sum(np.array(v["on"], float) < -0.05))
        rows.append(r)
T = pd.DataFrame(rows); T.to_csv(os.path.join(IN, "pairs_summary.csv"), index=False)
S = {}
for src in SRC:
    U = T[T.source == src]; S[src] = {}
    for st in ST:
        d = {}
        for k, f in (("on", "f_on"), ("A", "f_A"), ("r", "f_r1200")):
            V = U[np.isfinite(U[f]) & np.isfinite(U[f"{st}_{k}"])]
            if len(V) >= 3:
                d[k] = dict(n=int(len(V)), rho=float(spearmanr(V[f], V[f"{st}_{k}"])[0]), sign=int((np.sign(V[f]) == np.sign(V[f"{st}_{k}"])).sum()),
                            rms=float(np.sqrt(np.mean((V[f] - V[f"{st}_{k}"]) ** 2))))
        S[src][st] = d
drain = {s: J[s]["states"]["post_D"]["inj2p4"]["drain_frac_1200"] for s in SEEDS}
res = dict(per_source=S, drain_frac_inj2p4_1200=drain, closure_length_m={s: J[s]["closure_length"] for s in SEEDS},
           key_pairs=T[((T.source == "inj2p4") & T.obs.isin(["prp1p2", "inj2p1", "prp3p2", "inj1p1", "inj1p5"])) | ((T.source == "prp1p2") & (T.obs == "inj2p4"))].round(3).to_dict("records"))
json.dump(res, open(os.path.join(IN, "summary_v1.json"), "x", encoding="utf-8"), indent=1, default=float)
pd.set_option("display.width", 250)
print(T[T.source == "inj2p4"][["obs", "f_on", "post_on", "post_D_on", "post_C_on", "post_DC_on", "post_on_nslower", "post_DC_on_nslower", "f_r1200", "post_r", "post_D_r", "post_C_r", "post_DC_r"]].round(2).to_string())
print(T[(T.source == "prp1p2") & (T.obs == "inj2p4")][["obs", "f_on", "post_on", "post_D_on", "post_C_on", "post_DC_on"]].round(2).to_string())
for src in SRC: print(src, {st: {k: (v["n"], round(v["rho"], 2), v["sign"], round(v["rms"], 2)) for k, v in S[src][st].items()} for st in ST})
print("drain frac", {k: round(v, 3) for k, v in drain.items()})
