"""gk9_summary_v2 (25 Dec 2026, for shift_prereg.md): gk9_summary_v1 with the run folder as argument and the output written next to it
(<folder>/gk9_summary.json); computation unchanged. usage: python3 gk9_summary_v2.py <out folder>
gk9_prereg.md part A summary (25 Dec 2026, descriptive): per network and pooled final-state changes for G, K9o and GK9o, with the S1
contrast s3 from scen_sig_v3. usage (from dfnhm/examples/field_analysis/windows): python3 gk9_summary_v1.py -> out/gk9_summary_v1.json"""
import os, sys, json, subprocess, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(EX, "out", "scen_gk9_v25")
OUTF = os.path.join(D, "gk9_summary.json"); assert not os.path.exists(OUTF); SIGF = os.path.join(D, "v16u8_signatures_v3.json")
if not os.path.exists(SIGF): subprocess.run([sys.executable, os.path.join(WD, "scen_sig_v3.py"), D, "v16u8"], cwd=EX)
SG = json.load(open(SIGF)) if os.path.exists(SIGF) else {}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; STATES = ["G", "K9o", "GK9o"]; rows, pp = [], []
for sd in SEEDS:
    r = json.load(open(os.path.join(D, "v16u8", f"r{sd}.json"))); p0 = r["states"]["pre"]
    for k in STATES:
        st = r["states"][k]; c = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]
        t = np.array([st[p]["logT"] - p0[p]["logT"] for p in c]); s = np.array([st[p]["logS"] - p0[p]["logS"] for p in c]); on = {}
        for p in FO:
            a, b = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
            if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on[p] = np.log10(a / b)
        s3 = SG.get(str(sd), {}).get(k, {}).get("s3")
        rows.append(dict(seed=sd, state=k, dT=float(np.median(t)), dS=float(np.median(s)), dD=float(np.median(t - s)), dDapp=float(np.median(list(on.values()))) if on else np.nan, s3=s3,
                         gains=r.get("gm", {}).get(k, {}).get("gains")))
        pp += [dict(seed=sd, state=k, src=p.split(">")[0], kind="theis", dT=st[p]["logT"] - p0[p]["logT"], dS=st[p]["logS"] - p0[p]["logS"]) for p in c]
        pp += [dict(seed=sd, state=k, src=p.split(">")[0], kind="onset", on=v) for p, v in on.items()]
T = pd.DataFrame(rows); PP = pd.DataFrame(pp)
def pooled(sub, col, seed, nb=2000):
    rng = np.random.default_rng(seed); seeds = sub.seed.unique(); est = float(np.median(sub[col])); m = []
    Gd = {sd: {u: g[col].values for u, g in sub[sub.seed == sd].groupby("src")} for sd in seeds}
    for _ in range(nb):
        parts = []
        for sd in rng.choice(seeds, len(seeds)):
            us = list(Gd[sd]); parts += [Gd[sd][us[j]] for j in rng.choice(len(us), len(us))]
        m.append(np.median(np.concatenate(parts)))
    return dict(median=est, ci=[float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))])
POOL = {}
for i, k in enumerate(STATES):
    th = PP[(PP.state == k) & (PP.kind == "theis")].copy(); th["dD"] = th.dT - th.dS; on = PP[(PP.state == k) & (PP.kind == "onset")]
    POOL[k] = dict(dT=pooled(th, "dT", 20261225 + i), dS=pooled(th, "dS", 20261225 + i), dD=pooled(th, "dD", 20261225 + i), dDapp=pooled(on, "on", 20261225 + i),
                   s3_median_networks=float(np.nanmedian([x for x in T.s3[T.state == k] if x is not None])) if any(x is not None for x in T.s3[T.state == k]) else None)
    print(k, {a: (round(b["median"], 3), [round(x, 3) for x in b["ci"]]) if isinstance(b, dict) else (round(b, 3) if b is not None else None) for a, b in POOL[k].items()})
print(T.drop(columns=["gains"]).round(3).to_string())
json.dump(dict(networks=T.to_dict("records"), pooled=POOL, field=dict(dT=0.18, dS=-0.18, dD=0.35, dDapp=0.19, s3=0.12)), open(OUTF, "x"), indent=1, default=float)
