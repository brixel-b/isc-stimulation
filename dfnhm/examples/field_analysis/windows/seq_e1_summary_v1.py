"""Step-wise reconstruction on the E1 field-like networks: pooled medians per step (procedure in seq_e1_prereg.md, written before running).
Amendment before the summary ran (25 Dec): check failed for 194 and 231 (bridge sets differ from the server run); the pooled steps use the
local runs of all 8; a sensitivity with the 6 matching networks is added.
usage (from dfnhm/examples/field_analysis/windows): python3 seq_e1_summary_v1.py -> out/seq_e1_summary_v1.json"""
import os, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
D = os.path.join(EX, "out", "scen_seq_e1_v20", "v16u8"); E1 = os.path.join(EX, "out", "scen_e1_v24", "v16u8"); OUTF = os.path.join(EX, "out", "seq_e1_summary_v1.json"); assert not os.path.exists(OUTF)
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
SC = {int(l.split()[0]): l.split()[1].split(",") for l in open(os.path.join(WD, "seq_e1_scen.txt")) if l.strip()}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
R = {sd: json.load(open(os.path.join(D, f"r{sd}.json"))) for sd in SC}
# network 231: its local K9o bridge set differs from the server run (HS8 bridge added, floating-point tie in the widest path), so the state
# after HS3 ('K9o:HS4+HS3') was computed separately (out/scen_seq_e1_v20b, same code and settings); pre must agree
Rb = json.load(open(os.path.join(EX, "out", "scen_seq_e1_v20b", "v16u8", "r231.json")))
assert all(abs(Rb["states"]["pre"][p]["logT"] - R[231]["states"]["pre"][p]["logT"]) < 1e-9 for p in R[231]["states"]["pre"] if "logT" in R[231]["states"]["pre"][p])
R[231]["states"]["K9o:HS4+HS3"] = Rb["states"]["K9o:HS4+HS3"]
out = dict(check={}, steps=[])
rows = []
for sd, r in R.items():
    e = json.load(open(os.path.join(E1, f"r{sd}.json"))); k9a, k9b = r["seal"]["k9"], e["seal"]["k9"]
    same_br = {h: (k9a[h].get("target"), round(k9a[h].get("sealed_len", 0), 3)) for h in k9a} == {h: (k9b[h].get("target"), round(k9b[h].get("sealed_len", 0), 3)) for h in k9b}
    a, b = r["states"]["K9o"], e["states"]["K9o"]; com = [p for p in a if "logT" in a[p] and "logT" in b.get(p, {})]
    out["check"][sd] = dict(same_bridges=bool(same_br), n_pairs=len(com), max_abs_dlogT=float(max([abs(a[p]["logT"] - b[p]["logT"]) for p in com], default=0)))
    full = [h for h in ORDER if k9a.get(h, {}).get("target")]
    pre = r["states"]["pre"]
    for i, h in enumerate(ORDER):
        done = [x for x in full if ORDER.index(x) <= i]
        k = "pre" if not done else ("K9o" if len(done) == len(full) else "K9o:" + "+".join(done))
        st = r["states"][k] if k != "pre" else pre
        for p in pre:
            if "logT" in pre[p] and "logT" in st.get(p, {}): rows.append(dict(step=i, seed=sd, src=p.split(">")[0], kind="theis", dT=st[p]["logT"] - pre[p]["logT"], dS=st[p]["logS"] - pre[p]["logS"]))
        for p in FO:
            a_, b_ = pre.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
            if a_ and b_ and np.isfinite(a_) and np.isfinite(b_) and a_ > 0 and b_ > 0 and not (a_ <= 20 and b_ <= 20): rows.append(dict(step=i, seed=sd, src=p.split(">")[0], kind="onset", on=np.log10(a_ / b_)))
        out.setdefault("states_used", {}).setdefault(str(sd), []).append(k)
PP = pd.DataFrame(rows)
def pooled(sub, col, seed, nb=2000):
    rng = np.random.default_rng(seed); seeds = sub.seed.unique(); est = float(np.median(sub[col])); m = []
    G = {sd: {u: g[col].values for u, g in sub[sub.seed == sd].groupby("src")} for sd in seeds}
    for _ in range(nb):
        parts = []
        for sd in rng.choice(seeds, len(seeds)):
            us = list(G[sd]); parts += [G[sd][us[j]] for j in rng.choice(len(us), len(us))]
        m.append(np.median(np.concatenate(parts)))
    return dict(median=est, ci=[float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))], n_pairs=int(len(sub)))
for i in range(6):
    th = PP[(PP.step == i) & (PP.kind == "theis")].copy(); th["dD"] = th.dT - th.dS; on = PP[(PP.step == i) & (PP.kind == "onset")]
    s = dict(step=i, stim=ORDER[i], dT=pooled(th, "dT", 20261225 + i), dS=pooled(th, "dS", 20261225 + i), dD=pooled(th, "dD", 20261225 + i), dDapp=pooled(on, "on", 20261225 + i))
    out["steps"].append(s); print(ORDER[i], {k: (round(v["median"], 3), [round(x, 3) for x in v["ci"]]) for k, v in s.items() if isinstance(v, dict)})
print("check", out["check"]); # sensitivity: the 6 networks whose bridges reproduce E1
out["steps_6_matching"] = []
keep = [sd for sd, c in out["check"].items() if c["same_bridges"]]
for i in range(6):
    th = PP[(PP.step == i) & (PP.kind == "theis") & PP.seed.isin(keep)].copy(); th["dD"] = th.dT - th.dS; on = PP[(PP.step == i) & (PP.kind == "onset") & PP.seed.isin(keep)]
    out["steps_6_matching"].append(dict(step=i, stim=ORDER[i], seeds=keep, dT=pooled(th, "dT", 20261325 + i), dS=pooled(th, "dS", 20261325 + i), dD=pooled(th, "dD", 20261325 + i), dDapp=pooled(on, "on", 20261325 + i)))
print("6 matching, final:", {k: round(v["median"], 3) for k, v in out["steps_6_matching"][-1].items() if isinstance(v, dict)})
json.dump(out, open(OUTF, "x"), indent=1)
