"""explore_steps_c1_v1 (2 Jan 2027, DESCRIPTIVE, not a registered reading; stage 1b recomputes the registered readings): what the v16u10
step-by-step states (C1, 9 networks) say about where the connectivity signature comes from, and how that compares with v16u9 (C0, 4 networks).
Per network and step: cumulative change from pre of the cross-hole medians (dT, dS, dD = dT - dS, onset dDapp; the definitions of
robust_cal_summary_v1.readings / gk9c_summary_v3), the step increment, the local gain applied, and the bridge the step added (target, length).
Inputs (frozen): out/scen_gk9_v30_seq/s+3.5_H20_L1 (C1), out/scen_gk9_v29_seq (C0); out/onset/pairs.csv; out/fieldlike_v2_c1.
Output: out/explore_steps_c1_v1/steps.csv, summary.json (new folder).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B explore_steps_c1_v1.py"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path.insert(0, str(ROOT))
from paths import OUT
from scipy.stats import spearmanr
D = OUT / "explore_steps_c1_v1"; D.mkdir(exist_ok=False)
O = pd.read_csv(OUT / "onset" / "pairs.csv"); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; FIELD = dict(dT=0.18, dS=-0.18, dD=0.35, dDapp=0.19)
SETS = [("C1", OUT / "scen_gk9_v30_seq" / "s+3.5_H20_L1" / "v16u8", [27, 59, 87, 194, 199, 202, 218, 231, 247]),
        ("C0", OUT / "scen_gk9_v29_seq" / "v16u8", [27, 199, 218, 247])]
FL1 = {int(k): v["field_like"] for k, v in json.loads((OUT / "fieldlike_v2_c1" / "fieldlike.json").read_text(encoding="utf-8"))["per_network"].items()}


def read(p0, st):
    c = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]
    t = np.array([st[p]["logT"] - p0[p]["logT"] for p in c]); s = np.array([st[p]["logS"] - p0[p]["logS"] for p in c]); on = []
    for p in FO:
        a, b = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
        if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on.append(np.log10(max(a, 20) / max(b, 20)))
    return dict(dT=float(np.median(t)), dS=float(np.median(s)), dD=float(np.median(t - s)), dDapp=float(np.median(on)) if on else np.nan)


rows = []
for cal, P, seeds in SETS:
    for sd in seeds:
        r = json.loads((P / f"r{sd}.json").read_text(encoding="utf-8")); p0 = r["states"]["pre"]; prev = dict(dT=0.0, dS=0.0, dD=0.0, dDapp=0.0)
        for h in ORDER:
            k = f"after_{h}"; x = read(p0, r["states"][k]); stp = r["seq"]["steps"][k]; k9 = r["k9"].get(h, {})
            rows.append(dict(cal=cal, seed=sd, step=h, **{f"cum_{q}": v for q, v in x.items()}, **{f"inc_{q}": x[q] - prev[q] for q in x},
                             local_gain=float(stp["gains"][h]), new_bridge_m=float(stp["new_bridge_length"]), bridge_target=k9.get("target"),
                             fieldlike_c1=FL1.get(sd)))
            prev = x
T = pd.DataFrame(rows); T.to_csv(D / "steps.csv", index=False)
C1 = T[T.cal == "C1"]
out = {}
# 1. which step moves each quantity most, per network (C1)
out["largest_step_C1"] = {q: {int(sd): g.loc[g[f"inc_{q}"].abs().idxmax(), "step"] for sd, g in C1.groupby("seed")} for q in ("dT", "dS", "dDapp")}
# 2. increments by step, median over the 9 networks (C1), with the number of networks where that step added a bridge
out["median_increment_by_step_C1"] = {h: dict(dT=float(g.inc_dT.median()), dS=float(g.inc_dS.median()), dDapp=float(np.nanmedian(g.inc_dDapp)),
                                              n_bridge=int((g.new_bridge_m > 0).sum()), median_bridge_m=float(g.new_bridge_m.median())) for h, g in C1.groupby("step")}
# 3. do bridge steps carry the storage and onset change? steps with vs without a new bridge (C1, all network-steps)
br = C1.new_bridge_m > 0
out["bridge_vs_nobridge_C1"] = {q: dict(with_bridge_median=float(np.nanmedian(C1[br][f"inc_{q}"])), without_bridge_median=float(np.nanmedian(C1[~br][f"inc_{q}"])),
                                        n_with=int(br.sum()), n_without=int((~br).sum())) for q in ("dT", "dS", "dD", "dDapp")}
rho = {q: spearmanr(C1.new_bridge_m, C1[f"inc_{q}"], nan_policy="omit") for q in ("dS", "dDapp", "dT")}
out["spearman_newbridge_vs_increment_C1"] = {q: dict(rho=float(v.statistic), p=float(v.pvalue), n=int(C1[f"inc_{q}"].notna().sum())) for q, v in rho.items()}
rho = {q: spearmanr(C1.local_gain, C1[f"inc_{q}"], nan_policy="omit") for q in ("dS", "dDapp", "dT")}
out["spearman_localgain_vs_increment_C1"] = {q: dict(rho=float(v.statistic), p=float(v.pvalue)) for q, v in rho.items()}
# 4. C0 vs C1, same 4 networks: same bridge targets per step? same final and step-by-step signature?
cmp = []
for sd in (27, 199, 218, 247):
    a = T[(T.cal == "C0") & (T.seed == sd)].set_index("step"); b = T[(T.cal == "C1") & (T.seed == sd)].set_index("step")
    cmp.append(dict(seed=sd, same_bridge_targets=[h for h in ORDER if a.loc[h, "bridge_target"] == b.loc[h, "bridge_target"]],
                    diff_bridge_targets={h: [a.loc[h, "bridge_target"], b.loc[h, "bridge_target"]] for h in ORDER if a.loc[h, "bridge_target"] != b.loc[h, "bridge_target"]},
                    final=dict(C0={q: round(a.loc["HS1", f"cum_{q}"], 3) for q in ("dT", "dS", "dDapp")}, C1={q: round(b.loc["HS1", f"cum_{q}"], 3) for q in ("dT", "dS", "dDapp")})))
out["C0_vs_C1_4networks"] = cmp
# 5. network 27 step by step (C1 and C0)
out["network27"] = {cal: T[(T.cal == cal) & (T.seed == 27)][["step", "cum_dT", "cum_dS", "cum_dDapp", "local_gain", "new_bridge_m", "bridge_target"]].round(3).to_dict("records") for cal in ("C1", "C0")}
json.dump(out, open(D / "summary.json", "x", encoding="utf-8"), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
