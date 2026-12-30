"""sens199218_v3 (31 Dec 2026) = sens199218_v2 with one implementation fix: summary.json keys of the final-state table written as strings
(v2 stopped at json.dump: tuple keys); no rule or computation changed.
v2: sens199218_v2 (rules sens199218_prereg.md + sens199218_amend1.md) = v1 with part 3 over the networks present in connectivity_seq_v2.
v1: sens199218_v1: main v16u9 results on networks 199
and 218 only (SUB) against all four field-like networks (ALL). Computation of part 1 copied from fig_seq_v16u9_dates_v1 (same pair
sets, bootstrap and seeds). usage: python3 -I -B sens199218_v1.py -> out/sens199218_v1/"""
import os, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "sens199218_v3")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
ALL, SUB = [27, 199, 218, 247], [199, 218]; SQD = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8")
RS = {sd: json.load(open(os.path.join(SQD, f"r{sd}.json"), encoding="utf-8")) for sd in ALL}
def boot2(vals, srcs, nets, n=2000, seed=0):
    vals, srcs, nets = np.asarray(vals, float), np.asarray(srcs), np.asarray(nets); rng = np.random.default_rng([20261230, seed]); un = np.unique(nets)
    idx = {u: {s_: np.where((nets == u) & (srcs == s_))[0] for s_ in np.unique(srcs[nets == u])} for u in un}; m = []
    for _ in range(n):
        ii = []
        for u in rng.choice(un, len(un)):
            ss = list(idx[u]); ii += [idx[u][s_] for s_ in rng.choice(ss, len(ss))]
        m.append(np.median(vals[np.concatenate(ii)]))
    return np.percentile(m, [2.5, 97.5])
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = {f"{a}>{b}": d for a, b, d in zip(O.source, O.obs, O.dlog_ton)}
def per_net(sd, k):
    pre = RS[sd]["states"]["pre"]; st = RS[sd]["states"][k]; c = [p for p in pre if "logT" in pre[p] and "logT" in st.get(p, {})]
    t = np.array([st[p]["logT"] - pre[p]["logT"] for p in c]); s_ = np.array([st[p]["logS"] - pre[p]["logS"] for p in c]); po, on = [], []
    for p in FO:
        a, b = pre.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
        if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): po.append(p); on.append(np.log10(a / b))
    return dict(t=t, s=s_, d=t - s_, src=[p.split(">")[0] for p in c], on=np.array(on), osrc=[p.split(">")[0] for p in po])
ORD6 = RS[27]["seq"]["order"]; KS = [f"after_{h}" for h in ORD6]; Q4 = ("t", "s", "d", "on"); NAMES = dict(t="dlogT", s="dlogS", d="dlogD", on="dlogDapp_onset")
rows = []
for setname, NETS in (("ALL", ALL), ("SUB", SUB)):
    for i, k in enumerate(KS):
        pn = {sd: per_net(sd, k) for sd in NETS}; allv = {q: np.concatenate([pn[sd][q] for sd in NETS]) for q in Q4}
        src = np.concatenate([pn[sd]["src"] for sd in NETS]); net = np.concatenate([[sd] * len(pn[sd]["t"]) for sd in NETS])
        osrc = np.concatenate([pn[sd]["osrc"] for sd in NETS]); onet = np.concatenate([[sd] * len(pn[sd]["on"]) for sd in NETS])
        for j, q in enumerate(Q4):
            ci = boot2(allv[q], osrc if q == "on" else src, onet if q == "on" else net, seed=10 * i + j)
            rows.append(dict(set=setname, step=k, quantity=NAMES[q], median=float(np.median(allv[q])), lo=float(ci[0]), hi=float(ci[1]), n=int(len(allv[q]))))
D = pd.DataFrame(rows); D.to_csv(os.path.join(OUT, "dates.csv"), index=False, encoding="utf-8")
inc = []
for (setname, q), g in D.groupby(["set", "quantity"]):
    g = g.set_index("step").loc[KS]; prev = 0.0
    for k, m in zip(KS, g["median"]): inc.append(dict(set=setname, quantity=q, step=k, increment=float(m - prev))); prev = m
I = pd.DataFrame(inc); I.to_csv(os.path.join(OUT, "increments.csv"), index=False, encoding="utf-8")
top = {f"{s}_{q}": I[(I.set == s) & (I.quantity == q)].sort_values("increment", ascending=False).step.iloc[0] for s in ("ALL", "SUB") for q in ("dlogT", "dlogDapp_onset")}
CS = json.load(open(os.path.join(EX, "out", "connectivity_seq_v2.json"), encoding="utf-8")); crow = []
ALL3 = [sd for sd in ALL if str(sd) in CS["model"]]
for sd in ALL3:
    for r in CS["model"][str(sd)]: crow.append(dict(network=sd, state=r["state"], n_resp=r["n_resp"], median_logT=r.get("median_logT"), median_log_ton=r.get("median_log_ton")))
CN = pd.DataFrame(crow); CN.to_csv(os.path.join(OUT, "connectivity.csv"), index=False, encoding="utf-8")
cn_sum = {s: CN[CN.network.isin(N)].groupby("state").n_resp.agg(["min", "max", "mean"]).round(1).to_dict(orient="index") for s, N in (("ALL", ALL3), ("SUB", SUB))}
CP = pd.read_csv(os.path.join(EX, "out", "critpath_prepost_v1", "pairs.csv")); fr = []
for s, N in (("ALL", ALL), ("SUB", SUB)):
    g = CP[CP.seed.isin(N) & CP.fate.notna()]; vc = g.fate.value_counts(normalize=True)
    for f in ("UNCHANGED", "BY-PASSED", "OPENED", "CONNECTED AFTER"): fr.append(dict(set=s, fate=f, share=float(vc.get(f, 0.0)), n=int(len(g))))
F = pd.DataFrame(fr); F.to_csv(os.path.join(OUT, "fates.csv"), index=False, encoding="utf-8")
fin = D[D.step == KS[-1]].pivot(index="quantity", columns="set", values=["median", "lo", "hi"])
out_ci = {q: bool(not (fin.loc[q, ("lo", "ALL")] <= fin.loc[q, ("median", "SUB")] <= fin.loc[q, ("hi", "ALL")])) for q in fin.index}
top_diff = {q: top[f"ALL_{q}"] != top[f"SUB_{q}"] for q in ("dlogT", "dlogDapp_onset")}
fp = F.pivot(index="fate", columns="set", values="share"); fate_diff = {f: float(abs(fp.loc[f, "SUB"] - fp.loc[f, "ALL"])) for f in fp.index}
changes = any(out_ci.values()) or any(top_diff.values()) or any(v > 0.10 for v in fate_diff.values())
S = dict(kind="DESCRIPTIVE", rules="sens199218_prereg.md + sens199218_amend1.md", final={f'{a}|{b}': {q: float(v) for q, v in col.items()} for (a, b), col in fin.round(4).to_dict().items()}, sub_final_outside_all_ci=out_ci, largest_increment=top, largest_increment_differs=top_diff,
         fate_share_abs_diff=fate_diff, connectivity=cn_sum, connectivity_networks_all=ALL3, field_connectivity=dict(pre=57, post=76), conclusion="changes" if changes else "no change")
json.dump(S, open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=str)
print(fin.round(3).to_string()); print(I.pivot_table(index=["quantity", "step"], columns="set", values="increment").round(3).to_string()); print(F.pivot(index="fate", columns="set", values="share").round(3).to_string())
print(json.dumps({k: S[k] for k in ("sub_final_outside_all_ci", "largest_increment", "largest_increment_differs", "fate_share_abs_diff", "connectivity", "conclusion")}, indent=1, default=str))
