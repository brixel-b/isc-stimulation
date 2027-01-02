"""seq_steps_summary_v2 (2 Jan 2027, DESCRIPTIVE; Bernard 12:58: at C1 pool all 9 networks): the step-by-step summary of
fig_seq_v16u9_dates_v1 (lines 21-65 of that script, unchanged) as a script of its own, with step states, networks and output as arguments,
no figure, and no field-like assertion (the pooled set is the argument). At C0 with 27,199,218,247 it must reproduce
out/seq_v16u9_dates_v1.json exactly (check_seq_steps_summary_v2.py).
usage: python3 -I -B seq_steps_summary_v2.py --states scen_gk9_v30_seq/s+3.5_H20_L1 --seeds 27,59,87,194,199,202,218,231,247 --out seq_steps_summary_v2_c1.json"""
import os, sys, json, argparse, numpy as np, pandas as pd, datetime as dt
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
_A = argparse.ArgumentParser(); [_A.add_argument(x, required=True) for x in ("--states", "--seeds", "--out")]; _a = _A.parse_args()
_rp = lambda p: p if os.path.isabs(p) else os.path.join(EX, "out", p); OUTJ = _rp(_a.out); assert not os.path.exists(OUTJ), OUTJ
NETS = [int(v) for v in _a.seeds.split(",")]
SQD = os.path.join(_rp(_a.states), "v16u8"); RS = {sd: json.load(open(os.path.join(SQD, f"r{sd}.json"), encoding="utf-8")) for sd in NETS}
for sd in NETS: assert RS[sd]["qc"]["final_equals_GK9o2m"]
def boot(v, n=2000, seed=0, src=None):
    v = np.asarray(v, float); rng = np.random.default_rng([20261225, seed]); src = np.asarray(src); us = np.unique(src); idx = {u: np.where(src == u)[0] for u in us}; m = []
    for _ in range(n):
        pick = rng.choice(us, len(us)); ii = np.concatenate([idx[u] for u in pick]); m.append(np.median(v[ii]))
    return np.percentile(m, [2.5, 97.5])
def boot2(vals, srcs, nets, n=2000, seed=0):   # two-stage: networks, then sources within each picked network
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
P = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")); ok = P.theis_pre_ok.astype(bool) & P.theis_post_ok.astype(bool) & P.logT_pre.notna() & P.logT_post.notna()
ft, fs = (P.logT_post - P.logT_pre)[ok].values, (P.logS_post - P.logS_pre)[ok].values; FV = (np.median(ft), np.median(fs), np.median(ft - fs))
fsr = P.source[ok].values; FCI = [tuple(boot(ft, seed=901, src=fsr)), tuple(boot(fs, seed=902, src=fsr)), tuple(boot(ft - fs, seed=903, src=fsr))]
FO_v = np.array(list(FO.values())); FV = FV + (float(np.median(FO_v)),); FCI.append(tuple(boot(FO_v, seed=904, src=[p.split(">")[0] for p in FO])))
D = lambda m, d, h=0: dt.datetime(2017, m, d, h)
STIM = [("HS2", D(2, 8, 18)), ("HS4", D(2, 9, 18)), ("HS5", D(2, 10, 18)), ("HS3", D(2, 13, 18)), ("HS8", D(2, 14, 18)), ("HS1", D(2, 15, 18))]
TPRE, TPOST = D(1, 15, 12), D(3, 11, 12)
ORD6 = [h for h, _ in STIM]; assert all(RS[sd]["seq"]["order"] == ORD6 for sd in NETS)
KS = [f"after_{h}" for h in ORD6]; VAL = {"pre": ((0.0, 0.0, 0.0, 0.0), [(0.0, 0.0)] * 4)}; PNM = {i: [] for i in range(6)}; SUMM = {}
for i, k in enumerate(KS):
    pn = {sd: per_net(sd, k) for sd in NETS}
    v27 = pn[27] if 27 in pn else None
    if v27 is not None: VAL[f"n27_{i}"] = ((np.median(v27["t"]), np.median(v27["s"]), np.median(v27["d"]), float(np.median(v27["on"])) if len(v27["on"]) else 0.0), [(0.0, 0.0)] * 4)
    for sd in NETS: PNM[i].append((np.median(pn[sd]["t"]), np.median(pn[sd]["s"]), np.median(pn[sd]["d"]), np.median(pn[sd]["on"]) if len(pn[sd]["on"]) else np.nan))
    allv = {q: np.concatenate([pn[sd][q] for sd in NETS]) for q in ("t", "s", "d", "on")}
    src = np.concatenate([pn[sd]["src"] for sd in NETS]); net = np.concatenate([[sd] * len(pn[sd]["t"]) for sd in NETS])
    osrc = np.concatenate([pn[sd]["osrc"] for sd in NETS]); onet = np.concatenate([[sd] * len(pn[sd]["on"]) for sd in NETS])
    med = tuple(float(np.median(allv[q])) for q in ("t", "s", "d", "on"))
    ci = [tuple(boot2(allv[q], src, net, seed=10 * i + j)) for j, q in enumerate(("t", "s", "d"))] + [tuple(boot2(allv["on"], osrc, onet, seed=10 * i + 3))]
    VAL[f"V9_{i}"] = (med, ci); SUMM[k] = dict(median=med, ci=ci, n_theis=int(len(allv["t"])), n_onset=int(len(allv["on"])), per_network=[list(map(float, x)) for x in PNM[i]])
SEQ = {"network 27": [f"n27_{i}" for i in range(6)], "V9": [f"V9_{i}" for i in range(6)]}
RNG = {i: (np.nanmin(np.array(PNM[i]), 0), np.nanmax(np.array(PNM[i]), 0)) for i in range(6)}
for k in KS: print(k, np.round(SUMM[k]["median"], 3), [tuple(np.round(c, 3)) for c in SUMM[k]["ci"]], SUMM[k]["n_theis"], SUMM[k]["n_onset"])
json.dump(dict(kind="DESCRIPTIVE", networks=NETS, steps=SUMM, field=dict(median=list(map(float, FV)), ci=[list(map(float, c)) for c in FCI]),
               states=SQD, cal=RS[NETS[0]]["cal"]), open(OUTJ, "x", encoding="utf-8"), indent=1)
