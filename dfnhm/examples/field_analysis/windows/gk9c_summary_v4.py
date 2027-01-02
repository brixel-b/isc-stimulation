"""gk9c_summary_v4 (2 Jan 2027; v16u10_prereg.md stage 1b item 1, amendment 2) = gk9c_summary_v3 with: the states folder, calibration and output
folder as arguments (rebuild_io_v2, provenance recorded); signatures written inside the output folder; and a DESCRIPTIVE addition, the
pair-class split (A = pair contains a stimulated interval, B = contains inj2p2, C = neither; pairclass_prereg.md) of the pooled changes.
Registered readings unchanged. Check: on the C0 states it must reproduce out/gk9c_summary_v3.json (check_gk9c_v4.py).
usage (from dfnhm/examples/field_analysis/windows):
  python3 -I -B gk9c_summary_v4.py --cal-file <choice.json> --states <states folder> --out <new folder>   -> <out>/summary.json
--- gk9c_summary_v3 docstring follows ---
gk9c_summary_v3 (30 Dec 2026; v16u9_prereg.md part 4c, commit 355118f4): gk9c_summary_v1 on out/scen_gk9_v29_link (v16u9); only the input
folder, the output name and the signature file location (out/gk9c_summary_v3_signatures.json, outside the frozen run folder) changed.
gk9c_summary_v2 (29 Dec 2026, wsens_prereg.md): gk9c_summary_v1 on out/scen_gk9_v29d (drained edge); only the input folder and output name changed.
gk9c_summary_v1 (29 Dec 2026, gk9c_prereg.md): gk9_summary_v2 on out/scen_gk9_v28 (states G2, K9o2, GK9o2m (primary), GK9o2), with the
field onset clamp (both onsets <= 20 s dropped, one <= 20 s set to 20 s; audit mi2) and the registered readings: per outcome (dT, dD, dDapp)
CONSISTENT if the field value lies inside the 10-90 % range of the 9 network values, else TOO SMALL / TOO LARGE; local-gain contribution =
GK9o2m - K9o2 paired over networks, "added" if the median paired difference exceeds 0.03 log and >= 8 of 9 networks share its sign.
gk9_summary_v2 (28 Dec 2026, gk9b_prereg.md): gk9_summary_v1 on out/scen_gk9_v26 (new interval gains). gk9_prereg.md part A summary (descriptive): per network and pooled final-state changes for G, K9o and GK9o, with the S1
contrast s3 from scen_sig_v3. usage (from dfnhm/examples/field_analysis/windows): python3 gk9_summary_v1.py -> out/gk9_summary_v2.json"""
import os, sys, json, subprocess, numpy as np, pandas as pd
import argparse
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path.insert(0, WD)
import rebuild_io_v2 as RIO
_A = argparse.ArgumentParser(); RIO.add_args(_A, need_fieldlike=False); _a = _A.parse_args(); CTX = RIO.Context(_a)
D = str(CTX.states); OUTF = os.path.join(str(CTX.out), "summary.json"); assert not os.path.exists(OUTF); SIGF = os.path.join(str(CTX.out), "signatures.json")
subprocess.run([sys.executable, "-I", "-B", os.path.join(WD, "scen_sig_v3.py"), D, "v16u8", SIGF], cwd=EX, check=True)
SG = json.load(open(SIGF)) if os.path.exists(SIGF) else {}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; STATES = ["G2", "K9o2", "GK9o2m", "GK9o2"]; rows, pp = [], []
for sd in SEEDS:
    r = json.load(open(os.path.join(D, "v16u8", f"r{sd}.json"))); p0 = r["states"]["pre"]
    for k in STATES:
        st = r["states"][k]; c = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]
        t = np.array([st[p]["logT"] - p0[p]["logT"] for p in c]); s = np.array([st[p]["logS"] - p0[p]["logS"] for p in c]); on = {}
        for p in FO:
            a, b = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
            if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on[p] = np.log10(max(a, 20) / max(b, 20))
        s3 = SG.get(str(sd), {}).get(k, {}).get("s3")
        rows.append(dict(seed=sd, state=k, dT=float(np.median(t)), dS=float(np.median(s)), dD=float(np.median(t - s)), dDapp=float(np.median(list(on.values()))) if on else np.nan, s3=s3,
                         gains=r.get("gm", {}).get(k, {}).get("gains")))
        pp += [dict(seed=sd, state=k, src=p.split(">")[0], obs=p.split(">")[1], kind="theis", dT=st[p]["logT"] - p0[p]["logT"], dS=st[p]["logS"] - p0[p]["logS"]) for p in c]
        pp += [dict(seed=sd, state=k, src=p.split(">")[0], obs=p.split(">")[1], kind="onset", on=v) for p, v in on.items()]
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
FIELD = dict(dT=0.18, dS=-0.18, dD=0.35, dDapp=0.19, s3=0.12); READ = {}
for k in STATES:
    V = T[T.state == k]; READ[k] = {}
    for o in ("dT", "dD", "dDapp"):
        x = V[o].values.astype(float); x = x[np.isfinite(x)]; lo, hi = (float(np.percentile(x, 10)), float(np.percentile(x, 90))) if len(x) else (np.nan, np.nan)
        READ[k][o] = dict(p10=lo, p90=hi, field=FIELD[o], reading="CONSISTENT" if lo <= FIELD[o] <= hi else ("TOO SMALL" if FIELD[o] > hi else "TOO LARGE"))
LOCAL = {}
for o in ("dT", "dS", "dD", "dDapp"):
    a = T[T.state == "GK9o2m"].set_index("seed")[o]; b = T[T.state == "K9o2"].set_index("seed")[o]; d = (a - b).dropna()
    med = float(np.median(d)); same = int((np.sign(d) == np.sign(med)).sum()) if med != 0 else 0
    LOCAL[o] = dict(median_paired_diff=med, n=int(len(d)), n_same_sign=same, added=bool(abs(med) > 0.03 and same >= 8), per_network={int(s): float(v) for s, v in d.items()})
print(json.dumps(READ, indent=1)); print(json.dumps({o: {k: v for k, v in d.items() if k != "per_network"} for o, d in LOCAL.items()}, indent=1))
# DESCRIPTIVE addition (amendment 2): pair-class split, median over networks of the per-network class medians
STIM = {"inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"}
PP["cls"] = ["A" if (a in STIM or b in STIM) else ("B" if (a == "inj2p2" or b == "inj2p2") else "C") for a, b in zip(PP.src, PP.obs)]
CLASS = {}
for k in STATES:
    CLASS[k] = {}
    for c in ("A", "B", "C"):
        th = PP[(PP.state == k) & (PP.kind == "theis") & (PP.cls == c)].copy(); th["dD"] = th.dT - th.dS; on = PP[(PP.state == k) & (PP.kind == "onset") & (PP.cls == c)]
        f = lambda X, col: float(X.groupby("seed")[col].median().median()) if len(X) else None
        CLASS[k][c] = dict(n_theis=int(len(th)), n_onset=int(len(on)), dT=f(th, "dT"), dS=f(th, "dS"), dD=f(th, "dD"), dDapp=f(on, "on"))
print(json.dumps(CLASS, indent=1))
json.dump(dict(networks=T.to_dict("records"), pooled=POOL, field=FIELD, readings=READ, local_gain_contribution=LOCAL, pair_class_descriptive=CLASS,
               provenance=CTX.record(extra_inputs=[os.path.join(D, "v16u8", f"r{sd}.json") for sd in SEEDS] + [SIGF])), open(OUTF, "x", encoding="utf-8"), indent=1, default=float)
