"""onset_robust_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 11:44): do the slower (later) onsets from INJ2-4 hold up in the raw records?
Uses the onset rule of onset.py unchanged (rolling median 60 s, baseline t <= 10 s, rate-normalised, hold 60 s, theta = K sigma/Q) and varies it:
 A  sensitivity: K in {2, 3, 5, 10} x HOLD in {30, 60, 120} s, every pair of the onset analysis (all sources, for reference);
    a pair's class (earlier/later/unchanged, onset.py rule) is "robust" if it is the same in all 12 settings where both onsets exist.
 B  repeat test: INJ2-4 post test a (SW_CRI, 13 Mar 2017, 21 min) vs post test b (FS_CRI, 16 Mar, the one used); pre has only FS_CRI in the raw tree.
 C  leak: post b inventory note "leak (16.03 14:06-14:40) = 82 ml/min" (test start 13:55 -> t = 660-2700 s); re-pick post b with the
    threshold scaled by (666.67-82)/666.67 (rate-corrected) to bound the delay the leak can cause.
 D  reciprocity: pairs present in both directions (a->b and b->a); sign agreement of dlog_ton.
 E  source pressure: INJ2-4 source dp at 10, 100, 600, 1200 s and late-time monitor amplitudes, pre vs post a/b.
Inputs: raw tree FLD3_RAW (read with fld3.load), out/fld3_a1/pairs.csv, out/onset/pairs.csv. Output: out/onset_robust_v1/*.
usage (from dfnhm/examples): python3 field_analysis/onset/onset_robust_v1.py"""
import os, sys, json, itertools, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); os.chdir(EX); sys.path.insert(0, EX)
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1"); import fld3 as F3
OUT = os.path.join(EX, "out", "onset_robust_v1"); os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "result.json"))
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")); P = P[P.class_3.isin(["both", "gained"])].reset_index(drop=True)
ON = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"))
SMOOTH, BASE = 60, 10; CACHE = {}
def rec(camp, src, test, ob):
    k = (camp, src, test)
    if k not in CACHE: CACHE[k] = F3.load(camp, src, test)
    return CACHE[k].get(ob)
def rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def onset(t, x, Q, theta, tstar, hold):
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = rmed(x, SMOOTH)
    p = (s - np.median(s[t <= BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < hold: return np.nan
    c = np.convolve(above, np.ones(hold, int), "valid"); j = np.where(c == hold)[0]; return float(t[j[0]]) if len(j) else np.inf
def dlog(a, b): return np.log10(a / b) if (np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0) else np.nan
def cls(a, b):
    d = dlog(a, b)
    if not np.isfinite(d): return "n/a"
    return "earlier" if (d >= 0.1 and a - b >= 60) else "later" if (d <= -0.1 and b - a >= 60) else "unchanged"
# reproduce onset.py at K=3, HOLD=60 first
rows = []
for r in P.itertuples():
    sig = max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost); row = dict(source=r.source, obs=r.obs)
    tp, xp = rec("pre", r.source, r.source, r.obs); tq, xq = rec("post", r.source, r.post_test, r.obs)
    for K, H in itertools.product((2, 3, 5, 10), (30, 60, 120)):
        a, b = onset(tp, xp, r.Qpre, K * sig, r.tstar, H), onset(tq, xq, r.Qpost, K * sig, r.tstar, H)
        row[f"ton_pre_K{K}_H{H}"], row[f"ton_post_K{K}_H{H}"], row[f"d_K{K}_H{H}"], row[f"c_K{K}_H{H}"] = a, b, dlog(a, b), cls(a, b)
    rows.append(row)
A = pd.DataFrame(rows); M = A.merge(ON[["source", "obs", "ton_pre", "ton_post", "dlog_ton", "indiv"]], on=["source", "obs"])
chk = np.nanmax(np.abs(np.where(np.isfinite(M.ton_pre), M.ton_pre - M.ton_pre_K3_H60, 0))) + np.nanmax(np.abs(np.where(np.isfinite(M.ton_post), M.ton_post - M.ton_post_K3_H60, 0)))
assert chk == 0, f"does not reproduce onset.py ({chk})"
cc = [c for c in M.columns if c.startswith("c_K")]
def robust(r):
    v = [r[c] for c in cc if r[c] != "n/a"]; return (v[0] if len(set(v)) == 1 else "mixed") if v else "n/a"
M["n_settings"] = M[cc].apply(lambda r: int((r != "n/a").sum()), axis=1); M["robust_class"] = M.apply(robust, axis=1)
dd = [c for c in M.columns if c.startswith("d_K")]; M["d_min"] = M[dd].min(axis=1); M["d_max"] = M[dd].max(axis=1)
M["frac_later"] = M[cc].apply(lambda r: float(np.mean([x == "later" for x in r if x != "n/a"])) if (r != "n/a").any() else np.nan, axis=1)
M.to_csv(os.path.join(OUT, "sensitivity.csv"), index=False)
# B/C repeat test and leak (INJ2-4)
B = []
for r in P[P.source == "inj2p4"].itertuples():
    sig = max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost); th = 3 * sig
    tp, xp = rec("pre", "inj2p4", "inj2p4", r.obs); tb, xb = rec("post", "inj2p4", "inj2p4_b", r.obs); ra = rec("post", "inj2p4", "inj2p4_a", r.obs)
    a = onset(tp, xp, r.Qpre, th, r.tstar, 60); b = onset(tb, xb, r.Qpost, th, r.tstar, 60)
    ta, xa = ra if ra is not None else (None, None); a2 = onset(ta, xa, 666.67, th, ta.max(), 60) if ra is not None else np.nan
    b_leak = onset(tb, xb, r.Qpost, th * (666.67 - 82) / 666.67, r.tstar, 60)
    pre_a = onset(tp, xp, r.Qpre, th, ta.max(), 60) if ra is not None else np.nan
    B.append(dict(obs=r.obs, ton_pre=a, ton_post_b=b, ton_post_a=a2, ton_pre_cut_to_a=pre_a, ton_post_b_leakcorr=b_leak, dlog_b=dlog(a, b), dlog_a=dlog(pre_a, a2),
                  dlog_b_leakcorr=dlog(a, b_leak), class_b=cls(a, b), class_a=cls(pre_a, a2), a_minus_b_s=(a2 - b) if np.isfinite(a2) and np.isfinite(b) else np.nan))
B = pd.DataFrame(B); B.to_csv(os.path.join(OUT, "inj2p4_repeat_leak.csv"), index=False)
# D reciprocity
O = ON[np.isfinite(ON.dlog_ton)].set_index(["source", "obs"]); R = []
for (s, o), x in O.iterrows():
    if (o, s) in O.index and s < o: y = O.loc[(o, s)]; R.append(dict(a=s, b=o, d_ab=x.dlog_ton, d_ba=y.dlog_ton, c_ab=x.indiv, c_ba=y.indiv, same_sign=bool(np.sign(x.dlog_ton) == np.sign(y.dlog_ton))))
R = pd.DataFrame(R); R.to_csv(os.path.join(OUT, "reciprocity.csv"), index=False)
# E source and amplitudes
E = {}
for camp, test in (("pre", "inj2p4"), ("post", "inj2p4_a"), ("post", "inj2p4_b")):
    t, x = rec(camp, "inj2p4", test, "inj2p4"); E[test if camp == "post" else "pre"] = {str(a): float(np.median(x[(t > a - 5) & (t < a + 5)])) for a in (10, 100, 600, 1200)}
amp = []
for r in P[P.source == "inj2p4"].itertuples():
    for camp, test in (("pre", "inj2p4"), ("post", "inj2p4_a"), ("post", "inj2p4_b")):
        z = rec(camp, "inj2p4", test, r.obs)
        if z is None: continue
        t, x = z; s = rmed(np.nan_to_num(x, nan=np.nanmedian(x)), SMOOTH); s = s - np.median(s[t <= BASE])
        amp.append(dict(obs=r.obs, test=test if camp == "post" else "pre", dp_600=float(np.median(s[(t > 590) & (t < 610)])), dp_1200=float(np.median(s[(t > 1190) & (t < 1210)]))))
amp = pd.DataFrame(amp); amp.to_csv(os.path.join(OUT, "inj2p4_amplitudes.csv"), index=False)
S = M[M.source == "inj2p4"]
res = dict(reproduces_onset_py=True, settings=len(cc),
           all_pairs=dict(n=int(len(M)), robust=M.robust_class.value_counts().to_dict(), later_k3h60=int((M.indiv == "later").sum()),
                          later_robust=int((M.robust_class == "later").sum())),
           inj2p4=S[["obs", "dlog_ton", "indiv", "robust_class", "d_min", "d_max", "frac_later", "n_settings"]].round(3).to_dict("records"),
           later_pairs_all=M[M.indiv == "later"][["source", "obs", "dlog_ton", "robust_class", "d_min", "d_max", "frac_later"]].round(3).to_dict("records"),
           repeat_leak=B.round(3).to_dict("records"), reciprocity=dict(n=int(len(R)), same_sign=int(R.same_sign.sum()) if len(R) else 0, pairs=R.round(3).to_dict("records")),
           source_dp_kPa=E)
json.dump(res, open(os.path.join(OUT, "result.json"), "x", encoding="utf-8"), indent=1, default=float)
print(json.dumps({k: res[k] for k in ("all_pairs", "source_dp_kPa")}, indent=0)); print(S[["obs", "dlog_ton", "indiv", "robust_class", "d_min", "d_max", "frac_later"]].round(2).to_string())
print(B[["obs", "ton_pre", "ton_post_b", "ton_post_a", "ton_pre_cut_to_a", "dlog_b", "dlog_a", "dlog_b_leakcorr", "class_b", "class_a"]].round(2).to_string())
print(M[M.indiv == "later"][["source", "obs", "dlog_ton", "robust_class", "d_min", "d_max"]].round(2).to_string()); print(R.round(2).to_string())
print(amp.pivot(index="obs", columns="test", values="dp_1200").round(2).to_string())
