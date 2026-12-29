"""strongconn_summary_v2 (29 Dec 2026; strongconn_prereg.md amended by strongconn_amend1.md): summary_v1 applied to out/strongconn_v2, with
the audit pass 2 mi4 floor: a dp/q change is not computed (no response) when the pre' value is below 1e-6 of the pair's onset threshold.
Original docstring: strongconn_summary_v1 (28 Dec 2026; PRE-REGISTERED: strongconn_prereg.md, tag strongconn-prereg-20261228): applies the registered
calibration and decision rules to out/strongconn_v1.
Calibration: per network, the level (c60..c400) whose mean dlog(dp/q at 1200 s) at INJ1-1 and INJ1-2 (INJ2-4 source, vs pre') is closest to
+1.15; if no level reaches +1.15 the calibration is "under-calibrated" for that network (the registered fallback, 400 um, is then also shown).
Primary: INJ2-4 -> PRP1-2 onset change dlog(ton_pre / ton_state), median over networks; supported if median <= -0.24 and >= 5/9 networks
<= -0.10; partly if -0.24 < median <= -0.10; not supported otherwise. Secondary as registered (items 1-6).
usage (from dfnhm/examples/field_analysis/windows): python3 strongconn_summary_v1.py"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); IN = os.path.join(EX, "out", "strongconn_v2")
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; LV = ["c60", "c100", "c150", "c250", "c400"]
J = {s: json.load(open(os.path.join(IN, f"s{s}.json"), encoding="utf-8")) for s in SEEDS}
ON = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")).set_index(["source", "obs"])
AM = pd.read_csv(os.path.join(EX, "out", "onset_robust_v1", "inj2p4_amplitudes.csv")).pivot(index="obs", columns="test", values="dp_1200")
def lg(a, b): return float(np.log10(a / b)) if (np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0) else np.nan
def ch(s, st, src, o, k):
    p, q = J[s]["states"]["pre"][src][o], J[s]["states"][st][src][o]
    if k == "on": return lg(p["ton"], q["ton"])
    th = ON.theta.get((src, o), np.nan)
    if np.isfinite(th) and p[k] < 1e-6 * th: return np.nan   # mi4 floor
    return lg(q[k], p[k])
cal, rows = {}, []
for s in SEEDS:
    m = {st: np.nanmean([ch(s, st, "inj2p4", o, "r1200") for o in ("inj1p1", "inj1p2")]) for st in ["post"] + LV}
    best = min(LV, key=lambda st: abs(m[st] - 1.15)); cal[s] = dict(level=best, mean_rise=m, reached=bool(max(m[st] for st in LV) >= 1.15))
    for st in ["post"] + LV + ["cal"]:
        stt = best if st == "cal" else st
        rows.append(dict(seed=s, state=st, level=stt, prp_on=ch(s, stt, "inj2p4", "prp1p2", "on"), prp_r=ch(s, stt, "inj2p4", "prp1p2", "r1200"),
                         inj21_r=ch(s, stt, "inj2p4", "inj2p1", "r1200"), rev_on=ch(s, stt, "prp1p2", "inj2p4", "on"),
                         inj15_r=ch(s, stt, "inj2p4", "inj1p5", "r1200"), inj15_on=ch(s, stt, "inj2p4", "inj1p5", "on"), rise=m[stt]))
T = pd.DataFrame(rows); T.to_csv(os.path.join(IN, "per_network.csv"), index=False)
def agg(st):
    V = T[T.state == st]; x = V.prp_on.values; ok = np.isfinite(x)
    return dict(n=int(ok.sum()), prp_on_median=float(np.median(x[ok])), n_le_m010=int((x[ok] <= -0.10).sum()),
                **{f"{k}_median": float(np.nanmedian(V[k])) for k in ("prp_r", "inj21_r", "rev_on", "inj15_r", "inj15_on", "rise")})
A = {st: agg(st) for st in ["post"] + LV + ["cal"]}; pc = A["cal"]
verdict = "SUPPORTED" if (pc["prp_on_median"] <= -0.24 and pc["n_le_m010"] >= 5) else "PARTLY" if pc["prp_on_median"] <= -0.10 else "NOT SUPPORTED"
under = [s for s in SEEDS if not cal[s]["reached"]]
# secondary 2 and 4: agreement over pairs, calibrated level vs GK9o
def agree(src, st_of, k, f):
    out = []
    for o in [o for o in J[27]["states"]["pre"][src] if isinstance(J[27]["states"]["pre"][src][o], dict)]:
        fv = f(src, o)
        if not np.isfinite(fv): continue
        mv = np.nanmedian([ch(s, st_of(s), src, o, k) for s in SEEDS]); out.append((fv, mv))
    out = np.array(out); out = out[np.isfinite(out).all(1)]
    return dict(n=len(out), rho=float(spearmanr(out[:, 0], out[:, 1])[0]), sign=int((np.sign(out[:, 0]) == np.sign(out[:, 1])).sum()), rms=float(np.sqrt(np.mean((out[:, 0] - out[:, 1]) ** 2)))) if len(out) >= 3 else None
f_on = lambda src, o: ON.dlog_ton.get((src, o), np.nan)
f_r = lambda src, o: lg(AM.loc[o, "inj2p4_b"], AM.loc[o, "pre"]) if (src == "inj2p4" and o in AM.index) else np.nan
SEC = {}
for lab, stof in (("post", lambda s: "post"), ("cal", lambda s: cal[s]["level"]), ("c400", lambda s: "c400")):
    SEC[lab] = dict(inj2p4_on=agree("inj2p4", stof, "on", f_on), inj2p4_r1200=agree("inj2p4", stof, "r1200", f_r),
                    inj1p4_on=agree("inj1p4", stof, "on", f_on), inj1p1_on=agree("inj1p1", stof, "on", f_on), prp1p2_on=agree("prp1p2", stof, "on", f_on))
plaus = {s: dict(channel_length_m=J[s]["channel_length"], channel_segments=J[s]["channel_segments"], b_GK9o2m_um_field=J[s]["channel_b_GK9o_um_field_equivalent"],
                 share_c400=J[s]["states"]["c400"]["inj2p4"]["channel_share_1200"]) for s in SEEDS}
res = dict(prereg="strongconn_prereg.md (tag strongconn-prereg-20261228) + strongconn_amend1.md", verdict=verdict, calibration=cal, under_calibrated=under,
           primary=pc, by_level=A, secondary=SEC, plausibility=plaus,
           field=dict(prp_on=-0.47, prp_r1200=-0.33, inj21_r1200=-0.41, rev_on=0.18, inj15_r1200=0.41, inj15_on=0.66))
json.dump(res, open(os.path.join(IN, "summary_v2.json"), "x", encoding="utf-8"), indent=1, default=float)
print("VERDICT", verdict, "| under-calibrated:", under); print({s: cal[s]["level"] for s in SEEDS})
print(pd.DataFrame(A).T.round(2).to_string())
for k, v in SEC.items(): print(k, {a: (b["n"], round(b["rho"], 2), b["sign"], round(b["rms"], 2)) if b else None for a, b in v.items()})
