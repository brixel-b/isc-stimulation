"""Rules of perc8_2b_fl_prereg.md applied to out/perc8_fl_v1 and out/perc2b_fl_v1 -> out/perc8_2b_fl_summary_v1.json (25 Dec 2026)."""
import os, json, glob, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTF = os.path.join(EX, "out", "perc8_2b_fl_summary_v1.json"); assert not os.path.exists(OUTF)
TC = 2.0e4; FGRID = np.round(np.arange(0.20, 1.0001, 0.05), 2); FLOOR = -10.45
R, O = [], []
for f in sorted(glob.glob(os.path.join(EX, "out", "perc8_fl_v1", "r*.json"))): d = json.load(open(f)); R += d["rows"]; O += d["orows"]
R = pd.DataFrame(R).replace({None: np.nan}); O = pd.DataFrame(O).replace({None: np.nan}); seeds = np.array(sorted(R.seed.unique())); rng = np.random.default_rng(42)
R["same"] = R.bseg_pre == R.bseg_GK9o; R["reloc"] = (~R.same) & (R.bseg_pre >= 0) & (R.bseg_GK9o >= 0)
R["dT"] = R.T_GK9o - R.T_pre; R["dr"] = R.rb_GK9o - R.rb_pre
R["cat"] = np.select([R.same & (R.dT > 0.05), R.same & (R.dT < -0.05), R.same, ~R.same & (R.dr > 0.5), ~R.same & (R.dr < -0.5)], ["opened in place", "tightened in place", "unchanged", "moved outward", "moved inward"], "moved, similar distance")
def boot(df, f): v = [f(pd.concat([df[df.seed == s] for s in rng.choice(seeds, len(seeds), replace=True)])) for _ in range(2000)]; return np.nanpercentile(v, [2.5, 97.5]).tolist()
fc = lambda d: d[d.cls == "INJ"].reloc.mean() - d[d.cls == "OBS"].reloc.mean(); dc = float(fc(R)); cc = boot(R, fc)
RC = dict(f_INJ=float(R[R.cls == "INJ"].reloc.mean()), f_OBS=float(R[R.cls == "OBS"].reloc.mean()), f_RND_core=float(R[R.cls == "RND-core"].reloc.mean()), diff=dc, ci=cc,
          verdict="INJECTION > CONTROL" if dc > 0 and cc[0] > 0 else ("CONTROL > INJECTION" if dc < 0 and cc[1] < 0 else "NO DIFFERENCE FROM CONTROL"),
          categories={c: R[R.cls == c].cat.value_counts().to_dict() for c in ("INJ", "OBS", "RND-core")}, median_rb_INJ=[float(R[R.cls == "INJ"].rb_pre.median()), float(R[R.cls == "INJ"].rb_GK9o.median())])
I_ = R[(R.cls == "INJ") & R.tsep_src.notna()]
rho = lambda d, x, y: spearmanr(np.log10(d[x]), np.log10(d[y]), nan_policy="omit")[0]
v = lambda r_, nm: f"{nm} SIGNATURE" if r_ >= 0.5 else ("WEAK" if r_ >= 0.3 else "NONE")
SIG = {}
for lab_, df, y in (("S1", I_, "tsep_src"), ("S2", O, "tsep_obs")):
    for x, nm in (("rb_star", "rb"), ("tau_c", "tau")):
        r_ = float(rho(df, x, y)); SIG[f"{lab_}_{nm}"] = dict(rho=r_, ci=boot(df, lambda d: rho(d, x, y)), verdict=v(r_, "SINGLE-HOLE" if lab_ == "S1" else "CROSS-HOLE"))
    dd = boot(df, lambda d: rho(d, "tau_c", y) - rho(d, "rb_star", y))
    SIG[f"{lab_}_compare"] = dict(diff=SIG[f"{lab_}_tau"]["rho"] - SIG[f"{lab_}_rb"]["rho"], ci=dd, verdict="TIME OF FLIGHT BETTER" if dd[0] > 0 else ("DISTANCE BETTER" if dd[1] < 0 else "COMPARABLE"))
O15 = O[O.dist <= 15]; SIG["S2_rb_within15"] = float(rho(O15, "rb_star", "tsep_obs")) if len(O15) > 4 else None
SIG.update(first_step_src=float(np.mean(I_.tsep_src <= 1 + 1e-9)), first_step_obs=float(np.mean(O.tsep_obs <= 1 + 1e-9)), censored_src=float(np.mean(I_.tsep_src >= TC)), censored_obs=float(np.mean(O.tsep_obs >= TC)), n_INJ=len(I_), n_pairs=len(O))
# PERC2b
P = {int(os.path.basename(f)[1:-5]): json.load(open(f)) for f in sorted(glob.glob(os.path.join(EX, "out", "perc2b_fl_v1", "r*.json")))}
def fc_of(S):
    S = np.asarray(S)
    if S[-1] < 0.5: return np.nan, "nospan"
    if S[0] >= 0.5: return float(FGRID[0]), "censored"
    k = np.flatnonzero(S >= 0.5)[0]; return float(np.interp(0.5, [S[k - 1], S[k]], [FGRID[k - 1], FGRID[k]])), "ok"
G = {}
for j, d in enumerate(("LR", "TB", "either", "both")):
    G[d] = {}
    for W in ("40", "80", "160"):
        fcs = [fc_of(np.asarray(w)[:, j]) for s in P for w in P[s]["dil"][W]]; fv = np.array([x[0] for x in fcs]); fl = [x[1] for x in fcs]
        G[d][W] = dict(median_fc=float(np.nanmedian(fv)) if np.isfinite(fv).any() else None, median_p_emp=float(np.nanmedian(1 / fv)) if np.isfinite(fv).any() else None,
                       frac_nospan=float(np.mean([x == "nospan" for x in fl])), frac_censored=float(np.mean([x == "censored" for x in fl])), n=len(fl), S_at_f1=float(np.mean([np.asarray(w)[-1, j] for s in P for w in P[s]["dil"][W]])))
def verdict(g):
    if g["frac_nospan"] >= 0.5 or g["median_p_emp"] is None or not (g["median_p_emp"] >= 0.8): return "BELOW THRESHOLD"
    return "ABOVE THRESHOLD" if g["median_p_emp"] > 1.25 else "NEAR THRESHOLD"
Cc = {}
for post in ("G", "K9o", "GK9o"):
    Cc[post] = {}
    for d in ("LR", "TB"):
        t0 = np.array([P[s]["pre"][f"Tstar_{d}"] for s in P], float); t1 = np.array([P[s][post][f"Tstar_{d}"] for s in P], float); dT = t1 - t0; ok = np.isfinite(dT); nn = ok.sum()
        sealed = np.mean(np.nan_to_num(t0, nan=-99) <= FLOOR) >= 0.5
        vT = "SEALED-CONTROLLED" if sealed else ("RAISED" if (dT[ok] > 0.05).sum() >= 0.8 * nn else ("LOWERED" if (dT[ok] < -0.05).sum() >= 0.8 * nn else "UNCHANGED"))
        q0 = np.array([np.nan if P[s]["pre"][f"dQP21_{d}"] is None else P[s]["pre"][f"dQP21_{d}"] for s in P], float); q1 = np.array([np.nan if P[s][post][f"dQP21_{d}"] is None else P[s][post][f"dQP21_{d}"] for s in P], float)
        rq = q1 / q0 - 1; okq = np.isfinite(rq); nq = okq.sum()
        vq = "MORE CHANNELLED" if (rq[okq] < -0.10).sum() >= 0.8 * nq else ("LESS CHANNELLED" if (rq[okq] > 0.10).sum() >= 0.8 * nq else "UNCHANGED")
        Cc[post][d] = dict(n=int(nn), Tstar_pre=t0.tolist(), median_dlogT=float(np.nanmedian(dT)) if nn else None, n_up=int((dT[ok] > 0.05).sum()), Tstar_verdict=vT,
                           dQP21_pre=float(np.nanmedian(q0)), dQP21_post=float(np.nanmedian(q1)), median_rel_change=float(np.nanmedian(rq)) if nq else None, n_q=int(nq), channel_verdict=vq)
out = dict(PERC8=dict(RC=RC, signature=SIG), PERC2b=dict(G=G, G_rule_160={d: verdict(G[d]["160"]) for d in ("either", "both")}, C=Cc))
json.dump(out, open(OUTF, "x"), indent=1, default=float); R.to_csv(OUTF.replace(".json", "_perc8_rows.csv"), index=False); O.to_csv(OUTF.replace(".json", "_perc8_obsrows.csv"), index=False)
print(json.dumps(dict(RC={k: v for k, v in RC.items() if k != "categories"}, INJcat=RC["categories"]["INJ"], SIG=SIG), indent=0, default=lambda x: round(float(x), 3))[:2500])
print("G160", {d: (G[d]["160"]["median_p_emp"], G[d]["160"]["frac_nospan"], round(G[d]["160"]["S_at_f1"], 2)) for d in G}, out["PERC2b"]["G_rule_160"])
print("G by W either", {W: (G["either"][W]["median_p_emp"], G["either"][W]["frac_nospan"]) for W in G["either"]}, "both", {W: (G["both"][W]["median_p_emp"], G["both"][W]["frac_nospan"]) for W in G["both"]})
for post in Cc: print(post, {d: (v["Tstar_verdict"], v["median_dlogT"], v["n_up"], v["n"], v["channel_verdict"], round(v["median_rel_change"] or 0, 4), v["n_q"]) for d, v in Cc[post].items()})
print("Tstar pre LR/TB", Cc["GK9o"]["LR"]["Tstar_pre"], Cc["GK9o"]["TB"]["Tstar_pre"])
