"""Rules of perc34_fl_prereg.md applied to out/perc34_fl_v1/r<seed>.json -> out/perc34_fl_v1/summary.json (25 Dec 2026)."""
import os, json, glob, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D_ = os.path.join(EX, "out", "perc34_fl_v1")
OUTF = os.path.join(D_, "summary.json"); assert not os.path.exists(OUTF)
RAD = [5, 10, 15, 20, 25]; r0 = 0.5; POST = ["G", "K9o", "GK9o"]
STRUCT = dict(inj1p1='S1.2', inj1p2='S1.1', inj1p3='S3.2', inj1p4='S3.1', inj1p5='S1.0', inj2p1='S1.3', inj2p2='S1.1', inj2p3='S3.2', inj2p4='none', inj2p5='S3.1')
rows = []
for f in sorted(glob.glob(os.path.join(D_, "r*.json"))):
    sd = int(os.path.basename(f)[1:-5]); d = json.load(open(f))
    for st, S in d["states"].items():
        for k, v in S.items():
            for i, R in enumerate(RAD):
                lG = v["logG"][i]
                rows.append(dict(seed=sd, st=st, k=k, R=R, PC=v["Tstar"][i], logG=lG if lG is not None else np.nan,
                                 logTapp=(lG + np.log10(np.log(R / r0) / (2 * np.pi))) if lG is not None else np.nan,
                                 Tip=v["Tip"][i] if v["Tip"][i] is not None else np.nan, rb=v["rb"], bseg=v["bseg"], **v["P"][i]))
D = pd.DataFrame(rows); seeds = sorted(D.seed.unique()); out = dict(n_networks=len(seeds))
sp = lambda a, b: float(spearmanr(a, b, nan_policy="omit")[0])
def change(post, R):
    A = D[(D.R == R) & (D.st == "pre")].set_index(["seed", "k"]); B = D[(D.R == R) & (D.st == post)].set_index(["seed", "k"]); return (B - A.reindex(B.index)).reset_index() if False else B[["PC", "logG", "logTapp", "PH", "PG", "PD"]] - A[["PC", "logG", "logTapp", "PH", "PG", "PD"]]
for post in POST:
    o = {}
    ch = change(post, 20).reset_index()
    # R1 per interval
    r1 = {}
    for k, g in ch.groupby("k"):
        x = g.PC.values; n = len(x); up = (x > 0.05).sum(); dn = (x < -0.05).sum()
        r1[k] = dict(n=n, n_up=int(up), n_down=int(dn), median=float(np.median(x)), verdict="RAISED" if up >= 0.8 * n else ("LOWERED" if dn >= 0.8 * n else "UNCHANGED"))
    o["R1"] = r1
    L = D[(D.R == 20) & D.st.isin(["pre", post])]; rho = sp(L.PC, L.logG); o["R2"] = dict(rho_levels=rho, verdict="CPA HOLDS" if rho >= 0.7 else ("PARTIAL" if rho >= 0.4 else "FAILS"), rho_changes=sp(ch.PC, ch.logG))
    o["R3"] = {str(R): float(change(post, R).PC.median()) for R in RAD}
    F = pd.read_csv(os.path.join(EX, "..", "..", "data", "cri_paired_D_v12.csv")); F = F[F.usable.astype(bool)]; fd = F.groupby("source").dlogD_theis.median()
    md = ch.groupby("k").PC.median(); ks = [k for k in md.index if k in fd.index]; o["R4"] = dict(n=len(ks), rho=sp(md[ks], fd[ks]) if len(ks) > 3 else None)
    # T1
    def rhos(df): ok = np.isfinite(df.logTapp); return {p: sp(df.loc[ok, p], df.loc[ok, "logTapp"]) for p in ("PH", "PG", "PD", "PC")}
    o["T1_by_R"] = {}
    for R in RAD:
        o["T1_by_R"][str(R)] = dict(levels=rhos(D[(D.R == R) & D.st.isin(["pre", post])]), changes=rhos(change(post, R).reset_index()))
    gap = lambda df: (lambda r: r["PC"] - max(r["PH"], r["PG"], r["PD"]))(rhos(df))
    L20 = D[(D.R == 20) & D.st.isin(["pre", post])]; C20 = ch; rng = np.random.default_rng(42); bl, bc = [], []
    for _ in range(2000):
        ss = rng.choice(seeds, len(seeds), replace=True)
        bl.append(gap(pd.concat([L20[L20.seed == s] for s in ss]))); bc.append(gap(pd.concat([C20[C20.seed == s] for s in ss])))
    def rule(g, lo, hi): return "CRITICAL PATH BETTER" if (g >= 0.10 and lo > 0) else ("CONTINUUM BETTER" if (g <= -0.10 and hi < 0) else "COMPARABLE")
    gl, gc = gap(L20), gap(C20); cl, cc = np.nanpercentile(bl, [2.5, 97.5]), np.nanpercentile(bc, [2.5, 97.5])
    o["T1_rule_R20"] = dict(levels=dict(gap=gl, ci=cl.tolist(), verdict=rule(gl, *cl)), changes=dict(gap=gc, ci=cc.tolist(), verdict=rule(gc, *cc)))
    # T2
    Lp = D[D.st.isin(["pre", post])]; diff = (Lp.Tip - Lp.PC).abs(); o["T2a"] = dict(max_abs_diff=float(np.nanmax(diff)), n=int(diff.notna().sum()), n_bad=int((diff > 1e-9).sum()), verdict="EQUIVALENT" if (diff.dropna() <= 1e-9).all() else "NOT EQUIVALENT")
    A = D[(D.R == 25) & (D.st == "pre")].set_index(["seed", "k"]); B = D[(D.R == 25) & (D.st == post)].set_index(["seed", "k"]).reindex(A.index)
    reloc = (A.bseg != B.bseg).values; st_ = A.index.get_level_values("k").map(STRUCT)
    o["T2b"] = dict(median_rb_pre=float(A.rb.median()), median_rb_post=float(B.rb.median()), frac_rb_le5_pre=float((A.rb <= 5).mean()), frac_rb_le5_post=float((B.rb <= 5).mean()),
                    frac_relocated=float(reloc.mean()), by_structure={s: dict(n=int((st_ == s).sum()), frac_reloc=float(reloc[st_ == s].mean())) for s in sorted(set(st_))})
    out[post] = o
json.dump(out, open(OUTF, "x"), indent=1, default=float); D.to_csv(OUTF.replace(".json", "_rows.csv"), index=False)
for post in POST:
    o = out[post]; print(f"== {post}: R2 {o['R2']['verdict']} rho {o['R2']['rho_levels']:.2f} (changes {o['R2']['rho_changes']:.2f}); T1 levels {o['T1_rule_R20']['levels']['verdict']} gap {o['T1_rule_R20']['levels']['gap']:+.2f} CI {np.round(o['T1_rule_R20']['levels']['ci'],2)}; changes {o['T1_rule_R20']['changes']['verdict']} gap {o['T1_rule_R20']['changes']['gap']:+.2f} CI {np.round(o['T1_rule_R20']['changes']['ci'],2)}")
    print("   R1:", {k: (v['verdict'], round(v['median'], 2), f"{v['n_up']}/{v['n']}") for k, v in o['R1'].items()})
    print("   R3:", {k: round(v, 3) for k, v in o['R3'].items()}, " R4:", o['R4'], " T2a:", o['T2a']['verdict'], o['T2a']['n_bad'])
    print("   T1 rhos R20 levels:", {k: round(v, 2) for k, v in o['T1_by_R']['20']['levels'].items()}, "changes:", {k: round(v, 2) for k, v in o['T1_by_R']['20']['changes'].items()})
    print("   T2b:", {k: (round(v, 2) if isinstance(v, float) else v) for k, v in o['T2b'].items() if k != 'by_structure'})
