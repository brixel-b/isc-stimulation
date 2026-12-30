"""onsetscale_o_v2 (30 Dec 2026; v16u9_prereg.md part 4a) = onsetscale_o on out/onset_distance_v2.csv (model onsets of v16u9) -> out/onsetscale_v16u9/;
the registered r > 10 m width cap now also applied to the field - model differences (audit 30 Dec item 3). Field values unchanged.
--- previous docstring follows ---
onsetscale_o (30 Dec 2026; PRE-REGISTERED, onsetscale_prereg.md part O, commit 41469a67): within-source onset-distance exponent
(source fixed effects, cluster bootstrap over sources), field and model, before and after, all pairs and r > 10 m.
usage (from dfnhm/examples): python3 -I -B field_analysis/onset/onsetscale_o.py -> out/onsetscale/o_results.json, o_by_source.csv"""
import os, sys, json, hashlib, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); sys.path.insert(0, os.path.dirname(EX))
from dfnhm import qc
OUT = os.path.join(EX, "out", "onsetscale_v16u9"); os.makedirs(OUT, exist_ok=True)
JS, CSV = os.path.join(OUT, "o_results.json"), os.path.join(OUT, "o_by_source.csv"); assert not os.path.exists(JS) and not os.path.exists(CSV)
INP = os.path.join(EX, "out", "onset_distance_v2.csv"); D = pd.read_csv(INP, encoding="utf-8")
B_PERC, NB, SEED = 2.6, 4000, 20261230

def fe_slope(df):
    """OLS slope of log t on log r with one intercept per source (sources with < 2 pairs dropped)."""
    df = df.groupby("source").filter(lambda g: len(g) >= 2)
    x = np.log10(df.r.values); y = np.log10(df.t.values); g = df.source.values
    xm = pd.Series(x).groupby(g).transform("mean").values; ym = pd.Series(y).groupby(g).transform("mean").values
    sxx = np.sum((x - xm) ** 2)
    return (np.nan if sxx <= 0 else float(np.sum((x - xm) * (y - ym)) / sxx)), int(len(df)), int(len(set(g)))

def boot(df, rng):
    srcs = np.array(sorted(df.source.unique())); bs = []
    for _ in range(NB):
        pick = rng.choice(srcs, len(srcs), replace=True)
        parts = [df[df.source == s].assign(source=f"{s}#{k}") for k, s in enumerate(pick)]
        b = fe_slope(pd.concat(parts))[0]
        if np.isfinite(b): bs.append(b)
    return np.array(bs)

def reading(lo, hi, width_cap=None):
    if width_cap is not None and hi - lo > width_cap: return "UNDERPOWERED", "UNDERPOWERED"
    perc = "NOT PERCOLATION-LIKE" if hi < B_PERC else ("PERCOLATION-LIKE" if lo > B_PERC else "INCONCLUSIVE")
    norm = "CONSISTENT WITH NORMAL DIFFUSION" if lo <= 2 <= hi else ("FASTER THAN NORMAL" if hi < 2 else "SLOWER THAN NORMAL")
    return perc, norm

R = dict(prereg="onsetscale_prereg.md (commit 41469a67); v16u9_prereg.md part 4a (commit 355118f4)", input=os.path.relpath(INP, EX),
         input_sha256=hashlib.sha256(open(INP, "rb").read()).hexdigest(), qc=dict(settings=qc.settings(), n_boot=NB, seed=SEED, b_perc=B_PERC))
rows = []
for sub, rmin, cap in (("all", 0.0, None), ("r_gt_10m", 10.0, 4.0)):
    for who, col in (("field", "t_field"), ("model", "t_med")):
        for camp in ("before", "after"):
            U = D[(D.campaign == camp) & np.isfinite(D[col]) & (D[col] > 0) & (D.r > rmin)].rename(columns={col: "t"})[["source", "obs", "r", "t"]]
            b, n, ns = fe_slope(U); bs = boot(U, np.random.default_rng(SEED)); lo, hi = np.percentile(bs, [2.5, 97.5])
            pb, pa = np.polyfit(np.log10(U.r), np.log10(U.t), 1)
            perc, norm = reading(lo, hi, cap)
            R[f"{sub}/{who}/{camp}"] = dict(b_within=b, lo=float(lo), hi=float(hi), n_pairs=n, n_sources=ns, n_boot_ok=int(len(bs)),
                                           b_pooled=float(pb), reading_percolation=perc, reading_normal=norm)
            for s, g in U.groupby("source"):
                if len(g) >= 2 and np.ptp(np.log10(g.r)) > 0:
                    rows.append(dict(subset=sub, who=who, campaign=camp, source=s, n=len(g), b=float(np.polyfit(np.log10(g.r), np.log10(g.t), 1)[0]),
                                     log_r_range=float(np.ptp(np.log10(g.r)))))
    for camp in ("before", "after"):   # O2: difference field - model on pairs present in both
        F = D[(D.campaign == camp) & np.isfinite(D.t_field) & (D.t_field > 0) & np.isfinite(D.t_med) & (D.t_med > 0) & (D.r > rmin)]
        bf = fe_slope(F.rename(columns={"t_field": "t"}))[0]; bm = fe_slope(F.rename(columns={"t_med": "t"}))[0]
        srcs = np.array(sorted(F.source.unique())); rng = np.random.default_rng(SEED + 1); ds = []
        for _ in range(NB):
            pick = rng.choice(srcs, len(srcs), replace=True)
            P = pd.concat([F[F.source == s].assign(source=f"{s}#{k}") for k, s in enumerate(pick)])
            a1 = fe_slope(P.rename(columns={"t_field": "t"}))[0]; a2 = fe_slope(P.rename(columns={"t_med": "t"}))[0]
            if np.isfinite(a1) and np.isfinite(a2): ds.append(a1 - a2)
        lo, hi = np.percentile(ds, [2.5, 97.5])
        R[f"{sub}/diff_field_minus_model/{camp}"] = dict(diff=bf - bm, lo=float(lo), hi=float(hi), n_pairs=int(len(F)),
                                                        reading=("UNDERPOWERED" if (cap is not None and hi - lo > cap) else ("SAME SCALING" if lo <= 0 <= hi else "DIFFERENT SCALING")))   # registered width cap (audit 30 Dec item 3)
pd.DataFrame(rows).to_csv(CSV, index=False, encoding="utf-8"); json.dump(R, open(JS, "x", encoding="utf-8"), indent=1, default=float)
for k, v in R.items():
    if isinstance(v, dict) and ("b_within" in v or "diff" in v):
        print(k, {kk: (round(vv, 2) if isinstance(vv, float) else vv) for kk, vv in v.items()})
