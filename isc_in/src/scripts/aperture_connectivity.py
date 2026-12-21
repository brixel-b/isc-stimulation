"""Link aperture changes at intervals (pulse tests) with cross-hole connectivity changes.
Node level: per interval, links touching it (sources tested in both campaigns only, to avoid test-effort bias).
Link level: dlog D (and dlog T, dlog S) of the 36 before/after pairs vs aperture change at the two ends."""
import numpy as np, pandas as pd
from scipy import stats
A = pd.read_csv("data/aperture_all_intervals.csv", index_col=0); o = pd.read_csv("data/connectivity_indicators.csv"); pr = pd.read_csv("data/cri_paired_D.csv")
both_src = set(o[o.phase == "pre"].source) & set(o[o.phase == "post"].source); print("sources tested in both campaigns:", sorted(both_src))
oo = o[o.source.isin(both_src)]
rows = []
for iv in A.index:
    L = oo[(oo.source == iv) | (oo.obs == iv)]
    pre = L[L.phase == "pre"]; post = L[L.phase == "post"]
    pp = pr[(pr.source == iv) | (pr.obs == iv)]
    rows.append(dict(interval=iv, stimulated=A.loc[iv, "stimulated"], db_um=A.loc[iv, "db_um"], dlogk=A.loc[iv, "dlogk"],
                     deg_pre=pre[["source", "obs"]].drop_duplicates().shape[0], deg_post=post[["source", "obs"]].drop_duplicates().shape[0],
                     n_new=L[L.status == "new"][["source", "obs"]].drop_duplicates().shape[0], n_lost=L[L.status == "lost"][["source", "obs"]].drop_duplicates().shape[0],
                     n_pairs=len(pp), mean_dlogD=np.log10(pp.D1/pp.D0).mean() if len(pp) else np.nan, mean_dlogS=np.log10(pp.S1/pp.S0).mean() if len(pp) else np.nan,
                     mean_dlogT=np.log10(pp.T1/pp.T0).mean() if len(pp) else np.nan))
N = pd.DataFrame(rows).set_index("interval"); N["d_deg"] = N.deg_post - N.deg_pre; N["net_new"] = N.n_new - N.n_lost
N.round(3).to_csv("data/aperture_connectivity_nodes.csv"); pd.set_option("display.width", 220); print(N.round(2).to_string())
print("\nnode level (Spearman with db):")
for c in ["d_deg", "net_new", "mean_dlogD", "mean_dlogT", "mean_dlogS"]:
    d = N.dropna(subset=[c]); s = stats.spearmanr(d.db_um, d[c]); print(f"  {c:11s} n={len(d):2d} rho={s.statistic:+.2f} p={s.pvalue:.3f}")
# link level
pr = pr[pr.source.isin(A.index) & pr.obs.isin(A.index)].copy()
pr["db_s"] = A.loc[pr.source, "db_um"].values; pr["db_o"] = A.loc[pr.obs, "db_um"].values
pr["db_min"] = np.minimum(pr.db_s, pr.db_o); pr["db_sum"] = pr.db_s + pr.db_o
pr["dlogk_s"] = A.loc[pr.source, "dlogk"].values; pr["dlogk_o"] = A.loc[pr.obs, "dlogk"].values
for y in ("D", "T", "S"): pr["dlog" + y] = np.log10(pr[y + "1"]/pr[y + "0"])
print(f"\nlink level (n = {len(pr)} pairs with pulse tests at both ends), Spearman:")
for x in ["db_s", "db_o", "db_min", "db_sum", "dlogk_s", "dlogk_o"]:
    print("  " + x.ljust(8) + "  ".join(f"{y}: {stats.spearmanr(pr[x], pr[y]).statistic:+.2f} (p={stats.spearmanr(pr[x], pr[y]).pvalue:.3f})" for y in ("dlogD", "dlogT", "dlogS")))
pr.round(3).to_csv("data/aperture_connectivity_links.csv", index=False)
# new / lost links: aperture change at the ends
L = o.drop_duplicates(["source", "obs"])[["source", "obs", "status"]]; L = L[L.source.isin(A.index) & L.obs.isin(A.index) & L.source.isin(both_src)].copy()
L["db_end_min"] = np.minimum(A.loc[L.source, "db_um"].values, A.loc[L.obs, "db_um"].values); L["db_obs"] = A.loc[L.obs, "db_um"].values
print("\nlinks by status (sources tested both campaigns): median db at receiver / min end")
print(L.groupby("status")[["db_obs", "db_end_min"]].agg(["median", "size"]).round(1))
if (L.status == "new").sum() > 2: print("new vs both, receiver db: MW p = %.3f" % stats.mannwhitneyu(L[L.status == "new"].db_obs, L[L.status == "both"].db_obs).pvalue)
