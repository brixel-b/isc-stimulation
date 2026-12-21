import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common_q import Q
Tf = lambda A, q: (q/1e6/60)/(4*np.pi*A*0.102)
D = pd.read_csv("data/interval_distances.csv", index_col=0)
o = pd.read_csv("data/cri_paired_matched.csv")
b = o.sort_values("window_s").groupby(["source","obs"]).tail(1); b = b[b.status == "both"].copy()
b["r"] = [D.loc[s, r] for s, r in zip(b.source, b.obs)]
b["D0"] = b.r**2/(4*b.tc_pre); b["D1"] = b.r**2/(4*b.tc_post)
b["Qpre"] = b.pre_test.map(Q); b["Qpost"] = b.post_test.map(Q)
b["T0"] = Tf(b.A_pre, b.Qpre); b["T1"] = Tf(b.A_post, b.Qpost); b["S0"] = b.T0/b.D0; b["S1"] = b.T1/b.D1
b.to_csv("data/cri_paired_D.csv", index=False)
r = pd.read_csv("data/cri_post_repeat.csv"); r = r[(r.pre_test < r.post_test) & (r.status == "both")]
r = r[~r.pre_test.eq("prp1p3_c") & ~r.post_test.eq("prp1p3_c")].copy()
r["r"] = [D.loc[a, c] for a, c in zip(r.source, r.obs)]
r[["source","obs","pre_test","post_test","window_s","r"]].to_csv("data/repeat_pairs_for_grf.csv", index=False)
r["Qa"] = r.pre_test.map(Q); r["Qb"] = r.post_test.map(Q); rq = r.dropna(subset=["Qa","Qb"])
dT = np.log10((rq.Qb/rq.A_post)/(rq.Qa/rq.A_pre)); dD = np.log10(rq.tc_pre/rq.tc_post); dS = dT - dD
np.save("data/repeat_cov_ST.npy", np.cov(np.c_[dS, dT].T))
k = b.dropna(subset=["T0"]); l = lambda a, c: np.log10(a/c)
print(f"pairs both: {len(b)}; Theis dlogD mean {np.log10(b.D_ratio).mean():+.2f}; dlogT {l(k.T1,k.T0).mean():+.2f}; dlogS {l(k.S1,k.S0).mean():+.2f}")
print(f"repeat: n={len(rq)} sd dlogD {dD.std():.3f} dlogT {dT.std():.3f} dlogS {dS.std():.3f}")
