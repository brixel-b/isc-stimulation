import sys, os, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common_q import Q
D = pd.read_csv("data/interval_distances.csv", index_col=0)
F = {"inj1p1":"S1.2/1.3","inj1p2":"S1.1","inj1p3":"S3.2","inj1p4":"S3.1","inj1p5":"S1.0","inj2p1":"S1.2/1.3","inj2p2":"S1.1","inj2p3":"S3.2","inj2p4":"S3","inj2p5":"S3.1",
     "prp1p1":"S1.2/1.3","prp1p2":"S3.2","prp1p3":"S3.1","prp2p1":"S1.3","prp2p2":"S3.1/3.2","prp3p1":"S1.1/1.2","prp3p2":"S3.1/3.2","sbh4p1":"S3.1/3.2"}
rows = []
for ph, f in [("pre", "data/cri_pre_responses.csv"), ("post", "data/cri_post_responses.csv")]:
    o = pd.read_csv(f); o = o[o.obs.isin(F)]; src = o[o.is_source].set_index("test").dp_end_kPa
    for _, r in o[~o.is_source].iterrows():
        s = src.get(r.test, np.nan)
        rows.append(dict(phase=ph, test=r.test, source=r.source, obs=r.obs, src_fault=F.get(r.source), obs_fault=F[r.obs],
                         r_m=D.loc[r.source, r.obs] if r.source in D.index else np.nan, duration_s=r.duration_s, src_dp_kPa=s, obs_dp_kPa=r.dp_end_kPa,
                         detect_kPa=max(4*r.noise_kPa, 1.0), response=r.response, ratio=r.dp_end_kPa/s if r.response else np.nan,
                         ratio_upper=np.nan if r.response else max(4*r.noise_kPa, 1.0)/s))
A = pd.DataFrame(rows); A = A[A.src_dp_kPa > 5]; A.to_csv("data/pressure_transfer_ratio_all_tests.csv", index=False)
m = pd.read_csv("data/cri_paired_matched.csv"); m = m.sort_values("window_s").groupby(["source","obs"]).tail(1); m = m[m.obs.isin(F)].copy()
m["ratio_pre"] = np.where(m.resp_pre, m.dp_pre/m.src_dp_pre, np.nan); m["ratio_post"] = np.where(m.resp_post, m.dp_post/m.src_dp_post, np.nan)
m["dlog_ratio"] = np.log10(m.ratio_post/m.ratio_pre); m["r_m"] = [D.loc[s, o] for s, o in zip(m.source, m.obs)]
m["q0"] = m.pre_test.map(Q); m["q1"] = m.post_test.map(Q)
m["dlog_obs_perQ"] = np.log10((m.dp_post/m.q1)/(m.dp_pre/m.q0)); m["dlog_src_perQ"] = np.log10((m.src_dp_post/m.q1)/(m.src_dp_pre/m.q0))
m.loc[m.status != "both", ["dlog_obs_perQ"]] = np.nan
m.to_csv("data/pressure_transfer_ratio_pairs.csv", index=False)
b = m[m.status == "both"]; k = b.dropna(subset=["dlog_obs_perQ"])
print(f"all tests: {int(A.response.sum())} responses of {len(A)}")
print(f"pairs: n={len(b)} dlog ratio {b.dlog_ratio.mean():+.2f} (x{10**b.dlog_ratio.mean():.1f}), frac>0 {(b.dlog_ratio>0).mean():.2f}, p={stats.wilcoxon(b.dlog_ratio).pvalue:.2g}")
print(k.groupby("source")[["dlog_ratio","dlog_obs_perQ","dlog_src_perQ"]].mean().round(2).assign(n=k.groupby("source").size()).to_string())
print("all with Q:", k[["dlog_ratio","dlog_obs_perQ","dlog_src_perQ"]].mean().round(2).to_dict())
