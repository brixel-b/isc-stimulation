import numpy as np, pandas as pd, sys
from scipy import stats
exec(open("scripts/seismicity_hydraulics_fig.py").read().split("# interval-scale seismicity")[0].split("fig = plt.figure")[0])
Pinj = pd.read_csv("data/hs_injection_points.csv")[["x","y","z"]].values.astype(float)
def dseg(a,b):
    A,B=M.loc[a,["x","y","z"]].values.astype(float),M.loc[b,["x","y","z"]].values.astype(float); v=B-A
    s=np.clip((Pinj-A)@v/(v@v),0,1); return np.linalg.norm(Pinj-(A+s[:,None]*v),axis=1).min()
pairs["dinj"]=[dseg(a,b) for a,b in zip(pairs.source,pairs.obs)]
def fit(P,y,extra=(),fe=True,rank=False):
    cols=["lgN","lgD0","lgr",*extra]; Q=P.copy()
    if rank:
        for c in cols+[y]: Q[c]=Q[c].rank()
    Z=np.c_[np.ones(len(Q)),Q[cols].values]+0
    if fe: Z=np.c_[Z,pd.get_dummies(Q.source,drop_first=True).astype(float).values]
    b,*_=np.linalg.lstsq(Z,Q[y].values,rcond=None); r=Q[y].values-Z@b; dof=len(r)-Z.shape[1]
    cov=np.linalg.pinv(Z.T@Z)*(r@r)/dof; return b[1],2*stats.t.sf(abs(b[1]/np.sqrt(cov[1,1])),dof),dof
out=[]
out.append(("baseline (W=3 m)",*fit(pairs,"dlogS")))
out.append(("+ distance link-injection",*fit(pairs,"dlogS",["dinj"])))
out.append(("rank-based",*fit(pairs,"dlogS",rank=True)))
lo=pairs.lgN.nsmallest(3).index; out.append(("drop 3 lowest-N links",*fit(pairs.drop(lo),"dlogS")))
for s in pairs.source.unique(): out.append((f"drop source {s}",*fit(pairs[pairs.source!=s],"dlogS")))
out.append(("no source effects",*fit(pairs,"dlogS",fe=False)))
# permutation within source
rng=np.random.default_rng(0); b0=fit(pairs,"dlogS")[0]; cnt=0; nper=5000
for _ in range(nper):
    Q=pairs.copy(); Q["lgN"]=Q.groupby("source").lgN.transform(lambda s: rng.permutation(s.values)); cnt+= abs(fit(Q,"dlogS")[0])>=abs(b0)
out.append(("within-source permutation p",b0,cnt/nper,np.nan))
# bootstrap over sources
bs=[]
srcs=pairs.source.unique()
for _ in range(2000):
    pick=rng.choice(srcs,len(srcs)); Q=pd.concat([pairs[pairs.source==s].assign(source=f"{s}_{i}") for i,s in enumerate(pick)])
    try: bs.append(fit(Q,"dlogS")[0])
    except Exception: pass
bs=np.array(bs); bs=bs[np.isfinite(bs)]
out.append(("cluster bootstrap 95% CI",np.percentile(bs,2.5),np.percentile(bs,97.5),np.nan))
print(pd.DataFrame(out,columns=["test","coef","p","dof"]).round(3).to_string(index=False))
print("links per source:",pairs.source.value_counts().to_dict()); print("N range",pairs.N.min(),pairs.N.max(), "share N=0", (pairs.N==0).mean())
