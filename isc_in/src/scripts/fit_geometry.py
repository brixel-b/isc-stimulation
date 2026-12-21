"""Reconstruct straight-borehole geometry from the interval-midpoint distances in the MATLAB scripts
(Table 3.4 midpoints), with a robust loss so copy-paste errors in the scripts are flagged, not fitted."""
import re, glob, os, numpy as np, pandas as pd
from scipy.optimize import least_squares
MID = {"inj1p1":41.5,"inj1p2":35.5,"inj1p3":31.5,"inj1p4":28,"inj1p5":23,
       "inj2p1":38.75,"inj2p2":30.5,"inj2p3":26.5,"inj2p4":22.5,"inj2p5":18,
       "prp1p1":45,"prp1p2":29.75,"prp1p3":24,"prp2p1":42.5,"prp2p2":24.25,"prp3p1":28.5,"prp3p2":17.75,"sbh4p1":22}
BH = sorted({k[:4] for k in MID})
rows = []
for f in glob.glob("data/pre_cri/preCri/04_matlab/*.m") + glob.glob("data/post_cri/postCri/04_matlab/process_*.m"):
    src = re.search(r"(?:prehs_|process_)((?:inj|prp)\dp\d)", os.path.basename(f))[1]; cur = None
    lines = open(f, errors="ignore").read().splitlines()
    for line in lines:
        m = re.match(r"^%+\s*((?:inj|prp|sbh)\dp\d)\b", line)
        if m: cur = m[1]
        m = re.match(r"^\s*r\s*=\s*([\d.]+);", line)
        if m and cur: rows.append((os.path.basename(f), src, cur, float(m[1]))); cur = None
    # inj1p4 pre script has no labels: use the known order
    if "prehs_inj1p4" in f:
        order = ["inj1p2","inj1p3","inj1p4","inj1p5","inj2p2","inj2p3","inj2p4","inj2p5","prp1p2","prp1p3","prp2p2"]
        rs = [float(m[1]) for l in lines if (m := re.match(r"^r=([\d.]+);", l))]
        rows += [(os.path.basename(f), src, o, r) for o, r in zip(order, rs)]
d = pd.DataFrame(rows, columns=["file","a","b","r"]); d = d[(d.a != d.b) & (d.r > 0.5)].drop_duplicates()
print("distance records:", len(d))
def pts(x):
    P = {}
    for i, b in enumerate(BH):
        c = x[5*i:5*i+3]; az, pl = x[5*i+3], x[5*i+4]
        u = np.array([np.cos(pl)*np.sin(az), np.cos(pl)*np.cos(az), -np.sin(pl)])
        for k, m in MID.items():
            if k.startswith(b): P[k] = c + m*u
    return P
def res(x):
    P = pts(x); return np.array([np.linalg.norm(P[a]-P[b]) - r for a, b, r in zip(d.a, d.b, d.r)])
best = None; rng = np.random.default_rng(0)
for k in range(60):
    x0 = np.concatenate([np.r_[rng.normal(0, 10, 3), rng.uniform(0, 2*np.pi), rng.uniform(0, 1.2)] for _ in BH])
    s = least_squares(res, x0, loss="soft_l1", f_scale=0.3)
    if best is None or s.cost < best.cost: best = s
r = res(best.x); d["resid"] = r
print("median |resid| %.2f m; inliers (<0.5 m) %d of %d" % (np.median(np.abs(r)), (np.abs(r) < .5).sum(), len(r)))
print(d[np.abs(d.resid) > .5].sort_values("resid").round(2).to_string(index=False))
P = pts(best.x); keys = sorted(MID)
D = pd.DataFrame([[np.linalg.norm(P[a]-P[b]) for b in keys] for a in keys], index=keys, columns=keys)
D.round(2).to_csv("data/interval_distances_fitted.csv")
pd.DataFrame(P, index=["x","y","z"]).T.round(3).to_csv("data/interval_midpoints_fitted.csv")
print(D.round(1).loc[["inj1p1","inj2p4","prp1p3","sbh4p1"]].to_string())
