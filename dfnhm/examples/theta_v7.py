"""Anomalous-diffusion exponent theta (D ~ r^-theta) per model network and for the field, pre and post (method logged 2 Dec 2026)."""
import numpy as np, pandas as pd, analyse_v7 as A
F = A.F; R = dict(zip(zip(F.source, F.obs), F.r)); K = A.K
def theta(pairs):
    p = [(r, d) for r, d in pairs if np.isfinite(d) and d > 0]
    if len(p) < 6: return np.nan, len(p)
    r, d = np.array(p).T; return -np.polyfit(np.log10(r), np.log10(d), 1)[0], len(p)
rows = []
for mode in ('events', 'events_rot'):
    X = A.load('_v7_main', mode)
    for s, o in X.items():
        L0, L1 = o['links0'], o['snaps']['HS1']['links']
        t0, n0 = theta([(R[k], L0[k][1] if L0[k][0] else np.nan) for k in K]); t1, n1 = theta([(R[k], L1[k][1] if L1[k][0] else np.nan) for k in K])
        rows.append(dict(mode=mode, seed=s, theta_pre=t0, theta_post=t1, n_pre=n0, n_post=n1))
T = pd.DataFrame(rows); T['dtheta'] = T.theta_post - T.theta_pre; T.to_csv('out/concept_campaign/theta_v7_main.csv', index=False)
q = lambda x: f'{np.nanmedian(x):+.2f} [{np.nanpercentile(x, 10):+.2f}, {np.nanpercentile(x, 90):+.2f}]'
pre = T[T['mode'] == 'events']
print(f"model pre (48 networks, {pre.theta_pre.notna().sum()} with >=6 links, median {pre.n_pre.median():.0f} links): theta {q(pre.theta_pre)}")
for m in ('events', 'events_rot'):
    x = T[T['mode'] == m]; print(f"model post {m:10s}: theta {q(x.theta_post)};  dtheta {q(x.dtheta)};  theta falls in {np.sum(x.dtheta < 0)}/{x.dtheta.notna().sum()}")
u = F[F.usable]; rng = np.random.default_rng(0)
for lab, c in (('pre', 'D0'), ('post', 'D1')):
    t, n = theta(zip(u.r, u[c])); bs = [theta(zip(*u[['r', c]].values[rng.integers(0, len(u), len(u))].T))[0] for _ in range(2000)]
    print(f"field {lab}: theta {t:+.2f} (95% boot [{np.nanpercentile(bs, 2.5):+.2f}, {np.nanpercentile(bs, 97.5):+.2f}], {n} links)")
bs = []
for _ in range(2000):
    i = rng.integers(0, len(u), len(u)); bs.append(theta(zip(u.r.values[i], u.D1.values[i]))[0] - theta(zip(u.r.values[i], u.D0.values[i]))[0])
print(f"field dtheta: {theta(zip(u.r, u.D1))[0] - theta(zip(u.r, u.D0))[0]:+.2f} (95% boot [{np.nanpercentile(bs, 2.5):+.2f}, {np.nanpercentile(bs, 97.5):+.2f}])")
