"""Pre-registered 6 Dec 2026 (log rev 301): critical path on the field interval graph, and the v9 like-for-like."""
import glob, re, pickle, numpy as np, pandas as pd
import analyse_v7 as V
def graph(edges):   # edges: dict (a,b) sorted -> logw
    nodes = sorted({x for e in edges for x in e}); ix = {v: i for i, v in enumerate(nodes)}; E = sorted(edges.items(), key=lambda kv: -kv[1])
    par = list(range(len(nodes)))
    def f(i):
        while par[i] != i: par[i] = par[par[i]]; i = par[i]
        return i
    comps = len(nodes); Tc = np.nan; last = None; mst = []
    for (a, b), w in E:
        ra, rb = f(ix[a]), f(ix[b])
        if ra != rb: par[ra] = rb; comps -= 1; mst.append((a, b, w))
        if comps == 1 and np.isnan(Tc): Tc, last = w, (a, b)
    adj = {v: [] for v in nodes}
    for a, b, w in mst: adj[a].append((b, w)); adj[b].append((a, w))
    def widest(s, t):
        st = [(s, None, np.inf)]; seen = {s: np.inf}
        while st:
            v, p, mn = st.pop()
            for u, w in adj[v]:
                if u not in seen: seen[u] = min(mn, w); st.append((u, v, seen[u]))
        return seen.get(t, np.nan)
    return Tc, last, comps, widest
def analyse(e0, e1):
    T0, l0, c0, w0 = graph(e0); T1, l1, c1, w1 = graph(e1); keys = sorted(set(e0) & set(e1))
    direct0 = np.mean([np.isclose(w0(*k), e0[k]) for k in keys]); direct1 = np.mean([np.isclose(w1(*k), e1[k]) for k in keys])
    dw = np.median([w1(*k) - w0(*k) for k in keys]); dd = np.median([e1[k] - e0[k] for k in keys])
    return dict(logTc_pre=T0, logTc_post=T1, dlogTc=T1 - T0, set_pre='-'.join(l0) if l0 else '', set_post='-'.join(l1) if l1 else '', comps_pre=c0, comps_post=c1,
                direct_pre=direct0, direct_post=direct1, med_dwidest=dw, med_ddirect=dd, n_edges=len(keys))
F = V.F[V.F.usable.astype(bool)]
def field_edges(c0, c1):
    e0, e1 = {}, {}
    for _, r in F.iterrows():
        k = tuple(sorted((r.source, r.obs)))
        for e, c in ((e0, c0), (e1, c1)): e.setdefault(k, []).append(np.log10(r[c]))
    return {k: np.mean(v) for k, v in e0.items()}, {k: np.mean(v) for k, v in e1.items()}
rows = [dict(src='field', w='T', **analyse(*field_edges('T0', 'T1'))), dict(src='field', w='D', **analyse(*field_edges('D0', 'D1')))]
OUT = 'out/concept_campaign'; X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, "rb")) for f in glob.glob(f"{OUT}/site_v10_parts/patch_[0-9]*.pkl")}
for sd in range(27, 51):
    L0, L1 = X[sd]['links0'], X[sd]['snaps']['HS1']['links']
    for wn, i in (('T', 3), ('D', 1)):
        e0, e1 = {}, {}
        for k, u in zip(V.K, V.U):
            if not u or not (L0[k][0] and L1[k][0] and L0[k][i] > 0 and L1[k][i] > 0): continue
            kk = tuple(sorted(k)); e0.setdefault(kk, []).append(np.log10(L0[k][i])); e1.setdefault(kk, []).append(np.log10(L1[k][i]))
        e0 = {k: np.mean(v) for k, v in e0.items()}; e1 = {k: np.mean(v) for k, v in e1.items()}
        if len(e0) >= 3: rows.append(dict(src='v10', seed=sd, w=wn, **analyse(e0, e1)))
R = pd.DataFrame(rows); R.to_csv('/home/claude/audited/figures_out/field_cpa_graph_v10.csv', index=False)
pd.set_option('display.width', 250)
print(R[R.src == 'field'].round(3).to_string(index=False))
for wn in ('T', 'D'):
    M = R[(R.src == 'v10') & (R.w == wn)]; print(f'\nv10 ({wn}), n={len(M)}: median [IQR]')
    for c in ('logTc_pre', 'logTc_post', 'dlogTc', 'direct_pre', 'direct_post', 'med_dwidest', 'med_ddirect', 'n_edges', 'comps_pre'):
        print(f'  {c:12s} {M[c].median():+.3f} [{M[c].quantile(.25):+.3f}, {M[c].quantile(.75):+.3f}]')
