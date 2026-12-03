"""Q2 (post-hoc; definitions logged 3 Dec 2026 19:35 before computing; coverage option (a) decided 22:05).
Connectivity change over the 24 held-out DFN realisations (seeds 27-50), pre-stimulation vs after HS1 (v9 real zones; C1 for contrast).
Flows: the transient cross-hole tests as run (field rate and duration); per segment, fraction of the injected volume passing through it.
Metrics per realisation:
  backbone length   total length of non-borehole segments carrying >= 1 % in any source test
  concentration     share of the flow-length sum (sum q*L, non-borehole) carried by the top 10 % of segments, mean over source tests
  distinct paths    edge-disjoint paths between source and monitoring nodes on the >= 1 % backbone graph (borehole segments included
                    so interval nodes are reachable), median over the 36 source-monitoring interval pairs
  stimulated share  share of sum q*L on segments whose log T increased by > 0.1, mean over source tests
Direct vs indirect: for each realisation and interval pair, "direct" if the minimum-resistance path (weights L/T) between source and
monitoring nodes on the pre-stimulation network contains a non-borehole segment with dlogT > 0.1; else "indirect". dlogD from the saved
runs (fitted pairs only; coverage applies). Sensitivity: path on the post-stimulation network."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, sys, glob, re, pickle, json, numpy as np
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_q2'))
sys.argv = ['x']
import networkx as nx, pandas as pd
import sitesec as SS, analyse_v7 as V
from dfnhm.model import LinearTransient, decade_grid
OUT = 'out/concept_campaign'; THR = 0.01; DT = 0.1
def flows(S, bz):
    m = S['model']; net = m.net; b, st = SS.insitu(S, bz); T = b ** 3 / (12 * m.fluid.mu); C = T / np.maximum(net.seg_len, 1e-6)
    sol = LinearTransient(m, b=b, s=st); F = {}
    for src, (nm, q0, q1, dur) in SS.SRC.items():
        Q = q0 * SS.PD.MLMIN / SS.cc.H; t = decade_grid(1.0, dur, 12); x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q; vol = np.zeros(len(T))
        for k in range(1, len(t)):
            dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + qv); p = np.zeros(len(net.nodes)); p[sol.free] = x
            vol += dt * np.abs(C * (p[net.seg_i] - p[net.seg_j]))
        F[src] = vol / (Q * t[-1])
    return F, T
def graph(net, mask, w=None):
    G = nx.Graph()
    for e in np.where(mask)[0]:
        i, j = int(net.seg_i[e]), int(net.seg_j[e])
        if w is None: G.add_edge(i, j)
        else:
            if not G.has_edge(i, j) or w[e] < G[i][j]['w']: G.add_edge(i, j, w=float(w[e]), e=int(e))
    return G
def metrics(S, F, L, bh, stim):
    net = S['model'].net; qmax = np.max(np.vstack(list(F.values())), 0); bb = (qmax >= THR) & ~bh
    conc, sshare = [], []
    for v in F.values():
        ql = (v * L)[~bh]; s = np.sort(ql)[::-1]; k = max(1, int(0.1 * len(s))); conc.append(s[:k].sum() / s.sum()); sshare.append(ql[stim[~bh]].sum() / ql.sum())
    G = graph(net, bb | bh); paths = []
    for src, obs in V.K:
        a, b = int(net.wells[src]), int(net.wells[obs])
        paths.append(nx.edge_connectivity(G, a, b) if a in G and b in G and nx.has_path(G, a, b) else 0)
    return dict(bb_len=float(L[bb].sum()), conc=float(np.mean(conc)), paths_med=float(np.median(paths)), paths_mean=float(np.mean(paths)), stim_share=float(np.mean(sshare)))
def direct(S, T, L, bh, stim):
    net = S['model'].net; G = graph(net, np.ones(len(T), bool), w=L / np.maximum(T, 1e-30)); out = []
    for src, obs in V.K:
        a, b = int(net.wells[src]), int(net.wells[obs])
        try: p = nx.dijkstra_path(G, a, b, weight='w'); es = [G[u][v]['e'] for u, v in zip(p[:-1], p[1:])]; out.append(bool(np.any(stim[es] & ~bh[es])))
        except nx.NetworkXNoPath: out.append(None)
    return out
R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{OUT}/site_v9_test_parts/patch_[0-9]*.pkl')}
A = V.arr(R, sorted(R), 'HS1', 1); seeds = sorted(R); rows, prs = [], []
for ai, sd in enumerate(seeds):
    S = SS.setup(sd); net = S['model'].net; L = net.seg_len; bh = S['bh']; dl, _ = SS.v8_solve(S)
    F0, T0 = flows(S, S['bz']); row = dict(seed=sd)
    for place, key in (('real', 'v9'), ('misplaced', 'C1')):
        bz1 = SS.v8_apply(S, dl, place, upto='HS1'); F1, T1 = flows(S, bz1); stim = (np.log10(T1 / T0) > DT) & ~bh
        m0, m1 = metrics(S, F0, L, bh, stim), metrics(S, F1, L, bh, stim)
        for k in m0: row[f'{key}_{k}_pre'] = m0[k]; row[f'{key}_{k}_post'] = m1[k]
        if key == 'v9':
            d0, d1 = direct(S, T0, L, bh, stim), direct(S, T1, L, bh, stim)
            for j, k in enumerate(V.K): prs.append(dict(seed=sd, source=k[0], obs=k[1], usable=bool(V.U[j]), direct_pre=d0[j], direct_post=d1[j], dlogD=A[ai, j]))
    rows.append(row); print(sd, {k: round(v, 3) for k, v in row.items() if k.startswith('v9_') and ('bb_len' in k or 'paths_med' in k or 'stim_share' in k)}, flush=True)
D = pd.DataFrame(rows); P = pd.DataFrame(prs); D.to_csv(f'{OUT}/q2_connectivity.csv', index=False); P.to_csv(f'{OUT}/q2_direct_indirect.csv', index=False)
from scipy.stats import wilcoxon, mannwhitneyu
Lr = []
for key in ('v9', 'C1'):
    for k, nm in (('bb_len', 'backbone length (m)'), ('conc', 'top-10 % flow share'), ('paths_med', 'distinct paths (median over pairs)'), ('paths_mean', 'distinct paths (mean over pairs)'), ('stim_share', 'flow share through stimulated segments')):
        a, b = D[f'{key}_{k}_pre'], D[f'{key}_{k}_post']; ch = (b - a) / a.where(a != 0) * 100
        p = wilcoxon(a, b)[1] if np.any(a != b) else np.nan
        Lr.append(f'{key} {nm}: pre {a.median():.3g} -> post {b.median():.3g}; median change {ch.median():+.1f} %; post > pre in {int((b > a).sum())}/{len(a)}; Wilcoxon p {p:.2g}')
for col in ('direct_pre', 'direct_post'):
    Q = P[P[col].notna() & np.isfinite(P.dlogD)]; d, i = Q[Q[col] == True].dlogD, Q[Q[col] == False].dlogD
    Lr.append(f'{col}: direct n {len(d)} median dlogD {d.median():+.2f}; indirect n {len(i)} median {i.median():+.2f} (MWU p {mannwhitneyu(d, i)[1]:.2g}); '
              f'indirect share of sum dlogD {i.sum() / Q.dlogD.sum():.2f}; share of fitted pair-realisations that are indirect {len(i) / len(Q):.2f}; '
              f'all pairs (incl. unfitted): direct fraction {P[col].mean():.2f}')
    U = Q[Q.usable]; d, i = U[U[col] == True].dlogD, U[U[col] == False].dlogD
    Lr.append(f'  usable pairs only: direct n {len(d)} median {d.median():+.2f}; indirect n {len(i)} median {i.median():+.2f}')
print('\n'.join(Lr)); open(f'{OUT}/q2_connectivity.txt', 'w').write('\n'.join(Lr) + '\n')
