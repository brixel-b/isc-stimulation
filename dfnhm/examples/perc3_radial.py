"""PERC3: radial critical-path bottleneck from the injection intervals (user request 9 Dec 2026 00:33; pre-registered before any run).
Networks: the 14 INV1 G1-used realisations, PRE and POST INV1 transmissivities (as PERC1/PERC2). No tunnel drain, no box faces:
the reference is a circle around the source, so the measure is independent of the model boundary conditions.
Sources: the 10 injection intervals inj1p1..inj2p5 (well nodes) when in the main cluster.
Definitions
  Widest-path bottleneck b(v) = max over paths source->v of the min segment log T along the path (critical path; Dijkstra on max-min).
  T*_rad(R) = max over nodes v with |x_v - x_s| >= R of b(v): the critical (bottleneck) transmissivity to reach distance R.
  R = 5, 10, 15, 20, 25 m (all sources lie >= 25 m from the box edges).
  Radial effective conductance G(R): steady flow, head 1 at the source node, 0 at every node with distance >= R; G = flow out of the source.
Rules (primary radius R = 20 m)
  R1 per interval: Delta log T*_rad(20) (POST-PRE) > +0.05 in >= 80 % of networks -> RAISED; < -0.05 in >= 80 % -> LOWERED; else UNCHANGED.
  R2 critical-path check (radial): Spearman over all (network, interval, state) of log G(20) vs log T*_rad(20); rho >= 0.7 -> CPA HOLDS;
     0.4-0.7 -> PARTIAL; < 0.4 -> FAILS.  Secondary: the same for the changes (Delta log G vs Delta log T*).
  R3 scale profile (descriptive): median Delta log T*_rad(R) per R: does the stimulation change of the bottleneck decay with distance?
  R4 field link (descriptive, no rule): Spearman over intervals of median Delta log T*_rad(20) vs the median field Delta log D (Theis,
     usable pairs) of pairs with that interval as source.
  python perc3_radial.py -> figures_out/perc3_summary[_k].json + out/perc3/perc3_r{seed}.npz"""
import os, sys, json, heapq, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr
RAD = [5, 10, 15, 20, 25]; R0 = 20


def widest(n, adj_ptr, adj_idx, adj_w, s):
    b = np.full(n, -np.inf); b[s] = np.inf; h = [(-np.inf, s)]; done = np.zeros(n, bool)
    while h:
        nb, v = heapq.heappop(h); nb = -nb
        if done[v]: continue
        done[v] = True
        for k in range(adj_ptr[v], adj_ptr[v + 1]):
            u = adj_idx[k]; w = min(nb, adj_w[k])
            if w > b[u]: b[u] = w; heapq.heappush(h, (-w, u))
    return b


def radial_G(n, si, sj, ln, T, s, far):
    C = T / np.maximum(ln, 1e-3)
    K = coo_matrix((np.r_[C, C, -C, -C], (np.r_[si, sj, si, sj], np.r_[si, sj, sj, si])), shape=(n, n)).tocsr()
    fixed = far.copy(); fixed[s] = True; h = np.zeros(n); h[s] = 1.0
    # restrict to the component of s
    from scipy.sparse.csgraph import connected_components
    lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
    comp = lab == lab[s]; fr_ = comp & ~fixed; idx = np.flatnonzero(fr_); fx = np.flatnonzero(comp & fixed)
    if not (comp & far).any(): return np.nan
    h[idx] = spsolve(K[idx][:, idx].tocsc(), -K[idx][:, fx] @ h[fx])
    return float((K[s] @ h).item())


def main():
    import inv1_core as I; I.configure()
    import adjoint_loc_v1 as J, pandas as pd
    FIG = os.path.join(HERE, 'figures_out'); OUTD = os.path.join(HERE, 'out', 'perc3'); os.makedirs(OUTD, exist_ok=True)
    used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
    F = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); F = F[F.usable.astype(bool)]
    fieldD = F.groupby('source').dlogD_theis.median().to_dict()
    R = {}
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes)
        si, sj, ln, n = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
        from scipy.sparse.csgraph import connected_components
        lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
        W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
        src = {k: v for k, v in W0.items() if k.startswith('inj') and lab[v] == main_}
        x1, x2 = J.load_state(seed); ne = I.NE; res = {}
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); Tlog = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
            o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]; a_w = np.r_[Tlog, Tlog][o]
            ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
            out = {}
            for k, s in src.items():
                bb = widest(n, ptr, a_to, a_w, s); d = np.hypot(*(X - X[s]).T)
                Ts = [float(bb[d >= r].max()) for r in RAD]
                Gs = [radial_G(n, si, sj, ln, 10 ** Tlog, s, d >= r) for r in RAD]
                out[k] = dict(Tstar=Ts, logG=[float(np.log10(g)) if g and g > 0 else np.nan for g in Gs])
            res[st] = out
        R[seed] = res
        print(seed, {k: (round(res['pre'][k]['Tstar'][3], 2), round(res['post'][k]['Tstar'][3], 2)) for k in list(src)[:4]}, flush=True)
    j = RAD.index(R0); ints = sorted({k for s in used for k in R[s]['pre']})
    R1 = {}
    for k in ints:
        dT = np.array([R[s]['post'][k]['Tstar'][j] - R[s]['pre'][k]['Tstar'][j] for s in used if k in R[s]['pre']])
        R1[k] = dict(n=len(dT), median=float(np.median(dT)), frac_up=float(np.mean(dT > 0.05)), frac_down=float(np.mean(dT < -0.05)),
                     verdict='RAISED' if np.mean(dT > 0.05) >= 0.8 else ('LOWERED' if np.mean(dT < -0.05) >= 0.8 else 'UNCHANGED'))
    T_all, G_all, dT_all, dG_all = [], [], [], []
    for s in used:
        for k in R[s]['pre']:
            for st in ('pre', 'post'):
                T_all.append(R[s][st][k]['Tstar'][j]); G_all.append(R[s][st][k]['logG'][j])
            dT_all.append(R[s]['post'][k]['Tstar'][j] - R[s]['pre'][k]['Tstar'][j]); dG_all.append(R[s]['post'][k]['logG'][j] - R[s]['pre'][k]['logG'][j])
    T_all, G_all, dT_all, dG_all = map(np.array, (T_all, G_all, dT_all, dG_all))
    ok = np.isfinite(T_all) & np.isfinite(G_all); rho = float(spearmanr(T_all[ok], G_all[ok])[0])
    ok2 = np.isfinite(dT_all) & np.isfinite(dG_all); rho_d = float(spearmanr(dT_all[ok2], dG_all[ok2])[0])
    R2 = dict(rho=rho, rho_change=rho_d, median_logG_minus_T=float(np.median(G_all[ok] - T_all[ok])),
              verdict='CPA HOLDS' if rho >= 0.7 else ('PARTIAL' if rho >= 0.4 else 'FAILS'))
    R3 = {str(r): float(np.median([R[s]['post'][k]['Tstar'][i] - R[s]['pre'][k]['Tstar'][i] for s in used for k in R[s]['pre']])) for i, r in enumerate(RAD)}
    R3_abs = {str(r): float(np.median([abs(R[s]['post'][k]['Tstar'][i] - R[s]['pre'][k]['Tstar'][i]) for s in used for k in R[s]['pre']])) for i, r in enumerate(RAD)}
    xs = [k for k in ints if k in fieldD]
    R4 = dict(n=len(xs), rho=float(spearmanr([R1[k]['median'] for k in xs], [fieldD[k] for k in xs])[0]) if len(xs) >= 4 else np.nan,
              pairs={k: (R1[k]['median'], float(fieldD[k])) for k in xs})
    Sm = dict(used=used, radii=RAD, R1=R1, R1_counts={v: sum(1 for x in R1.values() if x['verdict'] == v) for v in ('RAISED', 'LOWERED', 'UNCHANGED')},
              R2=R2, R3_median_dlogT_by_R=R3, R3_median_abs_dlogT_by_R=R3_abs, R4=R4,
              per_realisation={str(s): R[s] for s in used})
    st_ = os.path.join(FIG, 'perc3_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc3_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float)
    print(json.dumps({k: v for k, v in Sm.items() if k not in ('per_realisation', 'used')}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
