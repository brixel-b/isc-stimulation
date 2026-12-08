"""TT1: diffusive travel-time paths vs adjoint localisation (pre-registered 8 Dec 2026 ~19:15, Docs log; committed before any result).
Per realisation (the 14 INV1 used) and state (PRE: stage-1 best; POST: stage 1 + 2 best), segment diffusivity D_e = T_e / s_e (s_e = the segment
storage used by the solver). Diffusive travel time of pair (A, B): tau = min over paths of sum_e L_e / sqrt(D_e) (Vasco-type asymptotic time of
flight; Dijkstra on the network without the fixed tunnel nodes). The minimising path P is the 'fastest diffusive path'.
Comparison with the ADJ1 sensitivities K_T of the same pair and state at t_mid (primary; early time) and t_e (secondary):
    sensitive set = the smallest set of segments holding 80 % of sum |K_T|;
    O = length fraction of P lying in the sensitive set;  W = share of sum |K_T| carried by the segments of P.
Rule (primary, t_mid, PRE and POST each): median O over all pairs and realisations >= 0.7 -> ADEQUATE (tau path is a fair illustration of
    where the early signal travels); < 0.4 -> POOR; else PARTIAL.
Secondary (descriptive): W; the same at t_e; Spearman rho over pairs between -Delta log10 tau (POST minus PRE) and the field Delta log10 D
    (Theis, usable pairs), median over realisations.
Pairs: those with ADJ1 sensitivities in both states (responding pairs).
  python tt1_traveltime.py -> figures_out/tt1_summary[_k].json, out/tt1/tt1_r{seed}.npz"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG = os.path.join(HERE, 'figures_out'); OUT = os.path.join(HERE, 'out', 'tt1'); ADJ = os.path.join(HERE, 'out', 'adj1')
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.stats import spearmanr


def sens_set(K, frac=0.8):
    a = np.abs(K); o = np.argsort(-a); c = np.cumsum(a[o]); n = int(np.searchsorted(c, frac * c[-1])) + 1; m = np.zeros(len(K), bool); m[o[:n]] = True; return m


def run(seed):
    import adjoint_loc_v1 as J
    x1, x2 = J.load_state(seed); A = J.Adjoint(seed); net = A.fw.m.net; mu = A.fw.m.fluid.mu; Z = np.load(os.path.join(ADJ, f'adj1_r{seed}.npz'))
    fixed = set(int(k) for k in net.outer_nodes); i_, j_ = net.seg_i, net.seg_j; ln = net.seg_len; nn = len(net.nodes)
    keep = np.array([(a not in fixed) and (b not in fixed) for a, b in zip(i_, j_)]); R = {}
    for st in ('pre', 'post'):
        A.setup(st, x1, x2); T = A.b ** 3 / (12 * mu); D = T / A.s; w = ln / np.sqrt(D)
        G = coo_matrix((np.r_[w[keep], w[keep]], (np.r_[i_[keep], j_[keep]], np.r_[j_[keep], i_[keep]])), shape=(nn, nn)).tocsr()
        # map node pair -> segment index (shortest parallel segment)
        seg_of = {}
        for e in np.where(keep)[0]:
            k = (min(i_[e], j_[e]), max(i_[e], j_[e]))
            if k not in seg_of or w[e] < w[seg_of[k]]: seg_of[k] = e
        for src in sorted({k.split('|')[1] for k in Z.files if k.startswith(st + '|') and k.endswith('|tmid|KT')}):
            s_node = net.wells[src]; dist, pred = dijkstra(G, indices=s_node, return_predecessors=True)
            for k in [k for k in Z.files if k.startswith(f'{st}|{src}|') and k.endswith('|tmid|KT')]:
                obs = k.split('|')[2]; o_node = net.wells[obs]
                if not np.isfinite(dist[o_node]): continue
                path = []; n = o_node
                while n != s_node: p = pred[n]; path.append(seg_of[(min(p, n), max(p, n))]); n = p
                path = np.array(path); rec = dict(tau=float(dist[o_node]), path=path)
                for tk in ('tmid', 'te'):
                    K = Z[f'{st}|{src}|{obs}|{tk}|KT'].astype(float); m = sens_set(K)
                    rec[f'O_{tk}'] = float(ln[path][m[path]].sum() / ln[path].sum()); rec[f'W_{tk}'] = float(np.abs(K[path]).sum() / np.abs(K).sum())
                R[(st, src, obs)] = rec
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'tt1_r{seed}.npz')
    if not os.path.exists(fn):
        np.savez_compressed(fn, **{f'{st}|{s}|{o}|{k}': np.asarray(v) for (st, s, o), r in R.items() for k, v in r.items()})
    return R


if __name__ == '__main__':
    import pandas as pd
    used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
    F = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); F = F[F.usable.astype(bool)]
    dD = {(r.source, r.obs): float(r.dlogD_theis) for r in F.itertuples()}
    allR = {s: run(s) for s in used}; S = dict(used=used, per_realisation={})
    for st in ('pre', 'post'):
        for tk in ('tmid', 'te'):
            O = [r[f'O_{tk}'] for s in used for (st_, a, b), r in allR[s].items() if st_ == st]
            W = [r[f'W_{tk}'] for s in used for (st_, a, b), r in allR[s].items() if st_ == st]
            S[f'{st}_{tk}'] = dict(median_O=float(np.median(O)), median_W=float(np.median(W)), n=len(O))
        m = S[f'{st}_tmid']['median_O']; S[f'{st}_tmid']['verdict'] = 'ADEQUATE' if m >= 0.7 else ('POOR' if m < 0.4 else 'PARTIAL')
    rho = []
    for s in used:
        R = allR[s]; pr = [(a, b) for (st, a, b) in R if st == 'pre' and ('post', a, b) in R and (a, b) in dD]
        if len(pr) > 4:
            x = [-np.log10(R[('post', a, b)]['tau'] / R[('pre', a, b)]['tau']) for a, b in pr]; y = [dD[p] for p in pr]
            rho.append(float(spearmanr(x, y)[0])); S['per_realisation'][str(s)] = dict(rho_dtau_dD=rho[-1], n=len(pr))
    S['rho_minus_dlogtau_vs_field_dlogD_median'] = float(np.median(rho))
    st_ = os.path.join(FIG, 'tt1_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'tt1_summary_{k}'); k += 1
    json.dump(S, open(st_ + '.json', 'w'), indent=1); print(json.dumps({k: v for k, v in S.items() if k != 'per_realisation'}, indent=1)); print('written', st_)
