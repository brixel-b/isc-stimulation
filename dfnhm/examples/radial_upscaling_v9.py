"""Pre-registered 4 Dec 2026 15:50: radial (Thiem) equivalent permeability and dissipation upscaling of the stimulation,
following Sanchez-Vila (1997) and Sanchez-Vila, Axness & Carrera (1999). Source = injection interval node (head 1),
sink = circle of radius R around it (head 0, crossing segments cut at the circle). dlogK_rad = log10(Q1/Q0) (r_w cancels).
Held-out 27-50, targeted zones and control. Floor 1e-6 m (as the linear analysis)."""
import os, sys, json, numpy as np, pandas as pd, scipy.sparse as sp, scipy.sparse.linalg as spl, pickle
from scipy.sparse.csgraph import connected_components
HERE = os.path.dirname(os.path.abspath(__file__)); CFG = json.load(open(os.path.join(HERE, 'v9_best_config.json')))
os.environ.update({**CFG['network_env'], **CFG['stimulation_env'], 'OPEN_MODE': 'patch'}); sys.argv = ['x']
sys.path[:0] = [HERE, os.path.dirname(HERE)]
import sitesec as SS
OUT = 'out/concept_campaign'; LFLOOR = 1e-6
RADII = [2.5, 5, 7.5, 10, 15, 20, 30]
SEEDS = [int(s) for s in os.environ.get('RAD_SEEDS', ','.join(map(str, range(27, 51)))).split(',')]
MAPSEEDS = (40, 35, 33, 38); MAPSRC = 'inj1p3'; MAPR = 20.0

def disc(net, src, R):
    """Segments inside the circle of radius R around node src; crossing segments are cut at the circle.
    Returns (i, j, frac, keep, nnode, sink_nodes, src): seg endpoints on an extended node set, inside-length fraction."""
    P = net.nodes; c = P[src]; i, j = net.seg_i, net.seg_j; ri = np.hypot(*(P[i] - c).T); rj = np.hypot(*(P[j] - c).T)
    ins_i, ins_j = ri < R, rj < R; full = ins_i & ins_j; cross = ins_i ^ ins_j
    n = len(P); ii, jj, fr, keep = list(i[full]), list(j[full]), list(np.ones(full.sum())), list(np.where(full)[0]); sinks = []
    for e in np.where(cross)[0]:
        a, b = (i[e], j[e]) if ins_i[e] else (j[e], i[e])      # a inside, b outside
        d = P[b] - P[a]; f = P[a] - c; A = d @ d; B = 2 * f @ d; Cq = f @ f - R * R
        t = (-B + np.sqrt(max(B * B - 4 * A * Cq, 0))) / (2 * A); t = min(max(t, 1e-9), 1.0)
        ii.append(a); jj.append(n); fr.append(t); keep.append(e); sinks.append(n); n += 1
    return np.array(ii), np.array(jj), np.array(fr), np.array(keep), n, np.array(sinks, int)

def solve_rad(net, C, src, R):
    ii, jj, fr, keep, n, sinks = disc(net, src, R); Ce = C[keep] / np.maximum(fr, 1e-12)   # shorter piece -> larger conductance
    G = sp.coo_matrix((np.ones(len(ii)), (ii, jj)), shape=(n, n)); nc, lab = connected_components(G, directed=False)
    if len(sinks) == 0 or lab[src] not in set(lab[sinks]): return 0.0, keep, np.zeros(len(keep))
    act = lab == lab[src]; dn = np.r_[src, sinks]; dv = np.r_[1.0, np.zeros(len(sinks))]; isd = np.zeros(n, bool); isd[dn] = True
    A = sp.coo_matrix((np.r_[Ce, Ce, -Ce, -Ce], (np.r_[ii, jj, ii, jj], np.r_[ii, jj, jj, ii])), shape=(n, n)).tocsr()
    fi = np.where(act & ~isd)[0]; p = np.full(n, np.nan); p[dn] = dv
    if len(fi): p[fi] = spl.spsolve(A[fi][:, fi].tocsc(), -A[fi][:, dn] @ dv)
    dp = np.nan_to_num(p[ii] - p[jj]); E = Ce * dp ** 2; Q = E.sum()    # unit head drop: Q = total dissipation
    return Q, keep, E

def cond(S, b): m = S['model']; return b ** 3 / (12 * m.fluid.mu) / np.maximum(m.net.seg_len, LFLOOR)

if __name__ == '__main__':
    rows = []; maps = {}
    for sd in SEEDS:
        S = SS.setup(sd); dl, _ = SS.v8_solve(S); net = S['model'].net
        b0, _ = SS.insitu(S, S['bz']); C0 = cond(S, b0)
        Cs = {key: cond(S, SS.insitu(S, SS.v8_apply(S, dl, place, upto='HS1'))[0]) for place, key in (('real', 'targeted'), ('misplaced', 'control'))}
        for h, k in SS.INJ.items():
            src = net.wells[k]
            for R in RADII:
                Q0, keep, E0 = solve_rad(net, C0, src, R)
                if Q0 <= 0: continue
                w0 = np.zeros(len(net.seg_i)); np.add.at(w0, keep, E0 / E0.sum())
                for key, C1 in Cs.items():
                    Q1, keep1, E1 = solve_rad(net, C1, src, R); w1 = np.zeros(len(net.seg_i)); np.add.at(w1, keep1, E1 / E1.sum())
                    dlc = np.log10(C1 / C0); ch = np.abs(dlc) > 0.01; RN = np.log10(Q1 / Q0); Rl = float(np.sum(w0 * dlc))
                    inside = np.zeros(len(net.seg_i), bool); inside[keep] = True
                    rows.append(dict(seed=sd, set=key, src=k, R=R, dlogK_rad=RN, R_lin=Rl, R_lin_post=float(np.sum(w1 * dlc)),
                                     eta=RN / Rl if Rl > 1e-6 else np.nan, diss_changed_pre=float(w0[ch].sum()), diss_changed_post=float(w1[ch].sum()),
                                     len_changed=float(net.seg_len[ch & inside].sum() / net.seg_len[inside].sum())))
                    if sd in MAPSEEDS and k == MAPSRC and R == MAPR: maps[(sd, key)] = dict(w0=w0, w1=w1, dlc=dlc)
        print(sd, flush=True)
    D = pd.DataFrame(rows); suf = os.environ.get('RAD_SUFFIX', '')
    D.to_csv(f'{OUT}/radial_upscaling_v9{suf}.csv', index=False)
    if maps: pickle.dump(maps, open(f'{OUT}/radial_maps_v9{suf}.pkl', 'wb'))
