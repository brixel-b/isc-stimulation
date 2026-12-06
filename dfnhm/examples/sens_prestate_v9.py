"""Pre-stimulation sensitivity of v9 coverage and equilibration time (pre-registered in the Docs log, 6 Dec 2026). Descriptive; v9 unchanged.
One change at a time from the v9 configuration (v9_best_config.json), realisations 27-50, pre-stimulation state only (no stimulation runs):
  base | shift3 / shift2 / shift3_ss1e-6 (added later) | coreS1-1 / coreS1-2 (S1 core log T lowered by 1 / 2) | faultnoflow / tunnel (BC) | ss1e-6 / ss1e-5 (matrix Ss).
Per realisation: protocol v1.3 pre tests for all sources; coverage = usable pairs with a D (all, INJ1.1 pairs); pre misfit = RMS and mean of
log D0 model - field on usable pairs with a D; tau (steady-state time constant) for inj1p1, inj1p4, inj2p4.
usage: python3 sens_prestate_v9.py <variant> [np]   -> figures_out/sens_prestate_v9_<variant>.csv (never overwrites)"""
import os, sys, json
VAR = sys.argv[1]; NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 4
VARIANTS = {'base': {}, 'coreS1-1': {'M14_CORE_S1': '-9.6'}, 'coreS1-2': {'M14_CORE_S1': '-10.6'}, 'faultnoflow': {'BC': 'faultnoflow'},
            'tunnel': {'BC': 'tunnel'}, 'ss1e-6': {'SS_M': '1e-6'}, 'ss1e-5': {'SS_M': '1e-5'},
            'shift3': {'M14_SHIFT': '3.0'}, 'shift2': {'M14_SHIFT': '2.0'}, 'shift3_ss1e-6': {'M14_SHIFT': '3.0', 'SS_M': '1e-6'}}   # added 6 Dec (log rev 330)
C = json.load(open('v9_best_config.json')); os.environ.update({**C['network_env'], **C['stimulation_env'], **VARIANTS[VAR], 'TAG': '_sens', 'OMP_NUM_THREADS': '1'})
sys.argv = ['x']
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from multiprocessing import Pool
import sitesec as Z, analyse_v7 as V
from dfnhm.flow import laplacian, nodal_sum
import scipy.sparse as sp; from scipy.sparse.linalg import spsolve; from scipy.sparse.csgraph import connected_components
OUTF = f'/home/claude/audited/figures_out/sens_prestate_v9_{VAR}.csv'; assert not os.path.exists(OUTF), OUTF
U = V.U; KU = [k for k, u in zip(V.K, U) if u]; F0 = dict(zip(V.K, V.F.D0.values))
def tau(S):
    m = S['model']; net = m.net; b, sto = Z.insitu(S, S['bz']); T = b ** 3 / (12 * m.fluid.mu); Cn = nodal_sum(net, net.seg_len * sto)
    dirn = np.asarray(net.outer_nodes); ok = T > 0
    _, cl = connected_components(sp.coo_matrix((np.ones(ok.sum()), (net.seg_i[ok], net.seg_j[ok])), shape=(len(net.nodes),) * 2), directed=False)
    live = np.isin(cl, np.unique(cl[dirn])); free = np.setdiff1d(np.where(live)[0], dirn); pos = -np.ones(len(net.nodes), int); pos[free] = np.arange(len(free))
    Aff = laplacian(net, T).tocsr()[free][:, free].tocsc(); out = {}
    for src in ('inj1p1', 'inj1p4', 'inj2p4'):
        nd = net.wells[src]
        if not live[nd]: out['tau ' + src] = np.nan; continue
        q = np.zeros(len(free)); q[pos[nd]] = 1.0; p = np.zeros(len(net.nodes)); p[free] = spsolve(Aff, q); out['tau ' + src] = float(np.sum(Cn * p))
    return out
def job(sd):
    S = Z.setup(sd); L = Z.fieldlinks(Z.tests(S, S['bz'], False))
    hasD = {k: bool(L[k][0]) and L[k][1] > 0 for k in KU}
    e = np.array([np.log10(L[k][1] / F0[k]) for k in KU if hasD[k]])
    r = dict(variant=VAR, seed=sd, cov_all=np.mean(list(hasD.values())), cov_inj1p1=np.mean([hasD[k] for k in KU if 'inj1p1' in k]),
             rms_logD0=float(np.sqrt(np.mean(e ** 2))) if len(e) else np.nan, bias_logD0=float(e.mean()) if len(e) else np.nan, n_D=len(e))
    r.update(tau(S)); return r
if __name__ == '__main__':
    with Pool(NPROC) as P: rows = P.map(job, range(27, 51))
    d = pd.DataFrame(rows); d.to_csv(OUTF, index=False)
    print(VAR, d.drop(columns=['variant', 'seed']).median().round(3).to_dict())
