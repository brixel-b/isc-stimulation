"""v3 (16:55): v2 imported the model module before I.configure(), so it ran with the default line source (not the calibrated
point source); v3 configures first. v2 (16:45): also saves the generated network before pruning of isolated clusters (gen_*). v15 preview (13 Dec 2026, Bernard 16:18 'show me a few new DFNs compared to the old ones'): fracture geometry of v13 and v15 networks
(no flow results). For each version and seed: fracture segments, sealed / fault / population flags, conducting flag (v13: every fracture,
the m14 trend overwrote 'sealed'; v15: open only), boreholes, and a purely geometric connectivity measure: number of the 17 intervals in
the largest conducting cluster (fault cores + conducting fractures + packed intervals). Usage: python3 v15_dfn_preview_extract.py VERSION SEED"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
ver, sd = sys.argv[1], int(sys.argv[2]); fn = os.path.join(HERE, 'out', 'v15_dfn_preview', f'{ver}_r{sd}_3.npz'); assert not os.path.exists(fn)
env = dict(M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', CAL_FILE=os.path.join(HERE, 'out', 'concept_campaign', 'v13_calibration.json'),
           ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'}))
env.update(SITESEC='sitesec_v13') if ver == 'v13' else env.update(SITESEC='sitesec_v15', GEN='v15', IV_COND='shifted')
os.environ.update(env)
import inv1_core as I, importlib
I.configure()   # v3: calibration settings (point source etc.) BEFORE the model module is imported, as Forward does
_Z = importlib.import_module(os.environ['SITESEC']); _bn = _Z.CM.build_network; _REC = {}
def _rec(fr, *a, **k): _REC['pre'] = fr; return _bn(fr, *a, **k)
_Z.CM.build_network = _rec
sys.path.insert(0, os.path.dirname(HERE)); from dfnhm.geometry import percolation_parameter
from scipy.sparse import coo_matrix; from scipy.sparse.csgraph import connected_components
fw = I.Forward(sd); Z = fw.Z; net = fw.S['model'].net; fr = net.fr; info_pop = np.asarray(fw.S.get('pop', [])) if 'pop' in fw.S else None
sealed = fr.sealed.copy(); cond = np.ones(len(sealed), bool) if ver == 'v13' else ~sealed
seg_c = cond[net.seg_fid]
A = coo_matrix((np.ones(seg_c.sum()), (net.seg_i[seg_c], net.seg_j[seg_c])), shape=(len(net.nodes),) * 2)
nc, lab = connected_components(A, directed=False)
wl = np.array([lab[net.wells[k]] for k in Z.IVS]); big = np.bincount(wl).argmax(); n_conn = int((wl == big).sum())
nonf = ~fr.is_fault; lens = np.hypot(fr.xy[:, 2] - fr.xy[:, 0], fr.xy[:, 3] - fr.xy[:, 1])
bhf = np.zeros(len(sealed), bool); bhf[np.unique(net.seg_fid[fw.S['bh']])] = True
p_all = percolation_parameter(lens[nonf & ~bhf], Z.L); p_cond = percolation_parameter(lens[nonf & ~bhf & cond], Z.L)
g = _REC['pre']; np.savez(fn, gen_xy=g.xy, gen_sealed=g.sealed, gen_fault=g.is_fault, gen_zone=g.zone, xy=fr.xy, sealed=sealed, cond=cond, fault=fr.is_fault, zone=fr.zone, bh=bhf, ivseg=np.array([np.r_[Z.IVSEG[k][0], Z.IVSEG[k][1]] for k in Z.IVS if k in Z.IVSEG]),
         n_conn=n_conn, n_iv=len(Z.IVS), p_all=p_all, p_cond=p_cond, L=Z.L)
print(ver, sd, 'fractures', len(sealed), 'conducting', int(cond.sum()), 'intervals in largest conducting cluster', n_conn, '/', len(Z.IVS), 'p_cond', round(p_cond, 2), flush=True)
