import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[0]  # project root
import os, sys, pickle, warnings, importlib, numpy as np
warnings.simplefilter('ignore')
base_env = dict(SITE_L='80', SITE_DX='0.5', SUB='1', ALPHA='1e5', BG='1e4', R_INT='0.5', SS_M='1e-7', RATE_FAC='1', FIT_WINDOWS='1',
                BC='edge', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OPEN_MODE='events', OMP_NUM_THREADS='1')
sys.path.insert(0, str(_ROOT / "dfnhm/examples") + ''); sys.path.insert(0, str(_ROOT / "dfnhm") + '')
mode = sys.argv[1]
if mode == 'qc':
    os.environ.update(base_env, BH_STORE='field'); import sitesec as Z
    S = Z.setup(9); q = Z.qc(S, S['bz']); print('seed 9, field interval storage, QC after refinement: worst mb %.1e, worst res %.1e' %
        (max(v['mb'] for v in q.values()), max(v['res'] for v in q.values())))
elif mode == 'same':
    os.environ.update(base_env); import sitesec as Z
    _, o, _ = Z.job(3); ref = pickle.load(open('out/concept_campaign/site_c_base_parts/events_3.pkl', 'rb'))
    d = [abs(np.log10(o['snaps']['HS1']['links'][k][1] / ref['snaps']['HS1']['links'][k][1])) for k in o['links0']
         if o['snaps']['HS1']['links'][k][0] and ref['snaps']['HS1']['links'][k][0]]
    flips = sum(o['snaps']['HS1']['links'][k][0] != ref['snaps']['HS1']['links'][k][0] for k in o['links0'])
    print(f'seed 3 default settings, patched vs original solver: max |dlog D| {max(d):.1e}, response flips {flips}')
elif mode == 'p21':
    import concept_model as CM, copy
    for buf in ('0', '1'):
        os.environ['BG_BUFFER'] = buf; importlib.reload(CM)
        acc = np.zeros(8); n = 0
        for sd in range(3, 9):
            cfg = copy.deepcopy(CM.CFG); cfg['L'] = 80; cfg['seed'] = sd
            model, info = CM.build(cfg, verbose=False); net = model.net
            pop = np.asarray(info['pop'])[net.seg_fid]; bgm = pop == 'background'
            mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j]); dist_edge = np.minimum.reduce([mid[:, 0], mid[:, 1], 80 - mid[:, 0], 80 - mid[:, 1]])
            for k in range(8):
                lo, hi = 5 * k, 5 * (k + 1); area = (80 - 2 * lo)**2 - (80 - 2 * hi)**2
                acc[k] += net.seg_len[bgm & (dist_edge >= lo) & (dist_edge < hi)].sum() / area
            n += 1
        print(f'BG_BUFFER={buf}: background P21 by distance from edge (5 m bands, 0-40 m):', np.round(acc / n, 3))
