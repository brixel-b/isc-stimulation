"""v11 copy (7 Dec 2026) of bottleneck_vs_D_v10.py: pair bottleneck (widest path) vs simulated pair diffusivity, v11 realisations 27-50.
v11 network: BC tunnel (TUN_BUF 1.5), M14 shift +3.0, H 10 m, point source, LAM 6 (out/concept_campaign/v11_choices.json); openings delta from each run's qc."""
import os, sys, json, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
sys.argv = ['x']; exec(open('perc_v9.py').read().split("if __name__")[0])
CH = json.load(open(f'{OUT}/v11_choices.json')); CAL = CH['calibration']
V11ENV = dict(BC='tunnel', TUN_BUF='1.5', M14_SHIFT=str(CAL['M14_SHIFT']), RATE_FAC=str(20 / CAL['H']), LINE=str(CAL['LINE']), LAM=str(CH['v11_lam']), OPEN_MODE='patch', DSCALE='1', HS1Z='')
os.environ.update(V11ENV); assert 'sitesec' not in sys.modules
TAG = '_v11_test'
def run(sd):
    import sitesec as SS, analyse_v7 as V
    assert SS.BC == 'tunnel'
    X = pickle.load(open(f'{OUT}/site{TAG}_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool); si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes)
    ks = [k for k, u in zip(V.K, V.U) if u]; pairs = [(int(net.wells[k[0]]), int(net.wells[k[1]])) for k in ks]; ju = [j for j, u in enumerate(V.U) if u]
    def pb(bz):
        b, _ = SS.insitu(S, bz); T = np.log10(b ** 3 / (12 * m.fluid.mu)); T = np.where(bh, T.max() + 5, T); return pair_bottleneck(T, si, sj, n, pairs)
    B0 = pb(S['bz']); rows = []
    for h in SS.ORDER:
        B = pb(SS.v8_apply(S, dl, 'real', upto=h)); dD = V.arr({sd: X}, [sd], h, 1)[0]
        for q, k in enumerate(ks): rows.append(dict(seed=sd, state=h, pair=f'{k[0]}-{k[1]}', dB=B[q] - B0[q], dD=dD[ju[q]]))
    return rows
if __name__ == '__main__':
    from multiprocessing import Pool
    f = f'{OUT}/v11_bottleneck_vs_D.csv'; assert not os.path.exists(f)
    with Pool(2) as P: R = [r for rows in P.map(run, range(27, 51)) for r in rows]
    pd.DataFrame(R).to_csv(f, index=False); print(len(R))
