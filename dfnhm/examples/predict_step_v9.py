"""POST-HOC (pre-registered 6 Dec 2026, log rev 281): pre-stimulation predictors of the network step of each stimulation, v9 held-out seeds 27-50."""
import os, sys, glob, re, pickle, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
os.environ.update(dict(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', FIT_WINDOWS='1', TAPER_R='0', SEG_RULES='1', BC='edge', MATCH_SRC_DP='0',
                       FIT_PROTO='v13', TSTRUCT='m14', DSCALE='1', HS1Z='', M14_SHIFT='4.0', RATE_FAC='4.0', LINE='1', LAM='5', OPEN_MODE='patch', TAG='_pred'))
sys.argv = ['predict_step_v9.py']
import sitesec as SS, analyse_v7 as V
from dfnhm.model import LinearTransient, decade_grid
_sr = [int(a) for a in os.environ.get('PSEEDS', '27-50').split('-')]; SEEDS = range(_sr[0], _sr[-1] + 1)
OUT = 'out/concept_campaign'; R_NEAR = 1.5; THR = 0.01
X = {int(re.findall(r"_(\d+)\.pkl", f)[0]): pickle.load(open(f, "rb")) for f in glob.glob(f"{OUT}/site_v9_test_parts/patch_[0-9]*.pkl")}
K, U, O = V.K, V.U, V.ORDER
def flows(S):
    m = S['model']; net = m.net; b, st = SS.insitu(S, S['bz']); T = b ** 3 / (12 * m.fluid.mu); C = T / np.maximum(net.seg_len, 1e-6)
    sol = LinearTransient(m, b=b, s=st); F = {}
    for src, (nm, q0, q1, dur) in SS.SRC.items():
        Q = q0 * SS.PD.MLMIN / SS.cc.H; t = decade_grid(1.0, dur, 12); x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q; vol = np.zeros(len(T))
        for k in range(1, len(t)):
            dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + qv); p = np.zeros(len(net.nodes)); p[sol.free] = x
            vol += dt * np.abs(C * (p[net.seg_i] - p[net.seg_j]))
        F[src] = vol / (Q * t[-1])
    return F
rows = []
for sd in SEEDS:
    S = SS.setup(sd); net = S['model'].net; F = flows(S); bh = np.asarray(S['bh'], bool)
    qmax = np.max(np.vstack(list(F.values())), 0); bb = (qmax >= THR) & ~bh
    mid = 0.5 * (net.nodes[net.seg_i] + net.nodes[net.seg_j])
    r = X[sd]; T0 = r['ivT0']; L0 = r['links0']
    D = np.array([[0] + [np.nanmean(V.arr(X, [sd], h, 1)[0, U]) for h in O]])[0]; Sm = np.array([[0] + [np.nanmean(V.arr(X, [sd], h, 2)[0, U]) for h in O]])[0]
    for j, h in enumerate(O):
        iv = SS.INJ[h]; p0 = SS.XY[iv]; d = np.hypot(*(mid - p0).T)
        near = [k for k in SS.XY if k != iv and np.hypot(*(SS.XY[k] - p0)) <= 10.0]
        dd = [np.log10(L0[k][1]) for k in L0 if k[0] in near and k[1] in near and L0[k][0] and L0[k][1] > 0]
        others = [s for s in F if s != iv]; patch = (d <= R_NEAR) & ~bh
        rows.append(dict(seed=sd, hs=h, step_D=D[j + 1] - D[j], step_S=Sm[j + 1] - Sm[j], P1=np.log10(T0[iv]) if T0 and iv in T0 else np.nan,
                         P2=np.mean(dd) if dd else np.nan, n_P2=len(dd), P4=float(d[bb].min()) if bb.any() else np.nan,
                         P5=float(np.max(np.vstack([F[s] for s in others])[:, patch])) if patch.any() and others else np.nan))
    print(sd, flush=True)
P = pd.DataFrame(rows)
z = lambda c: P.groupby('seed')[c].transform(lambda v: (v - v.mean())/v.std())
P['P3'] = z('P2') - z('P1')
P.to_csv(f'{OUT}/v9_predict_step{os.environ.get("SUF", "")}.csv', index=False)
