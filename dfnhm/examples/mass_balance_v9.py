"""Option 2 (approved 4 Dec 2026): global mass balance of the v9 transient solver, per time step.
Backward Euler on the free nodes: Aff x + Cf (x - x_old)/dt = q. Check, independently of the solve:
  Q_in - Q_out - dS/dt = 0, with Q_out = sum over segments joining a free node to the p = 0 boundary of C_e * x_free,
  and dS/dt = sum_i C_i (x_i - x_i_old)/dt. Target: relative error < 1e-8 (pre-registered).
Cases: realisations 27, 35, 41 (v9 config), pre-stimulation and after HS1, constant-rate injection at each source interval
for 62 h on the v9-style log time grid. Floor: DFN_LMIN (default 0.01 m, as v9)."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CFG = json.load(open(os.path.join(HERE, 'v9_best_config.json')))
os.environ.update({**CFG['network_env'], **CFG['stimulation_env'], 'OPEN_MODE': 'patch'}); sys.argv = ['x']
sys.path[:0] = [HERE, os.path.dirname(HERE)]
import sitesec as SS
from dfnhm.model import LinearTransient, decade_grid
from dfnhm.flow import L_MIN

def check(S, bz, src, times):
    m = S['model']; net = m.net; b, s = SS.insitu(S, bz); sol = LinearTransient(m, b=b, s=s)
    T = b ** 3 / (12 * m.fluid.mu); Ce = T / np.maximum(net.seg_len, L_MIN)
    outer = np.zeros(len(net.nodes), bool); outer[net.outer_nodes] = True
    i, j = net.seg_i, net.seg_j; eb = outer[i] ^ outer[j]; fe = np.where(outer[i], j, i)[eb]          # free end of boundary segments
    pos = np.full(len(net.nodes), -1); pos[sol.free] = np.arange(len(sol.free))
    w = net.wells[src]; qv = np.zeros(len(sol.free)); qv[pos[w]] = 1.0
    x = np.zeros(len(sol.free)); worst = 0.0; Qo = Ss = 0.0
    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]; xo = x; x = sol.solve(dt, sol.Cf / dt * x + qv)
        Qo = np.sum(Ce[eb] * x[pos[fe]]); Ss = np.sum(sol.Cf * (x - xo)) / dt
        worst = max(worst, abs(1.0 - Qo - Ss))
    return worst, Qo, Ss

if __name__ == '__main__':
    times = decade_grid(1e-2, 62 * 3600, 8); rows = []
    for sd in (27, 35, 41):
        S = SS.setup(sd); dl, _ = SS.v8_solve(S)
        for state, bz in (('pre', S['bz']), ('post_HS1', SS.v8_apply(S, dl, 'real', upto='HS1'))):
            for src in SS.SRC:
                e, Qo, Ss = check(S, bz, src, times); rows.append((sd, state, src, e, Qo, Ss))
                print(f'seed {sd} {state:8s} {src}: max |rel. error| {e:.1e}; at 62 h outflow {Qo:.3f}, storage {Ss:.3f} of Q_in', flush=True)
    E = np.array([r[3] for r in rows])
    print(f'L_MIN {L_MIN} m; {len(rows)} cases, {len(times) - 1} steps each; worst relative mass-balance error {E.max():.1e}; '
          f'median {np.median(E):.1e}; target < 1e-8: {"PASS" if E.max() < 1e-8 else "FAIL"}')
