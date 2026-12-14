"""Verification of pipe3d against exact solutions (DESCRIPTIVE). Usage: python3 verify_pipe3d.py"""
import numpy as np, time, json
from pipe3d import Network
box = [0, 10, 0, 8, 0, 6]; L, W, Hh = 10, 8, 6; T = 1e-6; out = {}
# 1 single fracture y = 4 spanning the box: Q = T * Lz * dh / Lx
for h in (2.0, 1.0):
    net = Network([[5, 4, 3]], [[0, 1, 0]], [50], [T], box, h).build(); _, Q = net.solve({0: 1.0, 1: 0.0})
    ex = T * Hh * 1.0 / L; out[f'single_h{h}'] = (Q[0], ex, Q[0] / ex - 1); print('single', h, Q[0], ex, Q[0] / ex - 1)
# 2 orthogonal grid: 3 planes normal y, 2 normal z, 4 normal x (no flow along them): Q = T*(ny*Lz + nz*Ly)*dh/Lx
C, Nn = [], []
for y in (1.5, 4.0, 6.5): C.append([5, y, 3]); Nn.append([0, 1, 0])
for z in (2.0, 4.0): C.append([5, 4, z]); Nn.append([0, 0, 1])
for x in (2.0, 4.5, 7.0, 8.5): C.append([x, 4, 3]); Nn.append([1, 0, 0])
for h in (2.0, 1.0, 0.5):
    t0 = time.time(); net = Network(C, Nn, [50] * len(C), [T] * len(C), box, h).build(); _, Q = net.solve({0: 1.0, 1: 0.0})
    ex = T * (3 * Hh + 2 * W) / L; out[f'grid_h{h}'] = (Q[0], ex, Q[0] / ex - 1); print('grid', h, Q[0], ex, Q[0] / ex - 1, len(net.P), 'nodes', round(time.time() - t0, 2), 's')
# 3 grid with variable T per set (exact: sum T_i * width_i / L)
Tv = [1e-6] * 3 + [1e-8] * 2 + [1e-5] * 4
net = Network(C, Nn, [50] * len(C), Tv, box, 1.0).build(); _, Q = net.solve({0: 1.0, 1: 0.0}); ex = (3 * 1e-6 * Hh + 2 * 1e-8 * W) / L
out['grid_varT'] = (Q[0], ex, Q[0] / ex - 1); print('grid varT', Q[0], ex, Q[0] / ex - 1)
# 4 mass balance + convergence on a random disc network
rng = np.random.default_rng(1); n = 150
Cr = rng.uniform([0, 0, 0], [10, 8, 6], (n, 3)); Nr = rng.normal(size=(n, 3)); Rr = 1.5 * (1 + rng.pareto(2.0, n)); Rr = np.minimum(Rr, 8); Tr = 10 ** rng.normal(-7, 0.5, n)
for h in (0.8, 0.4):
    t0 = time.time(); net = Network(Cr, Nr, Rr, Tr, box, h).build(); hd, Q = net.solve({0: 1.0, 1: 0.0})
    out[f'random_h{h}'] = (Q[0], Q[1], net.nint, len(net.P)); print('random', h, 'Qin', Q[0], 'Qout', Q[1], 'balance', (Q[0] + Q[1]) / Q[0], 'intersections', net.nint, 'nodes', len(net.P), round(time.time() - t0, 1), 's')
json.dump(out, open('verify_pipe3d_result.json', 'w'), indent=1)
