"""Option 3 check (4 Dec 2026): Coulomb active set when slip on one fracture unclamps a neighbour into effective tension.
Fracture A (critically stressed) slips; fracture B, parallel and offset into A's unclamping lobe, starts with a small positive
effective normal stress (sn0 - p = 0.1 MPa), which A's slip removes. Correct solution: on every sliding element
|tau| = c + mu * max(sn - p, 0) at the FINAL stresses. Reports the worst residual on sliding elements and on sticking ones."""
import sys, os, importlib.util, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from dfnhm.geometry import Fractures, build_network
import dfnhm.mechanics as NEW

def net_of(lines, b0, L):
    lines = np.atleast_2d(np.asarray(lines, float)); n = len(lines)
    return build_network(Fractures(lines, np.full(n, b0), np.zeros(n, bool), np.zeros(n, bool), L))

def run(M, label):
    mech = M.FractureMechanics(height=np.inf)
    net = net_of([[30, 50, 70, 50], [55, 53, 85, 53]], 1e-4, 100.0)          # A, and B offset 3 m, overlapping A's right tip
    st = M.Stress2D.from_principal(40e6, 15e6, 30)
    dd = M.DDM(net, st, mech, [0, 1], 0.5)
    sn0, tau0 = dd.sn0, dd.tau0
    p = np.where(dd.el_fid == 0, 5e6, sn0 - 0.1e6)                          # A: as M1; B: 0.1 MPa effective normal stress
    Ds, S, ex = dd.solve(p, np.zeros(dd.N))
    sn = sn0 - dd.Cns @ Ds; tens = (dd.el_fid == 1) & (sn - p < 0)
    print(f'{label}: sliding {S.sum()}/{dd.N}; B elements in effective tension {tens.sum()}; '
          f'max |residual| sliding {np.abs(ex[S]).max():.3g} Pa; max excess sticking {ex[~S].max():.3g} Pa', getattr(dd, 'last_info', ''))

spec = importlib.util.spec_from_file_location('dfnhm.mechanics_old', sys.argv[1]) if len(sys.argv) > 1 else None
if spec:
    OLD = importlib.util.module_from_spec(spec); OLD.__package__ = 'dfnhm'; spec.loader.exec_module(OLD); run(OLD, 'before fix')
run(NEW, 'after fix ')
