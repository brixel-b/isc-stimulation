"""Verification suite for dfnhm.  Run:  python tests/test_dfnhm.py"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import numpy as np
from scipy.special import erfc, exp1

from dfnhm.geometry import (DFNSpec, Fractures, generate, build_network, find_intersections)
from dfnhm.mechanics import Stress2D, FractureMechanics, DDM, barton_bandis, isolated_slip
from dfnhm.model import HMModel, simulate, crosshole_test
from dfnhm.flow import solve, nodal_sum
from dfnhm.analysis import fit_grf, cooper_jacob

OK = True


def check(name, got, exp, rtol):
    global OK
    good = bool(np.isclose(got, exp, rtol=rtol))
    OK &= good
    print(f"{'PASS' if good else 'FAIL'}  {name:48s} {got: .5e}  vs  {exp: .5e}")


def single(xy, b0=1e-4, L=100.0, **kw):
    fr = Fractures(np.atleast_2d(np.asarray(xy, float)), np.full(len(np.atleast_2d(xy)), b0),
                   np.zeros(len(np.atleast_2d(xy)), bool), np.zeros(len(np.atleast_2d(xy)), bool), L)
    return build_network(fr, **kw)


# 1. intersections: grid binning == brute force
fr = generate(DFNSpec(L=20, n_fractures=400, lmin=0.5, lmax=20, seed=5))
fi, *_ = find_intersections(fr.xy, 20)
xy = fr.xy; brute = 0
for i in range(len(xy)):
    p1, d1 = xy[i, :2], xy[i, 2:] - xy[i, :2]
    p3, d2 = xy[i+1:, :2], xy[i+1:, 2:] - xy[i+1:, :2]
    cr = d1[0]*d2[:, 1] - d1[1]*d2[:, 0]; dp = p3 - p1
    t = (dp[:, 0]*d2[:, 1] - dp[:, 1]*d2[:, 0])/cr; u = (dp[:, 0]*d1[1] - dp[:, 1]*d1[0])/cr
    brute += ((t >= 0) & (t <= 1) & (u >= 0) & (u <= 1)).sum()
check("intersections: grid vs brute force", len(fi), brute, 0)

# 2. steady cubic law on a through-going fracture
L, b0, mu = 100.0, 1e-4, 1e-3
net = single([0, 50, L, 50], b0, L)
T = np.full(len(net.seg_i), b0**3 / (12 * mu))
p, out = solve(net, T, np.r_[net.side['left'], net.side['right']], np.r_[1e3, 0.0])
check("steady flux = b^3/(12 mu) dp/L", out[net.side['left']].sum(), b0**3/(12*mu)*1e3/L, 1e-10)

# 3. Barton-Bandis closure inside the model
m = HMModel(net, Stress2D(0, 20e6), p0=5e6)
b, s = m.ambient_state()
Vm = 0.9 * b0; sig = 15e6
check("Barton-Bandis aperture", b.mean(), b0 - Vm*sig/(m.mech.Kni*Vm + sig), 1e-10)
check("BB tangent compliance 1/Kn", s.mean() - b.mean()*m.fluid.c_w,
      (1 - (b0 - b.mean())/Vm)**2/m.mech.Kni, 1e-8)

# 4. DDM vs analytical mean slip of an isolated crack (error ~ 1/N)
net = single([30, 40, 70, 60], b0, L)
st = Stress2D.from_principal(40e6, 15e6, 0); mech = FractureMechanics()
d = DDM(net, st, mech, [0], 0.5)
Ds, _, _ = d.solve(np.full(d.N, 5e6), np.zeros(d.N))
sn, tau = st.resolve(net.tangent, net.normal)
u, _ = isolated_slip(net.fr.length/2, sn, tau, 5e6, 0.0, mech)
check(f"DDM mean slip vs elastic crack (N={d.N})", np.abs(Ds).mean(), u[0], 2.0/d.N)

# 5. transient 1D: constant-rate injection into an infinite fracture
L = 200.0
net = single([0, 100, L, 100], b0, L, wells={'I': (100, 100), 'O': (105, 100)}, refine=0.2)
m = HMModel(net, Stress2D(0, 0), p0=0.0)
Q = 1e-6; t = np.r_[0, np.geomspace(1e-3, 200, 120)]
r = crosshole_test(m, 'I', ['O'], Q, t)
Tp = b0**3/(12*mu); S = 1/m.mech.Kni + b0*m.fluid.c_w; D = Tp/S
an = lambda x, tt: Q/2/Tp*(2*np.sqrt(D*tt/np.pi)*np.exp(-x**2/(4*D*tt)) - x*erfc(x/(2*np.sqrt(D*tt))))
check("1D transient, observation at 5 m, t=200 s", r['dp_obs']['O'][-1], an(5, t[-1]), 0.02)
check("1D transient, injection node, t=200 s", r['dp_well'][-1], an(0, t[-1]), 0.02)

# 6. mass balance of a coupled, transient stimulation (dilatant storage included)
fr = generate(DFNSpec(L=30, p_target=8, lmin=1, lmax=30, aperture_mode='lognormal',
                      b_ref=5e-5, seed=2))
net = build_network(fr, wells={'I': (15, 15)}, refine=1.0)
m = HMModel(net, Stress2D.from_principal(13e6, 9e6, 30), p0=0.5e6)
tt = np.r_[0, np.geomspace(1, 600, 25)]
res = simulate(m, tt, 'I', 'rate', lambda t: 2e-6, coupled=True)
dt = np.diff(tt)
inj = 2e-6 * dt.sum()
bal = inj - (res['Q_boundary'][1:] * dt).sum() - np.diff(res['stored_volume']).sum()
check("coupled mass balance (in - out - dV)/in", bal / inj + 1.0, 1.0, 1e-5)

# 7. GRF and Cooper-Jacob recover Theis parameters
Tt, St, Qt, rr, rg = 1e-7, 1e-6, 1e-5, 5.0, 9810.0
ti = np.geomspace(1, 1e5, 80)
dp = Qt/(4*np.pi*Tt)*exp1(rr**2*St/(4*Tt*ti))*rg
g = fit_grf(ti, dp, rr); c = cooper_jacob(ti, dp, rr, Qt, rg)
check("GRF flow dimension (Theis)", g['n'], 2.0, 1e-4)
check("GRF diffusivity (Theis)", g['D'], Tt/St, 1e-4)
check("Cooper-Jacob T (Theis)", c['T'], Tt, 0.05)

print("\nALL PASS" if OK else "\nSOME CHECKS FAILED")
sys.exit(0 if OK else 1)
