"""Benchmarks of the dfnhm flow and geomechanics solvers against analytical / semi-analytical solutions.
Run: python benchmarks/benchmark.py   (writes benchmarks/benchmark_results.png and .json)"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import numpy as np
from scipy.special import erfc, exp1
from scipy.integrate import quad
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from dfnhm.geometry import Fractures, build_network
from dfnhm.mechanics import Stress2D, FractureMechanics, DDM, dd_influence, barton_bandis, isolated_slip
from dfnhm.model import HMModel, simulate, crosshole_test, pulse_test
from dfnhm.analysis import cbp_pulse

OUT = os.path.dirname(os.path.abspath(__file__)); RES = {}
MU, RHOG = 1e-3, 9810.0

def net_of(lines, b0, L, **kw):
    lines = np.atleast_2d(np.asarray(lines, float)); n = len(lines)
    fr = Fractures(lines, np.full(n, b0), np.zeros(n, bool), np.zeros(n, bool), L)
    return build_network(fr, **kw)

def err(a, b): a, b = np.asarray(a), np.asarray(b); return float(np.max(np.abs(a - b)) / np.max(np.abs(b)))

fig, axs = plt.subplots(3, 3, figsize=(16, 14), layout='constrained')
NUM, AN = dict(color='#257de0', ms=5), dict(color='k', lw=1.5)

# ---------- F1: 1D transient constant-rate injection in a single fracture (erfc solution)
b0 = 1e-4; L = 400.0
net = net_of([0, 200, L, 200], b0, L, wells={'I': (200, 200), 'O2': (202, 200), 'O10': (210, 200), 'O30': (230, 200)}, refine=0.25)
m = HMModel(net, Stress2D(0, 0), p0=0.0)
Q = 1e-6; t = np.r_[0, np.geomspace(1e-2, 2e3, 90)]
r = crosshole_test(m, 'I', ['O2', 'O10', 'O30'], Q, t)
Tp = b0 ** 3 / (12 * MU); S = 1 / m.mech.Kni + b0 * m.fluid.c_w; D = Tp / S
an1 = lambda x, tt: Q / 2 / Tp * (2 * np.sqrt(D * tt / np.pi) * np.exp(-x ** 2 / (4 * D * tt)) - x * erfc(x / (2 * np.sqrt(D * tt))))
a = axs[0, 0]; e = []
for k, x in (('O2', 2), ('O10', 10), ('O30', 30)):
    y = r['dp_obs'][k][1:]; ya = an1(x, t[1:]); ok = ya > 1e-3 * ya.max()
    a.loglog(t[1:][::3], y[::3] / 1e3, 'o', **NUM); a.loglog(t[1:], ya / 1e3, **AN)
    e.append(err(y[ok][-30:], ya[ok][-30:])); a.text(t[-1] * 1.1, ya[-1] / 1e3, f'{x} m', fontsize=8, va='center')
RES['F1_1D_transient_max_rel_err_late'] = max(e)
a.set_xlabel('time (s)'); a.set_ylabel('Δp (kPa)'); a.set_xlim(1e-2, 6e3); a.set_ylim(1e-3, 1e3)
a.set_title(f'F1  1D constant-rate injection, single fracture\n    vs analytical erfc solution (max late-time error {100*max(e):.1f}%)', loc='left', fontsize=10)

# ---------- F2/F3: dense square lattice of identical fractures = 2D continuum -> Thiem, Theis
sp, Lg = 1.0, 120.0; c0 = Lg / 2
xs = np.arange(sp / 2, Lg, sp)
lines = [[x, 0, x, Lg] for x in xs] + [[0, y, Lg, y] for y in xs]
wpos = (xs[len(xs) // 2], xs[len(xs) // 2])
obs = {f'O{d}': (wpos[0] + d, wpos[1]) for d in (3, 6, 12)}
netL = net_of(lines, b0, Lg, wells={'I': wpos, **obs})
mL = HMModel(netL, Stress2D(0, 0), p0=0.0)
Teq = Tp / sp                       # transmissivity of the equivalent continuum [m^3/(Pa s) per m]
Seq = 2 * S / sp                    # storage per unit area (two fracture sets, length/area = 1/sp each)
Deq = Teq / Seq
tt = np.r_[0, np.geomspace(1, 3e4, 80)]
rL = crosshole_test(mL, 'I', list(obs), Q, tt)
a = axs[0, 1]; e = []
for k, (x, y) in obs.items():
    d = x - wpos[0]; yn = rL['dp_obs'][k][1:]; ya = Q / (4 * np.pi * Teq) * exp1(d ** 2 / (4 * Deq * tt[1:]))
    a.loglog(tt[1:][::3], yn[::3] / 1e3, 'o', **NUM); a.loglog(tt[1:], ya / 1e3, **AN)
    tmax = (wpos[0] - d) ** 2 / (4 * Deq) * 0.5          # before the boundary at ~60 m is felt
    ok = (tt[1:] > 20 * d ** 2 / (4 * Deq) * 0.05) & (tt[1:] < max(tmax, 1)); e.append(err(yn[ok], ya[ok]))
    a.text(tt[-1] * 1.1, yn[-1] / 1e3, f'r = {d:.0f} m', fontsize=8, va='center')
RES['F2_Theis_lattice_max_rel_err'] = max(e)
a.set_xlabel('time (s)'); a.set_ylabel('Δp (kPa)'); a.set_xlim(1, 1e5); a.set_ylim(1e-3, 1e2)
a.set_title(f'F2  Constant-rate test on a dense fracture lattice\n    vs Theis with equivalent T, S (max error {100*max(e):.1f}% before boundary)', loc='left', fontsize=10)
# steady Thiem: centre at Dirichlet-free node, outer boundary p = 0 on the square (radius ~ equivalent circle)
from dfnhm.flow import solve
Tseg = np.full(len(netL.seg_i), Tp); q = np.zeros(len(netL.nodes)); q[netL.wells['I']] = Q
pS, _ = solve(netL, Tseg, netL.outer_nodes, np.zeros(len(netL.outer_nodes)), q)
R_eq = 1.08 * c0                     # equivalent circle of a square (Thiem with square boundary, ~ L/2 * 1.08)
rr = np.hypot(*(netL.nodes - np.array(wpos)).T); sel = (rr > 2) & (rr < 40) & (np.abs(netL.nodes[:, 1] - wpos[1]) < 1e-6)
a = axs[0, 2]; o = np.argsort(rr[sel])
a.semilogx(rr[sel][o], pS[sel][o] / 1e3, 'o', **NUM)
rg = np.geomspace(2, 40, 50); th = Q / (2 * np.pi * Teq) * np.log(R_eq / rg); a.semilogx(rg, th / 1e3, **AN)
RES['F3_Thiem_max_rel_err'] = err(pS[sel][o], Q / (2 * np.pi * Teq) * np.log(R_eq / rr[sel][o]))
a.set_xlabel('distance r (m)'); a.set_ylabel('steady Δp (kPa)')
a.set_title(f'F3  Steady radial flow on the lattice vs Thiem\n    (square boundary, R_eq = 1.08 L/2; max error {100*RES["F3_Thiem_max_rel_err"]:.1f}%)', loc='left', fontsize=10)

# ---------- F4: pulse test vs Cooper-Bredehoeft-Papadopulos (lattice; Peaceman radius 0.2 sp)
Cwb = 2e-9
tp = np.geomspace(1e-2, 3e5, 140)
tq, hq = pulse_test(mL, 'I', dp0=1e5, C_wb=Cwb, times=tp)
C_eff = Cwb + 2 * S * sp          # test-system storage + fracture storage lumped at the well node
han = cbp_pulse(tq, Teq, Seq, C_eff, r_w=0.2 * sp)
a = axs[1, 0]; a.semilogx(tq[::4], hq[::4], 'o', **NUM); a.set_xlim(0.5, 3e5); a.semilogx(tq, han, **AN)
ok = (tq >= 1.0) & (han > 0.02); RES['F4_pulse_CBP_max_abs_err'] = float(np.max(np.abs(hq[ok] - han[ok])))
a.set_xlabel('time (s)'); a.set_ylabel('normalised well pressure')
a.set_title(f'F4  Pulse test on the lattice vs Cooper–Bredehoeft–Papadopulos\n    (r_w = 0.2 × spacing, lumped node storage; max abs. error {RES["F4_pulse_CBP_max_abs_err"]:.3f})', loc='left', fontsize=10)

# ---------- F5: coupled HM steady injection in a deformable fracture (semi-analytical integral of the cubic law)
L5, sn = 100.0, 10e6; mech = FractureMechanics(Kni=20e9)
a = axs[1, 1]; e = []
pins = np.array([2, 4, 6, 8, 9.5]) * 1e6
net5 = net_of([0, 50, L5, 50], b0, L5, wells={'I': (50, 50)}, refine=0.5)
qs, qa = [], []
for pin in pins:
    m5 = HMModel(net5, Stress2D(0, sn), mech, p0=0.0)
    ts = np.r_[0, np.geomspace(1, 1e8, 60)]
    res = simulate(m5, ts, 'I', 'pressure', lambda tt_, p_=pin: p_, coupled=True, tol_p=1.0)
    qs.append(res['Q'][-1])
    bfun = lambda p: barton_bandis(np.array([b0]), np.array([max(sn - p, 0.0)]), mech)[0][0]
    qa.append(2 * quad(lambda p: bfun(p) ** 3, 0.0, pin)[0] / (12 * MU * (L5 / 2)))
qs, qa = np.array(qs), np.array(qa)
a.plot(pins / 1e6, qs * 1e9, 'o', **NUM, label='dfnhm (coupled, steady)')
pp = np.linspace(0.5e6, 9.8e6, 40)
a.plot(pp / 1e6, [2 * quad(lambda p: barton_bandis(np.array([b0]), np.array([max(sn - p, 0.0)]), mech)[0][0] ** 3, 0, x)[0] / (12 * MU * L5 / 2) * 1e9 for x in pp], **AN, label='∫ b(p)³ dp / (12 μ L)')
a.plot(pp / 1e6, 2 * barton_bandis(np.array([b0]), np.array([sn]), mech)[0][0] ** 3 * pp / (12 * MU * L5 / 2) * 1e9, color='0.6', ls='--', lw=1, label='rigid fracture')
RES['F5_coupled_steady_max_rel_err'] = err(qs, qa)
a.set_xlabel('injection overpressure (MPa), σn = 10 MPa'); a.set_ylabel('steady injection rate (10⁻⁹ m²/s)'); a.legend(fontsize=8)
a.set_title(f'F5  Coupled HM: steady injection into a Barton–Bandis fracture\n    vs semi-analytical integral (max error {100*RES["F5_coupled_steady_max_rel_err"]:.2f}%)', loc='left', fontsize=10)

# ---------- M1: DDM slip profile of an isolated shear crack vs elliptical analytical solution
mechP = FractureMechanics(height=np.inf)
a = axs[1, 2]; G, nu = mechP.G, mechP.nu
for NE, col in ((20, '#9b59b6'), (80, '#257de0')):
    netM = net_of([30, 50, 70, 50], b0, 100.0)
    st = Stress2D.from_principal(40e6, 15e6, 30); dd = DDM(netM, st, mechP, [0], 40.0 / NE)
    Ds, _, _ = dd.solve(np.full(dd.N, 5e6), np.zeros(dd.N))
    sn0, tau0 = st.resolve(netM.tangent, netM.normal)
    dtau = abs(tau0[0]) - mechP.friction * (sn0[0] - 5e6)
    x = (dd.c[:, 0] - 50.0); ua = 2 * (1 - nu) * dtau / G * np.sqrt(np.maximum(20.0 ** 2 - x ** 2, 0))
    a.plot(x, np.abs(Ds) * 1e3, 'o', ms=3.5, color=col, label=f'DDM, {dd.N} elements')
    if NE == 80:
        xa = np.linspace(-20, 20, 400); a.plot(xa, 2 * (1 - nu) * dtau / G * np.sqrt(20.0 ** 2 - xa ** 2) * 1e3, **AN, label='elliptical (Pollard & Segall)')
        inner = np.abs(x) < 16; RES['M1_DDM_slip_profile_max_rel_err_inner80pct'] = err(np.abs(Ds)[inner], ua[inner])
        RES['M1_DDM_mean_slip_rel_err'] = abs(np.abs(Ds).mean() - np.pi * (1 - nu) * dtau * 20 / (2 * G)) / (np.pi * (1 - nu) * dtau * 20 / (2 * G))
a.set_xlabel('position along crack (m)'); a.set_ylabel('slip (mm)'); a.legend(fontsize=8)
a.set_title(f'M1  Slip profile of a frictional shear crack\n    (inner 80%: max error {100*RES["M1_DDM_slip_profile_max_rel_err_inner80pct"]:.1f}%; mean slip {100*RES["M1_DDM_mean_slip_rel_err"]:.1f}%)', loc='left', fontsize=10)

# ---------- M2/M3: stress change around a shear crack (constant-DD superposition) vs Westergaard solution
a_c, dt_ = 10.0, 1e6
ne = 400; xe = np.linspace(-a_c, a_c, ne + 1); xc = 0.5 * (xe[1:] + xe[:-1]); ae = np.full(ne, a_c / ne)
Dsrc = 2 * (1 - nu) * dt_ / G * np.sqrt(a_c ** 2 - xc ** 2)          # analytical slip for stress drop dt_
cs = np.c_[xc, np.zeros(ne)]; ts = np.tile([1.0, 0.0], (ne, 1)); ns = np.tile([0.0, 1.0], (ne, 1))
def westergaard(x, y):     # stress CHANGE (tension +) from a mode-II crack relieving dt_ (Westergaard function Z = dt_(z/sqrt(z^2-a^2) - 1))
    z = x + 1j * y; sq = np.sqrt(z - a_c) * np.sqrt(z + a_c)
    Z = dt_ * (z / sq - 1); Zp = dt_ * (-a_c ** 2 / sq ** 3)
    sxx = 2 * Z.imag + y * Zp.real; syy = -y * Zp.real; sxy = Z.real - y * Zp.imag
    return sxx, syy, sxy
def ddm_at(x, y):
    cr = np.c_[x, y]; tr = np.tile([1.0, 0.0], (len(x), 1)); nr = np.tile([0.0, 1.0], (len(x), 1)); ar = np.full(len(x), 0.01)
    Css, Cns = dd_influence(cr, tr, nr, ar, cs, ts, ns, ae, G, nu, np.inf)
    return Css @ Dsrc, Cns @ Dsrc          # shear, normal (tension +) on horizontal receiver planes
# M2: along the extension of the crack plane (shear stress concentration)
xl = np.linspace(10.5, 40, 60); sh, _ = ddm_at(xl, np.zeros_like(xl)); _, _, sxy = westergaard(xl, np.zeros_like(xl))
sgn = np.sign(np.dot(sh, sxy)); sh = sgn * sh
a = axs[2, 0]; a.plot(xl, sh / 1e6, 'o', **NUM, label='dfnhm stress transfer (constant DD)'); a.plot(xl, sxy / 1e6, **AN, label='Westergaard / Pollard & Segall')
RES['M2_shear_on_extension_max_rel_err'] = err(sh[xl > 11], sxy[xl > 11])
a.set_xlabel('distance from crack centre along its plane (m); tip at 10 m'); a.set_ylabel('Δτ (MPa)'); a.legend(fontsize=8)
a.set_title(f'M2  Shear-stress change on the crack extension\n    (max error beyond 1 m from tip {100*RES["M2_shear_on_extension_max_rel_err"]:.1f}%)', loc='left', fontsize=10)
# M3: normal-stress change on planes parallel to the crack, offset by 3 m (compression / unclamping lobes)
xo = np.linspace(-30, 30, 121); yo = np.full_like(xo, 3.0)
_, nrm = ddm_at(xo, yo); _, syy, _ = westergaard(xo, yo); nrm = sgn * nrm
a = axs[2, 1]; a.plot(xo, -nrm / 1e6, 'o', **NUM, label='dfnhm (compression +)'); a.plot(xo, -syy / 1e6, **AN, label='Westergaard (compression +)')
RES['M3_normal_offset3m_max_rel_err'] = err(nrm, syy)
a.set_xlabel('position along a parallel plane 3 m from the crack (m)'); a.set_ylabel('Δσn (MPa)'); a.legend(fontsize=8)
a.set_title(f'M3  Normal-stress change on a parallel plane (offset 3 m)\n    (max error {100*RES["M3_normal_offset3m_max_rel_err"]:.1f}% of peak)', loc='left', fontsize=10)

# ---------- M4: Barton-Bandis closure and tangent compliance vs closed form / finite difference
mechB = FractureMechanics(); sg = np.geomspace(1e5, 3e7, 60); bb, comp = barton_bandis(np.full(sg.size, b0), sg, mechB)
Vm = mechB.Vm_frac * b0; b_an = b0 - Vm * sg / (mechB.Kni * Vm + sg)
fd = -np.gradient(b_an, sg)
a = axs[2, 2]; a.loglog(sg / 1e6, bb * 1e6, 'o', **NUM, label='aperture (dfnhm)'); a.loglog(sg / 1e6, b_an * 1e6, **AN, label='closed form')
a2 = a.twinx(); a2.loglog(sg / 1e6, comp * 1e12, 's', color='#f47230', ms=4, label='compliance 1/Kn (dfnhm)'); a2.loglog(sg / 1e6, fd * 1e12, color='#f47230', lw=1, label='−db/dσ (finite diff.)')
a2.set_ylabel('normal compliance (µm/MPa)', color='#f47230')
RES['M4_BB_aperture_max_rel_err'] = err(bb, b_an); RES['M4_BB_compliance_max_rel_err'] = err(comp[2:-2], fd[2:-2])
a.set_xlabel('effective normal stress (MPa)'); a.set_ylabel('hydraulic aperture (µm)'); a.legend(fontsize=8, loc='lower left'); a2.legend(fontsize=8, loc='upper right')
a.set_title(f'M4  Barton–Bandis closure and compliance\n    (errors {100*RES["M4_BB_aperture_max_rel_err"]:.1e}% and {100*RES["M4_BB_compliance_max_rel_err"]:.2f}%)', loc='left', fontsize=10)

for a in axs.flat:
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
fig.suptitle('dfnhm benchmarks: flow (F1–F5) and geomechanics (M1–M4); dots = dfnhm, lines = analytical / semi-analytical', fontsize=12.5)
fig.savefig(os.path.join(OUT, 'benchmark_results.png'), dpi=140)
json.dump(RES, open(os.path.join(OUT, 'benchmark_results.json'), 'w'), indent=1)
for k, v in RES.items(): print(f'{k:45s} {v:.4g}')
