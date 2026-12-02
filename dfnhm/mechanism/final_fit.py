"""Final single-fracture fit: one dominant flowing fracture per monitoring interval, actual interval lengths (Brixel 2020b),
zero-stress opening increment delta (= u tan psi) uniform across intervals, Barton-Bandis closure at the C2 / C4 jacking
pressures (Krietsch 2020 Table 1). Monte Carlo over pulse-test uncertainty (0.1 log, 1 sigma, k0 and k1 independent) and
initial normal stiffness Kni (log-uniform 5-80 GPa/m). Alternatives (measured slip, n_eff fractures, no closure) reported."""
import sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '..')
from scipy.optimize import minimize_scalar
from dfnhm.mechanics import FractureMechanics, barton_bandis, bb_invert
MU, RG, P0, SIG, NMC = 1e-3, 9810.0, 0.3e6, 0.10, 2000
tests = ['HS8', 'HS3', 'HS1', 'HS5', 'HS2', 'HS4']
BK = dict(HS8=(-17.15, -14.85), HS3=(-16.45, -14.61), HS1=(-16.47, -14.70), HS5=(-15.00, -13.95), HS2=(-14.28, -13.49), HS4=(-14.07, -13.27))
MON = dict(HS4=('INJ1.P4', 2.0, 4), HS5=('INJ1.P3', 3.0, 5), HS3=('INJ1.P2', 3.0, 4), HS2=('INJ1.P1', 7.0, 17), HS8=('INJ1.P5', 6.0, 5), HS1=('INJ2.P1', 12.5, 11))
PJ2 = dict(HS2=4.9, HS4=7.1, HS5=6.9, HS3=4.8, HS8=5.4, HS1=5.6); PJ4 = dict(HS2=4.9, HS4=6.8, HS5=7.75, HS3=4.7, HS8=5.2, HS1=3.9)
SLIP = dict(HS2=0.975, HS4=1.1, HS5=np.nan, HS3=1.25, HS8=0.5, HS1=0.755)            # mm, mid of Krietsch ranges
k0 = np.array([BK[t][0] for t in tests]); k1 = np.array([BK[t][1] for t in tests]); L = np.array([MON[t][1] for t in tests])
s2 = np.array([PJ2[t] for t in tests]) * 1e6 - P0; s4 = np.array([PJ4[t] for t in tests]) * 1e6 - P0
u_meas = np.array([SLIP[t] for t in tests]) * 1e-3; u_meas = np.where(np.isfinite(u_meas), u_meas, np.nanmean(u_meas))
b_of_k = lambda lk, n=1: (12 * 10 ** lk * L / n) ** (1 / 3)                      # one fracture carries T/n of the interval T
k_of_b = lambda b, n=1: np.log10(n * b ** 3 / (12 * L))

def predict(lk0, delta, mech, n=1):
    bz = bb_invert(b_of_k(lk0, n), s2, mech) + delta
    return k_of_b(barton_bandis(bz, s4, mech)[0], n)

def fit(lk0, lk1, mech, n=1, mode='uniform'):
    if mode == 'uniform':
        f = minimize_scalar(lambda d: np.sum((predict(lk0, d, mech, n) - lk1) ** 2), bounds=(1e-7, 1e-3), method='bounded'); d = f.x
    elif mode == 'slip':
        f = minimize_scalar(lambda p: np.sum((predict(lk0, u_meas * np.tan(np.radians(p)), mech, n) - lk1) ** 2), bounds=(0.05, 30), method='bounded'); d = u_meas * np.tan(np.radians(f.x))
    else:   # no closure: in-situ aperture gain directly
        f = minimize_scalar(lambda d: np.sum((k_of_b(b_of_k(lk0, n) + d, n) - lk1) ** 2), bounds=(1e-7, 1e-3), method='bounded'); d = f.x
    return d, np.sqrt(f.fun / len(lk0))

base = FractureMechanics()
summary = {}
for name, n, mode in (('main: 1 fracture, uniform opening', 1, 'uniform'), ('1 fracture, measured slip', 1, 'slip'),
                      ('n_eff = 2, uniform opening', 2, 'uniform'), ('1 fracture, no closure (additive)', 1, 'add')):
    d, rms = fit(k0, k1, base, n, mode)
    pred = predict(k0, d, base, n) if mode != 'add' else k_of_b(b_of_k(k0, n) + d, n)
    summary[name] = dict(rms=float(rms), slope=float(np.polyfit(k0, pred, 1)[0]),
                         delta_um=(float(d * 1e6) if np.isscalar(d) else [round(x * 1e6, 1) for x in d]))
    print(f"{name:36s} rms {rms:.2f} log | slope k1~k0 {summary[name]['slope']:.2f} (field 0.53) | opening {summary[name]['delta_um']} um")

# Monte Carlo for the main case
rng = np.random.default_rng(42); D, R, S, P = [], [], [], []
for _ in range(NMC):
    m = FractureMechanics(Kni=10 ** rng.uniform(np.log10(5e9), np.log10(8e10)))
    a0, a1 = k0 + rng.normal(0, SIG, 6), k1 + rng.normal(0, SIG, 6)
    d, rms = fit(a0, a1, m); D.append(d); R.append(rms); pr = predict(k0, d, m); P.append(pr); S.append(np.polyfit(k0, pr, 1)[0])
D, R, S, P = map(np.array, (D, R, S, P))
q = lambda x: [float(np.percentile(x, 16)), float(np.median(x)), float(np.percentile(x, 84))]
psi = np.degrees(np.arctan(D / 1e-3))
mc = dict(delta_um=q(D * 1e6), psi_deg_u1mm=q(psi), rms=q(R), slope=q(S))
print('MC main case (16/50/84%):', {k: [round(v, 2) for v in vals] for k, vals in mc.items()})
# deterministic main fit for the aperture panel
dM, _ = fit(k0, k1, base); bz0 = bb_invert(b_of_k(k0), s2, base); bz1 = bz0 + dM; b1p = barton_bandis(bz1, s4, base)[0]
json.dump(dict(summary=summary, mc=mc, per_interval=dict(zip(tests, [dict(L=float(l), b0_um=float(a * 1e6), b1_obs_um=float(b * 1e6), b1_pred_um=float(c * 1e6),
          bz0_um=float(e * 1e6), bz1_um=float(f * 1e6)) for l, a, b, c, e, f in zip(L, b_of_k(k0), b_of_k(k1), b1p, bz0, bz1)]))), open('final_fit.json', 'w'), indent=1)

# ------------------------------------------------------------------ figure
BLK, BLU, ORG, GRY = '#1a1a1a', '#257de0', '#f47230', '0.55'
fig, axs = plt.subplots(1, 3, figsize=(18, 5.8), layout='constrained', gridspec_kw=dict(width_ratios=[1.05, 1, 1]))
a = axs[0]; x = np.linspace(-17.8, -13.0, 10)
a.plot(x, x, color='0.8', lw=1); a.annotate('1:1', (-13.6, -13.6), xytext=(4, -12), textcoords='offset points', color='0.5', fontsize=9)
a.plot(x, 0.53 * x - 5.87, color=GRY, ls='--', lw=1.2, label='regression of pulse-test data: log k₁ = 0.53 log k₀ − 5.87')
lo, med, hi = np.percentile(P, [16, 50, 84], axis=0)
a.errorbar(k0 + 0.06, med, yerr=[med - lo, hi - med], fmt='s', color=BLU, mfc='white', mew=1.8, ms=8, capsize=3, label='model (median, 16–84%)')
a.errorbar(k0, k1, xerr=SIG, yerr=SIG, fmt='o', color=BLK, ms=8, capsize=3, label='pulse tests (±1σ = 0.1 log)')
for t, xx, yy in zip(tests, k0, k1): a.annotate(t, (xx, yy), xytext=(-30, 6), textcoords='offset points', fontsize=8.5)
a.set_xlabel('pre-stimulation log k₀ (m²)'); a.set_ylabel('post-stimulation log k₁ (m²)'); a.set_xlim(-17.6, -13.4); a.set_ylim(-15.6, -12.9)
a.legend(fontsize=8, loc='upper left')
a.set_title(f"a  One opening increment reproduces all six intervals\n    δ = {mc['delta_um'][1]:.0f} µm [{mc['delta_um'][0]:.0f}–{mc['delta_um'][2]:.0f}], misfit {mc['rms'][1]:.2f} log, slope {mc['slope'][1]:.2f} [{mc['slope'][0]:.2f}–{mc['slope'][2]:.2f}]", loc='left', fontsize=10.5)
a = axs[1]
kg = np.linspace(-17.6, -13.6, 60); sg2, sg4 = np.median(s2), np.median(s4)
def curve(dd, m, Lr):
    b0 = (12 * 10 ** kg * Lr) ** (1 / 3); b1 = barton_bandis(bb_invert(b0, sg2, m) + dd, sg4, m)[0]; return 3 * np.log10(b1 / b0)
for Lr, ls in ((2.0, '-'), (12.5, '--')):
    CC = np.array([curve(D[i], FractureMechanics(Kni=10 ** rng.uniform(np.log10(5e9), np.log10(8e10))), Lr) for i in range(0, NMC, 8)])
    a.fill_between(kg, *np.percentile(CC, [16, 84], axis=0), color=BLU, alpha=0.12, lw=0)
    a.plot(kg, np.median(CC, axis=0), color=BLU, lw=1.6, ls=ls, label=f'model curve, interval length {Lr:g} m (16–84% band)')
lo, med, hi = np.percentile(P, [16, 50, 84], axis=0)
a.errorbar(k0 + 0.06, med - k0, yerr=[med - lo, hi - med], fmt='s', color=BLU, mfc='white', mew=1.8, ms=8, capsize=3, label='model at each interval (own length and stresses)')
a.errorbar(k0, k1 - k0, xerr=SIG, yerr=SIG * np.sqrt(2), fmt='o', color=BLK, ms=8, capsize=3, label='pulse tests (±1σ)')
for t, xx, yy in zip(tests, k0, k1 - k0): a.annotate(t, (xx, yy), xytext=(-30, -14), textcoords='offset points', fontsize=8.5)
a.plot(kg, -0.47 * kg - 5.87, color=GRY, ls=':', lw=1.2, label='regression of pulse-test data: k₁/k₀ ∝ k₀^−0.47')
a.axhline(0, color='0.8', lw=1); a.set_xlabel('pre-stimulation log k₀ (m²)'); a.set_ylabel('log (k₁/k₀)')
a.legend(fontsize=7.5, loc='upper right'); a.set_ylim(-0.2, 3.6); a.set_xlim(-17.6, -13.6)
a.set_title('b  The inverse law follows from a near-constant opening\n    (k ∝ b³: the same opening multiplies tight fractures far more)', loc='left', fontsize=10.5)
a = axs[2]; xi = np.arange(6)
a.vlines(xi - 0.12, bz0 * 1e6, bz1 * 1e6, color=BLU, lw=6, alpha=0.25, label=f'opening at zero stress (+δ = {dM*1e6:.0f} µm)')
a.plot(xi - 0.12, bz0 * 1e6, '_', color=BLU, ms=14, mew=2); a.plot(xi - 0.12, bz1 * 1e6, '_', color=BLU, ms=14, mew=2)
e0 = np.array([b_of_k(k0 + s) for s in (-SIG, SIG)]) * 1e6; e1 = np.array([b_of_k(k1 + s) for s in (-SIG, SIG)]) * 1e6
a.errorbar(xi + 0.08, b_of_k(k0) * 1e6, yerr=[b_of_k(k0) * 1e6 - e0[0], e0[1] - b_of_k(k0) * 1e6], fmt='o', color=GRY, ms=7, capsize=3, label='in-situ aperture before (pulse test)')
a.errorbar(xi + 0.08, b_of_k(k1) * 1e6, yerr=[b_of_k(k1) * 1e6 - e1[0], e1[1] - b_of_k(k1) * 1e6], fmt='o', color=BLK, ms=7, capsize=3, label='in-situ aperture after (pulse test)')
a.plot(xi + 0.2, b1p * 1e6, 's', color=BLU, mfc='white', mew=1.8, ms=7, label='in-situ aperture after (model)')
a.set_xticks(xi); a.set_xticklabels([f"{t}\n{MON[t][0]}, {MON[t][1]:g} m" for t in tests], fontsize=8)
a.set_yscale('log'); a.set_ylabel('aperture (µm)'); a.legend(fontsize=8, loc='upper left')
for i, t in enumerate(tests):
    ret = (b1p[i] - b_of_k(k0)[i]) / dM
    a.annotate(f'{100*ret:.0f}%', (xi[i] + 0.2, b1p[i] * 1e6), xytext=(0, -26), textcoords='offset points', ha='center', fontsize=8, color=BLU)
a.text(0.99, 0.02, '% = share of δ retained in situ (model)', transform=a.transAxes, ha='right', fontsize=8, color=BLU)
a.set_title('c  Residual opening: stimulation leaves the walls mismatched by δ;\n    in-situ stress closes part of it, the rest raises k', loc='left', fontsize=10.5)
for a in axs:
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
fig.suptitle('Single-fracture model of the local permeability gains: one dominant flowing fracture per monitoring interval, uniform opening increment, Barton–Bandis closure at measured jacking pressures', fontsize=11.5)
fig.savefig('final_fit.png', dpi=140)
