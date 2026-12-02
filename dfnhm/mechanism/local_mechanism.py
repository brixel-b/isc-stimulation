"""Tasks 1-3: aperture increment per stimulated interval, its relation to slip / seismicity / jacking, and C2-C4 checks."""
import json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import spearmanr, pearsonr
MU, RG = 1e-3, 9810.0
tests = ['HS8', 'HS3', 'HS1', 'HS5', 'HS2', 'HS4']                         # order of increasing k0 (Brixel)
zone = dict(HS8='S1.0', HS3='S1.1', HS1='S1.3', HS5='S3.2', HS2='S1.2', HS4='S3.1')
# Brixel own pulse tests, digitised log10 k (m2) from the k0-k1 figure (1 m interval assumed for T)
BK = dict(HS8=(-17.15, -14.85), HS3=(-16.45, -14.61), HS1=(-16.47, -14.70), HS5=(-15.00, -13.95), HS2=(-14.28, -13.49), HS4=(-14.07, -13.27))
# Krietsch et al. (2020, Solid Earth 11, 1699) Table 1 (verified 2026-11-29)
L = dict(HS2=2.0, HS4=1.0, HS5=1.0, HS3=1.0, HS8=1.0, HS1=1.0)
KT0 = dict(HS2=2.5e-9, HS4=1.2e-7, HS5=1.2e-8, HS3=4.8e-10, HS8=2.8e-10, HS1=8.3e-11)
KT1 = dict(HS2=2.2e-7, HS4=1.2e-7, HS5=5.5e-8, HS3=2.3e-7, HS8=7.5e-8, HS1=1.5e-7)
INJ2 = dict(HS2=0.018, HS4=0.95, HS5=0.08, HS3=0.0028, HS8=0.0019, HS1=0.0006)    # L/min/MPa
INJ4 = dict(HS2=1.62, HS4=0.97, HS5=0.4, HS3=1.69, HS8=0.54, HS1=1.11)
PJ2 = dict(HS2=4.9, HS4=7.1, HS5=6.9, HS3=4.8, HS8=5.4, HS1=5.6)                   # MPa
PJ4 = dict(HS2=4.9, HS4=6.8, HS5=7.75, HS3=4.7, HS8=5.2, HS1=3.9)                  # HS5: mean of 7.4/8.1
PC3 = dict(HS2=5.53, HS4=7.51, HS5=8.85, HS3=5.13, HS8=5.94, HS1=5.97)             # Table 3: larger of the first- and last-step C3 pressures
SLIP = dict(HS2=(0.85, 1.1), HS4=(0.6, 1.6), HS5=(np.nan, np.nan), HS3=(1.1, 1.4), HS8=(0.2, 0.8), HS1=(0.7, 0.81))  # mm
NEV = dict(HS8=447, HS3=42, HS1=45, HS5=620, HS2=53, HS4=3094)                     # located events (Brixel figure)
import os
# monitoring intervals containing each stimulation interval (Brixel et al. 2020b, JGR SE, Table 1): length (m), OPTV fracture count
MON = dict(HS4=('INJ1.P4', 2.0, 4), HS5=('INJ1.P3', 3.0, 5), HS3=('INJ1.P2', 3.0, 4), HS2=('INJ1.P1', 7.0, 17), HS8=('INJ1.P5', 6.0, 5), HS1=('INJ2.P1', 12.5, 11))
MODE = os.environ.get('APERTURE_MODE', 'interval')     # 'interval' = one equivalent fracture per interval; 'perfrac' = T shared by the OPTV fractures
LB = {t: MON[t][1] for t in MON}; NF = {t: (MON[t][2] if MODE == 'perfrac' else 1) for t in MON}
SIG = 0.10            # 1-sigma uncertainty of log10 T (repeat-test noise ~ +/-0.15-0.2 at 2 sigma)
rng = np.random.default_rng(0); NMC = 20000
bT = lambda T: (12 * MU * np.asarray(T) / RG) ** (1 / 3)

def db_stats(T0, T1):
    s0 = 10 ** (np.log10(T0) + rng.normal(0, SIG, NMC)); s1 = 10 ** (np.log10(T1) + rng.normal(0, SIG, NMC))
    d = (bT(s1) - bT(s0)) * 1e6
    return float(np.median(d)), float(np.percentile(d, 16)), float(np.percentile(d, 84)), float(bT(T0) * 1e6), float(bT(T1) * 1e6)

rows = {}
for t in tests:
    Tb0 = 10 ** BK[t][0] * RG / MU * LB[t] / NF[t]; Tb1 = 10 ** BK[t][1] * RG / MU * LB[t] / NF[t]          # Brixel k -> T (actual interval length, per fracture if perfrac)
    rows[t] = dict(zone=zone[t], L=L[t], brixel=db_stats(Tb0, Tb1), krietsch=db_stats(KT0[t], KT1[t]),
                   gainB=Tb1 / Tb0, gainK=KT1[t] / KT0[t], slip=SLIP[t], nev=NEV[t], dPj=PC3[t] - PJ2[t],
                   inj_ratio=INJ4[t] / INJ2[t], dPjack=PJ4[t] - PJ2[t])
print(f"{'test':5s} {'zone':5s} {'gain_B':>7s} {'db_B um':>14s} {'gain_K':>7s} {'db_K um':>14s} {'slip mm':>10s} {'events':>6s} {'Pc3-Pj':>6s} {'inj4/2':>7s} {'dPjack':>6s}")
for t, r in rows.items():
    b, k = r['brixel'], r['krietsch']
    print(f"{t:5s} {r['zone']:5s} {r['gainB']:7.0f} {b[0]:5.1f} [{b[1]:4.1f},{b[2]:4.1f}] {'':>7s} {'':>14s} {np.nanmean(r['slip']):10.2f} {r['nev']:6d} {r['dPj']:6.2f} {r['inj_ratio']:7.0f} {r['dPjack']:+6.2f}")

def corr(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float); m = np.isfinite(x) & np.isfinite(y)
    return dict(n=int(m.sum()), pearson=float(pearsonr(x[m], y[m])[0]), spearman=float(spearmanr(x[m], y[m])[0]))
C = {}
for src in ('brixel',):
    db = [rows[t][src][0] for t in tests]
    C[src] = dict(slip=corr([np.nanmean(rows[t]['slip']) for t in tests], db), log_events=corr([np.log10(rows[t]['nev']) for t in tests], db),
                  jack_overpressure=corr([rows[t]['dPj'] for t in tests], db), b0=corr([rows[t][src][3] for t in tests], db))
print(json.dumps(C, indent=1))
# C2 -> C4 injectivity gain vs pulse-test gain
gB = np.array([rows[t]['gainB'] for t in tests]); gK = np.array([rows[t]['gainK'] for t in tests]); gi = np.array([rows[t]['inj_ratio'] for t in tests])
print('injectivity gain vs Brixel pulse gain (log, spearman): %.2f' % spearmanr(np.log10(gi), np.log10(gB))[0])

# ---------- figure
B, K_, O = '#257de0', '#f47230', '0.4'
fig, axs = plt.subplots(2, 3, figsize=(16, 9.5), layout='constrained')
def lab(a, x, y, t): a.annotate(t, (x, y), xytext=(4, 4), textcoords='offset points', fontsize=8)
a = axs[0, 0]
for src, col, mk in (('brixel', B, 'o'),):
    x = [rows[t][src][3] for t in tests]; y = [rows[t][src][0] for t in tests]
    e = np.array([[rows[t][src][0] - rows[t][src][1], rows[t][src][2] - rows[t][src][0]] for t in tests]).T
    a.errorbar(x, y, yerr=e, fmt=mk, color=col, ms=7, capsize=3, label='Brixel pulse tests (digitised)' if src == 'brixel' else 'Krietsch et al. 2020, Table 2')
    for t, xx, yy in zip(tests, x, y): lab(a, xx, yy, t)
a.set_xscale('log'); a.set_xlabel('initial hydraulic aperture b₀ (µm)'); a.set_ylabel('aperture increase Δb (µm)')
a.set_title(f'a  Aperture increase varies <2× while gains span 6–200×\n    (Brixel pulse tests; ±1σ from 0.1 log-unit uncertainty; {"actual interval lengths, per OPTV fracture" if MODE == "perfrac" else "actual interval lengths, one equivalent fracture"})', loc='left', fontsize=10)
panels = [(axs[0, 1], 'slip', 'cumulative slip at the interval (mm, Krietsch range)', lambda t: np.nanmean(rows[t]['slip']), lambda t: rows[t]['slip']),
          (axs[0, 2], 'log_events', 'located seismic events', lambda t: rows[t]['nev'], None),
          (axs[1, 0], 'jack_overpressure', 'P_C3,max − P_jack,C2 (MPa)', lambda t: rows[t]['dPj'], None)]
for a, key, xl, fx, fr in panels:
    for src, col, mk in (('brixel', B, 'o'),):
        x = np.array([fx(t) for t in tests], float); y = np.array([rows[t][src][0] for t in tests])
        if fr is not None:
            xe = np.array([[x[i] - fr(t)[0], fr(t)[1] - x[i]] for i, t in enumerate(tests)]).T
            a.errorbar(x, y, xerr=xe, fmt=mk, color=col, ms=7, capsize=3)
        else:
            a.plot(x, y, mk, color=col, ms=7)
        for t, xx, yy in zip(tests, x, y):
            if np.isfinite(xx) and src == 'brixel': lab(a, xx, yy, t)
    if key == 'slip':
        uu = np.linspace(0, 1.7, 50)
        for psi, ls in ((1, ':'), (2, '--'), (5, '-')):
            a.plot(uu, uu * 1e3 * np.tan(np.radians(psi)), color=O, ls=ls, lw=1, label=f'u·tanψ, ψ = {psi}°')
        a.legend(fontsize=8, loc='upper left'); a.set_ylim(0, 60)
    if key == 'log_events': a.set_xscale('log')
    cb = C['brixel'][key]
    a.set_xlabel(xl); a.set_ylabel('Δb (µm)')
    a.set_title(f'{"bcd"[["slip","log_events","jack_overpressure"].index(key)]}  Δb vs {xl.split(" (")[0]}\n    Spearman ρ = {cb["spearman"]:+.2f}, Pearson r = {cb["pearson"]:+.2f}; n = {cb["n"]}', loc='left', fontsize=10)
a = axs[1, 1]
for src, col, mk in (('brixel', B, 'o'),):
    g = gB
    a.loglog(g, gi, mk, color=col, ms=7, label='Brixel pulse-test gain')
    for t, xx, yy in zip(tests, g, gi):
        if src == 'brixel': lab(a, xx, yy, t)
a.loglog([1, 3e3], [1, 3e3], color=O, lw=1, ls='--', label='1:1')
a.set_xlabel('pulse-test transmissivity gain T₁/T₀'); a.set_ylabel('injectivity gain (C4/C2)'); a.legend(fontsize=8)
a.set_title('e  Injectivity (C2→C4) vs pulse-test gain:\n    an independent check at larger test volume', loc='left', fontsize=10)
a = axs[1, 2]
x = [rows[t]['dPj'] for t in tests]; y = [rows[t]['dPjack'] for t in tests]
a.plot(x, y, 'o', color=O, ms=8)
for t, xx, yy in zip(tests, x, y): lab(a, xx, yy, f"{t} ({rows[t]['zone']})")
a.axhline(0, color='0.7', lw=0.8); a.set_xlabel('P_C3,max − P_jack,C2 (MPa)'); a.set_ylabel('jacking pressure change C4 − C2 (MPa)')
a.set_title('f  Jacking-pressure change after stimulation\n    (negative = opens at lower pressure after stimulation)', loc='left', fontsize=10)
for a in axs.flat:
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
fig.suptitle('Local mechanism of the permeability gains (Brixel pulse-test transmissivities; slip, jacking and injectivity from Krietsch et al. 2020)', fontsize=12)
fig.savefig(f'local_mechanism_{MODE}.png', dpi=140)
json.dump(dict(rows=rows, corr=C), open('local_mechanism.json', 'w'), indent=1, default=float)
