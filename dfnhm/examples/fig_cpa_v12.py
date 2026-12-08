"""Figure for the pre-registered CPA tests (v12, realisations 27-50): a level test of critical-path scaling, b-c predictors of the simulated change in log D."""
import glob, json, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('out/concept_campaign/cpa_v12/rows_*.csv'))]); R = json.load(open(sorted(glob.glob('figures_out/cpa_v12_tests*.json'))[0]))
P = D[D.state == 'pre']; C = D[D.state != 'pre']; bs = R['bootstrap_5_50_95']
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6))
a = ax[0]; a.plot(P.lgc, P.lceff, '.', ms=2.5, alpha=0.5, color='#1f77b4'); lo, hi = np.nanmin(P.lgc), np.nanmax(P.lgc); a.plot([lo, hi], [lo, hi], 'k--', lw=0.6)
a.set_xlabel('log bottleneck T, $g_c$ (widest path)', fontsize=6); a.set_ylabel('log steady pair conductance $C_{eff}$', fontsize=6)
a.set_title(f'a  critical-path scaling (pre)\n$\\rho$ = {R["T1_level_within"]:.2f} (median within realisation)', fontsize=6.5, loc='left')
for k, (col, lab, key) in enumerate((('dB', '$\\Delta$log $g_c$ (bottleneck)', 'gc'), ('dtau', '$-2\\,\\Delta$log $\\tau$ (diffusive time of flight)', 'tau'))):
    b = ax[k + 1]; x = -2 * C[col] if col == 'dtau' else C[col]; b.plot(x, C.dD, '.', ms=2, alpha=0.35, color='#1f77b4')
    b.axhline(0, color='0.85', lw=0.6); b.axvline(0, color='0.85', lw=0.6); b.set_xlabel(lab, fontsize=6); b.set_ylabel('simulated $\\Delta$log D of the pair', fontsize=6)
    b.set_title(f'{"bc"[k]}  $\\rho$ = {R["T2_pooled_" + key]:.2f} [{bs[key][0]:.2f}, {bs[key][2]:.2f}]', fontsize=6.5, loc='left')
for x in ax: x.tick_params(labelsize=5.5)
fig.text(0.5, -0.04, f'v12, {R["n_seeds"]} realisations, usable pairs, all six stimulation states; brackets: 90 % realisation-block bootstrap. '
         f'$\\rho$($\\tau$) $-$ $\\rho$($g_c$) = {bs["tau-gc"][1]:+.2f} [{bs["tau-gc"][0]:+.2f}, {bs["tau-gc"][2]:+.2f}]', fontsize=5.5, ha='center')
fig.tight_layout()
stem = 'figures_out/cpa_v12_tests'; k = 1
while os.path.exists(stem + '.png'): stem = f'figures_out/cpa_v12_tests_{k}'; k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=250, bbox_inches='tight')
print(stem)
