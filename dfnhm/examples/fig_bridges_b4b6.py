"""Bridges B4 and B6 (results frozen 11 Dec; this figure reads the frozen JSON only).
(a) B4: per-pair Theis dlogT vs dlogS (23 pairs, 5 sources); lines of equal dlogD = dlogT - dlogS.
(b) B6: ISC opening per unit slip (unloaded and retained) vs digitised lab secant dilation at 2.5 mm.
  python fig_bridges_b4b6.py -> figures_out/bridges_b4b6[_k].png/.pdf"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'font.size': 7.5})
st = 'figures_out/bridges_b4b6'; k = 1
while os.path.exists(st + '.png'): st = f'figures_out/bridges_b4b6_{k}'; k += 1
B4 = json.load(open('figures_out/b4_summary.json')); B6 = json.load(open('figures_out/b6_compare.json')); I6 = json.load(open('figures_out/b6_isc.json'))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.5), gridspec_kw=dict(wspace=0.45))
a = ax[0]; P = B4['pairs']; T = np.array([p['dlogT_theis'] for p in P]); S = np.array([p['dlogS_theis'] for p in P])
stim = np.array([p['source'] in ('inj1p1', 'inj1p4') for p in P])
lim = (-1.0, 1.0)
for d in (-0.5, 0, 0.5, 1.0, 1.5):
    x = np.linspace(*lim, 10); a.plot(x, x - d, color='#cccccc', lw=0.6, zorder=0);
    if lim[0] <= 1.0 - d - 0.02 <= lim[1] and d > 0: a.text(lim[1] - 0.02, lim[1] - d - 0.02, f'ΔlogD {d:+.1f}', fontsize=5.5, color='#999999', ha='right', va='top', rotation=45)
a.axhline(0, color='#8a8a8a', lw=0.5); a.axvline(0, color='#8a8a8a', lw=0.5)
a.scatter(T[stim], S[stim], s=22, c='#2f6fad', label='source = stimulated interval', zorder=3)
a.scatter(T[~stim], S[~stim], s=22, facecolors='w', edgecolors='#2f6fad', label='other sources', zorder=3)
al = B4['all']; a.errorbar(al['mean_dlogT'], al['mean_dlogS'], xerr=np.abs(np.array([al['ci']['mean_dlogT']]).T - al['mean_dlogT']),
    yerr=np.abs(np.array([al['ci']['mean_dlogS']]).T - al['mean_dlogS']), fmt='D', color='#c0392b', ms=5, lw=1, capsize=2, zorder=4, label='mean, 95 % CI')
a.set_xlim(lim); a.set_ylim(lim); a.set_aspect('equal'); a.set_xlabel('Δlog T (Theis, post − pre)'); a.set_ylabel('Δlog S (Theis, post − pre)')
a.legend(fontsize=6, frameon=False, loc='lower left')
a.set_title(f'a  B4: pair gain = T rise + S fall\n   mean ΔlogD +{al["mean_dlogD"]:.2f}; storage share {al["share_S"]:.2f} [{al["ci"]["share_S"][0]:.2f}, {al["ci"]["share_S"][1]:.2f}]', fontsize=7, loc='left')
a = ax[1]; L = B6['lab']; y0 = 0
for i, r in enumerate(L):
    a.plot(r['secant_25'], i, 'o', color='#555555', ms=4)
    a.text(0.25, i, f"{r['src'].split(' Fig')[0]} · {r['sn']:.0f} MPa", fontsize=5.6, va='center', color='#555555')
n = len(L); a.axvspan(*B6['lab_secant_range'], color='#dddddd', alpha=0.5, lw=0, zorder=0)
a.axvline(B6['lab_median'], color='#999999', lw=0.7, ls='--'); a.axvline(B6['lab_q75'], color='#999999', lw=0.7, ls=':')
for j, r in enumerate(I6['rows']):
    yy = n + 0.8 + j
    a.plot(r['delta_over_u_range'], [yy, yy], color='#c0392b', lw=1.2); a.plot(r['delta_over_u'], yy, 'o', color='#c0392b', ms=4)
    a.plot(r['retained_over_u_range'], [yy - 0.3, yy - 0.3], color='#e3a08f', lw=1.2); a.plot(r['retained_over_u'], yy - 0.3, 's', color='#e3a08f', ms=3)
    a.text(0.25, yy, f"ISC {r['hs']} ({r['interval']}) · {r['sigma_n_eff_MPa']:.1f} MPa", fontsize=5.6, va='center', color='#c0392b')
a.set_xlim(0, 0.42); a.set_yticks([]); a.set_xlabel('opening per unit slip, δ/u'); a.invert_yaxis()
for s_ in ('top', 'right', 'left'): a.spines[s_].set_visible(False)
a.set_title('b  B6: ISC vs laboratory granite joints\n   ISC within the lab range; none above its 75th percentile', fontsize=7, loc='left')
a.plot([], [], 'o', color='#555555', ms=4, label='lab, secant at 2.5 mm (digitised)'); a.plot([], [], 'o-', color='#c0392b', ms=4, label='ISC, unloaded (range)')
a.plot([], [], 's-', color='#e3a08f', ms=3, label='ISC, retained'); a.legend(fontsize=5.6, frameon=False, loc='upper left', bbox_to_anchor=(0.0, -0.16), ncol=3, handlelength=1.5, columnspacing=0.8)
fig.text(0.5, -0.12, 'a: 23 usable pairs from 5 sources (Theis fits, protocol v1.3); grey lines: equal ΔlogD. Source-clustered bootstrap CI for ΔlogT 0.01–0.33. Reading: MIXED (not storage-dominated).\n'
         'b: lab values digitised from Esaki et al. 1999, Lee & Cho 2002, Olsson & Barton 2001 (pre-registered amendment b6b); dashed: lab median, dotted: 75th percentile. HS5 excluded (no slip).', ha='center', fontsize=5.6, color='#555555')
for e in ('.png', '.pdf'): fig.savefig(st + e, dpi=300, bbox_inches='tight')
print('written', st)
