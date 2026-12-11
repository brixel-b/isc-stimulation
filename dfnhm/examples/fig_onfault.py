"""On-fault pattern of monitoring-interval change (POST HOC, descriptive; Bernard 11 Dec: Discussion only, n = 10, no p value).
Values from the B3-bound entry table in the Docs log (11 Dec): interval dlogT and significance (FS9 inputs), the stimulated-zone
crossing inside each interval (sz_crossings.csv) and its in-plane distance from that stimulation's injection point.
x = distance / footprint radius (90 % event radius: 10.5 m; HS4 3.1 m). Ranges (prp3p1, prp3p2) plotted at the midpoint, nearest zone.
  python fig_onfault.py -> figures_out/onfault_fig[_k].png/.pdf"""
import os, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'font.size': 7.5})
st = 'figures_out/onfault_fig'; k = 1
while os.path.exists(st + '.png'): st = f'figures_out/onfault_fig_{k}'; k += 1
#        interval, zone, HS, dist_m, R_m, dlogT, sig
R = [('INJ2.P5', 'S1.0', 'HS8', 8.7, 10.5, -0.76, 1), ('PRP1.P1', 'S1.3', 'HS1', 9.2, 10.5, -0.18, 1),
     ('PRP1.P2', 'S3.2', 'HS5', 7.5, 10.5, -1.12, 1), ('PRP2.P1', 'S1.3', 'HS1', 10.4, 10.5, 0.71, 1),
     ('PRP2.P2', 'S3.2', 'HS5', 7.6, 10.5, 1.60, 1), ('INJ2.P2', 'S1.1', 'HS3', 13.0, 10.5, 0.24, 0),
     ('INJ2.P3', 'S3.2', 'HS5', 12.4, 10.5, -0.14, 0), ('PRP1.P3', 'S3.1', 'HS4', 7.3, 3.1, 0.15, 0),
     ('PRP3.P1', 'S1.1/S1.2', 'HS3/HS2', 18.5, 10.5, 0.00, 0), ('PRP3.P2', 'S3.2', 'HS5', 17.5, 10.5, 0.39, 0)]
fig, a = plt.subplots(figsize=(3.6, 3.6)); a.set_box_aspect(1)
a.axvspan(0, 1, color='#f2e6c9', lw=0, zorder=0); a.axvline(1, color='#b08a3c', lw=0.8, ls='--', zorder=1); a.axhline(0, color='#8a8a8a', lw=0.5)
for n, z, hs, d, r, y, s in R:
    x = d / r
    if s: c = '#c0392b' if y < 0 else '#2f6fad'; a.plot(x, y, 'o', ms=6, color=c, zorder=3)
    else: a.plot(x, y, 'o', ms=6, mfc='w', mec='#777777', zorder=3)
    off = {'PRP1.P1': (-6, 0, 'right'), 'PRP3.P1': (5, 7, 'left'), 'INJ2.P3': (5, -7, 'left'), 'PRP1.P3': (0, -13, 'center')}.get(n, (5, -2, 'left'))
    a.annotate(f'{n}\n{z} · {hs}', (x, y), xytext=off[:2], textcoords='offset points', fontsize=5.2, color='#444444', va='center', ha=off[2])
a.text(0.5, 1.95, 'inside the\nseismic cloud', ha='center', fontsize=6.3, color='#8a6a2a'); a.text(1.6, 1.95, 'outside', ha='center', fontsize=6.3, color='#777777')
a.set_xlim(0, 2.6); a.set_ylim(-1.4, 2.2)
a.set_xlabel('in-plane distance of the zone crossing from the injection point\n/ footprint radius (90 % of events)', fontsize=6.5)
a.set_ylabel('Δlog T of the monitoring interval (post − pre)', fontsize=6.5)
for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
a.plot([], [], 'o', color='#c0392b', label='significant loss'); a.plot([], [], 'o', color='#2f6fad', label='significant gain')
a.plot([], [], 'o', mfc='w', mec='#777777', label='not significant'); a.legend(fontsize=5.8, frameon=False, loc='lower right')
a.set_title('Post hoc: monitoring-interval changes vs the seismic footprint', fontsize=7, loc='left')
fig.text(0.02, -0.12, 'Post hoc, n = 10 monitoring intervals; not a test. Footprint radius 10.5 m (HS4: 3.1 m). PRP2.P1 is borderline (10.4 m).\n'
         'PRP3.P1/P2: crossing ranges (17–19 m) plotted at the midpoint. Significance: |Δlog T| > 2√(se₀² + se₁²) (FS9 inputs).', fontsize=5.3, color='#555555')
for e in ('.png', '.pdf'): fig.savefig(st + e, dpi=300, bbox_inches='tight')
print('written', st)
