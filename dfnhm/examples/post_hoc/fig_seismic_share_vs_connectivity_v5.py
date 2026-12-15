"""v5: short legend labels in panel c (explained in the panel title and caption); v4: panel c legend moved off the HS8 point; v3: panels c/g use one source at the same rate (INJ2-4 to each stimulated interval): identical-window dlogD (filled) and the pre-registered boundary shift (open diamonds); v2: readable log ticks (percent), r_b panels with full y-range so post arrows show. Figure for post_hoc/seismic_share_vs_connectivity.py (descriptive, n = 5-6): seismic share of deformation (top) and seismogenic index
(bottom) against field and model connectivity changes per stimulation. -> figures_out/seismic_share_vs_connectivity.png"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
EX = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); FN = os.path.join(EX, 'figures_out', 'seismic_share_vs_connectivity_v5.png'); assert not os.path.exists(FN)
plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7, 'axes.titleweight': 'bold', 'axes.titlesize': 8.5})
T = pd.read_csv(os.path.join(EX, 'figures_out', 'seismic_share_vs_connectivity.csv'));
RC = pd.read_csv(os.path.join(EX, 'out', 'field_window_check', 'refit.csv')).set_index('pair'); BT = pd.read_csv(os.path.join(EX, 'out', 'field_boundary', 'pairs.csv')).set_index('pair')
T['inj24_dlogD'] = [RC.dlogD_common.get(f'inj2p4>{i}', np.nan) if RC.usable.get(f'inj2p4>{i}', False) else np.nan for i in T.interval]
T['inj24_dtb'] = [BT.dlogtb1.get(f'inj2p4>{i}', np.nan) for i in T.interval]; COL = {'S1': '#e66101', 'S3': '#2e8b3a'}
P = [('field_gained', 'New cross-hole couplings at the interval\n(FIELD DATA)', 'count'),
     ('field_dlogT_local', 'Local transmissivity gain\n(FIELD DATA, Krietsch)', 'Δlog T'),
     ('inj24', 'INJ2-4 → stimulated interval (same rate):\nΔlog D and boundary shift (FIELD DATA)', 'log10 change'),
     ('r_b', 'Distance from interval to binding\nconstriction (MODEL, invasion perc.)', 'r_b (m)')]
fig, axs = plt.subplots(2, 4, figsize=(13.5, 6.8))
for row, (xk, xl, logx) in enumerate([('seismic_share', 'seismic share of total deformation (Villiger 2020)', True), ('seismogenic_index', 'seismogenic index (Villiger 2020)', False)]):
    for j, (yk, ttl, yl) in enumerate(P):
        ax = axs[row, j]
        for _, r in T.iterrows():
            x = r[xk]
            if not np.isfinite(x): continue
            if yk == 'r_b':
                for M, mk in (('mb', 'o'), ('v15', 's')):
                    y0, y1 = r[f'{M}_B_r_b_pre'], r[f'{M}_B_r_b_post']
                    ax.annotate('', xy=(x, y1), xytext=(x, y0), arrowprops=dict(arrowstyle='->', color=COL[r.zone], lw=0.9, alpha=0.7))
                    ax.plot(x, y0, mk, ms=5, mfc='white', mec=COL[r.zone], mew=1.1)
                ax.text(x, r['mb_B_r_b_pre'], '  ' + r.stim, fontsize=7, va='center', color='#333333')
            elif yk == 'inj24':
                for kk, mk in (('inj24_dlogD', 'o'), ('inj24_dtb', 'D')):
                    y = r[kk]
                    if np.isfinite(y): ax.plot(x, y, mk, ms=7 if mk == 'o' else 6, color=COL[r.zone], mfc=COL[r.zone] if mk == 'o' else 'white', mew=1.2)
                if np.isfinite(r['inj24_dlogD']): ax.text(x, r['inj24_dlogD'], '  ' + r.stim, fontsize=7, va='center', color='#333333')
            else:
                y = r[yk]
                if not np.isfinite(y): continue
                ax.plot(x, y, 'o', ms=7, color=COL[r.zone]); ax.text(x, y, '  ' + r.stim, fontsize=7, va='center', color='#333333')
        if logx:
            ax.set_xscale('log'); ax.set_xticks([1e-3, 3e-3, 1e-2, 3e-2]); ax.set_xticklabels(['0.1 %', '0.3 %', '1 %', '3 %']); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xlim(8e-4, 3e-2)
        if yk == 'r_b': ax.set_ylim(0, 24)
        ax.set_xlabel(xl); ax.set_ylabel(yl)
        if row == 0: ax.set_title(f'{"abcd"[j]}  {ttl}', loc='left')
        else: ax.set_title(f'{"efgh"[j]}', loc='left')
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
axs[0, 0].plot([], [], 'o', color=COL['S1'], label='S1 (ductile) stimulation'); axs[0, 0].plot([], [], 'o', color=COL['S3'], label='S3 (brittle-ductile) stimulation'); axs[0, 0].legend(frameon=False, fontsize=7)
axs[0, 2].plot([], [], 'o', color='#555555', label='Δlog D'); axs[0, 2].plot([], [], 'D', mfc='white', mec='#555555', label='Δlog t_b'); axs[0, 2].legend(frameon=False, fontsize=7, loc='upper right')
axs[0, 3].plot([], [], 'o', mfc='white', mec='#555555', label='M-B: pre (circle) → post (arrow)'); axs[0, 3].plot([], [], 's', mfc='white', mec='#555555', label='v15: pre (square) → post (arrow)'); axs[0, 3].legend(frameon=False, fontsize=6.5)
fig.suptitle('Seismicity vs connectivity change per stimulation (post hoc, descriptive; n = 5 with a seismic share, 6 with a seismogenic index)', x=0.01, ha='left', fontweight='bold', fontsize=10)
fig.text(0.01, 0.935, 'HS5 has no seismic share (no slip measurement). d, h: model, variant B after the full sequence, median over best fits; arrow = pre → post. Seismic share uncertain by possibly > 1 order of magnitude (Villiger). No p values with n ≤ 6.', fontsize=7.2, color='#444444')
fig.tight_layout(rect=(0, 0, 1, 0.92)); fig.savefig(FN, dpi=200); print(FN)
