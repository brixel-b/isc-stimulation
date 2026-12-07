"""v11 and v12 added (7 Dec 2026): eleven-model comparison; extra row = pairs without a D (1 - coverage). Five-model comparison: fitted parameters (from run params and calibration choices) and held-out distances to the field (compare_versions.csv)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
plt.rcParams.update({"font.size": 7, "axes.linewidth": 0.8, "font.family": "DejaVu Sans"})
M = ['v6', 'v7', 'v8', 'v9', 'v10', 'v9Ua', 'v9Ub', 'v11', 'v11Ua', 'v11Ub', 'v12']; LAB = {'v8': 'v8a', 'v9Ua': 'v9-U(a)', 'v9Ub': 'v9-U(b)', 'v11Ua': 'v11-U(a)', 'v11Ub': 'v11-U(b)'}
# fitted to field data (own, inherited) by category; sources: run params, calib_net_choice.json (v6: ALPHA, BG; H fixed 10 m), calib_HL_v7 (v7: ALPHA, BG, H, LINE),
# v8a = v7 network + 6 interval openings (LAM 0), calib_v9_choice.json (v9: M14_SHIFT, H, LINE) + 6 openings + lambda (v9_v9_choice.json), v10 = v9 network + lambda + 16 openings.
CAT = ['network T level', 'slab height / source', 'interval openings', 'reach λ']
OWN = {'v6': [2, 0, 1, 0], 'v7': [2, 2, 1, 0], 'v8': [0, 0, 6, 0], 'v9': [1, 2, 6, 1], 'v10': [0, 0, 16, 0], 'v9Ua': [0, 0, 1, 1], 'v9Ub': [0, 0, 0, 0], 'v11': [1, 2, 6, 1], 'v11Ua': [0, 0, 1, 1], 'v11Ub': [0, 0, 0, 0], 'v12': [0, 0, 6, 1]}
INH = {'v6': [0, 0, 0, 0], 'v7': [0, 0, 0, 0], 'v8': [2, 2, 0, 0], 'v9': [0, 0, 0, 0], 'v10': [1, 2, 0, 1], 'v9Ua': [1, 2, 0, 0], 'v9Ub': [1, 2, 0, 1], 'v11': [0, 0, 0, 0], 'v11Ua': [1, 2, 0, 0], 'v11Ub': [1, 2, 0, 1], 'v12': [1, 2, 0, 0]}
COL = ['#4c72b0', '#8172b3', '#55a868', '#c44e52']
C = pd.read_csv('/home/claude/audited/figures_out/compare_versions_v12.csv', index_col=0)
F = dict(mean=0.427, S=-0.1905, share=0.115, j45=0.08)
rows = [("pair pattern (1 − ρ)", 1 - C['pair rho']), ("mean Δlog D", (C['mean dlogD'] - F['mean']).abs()), ("mean Δlog S$_{app}$", (C['mean dlogS'] - F['S']).abs()),
        ("share on HS8 pairs", (C['inj1p5 share'] - F['share']).abs()), ("inj1p4 → inj1p5", (C['inj1p4-inj1p5'] - F['j45']).abs()),
        ("closed-interval pairs", C['closed-end err']), ("pairs without a D", 1 - C['coverage']), ("monitoring intervals (1 − ρ)", (1 - C['monitoring rho']).where(C.index != 'v10'))]
fig = plt.figure(figsize=(180/25.4, 108/25.4)); a1 = fig.add_axes([0.06, 0.3, 0.25, 0.6]); a2 = fig.add_axes([0.545, 0.2, 0.425, 0.64])
x = np.arange(len(M)); bot = np.zeros(len(M))
for c in range(len(CAT)):
    o = np.array([OWN[m][c] for m in M]); i = np.array([INH[m][c] for m in M])
    a1.bar(x[o > 0], o[o > 0], 0.62, bottom=bot[o > 0], color=COL[c], lw=0); bot += o
    a1.bar(x[i > 0], i[i > 0], 0.62, bottom=bot[i > 0], color='white', edgecolor=COL[c], hatch='////', lw=0.6); bot += i
for k, m in enumerate(M): a1.text(k, bot[k] + 0.4, str(int(bot[k])), ha='center', fontsize=7)
a1.set_xticks(x); a1.set_xticklabels([LAB.get(m, m) for m in M], rotation=40, ha='right', fontsize=5.8); a1.set_ylabel("parameters fitted to field data"); a1.set_ylim(0, 31); a1.axvline(6.5, c='0.75', lw=0.6, ls=':'); a1.text(8.5, 13, 'BC tunnel', ha='center', fontsize=6, color='0.4')
a1.legend([Patch(color=c) for c in COL] + [Patch(facecolor='white', edgecolor='0.4', hatch='////')], CAT + ['inherited from earlier version'], frameon=False, fontsize=5.8, loc='upper left')
a1.text(0, -0.2, "v6, v7 also use the seismic catalogue as input (opening\naround events) plus fixed choices (1 m radius, 35 %\nclosures); v8a–v10 use a fixed 1.5 m patch radius;\nv9-U(b), v11-U(b) take δ = 81 µm; v11 = v9 with\ndrained tunnels (no-flow edge), recalibrated; v12 = v11 network\n+ response-weighted path openings (reach = path opening). Fixed choices are not counted.", transform=a1.transAxes, fontsize=5.4, color='0.3', va='top')
V = np.array([r[1].reindex(M).values for r in rows], float); R = np.full(V.shape, np.nan)
for i in range(V.shape[0]):
    ok = np.isfinite(V[i]); R[i, ok] = pd.Series(V[i, ok]).rank(method='min').values
cm = plt.get_cmap('RdYlGn_r'); a2.set_xlim(-0.5, len(M) - 0.5); a2.set_ylim(len(rows) - 0.5, -0.5)
for i in range(len(rows)):
    for j in range(len(M)):
        if np.isfinite(V[i, j]):
            a2.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, color=cm((R[i, j] - 1) / max(1, np.nanmax(R[i]) - 1)), alpha=0.55, lw=0))
            a2.text(j, i, f"{V[i, j]:.2f}", ha='center', va='center', fontsize=5.6, fontweight='bold' if R[i, j] == 1 else 'normal')
        else:
            a2.text(j, i, "fitted" if (M[j] == 'v10' and i == len(rows) - 1) else "n/a", ha='center', va='center', fontsize=6, color='0.45')
a2.set_xticks(range(len(M))); a2.set_xticklabels([LAB.get(m, m) for m in M], fontsize=5.6, rotation=40, ha='left'); a2.xaxis.tick_top(); a2.set_yticks(range(len(rows))); a2.set_yticklabels([r[0] for r in rows])
for s_ in a2.spines.values(): s_.set_visible(False)
a2.tick_params(length=0)
a2.text(0.5, -0.06, "distance from the field, realisations 27–50 (lower is better;\nbold = best; green → red by rank). v6–v8 were calibrated on\nrealisations 3–8, so 27–50 are held out for all models.",
        transform=a2.transAxes, ha='center', va='top', fontsize=5.8, color='0.3')
for a in (a1,):
    for k_, s_ in a.spines.items(): s_.set_visible(k_ in ('left', 'bottom')); s_.set_color('#8a8a8a')
fig.text(0.01, 0.95, "a.", fontweight='bold', fontsize=9); fig.text(0.37, 0.95, "b.", fontweight='bold', fontsize=9)
for e in ('png', 'pdf'): fig.savefig(f'/home/claude/audited/figures_out/versions_compare_v12.{e}', dpi=300)
print(pd.DataFrame(V, index=[r[0] for r in rows], columns=M).round(2).to_string())
