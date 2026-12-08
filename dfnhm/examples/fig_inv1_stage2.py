"""INV1 field run, stage 2 (post-stimulation changes): quality figures, the stage-2 counterpart of fig_inv1_stage1.py. Descriptive.
  python fig_inv1_stage2.py [RESULT_DIR]  -> figures_out/inv1_stage2_quality[_k].png/.pdf (never overwritten)
a: post fit misfit per row: v11, no change (stage-1 state, post rates/windows), INV1 stage 2 (fitted pairs)
b: held-out PRP pairs (post): same three models (R3 compares INV1 with v11)
c: cost of every stage-2 start per realisation       d-f: observed vs modelled post log T, log S, log dp/Q (INV1 best stage 2; grey = no change)
g: stage-2 changes, median and 10-90 % over the G1-passing realisations, black = resolved (median SD <= 0.3)"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import run_inv1_field as RF, inv1_core as I
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'out', 'inv1_field'); FIG = os.path.join(HERE, 'figures_out')
seeds = sorted({int(os.path.basename(f).split('_r')[1].split('_')[0]) for f in glob.glob(os.path.join(SRC, 'main2_r*_*.json'))})
used = json.load(open(os.path.join(FIG, os.environ.get('INV1_SUMMARY', 'inv1_field_summary.json'))))['G1']['used']
ALL = {s: [json.load(open(f)) for f in sorted(glob.glob(os.path.join(SRC, f'main2_r{s}_*.json')))] for s in seeds}
B = {s: min(v, key=lambda r: r['cost']) for s, v in ALL.items()}
B1 = {s: min((json.load(open(f)) for f in glob.glob(os.path.join(SRC, f'main1_r{s}_*.json'))), key=lambda r: r['cost']) for s in seeds}
BL = {s: json.load(open(os.path.join(SRC, f'baseline_r{s}.json'))) for s in seeds}
O2 = RF.field_obs(True); R2 = RF.rows_of(O2, RF.KEEP); H2 = RF.rows_of(O2, lambda p: not RF.KEEP(p))
n1, n2 = len(I.NAMES1), len(I.NAMES2)
NC = {s: RF.model_feats(s, 'post2', np.zeros(n2), np.array(B1[s]['x'])) for s in seeds}   # no-change reference
NCf = {s: RF.evaluate(NC[s], O2, R2) for s in seeds}; NCh = {s: RF.evaluate(NC[s], O2, H2) for s in seeds}
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig = plt.figure(figsize=(7.2, 8.2)); gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.5], hspace=0.55, wspace=0.45)
x = np.arange(len(seeds)); lab = [str(s) + ('' if s in used else '*') for s in seeds]; w = 0.27
a = fig.add_subplot(gs[0, 0])
a.bar(x - w, [BL[s]['post_fit']['chi2'] / BL[s]['post_fit']['n'] for s in seeds], w, color='0.7', label='v11')
a.bar(x, [NCf[s]['chi2'] / NCf[s]['n'] for s in seeds], w, color='#9ecae1', label='no change')
a.bar(x + w, [B[s]['fitted']['chi2'] / B[s]['fitted']['n'] for s in seeds], w, color='k', label='INV1')
a.axhline(1, color='#d62728', lw=0.7, ls='--'); a.set_yscale('log'); a.set_xticks(x); a.set_xticklabels(lab, fontsize=6); a.set_title('a  fit, fitted pairs (post)', fontsize=7, loc='left')
a.set_ylabel('misfit per row (1 = noise)', fontsize=7); a.tick_params(labelsize=6); a.legend(fontsize=5)
b = fig.add_subplot(gs[0, 1])
hv = [BL[s]['post_heldout']['rms_whitened'] for s in seeds]; hn = [NCh[s]['rms_whitened'] for s in seeds]; hi = [B[s]['heldout']['rms_whitened'] for s in seeds]
b.bar(x - w, hv, w, color='0.7'); b.bar(x, hn, w, color='#9ecae1'); b.bar(x + w, hi, w, color=['#2ca02c' if i < v else '#d62728' for i, v in zip(hi, hn)])
b.axhline(1, color='#d62728', lw=0.7, ls='--'); b.set_xticks(x); b.set_xticklabels(lab, fontsize=6); b.tick_params(labelsize=6)
b.set_title('b  held-out PRP pairs (post)', fontsize=7, loc='left'); b.set_ylabel('RMS (whitened)', fontsize=7)
b.text(0.02, 0.97, 'green: INV1 better than no change', transform=b.transAxes, fontsize=5, va='top')
c = fig.add_subplot(gs[0, 2])
for i, s in enumerate(seeds):
    cs = np.array([r['cost'] for r in ALL[s]]); cap = np.array([r['status'] == 0 for r in ALL[s]])
    c.plot(np.full(len(cs), i)[~cap], cs[~cap], 'o', mfc='none', color='k', ms=3.5); c.plot(np.full(len(cs), i)[cap], cs[cap], 'x', color='#d62728', ms=3.5)
    c.plot(i, cs.min(), '_', color='#1f77b4', ms=10, mew=2)
c.set_xticks(range(len(seeds))); c.set_xticklabels(lab, fontsize=6); c.tick_params(labelsize=6); c.set_title('c  cost of each stage-2 start', fontsize=7, loc='left')
c.set_xlabel('realisation (* fails G1)', fontsize=7); c.text(0.02, 0.97, 'x: hit step limit; bar: best', transform=c.transAxes, fontsize=5, va='top')
for j, (k, nm) in enumerate((('logT', 'log T_app (m$^2$/s)'), ('logS', 'log S_app'), ('logdp', 'log $\\Delta p_{end}$/Q (kPa s/m$^3$)'))):
    d = fig.add_subplot(gs[1, j]); keys = [p for (p, kk) in O2 if kk == k]
    for s in seeds:
        fb = B[s]['features']
        for p in keys:
            y = O2[(p, k)][0]; held = not RF.KEEP(p); mi = fb.get(f'{p[0]}>{p[1]}', {}).get(k); mv = NC[s][p][k]
            if mv is not None and np.isfinite(mv): d.plot(y, mv, '.', color='0.8', ms=2, zorder=1)
            if mi is not None and np.isfinite(mi): d.plot(y, mi, 'o' if not held else 's', color='#d62728' if held else 'k', mfc='none' if held else 'k', ms=2.2 if not held else 3, alpha=0.5, zorder=2)
    lo, hi_ = d.get_xlim(); yl = d.get_ylim(); m0, m1 = min(lo, yl[0]), max(hi_, yl[1]); d.plot([m0, m1], [m0, m1], color='#1f77b4', lw=0.7)
    d.set_xlabel('field ' + nm + ', post', fontsize=6); d.set_ylabel('model', fontsize=6); d.tick_params(labelsize=5); d.set_title('def'[j] + '  ' + k + ' (post)', fontsize=7, loc='left')
fig.axes[-1].text(0.02, 0.97, 'black: fitted, red sq.: held out\ngrey: no change', transform=fig.axes[-1].transAxes, fontsize=5, va='top')
g = fig.add_subplot(gs[2, :]); N = I.NAMES2; X = np.array([B[s]['x'] for s in used]); S = np.array([B[s]['sd'] for s in used])
for j, n in enumerate(N):
    res = np.median(S[:, j]) <= 0.3; col = 'k' if res else '0.6'
    g.plot([j, j], np.percentile(X[:, j], [10, 90]), color=col, lw=3, alpha=0.5, solid_capstyle='butt'); g.plot(j, np.median(X[:, j]), 'o', color=col, mfc=col if res else 'w', ms=4)
g.axhline(0, color='0.85', lw=0.6, zorder=0); g.set_xticks(range(len(N))); g.set_xticklabels([n.replace('dlogT_', '$\\Delta$T ').replace('dlogS_', '$\\Delta$S ') for n in N], rotation=60, fontsize=6, ha='right')
g.set_ylabel('log10 stimulation change', fontsize=7); g.tick_params(labelsize=6)
g.set_title(f'g  stage-2 changes, median and 10-90 % over {len(used)} G1-passing realisations (black = resolved)', fontsize=7, loc='left')
stem = os.path.join(FIG, 'inv1_stage2_quality'); k = 1
while os.path.exists(stem + '.png'): stem = os.path.join(FIG, f'inv1_stage2_quality_{k}'); k += 1
for e in ('png', 'pdf'): fig.savefig(f'{stem}.{e}', dpi=200, bbox_inches='tight')
json.dump({str(s): dict(nochange_fit=NCf[s], nochange_heldout=NCh[s]) for s in seeds}, open(stem + '_nochange.json', 'w'), indent=1)
print('written', stem + '.png', 'seeds', seeds)
for s in seeds: print(s, 'post held-out RMS v11/nochange/INV1', round(BL[s]['post_heldout']['rms_whitened'], 2), round(NCh[s]['rms_whitened'], 2), round(B[s]['heldout']['rms_whitened'], 2), '| fit chi2/row', round(BL[s]['post_fit']['chi2'] / BL[s]['post_fit']['n'], 1), round(NCf[s]['chi2'] / NCf[s]['n'], 1), round(B[s]['fitted']['chi2'] / B[s]['fitted']['n'], 1))
