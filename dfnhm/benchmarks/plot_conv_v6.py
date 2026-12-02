"""Plot the v6 site-model convergence benchmark (conv_v6.py outputs): mesh 1.0 / 0.5 (production) / 0.25 m, time steps 6 / 12 (production) / 48 per decade."""
import glob, os, pickle, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'examples', 'out', 'concept_campaign', 'conv_v6')
plt.rcParams.update({"font.size": 7.5, "axes.linewidth": 0.6, "axes.edgecolor": "#5a5a5a", "axes.spines.top": False, "axes.spines.right": False})
INK2 = "#777777"; COL = {'mesh 1.0 m': '#9ecae1', 'mesh 0.25 m': '#08519c', 'dt 6/decade': '#fdae6b', 'dt 48/decade': '#d94801'}
R = {}
for f in glob.glob(f'{D}/*.pkl'):
    sd, dx = os.path.basename(f)[:-4].split('_'); R.setdefault(int(sd), {})[dx] = pickle.load(open(f, 'rb'))
def variants(r):
    v = {'mesh 1.0 m': r.get('1.0', {}).get('base'), 'mesh 0.25 m': r.get('0.25', {}).get('base')}
    if '0.5' in r: v.update({'dt 6/decade': r['0.5'].get('dt6'), 'dt 48/decade': r['0.5'].get('dt48')})
    return {k: x for k, x in v.items() if x}
dlog = lambda L: {k: np.log10(L[True][k][0] / L[False][k][0]) for k in set(L[False]) & set(L[True])}
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6), gridspec_kw=dict(wspace=0.45)); S = {}
for sd, r in sorted(R.items()):
    if '0.5' not in r: continue
    base = r['0.5']['base']; b0 = dlog(base)
    for nm, V in variants(r).items():
        for post, mk in ((False, 'o'), (True, 's')):
            c = sorted(set(base[post]) & set(V[post]))
            x = [np.log10(base[post][k][0]) for k in c]; y = [np.log10(V[post][k][0]) for k in c]
            ax[0].plot(x, y, mk, ms=3, mfc='none' if not post else COL[nm], mec=COL[nm], mew=0.7, alpha=0.9)
        dv = dlog(V); c = sorted(set(b0) & set(dv))
        ax[1].plot([b0[k] for k in c], [dv[k] for k in c], 'o', ms=3, c=COL[nm], alpha=0.85)
        flips = sum(base[p].keys() != V[p].keys() for p in (False, True))
        nflip = sum(len(set(base[p]) ^ set(V[p])) for p in (False, True))
        S.setdefault(nm, []).append(dict(seed=sd, mean_base=float(np.mean(list(b0.values()))), mean_var=float(np.mean(list(dv.values()))),
                                         max_link=float(max(abs(dv[k] - b0[k]) for k in c)), med_link=float(np.median([abs(dv[k] - b0[k]) for k in c])), flips=nflip, n=len(c)))
for a, lab in ((ax[0], 'log D, production (m²/s)'), (ax[1], 'Δlog D per link, production')):
    lo, hi = a.get_xlim(); lo, hi = min(lo, a.get_ylim()[0]), max(hi, a.get_ylim()[1]); a.plot([lo, hi], [lo, hi], c=INK2, lw=0.6, zorder=0); a.set_xlim(lo, hi); a.set_ylim(lo, hi)
    a.set_xlabel(lab)
ax[0].set_ylabel('log D, variant'); ax[1].set_ylabel('Δlog D per link, variant')
ax[0].set_title('a. link diffusivity\n(open: before, filled: after)', loc='left', fontsize=8); ax[1].set_title('b. change per link', loc='left', fontsize=8)
# c: mean change per variant and seed
names = ['mesh 1.0 m', 'mesh 0.25 m', 'dt 6/decade', 'dt 48/decade']; a = ax[2]
for i, nm in enumerate(names):
    for j, s in enumerate(S.get(nm, [])):
        a.plot(s['mean_var'] - s['mean_base'], i + (j - 0.5) * 0.2, 'o', c=COL[nm], ms=4)
a.axvline(0, c=INK2, lw=0.6); a.set_yticks(range(len(names))); a.set_yticklabels(names); a.invert_yaxis()
a.set_xlabel('mean Δlog D, variant − production'); a.set_title('c. effect on the mean gain\n(two networks)', loc='left', fontsize=8)
a.set_xlim(-0.32, 0.32)
h = [plt.Line2D([], [], ls='none', marker='o', c=COL[n], ms=4, label=n) for n in names]
fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, -0.02), ncol=4, frameon=False)
fig.suptitle('Site model (v6) convergence: mesh 0.5 m and 12 steps per decade are production', x=0.02, ha='left', fontsize=8.5, y=1.06)
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'conv_v6'); fig.savefig(out + '.png', dpi=250, bbox_inches='tight'); fig.savefig(out + '.pdf', bbox_inches='tight')
qc = {sd: {k: (v['mb'], v.get('berr', v['res'])) for k, v in r['0.5']['qc'].items()} for sd, r in R.items() if 'qc' in r.get('0.5', {})}
json.dump(dict(summary=S, qc=qc, nodes={sd: {dx: r[dx]['nodes'] for dx in r} for sd, r in R.items()}), open(out + '.json', 'w'), indent=1, default=float)
for nm in names:
    for s in S.get(nm, []): print(f"{nm:13s} seed {s['seed']}: mean dlogD {s['mean_base']:+.3f} -> {s['mean_var']:+.3f}; per link median {s['med_link']:.3f} max {s['max_link']:.3f}; response changes {s['flips']} (n {s['n']})")
for sd, q in qc.items(): print('seed', sd, 'worst mass balance %.1e, solve accuracy %.1e' % (max(v[0] for v in q.values()), max(v[1] for v in q.values())))
