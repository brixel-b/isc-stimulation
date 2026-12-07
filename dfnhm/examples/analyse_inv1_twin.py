"""INV1 twin test: pre-registered pass rule (Docs log, 7 Dec 2026), committed before any twin result exists.
  python analyse_inv1_twin.py [--stage 1|2]   writes figures_out/inv1_twin_decision.json and figures_out/inv1_twin_recovery.png/.pdf (new names)

Rule. An unknown is RESOLVED if its linearised posterior SD (whitened Jacobian incl. the N(0,1) prior) is <= 0.3 log10 units.
 Stage 1 (best of the two starts by cost): PASS if >= 80 % of the resolved unknowns lie within +-0.3 of the truth.
 Stage 2 (best start): PASS if every resolved planted change is within +-0.3 of the truth with the correct sign, and every resolved
   unplanted change has |estimate| <= 0.3.
 GO for the full INV1 (per variant) if stage 1 and stage 2 pass and >= 2 of the 3 planted dlogT changes are resolved.
 If both variants are GO, the field run uses B (PRP-observed pairs held out), as planned; if only A is GO, report and ask the user.
 Descriptive (no rule): agreement of the two starts on resolved unknowns; held-out RMS (variant B); singular values."""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out', 'inv1_twin'); FIG = os.path.join(HERE, 'figures_out')
RES_SD = 0.3; TOL = 0.3; FRAC1 = 0.8; PLANTED_T = ['dlogT_S3.1', 'dlogT_S1.2', 'dlogT_interval']

def load(v, st):
    R = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(OUT, f'{v}_stage{st}_*.json')))]
    return R, (min(R, key=lambda r: r['cost']) if R else None)

def stage_eval(R, best, st):
    x, sd, tr, nm = map(np.asarray, (best['x'], best['sd'], best['truth'], best['names'])); res = sd <= RES_SD; err = x - tr
    out = dict(start=best['start'], n_resolved=int(res.sum()), resolved=nm[res].tolist(), unresolved=nm[~res].tolist(),
               table={n: dict(est=round(float(a), 3), sd=round(float(s), 3), truth=round(float(t), 3), resolved=bool(r)) for n, a, s, t, r in zip(nm, x, sd, tr, res)},
               chi2_data=best['chi2_data'], n_data=best['n_data'], heldout=best.get('heldout'), minutes=best['minutes'])
    if len(R) == 2:
        out['start_max_absdiff_resolved'] = float(np.max(np.abs(np.subtract(R[0]['x'], R[1]['x'])[res]))) if res.any() else None
    if st == 1:
        ok = np.abs(err[res]) <= TOL; out['frac_within'] = float(ok.mean()) if res.any() else 0.0; out['PASS'] = bool(res.any() and ok.mean() >= FRAC1)
    else:
        pl = tr != 0; fails = []
        for i in np.where(res)[0]:
            if pl[i] and not (abs(err[i]) <= TOL and np.sign(x[i]) == np.sign(tr[i])): fails.append(nm[i])
            if not pl[i] and abs(x[i]) > TOL: fails.append(nm[i])
        out['fails'] = fails; out['planted_T_resolved'] = [n for n in PLANTED_T if out['table'][n]['resolved']]; out['PASS'] = not fails
    return out

def fig(D):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    V = [v for v in D if D[v]]; st = sorted({s for v in V for s in D[v]})
    f, ax = plt.subplots(len(st), len(V), figsize=(3.4 * len(V), 3.0 * len(st)), squeeze=False)
    for j, v in enumerate(V):
        for i, s in enumerate(st):
            if s not in D[v]: ax[i, j].axis('off'); continue
            T = D[v][s]['table']; nm = list(T); y = np.arange(len(nm)); a = ax[i, j]
            est = np.array([T[n]['est'] for n in nm]); sd = np.array([T[n]['sd'] for n in nm]); tr = np.array([T[n]['truth'] for n in nm]); rs = np.array([T[n]['resolved'] for n in nm])
            a.errorbar(est[rs], y[rs], xerr=sd[rs], fmt='o', ms=3, color='k', lw=0.8, label='estimate (resolved)')
            a.errorbar(est[~rs], y[~rs], xerr=sd[~rs], fmt='o', ms=3, mfc='w', color='0.6', lw=0.8, label='estimate (unresolved)')
            a.plot(tr, y, 'x', color='#d62728', ms=5, label='truth')
            a.set_yticks(y); a.set_yticklabels(nm, fontsize=6); a.invert_yaxis(); a.axvline(0, color='0.85', lw=0.6, zorder=0)
            a.set_xlabel('log10 multiplier' if s == '1' else 'log10 change', fontsize=7); a.tick_params(labelsize=6)
            a.set_title(f"{v}, stage {s}: {'PASS' if D[v][s]['PASS'] else 'FAIL'}", fontsize=7)
    ax[0, 0].legend(fontsize=5, loc='lower right'); f.tight_layout()
    stem = os.path.join(FIG, 'inv1_twin_recovery'); k = 1
    while os.path.exists(stem + '.png'): stem = os.path.join(FIG, f'inv1_twin_recovery_{k}'); k += 1   # never overwrite
    for e in ('png', 'pdf'): f.savefig(f'{stem}.{e}', dpi=200)

if __name__ == '__main__':
    if '--smoke' in sys.argv: OUT = os.path.join(HERE, 'out', 'inv1_twin_smoke'); FIG = os.path.join(HERE, 'inv1_scratch')   # smoke tests only
    os.makedirs(FIG, exist_ok=True)   # fix 7 Dec 15:30: folder did not exist in the package (crash before any output)
    D = {}
    for v in ('A_all36', 'B_holdPRP'):
        D[v] = {}
        for st in (1, 2):
            R, best = load(v, st)
            if best: D[v][str(st)] = stage_eval(R, best, st)
        if '1' in D[v] and '2' in D[v]:
            D[v]['GO'] = bool(D[v]['1']['PASS'] and D[v]['2']['PASS'] and len(D[v]['2']['planted_T_resolved']) >= 2)
    fo = os.path.join(FIG, 'inv1_twin_decision.json')
    k = 1
    while os.path.exists(fo): fo = os.path.join(FIG, f'inv1_twin_decision_{k}.json'); k += 1   # never overwrite
    json.dump(D, open(fo, 'w'), indent=1); fig({v: {k: d for k, d in D[v].items() if k in ('1', '2')} for v in D})
    for v in D:
        for s in ('1', '2'):
            if s in D[v]: print(v, 'stage', s, 'PASS' if D[v][s]['PASS'] else 'FAIL', 'resolved', D[v][s]['n_resolved'], D[v][s].get('frac_within', D[v][s].get('fails')))
        if 'GO' in D[v]: print(v, 'GO' if D[v]['GO'] else 'NO-GO')
    print('written', fo)
