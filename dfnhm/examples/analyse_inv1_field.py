"""INV1 field run: pre-registered summary and decision rules (Docs log rev 364), committed before any field inversion result exists.
  python analyse_inv1_field.py      -> figures_out/inv1_field_summary[_k].json and inv1_field_changes[_k].png/.pdf (new names, never overwritten)

Per element: median over realisations of the best-start estimate, median posterior SD, 10-90 % spread. RESOLVED if median SD <= 0.3;
unresolved elements are reported as "not resolvable", never "no change". dlogD = dlogT - dlogS only where both are resolved.
R1 adequacy (amended 7 Dec 16:25): any resolved dlogT whose median over the first 5 connected realisations (27, 31-34) differs from the median over all 10 by > 0.1 -> EXTEND to the remaining connected realisations (43, 45-49) before interpreting.
R2 robustness (resolved changes): same sign in main and double-difference medians with |difference| <= 0.3, and independent-fit median of the same sign.
R3 predictive value: median held-out whitened RMS (post) at least 10 % below the v11 baseline. Pre campaign reported too.
AMENDMENT (user approval 7 Dec 20:31, Docs log rev 369; fixed before any stage-2 result exists):
G1 stage-1 quality gate: a realisation PASSES if its calibrated pre-state (best stage-1 start) predicts the held-out PRP pairs of the PRE campaign
   better than plain v11 (held-out whitened RMS lower than the baseline). PRIMARY change estimates, R1, R2 and R3 use the passing realisations;
   if fewer than 5 pass, all 10 are used and the result is flagged GATE_WEAK. The all-10 tables are reported as well.
S1 sensitivity: the 5 realisations with the lowest stage-1 fitted chi2 per row (natural-state fit only): median changes and held-out post RMS,
   reported beside the primary result (does natural-state fit carry predictive information?).
Descriptive: fit chi2 per row; Spearman rho of model vs field dlogD (Theis) on the fitted pairs (not independent); checks c3/c4 medians."""
import os, sys, json, glob, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'out', 'inv1_field'); FIG = os.path.join(HERE, 'figures_out')
DATA = os.path.join(HERE, '..', '..', 'data'); RES_SD = 0.3; R1_TOL = 0.1; R2_TOL = 0.3; R3_GAIN = 0.10

def best(prefix):
    R = [json.load(open(f)) for f in glob.glob(os.path.join(OUT, prefix + '_*.json'))]
    return min(R, key=lambda r: r['cost']) if R else None

def table(B, names):
    X = np.array([b['x'][:len(names)] for b in B]); S = np.array([b['sd'][:len(names)] for b in B]); out = {}
    for j, n in enumerate(names):
        out[n] = dict(median=round(float(np.median(X[:, j])), 3), p10=round(float(np.percentile(X[:, j], 10)), 3), p90=round(float(np.percentile(X[:, j], 90)), 3),
                      median_sd=round(float(np.median(S[:, j])), 3), resolved=bool(np.median(S[:, j]) <= RES_SD), n=len(B))
    return out

def spearman(a, b):
    from scipy.stats import spearmanr
    m = np.isfinite(a) & np.isfinite(b); return (float(spearmanr(a[m], b[m])[0]), int(m.sum())) if m.sum() > 3 else (np.nan, int(m.sum()))

if __name__ == '__main__':
    if '--smoke' in sys.argv: OUT = os.path.join(HERE, 'out', 'inv1_field_smoke'); FIG = os.path.join(HERE, 'inv1_scratch')   # smoke tests only
    os.makedirs(FIG, exist_ok=True)
    seeds = sorted({int(os.path.basename(f).split('_r')[1].split('_')[0]) for f in glob.glob(os.path.join(OUT, 'main2_r*_*.json'))})
    B1 = {s: best(f'main1_r{s}') for s in seeds}; B2 = {s: best(f'main2_r{s}') for s in seeds}
    N1, N2 = B1[seeds[0]]['names'], B2[seeds[0]]['names']
    BL = {s: json.load(open(os.path.join(OUT, f'baseline_r{s}.json'))) for s in seeds}
    gate = {s: dict(heldout_pre_inv1=round(B1[s]['heldout']['rms_whitened'], 3), heldout_pre_v11=round(BL[s]['pre_heldout']['rms_whitened'], 3),
                    PASS=bool(B1[s]['heldout']['rms_whitened'] < BL[s]['pre_heldout']['rms_whitened'])) for s in seeds}
    passing = [s for s in seeds if gate[s]['PASS']]; weak = len(passing) < 5; use = seeds if weak else passing
    fit1 = {s: B1[s]['fitted']['chi2'] / B1[s]['fitted']['n'] for s in seeds}; best5 = sorted(seeds, key=lambda s: fit1[s])[:5]
    D = dict(seeds=seeds, G1=dict(per_realisation=gate, passing=passing, GATE_WEAK=weak, used=use),
             stage1=table([B1[s] for s in use], N1), stage2=table([B2[s] for s in use], N2),
             stage1_all10=table(list(B1.values()), N1), stage2_all10=table(list(B2.values()), N2),
             S1_best5=dict(seeds=best5, stage1_chi2_per_row={s: round(fit1[s], 3) for s in best5}, stage2=table([B2[s] for s in best5], N2),
                           heldout_post_rms_best5=round(float(np.median([B2[s]['heldout']['rms_whitened'] for s in best5])), 3),
                           heldout_post_rms_all10=round(float(np.median([B2[s]['heldout']['rms_whitened'] for s in seeds])), 3)))
    st = {s: dict(main1=[json.load(open(f))['cost'] for f in glob.glob(os.path.join(OUT, f'main1_r{s}_*.json'))],
                  main2=[json.load(open(f))['cost'] for f in glob.glob(os.path.join(OUT, f'main2_r{s}_*.json'))]) for s in seeds}
    D['start_cost_spread'] = {s: {k: (round(max(v) - min(v), 3) if v else None) for k, v in d.items()} for s, d in st.items()}
    T2 = D['stage2']
    dlogD = {}
    for e in [n[len('dlogT_'):] for n in N2 if n.startswith('dlogT_')]:
        t, s_ = T2[f'dlogT_{e}'], T2[f'dlogS_{e}']
        dlogD[e] = round(t['median'] - s_['median'], 3) if (t['resolved'] and s_['resolved']) else ('dlogT only (dlogS not resolvable)' if t['resolved'] else 'not resolvable')
    D['dlogD'] = dlogD
    # R1
    early = [s for s in use if s in (27, 31, 32, 33, 34)]   ; r1 = {}   # amendment 7 Dec 16:25: first 5 connected realisations (G1: among those used)
    for n in N2:
        if n.startswith('dlogT_') and T2[n]['resolved'] and early:
            m5 = float(np.median([B2[s]['x'][N2.index(n)] for s in early])); r1[n] = dict(median_first5=round(m5, 3), median_all=T2[n]['median'], shift=round(abs(m5 - T2[n]['median']), 3))
    D['R1'] = dict(per_element=r1, EXTEND=bool(any(v['shift'] > R1_TOL for v in r1.values())) or len(seeds) < 10, n_seeds=len(seeds), n_used=len(use))
    # R2
    DD = {s: best(f'dd_r{s}') for s in seeds}; IN = {s: best(f'indep_r{s}') for s in seeds}; r2 = {}
    for j, n in enumerate(N2):
        if not T2[n]['resolved']: continue
        main = T2[n]['median']
        dd = [DD[s]['x'][j] for s in use if DD[s]] ; ind = [IN[s]['x'][j] - B2[s]['base'][j] for s in use if IN[s]]
        mdd = float(np.median(dd)) if dd else np.nan; mind = float(np.median(ind)) if ind else np.nan
        ok = bool(np.isfinite(mdd) and np.isfinite(mind) and np.sign(mdd) == np.sign(main) and abs(mdd - main) <= R2_TOL and np.sign(mind) == np.sign(main))
        r2[n] = dict(main=main, double_difference=round(mdd, 3), independent=round(mind, 3), n_dd=len(dd), n_indep=len(ind), ROBUST=ok)
    D['R2'] = r2
    # R3
    hb2 = float(np.median([BL[s]['post_heldout']['rms_whitened'] for s in use])); hi2 = float(np.median([B2[s]['heldout']['rms_whitened'] for s in use]))
    hb1 = float(np.median([BL[s]['pre_heldout']['rms_whitened'] for s in use])); hi1 = float(np.median([B1[s]['heldout']['rms_whitened'] for s in use]))
    D['R3'] = dict(post_heldout_rms_baseline=round(hb2, 3), post_heldout_rms_inv1=round(hi2, 3), gain_post=round(1 - hi2 / hb2, 3), PREDICTIVE=bool(hi2 <= (1 - R3_GAIN) * hb2),
                   pre_heldout_rms_baseline=round(hb1, 3), pre_heldout_rms_inv1=round(hi1, 3), gain_pre=round(1 - hi1 / hb1, 3))
    # descriptive
    D['fit'] = dict(stage1_chi2_per_row=round(float(np.median([B1[s]['fitted']['chi2'] / B1[s]['fitted']['n'] for s in seeds])), 3),
                    stage2_chi2_per_row=round(float(np.median([B2[s]['fitted']['chi2'] / B2[s]['fitted']['n'] for s in seeds])), 3),
                    baseline_pre_chi2_per_row=round(float(np.median([BL[s]['pre_fit']['chi2'] / BL[s]['pre_fit']['n'] for s in seeds])), 3),
                    baseline_post_chi2_per_row=round(float(np.median([BL[s]['post_fit']['chi2'] / BL[s]['post_fit']['n'] for s in seeds])), 3))
    F = pd.read_csv(os.path.join(DATA, 'cri_paired_D_v12.csv')); fit = [(r.source, r.obs) for r in F.itertuples() if not r.obs.startswith('prp')]
    md = []
    for p in fit:
        v = []
        for s in seeds:
            a, b = B1[s]['features'].get(f'{p[0]}>{p[1]}'), B2[s]['features'].get(f'{p[0]}>{p[1]}')
            v.append((b['logT'] - b['logS']) - (a['logT'] - a['logS']) if a and b and a['logT'] is not None and b['logT'] is not None else np.nan)
        md.append(np.nanmedian(v) if np.isfinite(v).any() else np.nan)
    fd = np.array([F[(F.source == p[0]) & (F.obs == p[1])].dlogD_theis.iloc[0] for p in fit], float)
    rho, n = spearman(np.array(md, float), fd); D['pair_rho_fitted_pairs'] = dict(rho=None if not np.isfinite(rho) else round(rho, 3), n=n, note='fitted pairs: not an independent test')
    for chk, pat in (('c3_priorC', 'priorC'), ('c4_floor0p05', 'floor0p052'), ('c4_floor0p2', 'floor0p22')):
        R = [b for b in (best(f'{pat}_r{s}') for s in seeds) if b]
        if R:
            off = len(N1) if pat == 'priorC' else 0
            D[chk] = {n: round(float(np.median([b['x'][off + j] for b in R])), 3) for j, n in enumerate(N2)}; D[chk]['n'] = len(R)
    fo = os.path.join(FIG, 'inv1_field_summary.json'); k = 1
    while os.path.exists(fo): fo = os.path.join(FIG, f'inv1_field_summary_{k}.json'); k += 1
    json.dump(D, open(fo, 'w'), indent=1)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    f, ax = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw=dict(width_ratios=[3, 1]))
    y = np.arange(len(N2)); a = ax[0]
    for j, n in enumerate(N2):
        t = T2[n]; c = 'k' if t['resolved'] else '0.65'
        a.plot([t['p10'], t['p90']], [j, j], color=c, lw=2.5, alpha=0.5, solid_capstyle='butt'); a.plot(t['median'], j, 'o', color=c, mfc=c if t['resolved'] else 'w', ms=4)
        if n in r2: a.plot(r2[n]['double_difference'], j + 0.25, 'v', color='#1f77b4', ms=4); a.plot(r2[n]['independent'], j - 0.25, '^', color='#ff7f0e', ms=4)
    a.set_yticks(y); a.set_yticklabels(N2, fontsize=6); a.invert_yaxis(); a.axvline(0, color='0.85', lw=0.6, zorder=0); a.tick_params(labelsize=6)
    a.set_xlabel('stimulation change (log10), median and 10-90 % over realisations', fontsize=7)
    a.plot([], [], 'o', color='k', ms=4, label='resolved'); a.plot([], [], 'o', color='0.65', mfc='w', ms=4, label='not resolvable')
    a.plot([], [], 'v', color='#1f77b4', ms=4, label='double difference'); a.plot([], [], '^', color='#ff7f0e', ms=4, label='independent fit'); a.legend(fontsize=5, loc='lower right')
    b = ax[1]; b.bar([0, 1], [hb2, hi2], color=['0.7', 'k'], width=0.6); b.set_xticks([0, 1]); b.set_xticklabels(['v11', 'INV1'], fontsize=7); b.tick_params(labelsize=6)
    b.set_ylabel('held-out RMS (whitened), post', fontsize=7); b.set_title('PRP pairs (not fitted)', fontsize=7); f.tight_layout()
    stem = os.path.join(FIG, 'inv1_field_changes'); k = 1
    while os.path.exists(stem + '.png'): stem = os.path.join(FIG, f'inv1_field_changes_{k}'); k += 1
    for e in ('png', 'pdf'): f.savefig(f'{stem}.{e}', dpi=200)
    print('seeds', seeds, 'G1 passing', passing, 'used', use, 'GATE_WEAK' if weak else ''); print('S1 best5', best5, D['S1_best5']['heldout_post_rms_best5'], 'vs all10', D['S1_best5']['heldout_post_rms_all10']); print('R1 EXTEND' if D['R1']['EXTEND'] else 'R1 ok'); print('R3', D['R3']); print('dlogD', dlogD)
    for n, v in r2.items(): print('R2', n, v)
    print('written', fo, stem + '.png')
