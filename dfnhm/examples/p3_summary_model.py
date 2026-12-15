"""A4 (tag v15-A4-prereg-20261215): p3_summary.py applied unchanged to out/p3_<model> (usage: python p3_summary_model.py mb|v15), plus the A4 additions
(descriptive, no new verdicts): HS2 flag (LOO_HS2, attribution recomputed without HS2), secondary variant S (C and predictions by step),
tunnel sensitivity of the variant-A step predictions (TA, TB, best fits). Original docstring:
Phase 3 summary: applies the rules of p3_prereg.md (tag p3-prereg-20261213) to the frozen outputs in out/p3.
Implementation notes (logged; not changes of rule): (a) field test (i) uses the pairs whose source is in the model's test design (7 sources);
the field count is restricted to the same pairs for the comparison. (b) test (iii) compares CHANGES of interval log T (model: 3 log10 of the
flow-weighted interval aperture ratio over the fractures crossing the interval; field: measured dlog k), because baseline absolute values
carry the Phase 2 interval offset. (c) P2 'barely changes' is reported as values with |dL90| and dlogT*_tun, no verdict was fixed for it."""
import os, sys, json, glob, numpy as np, pandas as pd
MODEL = sys.argv[1]; assert MODEL in ('mb', 'v15')
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
OUT, SUM = f'out/p3_{MODEL}', f'figures_out/p3_{MODEL}_summary.json'; assert not os.path.exists(SUM)
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']; S1HS = ['HS2', 'HS3', 'HS8', 'HS1']; S3HS = ['HS4', 'HS5']
INJ = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1'); S1IV = {INJ[h] for h in S1HS}
L = lambda p: json.load(open(p)); S = {}
# ---- attribution (section 7)
att = {}
for var in ('A', 'B'):
    R = [L(f) for f in sorted(glob.glob(f'{OUT}/loo_r*_{var}.json'))]
    top = [max(r['loo'], key=r['loo'].get) for r in R]; freq = {h: top.count(h) / len(R) for h in ORDER}
    att[var] = dict(n=len(R), first_freq=freq, loo_median={h: float(np.median([r['loo'][h] for r in R])) for h in ORDER},
                    step_median={h: float(np.median([r['step_inc'][h] for r in R])) for h in ORDER},
                    dC_median=float(np.median([r['C_full'] - r['C_base'] for r in R])),
                    S1_share_loo=float(np.median([sum(max(r['loo'][h], 0) for h in S1HS) / max(sum(max(v, 0) for v in r['loo'].values()), 1e-12) for r in R])))
dom = [h for h in ORDER if att['A']['first_freq'][h] >= 0.8 and att['B']['first_freq'][h] >= 0.8]
S['attribution'] = dict(per_variant=att, most_important=dom[0] if dom else 'not resolved')
# ---- field test (section 8)
FL = pd.read_csv('out/fld3/pairs.csv'); P = pd.read_csv('../../data/cri_paired_D.csv'); fieldD = float(np.median(np.log10(P.D1 / P.D0)))
A_ = pd.read_csv('/home/claude/isc_in/src/data/aperture_all_intervals.csv', index_col=0)
ft = {}
for var in ('A', 'B', 'A+C4', 'replayA'):
    R = [L(f) for f in sorted(glob.glob(f'{OUT}/field_r*_{var}.json'))]; R = [r for r in R if r.get('representable', True)]
    if not R: ft[var] = dict(n=0); continue
    pairs = set(R[0]['dp_end_pre']); fsub = FL[[f'{a}>{b}' in pairs for a, b in zip(FL.source, FL.obs)]]
    fg = fsub[fsub.class_3 == 'gained']; f_s1 = float(np.mean([(a in S1IV) or (b in S1IV) for a, b in zip(fg.source, fg.obs)])) if len(fg) else np.nan
    newc, s1f, dD, rms = [], [], [], []
    for r in R:
        g = [p for p in r['dp_end_pre'] if r['dp_end_pre'][p] < 0.03 and r['dp_end_post'][p] >= 0.03]; newc.append(len(g))
        s1f.append(float(np.mean([any(e in S1IV for e in p.split('>')) for p in g])) if g else np.nan)
        dD.append(float(np.nanmedian([r['logD_post'][p] - r['logD_pre'][p] for p in r['logD_pre'] if p in r['logD_post']])))
        mod = {h: 3 * np.log10(r['iv_b_post'][h] / r['iv_b_pre'][h]) for h in ORDER if r['iv_b_pre'][h] and np.isfinite(r['iv_b_pre'][h])}
        rms.append(float(np.sqrt(np.mean([(mod[h] - A_.loc[INJ[h], 'dlogk']) ** 2 for h in mod]))))
    s1_pool = float(np.nanmean([x for x in s1f if np.isfinite(x)])) if any(np.isfinite(s1f)) else np.nan
    ft[var] = dict(n_networks=len(R), field_gained_same_pairs=int(len(fg)), field_S1_frac=f_s1, model_new_median=float(np.median(newc)), model_new=newc,
                   model_S1_frac_mean=s1_pool, verdict_i='CONSISTENT' if s1_pool >= 0.5 else 'NOT CONSISTENT',
                   dlogD_field=fieldD, dlogD_model_p10_p50_p90=np.percentile(dD, [10, 50, 90]).tolist(),
                   verdict_ii='CONSISTENT' if np.percentile(dD, 10) <= fieldD <= np.percentile(dD, 90) else 'NOT CONSISTENT',
                   iv_rms_median=float(np.median(rms)), verdict_iii='CONSISTENT' if np.median(rms) <= 0.35 else 'NOT CONSISTENT')
S['field_test'] = ft
# ---- predictions (section 9), best fits, steps
pr = {}
for var in ('A', 'B'):
    seeds = sorted({int(os.path.basename(f).split('_')[1][1:]) for f in glob.glob(f'{OUT}/steps_r*_{var}_base.json')})
    B0 = {s: L(f'{OUT}/steps_r{s}_{var}_base.json') for s in seeds}; B1 = {s: L(f'{OUT}/steps_r{s}_{var}_HS1.json') for s in seeds}
    p1 = [B1[s]['logTstar_w'] - B0[s]['logTstar_w'] for s in seeds]
    dl90 = [np.median([B1[s]['M2'][k]['L90'] - B0[s]['M2'][k]['L90'] for k in B0[s]['M2'] if k in B1[s]['M2']]) for s in seeds]
    dtt = [B1[s]['logTstar_tun'] - B0[s]['logTstar_tun'] for s in seeds]
    dd = lambda s, hs: np.median([B1[s]['M4'][h]['d_int'] - B0[s]['M4'][h]['d_int'] for h in hs if h in B0[s]['M4'] and h in B1[s]['M4']])
    p3 = [dd(s, S1HS) > dd(s, S3HS) for s in seeds]
    pr[var] = dict(P1_dlogTstar_w=p1, P1_rises_in=int(sum(v > 0 for v in p1)), P2_dL90_median=float(np.median(dl90)), P2_dlogTstar_tun_median=float(np.median(dtt)),
                   P3_S1_dint_rise_gt_S3_in=int(sum(p3)), P3_dint_S1=float(np.median([dd(s, S1HS) for s in seeds])), P3_dint_S3=float(np.median([dd(s, S3HS) for s in seeds])),
                   P4_S1_share_of_positive_LOO=att[var]['S1_share_loo'], n=len(seeds),
                   C_by_step_median={st: float(np.median([L(f'{OUT}/steps_r{s}_{var}_{st}.json')['C'] for s in seeds])) for st in ['base'] + ORDER})
S['predictions'] = pr
# ---- A4 additions (descriptive)
hs2 = {}
for var in ('A', 'B'):
    R = [L(f) for f in sorted(glob.glob(f'{OUT}/loo_r*_{var}.json'))]; rest = [h for h in ORDER if h != 'HS2']
    top = [max(rest, key=lambda h: r['loo'][h]) for r in R]
    hs2[var] = dict(LOO_HS2_median=float(np.median([r['loo']['HS2'] for r in R])), HS2_first_freq=att[var]['first_freq']['HS2'],
                    first_freq_without_HS2={h: top.count(h) / len(R) for h in rest},
                    S1_share_loo_without_HS2=float(np.median([sum(max(r['loo'][h], 0) for h in ['HS3', 'HS8', 'HS1']) / max(sum(max(r['loo'][h], 0) for h in rest), 1e-12) for r in R])))
dom2 = [h for h in ORDER if h != 'HS2' and hs2['A']['first_freq_without_HS2'][h] >= 0.8 and hs2['B']['first_freq_without_HS2'][h] >= 0.8]
S['A4_HS2_flag'] = dict(per_variant=hs2, most_important_without_HS2=dom2[0] if dom2 else 'not resolved')
def step_preds(files_fn, seeds):
    B0 = {s: L(files_fn(s, 'base')) for s in seeds}; B1 = {s: L(files_fn(s, 'HS1')) for s in seeds}
    dd = lambda s, hs: np.median([B1[s]['M4'][h]['d_int'] - B0[s]['M4'][h]['d_int'] for h in hs if h in B0[s]['M4'] and h in B1[s]['M4']])
    return dict(P1_rises_in=int(sum(B1[s]['logTstar_w'] > B0[s]['logTstar_w'] for s in seeds)), n=len(seeds),
                P2_dL90_median=float(np.median([np.median([B1[s]['M2'][k]['L90'] - B0[s]['M2'][k]['L90'] for k in B0[s]['M2'] if k in B1[s]['M2']]) for s in seeds])),
                P3_S1_dint_rise_gt_S3_in=int(sum(dd(s, S1HS) > dd(s, S3HS) for s in seeds)),
                C_by_step_median={st: float(np.median([L(files_fn(s, st))['C'] for s in seeds])) for st in ['base'] + ORDER})
seedsS = sorted({int(os.path.basename(f).split('_')[1][1:]) for f in glob.glob(f'{OUT}/secondary_r*_base.json')})
S['A4_secondary_S'] = step_preds(lambda s, st: f'{OUT}/secondary_r{s}_{st}.json', seedsS)
tun = {}
for tv in ('TA', 'TB'):
    T = f'out/p3_{MODEL}_tun'; seedsT = sorted({int(os.path.basename(f).split('_')[1][1:]) for f in glob.glob(f'{T}/steps_r*_A_base_{tv}.json')})
    tun[tv] = step_preds(lambda s, st, T=T, tv=tv: f'{T}/steps_r{s}_A_{st}_{tv}.json', seedsT)
S['A4_tunnel_stepsA'] = dict(base=dict(P1_rises_in=pr['A']['P1_rises_in'], P2_dL90_median=pr['A']['P2_dL90_median'], P3_S1_dint_rise_gt_S3_in=pr['A']['P3_S1_dint_rise_gt_S3_in'], C_by_step_median=pr['A']['C_by_step_median']), **tun)
S['model'] = MODEL
json.dump(S, open(SUM, 'x'), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
