"""S2d: are the cross-hole pairs that GAINED a response closer to the S1 stimulation intervals (large local gains, Krietsch 2020 Table 6.1)
than the pairs that responded both times? Pre-registered 12 Dec 2026 before any S2d output (Bernard: go ahead, 20:25).

Field facts used (not fitted): Krietsch (2020) Table 6.1 interval transmissivity pre -> post: S1 stimulations HS2 (+1.9 log), HS3 (+2.7),
HS8 (+2.4), HS1 (+3.3); S3 stimulations HS5 (+0.7), HS4 (0). HS interval geometry: ISC_interval_coordinates rows 'HS* (INJ*)'.
Data: FLD3 pairs (tag fld3-results-2026-12-12), class at 3 sigma; straight source-observer path between interval midpoints (3D).
Statistic per pair:
  primary   delta = d_S1 - d_S3, with d_S1 / d_S3 = minimum 3D distance from the pair path to the S1 / S3 HS interval segments
            (negative = closer to an S1 stimulation).
Test (as S2b): stratified by source (sources with >= 1 gained and >= 1 both pair), van Elteren-weighted mid-rank statistic, one-sided
  gained has LOWER delta than both (labels permuted within source, 100 000 permutations, seed 2026121204). Power check first (1000
  simulations, planted shift: gained labels' delta - 2 m, 2000 permutations each); POWER_OK if detection >= 0.5.
Readings: p < 0.05 -> SUPPORTED (gains closer to S1 stimulations); p >= 0.05 and POWER_OK -> NOT SUPPORTED; else UNDERPOWERED.
Secondary (descriptive): (a) gain-weighted proximity G = sum_h dlogT_h exp(-d_h / 5 m) over the 6 HS intervals, gained > both, same test;
  (b) gained vs neither on delta; (c) the 2-sigma and 5-sigma classes.
  python s2d.py -> out/s2d/s2d_result.json, figures_out/s2d_summary.json (refuses to overwrite)"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import s2b, fs8_moment as F
import os as _os; _SFX = _os.environ.get('S2_SUFFIX', ''); OUTD, SUM = 'out/s2d' + _SFX, 'figures_out/s2d_summary' + _SFX + '.json'; SEED = 2026121204
DLOGT = dict(HS2=1.9, HS3=2.7, HS8=2.4, HS1=3.3, HS5=0.7, HS4=0.0); S1H, S3H = ('HS2', 'HS3', 'HS8', 'HS1'), ('HS4', 'HS5')


def segseg(a, b, c, d, n=200):
    t = np.linspace(0, 1, n)[:, None]; P = a + t * (b - a); cd = d - c; u = np.clip(((P - c) @ cd) / max(cd @ cd, 1e-12), 0, 1)
    return float(np.min(np.linalg.norm(P - (c + u[:, None] * cd), axis=1)))


def prep():
    IC = pd.read_csv('../../data/ISC_interval_coordinates.csv'); hs = {}
    for r in IC.itertuples():
        nm = r.interval.split(' ')[0]
        if nm in DLOGT: hs[nm] = (np.array([r.x_top, r.y_top, r.z_top], float), np.array([r.x_bot, r.y_bot, r.z_bot], float))
    assert set(hs) == set(DLOGT), hs.keys()
    T = pd.read_csv(_os.path.join(_os.environ.get('FLD3_OUT', 'out/fld3'), 'pairs.csv'))
    for h, (c, d) in hs.items(): T[f'd_{h}'] = [segseg(F.mid(s), F.mid(o), c, d) for s, o in zip(T.source, T.obs)]
    T['d_S1'] = T[[f'd_{h}' for h in S1H]].min(1); T['d_S3'] = T[[f'd_{h}' for h in S3H]].min(1); T['delta'] = T.d_S1 - T.d_S3
    T['G'] = sum(DLOGT[h] * np.exp(-T[f'd_{h}'] / 5.0) for h in DLOGT); return T


def lower_test(T, a, b, col, val, nperm, rng):   # one-sided: a has LOWER val than b -> test on -val
    T2 = T.copy(); T2['neg'] = -T2[val]; return s2b.test(s2b.strata(T2, a, b, col=col, val='neg'), nperm, rng)


def main():
    assert not os.path.exists(SUM) and not os.path.exists(OUTD); os.makedirs(OUTD); T = prep(); rng = np.random.default_rng(SEED)
    T2 = T.copy(); T2['neg'] = -T2.delta; S = s2b.strata(T2, 'gained', 'both', col='class_3', val='neg')
    hit = 0
    for _ in range(1000):                                         # power: planted shift of -2 m in delta (i.e. +2 in neg)
        Sp = []
        for s, x, g in S:
            gp = np.zeros(len(x), bool); gp[rng.choice(len(x), g.sum(), replace=False)] = True; xp = x.copy(); xp[gp] += 2.0; Sp.append((s, xp, gp))
        hit += s2b.test(Sp, 2000, rng)[1] < 0.05
    pw = hit / 1000; T0, p = s2b.test(S, 100_000, rng)
    v = 'SUPPORTED' if p < 0.05 else ('NOT SUPPORTED' if pw >= 0.5 else 'UNDERPOWERED')
    res = dict(primary=dict(strata=[(s, int(g.sum()), int((~g).sum())) for s, _, g in S], T=T0, p=p, power=pw, VERDICT=v,
                            median_delta_gained=float(T[T.class_3 == 'gained'].delta.median()), median_delta_both=float(T[T.class_3 == 'both'].delta.median())))
    sec = {}
    sec['a_G_gained_gt_both'] = dict(zip(('T', 'p'), s2b.test(s2b.strata(T, 'gained', 'both', col='class_3', val='G'), 100_000, rng)))
    sec['b_delta_gained_vs_neither'] = dict(zip(('T', 'p'), lower_test(T, 'gained', 'neither', 'class_3', 'delta', 100_000, rng)))
    for c in ('class_2', 'class_5'): sec[f'c_{c}'] = dict(zip(('T', 'p'), lower_test(T, 'gained', 'both', c, 'delta', 100_000, rng)))
    res['secondary_descriptive'] = sec
    T[['source', 'obs', 'class_3', 'd_S1', 'd_S3', 'delta', 'G'] + [f'd_{h}' for h in DLOGT]].to_csv(f'{OUTD}/pairs_s2d.csv', index=False)
    json.dump(res, open(f'{OUTD}/s2d_result.json', 'x'), indent=1); json.dump(res, open(SUM, 'x'), indent=1); print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
