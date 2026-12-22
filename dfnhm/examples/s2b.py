"""S2b: within-source test of the FLD3 seismicity-flow link (pre-registered 12 Dec 2026, before any S2b output; pre-registration requested by Bernard 12:09; run after his approval of these choices).

Question: within the same source interval, are pairs that GAINED a cross-hole response after stimulation more seismically marked than
pairs that responded both times? FLD3 S2 found this pooled (median share 0.052 vs 0.037, above all rotations); a post hoc check
(12 Dec, descriptive) found it mixed within sources (4 of 7). S2b removes between-source composition by permuting labels within source.

Data (frozen, tag fld3-results-2026-12-12): out/fld3/pairs.csv, class at 3 sigma (class_3), seis_share = share of HS events (HS1-HS5, HS8) within
2 m of the straight source-observer path (fs8_moment catalogue). Nothing is re-derived from raw records.

Primary test (P):
  - strata: sources with >= 1 'gained' and >= 1 'both' pair (7 sources; 19 - 6 = 13 gained, 50 both; inj1p2 has no 'both' and drops out).
  - statistic: stratified rank sum (van Elteren type). Within each stratum, mid-ranks of seis_share among its gained+both pairs; the
    stratum score is (mean rank of gained - mean rank of all) / (n_s + 1); T = sum over strata of score * w_s, w_s = n_gained_s * n_both_s
    / (n_s + 1) (van Elteren weights). One-sided: gained > both.
  - null: labels permuted within each stratum, 100 000 Monte Carlo permutations, seed 2026121201; p = (1 + #{T* >= T}) / (1 + 100 000).
  - power check (before reading P): 1000 simulations; in each, labels are randomly reassigned within strata (same counts) and the
    shares of the 'gained' labels are multiplied by 1.4 (the pooled ratio 0.052/0.037) and capped at 1; each simulation is tested with
    2000 permutations at alpha 0.05. POWER_OK if detection >= 0.5.
  - reading: SUPPORTED WITHIN SOURCE if p < 0.05; NOT SUPPORTED if p >= 0.05 and POWER_OK; UNDERPOWERED otherwise.

Secondary (descriptive, reported whatever P says; not used for the verdict):
  S1  gained vs 'neither' within source (strata: sources with both classes) - is a gain more marked than no response?
  S2  P recomputed with seis_share restricted to the events of the single HS stimulation whose injection-interval midpoint is nearest
      the path midpoint (local seismicity only).
  S3  P at the 2-sigma and 5-sigma classes (class_2, class_5).
  S4  leave-one-source-out: P recomputed with each stratum dropped (does one source carry it?).

  python s2b.py   -> out/s2b/s2b_result.json, figures_out/s2b_summary.json  (refuses to overwrite)"""
import os, sys, json, numpy as np, pandas as pd
from scipy.stats import rankdata
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import os as _os; _SFX = _os.environ.get('S2_SUFFIX', ''); OUTD, SUM = 'out/s2b' + _SFX, 'figures_out/s2b_summary' + _SFX + '.json'
NPERM, NSIM, NPERM_SIM, SEED, FACTOR, ALPHA = 100_000, 1000, 2000, 2026121201, 1.4, 0.05


def strata(T, a='gained', b='both', col='class_3', val='seis_share'):
    out = []
    for s, d in T.groupby('source'):
        d = d[d[col].isin([a, b])]
        if (d[col] == a).any() and (d[col] == b).any(): out.append((s, d[val].values.astype(float), (d[col] == a).values))
    return out


def stat(x, g):
    n = len(x); r = rankdata(x); ng = g.sum(); nb = n - ng
    return ((r[g].mean() - r.mean()) / (n + 1)) * (ng * nb / (n + 1))


def test(S, nperm, rng):
    T0 = sum(stat(x, g) for _, x, g in S); Ts = np.zeros(nperm)
    for _, x, g in S:
        n, ng = len(x), g.sum(); r = rankdata(x); nb = n - ng; w = ng * nb / (n + 1)
        idx = np.argsort(rng.random((nperm, n)), axis=1)[:, :ng]
        Ts += ((r[idx].mean(axis=1) - r.mean()) / (n + 1)) * w
    return float(T0), float((1 + (Ts >= T0 - 1e-12).sum()) / (1 + nperm))


def power(S, rng):
    hit = 0
    for _ in range(NSIM):
        Sp = []
        for s, x, g in S:
            gp = np.zeros(len(x), bool); gp[rng.choice(len(x), g.sum(), replace=False)] = True
            xp = x.copy(); xp[gp] = np.minimum(1.0, xp[gp] * FACTOR); Sp.append((s, xp, gp))
        hit += test(Sp, NPERM_SIM, rng)[1] < ALPHA
    return hit / NSIM


def local_share(T):
    import fs8_moment as F
    sh = []
    for r in T.itertuples():
        a, b = F.mid(r.source), F.mid(r.obs); m = (a + b) / 2
        h = min(F.ORDER, key=lambda k: np.linalg.norm(F.mid(F.INJ[k]) - m)); P = F.P0[F.HSv == h]
        sh.append(float(np.mean(F.segdist(P, a, b) <= 2.0)))
    return np.array(sh)


def main():
    assert not os.path.exists(SUM) and not os.path.exists(OUTD), 'S2b outputs exist'
    os.makedirs(OUTD); T = pd.read_csv(_os.path.join(_os.environ.get('FLD3_OUT', 'out/fld3'), 'pairs.csv')); rng = np.random.default_rng(SEED)
    S = strata(T); pw = power(S, rng); POWER_OK = pw >= 0.5          # power before the primary
    T0, p = test(S, NPERM, rng)
    verdict = 'SUPPORTED WITHIN SOURCE' if p < ALPHA else ('NOT SUPPORTED' if POWER_OK else 'UNDERPOWERED')
    res = dict(primary=dict(strata=[(s, int(g.sum()), int((~g).sum())) for s, _, g in S], T=T0, p=p, power=pw, POWER_OK=POWER_OK, VERDICT=verdict))
    sec = {}
    sec['S1_gained_vs_neither'] = dict(zip(('T', 'p'), test(strata(T, 'gained', 'neither'), NPERM, rng)))
    T2 = T.copy(); T2['seis_share'] = local_share(T); T2[['source', 'obs', 'seis_share']].to_csv(f'{OUTD}/local_share.csv', index=False)
    sec['S2_local_HS'] = dict(zip(('T', 'p'), test(strata(T2), NPERM, rng)))
    for c in ('class_2', 'class_5'): sec[f'S3_{c}'] = dict(zip(('T', 'p'), test(strata(T, col=c), NPERM, rng)))
    sec['S4_leave_one_out'] = {s: test([z for z in S if z[0] != s], 20_000, rng)[1] for s, _, _ in S}
    res['secondary_descriptive'] = sec
    json.dump(res, open(f'{OUTD}/s2b_result.json', 'w'), indent=1); json.dump(res, open(SUM, 'w'), indent=1); print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
