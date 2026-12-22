"""S2c: are RESPONDING cross-hole paths more seismically marked than NON-RESPONDING ones once source and distance are controlled?
Pre-registered 12 Dec 2026 (Bernard asked 12:20), before any S2c output.

Why: S2b (tag s2b-results-2026-12-12) did not support gained > both within source. A post hoc check then found responding paths
(class_3 'both' or 'gained', after stimulation) far more seismically marked than 'neither' within source (p 3e-4), but responding paths are
shorter (median ~9 vs 15 m) and nearer the stimulated intervals. S2c tests whether the association survives distance control.

Data (frozen): out/fld3/pairs.csv (tag fld3-results-2026-12-12). Response class at 3 sigma: RESP = 'both' or 'gained'; NONE = 'neither'
('lost' and 'not determinable' excluded). seis_share as in FLD3 (HS events, HS1-HS5 and HS8, within 2 m of the straight path).
L = distance between source and observer interval midpoints (fs8_moment.mid).

Primary (P): stratified permutation test, strata = source x L-bin, L-bins fixed at 5 m width (edges 0, 5, 10, 15, 20, 25, inf); only strata
with >= 1 RESP and >= 1 NONE count. Statistic and permutation exactly as S2b (van Elteren-weighted mid-rank statistic, one-sided
RESP > NONE, labels permuted within stratum, 100 000 permutations, seed 2026121202). Power check first, as S2b (1000 simulations,
RESP shares x 1.4 on random relabelling, 2000 permutations each, alpha 0.05); POWER_OK if detection >= 0.5.
Reading: SUPPORTED (DISTANCE-CONTROLLED) if p < 0.05; NOT SUPPORTED if p >= 0.05 and POWER_OK; UNDERPOWERED otherwise.

Secondary (descriptive, reported whatever P says):
  S1  3 m L-bins (edges 0, 3, ..., 24, inf).
  S2  additionally stratified by whether the observer interval is itself a stimulation (HS injection) interval (fs8_moment.INJ).
  S3  P restricted to pairs whose observer is NOT a stimulation interval.
  S4  P with RESP = 'both' only (pre-existing connections; drops gained).
  S5  logistic regression RESP ~ seis_share + log10 L + source fixed effects (statsmodels, if available): coefficient and 95 % CI.

  python s2c.py   -> out/s2c/s2c_result.json, figures_out/s2c_summary.json  (refuses to overwrite)"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import s2b, fs8_moment as F
import os as _os; _SFX = _os.environ.get('S2_SUFFIX', ''); OUTD, SUM = 'out/s2c' + _SFX, 'figures_out/s2c_summary' + _SFX + '.json'
SEED, NPERM = 2026121202, 100_000


def prep():
    T = pd.read_csv(_os.path.join(_os.environ.get('FLD3_OUT', 'out/fld3'), 'pairs.csv'))
    T['L'] = [float(np.linalg.norm(F.mid(o) - F.mid(s))) for s, o in zip(T.source, T.obs)]
    T['obs_stim'] = T.obs.isin(set(F.INJ.values()))
    T['grp'] = np.where(T.class_3.isin(['both', 'gained']), 'RESP', np.where(T.class_3 == 'neither', 'NONE', 'OTHER'))
    return T


def stratify(T, edges, extra=None, col='grp'):
    T = T.copy(); T['source_orig'] = T.source
    T['source'] = T.source + '|' + pd.cut(T.L, edges, right=False).astype(str) + ('|' + T[extra].astype(str) if extra else '')
    return s2b.strata(T, 'RESP', 'NONE', col=col)


def main():
    assert not os.path.exists(OUTD) and not os.path.exists(SUM), 'S2c outputs exist'
    os.makedirs(OUTD); T = prep(); rng = np.random.default_rng(SEED); E5 = [0, 5, 10, 15, 20, 25, np.inf]
    S = stratify(T, E5); pw = s2b.power(S, rng); ok = pw >= 0.5
    T0, p = s2b.test(S, NPERM, rng)
    v = 'SUPPORTED (DISTANCE-CONTROLLED)' if p < 0.05 else ('NOT SUPPORTED' if ok else 'UNDERPOWERED')
    res = dict(primary=dict(n_strata=len(S), n_resp=int(sum(g.sum() for _, _, g in S)), n_none=int(sum((~g).sum() for _, _, g in S)),
                            T=T0, p=p, power=pw, POWER_OK=ok, VERDICT=v))
    sec = {}
    sec['S1_3m_bins'] = dict(zip(('T', 'p'), s2b.test(stratify(T, list(range(0, 25, 3)) + [np.inf]), NPERM, rng)))
    sec['S2_plus_obs_stim'] = dict(zip(('T', 'p'), s2b.test(stratify(T, E5, extra='obs_stim'), NPERM, rng)))
    sec['S3_obs_not_stim'] = dict(zip(('T', 'p'), s2b.test(stratify(T[~T.obs_stim], E5), NPERM, rng)))
    T4 = T.copy(); T4.loc[T4.class_3 == 'gained', 'grp'] = 'OTHER'
    sec['S4_both_only'] = dict(zip(('T', 'p'), s2b.test(stratify(T4, E5), NPERM, rng)))
    try:
        import statsmodels.formula.api as smf
        D = T[T.grp != 'OTHER'].assign(y=lambda d: (d.grp == 'RESP').astype(int), lL=lambda d: np.log10(d.L))
        m = smf.logit('y ~ seis_share + lL + C(source)', D).fit(disp=0, method='bfgs', maxiter=2000)
        ci = m.conf_int().loc['seis_share']; sec['S5_logit'] = dict(coef=float(m.params['seis_share']), ci95=[float(ci[0]), float(ci[1])],
                                                                      coef_logL=float(m.params['lL']), n=int(len(D)))
    except Exception as e:
        sec['S5_logit'] = dict(error=repr(e))
    res['secondary_descriptive'] = sec
    T[['source', 'obs', 'class_3', 'grp', 'L', 'obs_stim', 'seis_share']].to_csv(f'{OUTD}/pairs_L.csv', index=False)
    json.dump(res, open(f'{OUTD}/s2c_result.json', 'w'), indent=1); json.dump(res, open(SUM, 'w'), indent=1); print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
