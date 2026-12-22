"""FLD3 = TOP1(d) + S2 (+ C4): do the gained field responses mark new connections? Pre-registered in the Docs log 11 Dec 20:15 and
12 Dec 00:20 (C4 addition); approved by Bernard 12 Dec 11:28. Raw records: preCri.zip / postCri.zip, folder '01_raw files', 1 Hz,
e_time from injection start, dp in kPa. Read from RAW (extracted from the uploads into an empty directory; a SHA-256 list of every raw
file used is written to the output).

Implementation choices fixed here before any record was analysed (beyond the pre-registration text):
  - sources: tested in both campaigns with a rate in the test inventories (analysis_file). Post test: the one in cri_paired_D_v12 if
    listed, otherwise the post test with the rate closest to the pre rate (ties: longest record).
  - observers: every channel recorded in both campaigns' files except the source interval itself.
  - durations: record length (last e_time); t* = min(pre, post); everything is evaluated on [0, t*].
  - running medians are centred, over 300 and 60 samples (1 Hz -> 300 s, 60 s).
  - reproduction gate (amended before running, see the Docs log 12 Dec): the 36 cri_paired_D pairs include quality-C fits, so the
    gate uses the 23 'usable' pairs (quality A/B in both campaigns): >= 21/23 must classify RESPONDS in both (same proportion as 34/36).
  - step 2 template: post running median (60 s) / Q_post on [0, t*], interpolated to the pre times; model dp_pre = a * Q_pre *
    template + c; residual block bootstrap with 300-sample blocks, 1000 draws, percentile 95 % interval of a. Lost pairs: post record
    against the pre template, same rule.
  - power: 20 NO RESPONSE pairs (pre records), the first 20 in (source, observer) order; for each, the template is the post response
    of a RESPONDS-both pair chosen with rng(20261212) among those with the same source if any, else any; signal = s * Q_pre *
    template, s in (0.1, 0.3, 0.5); WEAK EXISTING detection rates and the false-positive rate on the same records without signal.
  - S2: HS events from the FS8 catalogue selection (fs8_moment.E, all magnitudes) and the FS8 rotated-cloud null (48 rotations);
    per pair: share of HS events within 2 m of the straight source-observer segment (interval midpoints); 'cluster' = any HS cloud
    centroid within 2 m of the segment.
  - C4 (Villiger et al. 2021): events of data/seismic_catalogue_viewer.csv, HS4, y < 102.5 m, within 0.3 m of the 38/37 plane at offset
    79.96 m (as logged 12 Dec 00:20); C4-ADJACENT if the segment passes within 1 m of a C4 event or an endpoint is within 2.5 m.
Readings: as pre-registered (gate; step-1 counts at 2/3/5 sigma; step-2 classes and FIELD SUPPORTS THRESHOLD CROSSING / INDICATES NEW
CONNECTIONS / MIXED / UNDERPOWERED / descriptive if < 5 determinable gained pairs; S2 SEISMICALLY MARKED if gained median share > p95 of
the rotated null and > the both-responding median, descriptive unless >= 8 gained pairs; C4 Fisher test descriptive).
  python fld3.py  -> figures_out/fld3_summary.json, out/fld3/pairs.csv (refuse to overwrite)"""
import os, sys, json, glob, hashlib, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
RAW = os.environ.get('FLD3_RAW', '/home/claude/raw'); PRE = f'{RAW}/precri/preCri/01_raw files'; POST = f'{RAW}/postcri/postCri/01_raw files'
DA = os.path.join(HERE, '..', '..', 'data'); OUT = os.environ.get('FLD3_OUT', os.path.join(HERE, 'out', 'fld3')); SUM = os.environ.get('FLD3_SUM', 'figures_out/fld3_summary.json')  # env: input amendment 1 reruns
INV_PRE = os.environ.get('FLD3_INV_PRE', '/mnt/user-data/uploads/85cbd6f8-ISC_hydraulic_tests_pre_stimulation.csv')
INV_POST = os.environ.get('FLD3_INV_POST', '/mnt/user-data/uploads/9ef2f4e9-ISC_hydraulic_tests_post_stimulation.csv')
SEED = 20261212; NB = 1000; BLK = 300; used_files = []


def rd(path):
    used_files.append(path); return pd.read_csv(path, sep='\t')


def load(camp, src, test):
    base = PRE if camp == 'pre' else POST; suf = '' if camp == 'pre' else '_' + test.split('_')[-1]
    D = {}
    for kind in ('inj', 'mon'):
        f = f'{base}/{src}/cri_{src}_{kind}{suf}_bu.txt'
        if os.path.exists(f):
            d = rd(f); t = d.e_time.values.astype(float)
            for c in d.columns[1:]: D[c.replace('_', '')] = (t, d[c].values.astype(float))
    return D


def rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values


def stats(t, x, tstar):
    m = t <= tstar; t, x = t[m], x[m]
    if len(t) < 0.8 * tstar or np.all(np.isnan(x)): return None
    x = np.nan_to_num(x, nan=np.nanmedian(x)); sig = 1.4826 * np.median(np.abs(x - rmed(x, 300) - np.median(x - rmed(x, 300))))
    u = np.unique(np.round(x, 6)); q = float(np.min(np.diff(u))) if len(u) > 1 else 0.0
    A = np.median(x[t >= 0.95 * tstar]) - np.median(x[t <= 30]); r60 = rmed(x, 60)
    from scipy.stats import spearmanr
    rho = float(spearmanr(t, r60).statistic) if np.std(r60) > 0 else 0.0
    return dict(sigma=float(sig), q=q, A=float(A), rho=rho)


def classify(s, k=3.0):
    if s is None: return 'ND'
    if s['A'] > k * s['sigma'] + s['q'] and s['rho'] > 0.8: return 'RESPONDS'
    if s['A'] < s['sigma'] + s['q'] or s['rho'] < 0.3: return 'NO RESPONSE'
    return 'ND'


def amp_fit(tx, x, tt, tmpl, Q, tstar, rng):
    m = tx <= tstar; tx, x = tx[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); g = Q * np.interp(tx, tt, tmpl)
    X = np.c_[g, np.ones_like(g)]; b, *_ = np.linalg.lstsq(X, x, rcond=None); res = x - X @ b; n = len(x); nb = max(1, n // BLK); a = []
    for _ in range(NB):
        idx = np.concatenate([np.arange(s, min(s + BLK, n)) for s in rng.integers(0, max(n - BLK, 1), nb)])[:n]
        y = X @ b + res[idx] if len(idx) == n else X @ b + np.resize(res[idx], n)
        a.append(np.linalg.lstsq(X, y, rcond=None)[0][0])
    lo, hi = np.percentile(a, [2.5, 97.5]); return float(b[0]), float(lo), float(hi)


def amp_class(a, lo, hi):
    if lo > 0: return 'WEAK EXISTING'
    if hi < 0.10: return 'NEW-CONSISTENT'
    return 'ND'


def main():
    assert not os.path.exists(SUM) and not os.path.exists(os.path.join(OUT, 'pairs.csv')), 'outputs exist'
    ip, io = pd.read_csv(INV_PRE), pd.read_csv(INV_POST); ip, io = ip[ip.analysis_file.notna()], io[io.analysis_file.notna()]
    rpre = {r.analysis_file: r.rate_used_mL_min for r in ip.itertuples() if '_' not in r.analysis_file}
    rpost = {r.analysis_file: r.rate_used_mL_min for r in io.itertuples()}
    P12 = pd.read_csv(f'{DA}/cri_paired_D_v12.csv'); listed = dict(zip(P12.source, P12.post_test))
    out = []; plan = {}
    for src in sorted(rpre):
        cands = [k for k in rpost if k.startswith(src + '_') and os.path.exists(f'{POST}/{src}/cri_{src}_mon_{k.split("_")[1]}_bu.txt')]
        if not cands: continue
        _ov = dict(x.split('=') for x in os.environ.get('FLD3_POST_OVERRIDE', '').split(',') if x)
        if src in _ov and _ov[src] in cands: pt = _ov[src]
        elif src in listed and listed[src] in cands: pt = listed[src]
        else:
            lens = {k: len(load('post', src, k).get(next(iter(load('post', src, k))), ([], []))[0]) for k in cands}
            pt = sorted(cands, key=lambda k: (abs(rpost[k] - rpre[src]), -lens[k]))[0]
        Dp, Dq = load('pre', src, src), load('post', src, pt)
        if not Dp or not Dq: continue
        plan[src] = dict(post_test=pt, Qpre=rpre[src], Qpost=rpost[pt])
        for ob in sorted(set(Dp) & set(Dq)):
            if ob == src: continue
            (t0, x0), (t1, x1) = Dp[ob], Dq[ob]; ts = min(t0.max(), t1.max())
            s0, s1 = stats(t0, x0, ts), stats(t1, x1, ts)
            row = dict(source=src, obs=ob, post_test=pt, Qpre=rpre[src], Qpost=rpost[pt], tstar=ts)
            for k in (2.0, 3.0, 5.0):
                row[f'pre_{k:g}'] = classify(s0, k); row[f'post_{k:g}'] = classify(s1, k)
            for c, s in (('pre', s0), ('post', s1)):
                for kk in ('sigma', 'q', 'A', 'rho'): row[f'{c}_{kk}'] = None if s is None else s[kk]
            out.append(row)
    T = pd.DataFrame(out); os.makedirs(OUT, exist_ok=True)
    def cat(r, k='3'):
        a, b = r[f'pre_{k}'], r[f'post_{k}']
        if 'ND' in (a, b): return 'not determinable'
        return {('RESPONDS', 'RESPONDS'): 'both', ('NO RESPONSE', 'RESPONDS'): 'gained', ('RESPONDS', 'NO RESPONSE'): 'lost'}.get((a, b), 'neither')
    for k in ('2', '3', '5'): T[f'class_{k}'] = T.apply(lambda r: cat(r, k), axis=1)
    # reproduction gate
    U = P12[P12.usable]; g = []
    for r in U.itertuples():
        m = T[(T.source == r.source) & (T.obs == r.obs)]; g.append(bool(len(m) and m.iloc[0].class_3 == 'both'))
    gate = dict(n=len(g), n_both=int(sum(g)), PASS=bool(sum(g) >= 21), failed=[f'{r.source}>{r.obs}' for r, ok in zip(U.itertuples(), g) if not ok])
    res = dict(plan=plan, gate=gate, counts={k: T[f'class_{k}'].value_counts().to_dict() for k in ('2', '3', '5')}, n_pairs=len(T))
    if gate['PASS']:
        rng = np.random.default_rng(SEED); s2 = []
        def tmpl_of(r):
            D = load('post', r.source, r.post_test); t, x = D[r.obs]; m = t <= r.tstar; return t[m], rmed(x[m], 60) / r.Qpost
        def pre_tmpl(r):
            D = load('pre', r.source, r.source); t, x = D[r.obs]; m = t <= r.tstar; return t[m], rmed(x[m], 60) / r.Qpre
        for cls, rec_c, tpl_c, Qc in (('gained', 'pre', tmpl_of, 'Qpre'), ('lost', 'post', pre_tmpl, 'Qpost')):
            for r in T[T.class_3 == cls].itertuples():
                tt, tm = tpl_c(r); D = load(rec_c, r.source, r.source if rec_c == 'pre' else r.post_test); tx, x = D[r.obs]
                a, lo, hi = amp_fit(tx, x, tt, tm, getattr(r, Qc), r.tstar, rng)
                s2.append(dict(source=r.source, obs=r.obs, cls=cls, a=a, lo=lo, hi=hi, step2=amp_class(a, lo, hi)))
        S2 = pd.DataFrame(s2, columns=['source', 'obs', 'cls', 'a', 'lo', 'hi', 'step2'])
        # power
        NR = T[(T.pre_3 == 'NO RESPONSE')].sort_values(['source', 'obs']).head(20); BOTH = T[T.class_3 == 'both']; pw = {0.0: [], 0.1: [], 0.3: [], 0.5: []}
        prng = np.random.default_rng(SEED)
        for r in NR.itertuples():
            cand = BOTH[BOTH.source == r.source]; cand = cand if len(cand) else BOTH; b = cand.iloc[prng.integers(len(cand))]
            tt, tm = tmpl_of(b); D = load('pre', r.source, r.source); tx, x = D[r.obs]
            for s in pw:
                xs = x + s * r.Qpre * np.interp(tx, tt, tm, right=tm[-1])
                a, lo, hi = amp_fit(tx, xs, tt, tm, r.Qpre, min(r.tstar, b.tstar), np.random.default_rng([SEED, len(pw[s])]))
                pw[s].append(amp_class(a, lo, hi) == 'WEAK EXISTING')
        power = {str(s): float(np.mean(v)) for s, v in pw.items()}
        under = not (power['0.3'] >= 0.8 and power['0.0'] <= 0.10)
        gd = S2[S2.cls == 'gained']; det = gd[gd.step2 != 'ND']; nW, nN = int((det.step2 == 'WEAK EXISTING').sum()), int((det.step2 == 'NEW-CONSISTENT').sum())
        if under: rd2 = 'UNDERPOWERED'
        elif len(det) < 5: rd2 = 'DESCRIPTIVE ONLY (< 5 determinable gained pairs)'
        elif nW >= 2 / 3 * len(det): rd2 = 'FIELD SUPPORTS THRESHOLD CROSSING'
        elif nN >= 2 / 3 * len(det): rd2 = 'FIELD INDICATES NEW CONNECTIONS'
        else: rd2 = 'MIXED'
        res['step2'] = dict(power=power, n_gained=int(len(gd)), n_determinable=int(len(det)), weak_existing=nW, new_consistent=nN, READING=rd2,
                            lost=S2[S2.cls == 'lost'].step2.value_counts().to_dict(), pairs=S2.to_dict('records'))
        # S2 seismicity and C4
        import fs8_moment as F
        IC = pd.read_csv(f'{DA}/ISC_interval_coordinates.csv'); IC['key'] = IC.interval.str.replace('.', '', regex=False).str.lower(); IC = IC.set_index('key')
        mid = lambda k: IC.loc[k, ['x_mid', 'y_mid', 'z_mid']].values.astype(float)
        def shares(P):
            cen = {h: P[F.HSv == h].mean(0) for h in np.unique(F.HSv)}; o = []
            for r in T.itertuples():
                a, b = mid(r.source), mid(r.obs); d = F.segdist(P, a, b)
                o.append((float(np.mean(d <= 2.0)), bool(min(F.segdist(np.array([c]), a, b)[0] for c in cen.values()) <= 2.0)))
            return o
        real = shares(F.P0); T['seis_share'] = [s for s, _ in real]; T['seis_cluster'] = [c for _, c in real]
        null_med = [float(np.median([s for (s, _), cl in zip(shares(F.rotated(sd)), T.class_3) if cl == 'gained'] or [np.nan])) for sd in range(48)]
        gm = float(T[T.class_3 == 'gained'].seis_share.median()) if (T.class_3 == 'gained').any() else np.nan; bm = float(T[T.class_3 == 'both'].seis_share.median())
        ng = int((T.class_3 == 'gained').sum())
        res['S2'] = dict(gained_median_share=gm, both_median_share=bm, null_p95=float(np.nanpercentile(null_med, 95)), n_gained=ng,
                         SEISMICALLY_MARKED=bool(gm > np.nanpercentile(null_med, 95) and gm > bm), descriptive_only=bool(ng < 8),
                         cluster_share={k: float(T[T.class_3 == k].seis_cluster.mean()) for k in ('gained', 'lost', 'both', 'neither') if (T.class_3 == k).any()})
        V = pd.read_csv(f'{DA}/seismic_catalogue_viewer.csv'); V = V[(V.hs == 'HS4') & (V.y < 102.5)]; X = V[['x', 'y', 'z']].values
        dd, dp = np.radians(38), np.radians(37); n = np.array([np.sin(dp) * np.sin(dd), np.sin(dp) * np.cos(dd), np.cos(dp)]); C4 = X[np.abs(X @ n - 79.96) < 0.3]
        def adj(r):
            a, b = mid(r.source), mid(r.obs)
            return bool(F.segdist(C4, a, b).min() <= 1.0 or min(np.linalg.norm(C4 - a, axis=1).min(), np.linalg.norm(C4 - b, axis=1).min()) <= 2.5)
        T['C4_adjacent'] = [adj(r) for r in T.itertuples()]
        from scipy.stats import fisher_exact
        tab = [[int(((T.class_3 == 'gained') & T.C4_adjacent).sum()), int(((T.class_3 == 'gained') & ~T.C4_adjacent).sum())],
               [int(((T.class_3 == 'both') & T.C4_adjacent).sum()), int(((T.class_3 == 'both') & ~T.C4_adjacent).sum())]]
        res['C4'] = dict(n_events=int(len(C4)), share_adjacent={k: float(T[T.class_3 == k].C4_adjacent.mean()) for k in ('gained', 'lost', 'both', 'neither') if (T.class_3 == k).any()},
                         table_gained_vs_both=tab, fisher_p=float(fisher_exact(tab).pvalue), gained_adjacent=[f'{r.source}>{r.obs}' for r in T[(T.class_3 == 'gained') & T.C4_adjacent].itertuples()])
    res['raw_files_sha256'] = {os.path.relpath(f, RAW): hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in sorted(set(used_files))}
    T.to_csv(os.path.join(OUT, 'pairs.csv'), index=False); json.dump(res, open(SUM, 'x'), indent=1, default=str)
    print(json.dumps({k: v for k, v in res.items() if k not in ('raw_files_sha256',)}, indent=1, default=str)[:6000])


if __name__ == '__main__':
    main()
