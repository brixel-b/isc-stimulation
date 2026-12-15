"""Field check (15 Dec 2026, rule fixed in the running log at 12:17 before any output): refit pre and post cross-hole curves over the
COMMON window [max(ts_pre, ts_post), min(te_pre, te_post)] with derivfit.fit_curve (Theis n = 2, as the original v12 fit), binned field
curves from rawcri_v12/v12_diag.pkl, Q and r from cri_paired_D_v12.csv. Validation first: original windows must reproduce D0/D1.
Output: out/field_window_check/refit.csv and summary.json (never overwritten)."""
import os, sys, json, pickle, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(H, '..', '..')); ROOT = os.path.abspath(os.path.join(EX, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'dfnhm'))
from dfnhm import derivfit as DF
OUT = os.path.join(EX, 'out', 'field_window_check'); os.makedirs(OUT, exist_ok=True)
FN, SUM = os.path.join(OUT, 'refit.csv'), os.path.join(OUT, 'summary.json'); assert not os.path.exists(FN) and not os.path.exists(SUM)
F = pd.read_csv(os.path.join(ROOT, 'data', 'cri_paired_D_v12.csv')); diag = pickle.load(open(os.path.join(ROOT, 'data', 'rawcri_v12', 'v12_diag.pkl'), 'rb'))
def fit(g, ts, te, r, Q):
    tb, pb = np.asarray(g['tb'], float), np.asarray(g['pb'], float)
    if np.sum((tb >= ts) & (tb <= te) & (pb > 0)) < 6: return None
    return DF.fit_curve(tb, pb, ts, te, r, False, Q)
rows = []
for x in F.itertuples():
    k = f'{x.source}-{x.obs}'; g0, g1 = diag.get((k, 'pre')), diag.get((k, 'post'))
    row = dict(pair=f'{x.source}>{x.obs}', source=x.source, usable=bool(x.usable), changed_design=x.source in ('inj1p1', 'inj2p4', 'inj2p5'),
               ts_pre=x.ts_pre, te_pre=x.te_pre, ts_post=x.ts_post, te_post=x.te_post, D0=x.D0, D1=x.D1)
    if g0 is None or g1 is None or not np.isfinite(x.D0) or not np.isfinite(x.D1): rows.append(row); continue
    a0, a1 = fit(g0, x.ts_pre, x.te_pre, x.r, x.Qpre), fit(g1, x.ts_post, x.te_post, x.r, x.Qpost)
    row.update(val_dlogD0=(np.log10(a0['D']) - np.log10(x.D0)) if a0 else np.nan, val_dlogD1=(np.log10(a1['D']) - np.log10(x.D1)) if a1 else np.nan)
    ts, te = max(x.ts_pre, x.ts_post), min(x.te_pre, x.te_post); row.update(ts_c=ts, te_c=te)
    c0, c1 = (fit(g0, ts, te, x.r, x.Qpre), fit(g1, ts, te, x.r, x.Qpost)) if te > ts else (None, None)
    row.update(dlogD_orig=np.log10(x.D1 / x.D0), dlogD_common=(c1['logD'] - c0['logD']) if (c0 and c1) else np.nan,
               dlogT_common=(np.log10(c1['T'] / c0['T'])) if (c0 and c1 and 'T' in c0 and 'T' in c1) else np.nan,
               npts_c=min(c0['npts'], c1['npts']) if (c0 and c1) else 0)
    rows.append(row)
R = pd.DataFrame(rows); R.to_csv(FN, index=False)
U = R[R.usable & np.isfinite(R.dlogD_orig)]
val = float(np.nanmax(np.abs(np.r_[U.val_dlogD0.values, U.val_dlogD1.values])))
C = U[np.isfinite(U.dlogD_common)]
med_all = float(np.median(C.dlogD_common)); med_chg = float(np.median(C[C.changed_design].dlogD_common)) if C.changed_design.any() else np.nan
verdict = 'STANDS' if med_all >= 0.30 else ('WEAKENED' if med_all >= 0.10 else 'NOT SUPPORTED')
S = dict(validation_max_abs_dlogD=val, validation_ok=bool(val < 0.01), n_usable=int(len(U)), n_common=int(len(C)), excluded=U[~np.isfinite(U.dlogD_common)].pair.tolist(),
         median_dlogD_orig_usable=float(np.median(U.dlogD_orig)), median_dlogD_orig_same_pairs=float(np.median(C.dlogD_orig)), median_dlogD_common=med_all,
         median_dlogD_common_changed_design=med_chg, median_dlogD_orig_changed_design=float(np.median(C[C.changed_design].dlogD_orig)) if C.changed_design.any() else np.nan,
         n_changed_design=int(C.changed_design.sum()), median_dlogT_common=float(np.nanmedian(C.dlogT_common)), verdict=verdict if val < 0.01 else 'VALIDATION FAILED')
json.dump(S, open(SUM, 'x'), indent=1); print(json.dumps(S, indent=1))
