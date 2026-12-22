"""Exact copies (22 Dec 2026) of the processing functions of windows.py (tag windows-prereg-20261222), so the step-2 calibration (P2N)
applies them unchanged to simulated records. windows.py itself is frozen and not imported (it runs its analysis on import)."""
import numpy as np, pandas as pd
from dfnhm import derivfit as DF
def rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
DROP = np.log10(1 / 0.7); QM3 = 1e-6 / 60.0
def process(t, x, Q, sigma, tstar):
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = rmed(x, 60); p = (s - np.median(s[t <= 10])) / Q
    theta = 3 * sigma / Q; ab = (p > theta).astype(int); c = np.convolve(ab, np.ones(60, int), "valid") if len(ab) >= 60 else np.zeros(0)
    j = np.where(c == 60)[0]; ton = float(t[j[0]]) if len(j) else np.nan
    tt = t[t > 0]; pp = p[t > 0]; e = 10 ** np.arange(0, np.log10(tstar) + 0.05, 0.05); k = np.digitize(tt, e)
    tb = np.array([np.exp(np.mean(np.log(tt[k == i]))) for i in np.unique(k)]); pb = np.array([np.median(pp[k == i]) for i in np.unique(k)])
    out = dict(ton=ton, tb=tb, pb=pb)
    if not np.isfinite(ton): return dict(out, tend=np.nan, boundary=False)
    td, d = DF.bourdet(tb, pb); kk = (td >= ton) & (d > 0); tend, bnd = float(tstar), False
    if kk.sum() >= 3:
        tx, lx = td[kk], np.log10(d[kk]); i = int(np.argmax(lx))
        if i < len(lx) - 1 and np.min(lx[i + 1:]) <= lx[i] - DROP: tend, bnd = float(tx[i]), True
    return dict(out, tend=tend, boundary=bnd)
def fit(tb, pb, ts, te, r, nfree):
    f = DF.fit_curve(tb, pb, ts, te, r, nfree)
    if f is None: return None
    m = (tb >= ts) & (tb <= te) & (pb > 0); tf, pf = tb[m], pb[m]; pm = DF.model(tf, f["C_kPa"], f["tc"], f["n"])
    rp = float(np.sqrt(np.mean((np.log10(pm) - np.log10(pf)) ** 2)))
    tdo, do = DF.bourdet(tf, pf); tdm, dm = DF.bourdet(tf, pm); ok = (do > 0) & (dm > 0)
    rd = float(np.sqrt(np.mean((np.log10(dm[ok]) - np.log10(do[ok])) ** 2))) if ok.sum() else np.nan
    return dict(f, rms_p=rp, rms_d=rd)
