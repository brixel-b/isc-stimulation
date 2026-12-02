"""Derivative-based cross-hole fitting, protocol v1 (pre-registered in the Docs log, 2 Dec 2026).

Steps per curve: log-bin sampling (20/decade, Renard et al. 2009 / hytool) -> Bourdet (1989) derivative, L = 0.2 log10 cycle
-> noise floor and window -> late-time slope diagnosis -> joint fit of log dp and log derivative (Theis or Barker GRF).
Model derivatives use the same Bourdet operator on the same sampled times."""
import os, numpy as np, pandas as pd
from scipy.special import exp1, gammaincc, gamma
from scipy.optimize import least_squares
from scipy.ndimage import median_filter

H = os.path.dirname(os.path.abspath(__file__)); RHOG = 9810.0
NBIN, L_BOURDET, SNR, TMIN = 20, 0.2, 10.0, 10.0
BOUND_DELAY = 0.5   # v1.2


# ---------------------------------------------------------------- data access (raw records, no corrections)
def _col(obs): return obs[:-2] + '_' + obs[-2:]
def _files(camp, test):
    src = test.split('_')[0]; run = test.split('_')[1] if '_' in test else None
    base = f'{H}/{camp}/{camp}Cri/01_raw files/{src}'
    out = []
    for kind in ('mon', 'inj'):
        f = f'{base}/cri_{src}_{kind}_{run}_bu.txt' if run else f'{base}/cri_{src}_{kind}_bu.txt'
        if os.path.exists(f): out.append(f)
    return out
_CACHE = {}
def series(camp, test, obs):
    for f in _files(camp, test):
        if f not in _CACHE: _CACHE[f] = pd.read_csv(f, sep='\t')
        d = _CACHE[f]
        if _col(obs) in d.columns:
            t = d['e_time'].values.astype(float); p = d[_col(obs)].values.astype(float)
            return t, p - p[0]
    return None


# ---------------------------------------------------------------- sampling and derivative
def logbin(t, dp, t0, t1, nbin=NBIN, want_n=False, model_grid=False):
    m = (t >= t0) & (t <= t1) & np.isfinite(dp)
    t, dp = t[m], dp[m]
    edges = 10 ** np.arange(np.floor(np.log10(t0) * nbin) / nbin, np.log10(t1) + 1e-9 + 1 / nbin, 1 / nbin)
    k = np.digitize(t, edges)
    tb, pb, nb = [], [], []
    for j in np.unique(k):
        s = k == j; tb.append(np.exp(np.mean(np.log(t[s])))); pb.append(dp[s].mean())
        nb.append(s.sum() if not model_grid else max(1.0, edges[min(j, len(edges) - 1)] - edges[max(j - 1, 0)]))   # v1.3
    return (np.array(tb), np.array(pb), np.array(nb)) if want_n else (np.array(tb), np.array(pb))

def bourdet(t, p, L=L_BOURDET):
    """Bourdet et al. (1989) derivative dp/dln t; L in log10 cycles. Returns (t, d) for points with neighbours >= L away."""
    x = np.log10(t); X = np.log(t); out_t, out_d = [], []
    for i in range(len(t)):
        jl = np.where(x[i] - x[:i] >= L)[0]; jr = np.where(x[i + 1:] - x[i] >= L)[0]
        if len(jl) == 0 or len(jr) == 0: continue
        j, k = jl[-1], i + 1 + jr[0]
        d1, d2 = X[i] - X[j], X[k] - X[i]
        out_t.append(t[i]); out_d.append(((p[i] - p[j]) / d1 * d2 + (p[k] - p[i]) / d2 * d1) / (d1 + d2))
    return np.array(out_t), np.array(out_d)

def noise_sigma(t, dp, t1):
    m = (t <= t1) & np.isfinite(dp)
    r = dp[m] - median_filter(dp[m], size=61, mode='nearest')
    return float(np.std(r[30:-30])) if m.sum() > 200 else float(np.std(r))


# ---------------------------------------------------------------- models
def G(a, x):
    """upper incomplete gamma Gamma(a, x), a in (-1, 1)"""
    if abs(a) < 1e-9: return exp1(x)
    if a > 0: return gammaincc(a, x) * gamma(a)
    return (gammaincc(a + 1, x) * gamma(a + 1) - x ** a * np.exp(-x)) / a

def model(t, C, tc, n=2.0):
    """Barker GRF constant-rate response dp = C Gamma(-nu, tc/t), nu = 1 - n/2; n = 2 -> Theis A E1(tc/t)."""
    return C * G(-(1 - n / 2), tc / t)


# ---------------------------------------------------------------- one curve: diagnose
def diagnose(t, dp, window, sigma=None):
    """Returns dict with sampled data, derivative, fit window [ts, te], late slope m, noise."""
    sig = max(noise_sigma(t, dp, window), 0.03) if sigma is None else sigma   # model curves: field sigma of the same curve
    tb, pb, nb = logbin(t, dp, 1.0, window, want_n=True, model_grid=sigma is not None)
    ok = (pb >= SNR * np.maximum(sig / np.sqrt(nb), 0.03)) & (tb >= TMIN)       # v1.3: noise of the bin mean
    if ok.sum() < 8: return dict(ok=False, sigma=sig, reason='no response above 10 sigma')
    ts = tb[np.argmax(ok)]
    td, d = bourdet(tb, pb)
    # window end (v1.1): derivative below 0.5 x running max AND falling faster than any admissible GRF
    # (log-log slope over the preceding 0.3 decade < -0.5, the n = 3 limit) -> constant-head / leakage
    te = window
    sel = (td >= ts) & (d > 0)          # v1.2: check starts 0.5 decade after fit start
    if sel.sum() > 5:
        dd, tt = d[sel], td[sel]; runmax = np.maximum.accumulate(dd); lt, ld = np.log10(tt), np.log10(dd)
        for i in range(len(tt)):
            j = np.where(lt[i] - lt[:i] >= 0.3)[0]
            if len(j) == 0 or tt[i] < ts * 10 ** BOUND_DELAY: continue
            slope = (ld[i] - ld[j[-1]]) / (lt[i] - lt[j[-1]])
            if dd[i] < 0.5 * runmax[i] and slope < -0.5: te = float(tt[j[-1]]); break
    return dict(ok=True, sigma=sig, tb=tb, pb=pb, td=td, d=d, ts=float(ts), te=float(te))

def late_slope(td, d, ts, te, span=0.7):
    m = (td >= max(ts, te / 10 ** span)) & (td <= te) & (d > 0)
    if m.sum() < 4: return np.nan
    return float(np.polyfit(np.log10(td[m]), np.log10(d[m]), 1)[0])


# ---------------------------------------------------------------- one curve: fit
def fit_curve(tb, pb, ts, te, r, n_free, Q_mlmin=None):
    m = (tb >= ts) & (tb <= te) & (pb > 0)
    tf, pf = tb[m], pb[m]
    if len(tf) < 6: return None
    tdo, do = bourdet(tf, pf)
    dok = do > 0
    def resid(x):
        if n_free: n, ltc, lC = x
        else: (ltc, lC), n = x, 2.0
        pm = model(tf, np.exp(lC), 10 ** ltc, n)
        if np.any(~np.isfinite(pm)) or np.any(pm <= 0): return np.full(len(tf) + dok.sum(), 10.0)
        tdm, dm = bourdet(tf, pm)
        r1 = np.log10(pm) - np.log10(pf)
        r2 = np.log10(np.maximum(dm[dok], 1e-12)) - np.log10(do[dok])
        return np.concatenate([r1, r2])
    best = None
    for ltc0 in np.linspace(-1, np.log10(te), 7):
        for n0 in ((1.5, 2.0, 2.5) if n_free else (2.0,)):
            g = model(np.array([tf[-1]]), 1.0, 10 ** ltc0, n0)[0]
            lC0 = float(np.clip(np.log(pf[-1] / max(g, 1e-10)), -20, 20))
            x0 = [n0, ltc0, lC0] if n_free else [ltc0, lC0]
            lb = [1.0, -1, -25] if n_free else [-1, -25]; ub = [3.0, 7, 25] if n_free else [7, 25]
            try: s = least_squares(resid, x0, bounds=(lb, ub))
            except Exception: continue
            if best is None or s.cost < best.cost: best = s
    if best is None: return None
    x = best.x; n = x[0] if n_free else 2.0; ltc, lC = x[-2], x[-1]
    J = best.jac; dof = max(len(best.fun) - len(x), 1); s2 = 2 * best.cost / dof
    try: cov = np.linalg.pinv(J.T @ J) * s2; se_ltc = float(np.sqrt(cov[-2, -2])); se_n = float(np.sqrt(cov[0, 0])) if n_free else 0.0
    except Exception: se_ltc = se_n = np.nan
    tc = 10 ** ltc; C = np.exp(lC); D = r ** 2 / (4 * tc)
    out = dict(n=n, tc=tc, C_kPa=C, D=D, logD=np.log10(D), ci95_logD=1.96 * se_ltc, rms_log=float(np.sqrt(np.mean(best.fun ** 2))), ci95_n=1.96 * se_n, cost=float(2 * best.cost), nres=len(best.fun),
               decades=float(np.log10(tdo[dok].max() / tdo[dok].min())) if dok.sum() > 1 else 0.0, npts=len(tf))
    if Q_mlmin is not None and abs(n - 2) < 1e-6:
        Q = Q_mlmin * 1e-6 / 60; T = Q * RHOG / (4 * np.pi * C * 1e3); out.update(T=T, S=T / D)
    return out

def quality(f):
    if f is None: return 'C'
    if f['decades'] >= 1 and f['rms_log'] <= 0.05: return 'A'
    if f['decades'] >= 0.5 and f['rms_log'] <= 0.10: return 'B'
    return 'C'


def fit_joint(curves, r):
    """v1.2: pre and post fitted together with one shared n; curves = [(tb, pb, ts, te), ...]. Returns n, logD per campaign,
    dlogD (post - pre) with 95 % interval, cost (sum of squared residuals) and residual count."""
    data = []
    for tb, pb, ts, te in curves:
        m = (tb >= ts) & (tb <= te) & (pb > 0); tf, pf = tb[m], pb[m]; _, do = bourdet(tf, pf); data.append((tf, pf, do > 0, do))
    nres = sum(len(d[0]) + d[2].sum() for d in data)
    def res(x):
        n = x[0]; out = []
        for (tf, pf, ok, do), ltc, lC in zip(data, x[1::2], x[2::2]):
            pm = model(tf, np.exp(lC), 10 ** ltc, n)
            if np.any(~np.isfinite(pm)) or np.any(pm <= 0): return np.full(nres, 10.)
            _, dm = bourdet(tf, pm); out += [np.log10(pm) - np.log10(pf), np.log10(np.maximum(dm[ok], 1e-12)) - np.log10(do[ok])]
        return np.concatenate(out)
    lb, ub = [1, -1, -25, -1, -25], [3, 7, 25, 7, 25]; best = None
    for n0 in (1.2, 1.5, 2.0, 2.5):
        for f0 in (0.3, 1.0):
            x0 = [n0]
            for tf, pf, *_ in data:
                ltc0 = np.log10(tf[0]) + f0; x0 += [ltc0, float(np.log(pf[-1] / model(np.array([tf[-1]]), 1, 10 ** ltc0, n0)[0]))]
            x0 = list(np.clip(x0, lb, ub))
            try: s = least_squares(res, x0, bounds=(lb, ub))
            except Exception: continue
            if best is None or s.cost < best.cost: best = s
    n, l0, _, l1, _ = best.x; J = best.jac; s2 = 2 * best.cost / max(nres - 5, 1)
    cov = np.linalg.pinv(J.T @ J) * s2; se = float(np.sqrt(max(cov[1, 1] + cov[3, 3] - 2 * cov[1, 3], 0)))
    lD = [np.log10(r ** 2 / 4) - l0, np.log10(r ** 2 / 4) - l1]
    return dict(n_shared=n, ci95_n_shared=1.96 * float(np.sqrt(cov[0, 0])), logD_pre_sh=lD[0], logD_post_sh=lD[1], dlogD_shared=lD[1] - lD[0],
                ci95_dlogD_shared=1.96 * se, cost_shared=float(2 * best.cost), nres_shared=int(nres), rms_shared=float(np.sqrt(np.mean(best.fun ** 2))))

def ftest(cost_r, cost_f, p_extra, nres, p_full):
    """F-test, restricted (cost_r) vs full model (cost_f) with p_extra more parameters; returns p-value."""
    from scipy.stats import f as Fd
    dof = nres - p_full
    if dof <= 0 or cost_f <= 0: return np.nan
    F = max((cost_r - cost_f) / p_extra, 0) / (cost_f / dof); return float(Fd.sf(F, p_extra, dof))
