"""
Interpretation of synthetic hydraulic tests the same way as field data:

  fit_grf        Barker (1988) generalized radial flow: flow dimension n,
                 hydraulic diffusivity D, amplitude
  cooper_jacob   late-time semi-log straight line -> T_est, S_est, D = T/S
                 (Meier et al., 1998: T_est ~ effective T, S_est reflects
                 connectivity between the two points; Knudby & Carrera 2006)
  bourdet        log-time derivative
  power_law_fit  log-log regression, e.g. T_post/T_pre vs T_pre
"""
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import gammaincc, gamma, exp1


def upper_gamma(a, u):
    """Upper incomplete gamma Gamma(a, u) for a > -1."""
    u = np.asarray(u, float)
    if abs(a) < 1e-10:
        return exp1(u)
    if a > 0:
        return gammaincc(a, u) * gamma(a)
    return (gammaincc(a + 1, u) * gamma(a + 1) - u**a * np.exp(-u)) / a


def grf_curve(t, A, D, n, r):
    v = 1 - n / 2
    return A * upper_gamma(-v, r**2 / (4 * D * t))


def bourdet(t, dp):
    lt = np.log(t)
    return np.gradient(dp, lt)


def _valid_window(t, dp, frac_min=0.02):
    """Times with a measurable response and before the derivative collapses
    (constant-pressure boundary)."""
    ok = (t > 0) & (dp > frac_min * np.nanmax(dp))
    if ok.sum() < 5:
        return ok
    d = bourdet(t[ok], dp[ok])
    imax = np.argmax(d)
    after = np.flatnonzero(d[imax:] < 0.5 * d[imax])
    tcut = t[ok][imax + after[0]] if after.size else np.inf
    return ok & (t <= tcut)


def fit_theis(t, dp, r, Q, rho_g=9810.0, dp_detect=100.0):
    """
    Theis (n = 2) fit. Returns T [m^2/s], S [-], D = T/S, t_c = r^2 S / (4 T).
    Q in m^3/s per m thickness, dp in Pa.
    """
    g = fit_grf(t, dp, r, dp_detect=dp_detect, n_fixed=2.0)
    if not g['ok']:
        return dict(g, T=np.nan, S=np.nan, D=np.nan, tc=np.nan)
    Tp = Q / (4 * np.pi * g['A'])                   # A = Q / (4 pi T_p) for n = 2
    T = Tp * rho_g
    D = g['D']
    return dict(g, T=T, S=T / D, D=D, tc=r**2 / (4 * D))


def fit_grf(t, dp, r, n_bounds=(0.1, 3.5), dp_detect=100.0, n_fixed=None):
    """
    Fit A, D, n on log(dp) within the valid window (multi-start over n and D).
    dp_detect [Pa]: sensor detection limit; below it -> no response
    (returned with ok=False, connected=False).
    """
    t, dp = np.asarray(t), np.asarray(dp)
    if np.nanmax(dp) < dp_detect:
        return dict(n=np.nan, D=np.nan, A=np.nan, rmse=np.nan, ok=False, connected=False)
    m = _valid_window(t, dp) & (dp >= dp_detect)
    tt, yy = t[m], dp[m]
    if len(tt) < 5:
        return dict(n=np.nan, D=np.nan, A=np.nan, rmse=np.nan, ok=False)

    def f(tt, lA, lD, n):
        return np.log(np.maximum(grf_curve(tt, 10**lA, 10**lD, n, r), 1e-300))

    if n_fixed is not None:
        best = None
        for fq in (0.05, 0.3, 0.7):
            D0 = r**2 / (4 * tt[np.argmin(np.abs(yy - fq * yy.max()))])
            try:
                p, _ = curve_fit(lambda x, lA, lD: f(x, lA, lD, n_fixed), tt, np.log(yy),
                                 p0=[np.log10(yy.max()), np.log10(D0)],
                                 bounds=([-30, -12], [30, 12]), maxfev=5000)
            except Exception:
                continue
            rm = np.sqrt(np.mean((np.log(yy) - f(tt, *p, n_fixed))**2))
            if best is None or rm < best[1]:
                best = (p, rm)
        if best is None:
            return dict(n=n_fixed, D=np.nan, A=np.nan, rmse=np.nan, ok=False, connected=True)
        p, rm = best
        return dict(A=10**p[0], D=10**p[1], n=n_fixed, rmse=rm, ok=True, connected=True,
                    n_at_bound=False, window=(tt.min(), tt.max()))

    best = None
    for n0 in (0.4, 0.8, 1.2, 1.6, 2.0, 2.6, 3.2):
        for fq in (0.05, 0.3, 0.7):
            D0 = r**2 / (4 * tt[np.argmin(np.abs(yy - fq * yy.max()))])
            p0 = [np.log10(yy.max()), np.log10(D0), n0]
            try:
                p, _ = curve_fit(f, tt, np.log(yy), p0=p0,
                                 bounds=([-30, -12, n_bounds[0]], [30, 12, n_bounds[1]]),
                                 maxfev=5000)
            except Exception:
                continue
            rm = np.sqrt(np.mean((np.log(yy) - f(tt, *p))**2))
            if best is None or rm < best[1]:
                best = (p, rm)
    if best is None:
        return dict(n=np.nan, D=np.nan, A=np.nan, rmse=np.nan, ok=False, connected=True)
    p, rm = best
    at_bound = np.isclose(p[2], n_bounds[0], atol=1e-3) or np.isclose(p[2], n_bounds[1], atol=1e-3)
    return dict(A=10**p[0], D=10**p[1], n=p[2], rmse=rm, ok=True, connected=True,
                n_at_bound=bool(at_bound), window=(tt.min(), tt.max()))


def cooper_jacob(t, dp, r, Q, rho_g=9810.0, rel_tol=0.25, dp_detect=100.0):
    """
    Late-time semi-log analysis. The fitting window is where the Bourdet
    derivative is within rel_tol of its plateau (radial-flow-like regime),
    before boundary effects. Returns T_est [m^2/s], S_est [-], D [m^2/s].
    dp in Pa, Q in m^3/s (per m thickness), r in m.
    """
    t, dp = np.asarray(t), np.asarray(dp)
    if np.nanmax(dp) < dp_detect:
        return dict(T=np.nan, S=np.nan, D=np.nan, ok=False, connected=False)
    m = _valid_window(t, dp) & (dp >= dp_detect)
    if m.sum() < 5:
        return dict(T=np.nan, S=np.nan, D=np.nan, ok=False, connected=True)
    tt, yy = t[m], dp[m]
    d = bourdet(tt, yy)
    late = slice(len(d) // 2, None)
    plateau = np.median(d[late])
    w = np.abs(d - plateau) < rel_tol * plateau
    w[: len(d) // 3] = False
    if w.sum() < 3:
        w = np.zeros_like(w); w[late] = True
    slope, icpt = np.polyfit(np.log10(tt[w]), yy[w], 1)
    Tp = 2.303 * Q / (4 * np.pi * slope)
    t0 = 10 ** (-icpt / slope)
    Sp = 2.25 * Tp * t0 / r**2
    T, S = Tp * rho_g, Sp * rho_g
    return dict(T=T, S=S, D=T / S, t0=t0, slope=slope, ok=True,
                window=(tt[w].min(), tt[w].max()))


def power_law_fit(x, y):
    """y = c x^k by least squares in log-log. Returns k, c, r2."""
    x, y = np.asarray(x), np.asarray(y)
    m = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    lx, ly = np.log10(x[m]), np.log10(y[m])
    k, c = np.polyfit(lx, ly, 1)
    r2 = 1 - np.sum((ly - (k * lx + c))**2) / np.sum((ly - ly.mean())**2)
    return dict(k=k, c=10**c, r2=r2, n=int(m.sum()))


# ---------------------------------------------------------------- pulse tests
def _stehfest_coeffs(N=12):
    from math import factorial
    V = np.zeros(N)
    for i in range(1, N + 1):
        s = 0.0
        for k in range((i + 1) // 2, min(i, N // 2) + 1):
            s += k**(N // 2) * factorial(2 * k) / (factorial(N // 2 - k) * factorial(k) *
                 factorial(k - 1) * factorial(i - k) * factorial(2 * k - i))
        V[i - 1] = (-1)**(i + N // 2) * s
    return V


def cbp_pulse(t, T, S, C_wb, r_w=0.05, N=12):
    """
    Cooper-Bredehoeft-Papadopulos pulse (slug) test, radial flow, pressure units:
    normalized well pressure for transmissivity T [m^3/(Pa s) per m], storage
    S [m/Pa], wellbore storage C_wb [m^3/Pa per m]. Laplace solution
        pbar/p0 = 1 / (lam + 2 pi T q r_w K1(q r_w) / (C_wb K0(q r_w))),  q = sqrt(lam S / T)
    inverted with Stehfest.
    """
    from scipy.special import kve
    V = _stehfest_coeffs(N)
    t = np.atleast_1d(t).astype(float)
    out = np.zeros_like(t)
    ln2 = np.log(2.0)
    for i, ti in enumerate(t):
        lam = np.arange(1, N + 1) * ln2 / ti
        q = np.sqrt(lam * S / T)
        z = q * r_w
        ratio = kve(1, z) / kve(0, z)
        pbar = 1.0 / (lam + 2 * np.pi * T * z * ratio / C_wb)
        out[i] = ln2 / ti * np.sum(V * pbar)
    return out


def fit_pulse(t, h, C_wb, r_w=0.05, S_bounds=(1e-16, 1e-9)):
    """Fit log T, log S of the CBP solution to a normalized pulse decay h(t) (0 < h <= 1)."""
    t, h = np.asarray(t), np.asarray(h)
    m = (t > 0) & (h > 0.02) & (h < 0.98)
    if m.sum() < 4:
        return dict(T=np.nan, S=np.nan, ok=False)
    tt, hh = t[m], h[m]
    t50 = tt[np.argmin(np.abs(hh - 0.5))]
    best = None
    for lS in np.linspace(np.log10(S_bounds[0]), np.log10(S_bounds[1]), 5):
        T0 = C_wb / t50                               # first guess
        try:
            p, _ = curve_fit(lambda x, lT, lS_: cbp_pulse(x, 10**lT, 10**lS_, C_wb, r_w), tt, hh,
                             p0=[np.log10(T0), lS], bounds=([-25, np.log10(S_bounds[0])], [-5, np.log10(S_bounds[1])]),
                             maxfev=4000)
        except Exception:
            continue
        rm = np.sqrt(np.mean((hh - cbp_pulse(tt, 10**p[0], 10**p[1], C_wb, r_w))**2))
        if best is None or rm < best[1]:
            best = (p, rm)
    if best is None:
        return dict(T=np.nan, S=np.nan, ok=False)
    return dict(T=10**best[0][0], S=10**best[0][1], rmse=best[1], ok=True)
