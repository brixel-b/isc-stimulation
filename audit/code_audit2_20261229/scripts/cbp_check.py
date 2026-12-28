"""Check the CBP pulse solution used in fit_pre_pt_v1 / fit_post_pt_all_v4 against an independent Laplace-domain solution
(Stehfest inversion of hbar = K0(x) / (p K0(x) + 2 sqrt(p a) K1(x)), x = sqrt(p a), time in units of t0 = rc^2/T, a = rw^2 S / rc^2)."""
import numpy as np, math
from scipy.special import j0, j1, y0, y1, k0e, k1e
LU = np.linspace(-30, 8, 1600); U = np.exp(LU)
def cbp(t, a):   # copied from fit_pre_pt_v1.py l.38-41
    f = (U * j0(U) - 2 * a * j1(U)) ** 2 + (U * y0(U) - 2 * a * y1(U)) ** 2
    return (8 * a / np.pi ** 2) * np.trapezoid(np.exp(-np.outer(t, U ** 2) / a) / f, LU, axis=1)
def stehfest_V(N):
    V = []
    for i in range(1, N + 1):
        s = 0.0
        for k in range((i + 1) // 2, min(i, N // 2) + 1):
            s += k ** (N // 2) * math.factorial(2 * k) / (math.factorial(N // 2 - k) * math.factorial(k) * math.factorial(k - 1) * math.factorial(i - k) * math.factorial(2 * k - i))
        V.append((-1) ** (N // 2 + i) * s)
    return np.array(V)
V = stehfest_V(14)
def lap(t, a):
    out = []
    for tt in t:
        p = np.arange(1, 15) * math.log(2) / tt; x = np.sqrt(p * a)
        hb = k0e(x) / (p * k0e(x) + 2 * np.sqrt(p * a) * k1e(x))
        out.append(math.log(2) / tt * np.sum(V * hb))
    return np.array(out)
t = np.logspace(-3, 3, 13)
for a in (1e-10, 1e-6, 1e-3, 1e-1, 1.0, 10.0):
    c, l = cbp(t, a), lap(t, a); m = l > 1e-3
    print(f"alpha {a:g}: max |cbp - laplace| = {np.max(np.abs(c - l)):.2e} (where H>1e-3: {np.max(np.abs(c[m]-l[m])):.2e}); H(t0) cbp {cbp(np.array([1.0]), a)[0]:.4f} laplace {lap(np.array([1.0]), a)[0]:.4f}")
