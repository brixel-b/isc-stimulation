"""Barker (1988) GRF model, Hytool convention (grf_dim / grf_lap):
   s = 0.868589 * a * sD(n, rD, tD),  tD = t / (2.2458 t0),  rD = r / rw
   Tn = ln(10) Q / (4 pi a),  Sn = 2.2458394 Tn t0 / rw^2  (equivalent cylindrical, referenced to rw)"""
import numpy as np
from math import factorial
from scipy.special import kve, gammaln
def _stehfest(N=12):
    V = np.zeros(N); h = N//2
    for k in range(1, N+1):
        s = 0.0
        for j in range((k+1)//2, min(k, h)+1):
            s += j**h*factorial(2*j)/(factorial(h-j)*factorial(j)*factorial(j-1)*factorial(k-j)*factorial(2*j-k))
        V[k-1] = (-1)**(k+h)*s
    return V
V = _stehfest(12)
def sD(n, rD, tD):
    tD = np.atleast_1d(tD); out = np.zeros_like(tD, dtype=float); nu = n/2 - 1
    for k in range(1, 13):
        p = k*np.log(2)/tD; x = rD*np.sqrt(p)
        # rD^(2-n) (rD^2 p/4)^(n/4-1/2) K_nu(x) / (p Gamma(n/2)); K via kve*exp(-x), all in logs
        logF = (2-n)*np.log(rD) + (n/4-0.5)*np.log(rD**2*p/4) + np.log(kve(nu, x)) - x - np.log(p) - gammaln(n/2)
        out += V[k-1]*np.exp(logF)
    return out*np.log(2)/tD
def grf_dim(p, t, rD):
    a, t0, n = p
    return 0.868588963806504*a*sD(n, rD, t/(2.2458*t0))
if __name__ == "__main__":                        # check n=2 against Theis
    from scipy.special import exp1
    rD = 13.5/0.074; t = np.geomspace(10, 1e5, 6); a, t0 = 2.0, 0.05
    s = grf_dim((a, t0, 2.0), t, rD)
    u = rD**2/(4*t/(2.2458*t0)); print(s); print(0.868588963806504*a*exp1(u)/2)
