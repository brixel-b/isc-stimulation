"""Independent refit of all pre/post-stimulation pulse tests.

Solution: Cooper, Bredehoeft & Papadopulos (1967) slug test, in its pulse-test (shut-in) form
(Bredehoeft & Papadopulos, 1980), where the open-well storage pi*rc^2 is replaced by the
compressive storage of the packed-off interval, Cs = Vw*Cobs*rho*g = (Vsi/dp)*rho*g  [m2]:

    H/H0 = F(alpha, beta) = (8 alpha / pi^2) * Int_0^inf exp(-beta u^2/alpha) / (u f(u)) du
    f(u) = [u J0(u) - 2 alpha J1(u)]^2 + [u Y0(u) - 2 alpha Y1(u)]^2
    alpha = pi rs^2 S / Cs ,   beta = pi T t / Cs

Main fit: log10 T with S fixed at 1e-6; sensitivity runs at S = 1e-8 and 1e-4, plus a free-S fit
(S bounded 1e-9 .. 1e-3), because a single pulse test constrains S poorly. The measured system
compressibility (Vsi/dp) is taken from the original workbooks for each test.
Fit window: 0.97 >= H/H0 >= 0.03 (noise floor excluded); the t = 0 sample is dropped.
"""
import glob, os, re, json, warnings
import numpy as np, pandas as pd
from scipy.special import j0, j1, y0, y1
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")

RHO, G, MU = 1000.0, 9.82, 0.00089          # as in the workbooks
RS = {"inj": 0.073, "prp": 0.065}             # borehole radius (m): dia 0.146 / 0.13 m
U = np.logspace(-7, 3.5, 3000)                # quadrature grid (log-spaced)
LNU = np.log(U)

def F(alpha, beta):
    f = (U * j0(U) - 2 * alpha * j1(U)) ** 2 + (U * y0(U) - 2 * alpha * y1(U)) ** 2
    g = 1.0 / (U * f)
    E = np.exp(-np.outer(beta, U ** 2) / alpha)          # (nt, nu)
    return 8 * alpha / np.pi ** 2 * np.trapezoid(E * g * U, LNU, axis=1)

def model(t, logT, logS, Cs, rs):
    alpha = np.pi * rs ** 2 * 10 ** logS / Cs
    beta = np.pi * 10 ** logT * t / Cs
    return F(alpha, beta)

def load_storage():
    out = {}
    for f, s in [("data/pre_jan2017.xlsx", "preHs_results"), ("data/post_summary.xlsx", "postHs_results")]:
        d = pd.read_excel(f, sheet_name=s, header=None)
        r = d.index[d.iloc[:, 1] == "test_id"][0]; d.columns = d.iloc[r]; d = d.iloc[r + 2:]
        d = d[d.test_id.notna()]
        for _, row in d.iterrows():
            tid = str(row.test_id).lower()
            m = re.match(r"pt_(inj|prp)(\d)(\d)_(\d)", tid)               # PT_INJ11_1 -> pt_inj1p1_1
            if m: tid = f"pt_{m[1]}{m[2]}p{m[3]}_{m[4]}"
            out[tid] = dict(Cs=float(row.Vsi) / float(row.dp) * RHO * G, h=float(row.h),
                            logT_wb=float(row.logT), campaign="pre" if "pre" in f else "post")
    return out

def read_curve(path):
    sep = "," if "pre_pt" in path else None
    raw = open(path).read().splitlines()
    skip = 1 if not raw[0][0].isdigit() and raw[0][0] != "-" else 0
    d = np.genfromtxt(path, delimiter=sep, skip_header=skip)
    d = d[~np.isnan(d).any(1)]
    t, h = d[:, 0], d[:, -1] if d.shape[1] == 2 else d[:, 2] if d.shape[1] == 3 else d[:, 3]
    return t, h

def pick_files():
    files = {}
    for p in sorted(glob.glob("data/pre_pt/pt_*.txt")):
        base = os.path.basename(p).replace("_clean", "").replace("_spline", "").replace(".txt", "")
        rank = 0 if "_clean" in p else 1 if "_spline" not in p else 2      # clean > raw > spline
        if base not in files or rank < files[base][1]: files[base] = (p, rank)
    for p in sorted(glob.glob("data/post_pt/pt_*.txt")):
        files[os.path.basename(p)[:-4]] = (p, 1)
    return {k: v[0] for k, v in files.items()}

def subsample(t, h, nmax=300):
    """Log-spaced subsample so long records do not dominate run time (or the misfit)."""
    if len(t) <= nmax: return t, h
    idx = np.unique(np.searchsorted(t, np.geomspace(t[0], t[-1], nmax)).clip(0, len(t) - 1))
    return t[idx], h[idx]

def fit_one(t, h, Cs, rs, logS_fixed=None):
    m = (t > 0.05) & (h <= 0.97) & (h >= 0.03)
    tt, hh = subsample(t[m], h[m])
    if len(tt) < 3: return None
    t50 = np.interp(0.5, hh[::-1], tt[::-1]) if hh.min() < 0.5 else tt[0]
    tguess = np.log10(Cs / (np.pi * t50 + 1e-12)) - 0.3
    if logS_fixed is not None:
        res = lambda p: model(tt, p[0], logS_fixed, Cs, rs) - hh
        best = least_squares(res, [tguess], bounds=([-14], [-2]))
        x = [best.x[0], logS_fixed]
    else:
        best = None
        for s0 in (-7, -5, -3.5):
            r = least_squares(lambda p: model(tt, p[0], p[1], Cs, rs) - hh, [tguess, s0],
                              bounds=([-14, -9], [-2, -3]))
            if best is None or r.cost < best.cost: best = r
        x = best.x
    J = best.jac; dof = max(len(tt) - len(best.x), 1); s2 = 2 * best.cost / dof
    try: se = np.sqrt(np.diag(np.linalg.inv(J.T @ J) * s2))
    except np.linalg.LinAlgError: se = [np.nan]
    return dict(logT=x[0], logS=x[1], se_logT=se[0], rmse=np.sqrt(s2), npts=len(tt),
                t_first=tt[0], h_first=hh[0])

if __name__ == "__main__":
    stor = load_storage(); files = pick_files(); rows = []
    for tid, path in sorted(files.items()):
        iv = re.match(r"pt_(\w+?)_", tid)[1]
        info = stor.get(tid)
        flag = ""
        if info is None:                                   # no workbook entry: use interval median storage
            sib = [v for k, v in stor.items() if k.startswith(f"pt_{iv}_") and v["campaign"] == ("pre" if "pre_pt" in path else "post")]
            if not sib: continue
            info = dict(Cs=np.median([v["Cs"] for v in sib]), h=sib[0]["h"], logT_wb=np.nan,
                        campaign=sib[0]["campaign"]); flag = "storage=interval median"
        t, h = read_curve(path)
        rs = RS[iv[:3]]
        r = fit_one(t, h, info["Cs"], rs, logS_fixed=-6.0)          # main result: S fixed at 1e-6
        if r is not None:
            r["logT_S8"] = fit_one(t, h, info["Cs"], rs, -8.0)["logT"]   # sensitivity to S
            r["logT_S4"] = fit_one(t, h, info["Cs"], rs, -4.0)["logT"]
            free = fit_one(t, h, info["Cs"], rs)
            r["logT_free"], r["logS_free"] = free["logT"], free["logS"]
        if r is None: rows.append(dict(test=tid, interval=iv, campaign=info["campaign"], flag="too few points")); continue
        if r["h_first"] < 0.5: flag = (flag + "; " if flag else "") + "decay faster than sampling"
        logk = r["logT"] + np.log10(MU / (RHO * G * info["h"]))
        rows.append(dict(test=tid, interval=iv, campaign=info["campaign"], file=os.path.basename(path),
                         Cs=info["Cs"], logT_wb=info["logT_wb"], **r, logk=logk, flag=flag))
        print(f"{tid:16s} {info['campaign']:4s} logT={r['logT']:6.2f}±{r['se_logT']:.2f} (wb {info['logT_wb']:6.2f}) "
              f"S-range [{r['logT_S8']:.2f},{r['logT_S4']:.2f}] free={r['logT_free']:.2f}/S{r['logS_free']:.1f} rmse={r['rmse']:.3f} n={r['npts']:4d} {flag}")
    pd.DataFrame(rows).to_csv("data/refit_pulse_tests.csv", index=False)
