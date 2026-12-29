"""fit_post_pt_added_v1 (29 Dec 2026, DESCRIPTIVE; rules in gains_prepost_v3_amend.md, logged before this script was run).
Post-stimulation pulse tests found in the continuous INJ log and the Bronkhorst summary but absent from the test tables:
pt_inj1p2_n1, pt_inj1p1_n1, pt_inj1p1_n2, plus pt_inj1p2_bR (pt_inj1p2_b rebuilt from the logger, sensitivity only).
1. Records built from postHS_inj_p.txt (1 s): p_ini = median of the 30 s before the rise; shut-in = last sample at the peak value
   within 20 s of the rise; t = 0.1 s at shut-in, then seconds since shut-in; end at 1200 s or 5 s before the next rise >= 3 kPa.
   Written to isc_in/src/data/post_pt_added_v1/dp_input/<interval>/<test>.txt (t, dp, dp/dp0).
2. Volume V = flow_pct/100 x 666.67 mL/min x inj_dur_s (bronkhorst_post_summary.csv); VoverDp = V / dp0.
3. Fit: the CBP/Neuzil code of fit_post_pt_all_v4 (copied unchanged), all points, no deletions (primary) and 29-point log resampling
   (sensitivity); vs = 1, ceff = V/dp so that rc^2 = (V/dp) rho g / pi directly (v2 rule 1).
usage (repository root): python3 -I -B dfnhm/examples/field_analysis/pt_raw_check/fit_post_pt_added_v1.py <postHS_inj_p.txt>"""
import sys, hashlib
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT, FIELD_DATA
import numpy as np, pandas as pd
from scipy.special import j0, j1, y0, y1
from scipy.optimize import least_squares

SRC = Path(sys.argv[1]); SHA = "46c0a135085ae5c412fd4e6b8833c12a67b1191409a17f63227ef0c1c82771cd"
assert hashlib.sha256(SRC.read_bytes()).hexdigest() == SHA, "postHS_inj_p.txt differs from the file named in the amendment"
OCSV = OUT / "post_pt_added_v1.csv"; RDIR = FIELD_DATA / "post_pt_added_v1" / "dp_input"
assert not OCSV.exists() and not RDIR.exists(), "outputs are never overwritten"
RHOG = 1000 * 9.81; FS = 666.67 / 60 / 1e6
TESTS = [("pt_inj1p2_n1", "inj1p2", "INJ1.P2", "2017-03-06 08:42:34", "2017-03-06 08:42:12"),
         ("pt_inj1p1_n1", "inj1p1", "INJ1.P1", "2017-03-06 09:00:53", "2017-03-06 09:00:18"),
         ("pt_inj1p1_n2", "inj1p1", "INJ1.P1", "2017-03-10 09:02:48", "2017-03-10 09:02:42"),
         ("pt_inj1p2_bR", "inj1p2", "INJ1.P2", "2017-03-06 11:17:28", "2017-03-06 11:17:09")]

post = pd.read_csv(SRC, parse_dates=["Datetime"], encoding="utf-8"); tsec = post.Datetime.values.astype("datetime64[s]").astype(np.int64)
BK = pd.read_csv(FIELD_DATA / "bronkhorst_post_summary.csv", dtype={"bk": str}, encoding="utf-8")
BK["t"] = pd.to_datetime(BK.date.astype(str) + BK.bk.str.zfill(6), format="%Y%m%d%H%M%S")

def build(col, rise):
    r = pd.Timestamp(rise).value // 10**9; p = post[col].values
    pini = np.median(p[(tsec >= r - 30) & (tsec < r)])
    w = np.where((tsec >= r) & (tsec <= r + 20))[0]; ipk = w[np.argmax(p[w])]
    while ipk + 1 < len(p) and p[ipk + 1] == p[ipk]: ipk += 1
    tp = tsec[ipk]; after = np.where((tsec > tp + 5) & (tsec <= tp + 1200))[0]
    j = np.searchsorted(tsec, tsec[after] + 3, side="right") - 1
    nxt = after[(p[np.minimum(j, len(p) - 1)] - p[after]) >= 3]
    tend = (tsec[nxt[0]] - 5) if len(nxt) else tp + 1200
    k = np.where((tsec > tp) & (tsec <= tend))[0]
    t = np.r_[0.1, (tsec[k] - tp).astype(float)]; dp = np.r_[p[ipk], p[k]] - pini
    return np.c_[t, dp, dp / dp[0]], float(pini)

# --- CBP/Neuzil code copied unchanged from fit_post_pt_all_v4 ---
def crossing(g, p, thr):
    i0 = int(np.argmin(p)); lo = i0
    while lo > 0 and p[lo - 1] <= thr: lo -= 1
    hi = i0
    while hi < len(g) - 1 and p[hi + 1] <= thr: hi += 1
    a = g[lo] if lo == 0 else g[lo - 1] + (thr - p[lo - 1]) * (g[lo] - g[lo - 1]) / (p[lo] - p[lo - 1])
    b = g[hi] if hi == len(g) - 1 else g[hi] + (thr - p[hi]) * (g[hi + 1] - g[hi]) / (p[hi + 1] - p[hi])
    return np.array([a, b])
LU = np.linspace(-30, 8, 1600); U = np.exp(LU)
def cbp(t, a):
    f = (U * j0(U) - 2 * a * j1(U)) ** 2 + (U * y0(U) - 2 * a * y1(U)) ** 2
    return (8 * a / np.pi ** 2) * np.trapezoid(np.exp(-np.outer(t, U ** 2) / a) / f, LU, axis=1)
def logsample(t, s, n=30):
    ts = np.logspace(np.log10(t[0]), np.log10(t[-1]), n); return ts[:n - 1], np.interp(ts, t, s)[:n - 1]
# ----------------------------------------------------------------

def fit(t, s, vod):
    best = None
    for a0 in (-8.0, -3.0, 0.0):
        r = least_squares(lambda q: cbp(t / 10 ** q[1], 10 ** q[0]) - s, x0=[a0, 0.5], bounds=([-12, -3], [2, 5]))
        if best is None or r.cost < best.cost: best = r
    la, lt0 = best.x; sse = 2 * best.cost; grid = np.linspace(lt0 - 2, lt0 + 2, 41); prof = []
    for g0 in grid:
        rr = least_squares(lambda q: cbp(t / 10 ** g0, 10 ** q[0]) - s, x0=[la], bounds=([-12], [2])); prof.append(2 * rr.cost)
    ok = crossing(grid, np.array(prof), 2 * max(sse, 1e-12)); lrc2 = np.log10(vod * RHOG / np.pi)
    return dict(log_alpha=la, t0_s=10 ** lt0, logT_fit=lrc2 - lt0, logT_lo=lrc2 - ok.max(), logT_hi=lrc2 - ok.min(),
                at_edge=bool(ok.max() >= grid[-1] - 1e-9 or ok.min() <= grid[0] + 1e-9), alpha_at_bound=bool(la <= -11.99 or la >= 1.99),
                rms=float(np.sqrt(sse / len(t))), n_fit=len(t))

rows = []
for test, iv, col, rise, bk in TESTS:
    rec, pini = build(col, rise); (RDIR / iv).mkdir(parents=True, exist_ok=True)
    np.savetxt(RDIR / iv / f"{test}.txt", rec, delimiter="\t", fmt="%.6g")
    b = BK[BK.t == pd.Timestamp(bk)]; assert len(b) == 1, test; b = b.iloc[0]
    V = b.flow_pct / 100 * FS * b.inj_dur_s; vod = V / (rec[0, 1] * 1e3)
    t, s = rec[:, 0], rec[:, 2]; m = t > 0; t, s = t[m], s[m]
    h1 = float(s[t >= 1][0])
    for mode, (tf, sf) in (("all", (t, s)), ("resampled", logsample(t, s))):
        r = fit(tf, sf, vod)
        rows.append(dict(interval=iv, test=test, mode=mode, rise=rise, bk=b.bk, p_ini_kPa=pini, dp0_kPa=rec[0, 1], V_m3=V, VoverDp=vod,
                         H_at_1s=h1, t_end_s=t[-1], **r))
        print(test, mode, f"logT {r['logT_fit']:.2f} [{r['logT_lo']:.2f},{r['logT_hi']:.2f}] a {r['log_alpha']:.1f} edge {r['at_edge']} H1 {h1:.2f}", flush=True)
R = pd.DataFrame(rows); R.to_csv(OCSV, index=False, encoding="utf-8")
print(R[["test", "mode", "dp0_kPa", "V_m3", "VoverDp", "H_at_1s", "logT_fit", "logT_lo", "logT_hi", "log_alpha", "at_edge", "alpha_at_bound", "rms"]].round(4).to_string())
