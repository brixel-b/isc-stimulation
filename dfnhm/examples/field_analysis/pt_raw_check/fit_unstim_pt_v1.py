"""fit_unstim_pt_v1 (28 Dec 2026, DESCRIPTIVE): pre and post pulse tests of the nine unstimulated intervals with a pre test
(INJ2-2, INJ2-3, INJ2-5, PRP1-1, PRP1-2, PRP1-3, PRP2-2, PRP3-1, PRP3-2), fitted with the same Python CBP/Neuzil model as the
stimulated intervals (fit_pre_pt_v1, fit_post_pt_all_v4). Bernard chose "both, compare" (28 Dec): each test gives
  log t0 (pulse time constant; equal-compliance change = log t0_pre - log t0_post, no compliance needed), and
  log T with the measured compliance (pre: c_obs2 and v_w from the overview sheet, by test number; post: Ceff, Vs from the .m files).
Loading rules (as the pr refit, pr_prereg.md): pre PRP = preHs_<int>_<n>_raw.txt column 3; PRP3-1 = pt_prp3p1_<n>.txt (t, p)
normalised (p - b)/(p0 - b), b = median of the last 5 % of the record; pre INJ2 = pt_<int>_<n>.txt (column 3, or 2-column raw
normalised as PRP3-1); byte-identical files kept once. Post: .m settings parsed as in fit_post_pt_all_v4. Records > 300 points
are fitted on 300 log-spaced interpolated points; T range = misfit within 2x minimum (41-point profile in log t0).
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/fit_unstim_pt_v1.py pre|post"""
import sys, re, hashlib, warnings
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT), str(ROOT / "dfnhm" / "examples" / "field_analysis")]
from paths import OUT, FIELD_DATA
import numpy as np, pandas as pd
from scipy.special import j0, j1, y0, y1
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
CAMP = sys.argv[1]; assert CAMP in ("pre", "post"); OCSV = OUT / f"unstim_pt_{CAMP}_v1.csv"; assert not OCSV.exists()
IV = ["inj2p2", "inj2p3", "inj2p5", "prp1p1", "prp1p2", "prp1p3", "prp2p2", "prp3p1", "prp3p2"]; RHOG = 1000 * 9.81
DU = FIELD_DATA / "pt_unstim_inputs"
O = pd.read_excel(FIELD_DATA / "post_pt_mar2017" / "prehs_permanent_setup_pt_overview_check.xlsx", header=0).iloc[1:]
O = O[O.test_id.astype(str).str.match(r"PT_(INJ|PRP)\d\d_\d+$")].copy()
O["test"] = O.test_id.str.replace(r"PT_(INJ|PRP)(\d)(\d)_(\d+)", lambda m: f"{m.group(1).lower()}{m.group(2)}p{m.group(3)}_{m.group(4)}", regex=True)
for c in ("v_w", "c_obs2"): O[c] = pd.to_numeric(O[c], errors="coerce")
O = O.set_index("test")

LU = np.linspace(-30, 8, 1600); U = np.exp(LU)
def cbp(t, a):
    f = (U * j0(U) - 2 * a * j1(U)) ** 2 + (U * y0(U) - 2 * a * y1(U)) ** 2
    return (8 * a / np.pi ** 2) * np.trapezoid(np.exp(-np.outer(t, U ** 2) / a) / f, LU, axis=1)
def crossing(g, p, thr):
    i0 = int(np.argmin(p)); lo = i0
    while lo > 0 and p[lo - 1] <= thr: lo -= 1
    hi = i0
    while hi < len(g) - 1 and p[hi + 1] <= thr: hi += 1
    a = g[lo] if lo == 0 else g[lo - 1] + (thr - p[lo - 1]) * (g[lo] - g[lo - 1]) / (p[lo] - p[lo - 1])
    b = g[hi] if hi == len(g) - 1 else g[hi] + (thr - p[hi]) * (g[hi + 1] - g[hi]) / (p[hi + 1] - p[hi])
    return np.array([a, b])
def norm_raw(t, p):
    b = np.median(p[t >= t.min() + 0.95 * (t.max() - t.min())]); return t - t[0], (p - b) / (p[0] - b)
def parse_m(path):
    src = "\n".join(l for l in path.read_text(encoding="utf-8", errors="replace").replace("\r", "").splitlines() if not l.strip().startswith("%"))
    g = lambda k: float(re.search(rf"{k}\s*=\s*([0-9.eE+-]+)", src).group(1))
    return dict(ceff=g("Ceff"), vs=g("Vs"), dels=[int(x) for x in re.findall(r"^\s*t\((\d+)\)\s*=\s*\[\]", src, re.M)],
                resample=bool(re.search(r"fit\('nsl',\s*p,\s*ts,\s*ss\)", src)))

recs, seen = [], {}
def add(iv, test, f, t, y, ceff, vs, note=""):
    h = hashlib.sha256(Path(f).read_bytes()).hexdigest()
    if h in seen: print("duplicate", test, "=", seen[h]); return
    seen[h] = test; m = (t > 0) & np.isfinite(y); recs.append((iv, test, Path(f).name, t[m], y[m], ceff, vs, note))
if CAMP == "pre":
    for iv in IV:
        if iv.startswith("prp") and iv != "prp3p1":
            for f in sorted((DU / "pre_prp").glob(f"preHs_{iv}_*_raw.txt")):
                n = re.search(r"_(\d+)_raw", f.name).group(1); d = np.loadtxt(f); key = f"{iv}_{n}"
                add(iv, key, f, d[:, 0], d[:, 2], O.c_obs2.get(key, np.nan), O.v_w.get(key, np.nan))
        elif iv == "prp3p1":
            for f in sorted((DU / "pre_prp").glob("pt_prp3p1_*.txt")):
                n = re.search(r"_(\d+)\.txt", f.name).group(1); d = np.loadtxt(f); t, y = norm_raw(d[:, 0], d[:, 1]); key = f"{iv}_{n}"
                add(iv, key, f, t, y, O.c_obs2.get(key, np.nan), O.v_w.get(key, np.nan), "normalised raw")
        else:
            for f in sorted((FIELD_DATA / "pre_pt").glob(f"pt_{iv}_*.txt")):
                if not re.fullmatch(rf"pt_{iv}_\d+\.txt", f.name): continue
                n = re.search(r"_(\d+)\.txt", f.name).group(1); key = f"{iv}_{n}"
                d = np.loadtxt(f, delimiter="," if "," in f.read_text(encoding="utf-8").splitlines()[0] else None)
                if d.shape[1] >= 3: t, y, note = d[:, 0], d[:, 2], ""
                else: (t, y), note = norm_raw(d[:, 0], d[:, 1]), "normalised raw"
                add(iv, key, f, t, y, O.c_obs2.get(key, np.nan), O.v_w.get(key, np.nan), note)
else:
    for iv in IV:
        for mf in sorted((DU / "post_matlab").glob(f"process_{iv}_*.m")):
            test = mf.stem.replace("process_", ""); P = parse_m(mf); f = DU / "post_dp" / iv / f"pt_{test}.txt"
            d = np.loadtxt(f); t, y = d[:, 0], d[:, 2]; m = t > 0; t, y = t[m], y[m]
            for k in P["dels"]: t, y = np.delete(t, k - 1), np.delete(y, k - 1)
            add(iv, test, f, t, y, P["ceff"], P["vs"], "resampled 29 (as .m)" if P["resample"] else "")

rows = []
for iv, test, fn, t, y, ceff, vs, note in recs:
    if len(t) > 300: tf = np.logspace(np.log10(t[0]), np.log10(t[-1]), 300); yf = np.interp(tf, t, y)
    else: tf, yf = t, y
    best = None
    for a0 in (-8.0, -3.0, 0.0):
        r = least_squares(lambda q: cbp(tf / 10 ** q[1], 10 ** q[0]) - yf, x0=[a0, 1.0], bounds=([-12, -3], [2, 6]))
        if best is None or r.cost < best.cost: best = r
    la, lt0 = best.x; sse = 2 * best.cost
    grid = np.linspace(lt0 - 2, lt0 + 2, 41); prof = []
    for g0 in grid:
        rr = least_squares(lambda q: cbp(tf / 10 ** g0, 10 ** q[0]) - yf, x0=[la], bounds=([-12], [2])); prof.append(2 * rr.cost)
    lo, hi = crossing(grid, np.array(prof), 2 * max(sse, 1e-12))
    lrc2 = np.log10(vs * ceff * RHOG / np.pi) if np.isfinite(ceff) and np.isfinite(vs) and ceff > 0 else np.nan
    rows.append(dict(campaign=CAMP, interval=iv, test=test, file=fn, note=note, n_fit=len(tf), ceff=ceff, vs=vs, log_alpha=la, log_t0=lt0,
                     log_t0_lo=lo, log_t0_hi=hi, logT_meas=lrc2 - lt0, rms=float(np.sqrt(sse / len(tf))),
                     alpha_at_bound=bool(la <= -11.99 or la >= 1.99), at_edge=bool(lo <= grid[0] + 1e-9 or hi >= grid[-1] - 1e-9), H_first=float(y[0])))
    print(f"{test:12s} log t0 {lt0:6.2f} [{lo:5.1f},{hi:5.1f}] logT_meas {rows[-1]['logT_meas']:6.2f} a {la:5.1f} rms {rows[-1]['rms']:.3f} n {len(tf)} {note}", flush=True)
pd.DataFrame(rows).to_csv(OCSV, index=False, encoding="utf-8"); print("wrote", OCSV)
