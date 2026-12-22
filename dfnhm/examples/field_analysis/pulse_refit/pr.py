"""PR: refit of all pre/post pulse tests with the Cooper-Bredehoeft-Papadopulos (1967) solution. Pre-registration pr_prereg.md
(tag pr-prereg-20261216). Archives (Bernard, 16 Dec): 2_preHS_pt.zip -> PRE dir, postHS_pt.zip -> POST dir (extracted after a path check).
usage (from dfnhm/examples): python3 field_analysis/pulse_refit/pr.py "<PRE dir>/2 preHS_pt" "<POST dir>/postHS_pt"
-> out/pr/tests.csv, out/pr/intervals.csv, out/pr/result.json (never overwritten)"""
import os, sys, re, glob, json, hashlib, numpy as np, pandas as pd
from scipy.special import j0, j1, y0, y1
from scipy.optimize import minimize_scalar
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); PRE, POST = sys.argv[1], sys.argv[2]
OUT = os.environ.get("PR_OUT", os.path.join(EX, "out", "pr")); os.makedirs(OUT, exist_ok=True)  # audit fix 22 Dec: PR_OUT = new folder for a rerun
for f in ("tests.csv", "intervals.csv", "result.json"): assert not os.path.exists(os.path.join(OUT, f)), f
# ---- type curves
ALPHAS = 10.0 ** np.arange(-10, -0.99, 0.5); LB = np.linspace(-7, 5, 1201)
lnu = np.linspace(np.log(1e-12), np.log(1e4), 60001); u = np.exp(lnu)
def Fcol(a):
    f = (u * j0(u) - 2 * a * j1(u)) ** 2 + (u * y0(u) - 2 * a * y1(u)) ** 2; out = np.empty(len(LB))
    for i in range(0, len(LB), 50):
        b = 10 ** LB[i:i + 50]; out[i:i + 50] = 8 * a / np.pi ** 2 * np.trapezoid(np.exp(-np.outer(b, u ** 2) / a) / f, lnu, axis=1)
    return np.clip(out, 0, 1)
TAB = {a: Fcol(a) for a in ALPHAS}
assert abs(np.interp(0.0, LB, TAB[ALPHAS[np.argmin(abs(np.log10(ALPHAS) + 3))]]) - 0.5729) < 2e-3, "type-curve validation failed"
def model(a, t, tau): return np.interp(np.log10(t / tau), LB, TAB[a], left=1.0, right=0.0)
# ---- loading
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest(); seen = {}; recs = []
def add(camp, intv, test, f, t, y):
    h = sha(f)
    if h in seen: recs.append(dict(campaign=camp, interval=intv, test=test, file=f, dup_of=seen[h])); return
    seen[h] = os.path.basename(f); recs.append(dict(campaign=camp, interval=intv, test=test, file=f, t=t, y=y))
for f in sorted(glob.glob(f"{PRE}/preHs_*_raw.txt")):
    m = re.match(r"preHs_(\w+?)_(\d+)_raw\.txt", os.path.basename(f)); d = np.loadtxt(f); add("pre", m.group(1), m.group(2), f, d[:, 0], d[:, 2])
for f in sorted(glob.glob(f"{PRE}/pt_prp3p1_*.txt")):
    m = re.match(r"pt_prp3p1_(\d+)\.txt$", os.path.basename(f))
    if not m: continue
    d = np.loadtxt(f); t, p = d[:, 0], d[:, 1]; b = np.median(p[t >= t.min() + 0.95 * (t.max() - t.min())]); add("pre", "prp3p1", m.group(1), f, t - t[0], (p - b) / (p[0] - b))
for f in sorted(glob.glob(f"{PRE}/pt_inj*_*.txt")):
    m = re.match(r"pt_(inj\dp\d)_(\d+)\.txt$", os.path.basename(f))
    if not m: continue
    d = np.loadtxt(f, delimiter="," if "," in open(f).readline() else None)   # amendment 16 Dec: 2 INJ files are 2-col raw (t, p), normalised as PRP3-1
    if d.shape[1] >= 3: add("pre", m.group(1), m.group(2), f, d[:, 0], d[:, 2])
    else:
        t, p_ = d[:, 0], d[:, 1]; bl = np.median(p_[t >= t.min() + 0.95 * (t.max() - t.min())]); add("pre", m.group(1), m.group(2), f, t - t[0], (p_ - bl) / (p_[0] - bl))
for f in sorted(glob.glob(f"{POST}/_dp input/*/pt_*.txt")):
    m = re.match(r"pt_(\w+?)_([a-z])\.txt$", os.path.basename(f))
    if not m: continue
    d = np.loadtxt(f); add("post", m.group(1), m.group(2), f, d[:, 0], d[:, 2])
# ---- fits
def fit(t, y, alphas=ALPHAS):
    m = (t > 0) & np.isfinite(y); t, y = t[m], y[m]; k = np.argmax(y < 0.02) if (y < 0.02).any() else len(y); t, y = t[:k], y[:k]
    if len(t) < 3: return None
    best = None
    for a in alphas:
        r = minimize_scalar(lambda lt: np.sum((y - model(a, t, 10 ** lt)) ** 2), bounds=(np.log10(t.min()) - 4, np.log10(t.max()) + 4), method="bounded", options=dict(xatol=1e-4))
        if best is None or r.fun < best[2]: best = (a, 10 ** r.x, r.fun)
    a, tau, sse = best; r2 = 1 - sse / np.sum((y - y.mean()) ** 2) if np.var(y) > 0 else np.nan
    return dict(alpha=a, tau=tau, r2=r2, n=len(t), y_last=float(y[-1]), t_last=float(t[-1]))
rows = []
for r in recs:
    if "dup_of" in r: rows.append(dict(campaign=r["campaign"], interval=r["interval"], test=r["test"], file=os.path.basename(r["file"]), dup_of=r["dup_of"])); continue
    f1 = fit(r["t"], r["y"]); f2 = fit(r["t"], r["y"], alphas=[ALPHAS[np.argmin(abs(np.log10(ALPHAS) + 5))]])
    row = dict(campaign=r["campaign"], interval=r["interval"], test=r["test"], file=os.path.basename(r["file"]))
    if f1: row.update(f1); row["tau_a1e-5"] = f2["tau"]; row["INCOMPLETE"] = f1["y_last"] > 0.1; row["POOR"] = f1["r2"] < 0.95; row["FAST"] = f1["n"] < 5
    rows.append(row)
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, "tests.csv"), index=False)
G = T[T.tau.notna()] if "tau" in T else T.iloc[:0]
I = []
DK = pd.read_csv(os.path.join(EX, "..", "..", "data", "aperture_all_intervals.csv"), index_col=0)
for k in sorted(set(G.interval)):
    a, b = G[(G.interval == k) & (G.campaign == "pre")], G[(G.interval == k) & (G.campaign == "post")]
    d = dict(interval=k, n_pre=len(a), n_post=len(b))
    for c, D in (("pre", a), ("post", b)):
        lt = np.log10(D.tau); d[f"{c}_logtau_med"] = float(lt.median()) if len(D) else np.nan; d[f"{c}_logtau_rng"] = float(lt.max() - lt.min()) if len(D) else np.nan
        d[f"{c}_flags"] = ",".join(sorted({fl for _, x in D.iterrows() for fl in ("INCOMPLETE", "POOR", "FAST") if x[fl]})); d[f"{c}_logtau_med_a1e-5"] = float(np.log10(D["tau_a1e-5"]).median()) if len(D) else np.nan
    d["dlogT_refit"] = d["pre_logtau_med"] - d["post_logtau_med"]; d["dlogT_refit_a1e-5"] = d["pre_logtau_med_a1e-5"] - d["post_logtau_med_a1e-5"]
    d["dlogk_original"] = float(DK.loc[k, "dlogk"]) if k in DK.index else np.nan; d["stimulated"] = bool(DK.loc[k, "stimulated"]) if k in DK.index else None
    d["diff"] = d["dlogT_refit"] - d["dlogk_original"]; d["sign_agrees"] = bool(np.sign(d["dlogT_refit"]) == np.sign(d["dlogk_original"])) if np.isfinite(d["diff"]) else None
    I.append(d)
I = pd.DataFrame(I); I.to_csv(os.path.join(OUT, "intervals.csv"), index=False)
both = I.dropna(subset=["dlogT_refit", "dlogk_original"])
X2 = pd.read_csv(os.path.join(EX, "out", "xs2", "pairs_xs2.csv")).groupby("source").dlog_src_s.first(); inj = (-X2).rename("inj")
J = both.set_index("interval").join(inj, how="inner")
res = dict(n_tests=int(T.tau.notna().sum()), n_duplicates=int(T.get("dup_of", pd.Series(dtype=object)).notna().sum()),
           flags=dict(INCOMPLETE=int(G.INCOMPLETE.astype(bool).sum()), POOR=int(G.POOR.astype(bool).sum()), FAST=int(G.FAST.astype(bool).sum())),  # audit fix 22 Dec: numpy-bool object sum was a logical OR
           intervals_compared=int(len(both)), sign_agreement=int(both.sign_agrees.sum()), changed_by_more_than_0_5=both.loc[both["diff"].abs() > 0.5, "interval"].tolist(),
           sign_flips=both.loc[~both.sign_agrees.astype(bool), "interval"].tolist(),
           rho_refit_vs_original=float(spearmanr(both.dlogT_refit, both.dlogk_original).statistic),
           rho_refit_vs_alpha1e5=float(spearmanr(both.dlogT_refit, both.dlogT_refit_a1e_5 if "dlogT_refit_a1e_5" in both else both["dlogT_refit_a1e-5"]).statistic),
           xs2_injectivity=dict(n=int(len(J)), rho_refit=float(spearmanr(J.dlogT_refit, J.inj).statistic) if len(J) > 2 else None,
                                rho_original=float(spearmanr(J.dlogk_original, J.inj).statistic) if len(J) > 2 else None,
                                sign_agree_refit=int((np.sign(J.dlogT_refit) == np.sign(J.inj)).sum()), sign_agree_original=int((np.sign(J.dlogk_original) == np.sign(J.inj)).sum())))
json.dump(res, open(os.path.join(OUT, "result.json"), "x"), indent=1)
print(json.dumps(res, indent=1)); print(I.round(2).to_string())
