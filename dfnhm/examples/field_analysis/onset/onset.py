"""Cross-hole response onset (ON), field data only (onset_prereg.md, tag onset-prereg-20261222, approved by Bernard 22 Dec 22:55).
Inputs: amendment-1 raw tree (FLD3_RAW, default /home/claude/audit_work/raw_a1) read with fld3.load; pairs, post tests, rates, t* and noise
from out/fld3_a1/pairs.csv; boundary times from out/field_boundary/pairs.csv (15 Dec rule; v12 records, used only as a flag and for the
truncated t50). t50 functions copied from xhole_synthesis/xs.py (binned, cross) unchanged.
usage (from dfnhm/examples): python3 field_analysis/onset/onset.py -> out/onset/pairs.csv, out/onset/result.json"""
import os, sys, json, itertools, numpy as np, pandas as pd
from scipy.ndimage import median_filter
from scipy.stats import wilcoxon
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); os.chdir(EX); sys.path.insert(0, EX)
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
import fld3 as F3
OUT = os.path.join(EX, "out", "onset"); os.makedirs(OUT, exist_ok=True); FP, FR = os.path.join(OUT, "pairs.csv"), os.path.join(OUT, "result.json")
assert not os.path.exists(FP) and not os.path.exists(FR)
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")); P = P[P.class_3.isin(["both", "gained"])].reset_index(drop=True)
TB = pd.read_csv(os.path.join(EX, "out", "field_boundary", "pairs.csv")).set_index("pair")
K, HOLD, SMOOTH, BASE, IMM = 3.0, 60, 60, 10, 20
CACHE = {}
def rec(camp, src, test, ob):
    k = (camp, src, test)
    if k not in CACHE: CACHE[k] = F3.load(camp, src, test)
    return CACHE[k][ob]
def rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def onset(t, x, Q, theta, tstar):
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = rmed(x, SMOOTH)
    p = (s - np.median(s[t <= BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < HOLD: return np.nan, np.nan
    c = np.convolve(above, np.ones(HOLD, int), "valid"); j = np.where(c == HOLD)[0]
    A = float(np.mean(p[t >= 0.9 * tstar]))
    return (float(t[j[0]]) if len(j) else np.inf), A
# --- copied from xs.py (unchanged) ---
def binned(t, x, tstar):
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); b = max(1.0, tstar / 2000.0)
    if b <= 1.0: return t, x, 1.0
    i = np.floor(t / b).astype(int); g = pd.DataFrame({"i": i, "x": x}).groupby("i").x.median(); return (g.index.values + 0.5) * b, g.values, b
def cross(tb, xb, b, target):
    if not np.isfinite(target) or target <= 0: return np.nan
    w, h = max(1, round(60 / b)), max(1, round(120 / b)); base = np.median(xb[tb <= 30]) if (tb <= 30).any() else xb[0]
    ok = (median_filter(xb, size=w, mode="nearest") - base >= target).astype(int)
    if len(ok) < h: return np.nan
    c = np.convolve(ok, np.ones(h, int), "valid"); j = np.where(c == h)[0]; return float(tb[j[0]]) if len(j) else np.nan
def t50(t, x, ts):
    m = t <= ts; tt, xx = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); A = float(np.median(xx[tt >= 0.95 * ts]) - np.median(xx[tt <= 30]))
    tb, xb, b = binned(t, x, ts); return cross(tb, xb, b, 0.5 * A)
rows = []
for r in P.itertuples():
    theta = K * max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost); row = dict(source=r.source, obs=r.obs, fld3=r.class_3, Qpre=r.Qpre, Qpost=r.Qpost, tstar=r.tstar, theta=theta)
    key = f"{r.source}>{r.obs}"; tbd = {}
    for c, test, Q in (("pre", r.source, r.Qpre), ("post", r.post_test, r.Qpost)):
        t, x = rec(c, r.source, test, r.obs); ton, A = onset(t, x, Q, theta, r.tstar); row[f"ton_{c}"], row[f"A_{c}"] = ton, A
        tb = TB.loc[key, f"tb1_{c}"] if key in TB.index and bool(TB.loc[key, f"ok1_{c}"]) else np.nan; tbd[c] = tb
        row[f"tb_{c}"] = tb; row[f"after_boundary_{c}"] = bool(np.isfinite(tb) and np.isfinite(ton) and ton > tb)
    tcut = np.nanmin([r.tstar, tbd["pre"], tbd["post"]]) if np.isfinite([tbd["pre"], tbd["post"]]).any() else r.tstar
    row["t_trunc"] = tcut
    for c, test in (("pre", r.source), ("post", r.post_test)):
        t, x = rec(c, r.source, test, r.obs); row[f"t50_full_{c}"] = t50(t, x, r.tstar); row[f"t50_trunc_{c}"] = t50(t, x, tcut)
    rows.append(row)
D = pd.DataFrame(rows)
imm = lambda v: np.isfinite(v) and v <= IMM
D["imm_pre"], D["imm_post"] = D.ton_pre.map(imm), D.ton_post.map(imm)
def dlog(a, b): return np.log10(a / b) if (np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0) else np.nan
D["dlog_ton"] = [np.nan if (ip and iq) else dlog(max(a, IMM), max(b, IMM)) for a, b, ip, iq in zip(D.ton_pre, D.ton_post, D.imm_pre, D.imm_post)]
D["indiv"] = ["earlier" if (np.isfinite(d) and d >= 0.1 and a - b >= 60) else "later" if (np.isfinite(d) and d <= -0.1 and b - a >= 60) else ("unchanged" if np.isfinite(d) else "n/a")
              for d, a, b in zip(D.dlog_ton, D.ton_pre, D.ton_post)]
D["dlogA"] = [np.log10(b / a) if (a > 0 and b > 0) else np.nan for a, b in zip(D.A_pre, D.A_post)]
D["dlog_t50_full"] = [dlog(a, b) for a, b in zip(D.t50_full_pre, D.t50_full_post)]
D["dlog_t50_trunc"] = [dlog(a, b) for a, b in zip(D.t50_trunc_pre, D.t50_trunc_post)]
B = D[(D.fld3 == "both") & np.isfinite(D.dlog_ton)]
w = wilcoxon(B.dlog_ton, alternative="greater") if len(B) > 1 else None
sm = B.groupby("source").dlog_ton.mean(); k = len(sm)
flips = [np.mean(sm.values * np.array(s)) for s in itertools.product([1, -1], repeat=k)]; p_sf = float(np.mean(np.array(flips) >= sm.mean() - 1e-12))
p_w = float(w.pvalue) if w is not None else np.nan; med = float(B.dlog_ton.median())
verdict = "EARLIER ONSET SUPPORTED" if (p_w < 0.05 and p_sf < 0.05) else ("NOT SUPPORTED" if med <= 0 else "WEAK")
grid = {}
for _, x in B.iterrows():
    if x.indiv == "n/a": continue
    a = "earlier" if x.dlog_ton > 0 else "later" if x.dlog_ton < 0 else "same"; amp = "A larger" if x.dlogA > 0 else "A equal or smaller"
    grid[f"{a} onset, {amp}"] = grid.get(f"{a} onset, {amp}", 0) + 1
G = D[D.fld3 == "gained"]
res = dict(prereg_tag="onset-prereg-20261222", verdict=verdict, n_pairs=int(len(B)), n_sources=k, median_dlog_ton=med, median_ratio=float(10 ** med),
           p_wilcoxon=p_w, p_signflip=p_sf, per_source=sm.round(3).to_dict(), indiv=B.indiv.value_counts().to_dict(), grid=grid,
           dropped_immediate_both=int(((D.fld3 == "both") & D.imm_pre & D.imm_post).sum()),
           censored=dict(pre=int(np.isinf(D[D.fld3 == "both"].ton_pre).sum()), post=int(np.isinf(D[D.fld3 == "both"].ton_post).sum())),
           after_boundary=dict(pre=int(B.after_boundary_pre.sum()), post=int(B.after_boundary_post.sum())),
           t50_full_median=float(np.nanmedian(B.dlog_t50_full)), t50_trunc_median=float(np.nanmedian(B.dlog_t50_trunc)),
           n_truncated=int((B.t_trunc < B.tstar).sum()),
           gained=dict(n=int(len(G)), post_onset_found=int(np.isfinite(G.ton_post).sum()), median_post_onset_s=float(np.nanmedian(G.ton_post.replace(np.inf, np.nan)))))
D.to_csv(open(FP, "x"), index=False); json.dump(res, open(FR, "x"), indent=1)
print(json.dumps(res, indent=1))
