"""Field value of scenario signature 2 with the ON-test onset (24 Dec 2026; Bernard 09:42; field only, descriptive input to the step-E
registration). For every pair silent before stimulation under FLD3 (pre class NO RESPONSE), the ON onset (field_analysis/onset/onset.py
definition, copied unchanged: common threshold theta = 3 x max(sigma_pre/Q_pre, sigma_post/Q_post), common duration t*) is computed
before and after. Gained = no onset before and an onset after. Reported over all such pairs and over those in the 2D model section.
usage (from dfnhm/examples): python3 field_analysis/windows/field_gained_on_v1.py -> out/field_gained_on_v1.json"""
import os, sys, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); os.chdir(EX); sys.path[:0] = [EX, os.path.join(EX, "field_analysis", "windows")]
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
import fld3 as F3
FN = os.path.join(EX, "out", "field_gained_on_v1.json"); assert not os.path.exists(FN)
K, HOLD, SMOOTH, BASE = 3.0, 60, 60, 10
def rmed(x, n): return pd.Series(x).rolling(n, center=True, min_periods=1).median().values
def onset(t, x, Q, theta, tstar):   # copied from field_analysis/onset/onset.py, unchanged (amplitude output omitted)
    m = t <= tstar; t, x = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m])); s = rmed(x, SMOOTH)
    p = (s - np.median(s[t <= BASE])) / Q; above = (p > theta).astype(int)
    if len(above) < HOLD: return np.nan
    c = np.convolve(above, np.ones(HOLD, int), "valid"); j = np.where(c == HOLD)[0]
    return float(t[j[0]]) if len(j) else np.inf
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")); C = {}; rows = []
SEC = set(json.load(open(os.path.join(EX, "out", "baseline_v1", "v16u8", "r27.json")))["silent_agree"])   # silent pairs present in the model section
for r in P[P.pre_3 == "NO RESPONSE"].itertuples():
    th = K * max(r.pre_sigma / r.Qpre, r.post_sigma / r.Qpost); out = {}
    for c, test, Q in (("pre", r.source, r.Qpre), ("post", r.post_test, r.Qpost)):
        k = (c, r.source, test)
        if k not in C: C[k] = F3.load(c, r.source, test)
        t, x = C[k][r.obs]; out[c] = onset(np.asarray(t, float), np.asarray(x, float), Q, th, r.tstar)
    rows.append(dict(pair=f"{r.source}>{r.obs}", in_section=f"{r.source}>{r.obs}" in SEC, ton_pre=out["pre"], ton_post=out["post"],
                     gained=bool(not np.isfinite(out["pre"]) and np.isfinite(out["post"]))))
D = pd.DataFrame(rows)
res = dict(n_all=len(D), gained_all=int(D.gained.sum()), share_all=float(D.gained.mean()), n_section=int(D.in_section.sum()),
           gained_section=int(D[D.in_section].gained.sum()), share_section=float(D[D.in_section].gained.mean()),
           onset_before_all=int(np.isfinite(D.ton_pre).sum()), pairs=rows)
json.dump(res, open(FN, "x"), indent=1, default=float); print({k: v for k, v in res.items() if k != "pairs"})
