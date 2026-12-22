"""XR: Theis refit of the 36 paired cross-hole records with derivative-based common windows (plan xr_prereg.md, tag xr-prereg-20261221).
usage (from the repository root):
  python3 dfnhm/examples/field_analysis/xhole_refit/xr.py gate            -> reproduction check with the v12 windows (stop if it fails)
  python3 dfnhm/examples/field_analysis/xhole_refit/xr.py run <variant>   -> variant in main, S1, S2, S4 (S3 = main filtered to A only)
Outputs in out/xr/ (refuses to overwrite)."""
import os, sys, json, hashlib, numpy as np, pandas as pd
from scipy.special import exp1
from scipy.optimize import least_squares
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
RAW = {"pre": os.environ.get("XR_RAW_PRE", f"{ROOT}/isc_in/src/data/pre_cri/preCri/01_raw files"), "post": os.environ.get("XR_RAW_POST", f"{ROOT}/isc_in/src/data/post_cri/postCri/01_raw files")}
OUT = f"{ROOT}/out/xr"; RHOG = 9810.0; L_BOURDET = 0.2; BINS_PER_DECADE = 10
V = pd.read_csv(os.environ.get("XR_PAIRS", f"{ROOT}/data/cri_paired_D_v12.csv")); used = {}


def load(camp, src, test, obs):
    suf = "" if camp == "pre" else "_" + test.split("_")[-1]
    for kind in ("inj", "mon"):
        f = f"{RAW[camp]}/{src}/cri_{src}_{kind}{suf}_bu.txt"
        if not os.path.exists(f): continue
        d = pd.read_csv(f, sep="\t"); cols = {c.replace("_", ""): c for c in d.columns[1:]}
        if obs in cols:
            used[f] = hashlib.sha256(open(f, "rb").read()).hexdigest()
            return d.e_time.values.astype(float), d[cols[obs]].values.astype(float)
    raise FileNotFoundError(f"{camp} {src} {test} {obs}")


def noise(t, x):
    x = np.nan_to_num(x, nan=np.nanmedian(x)); r = x - pd.Series(x).rolling(300, center=True, min_periods=1).median().values
    sig = 1.4826 * np.median(np.abs(r - np.median(r))); u = np.unique(np.round(x, 6)); q = float(np.min(np.diff(u))) if len(u) > 1 else 0.0
    return float(sig), q


def logbin(t, x):
    tend = t.max(); e = 10 ** np.arange(0, np.log10(tend) + 1 / BINS_PER_DECADE, 1 / BINS_PER_DECADE); tb, xb = [], []
    for a, b in zip(e[:-1], e[1:]):
        m = (t >= a) & (t < b) & np.isfinite(x)
        if m.sum() >= 3: tb.append(np.median(t[m])); xb.append(np.median(x[m]))
    return np.array(tb), np.array(xb)


def bourdet(t, p):
    lt = np.log(t); Lln = L_BOURDET * np.log(10); d = np.full(len(t), np.nan)
    for i in range(len(t)):
        j = np.flatnonzero(lt[i] - lt >= Lln); k = np.flatnonzero(lt - lt[i] >= Lln)
        if j.size and k.size:
            j, k = j[-1], k[0]; d1, d2 = lt[i] - lt[j], lt[k] - lt[i]
            d[i] = ((p[i] - p[j]) / d1 * d2 + (p[k] - p[i]) / d2 * d1) / (d1 + d2)
        elif k.size: k = k[0]; d[i] = (p[k] - p[i]) / (lt[k] - lt[i])
        elif j.size: j = j[-1]; d[i] = (p[i] - p[j]) / (lt[i] - lt[j])
    return d


def campaign_window(tb, pb, db, sig, q, decline=0.8, end_frac=1.0):
    above = pb > 5 * sig + q; ts = np.nan
    for i in range(len(tb) - 2):
        if tb[i] >= 10 and above[i] and above[i + 1] and above[i + 2]: ts = tb[i]; break
    if not np.isfinite(ts): return np.nan, np.nan, False
    m = (tb >= ts) & np.isfinite(db)
    if m.sum() < 3: return ts, tb[-1], False
    ii = np.flatnonzero(m); imax = ii[np.argmax(db[m])]; later = db[imax + 1:]
    peak = bool(np.any(later[np.isfinite(later)] < decline * db[imax]))
    te = tb[imax] * end_frac if peak else tb[-1]
    return ts, te, peak


def fit(tb, pb, ts, te, r):
    m = (tb >= ts) & (tb <= te) & (pb > 0); t, p = tb[m], pb[m]
    if len(t) < 4: return None
    def res(z): return np.log10(np.exp(z[0]) * exp1(np.exp(z[1]) / t)) - np.log10(p)
    best = None
    for tc0 in (r ** 2 / (4 * D) for D in (1e-3, 1e-2, 1e-1, 1, 10)):
        for c0 in (p[-1], 3 * p[-1], 10 * p[-1]):
            try:
                s = least_squares(res, [np.log(c0), np.log(tc0)], method="trf")
                if best is None or s.cost < best.cost: best = s
            except Exception: pass
    if best is None: return None
    rr = best.fun; n = len(rr); J = best.jac; s2 = (rr @ rr) / max(n - 2, 1)
    try: cov = np.linalg.inv(J.T @ J) * s2; se = np.sqrt(np.diag(cov)) / np.log(10)
    except np.linalg.LinAlgError: se = [np.nan, np.nan]
    return dict(C_kPa=float(np.exp(best.x[0])), tc=float(np.exp(best.x[1])), rmse=float(np.sqrt(np.mean(rr ** 2))), n=n,
                se_log10C=float(se[0]), se_log10tc=float(se[1]), decades=float(np.log10(te / ts)))


def params(f, Q_mlmin, r):
    Qm3 = Q_mlmin / 6e7; T = Qm3 * RHOG / (4 * np.pi * f["C_kPa"] * 1e3); D = r ** 2 / (4 * f["tc"])
    return T, T / D, D, f["tc"]


def grade(f):
    if f is None: return "C"
    if f["rmse"] <= 0.05 and f["decades"] >= 1: return "A"
    if f["rmse"] <= 0.10 and f["decades"] >= 0.5: return "B"
    return "C"


def prep(row, camp):
    test = row.pre_test if camp == "pre" else row.post_test; t, x = load(camp, row.source, test, row.obs)
    sig, q = noise(t, x); tb, pb = logbin(t[t > 0], x[t > 0]); db = bourdet(tb, pb); return tb, pb, db, sig, q


def gate():
    os.makedirs(OUT, exist_ok=True); G = f"{OUT}/gate.csv"; assert not os.path.exists(G)
    rows = []
    for _, r in V[V.usable].iterrows():
        out = dict(source=r.source, obs=r.obs)
        for camp, ts, te, T0, Q in (("pre", r.ts_pre, r.te_pre, r.T0, r.Qpre), ("post", r.ts_post, r.te_post, r.T1, r.Qpost)):
            tb, pb, db, sig, q = prep(r, camp); f = fit(tb, pb, ts, te, r.r)
            T = params(f, Q, r.r)[0] if f else np.nan; out[f"dlogT_{camp}"] = np.log10(T) - np.log10(T0)
        rows.append(out)
    g = pd.DataFrame(rows); g.to_csv(G, index=False)
    ok = ((g.dlogT_pre.abs() <= 0.05) & (g.dlogT_post.abs() <= 0.05)).sum()
    print(g.round(3).to_string()); print(f"GATE: {ok}/{len(g)} pairs within 0.05 log10 T in both campaigns (need >= 20) ->", "PASS" if ok >= 20 else "FAIL")


def gate2():
    """Amendment 1: implementation check against dfnhm/dfnhm/analysis.py fit_theis on the v12 binned records and its effective window."""
    import pickle; sys.path.insert(0, f"{ROOT}/dfnhm"); from dfnhm import analysis as A
    os.makedirs(OUT, exist_ok=True); G = f"{OUT}/gate2.csv"; assert not os.path.exists(G)
    DG = pickle.load(open(f"{ROOT}/data/rawcri_v12/v12_diag.pkl", "rb")); rows = []
    for _, r in V[V.usable].iterrows():
        for camp, ts, te, Q in (("pre", r.ts_pre, r.te_pre, r.Qpre), ("post", r.ts_post, r.te_post, r.Qpost)):
            g = DG[(f"{r.source}-{r.obs}", camp)]; t, p = np.asarray(g["tb"]), np.asarray(g["pb"]); m = (t >= ts) & (t <= te)
            fo = A.fit_theis(t[m], p[m] * 1e3, r.r, Q / 6e7); vw = A._valid_window(t[m], p[m] * 1e3) & (p[m] * 1e3 >= 100); tw = t[m][vw]
            fm = fit(t, p, tw.min(), tw.max(), r.r)
            rows.append(dict(source=r.source, obs=r.obs, camp=camp, dlogT=np.log10(params(fm, Q, r.r)[0] / fo["T"])))
    g = pd.DataFrame(rows); g.to_csv(G, index=False); ok = int((g.dlogT.abs() <= 0.01).sum())
    print(f"GATE2: {ok}/{len(g)} within 0.01 log10 T (need >= 44) ->", "PASS" if ok >= 44 else "FAIL")


def run(variant):
    os.makedirs(OUT, exist_ok=True); P = f"{OUT}/pairs_{variant}.csv"; assert not os.path.exists(P)
    dec = 0.5 if variant == "S2" else 0.8; ef = 0.8 if variant == "S1" else 1.0; rows = []
    for _, r in V.iterrows():
        o = dict(source=r.source, obs=r.obs, r=r.r, Qpre=r.Qpre, Qpost=r.Qpost); W = {}
        for camp in ("pre", "post"):
            tb, pb, db, sig, q = prep(r, camp); ts, te, pk = campaign_window(tb, pb, db, sig, q, dec, ef)
            W[camp] = (tb, pb, ts, te); o.update({f"sigma_{camp}": sig, f"ts_{camp}": ts, f"te_{camp}": te, f"peak_{camp}": pk})
        if variant == "S4": win = {c: (W[c][2], W[c][3]) for c in W}
        else:
            ts, te = np.nanmax([W["pre"][2], W["post"][2]]), np.nanmin([W["pre"][3], W["post"][3]]); win = {c: (ts, te) for c in W}
        o["admissible"] = True; o["reason"] = ""
        for c in W:
            tb, pb = W[c][0], W[c][1]; ts, te = win[c]
            nb = int(((tb >= ts) & (tb <= te)).sum()) if np.isfinite(ts) and np.isfinite(te) else 0
            if not (np.isfinite(ts) and np.isfinite(te)) or te <= ts or np.log10(te / ts) < 0.5 or nb < 6:
                o["admissible"] = False; o["reason"] += f"{c}: window {ts:.0f}-{te:.0f} s, {nb} bins; "
        for c in W:
            tb, pb = W[c][0], W[c][1]; ts, te = win[c]; Q = r.Qpre if c == "pre" else r.Qpost
            f = fit(tb, pb, ts, te, r.r) if o["admissible"] else None
            o[f"wts_{c}"], o[f"wte_{c}"] = ts, te; o[f"q_{c}"] = grade(f) if f else ""
            if f:
                T, S, D, tc = params(f, Q, r.r); o.update({f"T_{c}": T, f"S_{c}": S, f"D_{c}": D, f"tc_{c}": tc, f"rmse_{c}": f["rmse"],
                    f"n_{c}": f["n"], f"se_log10T_{c}": f["se_log10C"], f"se_log10tc_{c}": f["se_log10tc"], f"C_kPa_{c}": f["C_kPa"]})
        rows.append(o)
    d = pd.DataFrame(rows); d["usable"] = d.q_pre.isin(["A", "B"]) & d.q_post.isin(["A", "B"])
    for p in ("T", "S", "D", "tc"):
        if f"{p}_pre" in d: d[f"d_{p}"] = np.log10(d[f"{p}_post"]) - np.log10(d[f"{p}_pre"])
    d.to_csv(P, index=False); json.dump(used, open(f"{OUT}/raw_files_{variant}.sha256.json", "w"), indent=1)
    print(variant, "pairs", len(d), "admissible", int(d.admissible.sum()), "usable", int(d.usable.sum()),
          "grades pre", d.q_pre.value_counts().to_dict(), "post", d.q_post.value_counts().to_dict())


if __name__ == "__main__":
    {"gate": gate, "gate2": lambda: gate2()}.get(sys.argv[1], lambda: run(sys.argv[2]))()
