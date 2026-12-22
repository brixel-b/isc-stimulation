"""Flow-path test (FP), cross-hole rescoring of G and GE, ANALYSIS step (flowpath_prereg.md, tag flowpath-prereg-20261222): rescore_analyse.py
applied unchanged to the states G, GE of out/flowpath/rescore/sim (copy of rescore_ext_analyse.py with only the folder, state names and tag changed).
Original docstring follows.
Model rescoring, ANALYSIS step (rescore_prereg.md, tag rescore-prereg-20261222). Reads out/rescore/sim/*.npz and applies to the model
records exactly the field procedures:
  T1: the CS estimator of cs.py (prep_xy + estimate, amendments 1 and 2, derivative used). Per network: median dlogT and dlogD over the
      field-usable pairs that are also usable in the model (determinable, not ambiguous, shape SAME or SIMILAR).
  T2: the XS t50 procedure (binned/cross copied verbatim from xs.py; amplitude = median of the last 5 % of [0, t*] minus median of the
      first 30 s; t50 = first sustained crossing of half the amplitude). Per network: median of log10(t50_pre / t50_post) over the H2 pairs.
  Shape (descriptive): number of CHANGED pairs among the field-usable CS pairs, and whether INJ2-4 -> INJ1-5 is one of them.
Primary = noise-free records; secondary = each model record plus a block-resampled residual of the matching field record (one draw,
seed from sha256 of the pair and state, block 300 s, as CS).
Reading per target, model and variant: CONSISTENT if the field value is inside the 10-90 % range of the network values; robust if both
models read the same.
usage (from dfnhm/examples): python3 field_analysis/rescore/rescore_analyse.py  -> out/rescore/result.json, per_pair.csv, per_network.csv"""
import os, sys, json, glob, hashlib, numpy as np, pandas as pd
from scipy.ndimage import median_filter
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
os.environ.setdefault("XR_RAW_PRE", "/home/claude/audit_work/raw_a2_cs/precri/preCri/01_raw files")    # amendment-1 records (pairs used here are unchanged in amendment 2)
os.environ.setdefault("XR_RAW_POST", "/home/claude/audit_work/raw_a2_cs/postcri/postCri/01_raw files")
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
sys.path[:0] = [EX, os.path.join(EX, "field_analysis", "xhole_shift"), os.path.join(EX, "field_analysis", "xhole_refit")]
import cs, xr
import fld3 as F3
os.chdir(EX)
OUT = os.path.join(EX, "out", "flowpath", "rescore"); RES = os.path.join(OUT, "result.json"); assert not os.path.exists(RES), RES
NEED = pd.read_csv(os.path.join(EX, "out", "rescore", "pairs_needed.csv"))
V = pd.read_csv(os.path.join(ROOT, "data", "cri_paired_D_v12.csv")).set_index(["source", "obs"])
FA = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")).set_index(["source", "obs"])


# --- XS t50 procedure, copied verbatim from field_analysis/xhole_synthesis/xs.py (binned, cross) ---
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
    m = t <= ts; tt, xx = t[m], np.nan_to_num(x[m], nan=np.nanmedian(x[m]))
    A = float(np.median(xx[tt >= 0.95 * ts]) - np.median(xx[tt <= 30])); tb, xb, b = binned(t, x, ts); return cross(tb, xb, b, 0.5 * A)


def field_resid(camp, src, obs, kind):
    if kind == "T1":
        test = V.loc[(src, obs), "pre_test" if camp == "pre" else "post_test"]; t, x = xr.load(camp, src, test, obs)
    else:
        test = src if camp == "pre" else FA.loc[(src, obs), "post_test"]; t, x = F3.load(camp, src, test)[obs]
    x = np.nan_to_num(x, nan=np.nanmedian(x)); return x - pd.Series(x).rolling(60, center=True, min_periods=1).median().values
def add_noise(y, r, key):
    rng = np.random.default_rng(int.from_bytes(hashlib.sha256(key.encode()).digest()[:4], "big")); n = len(y)
    idx = np.concatenate([np.arange(s, s + cs.BLK) for s in rng.integers(0, max(len(r) - cs.BLK, 1), n // cs.BLK + 1)])[:n]
    return y + r[np.clip(idx, 0, len(r) - 1)]


RCACHE = {}
def resid(camp, src, obs, kind):
    k = (camp, src, obs, kind)
    if k not in RCACHE: RCACHE[k] = field_resid(camp, src, obs, kind)
    return RCACHE[k]


VARS = ("G", "GE")
rows = []
for f in sorted(glob.glob(os.path.join(OUT, "sim", "*.npz"))):
    Z = np.load(f); meta = json.loads(str(Z["_meta"])); model, seed = meta["model"], meta["seed"]
    for _, p in NEED.iterrows():
        kp = f"pre|{p.source}|{p.obs}|{p.Qpre}"
        if kp not in Z: continue
        for v in VARS:
            kq = f"{v}|{p.source}|{p.obs}|{p.Qpost}"
            if kq not in Z: continue
            for noise in ("primary", "secondary"):
                y0 = Z[kp][: int(p.Lpre)].astype(float); y1 = Z[kq][: int(p.Lpost)].astype(float)
                if noise == "secondary":
                    y0 = add_noise(y0, resid("pre", p.source, p.obs, p.target), f"{model}|{seed}|{v}|{p.source}|{p.obs}|{p.target}|pre")
                    y1 = add_noise(y1, resid("post", p.source, p.obs, p.target), f"{model}|{seed}|{v}|{p.source}|{p.obs}|{p.target}|post")
                t0 = np.arange(1.0, len(y0) + 1.0); t1 = np.arange(1.0, len(y1) + 1.0)
                o = dict(model=model, seed=seed, variant=v, noise=noise, target=p.target, source=p.source, obs=p.obs)
                if p.target == "T1":
                    e = cs.estimate(cs.prep_xy(t0, y0, p.Qpre), cs.prep_xy(t1, y1, p.Qpost), True)
                    o.update(determinable=e is not None, **(e or {}))
                else:
                    a, b = t50(t0, y0, p.Lpre), t50(t1, y1, p.Lpost); o.update(t50_pre=a, t50_post=b, dlog_Da=np.log10(a / b) if np.isfinite(a) and np.isfinite(b) else np.nan)
                rows.append(o)
P = pd.DataFrame(rows); P.to_csv(os.path.join(OUT, "per_pair.csv"), index=False)

FIELD = dict(T1_dlogT=0.32, T1_dlogD=0.52, T2_Da_ratio=1.39)   # pre-registered targets (amendment 1)
net = []
for (model, seed, v, noise), G in P.groupby(["model", "seed", "variant", "noise"]):
    g1 = G[G.target == "T1"]; use = g1[g1.determinable.astype(bool) & ~g1.ambiguous.fillna(True).astype(bool) & g1["shape"].isin(["SAME", "SIMILAR"])]
    g2 = G[G.target == "T2"].dropna(subset=["dlog_Da"])
    ch = g1[g1["shape"] == "CHANGED"]
    net.append(dict(model=model, seed=seed, variant=v, noise=noise, n_T1=len(use), dlogT=use.dlogT.median() if len(use) else np.nan,
                    dlogD=use.dlogD.median() if len(use) else np.nan, n_T2=len(g2), Da_ratio=10 ** g2.dlog_Da.median() if len(g2) else np.nan,
                    n_changed=len(ch), inj24_inj15_changed=bool(((ch.source == "inj2p4") & (ch.obs == "inj1p5")).any())))
N = pd.DataFrame(net); N.to_csv(os.path.join(OUT, "per_network.csv"), index=False)

def reading(vals, field):
    vals = np.asarray(vals, float); vals = vals[np.isfinite(vals)]
    if len(vals) == 0: return dict(reading="NO DATA")
    lo, hi, med = np.percentile(vals, 10), np.percentile(vals, 90), np.median(vals)
    r = "CONSISTENT" if lo <= field <= hi else ("NOT CONSISTENT (model too small)" if hi < field else "NOT CONSISTENT (model too large)")
    return dict(reading=r, p10=float(lo), median=float(med), p90=float(hi), n_networks=int(len(vals)), field=field)
res = dict(prereg_tag="flowpath-prereg-20261222", input_set="amendment 1 (Bernard 22 Dec 16:31)", targets=FIELD, readings={}, shape={})
for noise in ("primary", "secondary"):
    for v in VARS:
        for model in ("mb", "v15"):
            G = N[(N.model == model) & (N.variant == v) & (N.noise == noise)]
            k = f"{noise}|{v}|{model}"
            res["readings"][k] = dict(T1_dlogT=reading(G.dlogT, 0.32), T1_dlogD=reading(G.dlogD, 0.52),
                                      T2_logDa=reading(np.log10(G.Da_ratio), float(np.log10(1.39))),
                                      median_n_T1=float(G.n_T1.median()), median_n_T2=float(G.n_T2.median()))
            res["shape"][k] = dict(median_changed=float(G.n_changed.median()), share_with_inj24_inj15=float(G.inj24_inj15_changed.mean()))
        for t in ("T1_dlogT", "T1_dlogD", "T2_logDa"):
            a, b = res["readings"][f"{noise}|{v}|mb"][t]["reading"], res["readings"][f"{noise}|{v}|v15"][t]["reading"]
            res["readings"][f"{noise}|{v}|robust_{t}"] = "ROBUST (both models agree)" if a.split(" (")[0] == b.split(" (")[0] else "NOT ROBUST"
json.dump(res, open(RES, "x"), indent=1)
for k, d in res["readings"].items():
    if isinstance(d, dict): print(k, {t: (d[t]["reading"], round(d[t].get("median", np.nan), 3)) for t in ("T1_dlogT", "T1_dlogD", "T2_logDa")}, "nT1", d["median_n_T1"], "nT2", d["median_n_T2"])
    else: print(k, d)
print(json.dumps(res["shape"], indent=0))
