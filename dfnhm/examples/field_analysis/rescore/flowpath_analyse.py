"""Flow-path test (FP), ANALYSIS step (flowpath_prereg.md, tag flowpath-prereg-20261222). Reads out/flowpath/sim/*_r*.json.
Per network and state: O_net = median over the 7 sources of O (NaN sources skipped). Readings (fixed in the pre-registration):
  best networks = M-B 34, 36, 41 and v15 35, 36 (held-out whitened RMS <= 1.2); n = 5:
  PATHS KEPT  if median O_net >= 0.80 and O_net >= 0.70 in >= 4/5;  PATHS MOVED if median O_net < 0.60 and O_net < 0.70 in >= 4/5;
  else PARTLY MOVED. POWER OK if PC1 or PC2 reads PATHS MOVED; otherwise METRICS NOT DIAGNOSTIC (no reading on the states).
  All 18 networks: same readings with >= 80 % of networks in place of 4/5.
Also reported (descriptive): J90, dlog d_Q, injectivity ratio, achieved model interval gains vs PR, steady secondary metrics.
usage (from dfnhm/examples): python3 field_analysis/rescore/flowpath_analyse.py -> out/flowpath/result.json, per_network.csv"""
import os, glob, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = os.path.join(EX, "out", "flowpath")
RES, CSV = os.path.join(OUT, "result.json"), os.path.join(OUT, "per_network.csv"); assert not os.path.exists(RES) and not os.path.exists(CSV)
BEST = {("mb", 34), ("mb", 36), ("mb", 41), ("v15", 35), ("v15", 36)}
STATES = ["A", "B", "E1", "E2", "G", "GE"]; CTRL = ["PC1", "PC2"]
R = {}
for f in sorted(glob.glob(os.path.join(OUT, "sim", "*_r*.json"))):
    if f.endswith("_inc.npz"): continue
    d = json.load(open(f)); R[(d["meta"]["model"], int(d["meta"]["seed"]))] = d
assert len(R) == 18, len(R)
def num(v):
    try: return float(v)
    except (TypeError, ValueError): return np.nan
rows = []
for (m, s), d in sorted(R.items()):
    T, C, S = d["transient"], d["controls"], d["steady"]; srcs = list(T)
    for st in STATES + CTRL:
        src_d = {k: (C[k][st] if st in CTRL else T[k][st]) for k in srcs}
        O = [num(v.get("O")) for v in src_d.values()]; J = [num(v.get("J90")) for v in src_d.values()]
        dC = [np.log10(num(T[k]["PRE"]["dQ"]) / num(src_d[k].get("dQ"))) if num(src_d[k].get("dQ")) > 0 else np.nan for k in srcs]
        II = [num(src_d[k].get("II_ratio")) for k in srcs]
        r = dict(model=m, seed=s, best=(m, s) in BEST, state=st, O_net=float(np.nanmedian(O)), O_min=float(np.nanmin(O)), J90_net=float(np.nanmedian(J)),
                 dlogC_net=float(np.nanmedian(dC)), II_ratio_net=float(np.nanmedian(II)), n_src=int(np.sum(np.isfinite(O))))
        if st in STATES:
            g = d["meta"]["gains"][st]; tg = d["meta"]["targets_PR"]
            r.update(gain_err_med=float(np.median([abs(g[h] - tg[h]) for h in tg])), gain_err_max=float(np.max([abs(g[h] - tg[h]) for h in tg])),
                     opened_m=d["meta"]["opened_length_m"][st],
                     st_Q_ratio_med=float(np.nanmedian([num(S[k][st]["Q_ratio"]) for k in srcs])),
                     st_J90_med=float(np.nanmedian([num(S[k][st]["J90_seg"]) for k in srcs])),
                     st_bottleneck_moved=int(sum(not S[k][st]["same_bind"] for k in srcs)))
        rows.append(r)
D = pd.DataFrame(rows)
def reading(v, need):
    v = np.asarray(v, float); v = v[np.isfinite(v)]; med = float(np.median(v))
    if med >= 0.80 and np.sum(v >= 0.70) >= need: return "PATHS KEPT", med
    if med < 0.60 and np.sum(v < 0.70) >= need: return "PATHS MOVED", med
    return "PARTLY MOVED", med
out = dict(prereg_tag="flowpath-prereg-20261222", best=sorted([f"{m} {s}" for m, s in BEST]), readings={})
for sub, sel, need in (("best5", D.best, 4), ("all18", D.best | ~D.best, int(np.ceil(0.8 * 18)))):
    rd = {}
    for st in STATES + CTRL:
        q = D[sel & (D.state == st)]; lab, med = reading(q.O_net, need)
        rd[st] = dict(reading=lab, O_net_median=med, O_net_range=[float(q.O_net.min()), float(q.O_net.max())], n_ge_070=int((q.O_net >= 0.70).sum()),
                      n_lt_070=int((q.O_net < 0.70).sum()), n=int(len(q)), J90_median=float(q.J90_net.median()), dlogC_median=float(q.dlogC_net.median()),
                      II_ratio_median=float(q.II_ratio_net.median()),
                      **({} if st in CTRL else dict(gain_err_median=float(q.gain_err_med.median()), steady_Q_ratio_median=float(q.st_Q_ratio_med.median()))))
    power = any(rd[c]["reading"] == "PATHS MOVED" for c in CTRL)
    rd["POWER"] = "POWER OK" if power else "METRICS NOT DIAGNOSTIC"
    out["readings"][sub] = rd
D.to_csv(open(CSV, "x"), index=False); json.dump(out, open(RES, "x"), indent=1)
for sub in out["readings"]:
    print(sub, out["readings"][sub]["POWER"])
    for st in STATES + CTRL:
        r = out["readings"][sub][st]; print(f"  {st:3s} {r['reading']:13s} O med {r['O_net_median']:.3f} range {r['O_net_range'][0]:.2f}-{r['O_net_range'][1]:.2f}"
                                           f"  J90 {r['J90_median']:.2f}  II x{r['II_ratio_median']:.2f}" + (f"  gain err {r['gain_err_median']:.2f}" if 'gain_err_median' in r else ""))
