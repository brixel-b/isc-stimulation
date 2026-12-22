"""Bottleneck test (BN), ANALYSIS step (bottleneck_prereg.md, tag bottleneck-prereg-20261222). Reads out/bottleneck/sim/*.csv and the
per-pair t50 values of the rescoring outputs (noise-free, primary): A, B from out/rescore; E1 (= E1_46), E2 from out/rescore_ext;
G, GE from out/flowpath/rescore. Readings exactly as pre-registered; all-18 readings scale the counts (4/5 -> >= 80 %, 2/5 -> <= 40 %,
3/5 -> >= 60 %). Pairs without a rock path in a network are skipped.
usage (from dfnhm/examples): python3 field_analysis/rescore/bottleneck_analyse.py -> out/bottleneck/result.json, per_network.csv"""
import os, glob, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); OUT = os.path.join(EX, "out", "bottleneck")
RES, CSV = os.path.join(OUT, "result.json"), os.path.join(OUT, "per_network.csv"); assert not os.path.exists(RES) and not os.path.exists(CSV)
BEST = {("mb", 34), ("mb", 36), ("mb", 41), ("v15", 35), ("v15", 36)}; STATES = ["A", "B", "E1", "E2", "G", "GE"]; rng = np.random.default_rng(20261222)
B = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(OUT, "sim", "*.csv")))], ignore_index=True)
T = pd.concat([pd.read_csv(os.path.join(EX, "out", d, "per_pair.csv")) for d in ("rescore", "rescore_ext", os.path.join("flowpath", "rescore"))])
T = T[(T.target == "T2") & (T.noise == "primary")].replace({"variant": {"E1_46": "E1"}}); T = T[T.variant.isin(STATES)]
T["s"] = np.log10(T.t50_pre / T.t50_post)
rows = []; desc = []
for (m, sd), G in B.groupby(["model", "seed"]):
    pre = G[G.state == "PRE"].set_index(["set", "source", "obs"]).B
    # H1
    h = G[(G.set == "H2") & (G.state != "PRE")].copy(); h["dB"] = h.B.values - pre.loc[list(zip(h.set, h.source, h.obs))].values
    h = h.merge(T[(T.model == m) & (T.seed == sd)][["variant", "source", "obs", "s"]].rename(columns={"variant": "state"}), on=["state", "source", "obs"])
    h = h[np.isfinite(h.dB) & np.isfinite(h.s)]
    rho = spearmanr(h.dB, h.s).statistic if len(h) > 2 else np.nan
    per_state = {st: float(spearmanr(q.dB, q.s).statistic) if q.dB.nunique() > 1 and len(q) > 2 else np.nan for st, q in h.groupby("state")}
    s_open, s_closed = float(h[h.dB > 0.1].s.median()), float(h[h.dB <= 0.1].s.median())
    # H2
    f = G[(G.set == "FLD3") & (G.state == "PRE")].dropna(subset=["B"]).copy(); f = f[f.d_m > 0]
    c = np.polyfit(np.log10(f.d_m), f.B, 1); f["res"] = f.B - np.polyval(c, np.log10(f.d_m))
    def netval(df, col, _unused):
        v = []
        for _, q in df.groupby("source"):
            if (q.fld3 == "gained").any() and (q.fld3 == "both").any(): v.append(q[q.fld3 == "gained"][col].median() - q[q.fld3 == "both"][col].median())
        return (float(np.median(v)) if v else np.nan), len(v)
    v_adj, nsrc = netval(f, "res", None); v_raw, _ = netval(f, "B", None)
    perm = []
    for _ in range(2000):
        g = f.copy(); g["fld3"] = g.groupby("source").fld3.transform(lambda z: rng.permutation(z.values)); perm.append(netval(g, "res", None)[0])
    p_perm = float(np.mean(np.asarray(perm) <= v_adj)) if np.isfinite(v_adj) else np.nan
    rows.append(dict(model=m, seed=int(sd), best=(m, int(sd)) in BEST, H1_rho=float(rho), H1_n=int(len(h)), **{f"H1_rho_{k}": v for k, v in per_state.items()},
                     s_med_dB_open=s_open, s_med_dB_closed=s_closed, n_dB_open=int((h.dB > 0.1).sum()),
                     H2_adj=v_adj, H2_raw=v_raw, H2_nsrc=nsrc, H2_p_perm=p_perm, H2_n_gained=int((f.fld3 == "gained").sum()), H2_n_both=int((f.fld3 == "both").sum())))
    # descriptive: gained pairs
    gq = G[(G.set == "FLD3")]; gp = gq[gq.state == "PRE"]
    for st in STATES:
        q = gq[gq.state == st].merge(gp[["source", "obs", "B"]].rename(columns={"B": "B0"}), on=["source", "obs"])
        desc.append(dict(model=m, seed=int(sd), best=(m, int(sd)) in BEST, state=st, share_gained_opened=float(((q.B - q.B0) > 0.1)[q.fld3 == "gained"].mean()),
                         share_both_opened=float(((q.B - q.B0) > 0.1)[q.fld3 == "both"].mean())))
    desc.append(dict(model=m, seed=int(sd), best=(m, int(sd)) in BEST, state="PRE", bseg_ev_gained=float(gp[gp.fld3 == "gained"].bseg_ev_m.median()),
                     bseg_ev_both=float(gp[gp.fld3 == "both"].bseg_ev_m.median()), bseg_s1_gained=float(gp[gp.fld3 == "gained"].bseg_s1_m.median()),
                     bseg_s1_both=float(gp[gp.fld3 == "both"].bseg_s1_m.median())))
D = pd.DataFrame(rows); E = pd.DataFrame(desc)
def h1(v, n):
    v = np.asarray(v, float); v = v[np.isfinite(v)]; med = float(np.median(v)); pos = int((v > 0).sum())
    if med >= 0.30 and pos >= int(np.ceil(0.8 * n)): return "SUPPORTED", med, pos
    if med < 0.10 or pos <= int(np.floor(0.4 * n)): return "NOT SUPPORTED", med, pos
    return "INCONCLUSIVE", med, pos
def h2(v, n):
    v = np.asarray(v, float); v = v[np.isfinite(v)]; med = float(np.median(v)); tight = int((v <= -0.3).sum()); pos = int((v > 0).sum())
    if tight >= int(np.ceil(0.8 * n)) and med <= -0.3: return "SUPPORTED", med, tight, pos
    if pos >= int(np.ceil(0.6 * n)) or med > -0.1: return "NOT SUPPORTED", med, tight, pos
    return "INCONCLUSIVE", med, tight, pos
out = dict(prereg_tag="bottleneck-prereg-20261222", readings={})
for sub, sel in (("best5", D.best), ("all18", D.best | ~D.best)):
    q = D[sel]; n = len(q); r1 = h1(q.H1_rho, n); r2 = h2(q.H2_adj, n)
    ee = E.merge(q[["model", "seed"]], on=["model", "seed"])
    out["readings"][sub] = dict(n=n, H1=dict(reading=r1[0], rho_median=r1[1], n_pos=r1[2], rho_range=[float(q.H1_rho.min()), float(q.H1_rho.max())],
                                             rho_per_state_median={st: float(q[f"H1_rho_{st}"].median()) for st in STATES if f"H1_rho_{st}" in q},
                                             s_median_dB_open=float(q.s_med_dB_open.median()), s_median_dB_closed=float(q.s_med_dB_closed.median())),
                                H2=dict(reading=r2[0], adj_median=r2[1], n_le_m03=r2[2], n_pos=r2[3], adj_range=[float(q.H2_adj.min()), float(q.H2_adj.max())],
                                        raw_median=float(q.H2_raw.median()), p_perm_median=float(q.H2_p_perm.median()), n_sources_median=float(q.H2_nsrc.median())),
                                descriptive=dict(share_gained_opened={st: float(ee[ee.state == st].share_gained_opened.median()) for st in STATES},
                                                 share_both_opened={st: float(ee[ee.state == st].share_both_opened.median()) for st in STATES},
                                                 bseg_event_dist_m=dict(gained=float(ee[ee.state == "PRE"].bseg_ev_gained.median()), both=float(ee[ee.state == "PRE"].bseg_ev_both.median())),
                                                 bseg_S1_dist_m=dict(gained=float(ee[ee.state == "PRE"].bseg_s1_gained.median()), both=float(ee[ee.state == "PRE"].bseg_s1_both.median()))))
D.to_csv(open(CSV, "x"), index=False); E.to_csv(open(os.path.join(OUT, "descriptive.csv"), "x"), index=False); json.dump(out, open(RES, "x"), indent=1)
print(json.dumps(out["readings"], indent=1))
