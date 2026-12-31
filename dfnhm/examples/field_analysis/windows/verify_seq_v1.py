"""verify_seq_v1 (31 Dec 2026, DESCRIPTIVE; rules verify_seq_prereg.md, committed before running): v16u9 step-by-step reconstruction tested against
the stimulation records (reached sets, strength ranking, step change, seismic reach, strain-straddled faults) and evolving preferential pathways.
usage: python3 -I -B verify_seq_v1.py -> out/verify_seq_v1/"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "verify_seq_v1")
os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C, steady_refined_v3 as SR
from dfnhm import qc as QC
from scipy.stats import spearmanr
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; THR = 0.002
MON = ["prp1p1", "prp1p2", "prp1p3", "prp2p1", "prp2p2", "prp3p1", "prp3p2", "sbh4p1"]
R4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "responses.csv"), encoding="utf-8"); P4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "periods.csv"), encoding="utf-8")
SS = pd.read_csv(os.path.join(EX, "out", "seis_seq_v16u9_v1", "steps.csv"), encoding="utf-8"); REACH = {r.hs: (float(r.reach_p90), float(r.reach_max)) for r in SS.drop_duplicates("hs").itertuples()}
STR = pd.read_csv(os.path.join(EX, "out", "fbg_allhs_v1", "straddles.csv"), encoding="utf-8"); STRZ = {h: sorted(set(STR[STR.hs == h].fault)) for h in ORDER}
def field(h):
    cls = {r.obs: r.cls for r in R4[R4.hs == h].itertuples()}; rf, grow = {}, {}
    for o in MON:
        p = P4[(P4.hs == h) & (P4.obs == o)].sort_values("period"); x = (p.net_rise_kPa / (p.pinj_max_MPa * 1000)).fillna(0).clip(lower=0)
        rf[o] = float(x.max()) if len(x) else 0.0; q = p[p.responding | p.small]
        grow[o] = float((q.net_rise_kPa.iloc[-1] / (q.pinj_max_MPa.iloc[-1] * 1000)) - (q.net_rise_kPa.iloc[0] / (q.pinj_max_MPa.iloc[0] * 1000))) if len(q) >= 2 else np.nan
    return cls, rf, grow
rows, prow, refrows, qcs = [], [], [], []
for sd in (27, 199, 218, 247):
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu; rg = fw.m.fluid.rho_g
    FN = list(fw.Z.FNAMES); fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone); isf = np.asarray(net.fr.is_fault, bool)
    zname = np.array([FN[int(zone[fid[e]])] if isf[fid[e]] and 0 <= int(zone[fid[e]]) < len(FN) else "background" for e in range(len(si))])
    L = np.linalg.norm(X[si] - X[sj], axis=1); mid = 0.5 * (X[si] + X[sj]); wells = {o: int(net.wells[o]) for o in MON if o in net.wells}
    STRUCT = getattr(fw.Z, "STRUCT", {}) or {}
    lTf = lambda b: np.log10(rg * b ** 3 / (12 * mu))
    def solve(b, src):
        T = b ** 3 / (12 * mu); p, q, Q, live, c = SR.radial(net, T, int(net.wells[src]), edge); qcs.append(dict(seed=sd, src=src, **c))
        r = {o: (float(p[w]) / 1e4 if np.isfinite(p[w]) else 0.0) for o, w in wells.items()}; return p, q, live, r
    def pathways(b, q, live, brmask, src, targets):
        fl = np.abs(q) * L; fl[~live | bh] = 0; tot = fl.sum(); o = np.sort(fl)[::-1]; nlive = int((live & ~bh).sum())
        conc = float(np.searchsorted(np.cumsum(o), 0.8 * tot) + 1) / max(nlive, 1) if tot > 0 else np.nan
        zs = {g: float(fl[np.isin(zname, m)].sum() / tot) if tot > 0 else np.nan for g, m in (("S1", ["S1.0", "S1.1", "S1.2", "S1.3"]), ("S3", ["S3.1", "S3.2"]), ("background", ["background"]))}
        brs = float(fl[brmask].sum() / tot) if tot > 0 else np.nan
        w = np.where(bh, lTf(b).max() + 5, lTf(b)); od = np.lexsort((np.arange(len(w)), -np.round(w, 9))); par = np.arange(n); adj = [[] for _ in range(n)]
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for e in od:
            u, v = f(si[e]), f(sj[e])
            if u == v: continue
            par[u] = v; adj[si[e]].append((sj[e], e)); adj[sj[e]].append((si[e], e))
        a0 = int(net.wells[src]); prev = {a0: (-1, -1)}; st = [a0]
        while st:
            x = st.pop()
            for y, e in adj[x]:
                if y not in prev: prev[y] = (x, e); st.append(y)
        bts, lens = [], []
        for o in targets:
            if o not in wells or wells[o] not in prev: continue
            es = []; x = wells[o]
            while x != a0: x, e = prev[x]; es.append(e)
            es = [e for e in es if not bh[e]]
            if es: bts.append(float(w[es].min())); lens.append(float(L[es].sum()))
        return dict(channel80=conc, share_S1=zs["S1"], share_S3=zs["S3"], share_bg=zs["background"], share_bridge=brs,
                    wp_bottleneck_med=float(np.median(bts)) if bts else np.nan, wp_len_med=float(np.median(lens)) if lens else np.nan)
    states = ["pre"] + [f"after_{h}" for h in ORDER]; br_upto = {"pre": np.zeros(len(si), bool)}; acc = np.zeros(len(si), bool)
    for h in ORDER: acc = acc | np.asarray(Zs[f"newbr_{h}"], bool); br_upto[f"after_{h}"] = acc.copy()
    for k, h in enumerate(ORDER):
        src = fw.Z.INJ[h]; sb, sa = states[k], states[k + 1]; bb, ba = Zs[f"b_{sb}"], Zs[f"b_{sa}"]
        cls, rf, grow = field(h); fset = {o for o, c in cls.items() if c == "HYDRAULIC" and o in wells}
        pb_, qb_, lb_, rb = solve(bb, src); pa_, qa_, la_, ra = solve(ba, src)
        ma, mb = {o for o, v in ra.items() if v >= THR}, {o for o, v in rb.items() if v >= THR}; obs = [o for o in MON if o in wells]
        rho = spearmanr([rf[o] for o in obs], [ra[o] for o in obs]).correlation if len(obs) > 2 else np.nan
        g_m = [np.log10(max(ra[o], 1e-12) / max(rb[o], 1e-12)) for o in obs if np.isfinite(grow[o])]; g_f = [grow[o] for o in obs if np.isfinite(grow[o])]
        rho3 = spearmanr(g_f, g_m).correlation if len(g_f) > 2 else np.nan
        chg = ((ba > 1.01 * bb) | np.asarray(Zs[f"newbr_{h}"], bool)) & ~bh; dsrc = np.linalg.norm(mid - X[int(net.wells[src])], axis=1); p90, dmax = REACH[h]
        Lc = float(L[chg].sum()); share = {c: (float(L[chg & m].sum()) / Lc if Lc > 0 else np.nan) for c, m in (("inside", dsrc <= p90), ("fringe", (dsrc > p90) & (dsrc <= dmax)), ("beyond", dsrc > dmax))}
        zl = pd.Series(L[chg]).groupby(zname[chg]).sum(); mz = sorted([z for z, v in zl.items() if v >= 0.5 and z != "background"]); fz = STRZ[h]
        rows.append(dict(seed=sd, hs=h, source=src, field_set=";".join(sorted(fset)), model_after=";".join(sorted(ma)), model_before=";".join(sorted(mb)),
                         hits=len(fset & ma), misses=len(fset - ma), false_alarms=len(ma - fset), hits_before=len(fset & mb), misses_before=len(fset - mb), false_alarms_before=len(mb - fset),
                         spearman_strength=float(rho) if rho == rho else np.nan, spearman_change=float(rho3) if rho3 == rho3 else np.nan, n_change_pairs=len(g_f),
                         changed_len_m=Lc, share_inside=share["inside"], share_fringe=share["fringe"], share_beyond=share["beyond"],
                         model_zones=";".join(mz), strain_zones=";".join(fz), zones_matched=";".join(sorted(set(mz) & set(fz))), zones_missed=";".join(sorted(set(fz) - set(mz))),
                         field_host_zones=";".join(sorted({str(STRUCT.get(o)) for o in fset if STRUCT.get(o)})),
                         **{f"rf_{o}": rf[o] for o in obs}, **{f"rm_{o}": ra[o] for o in obs}))
        for tag, b_, q_, l_, stt in (("before", bb, qb_, lb_, sb), ("after", ba, qa_, la_, sa)):
            prow.append(dict(seed=sd, hs=h, source=src, state=tag, **pathways(b_, q_, l_, br_upto[stt], src, sorted(fset))))
        print(sd, h, "hits", len(fset & ma), "miss", len(fset - ma), "fa", len(ma - fset), "rho", round(float(rho), 2) if rho == rho else None, "inside/fringe/beyond", {c: round(v, 2) if v == v else None for c, v in share.items()}, "zones", mz, "strain", fz, flush=True)
    for src in ("inj1p3", "inj2p4"):
        for stt in states:
            p_, q_, l_, r_ = solve(Zs[f"b_{stt}"], src); refrows.append(dict(seed=sd, source=src, state=stt, **pathways(Zs[f"b_{stt}"], q_, l_, br_upto[stt], src, [])))
gate = QC.gate(*qcs)
MD = pd.DataFrame(rows); MD.to_csv(os.path.join(OUT, "metrics.csv"), index=False, encoding="utf-8"); PW = pd.DataFrame(prow); PW.to_csv(os.path.join(OUT, "pathways.csv"), index=False, encoding="utf-8")
RF = pd.DataFrame(refrows); RF.to_csv(os.path.join(OUT, "pathways_ref.csv"), index=False, encoding="utf-8")
agg = MD.groupby("hs")[["hits", "misses", "false_alarms", "hits_before", "misses_before", "false_alarms_before", "spearman_strength", "spearman_change", "share_inside", "share_fringe", "share_beyond"]].median().reindex(ORDER)
json.dump(dict(kind="DESCRIPTIVE", rules="verify_seq_prereg.md", threshold=THR, metric6="not computed in v1", per_hs_median=agg.round(4).to_dict(orient="index"),
               strain_zones=STRZ, qc=dict(settings=QC.settings(), steady=gate)), open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
print(agg.round(2).to_string()); print(PW.groupby(["hs", "state"])[["channel80", "share_S1", "share_S3", "share_bg", "share_bridge", "wp_bottleneck_med"]].median().reindex(ORDER, level=0).round(3).to_string())
