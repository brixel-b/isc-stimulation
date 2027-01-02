"""verify_seq_v3 (2 Jan 2027; verify_seq_amend1.md) = verify_seq_v2 + a source not connected to the model edge on the open graph (no steady
radial solution exists) is flagged "isolated": no solve, its metrics left empty, excluded from the gate. v2 docstring follows.
verify_seq_v2 (2 Jan 2027; v16u10_prereg.md stage 1b item 2; audit_c1_v1 A2, B1) = verify_seq_v1 with: widest paths on the OPEN graph
(dfnhm.paths_graph: targets joined only through closed segments are disconnected and skipped), the calibration, step states, seismicity
steps (seis_seq_v2 output), networks and output as arguments, the states' calibration asserted, provenance recorded. Rules unchanged
(verify_seq_prereg.md). Check on C0: metrics.csv must equal verify_seq_v1's; pathways.csv may differ only where v1 took a path through
closed segments (check_verify_seq_v2.py).
usage: python3 -I -B verify_seq_v2.py --cal-file <choice.json> --states <step states> --seis <seis_seq_v2 folder> --out <new folder> [--seeds ...]
--- verify_seq_v1 docstring follows ---
verify_seq_v1 (31 Dec 2026, DESCRIPTIVE; rules verify_seq_prereg.md, committed before running): v16u9 step-by-step reconstruction tested against
the stimulation records (reached sets, strength ranking, step change, seismic reach, strain-straddled faults) and evolving preferential pathways.
usage: python3 -I -B verify_seq_v1.py -> out/verify_seq_v1/"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); import argparse
_A = argparse.ArgumentParser(); [_A.add_argument(x, required=True) for x in ("--cal-file", "--states", "--seis", "--out")]; _A.add_argument("--seeds", default=""); _a = _A.parse_args()
_rp = lambda p: p if os.path.isabs(p) else os.path.join(EX, "out", p); OUT = _rp(_a.out); assert not os.path.exists(OUT), OUT
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C, steady_refined_v3 as SR
from dfnhm import qc as QC
from scipy.stats import spearmanr
CALF = _rp(_a.cal_file); CAL = json.load(open(CALF, encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
from dfnhm.paths_graph import Forest
SQ = os.path.join(_rp(_a.states), "v16u8"); ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; THR = 0.002
MON = ["prp1p1", "prp1p2", "prp1p3", "prp2p1", "prp2p2", "prp3p1", "prp3p2", "sbh4p1"]
R4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "responses.csv"), encoding="utf-8"); P4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "periods.csv"), encoding="utf-8")
SS = pd.read_csv(os.path.join(_rp(_a.seis), "steps.csv"), encoding="utf-8"); REACH = {r.hs: (float(r.reach_p90), float(r.reach_max)) for r in SS.drop_duplicates("hs").itertuples()}
STR = pd.read_csv(os.path.join(EX, "out", "fbg_allhs_v1", "straddles.csv"), encoding="utf-8"); STRZ = {h: sorted(set(STR[STR.hs == h].fault)) for h in ORDER}
def field(h):
    cls = {r.obs: r.cls for r in R4[R4.hs == h].itertuples()}; rf, grow = {}, {}
    for o in MON:
        p = P4[(P4.hs == h) & (P4.obs == o)].sort_values("period"); x = (p.net_rise_kPa / (p.pinj_max_MPa * 1000)).fillna(0).clip(lower=0)
        rf[o] = float(x.max()) if len(x) else 0.0; q = p[p.responding | p.small]
        grow[o] = float((q.net_rise_kPa.iloc[-1] / (q.pinj_max_MPa.iloc[-1] * 1000)) - (q.net_rise_kPa.iloc[0] / (q.pinj_max_MPa.iloc[0] * 1000))) if len(q) >= 2 else np.nan
    return cls, rf, grow
rows, prow, refrows, qcs, isolated = [], [], [], [], []
SEEDS = [int(x) for x in _a.seeds.split(",")] if _a.seeds else sorted(int(f[1:-5]) for f in os.listdir(SQ) if f.startswith("r") and f.endswith(".json"))
for sd in SEEDS:
    _rc = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))["cal"]; assert (float(_rc["M14_SHIFT"]), float(_rc["H"]), int(_rc["LINE"])) == (float(CAL["M14_SHIFT"]), float(CAL["H"]), int(CAL["LINE"])), _rc
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); n = len(X); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    lo, hi = X.min(0), X.max(0); edge = np.where((np.abs(X - lo) < 1e-6).any(1) | (np.abs(X - hi) < 1e-6).any(1))[0]
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz"), allow_pickle=False); assert np.array_equal(Zs["seg_i"], si); bh = np.asarray(Zs["bh"], bool); mu = fw.m.fluid.mu; rg = fw.m.fluid.rho_g
    FN = list(fw.Z.FNAMES); fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone); isf = np.asarray(net.fr.is_fault, bool)
    zname = np.array([FN[int(zone[fid[e]])] if isf[fid[e]] and 0 <= int(zone[fid[e]]) < len(FN) else "background" for e in range(len(si))])
    L = np.linalg.norm(X[si] - X[sj], axis=1); mid = 0.5 * (X[si] + X[sj]); wells = {o: int(net.wells[o]) for o in MON if o in net.wells}
    STRUCT = getattr(fw.Z, "STRUCT", {}) or {}
    lTf = lambda b: np.log10(rg * b ** 3 / (12 * mu))
    def solve(b, src):
        Fo = Forest(si, sj, lTf(b), bh)                                              # amendment 1: source isolated from the edge -> no steady solution
        if not set(Fo.comp[edge].tolist()) & {int(Fo.comp[int(net.wells[src])])}: isolated.append(dict(seed=sd, src=src)); return None, None, None, None
        T = b ** 3 / (12 * mu); p, q, Q, live, c = SR.radial(net, T, int(net.wells[src]), edge); qcs.append(dict(seed=sd, src=src, **c))
        r = {o: (float(p[w]) / 1e4 if np.isfinite(p[w]) else 0.0) for o, w in wells.items()}; return p, q, live, r
    def pathways(b, q, live, brmask, src, targets):
        if q is None: return dict(isolated=True, channel80=np.nan, share_S1=np.nan, share_S3=np.nan, share_bg=np.nan, share_bridge=np.nan, wp_bottleneck_med=np.nan, wp_len_med=np.nan)
        fl = np.abs(q) * L; fl[~live | bh] = 0; tot = fl.sum(); o = np.sort(fl)[::-1]; nlive = int((live & ~bh).sum())
        conc = float(np.searchsorted(np.cumsum(o), 0.8 * tot) + 1) / max(nlive, 1) if tot > 0 else np.nan
        zs = {g: float(fl[np.isin(zname, m)].sum() / tot) if tot > 0 else np.nan for g, m in (("S1", ["S1.0", "S1.1", "S1.2", "S1.3"]), ("S3", ["S3.1", "S3.2"]), ("background", ["background"]))}
        brs = float(fl[brmask].sum() / tot) if tot > 0 else np.nan
        Fw = Forest(si, sj, lTf(b), bh); w = Fw.w; a0 = int(net.wells[src])   # open-graph widest paths (audit A2)
        bts, lens = [], []
        for o in targets:
            if o not in wells: continue
            pth = Fw.path(a0, wells[o])
            if pth is None: continue
            es = [e for e in pth if not bh[e]]
            if es: bts.append(float(w[es].min())); lens.append(float(L[es].sum()))
        return dict(channel80=conc, share_S1=zs["S1"], share_S3=zs["S3"], share_bg=zs["background"], share_bridge=brs,
                    wp_bottleneck_med=float(np.median(bts)) if bts else np.nan, wp_len_med=float(np.median(lens)) if lens else np.nan)
    states = ["pre"] + [f"after_{h}" for h in ORDER]; br_upto = {"pre": np.zeros(len(si), bool)}; acc = np.zeros(len(si), bool)
    for h in ORDER: acc = acc | np.asarray(Zs[f"newbr_{h}"], bool); br_upto[f"after_{h}"] = acc.copy()
    for k, h in enumerate(ORDER):
        src = fw.Z.INJ[h]; sb, sa = states[k], states[k + 1]; bb, ba = Zs[f"b_{sb}"], Zs[f"b_{sa}"]
        cls, rf, grow = field(h); fset = {o for o, c in cls.items() if c == "HYDRAULIC" and o in wells}
        pb_, qb_, lb_, rb = solve(bb, src); pa_, qa_, la_, ra = solve(ba, src)
        iso_b, iso_a = rb is None, ra is None; rb = rb or {o: np.nan for o in wells}; ra = ra or {o: np.nan for o in wells}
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
        rows[-1].update(isolated_before=iso_b, isolated_after=iso_a)
        if iso_b: rows[-1].update(hits_before=np.nan, misses_before=np.nan, false_alarms_before=np.nan, spearman_change=np.nan, model_before="")
        if iso_a: rows[-1].update(hits=np.nan, misses=np.nan, false_alarms=np.nan, spearman_strength=np.nan, spearman_change=np.nan, model_after="")
        for tag, b_, q_, l_, stt in (("before", bb, qb_, lb_, sb), ("after", ba, qa_, la_, sa)):
            prow.append(dict(seed=sd, hs=h, source=src, state=tag, **pathways(b_, q_, l_, br_upto[stt], src, sorted(fset))))
        print(sd, h, "hits", len(fset & ma), "miss", len(fset - ma), "fa", len(ma - fset), "rho", round(float(rho), 2) if rho == rho else None, "inside/fringe/beyond", {c: round(v, 2) if v == v else None for c, v in share.items()}, "zones", mz, "strain", fz, flush=True)
    for src in ("inj1p3", "inj2p4"):
        for stt in states:
            p_, q_, l_, r_ = solve(Zs[f"b_{stt}"], src); refrows.append(dict(seed=sd, source=src, state=stt, **pathways(Zs[f"b_{stt}"], q_, l_, br_upto[stt], src, [])))
gate = QC.gate(*qcs)
os.makedirs(OUT); MD = pd.DataFrame(rows); MD.to_csv(os.path.join(OUT, "metrics.csv"), index=False, encoding="utf-8"); PW = pd.DataFrame(prow); PW.to_csv(os.path.join(OUT, "pathways.csv"), index=False, encoding="utf-8")
RF = pd.DataFrame(refrows); RF.to_csv(os.path.join(OUT, "pathways_ref.csv"), index=False, encoding="utf-8")
agg = MD.groupby("hs")[["hits", "misses", "false_alarms", "hits_before", "misses_before", "false_alarms_before", "spearman_strength", "spearman_change", "share_inside", "share_fringe", "share_beyond"]].median().reindex(ORDER)
json.dump(dict(kind="DESCRIPTIVE", rules="verify_seq_prereg.md", threshold=THR, metric6="not computed in v1", per_hs_median=agg.round(4).to_dict(orient="index"),
               strain_zones=STRZ, qc=dict(settings=QC.settings(), steady=gate, isolated_sources=isolated, amendments=["verify_seq_amend1.md"]), networks=SEEDS,
               provenance=__import__("rebuild_io_v2").provenance([CALF, os.path.join(_rp(_a.seis), "steps.csv")] + [os.path.join(SQ, f"seg_{sd}.npz") for sd in SEEDS],
                                                              dict(M14_SHIFT=float(CAL["M14_SHIFT"]), H=float(CAL["H"]), LINE=int(CAL["LINE"])), cal_file=CALF, states=SQ, networks=SEEDS)), open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
print(agg.round(2).to_string()); print(PW.groupby(["hs", "state"])[["channel80", "share_S1", "share_S3", "share_bg", "share_bridge", "wp_bottleneck_med"]].median().reindex(ORDER, level=0).round(3).to_string())
