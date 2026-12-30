"""seis_seq_v16u9_v1 (30 Dec 2026, DESCRIPTIVE; plan "Flow paths, critical paths, seismicity and step-by-step states on the v16u9
reference", approved 13:10): the step-by-step reconstruction (out/scen_gk9_v29_seq) against the seismicity of each stimulation.
Events: data/seismic_catalogue_viewer.csv, projected onto the model section with the site model's own projection (Z._pr + SHIFT);
maps use the events within 5 m of the plane, distances use all events of the stimulation (as bridge_reach_v2). Seismic moment from MA,
M0 = 10^(1.5 MA + 9.1) N m (Hanks & Kanamori 1979; MA assumed to be a moment magnitude). Per network and step (field order):
 - events and cumulative moment of that stimulation; event-cloud reach from the stimulated interval (p50, p90, max);
 - bridges added at that step (npz newbr_<HS>): length, distance of each bridged segment from the interval and from the nearest event of
   that stimulation; class inside (<= p90 reach), fringe (p90 < d <= max), beyond (> max);
 - local opening added at that step: segments whose log aperture rose by > 0.1 against the previous state (bridges excluded);
 - model response after the step: median log10(t_on,pre / t_on,step) over pairs responding in the field before and after and in the
   model in both (s1-like), number of model-responding pairs, interval gains.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B seis_seq_v16u9_v1.py -> out/seis_seq_v16u9_v1/steps.csv, bridges.csv, summary.json"""
import os, sys, json, hashlib, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
ENV = dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")); os.environ.update(ENV)
OUT = os.path.join(EX, "out", "seis_seq_v16u9_v1"); os.makedirs(OUT, exist_ok=True); F_S, F_B, F_J = (os.path.join(OUT, f) for f in ("steps.csv", "bridges.csv", "summary.json"))
for f in (F_S, F_B, F_J): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SEEDS = [27, 218, 199]; OOP = 5.0; SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8")
cat = pd.read_csv(os.path.join(ROOT, "data", "seismic_catalogue_viewer.csv"), encoding="utf-8"); cat["M0"] = 10 ** (1.5 * cat.MA + 9.1)
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv"), encoding="utf-8"); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
srows, brows = [], []
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; X = np.asarray(net.nodes); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert fw.Z.__name__ == "sitesec_v17"
    Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], si); R = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))
    bh = np.asarray(Zs["bh"], bool); mid = 0.5 * (X[si] + X[sj]); L = np.asarray(net.seg_len); G = fw.Z.G; c0, Vt = np.array(G["c0"]), np.array(G["Vt"])
    P = cat[["x", "y", "z"]].values.astype(float); xy_all = fw.Z._pr(P) + fw.Z.SHIFT; oop = np.abs((P - c0) @ Vt[2])
    order = R["seq"]["order"]; prev = Zs["b_pre"]; pre = R["states"]["pre"]
    for k, h in enumerate(order):
        nm = f"after_{h}"; b = Zs[f"b_{nm}"]; newbr = np.asarray(Zs[f"newbr_{h}"], bool) & ~bh
        opened = ((np.log10(b) - np.log10(prev)) > 0.1) & ~newbr & ~bh; prev = b
        src = fw.Z.INJ[h]; s0 = X[int(net.wells[src])]; m = (cat.hs == h).values; e = xy_all[m]
        de = np.hypot(*(e - s0).T) if m.any() else np.array([]); p50, p90, dmax = (np.percentile(de, 50), np.percentile(de, 90), de.max()) if len(de) else (np.nan,) * 3
        st = R["states"][nm]; on = []
        for p in FO:
            a_, b_ = pre.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
            if a_ and b_ and np.isfinite(a_) and np.isfinite(b_) and a_ > 0 and b_ > 0 and not (a_ <= 20 and b_ <= 20): on.append(np.log10(max(a_, 20) / max(b_, 20)))
        info = R["seq"]["steps"][nm]
        srows.append(dict(seed=sd, step=k + 1, hs=h, source=src, n_events=int(m.sum()), n_events_slab=int((m & (oop <= OOP)).sum()), M0_sum=float(cat.M0[m].sum()),
                          reach_p50=float(p50), reach_p90=float(p90), reach_max=float(dmax), new_bridge_len=float(L[newbr].sum()), opened_len=float(L[opened].sum()),
                          s1_like=float(np.median(on)) if on else np.nan, n_on=len(on), n_model_resp=int(sum(1 for v in st.values() if v.get("resp"))),
                          gain_own=float(info["gains"].get(h, np.nan)), amp=float(info["amp"])))
        for e_ in np.flatnonzero(newbr):
            dsrc = float(np.hypot(*(mid[e_] - s0))); dev = float(np.min(np.hypot(*(e - mid[e_]).T))) if len(e) else np.nan
            cls = "inside" if dsrc <= p90 else ("fringe" if dsrc <= dmax else "beyond")
            brows.append(dict(seed=sd, step=k + 1, hs=h, seg=int(e_), length=float(L[e_]), d_source=dsrc, d_nearest_event=dev, cls=cls))
    print(sd, "done", flush=True)
S_ = pd.DataFrame(srows); B_ = pd.DataFrame(brows); S_.to_csv(F_S, index=False, encoding="utf-8"); B_.to_csv(F_B, index=False, encoding="utf-8")
cls_len = {c: float(B_.length[B_.cls == c].sum()) for c in ("inside", "fringe", "beyond")} if len(B_) else {}
S = dict(kind="DESCRIPTIVE", networks=SEEDS, bridge_length_by_class=cls_len, bridge_length_share={c: v / sum(cls_len.values()) for c, v in cls_len.items()} if cls_len else {},
         by_hs={h: dict(n_events=int((cat.hs == h).sum()), M0_sum=float(cat.M0[cat.hs == h].sum()), new_bridge_len_median=float(g.new_bridge_len.median()),
                        opened_len_median=float(g.opened_len.median()), s1_like_median=float(g.s1_like.median())) for h, g in S_.groupby("hs")},
         qc=dict(settings=qc.settings(), env=ENV, oop_m=OOP, moment="M0 = 10^(1.5 MA + 9.1) N m",
                 inputs={p: hashlib.sha256(open(os.path.join(ROOT if p.startswith("data/") else EX, p), "rb").read()).hexdigest() for p in ["data/seismic_catalogue_viewer.csv", "out/onset/pairs.csv"] + [f"out/scen_gk9_v29_seq/v16u8/r{sd}.json" for sd in SEEDS]}))
json.dump(S, open(F_J, "x", encoding="utf-8"), indent=1, default=float); print(S_.round(3).to_string()); print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1, default=float))
