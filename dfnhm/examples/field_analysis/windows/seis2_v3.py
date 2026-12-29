"""seis2_v3 = seis2_v2, ALLEV rerun (29 Dec 2026, DESCRIPTIVE): identical to its parent except that the events are ALL catalogue events projected into the model plane (allev.all_events) instead of the near-section subset Z.EV, and the output folder is out/seis3_allev. seis2_v2 (29 Dec 2026, seis3_prereg.md part 1a): seis2_v1 on scen_gk9_v28 (K9o2 bridges); only state folder/names, set-up env and output folder changed.
Seismicity follow-ups A (bridges vs events) and B (seismic vs aseismic gain), seis2_prereg.md (26 Dec 2026).
usage (from dfnhm/examples/field_analysis/windows): python3 seis2_v1.py -> out/seis2_v1/summary.json, a_rows.json, b_table.csv"""
import os, sys, json, numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTD = os.path.join(EX, "out", "seis3_allev", "part1_seis2"); SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; NDRAW = 2000
def job(seed):
    os.environ["P2N_BC"] = "noflow"; os.environ["OVR_SITESEC"] = "sitesec_v16"; os.environ["IV_T0"] = "refit_v2"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    from scipy.spatial import cKDTree
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160); M = C.Model(I, seed); net = M.fw.m.net; m = M.fw.m; Z = M.fw.Z
    z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{seed}.npz")); assert np.array_equal(net.seg_i, z["seg_i"]); bh = z["bh"].astype(bool)
    X = np.asarray(net.nodes); mid = 0.5 * (X[net.seg_i] + X[net.seg_j]); TL = np.log10(m.fluid.rho_g * z["b_pre"] ** 3 / (12 * m.fluid.mu))
    EV = __import__("allev").all_events(Z); dev = cKDTree(EV).query(mid)[0]
    INJ = np.array([Z.XY[Z.INJ[h]] for h in Z.ORDER]); dinj = cKDTree(INJ).query(mid)[0]
    br = (np.abs(z["b_K9o2"] - z["b_pre"]) > 1e-12) & ~bh; pool = (TL <= -14.5) & ~bh & ~br; nb = int(br.sum())
    res = dict(seed=seed, n_bridge=nb, n_pool=int(pool.sum()), frac_bridge_sealed_pre=float(np.mean(TL[br] <= -14.5)) if nb else None)
    if nb >= 5:
        rng = np.random.default_rng(3000 + seed); bins = np.floor(dinj).astype(int); obs = float(np.median(dev[br])); nulls = []; fr = []
        need = pd.Series(bins[br]).value_counts(); cand = {b: np.flatnonzero(pool & (bins == b)) for b in need.index}
        ok = all(len(cand[b]) > 0 for b in need.index)
        if ok:
            for _ in range(NDRAW):
                pick = np.concatenate([rng.choice(cand[b], int(k), replace=len(cand[b]) < k) for b, k in need.items()]); nulls.append(np.median(dev[pick])); fr.append(np.mean(dev[pick] <= 1.0))
            nulls = np.array(nulls)
            res.update(median_d_bridge=obs, null_median_of_medians=float(np.median(nulls)), p=float(np.mean(nulls <= obs)), frac1_bridge=float(np.mean(dev[br] <= 1.0)), frac1_null=float(np.mean(fr)),
                       median_dinj_bridge=float(np.median(dinj[br])))
        else: res["note"] = "no null candidates in some distance bin"
    return res
def partB():
    D = os.path.join(ROOT, "isc_in", "src", "data"); H = pd.read_csv(os.path.join(D, "hs_injection.csv")); cat = pd.read_csv(os.path.join(D, "seismic_catalogue_viewer.csv")).dropna(subset=["MA"])
    P = pd.read_csv(os.path.join(D, "hs_seismic_vs_permeability.csv")).set_index("hs"); RF = pd.read_csv(os.path.join(EX, "out", "pr", "intervals.csv"), index_col=0); G = 20e9; rows = []
    for _, h in H.iterrows():
        c = cat[cat.hs == h.hs]; V = h.V_injected_L / 1000.0; M0 = np.sum(10 ** (1.5 * c.MA + 9.1)); Mc = P.loc[h.hs, "Mc"]; M0c = np.sum(10 ** (1.5 * c.MA[c.MA >= Mc] + 9.1))
        rows.append(dict(hs=h.hs, zone=h.shear_zone, interval=h.interval, V_m3=V, n_events=len(c), sumM0=M0, log_eta=float(np.log10(M0 / (G * V))), log_eta_Mc=float(np.log10(M0c / (G * V))) if M0c > 0 else None,
                         gain=float(RF.loc[h.interval, "dlogT_refit"])))
    B = pd.DataFrame(rows); r, p = spearmanr(B.log_eta, B.gain); rc, pc = spearmanr(B.log_eta_Mc, B.gain)
    fam = B.zone.str[:2]; out = dict(rho=float(r), p=float(p), rho_Mc=float(rc), p_Mc=float(pc), verdict="INVERSE (gain mostly aseismic)" if r <= -0.6 else ("POSITIVE" if r >= 0.6 else "NO CLEAR RELATION"),
                                     S1=dict(median_log_eta=float(B.log_eta[fam == "S1"].median()), median_gain=float(B.gain[fam == "S1"].median())), S3=dict(median_log_eta=float(B.log_eta[fam == "S3"].median()), median_gain=float(B.gain[fam == "S3"].median())))
    return B, out
if __name__ == "__main__":
    assert not os.path.exists(OUTD); os.makedirs(OUTD)
    with Pool(2) as p: A = p.map(job, SEEDS)
    inc = [a for a in A if "p" in a]; n = len(inc); need = int(np.ceil(0.78 * n)) if n < 9 else 7
    vA = "BRIDGES INSIDE THE EVENT CLOUD" if sum(a["p"] < 0.05 for a in inc) >= need else ("BRIDGES AWAY FROM EVENTS" if sum(a["p"] > 0.95 for a in inc) >= need else "NO DIFFERENCE")
    B, oB = partB(); json.dump(A, open(os.path.join(OUTD, "a_rows.json"), "x"), default=float); B.to_csv(os.path.join(OUTD, "b_table.csv"), index=False)
    S = dict(A=dict(verdict=vA, n_included=n, n_p_lt_005=sum(a["p"] < 0.05 for a in inc), n_p_gt_095=sum(a["p"] > 0.95 for a in inc)), B=oB)
    json.dump(S, open(os.path.join(OUTD, "summary.json"), "x"), indent=1, default=float)
    print(json.dumps(S, default=float, indent=0)); print([(a["seed"], a["n_bridge"], round(a.get("median_d_bridge", np.nan), 2), round(a.get("null_median_of_medians", np.nan), 2), a.get("p"), round(a.get("frac1_bridge", np.nan), 2), round(a.get("frac1_null", np.nan), 2)) for a in A]); print(B.round(3).to_string())
