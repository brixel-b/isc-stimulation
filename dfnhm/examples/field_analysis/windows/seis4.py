"""seis4 (29 Dec 2026): pre-registered in seis4_prereg.md (commit b526a1a3, clarification 1 46988231). S-T seismicity vs pressure arrival at
monitoring intervals; S-D events downstream of bridges along post-stimulation widest paths (model); S-M stepwise vs sqrt(t) migration.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B seis4.py -> out/seis4/"""
import os, sys, json, numpy as np, pandas as pd, networkx as nx
from scipy.stats import binomtest
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OD = os.path.join(EX, "out", "seis4"); os.makedirs(OD, exist_ok=True); FS = os.path.join(OD, "summary.json"); assert not os.path.exists(FS)
rng = np.random.default_rng(20261229); S = {}
CAT = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "seismic_catalogue_viewer.csv")); CAT["t"] = pd.to_datetime(CAT.time_utc)
HP = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "hs_injection_points.csv")).set_index("hs")
MID = pd.read_csv(os.path.join(ROOT, "data", "interval_midpoints.csv"), index_col=0)
T0 = {}
for hs in HP.index:
    f = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "hs_series", f"{hs}_injection.csv")); T0[hs] = pd.to_datetime(f.time_utc[f.flow_Lmin > 1].iloc[0])
CAT["tm"] = [(t - T0[h]).total_seconds() / 60 for t, h in zip(CAT.t, CAT.hs)]
# ---------------- S-T
X = pd.read_csv(os.path.join(ROOT, "data", "xhole_during_stim.csv")); X = X[(X.kind == "PRP") & X.resp].copy()
for R in (2.0, 3.0, 5.0):
    tev = []
    for _, r in X.iterrows():
        e = CAT[CAT.hs == r.hs]; d = np.linalg.norm(e[["x", "y", "z"]].values - MID.loc[r.interval].values, axis=1); e = e[(d <= R) & (e.tm > 0)]
        tev.append(float(e.tm.min()) if len(e) else np.nan)
    X[f"tev_R{R:g}"] = tev
    D = X.dropna(subset=[f"tev_R{R:g}", "t_arr_min"]); k = int((D[f"tev_R{R:g}"] > D.t_arr_min).sum()); n = len(D)
    if n < 10: v = "UNDERPOWERED"; p_after = p_before = None
    else:
        p_after = binomtest(k, n, 0.5, alternative="greater").pvalue; p_before = binomtest(k, n, 0.5, alternative="less").pvalue
        v = "SUPPORTED" if k / n >= 2 / 3 and p_after < 0.05 else ("REVERSED" if k / n <= 1 / 3 and p_before < 0.05 else "NOT SUPPORTED")
    S[f"ST_R{R:g}"] = dict(n_units=int(len(X)), n_determinable=n, n_after=k, share_after=k / n if n else None, p_after=p_after, p_before=p_before, verdict=v,
                         median_lag_min=float((D[f"tev_R{R:g}"] - D.t_arr_min).median()) if n else None)
X.to_csv(os.path.join(OD, "st_units.csv"), index=False, encoding="utf-8")
# ---------------- S-M
rows = []
for hs, e in CAT[CAT.tm > 0].sort_values("tm").groupby("hs"):
    r = np.linalg.norm(e[["x", "y", "z"]].values - HP.loc[hs, ["x", "y", "z"]].values.astype(float), axis=1); t = e.tm.values

    def J(rr):
        F = np.maximum.accumulate(rr); inc = np.diff(F[4:]); return float(inc.max() / F[-1]) if len(inc) and F[-1] > 0 else 0.0
    a = float(np.percentile(r / np.sqrt(t), 95)); jo = J(r); nul = np.array([J(a * np.sqrt(t) * rng.random(len(t)) ** (1 / 3)) for _ in range(2000)])
    F = np.maximum.accumulate(r); up = np.r_[True, np.diff(F) > 0] & (t > 0)
    b = float(1 / np.polyfit(np.log10(t[up]), np.log10(F[up]), 1)[0]) if up.sum() > 3 else np.nan
    p = float((1 + np.sum(nul >= jo)) / 2001); rows.append(dict(hs=hs, n=int(len(e)), J=jo, null_median=float(np.median(nul)), p=p, stepwise=bool(p < 0.05), b_front=b))
SM = pd.DataFrame(rows); SM.to_csv(os.path.join(OD, "sm_hs.csv"), index=False, encoding="utf-8")
S["SM"] = dict(n_stepwise=int(SM.stepwise.sum()), verdict="SUPPORTED" if SM.stepwise.sum() >= 4 else "NOT SUPPORTED", per_hs=SM.round(4).to_dict("records"))
# ---------------- S-D
import p2n_core as C
GG = json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0 = np.array(GG["c0"]); VT = np.array(GG["Vt"])
P3 = CAT[["x", "y", "z"]].values - c0; U = P3 @ VT[:2].T; CAT["u"], CAT["v"], CAT["off"] = U[:, 1], -U[:, 0], P3 @ VT[2]
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; units = []
for sd in SEEDS:
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); X2 = np.asarray(net.nodes)
    sh = np.array([np.asarray(fw.Z.XY[k]) - np.asarray(GG["intervals"][k]) for k in GG["intervals"] if k in fw.Z.XY])[0]
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); bh = np.asarray(fw.S["bh"], bool)
    R_ = json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    T = fw.m.fluid.rho_g * Z["b_GK9o2m"] ** 3 / (12 * fw.m.fluid.mu); br = ((np.log10(Z["b_K9o2"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
    G = nx.Graph()
    for e in np.flatnonzero(T >= 1e-14):
        a, b = int(si[e]), int(sj[e])
        if a != b and (not G.has_edge(a, b) or T[e] > G[a][b]["T"]): G.add_edge(a, b, T=float(T[e]), seg=int(e))
    Tm = nx.maximum_spanning_tree(G, weight="T")
    for hs, kv in R_["k9"].items():
        if not kv.get("target"): continue
        s, t = int(net.wells[fw.Z.INJ[hs]]), int(net.wells[kv["target"]]); p = nx.shortest_path(Tm, s, t)
        es = [Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]; P = X2[p]; seglen = np.linalg.norm(np.diff(P, axis=0), axis=1); cum = np.r_[0, np.cumsum(seglen)]; Ltot = cum[-1]
        isb = br[np.array(es)]
        if not isb.any() or Ltot <= 0: continue
        sb0, sb1 = cum[np.flatnonzero(isb)[0]], cum[np.flatnonzero(isb)[-1] + 1]
        e = CAT[(CAT.hs == hs) & (CAT.off.abs() <= 5)]; Q = e[["u", "v"]].values + sh
        # project each event onto the polyline
        A, B = P[:-1], P[1:]; AB = B - A; L2 = np.maximum((AB ** 2).sum(1), 1e-12)
        w = np.clip(((Q[:, None, :] - A[None]) * AB[None]).sum(2) / L2[None], 0, 1); proj = A[None] + w[..., None] * AB[None]
        d = np.linalg.norm(Q[:, None, :] - proj, axis=2); j = d.argmin(1); dmin = d[np.arange(len(Q)), j]; sev = cum[j] + w[np.arange(len(Q)), j] * seglen[j]
        sev = sev[dmin <= 2.0]
        rec = dict(seed=sd, hs=hs, source=fw.Z.INJ[hs], target=kv["target"], n_ev=int(len(sev)), L=float(Ltot), span=float(sb1 - sb0), s_b0=float(sb0), s_b1=float(sb1))
        if len(sev) >= 5:
            def stat(a0, a1):
                up, dn = max(a0, 1e-3), max(Ltot - a1, 1e-3); return np.log((np.sum(sev > a1) + 0.5) / dn) - np.log((np.sum(sev < a0) + 0.5) / up)
            o = stat(sb0, sb1); span = sb1 - sb0; nul = np.array([stat(x, x + span) for x in np.linspace(0, max(Ltot - span, 0), 200)])
            rec.update(stat=float(o), pct=float(np.mean(nul < o) + 0.5 * np.mean(nul == o)), n_up=int(np.sum(sev < sb0)), n_down=int(np.sum(sev > sb1)), n_in=int(np.sum((sev >= sb0) & (sev <= sb1))))
        units.append(rec)
    print(sd, "done", flush=True)
SD = pd.DataFrame(units); SD.to_csv(os.path.join(OD, "sd_units.csv"), index=False, encoding="utf-8"); dd = SD.dropna(subset=["pct"]) if "pct" in SD else SD.iloc[:0]
if len(dd):
    bs = []
    for _ in range(2000):
        ss = rng.choice(SEEDS, len(SEEDS), replace=True); bs.append(pd.concat([dd[dd.seed == x] for x in ss]).pct.mean())
    lo, hi = float(np.nanpercentile(bs, 2.5)), float(np.nanpercentile(bs, 97.5))
    S["SD"] = dict(n_units=int(len(SD)), n_determinable=int(len(dd)), mean_pct=float(dd.pct.mean()), ci95=[lo, hi],
                   verdict="SUPPORTED" if lo > 0.5 else ("OPPOSITE" if hi < 0.5 else "NOT SUPPORTED"), by_hs=dd.groupby("hs").pct.mean().round(3).to_dict(),
                   events_up_in_down=[int(dd.n_up.sum()), int(dd.n_in.sum()), int(dd.n_down.sum())])
else: S["SD"] = dict(n_units=int(len(SD)), n_determinable=0, verdict="NOT DETERMINABLE")
json.dump(S, open(FS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
