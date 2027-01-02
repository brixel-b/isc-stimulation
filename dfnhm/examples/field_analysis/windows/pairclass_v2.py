"""pairclass_v2 (2 Jan 2027) = pairclass_v1 + amendment 1 (pairclass_amend1.md): connectivity checked on the open graph before each steady
solve; disconnected pairs get no conductance change and are flagged. v1 docstring follows.
pairclass_v1 (2 Jan 2027; pairclass_prereg.md, tag pairclass-prereg-20270102 at e242d643): field and model cross-hole changes by pair class.
A = pair contains a stimulated interval (inj1p1-5, inj2p1); B = not A, contains inj2p2 (next to inj2p1); C = neither.
Field: Theis boundary-free windows (primary; out/windows/pairs.csv, theis ok in both epochs), onsets (out/onset/pairs.csv, finite dlog_ton),
curve shifting (out/cs/pairs_main.csv usable; DESCRIPTIVE, values seen before registration).
Model: v16u10 final states G2, K9o2, GK9o2m (out/robust_cal_v1/s+3.5_H20_L1), 9 networks; change from pre of fitted logT, logS and onset
(robust_cal_summary_v1.readings definitions); steady two-point conductance change for class-C pairs (gated as check_hs2_ceff_v1).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B pairclass_v1.py -> out/pairclass_v1/{field.csv, model.csv, summary.json}"""
import os, sys, json
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT), str(EX / "field_analysis")]
D = EX / "out" / "pairclass_v1"; assert not D.exists(), D   # written only at the end, so a crash leaves nothing
STIM = {"inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"}; NEXT = {"inj2p2"}
SEED, NB = 20270102, 10000; SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; STATES = ["G2", "K9o2", "GK9o2m"]


def cls(a, b):
    return "A" if (a in STIM or b in STIM) else ("B" if (a in NEXT or b in NEXT) else "C")


def boot(df, col):
    """median over pairs; 95 % interval by resampling sources (all their pairs) with replacement"""
    x = df[col].values.astype(float); src = df.source.values; us = np.unique(src)
    if len(df) < 4 or len(us) < 2: return dict(n=int(len(df)), n_sources=int(len(us)), median=float(np.median(x)) if len(x) else None, lo=None, hi=None, counts_only=True)
    rng = np.random.default_rng(SEED); groups = {s: x[src == s] for s in us}; meds = np.empty(NB)
    for i in range(NB): meds[i] = np.median(np.concatenate([groups[s] for s in rng.choice(us, len(us), replace=True)]))
    return dict(n=int(len(df)), n_sources=int(len(us)), median=float(np.median(x)), lo=float(np.percentile(meds, 2.5)), hi=float(np.percentile(meds, 97.5)), counts_only=False)


def read_rule(c, a, up_frac):
    if c["counts_only"]: return "UNDETERMINED (too few pairs or sources)"
    if c["median"] > 0 and c["lo"] > 0 and up_frac >= 0.75: return "INTER-WELL EVIDENCE"
    if (c["median"] <= 0 or c["lo"] <= 0) and a is not None and not a["counts_only"] and a["lo"] > 0: return "NEAR-WELL ONLY"
    return "UNDETERMINED"


# ---------- field ----------
W = pd.read_csv(EX / "out" / "windows" / "pairs.csv"); W = W[W.theis_pre_ok & W.theis_post_ok].copy()
W["dT"], W["dS"], W["dD"] = W.logT_post - W.logT_pre, W.logS_post - W.logS_pre, W.logD_post - W.logD_pre
O = pd.read_csv(EX / "out" / "onset" / "pairs.csv"); O = O[np.isfinite(O.dlog_ton)].copy()
CS = pd.read_csv(ROOT / "out" / "cs" / "pairs_main.csv"); CS = CS[CS.usable == True].copy()
assert len(W) == 25 and len(O) == 54 and len(CS) == 19, (len(W), len(O), len(CS))
for T in (W, O, CS): T["cls"] = [cls(a, b) for a, b in zip(T.source, T.obs)]
F = pd.concat([W.assign(data="theis_windows")[["data", "source", "obs", "cls", "dT", "dS", "dD"]],
               O.assign(data="onset").rename(columns={"dlog_ton": "dDapp"})[["data", "source", "obs", "cls", "dDapp"]],
               CS.assign(data="curve_shift_descriptive").rename(columns={"dlogT": "dT", "dlogS": "dS", "dlogD": "dD"})[["data", "source", "obs", "cls", "dT", "dS", "dD"]]])
field = {}
for data, cols in (("theis_windows", ["dT", "dS", "dD"]), ("onset", ["dDapp"]), ("curve_shift_descriptive", ["dT", "dS", "dD"])):
    X = F[F.data == data]; field[data] = {}
    for c in ("A", "B", "C"):
        Y = X[X.cls == c]; field[data][c] = {q: dict(boot(Y, q), frac_up=(float((Y[q] > 0).mean()) if q != "dS" else float((Y[q] < 0).mean())) if len(Y) else None) for q in cols}
    for q in (["dT", "dD"] if data != "onset" else ["dDapp"]):
        field[data][f"reading_{q}"] = read_rule(field[data]["C"][q], field[data]["A"][q], field[data]["C"][q]["frac_up"] or 0.0)

# ---------- model ----------
os.environ.update(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=str(EX / "out" / "link_inj2p4_v1.json"))
import p2n_core as C
from dfnhm import steady
from dfnhm.qc import TOL_STEADY
from dfnhm.paths_graph import Forest
RB = EX / "out" / "robust_cal_v1" / "s+3.5_H20_L1" / "v16u8"; CAL = json.loads((EX / "out" / "p2n_pp_v16u9_s2" / "2a_choice.json").read_text(encoding="utf-8"))
OP = pd.read_csv(EX / "out" / "onset" / "pairs.csv"); OP = OP[np.isfinite(OP.dlog_ton)]; FO = {f"{a}>{b}" for a, b in zip(OP.source, OP.obs)}
I = C.setup_env("v16u8", CAL, 160); rows, worst = [], 0.0
for sd in SEEDS:
    r = json.loads((RB / f"r{sd}.json").read_text(encoding="utf-8")); assert float(r["cal"]["M14_SHIFT"]) == 3.5
    z = np.load(RB / f"seg_{sd}.npz", allow_pickle=False); p0 = r["states"]["pre"]
    M = C.Model(I, sd); net = M.fw.m.net; assert np.array_equal(np.asarray(net.seg_i), z["seg_i"])
    rg, mu = float(z["rho_g"]), float(z["mu"]); Tof = lambda b: rg * np.asarray(b, float) ** 3 / (12 * mu)
    nodes = {p: tuple(int(v) for v in nv) for p, nv in zip(z["pairs"].tolist(), z["pair_nodes"])}

    def ceff(T, u, v):
        global worst
        p, o = steady.solve(net, T, [u, v], [1.0, 0.0], t_connect=1e-14)
        q = steady.steady_qc(net, T, p, [u, v], o, dir_vals=[1.0, 0.0], t_connect=1e-14); A_, B_ = abs(float(o[u])), abs(float(o[v]))
        live = np.isfinite(p); exc = float(max(0.0, np.max(-p[live]), np.max(p[live] - 1.0))); bal = abs(A_ - B_) / max(0.5 * (A_ + B_), 1e-300)
        assert q["rel_residual"] <= TOL_STEADY and bal <= 1e-3 and exc <= 1e-8, (sd, u, v, q["rel_residual"], bal, exc); worst = max(worst, bal)
        return 0.5 * (A_ + B_)
    T0 = Tof(z["b_pre"]); cpre = {}; bh = z["bh"].astype(bool); F0 = Forest(z["seg_i"], z["seg_j"], np.log10(T0), bh)
    for k in STATES:
        st = r["states"][k]; Tk = Tof(z[f"b_{k}"]); Fk = Forest(z["seg_i"], z["seg_j"], np.log10(Tk), bh)
        for p in sorted(set(p0) | set(st)):
            a, b = p.split(">"); c = cls(a, b); row = dict(seed=sd, state=k, pair=p, source=a, obs=b, cls=c, dT=np.nan, dS=np.nan, dDapp=np.nan, dlogCeff=np.nan, disconnected_pre=None, disconnected_state=None)
            if "logT" in p0.get(p, {}) and "logT" in st.get(p, {}): row["dT"], row["dS"] = st[p]["logT"] - p0[p]["logT"], st[p]["logS"] - p0[p]["logS"]
            if p in FO:
                x, y = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
                if x and y and np.isfinite(x) and np.isfinite(y) and x > 0 and y > 0 and not (x <= 20 and y <= 20): row["dDapp"] = float(np.log10(max(x, 20) / max(y, 20)))
            if c == "C" and np.isfinite(row["dT"]):
                key = f"{a}|{b}" if f"{a}|{b}" in nodes else f"{b}|{a}"; u, v = nodes[key]
                row["disconnected_pre"], row["disconnected_state"] = (not F0.connected(u, v)), (not Fk.connected(u, v))   # amendment 1
                if not (row["disconnected_pre"] or row["disconnected_state"]):
                    if p not in cpre: cpre[p] = ceff(T0, u, v)
                    row["dlogCeff"] = float(np.log10(ceff(Tk, u, v) / cpre[p]))
            if np.isfinite(row["dT"]) or np.isfinite(row["dDapp"]): rows.append(row)
Mdf = pd.DataFrame(rows)
model = {}
for k in STATES:
    model[k] = {}
    for c in ("A", "B", "C"):
        Y = Mdf[(Mdf.state == k) & (Mdf.cls == c)]
        per = Y.groupby("seed")[["dT", "dS", "dDapp", "dlogCeff"]].median()
        model[k][c] = dict(n_pairs_per_network=float(Y.groupby("seed").dT.count().median()) if len(Y) else 0,
                           **{q: (float(per[q].median()) if per[q].notna().any() else None) for q in ("dT", "dS", "dDapp", "dlogCeff")},
                           n_networks_dT_gt_0p02=int((per.dT > 0.02).sum()), n_networks_Ceff_gt_0p02=int((per.dlogCeff > 0.02).sum()),
                           n_disconnected_pre=int((Y.disconnected_pre == True).sum()), n_disconnected_state=int((Y.disconnected_state == True).sum()),
                           n_connection_created=int(((Y.disconnected_pre == True) & (Y.disconnected_state == False)).sum()))
    mc = model[k]["C"]
    model[k]["reading_C"] = ("fitted T gain WITHOUT conductance gain (estimator effect)" if (mc["dT"] or 0) > 0.02 and (mc["dlogCeff"] or 0) <= 0.02 else
                             "fitted T gain WITH conductance gain" if (mc["dT"] or 0) > 0.02 else "no fitted T gain > 0.02")
out = dict(prereg="pairclass_prereg.md", amendments=["pairclass_amend1.md"], field=field, model=model, steady_worst_two_end_balance=worst,
           class_counts=dict(field={d: F[F.data == d].cls.value_counts().to_dict() for d in F.data.unique()}))
D.mkdir(); F.to_csv(D / "field.csv", index=False); Mdf.to_csv(D / "model.csv", index=False)
(D / "summary.json").open("x", encoding="utf-8").write(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
