"""verify_transient_v2 (2 Jan 2027; verify_transient_amend1.md) = verify_transient_v1 with calibration, step states, networks and output as
arguments, the states' calibration asserted, outputs written only at the end, provenance recorded. Rules unchanged. At C0 with networks
27,199,218,247 it must reproduce out/verify_transient_v1 (check_verify_transient_v2.py). v1 docstring follows.
verify_transient_v1 (31 Dec 2026, DESCRIPTIVE; rules verify_transient_prereg.md, committed before running): transient model responses of the 8
monitoring intervals to each stimulation's measured rate history (superposition of the 1 mL/min unit response) in the v16u9 states before/after the
step, net rise per injection period as the field rule, and Spearman against the field net rises. usage: HS_RAW=<.cache> python3 -I -B verify_transient_v1.py"""
import os, sys, glob, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); import argparse
_A = argparse.ArgumentParser(); [_A.add_argument(x, required=True) for x in ("--cal-file", "--states", "--out", "--seeds")]; _a = _A.parse_args()
_rp = lambda p: p if os.path.isabs(p) else os.path.join(EX, "out", p); OUT = _rp(_a.out); assert not os.path.exists(OUT), OUT
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.qc import transient_qc, settings, gate
from scipy.stats import spearmanr
CALF = _rp(_a.cal_file); CAL = json.load(open(CALF, encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(_rp(_a.states), "v16u8"); SEEDS = [int(v) for v in _a.seeds.split(",")]; ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; RAW = os.environ["HS_RAW"]
MON = ["prp1p1", "prp1p2", "prp1p3", "prp2p1", "prp2p2", "prp3p1", "prp3p2", "sbh4p1"]
P4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "periods.csv"), encoding="utf-8")
RATE = {}
for h in ORDER:
    root = sorted(glob.glob(os.path.join(RAW, f"{h.lower()}_raw_*")))[-1]; d = pd.read_csv(glob.glob(f"{root}/{h}/Injection_protocol/*.dat")[0], usecols=["time_datenum", "Injection_Pressure_MPa", "cleaned_flow_lpm"])
    t0 = d.time_datenum.values[np.argmax(d.Injection_Pressure_MPa.values >= 0.3)]; ts = (d.time_datenum.values - t0) * 86400; q = d.cleaned_flow_lpm.values * 1000.0
    nb = int(np.ceil(ts.max() / 60)); qb = np.array([np.nanmean(q[(ts >= 60 * i) & (ts < 60 * (i + 1))]) if ((ts >= 60 * i) & (ts < 60 * (i + 1))).any() else 0.0 for i in range(nb)])
    RATE[h] = (np.nan_to_num(qb), float(ts.max()))
def netrise(tt, p, a, b):
    lev = lambda t1, t2: float(np.nanmedian(p[(tt >= t1) & (tt <= t2)])) if ((tt >= t1) & (tt <= t2)).any() else np.nan
    ls, le = lev(a, a + 60), lev(b - 60, b); pre = (tt >= a - 600) & (tt < a)
    drift = float(np.polyfit(tt[pre], p[pre], 1)[0] * (b - a)) if pre.sum() >= 30 else 0.0
    return le - ls - drift
rows, irows, qcs = [], [], []
for sd in SEEDS:
    _rc = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))["cal"]; assert (float(_rc["M14_SHIFT"]), float(_rc["H"]), int(_rc["LINE"])) == (float(CAL["M14_SHIFT"]), float(CAL["H"]), int(CAL["LINE"])), _rc
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz"), allow_pickle=False); assert np.array_equal(Zs["seg_i"], np.asarray(net.seg_i))
    obs = [o for o in MON if o in net.wells]; states = ["pre"] + [f"after_{h}" for h in ORDER]
    for k, h in enumerate(ORDER):
        src = fw.Z.INJ[h]; qb, dur = RATE[h]; Q1 = fw.PD.FAC * 1.0 * fw.PD.MLMIN / fw.cc.H; tg = np.asarray(fw.grid(1.0, dur + 60, 12))
        per = P4[(P4.hs == h) & (P4.obs == obs[0])].sort_values("period")[["period", "start_min", "end_min"]].values
        fmax = {o: float(P4[(P4.hs == h) & (P4.obs == o)].net_rise_kPa.max()) for o in obs}
        for tag, stt in (("after", states[k + 1]), ("before", states[k])):
            sol = fw.LT(fw.m, b=Zs[f"b_{stt}"], s=Zs[f"s_{stt}"]); xh = fw.fxh(fw.m, src, obs, Q1, tg, sol)
            r = transient_qc(sol, tg, {int(net.wells[src]): Q1}); r.update(seed=sd, hs=h, state=tag); qcs.append(r)
            tt = np.arange(0.0, dur, 10.0); dq = np.diff(np.r_[0.0, qb]); tstep = 60.0 * np.arange(len(qb)); mmax = {}
            for o in obs:
                u = np.asarray(xh["dp_obs"][o]) / 1e3; U = lambda lag: np.interp(lag, np.r_[0.0, tg], np.r_[0.0, u], left=0.0)
                p = np.zeros_like(tt)
                for i_, dqi in enumerate(dq):
                    if dqi != 0: m_ = tt > tstep[i_]; p[m_] += dqi * U(tt[m_] - tstep[i_])
                nr = [netrise(tt, p, 60 * a, 60 * b) for _, a, b in per]; mmax[o] = float(np.nanmax(nr)); irows.append(dict(seed=sd, hs=h, state=tag, obs=o, model_max_netrise_kPa=mmax[o], field_max_netrise_kPa=fmax[o]))
            rho = spearmanr([fmax[o] for o in obs], [mmax[o] for o in obs]).correlation
            rows.append(dict(seed=sd, hs=h, source=src, state=tag, spearman=float(rho), n=len(obs)))
            print(sd, h, tag, "rho", round(float(rho), 2), {o: round(mmax[o], 1) for o in obs}, flush=True)
g = gate(*qcs); os.makedirs(OUT); MD = pd.DataFrame(rows); MD.to_csv(os.path.join(OUT, "metrics.csv"), index=False, encoding="utf-8"); pd.DataFrame(irows).to_csv(os.path.join(OUT, "per_interval.csv"), index=False, encoding="utf-8")
agg = MD.pivot_table(index="hs", columns="state", values="spearman", aggfunc="median").reindex(ORDER)
json.dump(dict(kind="DESCRIPTIVE", rules="verify_transient_prereg.md", median_spearman=agg.round(3).to_dict(), qc=dict(settings=settings(), transient=g), networks=SEEDS, amendments=["verify_transient_amend1.md"],
               provenance=__import__("rebuild_io_v2").provenance([CALF, os.path.join(EX, "out", "hs_monitor_v4", "periods.csv")] + [os.path.join(SQ, f"seg_{sd}.npz") for sd in SEEDS],
                   dict(M14_SHIFT=float(CAL["M14_SHIFT"]), H=float(CAL["H"]), LINE=int(CAL["LINE"])), cal_file=CALF, states=SQ, networks=SEEDS)), open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
print(agg.round(2).to_string())
