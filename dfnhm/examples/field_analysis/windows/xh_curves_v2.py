"""xh_curves_v2 (29 Dec 2026, DESCRIPTIVE; Bernard 09:51: further sources with good responses; xh_curves_v1 unchanged except SRCS and OUT): simulated pressure change at the injection
interval and at every monitoring interval for the repeat cross-hole tests from INJ1-1, INJ1-4, INJ2-4, INJ1-5 and INJ2-5, in the states
pre' and GK9o2m (primary) of out/scen_gk9_v28 (also G2, local opening only), for the 9 field-like networks. The scenario runs store
features, not curves, so the curves are recomputed here from the stored segment apertures and storage (seg_<seed>.npz) with the same
set-up as scen_v28: P2N_BC noflow, OVR_SITESEC sitesec_v16, IV_T0 refit_v2, SITE_DX 0.25, TIME_SCHEME trbdf2, the source rates fw.src
(pre rate in pre', post rate in the other states), time grid fw.grid(1 s, t*, 12 per decade), dp = fast_crosshole / 1e3 (kPa).
QC (standing rule 1): dfnhm.qc.transient_qc for every source and state, gated with dfnhm.qc.gate; stored with settings() under 'qc'.
Check: the onset (windows_lib) is not recomputed; instead the stored pre' ton_on of network 27 can be compared by the reader.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B xh_curves_v1.py [seeds] -> out/xh_curves_v2/c<seed>.npz + qc_<seed>.json"""
import os, sys, json, time, numpy as np
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", SITE_DX="0.25", TIME_SCHEME="trbdf2", OMP_NUM_THREADS="1").items():
    os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "xh_curves_v2"); os.makedirs(OUT, exist_ok=True)
import p2n_core as C
from dfnhm.qc import transient_qc, settings, gate
from dfnhm.flow import L_MIN
SRCS = ["prp1p1", "prp1p2", "prp1p3"]; STATES = ["pre", "G2", "GK9o2m"]
SEEDS = [int(s) for s in sys.argv[1].split(",")] if len(sys.argv) > 1 else [27, 59, 87, 194, 199, 202, 218, 231, 247]
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
for sd in SEEDS:
    fz, fq = os.path.join(OUT, f"c{sd}.npz"), os.path.join(OUT, f"qc_{sd}.json"); assert not os.path.exists(fz) and not os.path.exists(fq)
    t0 = time.time(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz")); assert np.array_equal(np.asarray(net.seg_i), Z["seg_i"])
    obs_all = [w for w in net.wells if w.startswith(("inj", "prp", "sbh"))]; D = {}; QC = {}
    for st in STATES:
        sol = fw.LT(fw.m, b=Z[f"b_{st}"], s=Z[f"s_{st}"]); qcs = []
        for src in SRCS:
            q0, q1, dur = fw.src[src]; q = q0 if st == "pre" else q1; Q = fw.PD.FAC * q * fw.PD.MLMIN / fw.cc.H
            t = np.asarray(fw.grid(1.0, dur, 12)); obs = [o for o in obs_all if o != src]; xh = fw.fxh(fw.m, src, obs, Q, t, sol)
            D[f"{st}|{src}|t"] = t; D[f"{st}|{src}|q_mL_min"] = np.array(q); D[f"{st}|{src}|{src}"] = np.asarray(xh["dp_well"]) / 1e3
            for o in obs: D[f"{st}|{src}|{o}"] = np.asarray(xh["dp_obs"][o]) / 1e3
            r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(src=src, n_steps=int(len(t)), t_max=float(t[-1])); qcs.append(r)
        QC[st] = gate(*qcs)
    with open(fz, "xb") as h: np.savez(h, **D)
    json.dump(dict(seed=sd, qc=dict(settings=settings(), SITE_DX=os.environ["SITE_DX"], L_MIN=float(L_MIN), scheme=os.environ["TIME_SCHEME"],
                   time_grid=dict(t_min=1.0, per_decade=12, t_max="t* per source"), transient=QC), rates={s: list(map(float, fw.src[s])) for s in SRCS}),
              open(fq, "x", encoding="utf-8"), indent=1, default=float)
    print(sd, "done", round(time.time() - t0, 1), "s; max mass err", max(r["rel_mass_error"] for v in QC.values() for r in v), flush=True)
