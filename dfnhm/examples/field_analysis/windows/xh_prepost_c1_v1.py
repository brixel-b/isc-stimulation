"""xh_prepost_c1_v1 (2 Jan 2027, DESCRIPTIVE; Bernard 16:02 "show pre and post cross-hole responses, data and model"): simulated pressure
change at every monitoring and injection interval for the repeat (pre/post) cross-hole tests from the given sources, in the state before the
stimulations (pre') and after them (state after HS1 = GK9o2m), at the C1 reference (v16u10), for the 9 networks.
Set-up as verify_transient_v2 (P2N_BC noflow, IV_T0 refit_v2, OVR_SITESEC sitesec_v17, LINK_FILE link_inj2p4_v1.json; calibration from
--cal-file; step states from --states). Source rate as in the model's field table fw.src (pre rate in pre', post rate after); time grid
fw.grid(1 s, t*, 12 per decade); stored dp in kPa and the rate, so dp/Q can be compared with the field.
QC (standing rule 1): dfnhm.qc.transient_qc per source and state, gated with dfnhm.qc.gate before anything is written; provenance recorded.
usage: python3 -I -B xh_prepost_c1_v1.py --cal-file p2n_pp_v16u9_s2/2a_choice.json --states scen_gk9_v30_seq/s+3.5_H20_L1
       --sources inj1p1,inj2p4 --seeds 27,59,87,194,199,202,218,231,247 --out xh_prepost_c1_v1"""
import os, sys, json, argparse, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
_A = argparse.ArgumentParser(); [_A.add_argument(x, required=True) for x in ("--cal-file", "--states", "--sources", "--seeds", "--out")]; _a = _A.parse_args()
_rp = lambda p: p if os.path.isabs(p) else os.path.join(EX, "out", p); OUT = _rp(_a.out); assert not os.path.exists(OUT), OUT
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.qc import transient_qc, settings, gate
CALF = _rp(_a.cal_file); CAL = json.load(open(CALF, encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(_rp(_a.states), "v16u8"); SEEDS = [int(v) for v in _a.seeds.split(",")]; SRCS = _a.sources.split(",")
STATES = {"pre": "pre", "post": "after_HS1"}; D, qcs, rates = {}, [], {}
for sd in SEEDS:
    _rc = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))["cal"]
    assert (float(_rc["M14_SHIFT"]), float(_rc["H"]), int(_rc["LINE"])) == (float(CAL["M14_SHIFT"]), float(CAL["H"]), int(CAL["LINE"])), _rc
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz"), allow_pickle=False); assert np.array_equal(Zs["seg_i"], np.asarray(net.seg_i))
    obs_all = [w for w in net.wells if w.startswith(("inj", "prp", "sbh"))]
    for tag, stt in STATES.items():
        sol = fw.LT(fw.m, b=Zs[f"b_{stt}"], s=Zs[f"s_{stt}"])
        for src in SRCS:
            q0, q1, dur = fw.src[src]; q = q0 if tag == "pre" else q1; rates[src] = [float(q0), float(q1), float(dur)]
            Q = fw.PD.FAC * q * fw.PD.MLMIN / fw.cc.H; t = np.asarray(fw.grid(1.0, dur, 12)); obs = [o for o in obs_all if o != src]
            xh = fw.fxh(fw.m, src, obs, Q, t, sol); r = transient_qc(sol, t, {int(net.wells[src]): Q}); r.update(seed=sd, src=src, state=tag); qcs.append(r)
            D[f"{sd}|{tag}|{src}|t"] = t; D[f"{sd}|{tag}|{src}|q"] = np.array(float(q)); D[f"{sd}|{tag}|{src}|{src}"] = np.asarray(xh["dp_well"]) / 1e3
            for o in obs: D[f"{sd}|{tag}|{src}|{o}"] = np.asarray(xh["dp_obs"][o]) / 1e3
    print(sd, "done", flush=True)
g = gate(*qcs); os.makedirs(OUT)
with open(os.path.join(OUT, "curves.npz"), "xb") as h: np.savez(h, **D)
json.dump(dict(kind="DESCRIPTIVE", sources=SRCS, states=STATES, networks=SEEDS, rates_q0_q1_tstar=rates, qc=dict(settings=settings(), transient=g),
               provenance=__import__("rebuild_io_v2").provenance([CALF] + [os.path.join(SQ, f"seg_{sd}.npz") for sd in SEEDS],
                   dict(M14_SHIFT=float(CAL["M14_SHIFT"]), H=float(CAL["H"]), LINE=int(CAL["LINE"])), cal_file=CALF, states=SQ, networks=SEEDS)),
          open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
print("max mass error", max(r["rel_mass_error"] for r in g if "rel_mass_error" in r) if isinstance(g, list) else g)
