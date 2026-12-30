"""prp3p1_margin_v2 (31 Dec 2026) = v1 with one implementation fix: reference channels restricted to the monitoring file (PRP/SBH), as the
rule says ("monitoring intervals"); v1 stopped on an INJ channel (KeyError) before writing anything.
v1: prp3p1_margin_v1 (DESCRIPTIVE; rules prp3p1_margin_prereg.md): model amplitude of INJ1-1 -> PRP3-1
in pre' (4 field-like v16u9 networks) and the January field record of PRP3-1 against non-responding reference intervals.
usage: python3 -I -B prp3p1_margin_v1.py -> out/prp3p1_margin_v1/"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.dirname(os.path.dirname(EX))
OUT = os.path.join(EX, "out", "prp3p1_margin_v2"); os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
NOISE = 1.108883; TR = {}
# ---------------- F. field ----------------
CP = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "cri_pre_responses.csv"), encoding="utf-8")
c = CP[(CP.test == "inj1p1") & ~CP.is_source.astype(bool)]; refs = [o for o in c[(c.response == False)].obs if o != "prp3p1"]
Fm = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "pre_cri_corr_v1", "inj1p1", "cri_inj1p1_mon_bu.txt"), sep="\t", encoding="utf-8")
col = lambda o: o[:4] + "_" + o[4:]   # prp3p1 -> prp3_p1
refs = [o for o in refs if col(o) in Fm.columns]
t = Fm.e_time.values.astype(float); frows = []
for o in ["prp3p1"] + refs:
    y = Fm[col(o)].values.astype(float); ok = np.isfinite(y); sl = np.polyfit(t[ok] / 86400, y[ok], 1)[0]
    frows.append(dict(channel=o, role="target" if o == "prp3p1" else "reference", trend_kPa_per_day=float(sl), last_hour_median=float(np.nanmedian(y[t >= t.max() - 3600])),
                      first_hour_median=float(np.nanmedian(y[t <= 3600]))))
    TR[f"field_{o}"] = y[::60]
TR["field_t"] = t[::60]
FD = pd.DataFrame(frows); FD.to_csv(os.path.join(OUT, "field.csv"), index=False, encoding="utf-8")
corr = None
if len(refs) >= 2:
    cm = np.nanmedian(np.c_[[Fm[col(o)].values.astype(float) for o in refs]].T, axis=1); yc = Fm[col("prp3p1")].values.astype(float) - cm; TR["field_prp3p1_corrected"] = yc[::60]
    corr = dict(refs=refs, end_change=float(np.nanmedian(yc[t >= t.max() - 3600]) - np.nanmedian(yc[t <= 3600])), trend_kPa_per_day=float(np.polyfit(t / 86400, np.nan_to_num(yc), 1)[0]))
print(FD.round(3).to_string(index=False)); print("corrected:", corr)
# ---------------- M. model ----------------
for k, v in dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v17", LINK_FILE=os.path.join(EX, "out", "link_inj2p4_v1.json")).items(): os.environ[k] = v
sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
from dfnhm.qc import transient_qc, settings, gate
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
SQ = os.path.join(EX, "out", "scen_gk9_v29_seq", "v16u8"); mrows, qcs = [], []
for sd in (27, 199, 218, 247):
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zs = np.load(os.path.join(SQ, f"seg_{sd}.npz")); assert np.array_equal(Zs["seg_i"], np.asarray(net.seg_i))
    R = json.load(open(os.path.join(SQ, f"r{sd}.json"), encoding="utf-8"))
    sol = fw.LT(fw.m, b=Zs["b_pre"], s=Zs["s_pre"]); src = "inj1p1"; q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H
    obs = [o for (s_, o) in M.pairs if s_ == src]; tt = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, tt, sol)
    r = transient_qc(sol, tt, {int(net.wells[src]): Q}); r.update(seed=sd, src=src, n_steps=int(len(tt)), t_max=float(tt[-1])); qcs.append(r)
    dp = np.asarray(xh["dp_obs"]["prp3p1"]) / 1e3; t1 = np.arange(0.0, np.floor(dur) + 1.0); x1 = np.interp(t1, np.r_[0.0, tt[tt > 0]], np.r_[0.0, dp[tt > 0]])
    Rw = M.WL.process(t1, x1, M.q[src], M.sig[(src, "prp3p1")], dur); lt = float(np.log10(Rw["ton"])) if np.isfinite(Rw["ton"]) else None
    st = R["states"]["pre"]["inj1p1>prp3p1"]; repro = bool(st["resp"]) == bool(np.isfinite(Rw["ton"])) and (lt is None or st.get("log_ton") is None or abs(lt - st["log_ton"]) <= 0.01)
    first = lambda thr: float(t1[np.argmax(x1 >= thr)]) if (x1 >= thr).any() else None
    srcdp = np.asarray(xh["dp_obs"][src]) / 1e3 if src in xh["dp_obs"] else None
    mrows.append(dict(seed=sd, dp_end_kPa=float(x1[-1]), dp_max_kPa=float(x1.max()), t_exceed_1noise_s=first(NOISE), t_exceed_5noise_s=first(5 * NOISE), model_detection_sigma=float(M.sig[(src, "prp3p1")]),
                      resp_recomputed=bool(np.isfinite(Rw["ton"])), log_ton_recomputed=lt, log_ton_stored=st.get("log_ton"), reproduced=repro, Q=float(Q), dur=float(dur)))
    TR[f"model_{sd}_t"] = t1[::60]; TR[f"model_{sd}_dp"] = x1[::60]
    print(mrows[-1], flush=True)
g = gate(*qcs); MD = pd.DataFrame(mrows); MD.to_csv(os.path.join(OUT, "model.csv"), index=False, encoding="utf-8"); np.savez(os.path.join(OUT, "traces.npz"), **TR)
n_big = int(((MD.dp_end_kPa >= 5 * NOISE) & MD.reproduced).sum()); fend = corr["end_change"] if corr else float(FD.loc[0, "last_hour_median"] - FD.loc[0, "first_hour_median"])
verdict = "STRONG" if (n_big >= 3 and fend < 2 * NOISE) else "AMBIGUOUS"
json.dump(dict(kind="DESCRIPTIVE", rules="prp3p1_margin_prereg.md", field_noise_kPa=NOISE, field=frows, field_corrected=corr, model=mrows, n_networks_dp_end_ge_5noise=n_big,
               field_end_change_used=fend, verdict=verdict, qc=dict(settings=settings(), transient=g)), open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
print("n_big", n_big, "field end change", round(fend, 3), "verdict", verdict)
