"""Secondary measures of shift_prereg.md section 3 (25 Dec 2026), for shifts +2.5, +3.0 (frozen scen_gk9_v25), +3.5.
1 G onset (from gk9_summary); 2 GK9o dT, dD pooled and network 27; 3 share of K9o bridge segments (log10 b_K9o/b_pre > 0.3, not borehole)
lying in the S3 zone, by length, per network then median; 4 pre-stimulation onset mismatch: RMS over field-responding pairs (ON test,
out/onset/pairs.csv ton_pre finite) of log10 t_on(model pre) - log10 t_on(field), model-silent = 1.0 log (as step D, D1, but on the ON-test
onsets stored in the scenario files). usage (from dfnhm/examples/field_analysis/windows): python3 shift_secondary_v1.py -> out/shift_secondary_v1.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "shift_secondary_v1.json"); assert not os.path.exists(OUT)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; DIRS = {"2.5": "scen_shift2.5_v26", "3.0": "scen_gk9_v25", "3.5": "scen_shift3.5_v26"}
SUM = {"2.5": os.path.join(EX, "out", "scen_shift2.5_v26", "gk9_summary.json"), "3.0": os.path.join(EX, "out", "gk9_summary_v1.json"), "3.5": os.path.join(EX, "out", "scen_shift3.5_v26", "gk9_summary.json")}
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); F = {f"{a}>{b}": float(t) for a, b, t in zip(O.source, O.obs, O.ton_pre) if np.isfinite(t) and t > 0}
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160); ZONE = {}
for sd in SEEDS:
    M = C.Model(I, sd); net = M.fw.m.net; fn = M.fw.Z.FNAMES; ZONE[sd] = np.array([str(fn[z])[:2] if z >= 0 else "bg" for z in np.asarray(net.fr.zone)[np.asarray(net.seg_fid)]]); LN = np.asarray(net.seg_len)
res = {}
for s, d in DIRS.items():
    P = json.load(open(SUM[s]))["pooled"]; NW = json.load(open(SUM[s]))["networks"]; n27 = [r for r in NW if r["seed"] == 27 and r["state"] == "GK9o"][0]
    s3sh, rms = [], []
    for sd in SEEDS:
        Z = np.load(os.path.join(EX, "out", d, "v16u8", f"seg_{sd}.npz")); bh = Z["bh"].astype(bool); br = ((np.log10(Z["b_K9o"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh
        L = LN if len(LN) == len(br) else np.ones(len(br)); s3sh.append(float(L[br & (ZONE[sd] == "S3")].sum() / max(L[br].sum(), 1e-12)))
        R = json.load(open(os.path.join(EX, "out", d, "v16u8", f"r{sd}.json")))["states"]["pre"]; e = []
        for k, t in F.items():
            m = R.get(k, {}); v = m.get("ton_on")
            e.append(np.log10(v) - np.log10(t) if (v and np.isfinite(v) and v > 0) else 1.0)
        rms.append(float(np.sqrt(np.mean(np.square(e)))))
    res[s] = dict(G_onset=P["G"]["dDapp"]["median"], GK9o_dT=P["GK9o"]["dT"]["median"], GK9o_dD=P["GK9o"]["dD"]["median"], GK9o_dS=P["GK9o"]["dS"]["median"], GK9o_onset=P["GK9o"]["dDapp"]["median"],
                  GK9o_s3=P["GK9o"]["s3_median_networks"], net27=dict(dT=n27["dT"], dS=n27["dS"], dD=n27["dD"], onset=n27["dDapp"], s3=n27["s3"]),
                  bridge_S3_share_median=float(np.median(s3sh)), bridge_S3_share=dict(zip(map(str, SEEDS), s3sh)), pre_onset_rms_median=float(np.median(rms)), pre_onset_rms=dict(zip(map(str, SEEDS), rms)))
json.dump(res, open(OUT, "x"), indent=1, default=float)
for s, r in res.items(): print(s, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if not isinstance(v, dict)}, "net27", {k: (round(v, 2) if isinstance(v, (int, float)) and v is not None else v) for k, v in r["net27"].items()})
