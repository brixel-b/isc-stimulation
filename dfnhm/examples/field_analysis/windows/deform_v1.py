"""FBG residual strain vs shear-zone family (check 2) and vs model bridges (check 1), deform_prereg.md (26 Dec 2026).
usage (from dfnhm/examples/field_analysis/windows): python3 -I deform_v1.py -> out/deform_v1/{sensors.csv, residual.csv, summary.json}"""
import os, sys, json, glob, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
OUTD = os.path.join(EX, "out", "deform_v1"); assert not os.path.exists(OUTD); SRC = "/tmp/hs_x"; HS = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; UP = "/mnt/user-data/uploads"
import h5py
from scipy.stats import mannwhitneyu, spearmanr
sys.path.insert(0, os.path.join(ROOT, "isc_in", "src", "scripts")); cwd = os.getcwd(); os.chdir(os.path.join(ROOT, "isc_in", "src")); from gts_geom import load; bh, _, _ = load(); os.chdir(cwd)
M = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "interval_midpoints.csv"), index_col=0); H = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "hs_injection.csv")).set_index("hs")
SLOG = {1: "2d4a6314-FBS1_structures.txt", 2: "b6ce36c1-FBS2_structures.txt", 3: "428177b5-FBS3_structures.txt"}
rows = []; STR = {}
for b in (1, 2, 3):
    L = pd.read_csv(os.path.join(UP, SLOG[b]), sep="\t", skiprows=[1]); L.columns = [c.strip() for c in L.columns]; typ = L["Type"].astype(str).str.strip()
    s1 = L.Depth[typ.str.startswith("S1")].values.astype(float); s3 = L.Depth[typ.str.startswith("S3")].values.astype(float)
    with h5py.File(f"{SRC}/HS3/HS3/FBG_strain_data/FBG_FBS{b}_strain_all_experiments.mat", "r") as h: t = h["time"][:, 0]; S = h[f"STRAIN{b}"][:]; DD = h[f"DD{b}"][:, 0]
    STR[b] = (t, S); P = bh[f"FBS{b}"]; sb = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    edges = np.r_[DD[0] - (DD[1] - DD[0]) / 2, (DD[1:] + DD[:-1]) / 2, DD[-1] + (DD[-1] - DD[-2]) / 2]
    for j, d in enumerate(DD):
        lo, hi = edges[j], edges[j + 1]; f1 = ((s1 >= lo) & (s1 < hi)).any(); f3 = ((s3 >= lo) & (s3 < hi)).any()
        xyz = np.array([np.interp(d, sb, P[:, k]) for k in range(3)])
        rows.append(dict(sensor=f"FBS{b}_{j:02d}", b=b, j=j, depth=float(d), lo=float(lo), hi=float(hi), family="both" if (f1 and f3) else ("S1" if f1 else ("S3" if f3 else "none")), x=xyz[0], y=xyz[1], z=xyz[2]))
SEN = pd.DataFrame(rows); RES = []
for hs in HS:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]); on = d.cleaned_flow_lpm.values > 0.5; tt = d.time_datenum.values
    t0, t1 = tt[on][0], tt[on][-1]; iv = H.loc[hs, "interval"]; c = M.loc[iv, ["x", "y", "z"]].values.astype(float)
    for _, s in SEN.iterrows():
        t, S = STR[s.b]; e = S[:, s.j]; pre = e[(t >= t0 - 1 / 24) & (t < t0)]; post = e[(t >= t1 + 1 / 24) & (t < t1 + 2 / 24)]
        ok = len(pre) > 0 and len(post) > 0 and np.isfinite(pre).mean() >= 0.5 and np.isfinite(post).mean() >= 0.5 and np.nanstd(pre) <= 20
        RES.append(dict(hs=hs, sensor=s.sensor, family=s.family, inj_family=H.loc[hs, "shear_zone"][:2], dist=float(np.linalg.norm(np.array([s.x, s.y, s.z]) - c)), t_start=t0, t_end=t1,
                        pre_std=float(np.nanstd(pre)) if len(pre) else None, d_eps=float(np.nanmedian(post) - np.nanmedian(pre)) if ok else None, kept=bool(ok)))
R = pd.DataFrame(RES); os.makedirs(OUTD); SEN.to_csv(os.path.join(OUTD, "sensors.csv"), index=False); R.to_csv(os.path.join(OUTD, "residual.csv"), index=False)
# check 2
Q = R[R.kept & (R.dist <= 20)].copy(); Q["a"] = Q.d_eps.abs(); s1 = Q[Q.family == "S1"].a; s3 = Q[Q.family == "S3"].a
p = float(mannwhitneyu(s1, s3).pvalue) if len(s1) and len(s3) else None; ratio = float(s1.median() / s3.median()) if len(s1) and len(s3) and s3.median() > 0 else None
per = {}; n_s1_gt = 0; n_both = 0
for hs in HS:
    g = Q[Q.hs == hs]; a1 = g[g.family == "S1"].a; a3 = g[g.family == "S3"].a
    per[hs] = dict(n_S1=int(len(a1)), n_S3=int(len(a3)), med_S1=float(a1.median()) if len(a1) else None, med_S3=float(a3.median()) if len(a3) else None, med_all=float(g.a.median()) if len(g) else None)
    if len(a1) and len(a3): n_both += 1; n_s1_gt += int(a1.median() > a3.median())
v2 = "S1 LARGER" if (p is not None and p < 0.05 and ratio > 1 and n_s1_gt >= 4) else ("S3 LARGER" if (p is not None and p < 0.05 and ratio < 1 and (n_both - n_s1_gt) >= 4) else "NO DIFFERENCE")
B = pd.read_csv(os.path.join(EX, "out", "seis2_v1", "b_table.csv")).set_index("hs")
eff = {hs: dict(inj_family=H.loc[hs, "shear_zone"][:2], med_abs_deps=per[hs]["med_all"], sumM0=float(B.loc[hs, "sumM0"]), strain_per_moment=(per[hs]["med_all"] / B.loc[hs, "sumM0"]) if per[hs]["med_all"] is not None else None) for hs in HS}
# check 1
G = json.load(open(os.path.join(EX, "..", "field", "site_geom.json"))) if os.path.exists(os.path.join(EX, "..", "field", "site_geom.json")) else json.load(open(os.path.join(ROOT, "dfnhm", "field", "site_geom.json")))
c0 = np.array(G["c0"]); Vt = np.array(G["Vt"]); X = SEN[["x", "y", "z"]].values; P3 = (X - c0) @ Vt.T; site2d = np.c_[P3[:, 1], -P3[:, 0]]; off = np.abs(P3[:, 2]); near = off <= 3.0
C1 = dict(n_sensors_near=int(near.sum()))
if near.sum() >= 10:
    os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX)]
    import p2n_core as C
    from scipy.spatial import cKDTree
    I = C.setup_env("v16u8", dict(M14_SHIFT=3.0, H=20.0, LINE=1), 160)
    amax = R[R.kept].assign(a=lambda d: d.d_eps.abs()).groupby("sensor").a.max(); rh = []
    for sd in SEEDS:
        Mo = C.Model(I, sd); Z = Mo.fw.Z; net = Mo.fw.m.net; Xn = np.asarray(net.nodes)
        ivs = [k for k in G["intervals"] if k in Z.XY]; sh = np.mean([np.array(Z.XY[k]) - np.array(G["intervals"][k]) for k in ivs], axis=0)
        resid = float(np.max([np.linalg.norm(np.array(Z.XY[k]) - np.array(G["intervals"][k]) - sh) for k in ivs]))
        z = np.load(os.path.join(EX, "out", "scen_gk9_v25", "v16u8", f"seg_{sd}.npz")); br = (np.abs(z["b_K9o"] - z["b_pre"]) > 1e-12) & ~z["bh"].astype(bool)
        mid = 0.5 * (Xn[net.seg_i] + Xn[net.seg_j]); dbr = cKDTree(mid[br]).query(site2d[near] + sh)[0]
        names = SEN.sensor[near].values; a = amax.reindex(names).values; ok = np.isfinite(a)
        r = spearmanr(a[ok], dbr[ok])[0] if ok.sum() >= 5 else np.nan; rh.append(r); C1[str(sd)] = dict(rho=float(r), n=int(ok.sum()), shift_fit_resid=resid)
    rh = np.array(rh); med = float(np.nanmedian(rh)); C1.update(median_rho=med, n_neg=int((rh < 0).sum()), n_pos=int((rh > 0).sum()),
        verdict="STRAIN CONCENTRATES NEAR BRIDGES" if (med <= -0.3 and (rh < 0).sum() >= 7) else ("OPPOSITE" if (med >= 0.3 and (rh > 0).sum() >= 7) else "NO CLEAR RELATION"))
else: C1["verdict"] = "NOT EVALUABLE"
out = dict(check2=dict(verdict=v2, p=p, ratio_S1_S3=ratio, n_S1=int(len(s1)), n_S3=int(len(s3)), med_S1=float(s1.median()) if len(s1) else None, med_S3=float(s3.median()) if len(s3) else None,
                      n_stim_S1_gt=n_s1_gt, n_stim_both=n_both, per_stim=per, kept_fraction=float(R.kept.mean()), families=SEN.family.value_counts().to_dict()), per_moment=eff, check1=C1)
json.dump(out, open(os.path.join(OUTD, "summary.json"), "x"), indent=1, default=float); print(json.dumps({k: (v if k != "check2" else {q: v[q] for q in v if q != "per_stim"}) for k, v in out.items()}, indent=0, default=lambda x: round(float(x), 4))[:3000])
