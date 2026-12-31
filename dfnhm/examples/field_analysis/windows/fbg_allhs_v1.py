"""fbg_allhs_v1 (31 Dec 2026, DESCRIPTIVE; rules fbg_allhs_prereg.md, committed before running): FBG strain during each of the six stimulations:
lasting deformation, straddled fault zones, relation to the stimulated interval and to the intervals responding during the stimulation.
usage: HS_RAW=<.cache> VIEWER=<viewer html> python3 -I -B fbg_allhs_v1.py -> out/fbg_allhs_v1/"""
import os, glob, json, base64, hashlib, numpy as np, pandas as pd, h5py
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); ROOT = os.path.dirname(os.path.dirname(EX))
OUT = os.path.join(EX, "out", "fbg_allhs_v1"); os.makedirs(OUT, exist_ok=True); assert not os.path.exists(os.path.join(OUT, "summary.json"))
RAW = os.environ["HS_RAW"]; ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()[:12]
P = pd.read_csv(os.path.join(EX, "out", "hs_fbg_v2", "sensor_positions.csv"), encoding="utf-8").set_index(["fbs", "sensor"])
H = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "hs_injection_points.csv"), encoding="utf-8").set_index("hs")
MID = pd.read_csv(os.path.join(ROOT, "isc_in", "src", "data", "interval_midpoints.csv"), index_col=0, encoding="utf-8")
R4 = pd.read_csv(os.path.join(EX, "out", "hs_monitor_v4", "responses.csv"), encoding="utf-8")
vp = os.environ["VIEWER"]; assert sha(vp) == "dd127f3bf855"; s = open(vp, encoding="utf-8").read(); i = s.find("Plotly.newPlot("); j = s.find("[", i); data, _ = json.JSONDecoder().raw_decode(s[j:])
def arr(v):
    a = np.frombuffer(base64.b64decode(v["bdata"]), dtype=v["dtype"]).astype(float); return a.reshape([int(q) for q in v["shape"].split(",")]) if "shape" in v else a
SURF = {t["name"].split()[0]: np.stack([arr(t["x"]), arr(t["y"]), arr(t["z"])], -1) for t in data if t.get("type") == "surface" and t.get("name", "").endswith("fault zone")}
def tri(G):
    T = []
    for u in range(G.shape[0] - 1):
        for v in range(G.shape[1] - 1):
            for t_ in ((G[u, v], G[u + 1, v], G[u + 1, v + 1]), (G[u, v], G[u + 1, v + 1], G[u, v + 1])):
                if np.all(np.isfinite(t_)): T.append(t_)
    return np.array(T)
def side(p, T):   # distance to the nearest triangle (by centroid then exact projection on its plane, clipped) and side along the upward normal
    c = T.mean(1); k = np.argsort(np.linalg.norm(c - p, axis=1))[:40]; best = (np.inf, 1)
    for kk in k:
        a, b, cc = T[kk]; n = np.cross(b - a, cc - a); n /= np.linalg.norm(n); n = -n if n[2] < 0 else n
        d = np.dot(p - a, n); q = p - d * n; v0, v1, v2 = cc - a, b - a, q - a; d00, d01, d11, d20, d21 = v0 @ v0, v0 @ v1, v1 @ v1, v2 @ v0, v2 @ v1
        den = d00 * d11 - d01 * d01; u_ = (d11 * d20 - d01 * d21) / den; w_ = (d00 * d21 - d01 * d20) / den
        dist = abs(d) if (u_ >= 0 and w_ >= 0 and u_ + w_ <= 1) else min(np.linalg.norm(p - x) for x in (a, b, cc))
        if dist < best[0]: best = (float(dist), int(np.sign(d) or 1))
    return best
TRI = {nm: tri(G) for nm, G in SURF.items()}
fbg_sha = {}; rows, strad, summ = [], [], {}
for h in ORDER:
    root = sorted(glob.glob(os.path.join(RAW, f"{h.lower()}_raw_*")))[-1] + f"/{h}"
    I = pd.read_csv(glob.glob(root + "/Injection_protocol/*.dat")[0], usecols=["time_datenum", "Injection_Pressure_MPa"]); ti, pi = I.time_datenum.values, I.Injection_Pressure_MPa.values
    t0 = ti[np.argmax(pi >= 0.3)]; W0, W1 = t0 - 30 / 1440, ti[-1] + 60 / 1440; src = H.loc[h]; ps = src[["x", "y", "z"]].values.astype(float)
    for k in (1, 2, 3):
        fn = glob.glob(root + f"/FBG_strain_data/FBG_FBS{k}_strain_all_experiments.mat")[0]; fbg_sha[f"{h}_FBS{k}"] = sha(fn)
        f = h5py.File(fn, "r"); t = f["time"][()].ravel(); S = f[f"STRAIN{k}"][()]; dd = f[f"DD{k}"][()].ravel()
        w = (t >= W0) & (t <= W1); t = t[w]; S = S[w]; base = (t >= t0 - 15 / 1440) & (t < t0); late = t >= W1 - 30 / 1440
        for i_ in range(len(dd)):
            y = S[:, i_]; ok = base & np.isfinite(y)
            if ok.sum() < 5: continue
            A = np.polyfit(t[ok] - t0, y[ok], 1); sd = float(np.std(y[ok] - np.polyval(A, t[ok] - t0))); c = y - float(np.median(y[ok])); aft = (t >= t0) & np.isfinite(c)
            above = aft & (np.abs(c) >= 5 * sd); run = np.convolve(above.astype(int), np.ones(3, int), "valid") == 3; on = float((t[np.argmax(run)] - t0) * 1440) if run.any() else np.nan
            ia = np.flatnonzero(aft); mx = float(c[ia[np.nanargmax(np.abs(c[ia]))]]) if len(ia) else np.nan; off = float(np.nanmedian(c[late])) if late.any() else np.nan
            pos = P.loc[(k, i_ + 1), ["x", "y", "z"]].values.astype(float)
            rows.append(dict(hs=h, fbs=k, sensor=i_ + 1, depth_m=float(dd[i_]), noise=sd, max_change=mx, onset_min=on, offset=off, lasting=bool(np.isfinite(off) and abs(off) >= 20 * sd and abs(off) >= 10),
                             dist_src_m=float(np.linalg.norm(pos - ps)), x=pos[0], y=pos[1], z=pos[2]))
D = pd.DataFrame(rows)
for (h, k), g in D.groupby(["hs", "fbs"]):
    g = g.sort_values("depth_m"); L = g[g.lasting]
    for a in range(len(L)):
        for b in range(a + 1, len(L)):
            r1, r2 = L.iloc[a], L.iloc[b]
            if r2.depth_m - r1.depth_m > 3 or np.sign(r1.offset) == np.sign(r2.offset): continue
            for nm, T in TRI.items():
                d1, s1 = side(np.array([r1.x, r1.y, r1.z]), T); d2, s2 = side(np.array([r2.x, r2.y, r2.z]), T)
                if s1 != s2 and d1 <= 5 and d2 <= 5: strad.append(dict(hs=h, fbs=k, depth_a=r1.depth_m, offset_a=r1.offset, depth_b=r2.depth_m, offset_b=r2.offset, fault=nm, dist_a=round(d1, 2), dist_b=round(d2, 2)))
ST = pd.DataFrame(strad)
for h in ORDER:
    g = D[D.hs == h]; L = g[g.lasting]; resp = R4[(R4.hs == h) & (R4.cls == "HYDRAULIC")].obs.tolist(); rd = {}
    for o in resp:
        po = MID.loc[o, ["x", "y", "z"]].values.astype(float); rd[o] = float(np.min(np.linalg.norm(L[["x", "y", "z"]].values - po, axis=1))) if len(L) else None
    summ[h] = dict(source=H.loc[h, "interval"], zone=H.loc[h, "zone"], n_sensors=int(len(g)), n_onset=int(g.onset_min.notna().sum()), n_lasting=int(len(L)),
                   lasting_dist_range_m=[float(L.dist_src_m.min()), float(L.dist_src_m.max())] if len(L) else None, max_abs_offset=float(L.offset.abs().max()) if len(L) else None,
                   straddled_faults=sorted(ST[ST.hs == h].fault.unique().tolist()) if len(ST) else [], responding_intervals=resp, dist_responding_to_lasting_m=rd)
D.to_csv(os.path.join(OUT, "sensors.csv"), index=False, encoding="utf-8"); ST.to_csv(os.path.join(OUT, "straddles.csv"), index=False, encoding="utf-8")
json.dump(dict(kind="DESCRIPTIVE", rules="fbg_allhs_prereg.md", fbg_sha256_12=fbg_sha, viewer_sha256_12="dd127f3bf855", per_hs=summ), open(os.path.join(OUT, "summary.json"), "x", encoding="utf-8"), indent=1, default=float)
for h in ORDER: print(h, json.dumps(summ[h], default=float))
print(ST.to_string(index=False) if len(ST) else "no straddles")
