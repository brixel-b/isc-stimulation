"""gk9_prereg.md part B (25 Dec 2026, descriptive; procedure written before running): bridge types counting borehole intervals
(each interval inherits the zones of non-borehole segments touching borehole nodes within 1.0 m of it). Based on abl_e1_summary_v1.py.
Original: Part A of abl_bb_prereg.md (25 Dec 2026, descriptive; procedure written before running): leave-one-out bridge contributions in the
field-like networks and bridge type (S1-S3 link or not). Network 27 included from out/scen_k9abl_v20 (its leave-one-out states exist there).
Fix before any output was written (25 Dec): summary dict keys made strings (the first run stopped at json.dumps on tuple keys; per-bridge lines identical).
Fix before any output was written (25 Dec): bridges with no unique segments (zero length) skip the interval inheritance.
usage (from dfnhm/examples/field_analysis/windows): python3 abl_types_v2.py -> out/abl_types_v2.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUTF = os.path.join(EX, "out", "abl_types_v2.json"); assert not os.path.exists(OUTF)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
O = pd.read_csv(os.path.join(EX, "out", "onset", "pairs.csv")); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
ORD = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]
def fin(p0, st):
    c = [p for p in p0 if "logT" in p0[p] and "logT" in st.get(p, {})]; t = np.array([st[p]["logT"] - p0[p]["logT"] for p in c]); s = np.array([st[p]["logS"] - p0[p]["logS"] for p in c]); on = []
    for p in FO:
        a, b = p0.get(p, {}).get("ton_on"), st.get(p, {}).get("ton_on")
        if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on.append(np.log10(a / b))
    return float(np.median(t)), float(np.median(s)), float(np.median(on)) if on else np.nan
SC = {int(l.split()[0]): l.split()[1].split(",") for l in open(os.path.join(WD, "abl_e1_scen.txt")) if l.strip()}
NET = {27: dict(r=os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "r27.json"), z=os.path.join(EX, "out", "scen_k9abl_v20", "v16u8", "seg_27.npz"), rk=None, zk=None)}
for sd in SC: NET[sd] = dict(r=os.path.join(EX, "out", "abl_e1_v20", "v16u8", f"r{sd}.json"), z=os.path.join(EX, "out", "abl_e1_v20", "v16u8", f"seg_{sd}.npz"),
                             rk=os.path.join(EX, "out", "scen_seq_e1_v20", "v16u8", f"r{sd}.json"), zk=os.path.join(EX, "out", "scen_seq_e1_v20", "v16u8", f"seg_{sd}.npz"))
rows = []
for sd, f in NET.items():
    r = json.load(open(f["r"])); Z = np.load(f["z"])
    rk = r if f["rk"] is None else json.load(open(f["rk"])); Zk = Z if f["zk"] is None else np.load(f["zk"])
    if f["rk"] is not None:   # pre of the ablation run must equal pre of the sequence run
        assert all(abs(r["states"]["pre"][p]["logT"] - rk["states"]["pre"][p]["logT"]) < 1e-9 for p in r["states"]["pre"] if "logT" in r["states"]["pre"][p])
    p0 = r["states"]["pre"]; K = fin(rk["states"]["pre"], rk["states"]["K9o"]); bK = Zk["b_K9o"]
    full = [h for h in ORD if rk["seal"]["k9"].get(h, {}).get("target")]
    M = C.Model(I, sd); fw = M.fw; net = fw.m.net; Zm = fw.Z; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); assert np.array_equal(si, Z["seg_i"])
    bh = np.asarray(fw.S["bh"], bool); fid = np.asarray(net.seg_fid); zone = np.asarray(net.fr.zone)[fid]; FN = list(Zm.FNAMES)
    zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in zone]); ln = np.asarray(net.seg_len)
    Xn = np.asarray(net.nodes); bhn = np.zeros(len(Xn), bool); bhn[si[bh]] = True; bhn[sj[bh]] = True; IVZ = {}
    for w, n0 in net.wells.items():
        nn = np.where(bhn & (np.linalg.norm(Xn - Xn[n0], axis=1) <= 1.0))[0]; tch = (np.isin(si, nn) | np.isin(sj, nn)) & ~bh; IVZ[w] = set(zs[tch]) - {"bg"}
    print(sd, "interval zones", {w: sorted(z) for w, z in IVZ.items() if z})
    for h in full:
        k = "K9o:" + "+".join([x for x in full if x != h])
        if k not in r["states"]: continue
        W = fin(p0, r["states"][k]); m = (np.log10(bK) - np.log10(Z[f"b_{k}"])) > 0.3
        nodes = set(si[m]) | set(sj[m]); touch = (np.isin(si, list(nodes)) | np.isin(sj, list(nodes))) & ~m & ~bh; zt = set(zs[touch]) - {"bg"}
        zt_frac = set(zt); inh = set()
        for w, zz in (IVZ.items() if nodes else []):
            if np.min(np.linalg.norm(Xn[list(nodes)] - Xn[net.wells[w]], axis=1)) <= 1.0 or (set(np.where(np.linalg.norm(Xn - Xn[net.wells[w]], axis=1) <= 1.0)[0]) & nodes): inh |= {w}; zt |= zz
        zt = zt | ({"bg"} if not zt else set())
        typ = "S1-S3 link" if {"S1", "S3"} <= zt else ("within S1" if zt <= {"S1", "bg"} and "S1" in zt else ("within S3" if zt <= {"S3", "bg"} and "S3" in zt else "background"))
        cS, cA = K[1] - W[1], K[2] - W[2]
        key = bool((K[2] > 0 and cA >= 0.5 * K[2]) or (K[1] < 0 and -cS >= 0.5 * -K[1]))
        rows.append(dict(seed=sd, stim=h, target=rk["seal"]["k9"][h]["target"], length=float(ln[m].sum()), type=typ, zones_touched=sorted(zt), zones_fractures=sorted(zt_frac), intervals_touched=sorted(inh),
                         dS_full=K[1], dA_full=K[2], dS_without=W[1], dA_without=W[2], contrib_dS=cS, contrib_dA=cA, key=key))
        print(sd, h, typ, "L %.1f" % rows[-1]["length"], "contrib dS %+.3f dA %+.3f" % (cS, cA), "key" if key else "", flush=True)
T = pd.DataFrame(rows)
summ = dict(n_bridges=len(T), n_key=int(T.key.sum()), share_link_key=float((T.type[T.key] == "S1-S3 link").mean()) if T.key.any() else None,
            share_link_nonkey=float((T.type[~T.key] == "S1-S3 link").mean()) if (~T.key).any() else None, type_counts={f"{"key" if k else "non-key"}|{t}": int(v) for (k, t), v in T.groupby(["key", "type"]).size().items()},
            key_by_stim={h: int(v) for h, v in T[T.key].groupby("stim").size().items()},
            per_network={int(s): dict(n=int(len(g)), n_key=int(g.key.sum()), key_types=g.type[g.key].tolist()) for s, g in T.groupby("seed")})
print(json.dumps(summ, indent=1)); json.dump(dict(summary=summ, bridges=rows), open(OUTF, "x"), indent=1, default=str)
