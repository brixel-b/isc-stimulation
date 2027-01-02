"""check_hs2_v1 (2 Jan 2027, DIAGNOSTIC, descriptive; v16u10 stage 1b, first item): why most of the modelled cross-hole T gain appears at the
first step (HS2, local gain 0.11 log units) in 8 of 9 networks (explore_steps_c1_v1). For each network, C1 step-by-step states:
 1. the segments HS2 changes: how many, how many were closed in pre (T <= 1e-14), and their log T before and after;
 2. for each cross-hole pair with Theis fits in pre and after_HS2 (the pairs behind the dT reading): its widest path on the open graph
    (dfnhm.paths_graph) before and after HS2, whether that path uses an HS2-changed segment, whether its bottleneck is one, the pair dT;
 3. the same split in the final G2 state (robust_cal_v1 C1): pairs whose G2 widest path uses an HS2-changed segment vs not.
Reads frozen JSON/npz only. Output out/check_hs2_v1/{pairs.csv,summary.json}.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B check_hs2_v1.py"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path[:0] = [str(ROOT), str(EX.parent)]
from paths import OUT
from dfnhm.paths_graph import Forest, T_CONNECT
Q = OUT / "scen_gk9_v30_seq" / "s+3.5_H20_L1" / "v16u8"; RB = OUT / "robust_cal_v1" / "s+3.5_H20_L1" / "v16u8"
D = OUT / "check_hs2_v1"; D.mkdir(exist_ok=False)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; LC = np.log10(T_CONNECT)
rows, seg = [], {}
for sd in SEEDS:
    z = np.load(Q / f"seg_{sd}.npz", allow_pickle=False); zr = np.load(RB / f"seg_{sd}.npz", allow_pickle=False)
    assert np.array_equal(z["seg_i"], zr["seg_i"]) and np.array_equal(z["b_pre"], zr["b_pre"])
    bh = z["bh"].astype(bool); rg, mu = float(z["rho_g"]), float(z["mu"]); lt = lambda b: np.log10(rg * np.asarray(b, float) ** 3 / (12 * mu))
    L0, L1, LG = lt(z["b_pre"]), lt(z["b_after_HS2"]), lt(zr["b_G2"]); ch = (z["b_after_HS2"] != z["b_pre"]) & ~bh
    seg[sd] = dict(n_changed=int(ch.sum()), n_changed_closed_in_pre=int((ch & (L0 <= LC)).sum()), n_closed_opened=int((ch & (L0 <= LC) & (L1 > LC)).sum()),
                   logT_pre_median=float(np.median(L0[ch])), logT_after_median=float(np.median(L1[ch])), dlogT_median=float(np.median(L1[ch] - L0[ch])),
                   dlogT_max=float(np.max(L1[ch] - L0[ch])))
    F0, F1, FG = (Forest(z["seg_i"], z["seg_j"], L, bh) for L in (L0, L1, LG))
    nodes = {p.replace("|", ">"): tuple(int(v) for v in nv) for p, nv in zip(z["pairs"].tolist(), z["pair_nodes"])}
    R = json.loads((Q / f"r{sd}.json").read_text(encoding="utf-8")); p0, p1 = R["states"]["pre"], R["states"]["after_HS2"]
    G = json.loads((RB / f"r{sd}.json").read_text(encoding="utf-8"))["states"]["G2"]
    for p in p0:
        if not ("logT" in p0[p] and "logT" in p1.get(p, {})): continue
        a, b = p.split(">"); key = f"{a}>{b}" if f"{a}>{b}" in nodes else f"{b}>{a}"; u, v = nodes[key]
        q0, q1, qg = F0.path(u, v), F1.path(u, v), FG.path(u, v)
        def uses(q): return None if q is None else bool(ch[[e for e in q if not bh[e]]].any())
        def bn(F, q): k = F.bottleneck(q) if q else None; return None if k is None else bool(ch[k])
        rows.append(dict(seed=sd, pair=p, src=a, obs=b, involves_inj1p1=("inj1p1" in (a, b)), dT_HS2=p1[p]["logT"] - p0[p]["logT"],
                         dT_G2=(G[p]["logT"] - p0[p]["logT"]) if "logT" in G.get(p, {}) else np.nan,
                         path_pre_uses_changed=uses(q0), path_after_uses_changed=uses(q1), bottleneck_pre_changed=bn(F0, q0),
                         bottleneck_after_changed=bn(F1, q1), path_G2_uses_changed=uses(qg), connected_pre=q0 is not None, connected_after=q1 is not None))
P = pd.DataFrame(rows); P.to_csv(D / "pairs.csv", index=False)
X = P[~P.involves_inj1p1]
def split(col, val):
    out = {}
    for k, g in X.groupby(col, dropna=False):
        out[str(k)] = dict(n=int(len(g)), median_dT=float(g[val].median()), frac_gt_0p02=float((g[val] > 0.02).mean()))
    return out
S = dict(segments_changed_by_HS2=seg,
         pairs=dict(n_all=int(len(P)), n_without_inj1p1=int(len(X)), median_dT_HS2_all=float(P.dT_HS2.median()), median_dT_HS2_without_inj1p1=float(X.dT_HS2.median()),
                    median_dT_G2_without_inj1p1=float(X.dT_G2.median())),
         HS2_by_path_after_uses_changed=split("path_after_uses_changed", "dT_HS2"),
         HS2_by_bottleneck_pre_changed=split("bottleneck_pre_changed", "dT_HS2"),
         G2_by_path_G2_uses_changed=split("path_G2_uses_changed", "dT_G2"),
         per_network_without_inj1p1={int(sd): dict(n=int(len(g)), median_dT_HS2=float(g.dT_HS2.median()), frac_path_after_uses_changed=float(g.path_after_uses_changed.mean()))
                                     for sd, g in X.groupby("seed")})
(D / "summary.json").open("x", encoding="utf-8").write(json.dumps(S, indent=1, default=float)); print(json.dumps(S, indent=1, default=float))
