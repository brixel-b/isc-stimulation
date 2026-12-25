"""Secondary measure 3 of shift_prereg.md, corrected (25 Dec 2026): v1 (shift_secondary_v1.py) used each bridge segment's own zone label,
which is 'background' for bridges, so its S3 share was 0 by construction. Here, as abl_types_v2.py: bridges = connected groups of segments
opened by K9o (log10 b_K9o/b_pre > 0.3, not borehole); type from the zones of the non-bridge segments touching the group's nodes
(S1-S3 link / within S1 / within S3 / background). The interval-proximity rule of abl_types_v2 is not applied. Per shift: counts pooled
over the 9 networks. usage (from dfnhm/examples/field_analysis/windows): python3 shift_bridges_v2.py -> out/shift_bridges_v2.json"""
import os, sys, json, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); OUT = os.path.join(EX, "out", "shift_bridges_v2.json"); assert not os.path.exists(OUT)
os.environ["P2N_BC"] = "noflow"; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, "field_analysis")]
import p2n_core as C
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; DIRS = {"2.5": "scen_shift2.5_v26", "3.0": "scen_gk9_v25", "3.5": "scen_shift3.5_v26"}
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"))); I = C.setup_env("v16u8", CAL, 160)
res = {s: dict(counts={}, per_network={}) for s in DIRS}
for sd in SEEDS:
    M = C.Model(I, sd); net = M.fw.m.net; FN = list(M.fw.Z.FNAMES); si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); n = len(np.asarray(net.nodes))
    zs = np.array([FN[z][:2] if 0 <= z < len(FN) else "bg" for z in np.asarray(net.fr.zone)[np.asarray(net.seg_fid)]])
    for s, d in DIRS.items():
        Z = np.load(os.path.join(EX, "out", d, "v16u8", f"seg_{sd}.npz")); assert np.array_equal(si, Z["seg_i"]); bh = Z["bh"].astype(bool)
        m = ((np.log10(Z["b_K9o"]) - np.log10(Z["b_pre"])) > 0.3) & ~bh; k = np.where(m)[0]; types = []
        if len(k):
            A = coo_matrix((np.ones(len(k)), (si[k], sj[k])), shape=(n, n)); nc, lab = connected_components(A, directed=False)
            for c in np.unique(lab[si[k]]):
                nodes = np.where(lab == c)[0]; nodes = nodes[np.isin(nodes, np.r_[si[k], sj[k]])]
                touch = (np.isin(si, nodes) | np.isin(sj, nodes)) & ~m & ~bh; zt = set(zs[touch]) - {"bg"}
                types.append("S1-S3 link" if {"S1", "S3"} <= zt else ("within S1" if zt == {"S1"} else ("within S3" if zt == {"S3"} else "background")))
        res[s]["per_network"][str(sd)] = types
        for t in types: res[s]["counts"][t] = res[s]["counts"].get(t, 0) + 1
for s in DIRS: c = res[s]["counts"]; tot = sum(c.values()); res[s]["share_within_S3"] = c.get("within S3", 0) / tot if tot else None; print(s, c, "within S3 share", round(res[s]["share_within_S3"] or 0, 2))
json.dump(res, open(OUT, "x"), indent=1)
