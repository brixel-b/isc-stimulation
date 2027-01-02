"""check_paths_graph_v1.py (2 Jan 2027, implementation check of dfnhm.paths_graph before any use):
against the frozen out/pathmaps_v1 (v16u9, C0), for every pair-state: (a) a pair whose pathmaps bottleneck is open must get the same
bottleneck segment, and the union of its non-borehole path segments must equal pathmaps' union for state-keys with no disconnected
responder; (b) a pair whose pathmaps bottleneck is closed (log T <= -14) must come out DISCONNECTED. Needs no model solve: segments,
boreholes and log T per state are all in paths_<seed>.npz.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B check_paths_graph_v1.py"""
import sys, json
from pathlib import Path
import numpy as np
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; sys.path[:0] = [str(EX.parent)]
from dfnhm.paths_graph import Forest
PM = EX / "out" / "pathmaps_v1"; S = json.loads((PM / "summary.json").read_text(encoding="utf-8"))["per_network"]
bad, n_ok, n_disc, n_union = [], 0, 0, 0
for sd, V in S.items():
    Z = np.load(PM / f"paths_{sd}.npz", allow_pickle=False); W = dict(zip(Z["well_names"].tolist(), Z["well_nodes"].tolist()))
    for key, d in V.items():
        h, tag = key.split("_"); F = Forest(Z["seg_i"], Z["seg_j"], Z[f"logT_{h}_{tag}"], Z["bh"])
        union = np.zeros(len(Z["seg_i"]), bool); any_disc = False
        for o, b in d["bottlenecks"].items():
            p = F.path(W[d["source"]], W[o])
            if b["logT"] <= -14:
                any_disc = True
                if p is None: n_disc += 1
                else: bad.append((sd, key, o, "closed bottleneck in pathmaps but connected here"))
                continue
            if p is None: bad.append((sd, key, o, "open bottleneck in pathmaps but disconnected here")); continue
            k = F.bottleneck(p)
            if k != b["seg"]: bad.append((sd, key, o, f"bottleneck {k} vs {b['seg']}")); continue
            n_ok += 1; union[[e for e in p if not F.bh[e]]] = True
        if not any_disc:
            if np.array_equal(union, Z[f"path_{h}_{tag}"]): n_union += 1
            else: bad.append((sd, key, "-", "path union differs"))
print(json.dumps(dict(same_bottleneck=n_ok, disconnected_as_expected=n_disc, same_union_state_keys=n_union, failures=bad[:20], n_failures=len(bad)), indent=1))
sys.exit(1 if bad else 0)
