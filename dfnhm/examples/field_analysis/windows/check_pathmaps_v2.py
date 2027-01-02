"""check_pathmaps_v2 (2 Jan 2027): pathmaps_v2 on the C0 step states, against the frozen pathmaps_v1:
every responder with an open pathmaps_v1 bottleneck must get the same segment and log T; every one with a closed pathmaps_v1 bottleneck
(log T <= -14) must be listed as disconnected; and for the 4 networks of v1 the path union must be equal where no responder is disconnected.
usage: python3 -I -B check_pathmaps_v2.py <pathmaps_v2 C0 output folder>"""
import json, sys
from pathlib import Path
import numpy as np
EX = Path(__file__).resolve().parents[2]; D = Path(sys.argv[1]); D = D if D.is_absolute() else EX / "out" / D
new = json.loads((D / "summary.json").read_text(encoding="utf-8"))["per_network"]; old = json.loads((EX / "out" / "pathmaps_v1" / "summary.json").read_text(encoding="utf-8"))["per_network"]
bad, ok, disc, un = [], 0, 0, 0
for sd, V in old.items():
    Zn = np.load(D / f"paths_{sd}.npz", allow_pickle=False); Zo = np.load(EX / "out" / "pathmaps_v1" / f"paths_{sd}.npz", allow_pickle=False)
    for key, d in V.items():
        n = new[sd][key]; anyd = False
        for o, b in d["bottlenecks"].items():
            if b["logT"] <= -14:
                anyd = True; disc += o in n["disconnected"]
                if o not in n["disconnected"]: bad.append((sd, key, o, "should be disconnected"))
            elif o not in n["bottlenecks"] or n["bottlenecks"][o]["seg"] != b["seg"] or abs(n["bottlenecks"][o]["logT"] - b["logT"]) > 1e-12: bad.append((sd, key, o, "bottleneck differs"))
            else: ok += 1
        h, tag = key.split("_")
        if not anyd:
            if np.array_equal(Zn[f"path_{h}_{tag}"], Zo[f"path_{h}_{tag}"]): un += 1
            else: bad.append((sd, key, "-", "path union differs"))
print(json.dumps(dict(same_bottleneck=ok, disconnected_as_expected=disc, same_union=un, failures=bad[:10], n_failures=len(bad))), "REPRODUCED" if not bad else "NOT REPRODUCED")
sys.exit(0 if not bad else 1)
