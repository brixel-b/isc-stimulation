"""check_gk9c_v4 (2 Jan 2027): gk9c_summary_v4 on the C0 states must reproduce out/gk9c_summary_v3.json exactly (networks, pooled,
readings, local-gain contribution) and its signatures must equal out/gk9c_summary_v3_signatures.json.
usage: python3 -I -B check_gk9c_v4.py <gk9c_summary_v4 C0 output folder>"""
import json, sys
from pathlib import Path
EX = Path(__file__).resolve().parents[2]; D = Path(sys.argv[1]); D = D if D.is_absolute() else EX / "out" / D
new = json.loads((D / "summary.json").read_text(encoding="utf-8")); old = json.loads((EX / "out" / "gk9c_summary_v3.json").read_text(encoding="utf-8"))
res = {k: new[k] == old[k] for k in ("networks", "pooled", "field", "readings", "local_gain_contribution")}
res["signatures"] = json.loads((D / "signatures.json").read_text(encoding="utf-8")) == json.loads((EX / "out" / "gk9c_summary_v3_signatures.json").read_text(encoding="utf-8"))
print(json.dumps(res), "REPRODUCED" if all(res.values()) else "NOT REPRODUCED"); sys.exit(0 if all(res.values()) else 1)
