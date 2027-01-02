"""check_bneck_v3 (2 Jan 2027): bneck_checks_v3 steady outputs on C0 (pathmaps_v2_c0) must have exactly the rows and breadth of the
frozen bneck_checks_v1 outputs for networks 27, 199, 218, 247. usage: python3 -I -B check_bneck_v3.py <v3 C0 output folder>"""
import json, sys
from pathlib import Path
EX = Path(__file__).resolve().parents[2]; D = Path(sys.argv[1]); D = D if D.is_absolute() else EX / "out" / D; res = {}
for sd in (27, 199, 218, 247):
    a = json.loads((EX / "out" / "bneck_checks_v1" / f"steady_{sd}.json").read_text(encoding="utf-8")); b = json.loads((D / f"steady_{sd}.json").read_text(encoding="utf-8"))
    res[sd] = dict(rows=a["rows"] == b["rows"], breadth=a["breadth"] == b["breadth"], n=len(b["rows"]))
ok = all(v["rows"] and v["breadth"] for v in res.values()); print(json.dumps(res), "REPRODUCED" if ok else "NOT REPRODUCED"); sys.exit(0 if ok else 1)
