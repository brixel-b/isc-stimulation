"""check_seq_steps_summary_v2 (2 Jan 2027): networks, steps and field of the v2 JSON must equal out/seq_v16u9_dates_v1.json exactly."""
import os, sys, json
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
a = json.load(open(os.path.join(EX, "out", "seq_v16u9_dates_v1.json"), encoding="utf-8")); b = json.load(open(os.path.join(EX, "out", sys.argv[1]), encoding="utf-8"))
r = {k: a[k] == b[k] for k in ("networks", "steps", "field")}; print(json.dumps(r), "REPRODUCED" if all(r.values()) else "DIFFERS"); sys.exit(0 if all(r.values()) else 1)
