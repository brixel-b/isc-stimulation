"""check_fieldlike_v2 (2 Jan 2027): fieldlike_v2 on the C0 states must reproduce out/fieldlike_v16u9_v1.json (v16u9) exactly:
the same s1, dS, n_theis and flag for every network; and its signatures.json must equal out/gk9c_summary_v3_signatures.json.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B check_fieldlike_v2.py <fieldlike_v2 C0 output folder>"""
import json, sys
from pathlib import Path
EX = Path(__file__).resolve().parents[2]; D = Path(sys.argv[1]); D = D if D.is_absolute() else EX / "out" / D
new = json.loads((D / "fieldlike.json").read_text(encoding="utf-8"))["per_network"]
old = json.loads((EX / "out" / "fieldlike_v16u9_v1.json").read_text(encoding="utf-8"))["per_variant"]["v16u9"]
bad = [(sd, k, old[sd][k], new[sd][k]) for sd in old for k in ("s1", "dS", "n_theis", "field_like") if old[sd][k] != new[sd][k]]
sig_same = json.loads((D / "signatures.json").read_text(encoding="utf-8")) == json.loads((EX / "out" / "gk9c_summary_v3_signatures.json").read_text(encoding="utf-8"))
print(json.dumps(dict(n_networks=len(old), mismatches=bad, signatures_identical=sig_same, verdict="REPRODUCED" if not bad and sig_same else "NOT REPRODUCED")))
sys.exit(0 if not bad and sig_same else 1)
