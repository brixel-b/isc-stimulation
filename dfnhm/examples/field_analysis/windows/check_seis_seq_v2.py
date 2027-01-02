"""check_seis_seq_v2 (2 Jan 2027): seis_seq_v2 on C0 (networks 27, 218, 199) must reproduce seis_seq_v16u9_v1's steps.csv and bridges.csv.
usage: python3 -I -B check_seis_seq_v2.py <seis_seq_v2 C0 output folder>"""
import sys, json
from pathlib import Path
import pandas as pd
EX = Path(__file__).resolve().parents[2]; D = Path(sys.argv[1]); D = D if D.is_absolute() else EX / "out" / D; V1 = EX / "out" / "seis_seq_v16u9_v1"; res = {}
for f in ("steps.csv", "bridges.csv"):
    a, b = pd.read_csv(V1 / f), pd.read_csv(D / f); res[f] = bool(a.shape == b.shape and a.equals(b))
print(json.dumps(res), "REPRODUCED" if all(res.values()) else "NOT REPRODUCED"); sys.exit(0 if all(res.values()) else 1)
