"""check_verify_transient_v2 (2 Jan 2027): verify_transient_v2 at C0 (networks 27,199,218,247) must give metrics.csv and per_interval.csv
identical to out/verify_transient_v1 (exact DataFrame equality). usage: python3 -I -B check_verify_transient_v2.py <out dir name>"""
import os, sys, json, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); A, B = os.path.join(EX, "out", "verify_transient_v1"), os.path.join(EX, "out", sys.argv[1])
r = {f: pd.read_csv(os.path.join(A, f)).equals(pd.read_csv(os.path.join(B, f))) for f in ("metrics.csv", "per_interval.csv")}
print(json.dumps(r), "REPRODUCED" if all(r.values()) else "DIFFERS"); sys.exit(0 if all(r.values()) else 1)
