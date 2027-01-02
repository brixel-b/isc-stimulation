"""check_verify_seq_v2 (2 Jan 2027): verify_seq_v2 on C0 against verify_seq_v1: metrics.csv and pathways_ref.csv identical; pathways.csv
identical except wp_bottleneck_med / wp_len_med, which may differ only in network 199 (where v1 took paths through closed segments).
usage: python3 -I -B check_verify_seq_v2.py <verify_seq_v2 C0 output folder>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
EX = Path(__file__).resolve().parents[2]; D = Path(sys.argv[1]); D = D if D.is_absolute() else EX / "out" / D; V1 = EX / "out" / "verify_seq_v1"
m = pd.read_csv(V1 / "metrics.csv").equals(pd.read_csv(D / "metrics.csv")); r = pd.read_csv(V1 / "pathways_ref.csv").equals(pd.read_csv(D / "pathways_ref.csv"))
a, b = pd.read_csv(V1 / "pathways.csv"), pd.read_csv(D / "pathways.csv"); cols = [c for c in a.columns if c not in ("wp_bottleneck_med", "wp_len_med")]
other = a[cols].equals(b[cols]); diff = ~np.isclose(a.wp_bottleneck_med, b.wp_bottleneck_med, equal_nan=True, rtol=0, atol=0) | ~np.isclose(a.wp_len_med, b.wp_len_med, equal_nan=True, rtol=0, atol=0)
only199 = bool(set(a.seed[diff]) <= {199}); res = dict(metrics=m, pathways_ref=r, pathways_other_columns=other, widest_path_diffs_only_in_199=only199, n_diff_rows=int(diff.sum()))
ok = m and r and other and only199; print(json.dumps(res), "REPRODUCED (as specified)" if ok else "NOT REPRODUCED"); sys.exit(0 if ok else 1)
