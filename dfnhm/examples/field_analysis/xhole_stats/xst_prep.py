"""XST step 0: write the 23 paired changes (log10 after - log10 before) to out/xst/pairs.csv. usage: python3 xst_prep.py <repo root>"""
import sys, os, numpy as np, pandas as pd
R = sys.argv[1]; O = f"{R}/out/xst"; os.makedirs(O, exist_ok=True); assert not os.path.exists(f"{O}/pairs.csv")
V = pd.read_csv(f"{R}/data/cri_paired_D_v12.csv"); V = V[V.usable].reset_index(drop=True)
V = V.merge(pd.read_csv(f"{R}/data/cri_paired_D.csv")[["source", "obs", "tc_pre", "tc_post"]], on=["source", "obs"], how="left")
out = V[["source", "obs", "r"]].copy()
for p, a, b in (("T", "T0", "T1"), ("S", "S0", "S1"), ("D", "D0", "D1"), ("tc", "tc_pre", "tc_post")):
    out[f"pre_{p}"] = np.log10(V[a]); out[f"post_{p}"] = np.log10(V[b]); out[f"d_{p}"] = out[f"post_{p}"] - out[f"pre_{p}"]
assert len(out) == 23 and out.notna().all().all(); out.to_csv(f"{O}/pairs.csv", index=False); print("pairs.csv", out.shape)
