"""fieldlike_v2 (2 Jan 2027; audit_c1_v1 A1): the field-like criterion of fieldlike_v16u9_v1 (ensemble_e1_summary rule, s1 > 0.02 and
dS < -0.02 on state K9o2; s1 from scen_sig_v3, dS = median logS change K9o2 - pre over pairs with Theis fits in both), with the
calibration, states and output as arguments, every network kept and flagged, and the margins stored (s1 - 0.02, -0.02 - dS; both > 0
means field-like). Rule and code unchanged; must reproduce out/fieldlike_v16u9_v1.json (v16u9) exactly on the C0 states.
usage (from dfnhm/examples/field_analysis/windows):
  python3 -I -B fieldlike_v2.py --cal-file p2n/v16u8_L160_noflow/2a_choice.json --states scen_gk9_v29_link --out fieldlike_v2_c0
  python3 -I -B fieldlike_v2.py --cal-file p2n_pp_v16u9_s2/2a_choice.json --states robust_cal_v1/s+3.5_H20_L1 --out fieldlike_v2_c1
-> <out>/fieldlike.json (+ signatures.json written by scen_sig_v3)"""
import argparse, json, subprocess, sys
from pathlib import Path
import numpy as np
WD = Path(__file__).resolve().parent; sys.path.insert(0, str(WD))
import rebuild_io_v1 as RIO
A = argparse.ArgumentParser(); RIO.add_args(A, need_fieldlike=False); a = A.parse_args(); ctx = RIO.Context(a)
S1_BAR, DS_BAR = 0.02, -0.02
sigf = ctx.out / "signatures.json"
r = subprocess.run([sys.executable, "-I", "-B", str(WD / "scen_sig_v3.py"), str(ctx.states), ctx.model, str(sigf)], cwd=str(RIO.EX),
                   capture_output=True, text=True, timeout=1800)
assert r.returncode == 0, r.stderr[-2000:]
SG = json.loads(sigf.read_text(encoding="utf-8")); res = {}
for sd in ctx.networks:
    R = json.loads((ctx.sdir / f"r{sd}.json").read_text(encoding="utf-8")); pre, st = R["states"]["pre"], R["states"]["K9o2"]
    c = [p for p in pre if "logS" in pre[p] and "logS" in st.get(p, {})]; dS = float(np.median([st[p]["logS"] - pre[p]["logS"] for p in c])) if c else None
    s1 = SG[str(sd)]["K9o2"]["s1"]
    fl = bool(s1 is not None and dS is not None and s1 > S1_BAR and dS < DS_BAR)
    res[str(sd)] = dict(s1=s1, dS=dS, n_theis=len(c), n_s1=SG[str(sd)]["K9o2"]["n1"], field_like=fl,
                        margin_s1=(s1 - S1_BAR) if s1 is not None else None, margin_dS=(DS_BAR - dS) if dS is not None else None)
out = dict(rule="s1 > 0.02 and dS < -0.02 on K9o2 (fieldlike_v16u9_v1, unchanged)", cal=ctx.cal, states=str(ctx.states), per_network=res,
           field_like=[int(k) for k, v in res.items() if v["field_like"]], n_field_like=int(sum(v["field_like"] for v in res.values())),
           record=ctx.record(extra_inputs=[ctx.sdir / f"r{sd}.json" for sd in ctx.networks] + [sigf]))
(ctx.out / "fieldlike.json").open("x", encoding="utf-8").write(json.dumps(out, indent=1, default=float))
print(json.dumps({k: out[k] for k in ("cal", "field_like", "n_field_like")}), json.dumps({k: (round(v["s1"], 4), round(v["dS"], 4), v["field_like"]) for k, v in res.items()}))
