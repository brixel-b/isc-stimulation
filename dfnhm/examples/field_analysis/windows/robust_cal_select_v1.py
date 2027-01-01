"""robust_cal_select_v1.py (1 Jan 2027; robust_cal_prereg.md): the calibrations of the robustness test, by the registered rule, from the
stage-2 outputs (out/p2n_pp_v16u9_s2/2a_choice.json and 2a_summary.csv):
  C0 = +3.0 / H 20 / line 1 (reference);  C1 = the stage-2 choice (dropped if it equals C0);
  C2 = the best eligible stage-2 combination (no negative storage) whose H differs from C1's (from C0's if C1 is dropped).
Ties as registered: objective rounded to 1e-9, then line, shift, H ascending. Writes out/robust_cal_v1/calibrations.json (refused if it
exists) and prints one '--cal' string per line for the run commands.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B robust_cal_select_v1.py"""
import sys, json
from pathlib import Path
import pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path.insert(0, str(ROOT))
from paths import OUT  # noqa: E402
S2 = OUT / 'p2n_pp_v16u9_s2'; FN = OUT / 'robust_cal_v1' / 'calibrations.json'; FN.parent.mkdir(exist_ok=True); assert not FN.exists(), FN
ch = json.loads((S2 / '2a_choice.json').read_text(encoding='utf-8'))
g = pd.read_csv(S2 / '2a_summary.csv', encoding='utf-8')
g = g[~g['negative_storage'].astype(str).str.lower().isin(['true', '1'])].copy()
g['obj_r'] = g['obj'].round(9); g = g.sort_values(['obj_r', 'line', 'shift', 'H']).reset_index(drop=True)
C0 = dict(shift=3.0, H=20.0, line=1); C1 = dict(shift=float(ch['M14_SHIFT']), H=float(ch['H']), line=int(ch['LINE']))
cal = dict(C0=C0)
if C1 != C0: cal['C1'] = C1
ref = cal.get('C1', C0); c2 = g[g['H'] != ref['H']].iloc[0]; cal['C2'] = dict(shift=float(c2['shift']), H=float(c2['H']), line=int(c2['line']))
objs = {k: float(g[(g['shift'] == v['shift']) & (g['H'] == v['H']) & (g['line'] == v['line'])]['obj'].iloc[0]) for k, v in cal.items()}
with open(FN, 'x', encoding='utf-8') as h: json.dump(dict(calibrations=cal, stage2_objective=objs, source=str(S2), rule='robust_cal_prereg.md'), h, indent=1)
for k, v in cal.items(): print(f"{v['shift']},{v['H']:g},{v['line']}")
