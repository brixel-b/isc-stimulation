"""check_scen_v30.py (1 Jan 2027; robust_cal_prereg.md step 2): scen_v30 at --cal 3.0,20,1 must reproduce scen_v29 (out/scen_gk9_v29_link)
exactly: every array of seg_<seed>.npz, and every state's per-pair features, gains and opened lengths in r<seed>.json (the 'cal' and 'qc'
blocks are excluded: cal now records its source, qc holds run-specific settings).
usage (from dfnhm/examples/field_analysis/windows):
  LINK_FILE=<abs>/out/link_inj2p4_v1.json K9_BUDGET=5 python3 -I -B scen_v30.py v16u8 --cal 3.0,20,1 --seeds 27 --np 1 --out <abs>/dfnhm/examples/out/robust_cal_check_v1   (absolute: setup_env changes the working folder)
  python3 -I -B check_scen_v30.py 27      -> out/robust_cal_check_v1/check_27.json (refused if it exists)"""
import sys, json
from pathlib import Path
import numpy as np
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path.insert(0, str(ROOT))
from paths import OUT  # noqa: E402
sd = int(sys.argv[1]); A = OUT / 'scen_gk9_v29_link' / 'v16u8'; B = OUT / 'robust_cal_check_v1' / 'v16u8'
FN = OUT / 'robust_cal_check_v1' / f'check_{sd}.json'; assert not FN.exists(), FN
za, zb = np.load(A / f'seg_{sd}.npz', allow_pickle=False), np.load(B / f'seg_{sd}.npz', allow_pickle=False)
npz = {k: bool(k in zb.files and za[k].shape == zb[k].shape and np.array_equal(za[k], zb[k])) for k in za.files}
ra, rb = (json.loads((d / f'r{sd}.json').read_text(encoding='utf-8')) for d in (A, B))
skip = {'cal', 'qc'}; diff = [k for k in sorted(set(ra) | set(rb)) if k not in skip and ra.get(k) != rb.get(k)]
out = dict(seed=sd, npz_all_equal=all(npz.values()), npz_keys_not_equal=[k for k, v in npz.items() if not v], extra_npz_keys=sorted(set(zb.files) - set(za.files)),
           json_keys_differing=diff, cal_v30=rb.get('cal'), ok=bool(all(npz.values()) and not diff))
with open(FN, 'x', encoding='utf-8') as h: json.dump(out, h, indent=1)
print(json.dumps(out, indent=1)); print('REPRODUCED' if out['ok'] else 'NOT REPRODUCED')
