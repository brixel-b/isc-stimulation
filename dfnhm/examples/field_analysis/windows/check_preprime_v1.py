"""check_preprime_v1.py (1 Jan 2027): preprime.build must reproduce the registered pre' states of v16u9 (out/scen_gk9_v29_link) at the
23 Dec calibration (+3.0, H 20 m, line source) for the 9 field-like networks: segment b and s to 1e-12 relative, interval conditioning
|dev| <= 1e-8 log. Writes out/preprime_check_v1.json (refused if it exists).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B check_preprime_v1.py"""
import os, sys, json
from pathlib import Path
import numpy as np
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT  # noqa: E402
ENS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
FN = OUT / 'preprime_check_v1.json'; assert not FN.exists(), FN
os.environ.update(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2', LINK_FILE=str(OUT / 'link_inj2p4_v1.json'))
CAL = json.loads((OUT / 'p2n' / 'v16u8_L160_noflow' / '2a_choice.json').read_text(encoding='utf-8'))
import p2n_core as C  # noqa: E402
import preprime  # noqa: E402
I = C.setup_env('v16u8', CAL, 160); res = {}
for sd in ENS:
    M = C.Model(I, sd); fw = M.fw
    z = np.load(OUT / 'scen_gk9_v29_link' / 'v16u8' / f'seg_{sd}.npz', allow_pickle=False)
    assert np.array_equal(z['seg_i'], np.asarray(fw.m.net.seg_i)) and np.array_equal(z['seg_j'], np.asarray(fw.m.net.seg_j))
    P = preprime.build(fw, CAL['M14_SHIFT'])
    rb = float(np.max(np.abs(P['b'] / z['b_pre'] - 1))); rs = float(np.max(np.abs(P['s'] / z['s_pre'] - 1)))
    res[sd] = dict(max_rel_b=rb, max_rel_s=rs, max_abs_dev_log=P['max_abs_dev'], n_intervals=len(P['cond']),
                   closed_length_share=P['closed_length_share'], ok=bool(rb <= 1e-12 and rs <= 1e-12 and P['max_abs_dev'] <= 1e-8))
    print(sd, res[sd], flush=True)
out = dict(cal=CAL, per_network=res, all_ok=all(v['ok'] for v in res.values()), n_cases=sum(v['n_intervals'] for v in res.values()))
with open(FN, 'x', encoding='utf-8') as h: json.dump(out, h, indent=1)
print('ALL OK' if out['all_ok'] else 'FAILED', out['n_cases'], 'interval cases')
