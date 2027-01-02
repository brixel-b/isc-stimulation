"""robust_cal_summary_v2 (2 Jan 2027; robust_cal_amend1.md, written AFTER the results were seen): v1 with one change, an absolute floor
ABS = 1e-12 in the C0-reproduction comparison (close, arr_close): two numbers agree if |a - b| <= max(REL * max(|a|, |b|), ABS). Readings,
criteria and everything else unchanged. Output out/robust_cal_v1_summary_v2/summary.json (v1 summary kept).
v1 docstring follows.
robust_cal_summary_v1.py (1 Jan 2027; robust_cal_prereg.md): registered readings of gk9c_summary_v3.py (unchanged code for the per-network
medians, the CONSISTENT / TOO SMALL / TOO LARGE readings and the local-gain contribution), applied to each calibration of
out/robust_cal_v1/calibrations.json, then the robustness criteria:
  R1 the reading of dT, dD and dDapp is the same at every calibration, for G2, K9o2 and GK9o2m;
  R2 median over networks of the G2 dT divided by the field 0.18 lies in [0.3, 0.7] at every calibration;
  R3 (as revised before registration, Bernard 1 Jan 23:20) at every calibration the same as at C0: whether the median over networks of dD
     is larger for K9o2 than for G2, and whether the local-gain contribution (GK9o2m - K9o2) is "added", for dT, dD and dDapp. (At C0 on
     v16u9: K9o2 dD > G2 dD; local contribution added for dT only.)
Also requires: every state's transient QC passed, and C0 reproduces out/scen_gk9_v29_link in all 9 networks (integers and strings exactly,
numbers within 1e-6 relative, since the run is on another machine; check_scen_v30.py checks exact equality on the same machine).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B robust_cal_summary_v1.py  -> out/robust_cal_v1/summary.json"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path.insert(0, str(ROOT))
from paths import OUT  # noqa: E402
R = OUT / 'robust_cal_v1'; FD = OUT / 'robust_cal_v1_summary_v2'; FD.mkdir(exist_ok=False); FN = FD / 'summary.json'; assert not FN.exists(), FN
CAL = json.loads((R / 'calibrations.json').read_text(encoding='utf-8'))['calibrations']
O = pd.read_csv(OUT / 'onset' / 'pairs.csv'); O = O[np.isfinite(O.dlog_ton)]; FO = [f"{a}>{b}" for a, b in zip(O.source, O.obs)]
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; STATES = ['G2', 'K9o2', 'GK9o2m']; FIELD = dict(dT=0.18, dS=-0.18, dD=0.35, dDapp=0.19)


def tag(c): return f"s{c['shift']:+.1f}_H{c['H']:g}_L{int(c['line'])}"


def readings(D):
    rows, qc_ok = [], True
    for sd in SEEDS:
        r = json.loads((D / 'v16u8' / f'r{sd}.json').read_text(encoding='utf-8')); p0 = r['states']['pre']
        qc_ok &= all(q['ok'] for v in r['qc']['transient'].values() for q in v)
        for k in STATES:   # as gk9c_summary_v3.py
            st = r['states'][k]; c = [p for p in p0 if 'logT' in p0[p] and 'logT' in st.get(p, {})]
            t = np.array([st[p]['logT'] - p0[p]['logT'] for p in c]); s = np.array([st[p]['logS'] - p0[p]['logS'] for p in c]); on = {}
            for p in FO:
                a, b = p0.get(p, {}).get('ton_on'), st.get(p, {}).get('ton_on')
                if a and b and np.isfinite(a) and np.isfinite(b) and a > 0 and b > 0 and not (a <= 20 and b <= 20): on[p] = np.log10(max(a, 20) / max(b, 20))
            rows.append(dict(seed=sd, state=k, dT=float(np.median(t)), dS=float(np.median(s)), dD=float(np.median(t - s)), dDapp=float(np.median(list(on.values()))) if on else np.nan))
    T = pd.DataFrame(rows); READ = {}
    for k in STATES:
        V = T[T.state == k]; READ[k] = {}
        for o in ('dT', 'dD', 'dDapp'):
            x = V[o].values.astype(float); x = x[np.isfinite(x)]; lo, hi = (float(np.percentile(x, 10)), float(np.percentile(x, 90))) if len(x) else (np.nan, np.nan)
            READ[k][o] = dict(median=float(np.median(x)) if len(x) else None, p10=lo, p90=hi, field=FIELD[o],
                              reading='CONSISTENT' if lo <= FIELD[o] <= hi else ('TOO SMALL' if FIELD[o] > hi else 'TOO LARGE'))
    LOCAL = {}
    for o in ('dT', 'dS', 'dD', 'dDapp'):
        a = T[T.state == 'GK9o2m'].set_index('seed')[o]; b = T[T.state == 'K9o2'].set_index('seed')[o]; d = (a - b).dropna()
        med = float(np.median(d)); same = int((np.sign(d) == np.sign(med)).sum()) if med != 0 else 0
        LOCAL[o] = dict(median_paired_diff=med, n=int(len(d)), n_same_sign=same, added=bool(abs(med) > 0.03 and same >= 8))
    return T, READ, LOCAL, bool(qc_ok)


ABS = 1e-12   # amendment 1 (robust_cal_amend1.md): absolute floor for near-zero quantities
REL = 1e-6   # C0 reproduction tolerance across machines (the stage-2 gate found up to 3.4e-8 relative between cloud and server)


def close(a, b):
    if isinstance(a, dict) and isinstance(b, dict): return set(a) == set(b) and all(close(a[k], b[k]) for k in a)
    if isinstance(a, list) and isinstance(b, list): return len(a) == len(b) and all(close(x, y) for x, y in zip(a, b))
    if isinstance(a, bool) or isinstance(b, bool) or isinstance(a, str) or isinstance(b, str) or a is None or b is None: return a == b
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        if not (np.isfinite(a) and np.isfinite(b)): return (np.isnan(a) and np.isnan(b)) or a == b
        return abs(a - b) <= max(REL * max(abs(a), abs(b)), ABS)
    return a == b


def arr_close(x, y):
    if x.shape != y.shape: return False
    if x.dtype.kind in 'fc': return bool(np.allclose(x, y, rtol=REL, atol=ABS, equal_nan=True))
    return bool(np.array_equal(x, y))


def reproduces_v29():
    A = OUT / 'scen_gk9_v29_link' / 'v16u8'; B = R / tag(CAL['C0']) / 'v16u8'; res = {}
    for sd in SEEDS:
        za, zb = np.load(A / f'seg_{sd}.npz', allow_pickle=False), np.load(B / f'seg_{sd}.npz', allow_pickle=False)
        ra, rb = (json.loads((d / f'r{sd}.json').read_text(encoding='utf-8')) for d in (A, B))
        res[sd] = bool(all(k in zb.files and arr_close(za[k], zb[k]) for k in za.files) and all(close(ra.get(k), rb.get(k)) for k in set(ra) | set(rb) if k not in ('cal', 'qc')))
    return res


out = dict(calibrations=CAL, per_calibration={}, criteria={})
for name, c in CAL.items():
    T, READ, LOCAL, qok = readings(R / tag(c))
    out['per_calibration'][name] = dict(cal=c, readings=READ, local_gain_contribution=LOCAL, qc_all_passed=qok,
                                        median_networks={k: {o: float(np.nanmedian(T[T.state == k][o])) for o in ('dT', 'dS', 'dD', 'dDapp')} for k in STATES})
PC = out['per_calibration']
r1 = {f'{k}|{o}': sorted({PC[n]['readings'][k][o]['reading'] for n in PC}) for k in STATES for o in ('dT', 'dD', 'dDapp')}
ratio = {n: PC[n]['median_networks']['G2']['dT'] / FIELD['dT'] for n in PC}


def sig(n):
    return dict(K9o2_dD_gt_G2=bool(PC[n]['median_networks']['K9o2']['dD'] > PC[n]['median_networks']['G2']['dD']),
                **{f'local_added_{o}': bool(PC[n]['local_gain_contribution'][o]['added']) for o in ('dT', 'dD', 'dDapp')})

out['criteria'] = dict(
    R1=dict(ok=all(len(v) == 1 for v in r1.values()), readings=r1),
    R2=dict(ok=all(0.3 <= v <= 0.7 for v in ratio.values()), G2_dT_over_field=ratio),
    R3=dict(ok=all(sig(n) == sig('C0') for n in PC), signature={n: sig(n) for n in PC},
            K9o2_minus_G2_dD={n: PC[n]['median_networks']['K9o2']['dD'] - PC[n]['median_networks']['G2']['dD'] for n in PC},
            local_added={n: {o: PC[n]['local_gain_contribution'][o]['added'] for o in ('dT', 'dD', 'dDapp')} for n in PC}))
out['qc_all_passed'] = all(PC[n]['qc_all_passed'] for n in PC)
out['C0_reproduces_v29'] = reproduces_v29()
ok = [k for k in ('R1', 'R2', 'R3') if out['criteria'][k]['ok']]
out['verdict'] = 'ROBUST' if len(ok) == 3 else 'NOT ROBUST: fails ' + ', '.join(k for k in ('R1', 'R2', 'R3') if k not in ok)
out['valid'] = bool(out['qc_all_passed'] and all(out['C0_reproduces_v29'].values()))
with open(FN, 'x', encoding='utf-8') as h: json.dump(out, h, indent=1, default=float)
print(json.dumps(dict(verdict=out['verdict'], valid=out['valid'], criteria=out['criteria'],
                      medians={n: PC[n]['median_networks'] for n in PC}), indent=1, default=float))
