"""Descriptive (13 Dec 2026; P2M pre-registration says RML samples give bands, no verdict): do the R2/R3/R5 patterns of the best fits
hold across the 40 RML states (networks 27, 31, 32, 33)? Reads frozen out/p2m/baseline_r*_rml_*.json; writes out/p2m_bands/rml_bands.json."""
import os, json, glob, numpy as np
OUT = 'out/p2m_bands/rml_bands.json'; assert not os.path.exists(OUT); os.makedirs(os.path.dirname(OUT), exist_ok=True)
HSI = {'HS2': 'inj1p1', 'HS3': 'inj1p2', 'HS5': 'inj1p3', 'HS4': 'inj1p4', 'HS8': 'inj1p5', 'HS1': 'inj2p1'}; S1 = ('HS2', 'HS3', 'HS8', 'HS1'); S3 = ('HS4', 'HS5')
R = [json.load(open(f)) for f in sorted(glob.glob('out/p2m/baseline_r*_rml_*.json'))]
med = lambda r, key, hs, f: np.median([f(r, h) for h in hs if (HSI[h] if key == 'M5' else h) in r[key]])
di = lambda r, h: r['M4'][h]['d_int']; rb = lambda r, h: r['M5'][HSI[h]]['r_b']
out = dict(n=len(R), R3_type=int(sum(med(r, 'M4', S1, di) < med(r, 'M4', S3, di) for r in R)),
           R5_type=int(sum(med(r, 'M5', S1, rb) < med(r, 'M5', S3, rb) for r in R)),
           R2_type=int(sum(np.median([v['share'] > v['null_p95'] for v in r['M3'].values()]) > 0.5 for r in R)),
           d_int={h: np.percentile([di(r, h) for r in R if h in r['M4']], [10, 50, 90]).round(2).tolist() for h in S1 + S3},
           r_b_median={h: round(float(np.median([rb(r, h) for r in R])), 1) for h in S1 + S3})
json.dump(out, open(OUT, 'x'), indent=1); print(out)
