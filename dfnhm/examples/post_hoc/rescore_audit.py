"""POST HOC, DESCRIPTIVE (approved by Bernard 15 Dec 2026 12:28, after the independent audit). No rerun: rescoring of frozen outputs
out/p3_{mb,v15}. (1) attribution: outright wins (unique maximum LOO > 0), ties, no attribution (max LOO <= 0); (2) P4 S1 share over states with
a positive LOO only; (3) A4 s6 relabelled 'HS2 excluded from ranking' (same rescoring without HS2); (4) test (ii) with one field source
(v12 usable pairs) and model pairs restricted to existing pairs (dp_end >= 0.03 pre and post). Output figures_out/post_hoc_rescore_audit.json."""
import os, json, glob, numpy as np, pandas as pd
H = os.path.dirname(os.path.abspath(__file__)); EX = os.path.dirname(H); os.chdir(EX)
SUM = 'figures_out/post_hoc_rescore_audit.json'; assert not os.path.exists(SUM)
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']; S1HS = ['HS2', 'HS3', 'HS8', 'HS1']; TOL = 1e-9
L = lambda p: json.load(open(p))
V = pd.read_csv('../../data/cri_paired_D_v12.csv'); V = V[V.usable & np.isfinite(V.D0) & np.isfinite(V.D1)]
F12 = float(np.median(np.log10(V.D1 / V.D0))); usable = {f'{a}>{b}' for a, b in zip(V.source, V.obs)}
FC = pd.read_csv('out/field_window_check/refit.csv'); FC = FC[FC.usable & np.isfinite(FC.dlogD_common)]; FCOM = float(np.median(FC.dlogD_common))
def attrib(R, hs):
    out = dict(outright={h: 0 for h in hs}, ties=0, no_attribution=0, n=len(R))
    for r in R:
        v = {h: r['loo'][h] for h in hs}; m = max(v.values())
        if m <= TOL: out['no_attribution'] += 1; continue
        w = [h for h in hs if v[h] >= m - TOL]
        if len(w) == 1: out['outright'][w[0]] += 1
        else: out['ties'] += 1
    out['outright_frac'] = {h: out['outright'][h] / len(R) for h in hs}; return out
res = {}
for M in ('mb', 'v15'):
    O = f'out/p3_{M}'; res[M] = {}
    for var in ('A', 'B'):
        R = [L(f) for f in sorted(glob.glob(f'{O}/loo_r*_{var}.json'))]
        a = attrib(R, ORDER); a2 = attrib(R, [h for h in ORDER if h != 'HS2'])
        pos = [r for r in R if sum(max(x, 0) for x in r['loo'].values()) > TOL]
        share = [sum(max(r['loo'][h], 0) for h in S1HS) / sum(max(x, 0) for x in r['loo'].values()) for r in pos]
        res[M][var] = dict(attribution=a, attribution_HS2_excluded_from_ranking=a2,
                           P4_S1_share_positive_states=dict(n=len(pos), median=float(np.median(share)) if share else None))
    dom = [h for h in ORDER if res[M]['A']['attribution']['outright_frac'][h] >= 0.8 and res[M]['B']['attribution']['outright_frac'][h] >= 0.8]
    res[M]['most_important_outright'] = dom[0] if dom else 'not resolved'
    for var in ('A', 'B'):
        R = [r for r in (L(f) for f in sorted(glob.glob(f'{O}/field_r*_{var}.json'))) if r.get('representable', True)]
        ex, exu = [], []
        for r in R:
            pp = [p for p in r['logD_pre'] if p in r['logD_post'] and r['dp_end_pre'].get(p, 0) >= 0.03 and r['dp_end_post'].get(p, 0) >= 0.03]
            d = [r['logD_post'][p] - r['logD_pre'][p] for p in pp]; du = [r['logD_post'][p] - r['logD_pre'][p] for p in pp if p in usable]
            ex.append(float(np.nanmedian(d)) if d else np.nan); exu.append(float(np.nanmedian(du)) if du else np.nan)
        q = lambda x: np.nanpercentile(x, [10, 50, 90]).tolist()
        res[M][var]['test_ii'] = dict(field_v12_orig_windows=F12, field_v12_common_windows=FCOM, model_existing_p10_p50_p90=q(ex),
                                     model_existing_v12usable_p10_p50_p90=q(exu),
                                     inside_orig=bool(q(ex)[0] <= F12 <= q(ex)[2]), inside_common=bool(q(ex)[0] <= FCOM <= q(ex)[2]))
json.dump(res, open(SUM, 'x'), indent=1); print(json.dumps(res, indent=1))
