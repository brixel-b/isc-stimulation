"""Descriptive (13 Dec 2026, agreed with Bernard after the run was pre-registered; not part of the P2M readings):
does the admissibility selection (<= 2 fitted pairs without response at the prior centre) bias the geometric p/pc?
Geometric p/pc (P2M M1 definition, geometry only) for all 15 candidate seeds tested by the selection (27-41): 10 admissible, 5 rejected."""
import os, json, numpy as np
import p2m_metrics as PM
OUT = 'out/p2m_selection/ppc_selection.json'; assert not os.path.exists(OUT)
ADM = json.load(open('out/p2_baseline/select.json'))['admissible']; PM.setup_env()
res = {}
for sd in range(27, 42):
    fw = PM.forward(sd); res[sd] = dict(p_pc=fw.geo_ppc, admissible=sd in ADM); print(sd, res[sd], flush=True)
a = [v['p_pc'] for v in res.values() if v['admissible']]; r = [v['p_pc'] for v in res.values() if not v['admissible']]
summ = dict(admissible_median=float(np.median(a)), admissible_range=[float(min(a)), float(max(a))], rejected_median=float(np.median(r)),
            rejected_range=[float(min(r)), float(max(r))], all_median=float(np.median(a + r)), n_adm=len(a), n_rej=len(r))
json.dump(dict(per_seed=res, summary=summ), open(OUT, 'w'), indent=1); print(summ)
