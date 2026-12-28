"""Decompose the gains of record (gains_prepost_v1, 'all') into the change of Vs*Ceff (compliance x volume) and of the pulse time t0,
and list post tests that have no match in the audited post test inventory (post_volume_check_v1). Writes one new JSON."""
import sys, json, numpy as np, pandas as pd
OUT = '/home/claude/audit_clone_20261228/dfnhm/examples/out/'
a = pd.read_csv(OUT + 'pre_pt_v1.csv'); b = pd.read_csv(OUT + 'post_pt_all_v4.csv'); g = pd.read_csv(OUT + 'gains_prepost_v1.csv'); g = g[g.selection == 'all'].set_index('interval')
for d in (a, b): d['lvc'] = np.log10(d.vs * d.ceff); d['lt0'] = np.log10(d.t0_s)
A, B = a.groupby('interval')[['lvc', 'lt0', 'logT_fit']].mean(), b.groupby('interval')[['lvc', 'lt0', 'logT_fit']].mean()
res = {}
for iv in A.index:
    res[iv] = dict(G=float(g.loc[iv, 'G']), dlog_VsCeff=float(B.loc[iv, 'lvc'] - A.loc[iv, 'lvc']), minus_dlog_t0=float(-(B.loc[iv, 'lt0'] - A.loc[iv, 'lt0'])),
                   Vs_pre=float(a[a.interval == iv].vs.iloc[0]), Vs_post=float(b[b.interval == iv].vs.iloc[0]),
                   Ceff_pre_range=[float(a[a.interval == iv].ceff.min()), float(a[a.interval == iv].ceff.max())], Ceff_post_range=[float(b[b.interval == iv].ceff.min()), float(b[b.interval == iv].ceff.max())],
                   dp0_pre_kPa=[float(x) for x in a[a.interval == iv].dp0_kPa], dp0_post_kPa=[float(x) for x in b[b.interval == iv].dp0_kPa],
                   post_tests_at_edge_or_alpha_bound=[t for t, e, ab in zip(b[b.interval == iv].test, b[b.interval == iv].at_edge, b[b.interval == iv].alpha_at_bound) if e or ab])
x = g.logT0.values; G = g.G.values; Gt = np.array([res[iv]['minus_dlog_t0'] for iv in g.index])
res['slope_G'] = float(np.polyfit(x, G, 1)[0]); res['slope_G_if_VsCeff_unchanged'] = float(np.polyfit(x, Gt, 1)[0])
V = pd.read_csv(OUT + 'post_volume_check_v1.csv'); matched = set(V.hytool_test.dropna())
res['post_tests_not_in_audited_inventory'] = sorted(set(b.test) - matched)
json.dump(res, open(sys.argv[1], 'x', encoding='utf-8'), indent=1); print(json.dumps(res, indent=1)[:3000])
