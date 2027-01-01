"""bottleneck_locations_v1.py (1 Jan 2027, DESCRIPTIVE): where the pair weakest links (bottlenecks) of out/pathmaps_v1 sit, and how far
they are from the stimulated (source) and responding intervals, before and after stimulation. Script of record for the numbers first
computed in an ad hoc cell on 31 Dec (Discussion draft, modelling v3 31 Dec section); code unchanged except paths, output folder and the
distance summary added from the second ad hoc cell.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B bottleneck_locations_v1.py
  -> out/bottleneck_locations_v1/table.csv (one row per pair weakest link) and summary.json (refused if they exist)"""
import sys, json, collections
from pathlib import Path
import numpy as np, pandas as pd
WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]; sys.path.insert(0, str(ROOT))
from paths import OUT  # noqa: E402
D = OUT / 'pathmaps_v1'; O = OUT / 'bottleneck_locations_v1'; O.mkdir(exist_ok=True)
assert not (O / 'table.csv').exists() and not (O / 'summary.json').exists(), 'outputs exist: never overwritten'
S = json.loads((D / 'summary.json').read_text(encoding='utf-8'))['per_network']
rows = []
for sd, per in S.items():
    z = np.load(D / f'paths_{sd}.npz', allow_pickle=False); si, sj, zone, nodes = z['seg_i'], z['seg_j'], z['zone'], z['nodes']
    wn = dict(zip([str(w) for w in z['well_names']], z['well_nodes']))
    for key, d in per.items():
        hs, st = key.split('_'); path = z[f'path_{hs}_{st}']; src = d['source']
        ps = np.flatnonzero(path); inc = collections.defaultdict(list)
        for s_ in ps: inc[si[s_]].append(s_); inc[sj[s_]].append(s_)
        for resp, b in d['bottlenecks'].items():
            s_ = b['seg']; zs = zone[s_]
            neigh = [t for n in (si[s_], sj[s_]) for t in inc[n] if t != s_]
            trans = any(zone[t] != zs for t in neigh)
            mid = 0.5 * (nodes[si[s_]] + nodes[sj[s_]]); dist = float(np.linalg.norm(mid[:2] - nodes[wn[src]][:2])) if src in wn else np.nan
            dres = float(np.linalg.norm(mid[:2] - nodes[wn[resp]][:2])) if resp in wn else np.nan
            rows.append(dict(seed=sd, hs=hs, state=st, src=src, resp=resp, seg=int(s_), logT=b['logT'], zone=b['zone'], transition=trans, d_src=dist, d_resp=dres))
R = pd.DataFrame(rows); R.to_csv(O / 'table.csv', index=False)
U = R.drop_duplicates(['seed', 'state', 'hs', 'seg']); out = dict(source='out/pathmaps_v1', descriptive=True, states={})
for st in ('before', 'after'):
    u = U[U.state == st]; r = R[R.state == st]
    out['states'][st] = dict(n_pairs=len(r), n_unique_segments=len(u), share_background=float((r.zone == 'background').mean()),
                             share_S1=float(r.zone.str.startswith('S1').mean()), share_S3=float(r.zone.str.startswith('S3').mean()),
                             share_transition=float(r.transition.mean()), d_src_q25_50_75=r.d_src.quantile([.25, .5, .75]).tolist(),
                             d_resp_q25_50_75=r.d_resp.quantile([.25, .5, .75]).tolist(), logT_median=float(r.logT.median()))
M = R.pivot_table(index=['seed', 'hs', 'resp'], columns='state', values='seg', aggfunc='first').dropna()
out['moved'] = dict(n=int((M.before != M.after).sum()), of=len(M))
b = R[R.state == 'before']
out['within_m_of_stimulated_interval'] = {str(r_): float((b.d_src <= r_).mean()) for r_ in (1.5, 3.0, 6.5)}
out['per_stimulation'] = dict(median_d_src={k: float(v) for k, v in b.groupby('hs').d_src.median().items()},
                              share_within_1p5m={k: float((g.d_src <= 1.5).mean()) for k, g in b.groupby('hs')})
with open(O / 'summary.json', 'x', encoding='utf-8') as h: json.dump(out, h, indent=1)
print(json.dumps(out, indent=1))
