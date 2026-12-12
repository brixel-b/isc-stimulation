"""Descriptive (post hoc, 12 Dec 2026): does the HS4 C4 fracture reach any packed test interval? C4 events = HS4 events of the viewer
catalogue with y < 102.5 m within 0.3 m of the plane dip-direction 38 / dip 37 at offset 79.96 m (the FLD3 / fig_fld3 definition).
For each packed interval (ISC_interval_coordinates): signed distance of its top and bottom to the C4 plane (crossing = sign change),
distance of the crossing point (or of the interval midpoint) to the nearest C4 event, and the nearest C4 event to the interval segment.
-> out/c4_checks/c4_geometry.csv / .json"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
FN = 'out/c4_checks/c4_geometry'; assert not os.path.exists(FN + '.json')
V = pd.read_csv('../../data/seismic_catalogue_viewer.csv'); V = V[V.hs == 'HS4']
dd, dp = np.radians(38), np.radians(37); n = np.array([np.sin(dp) * np.sin(dd), np.sin(dp) * np.cos(dd), np.cos(dp)]); off = 79.96
X = V[['x', 'y', 'z']].values; C4 = X[(V.y.values < 102.5) & (np.abs(X @ n - off) < 0.3)]
IC = pd.read_csv('../../data/ISC_interval_coordinates.csv'); rows = []
def segd(P, a, b):
    ab = b - a; t = np.clip(((P - a) @ ab) / max(ab @ ab, 1e-12), 0, 1); return np.linalg.norm(P - (a + t[:, None] * ab), axis=1)
for r in IC.itertuples():
    a = np.array([r.x_top, r.y_top, r.z_top], float); b = np.array([r.x_bot, r.y_bot, r.z_bot], float); sa, sb = a @ n - off, b @ n - off
    cross = sa * sb <= 0; pt = a + (sa / (sa - sb)) * (b - a) if cross and sa != sb else 0.5 * (a + b)
    rows.append(dict(interval=r.interval, d_top=float(sa), d_bot=float(sb), crosses_plane=bool(cross),
                     dist_crossing_or_mid_to_nearest_C4_event=float(np.min(np.linalg.norm(C4 - pt, axis=1))), nearest_C4_event_to_interval=float(np.min(segd(C4, a, b)))))
D = pd.DataFrame(rows).sort_values('nearest_C4_event_to_interval'); D.to_csv(FN + '.csv', index=False)
ext = dict(n_C4=len(C4), C4_bbox_min=C4.min(0).round(2).tolist(), C4_bbox_max=C4.max(0).round(2).tolist())
json.dump(dict(**ext, intervals=rows), open(FN + '.json', 'x'), indent=1); print(ext); print(D.head(8).round(2).to_string(index=False))
