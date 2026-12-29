"""allev (29 Dec 2026): all events of the viewer catalogue (isc_in/src/data/seismic_catalogue_viewer.csv, 4342 events) in model-plane
coordinates: site_geom.json projection (in-plane (u2, -u1)) plus the model SHIFT taken from the model's own interval positions (Zm.XY).
Replaces the near-section subset Z.EV (events within ~3 m of the 2D section) in the seis3 'allev' reruns. by_hs=True returns a dict per HS."""
import os, json, numpy as np, pandas as pd
_R = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", ".."))
def all_events(Zm, by_hs=False, max_off=None):
    G = json.load(open(os.path.join(_R, "dfnhm", "field", "site_geom.json"), encoding="utf-8")); c0, V = np.array(G["c0"]), np.array(G["Vt"])
    C = pd.read_csv(os.path.join(_R, "isc_in", "src", "data", "seismic_catalogue_viewer.csv")); P = C[["x", "y", "z"]].values - c0; U = P @ V[:2].T
    sh = np.array([np.asarray(Zm.XY[k]) - np.asarray(G["intervals"][k]) for k in G["intervals"] if k in Zm.XY]); assert np.ptp(sh, axis=0).max() < 1e-9
    xy = np.c_[U[:, 1], -U[:, 0]] + sh[0]; keep = np.ones(len(C), bool) if max_off is None else np.abs(P @ V[2]) <= max_off
    return {h: xy[keep & (C.hs.values == h)] for h in C.hs.unique()} if by_hs else xy[keep]
