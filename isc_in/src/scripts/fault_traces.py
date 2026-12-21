"""Intersections of the S1/S3 fault surfaces (GTS viewer) with the plane that best fits the INJ/PRP boreholes,
returned in the 2D coordinates of the connectivity-map projection."""
import json, base64, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def fault_surfaces(path="data/viewer/gts.html"):
    s = open(path, encoding="utf-8").read(); i = s.find("Plotly.newPlot("); j = s.find("[", i); data, _ = json.JSONDecoder().raw_decode(s[j:])
    arr = lambda v: np.frombuffer(base64.b64decode(v["bdata"]), dtype=v["dtype"]).astype(float) if isinstance(v, dict) else np.asarray(v, float)
    out = {}
    for t in data:
        n = t.get("name", "")
        if n.endswith("fault zone") and t["type"] == "surface":
            sh = tuple(int(k) for k in t["z"]["shape"].split(","))
            out[n.split()[0]] = np.stack([arr(t["x"]).reshape(sh), arr(t["y"]).reshape(sh), arr(t["z"]).reshape(sh)], -1)
    return out
def traces(c0, Vt):
    res = {}
    for name, G in fault_surfaces().items():
        d = (G - c0) @ Vt[2]                                  # signed distance to the borehole plane
        cs = plt.contour(np.arange(d.shape[1]), np.arange(d.shape[0]), d, levels=[0.0]); plt.close()
        lines = []
        for seg in cs.allsegs[0]:
            jj, ii = seg[:, 0], seg[:, 1]
            j0, i0 = np.floor(jj).astype(int).clip(0, d.shape[1]-2), np.floor(ii).astype(int).clip(0, d.shape[0]-2)
            fj, fi = (jj - j0)[:, None], (ii - i0)[:, None]
            P = (G[i0, j0]*(1-fi)*(1-fj) + G[i0+1, j0]*fi*(1-fj) + G[i0, j0+1]*(1-fi)*fj + G[i0+1, j0+1]*fi*fj)
            lines.append(np.c_[(P - c0) @ Vt[1], -(P - c0) @ Vt[0]])
        res[name] = lines
    return res
