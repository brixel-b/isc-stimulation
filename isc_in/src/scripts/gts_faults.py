import json, base64, numpy as np
def _arr(v):
    if isinstance(v, dict) and "bdata" in v:
        a = np.frombuffer(base64.b64decode(v["bdata"]), dtype=np.dtype(v["dtype"])).astype(float)
        return a.reshape(v["shape"]) if "shape" in v and isinstance(v["shape"], (list, tuple)) else (a.reshape([int(x) for x in str(v["shape"]).split(",")]) if "shape" in v else a)
    return np.array(v, dtype=float)
def faults(path="data/viewer/gts.html"):
    h = open(path).read(); s = h[h.index("Plotly.newPlot"):]; data, _ = json.JSONDecoder().raw_decode(s[s.index("["):])
    out = {}
    for t in data:
        nm = t.get("name", "")
        if nm.endswith("fault zone"):
            P = np.c_[_arr(t["x"]).ravel(), _arr(t["y"]).ravel(), _arr(t["z"]).ravel()]; out[nm.split()[0]] = P[np.isfinite(P).all(1)]
    return out
def plane(P):
    c = P.mean(0); _, _, V = np.linalg.svd(P - c); n = V[2]; n = n if n[2] > 0 else -n
    return c, n, np.degrees(np.arctan2(n[0], n[1])) % 360, np.degrees(np.arccos(n[2]))
if __name__ == "__main__":
    for k, P in faults().items():
        c, n, dd, dip = plane(P); print(k, len(P), c.round(1), "%.0f/%.0f" % (dd, dip))
