"""Extract borehole traces, packer intervals and tunnel meshes from the GTS viewer HTML."""
import json, base64, numpy as np
def load(path="data/viewer/gts.html"):
    s = open(path, encoding="utf-8").read(); i = s.find("Plotly.newPlot("); j = s.find("[", i)
    data, _ = json.JSONDecoder().raw_decode(s[j:])
    arr = lambda v: np.frombuffer(base64.b64decode(v["bdata"]), dtype=v["dtype"]).astype(float) if isinstance(v, dict) else np.asarray(v, float)
    bh, tun, pk = {}, [], []
    for t in data:
        n = t.get("name", "")
        if t.get("type") == "scatter3d" and t.get("mode") == "lines" and n in ("INJ1","INJ2","PRP1","PRP2","PRP3","SBH4","FBS1","FBS2","FBS3","SBH1","SBH3"):
            bh.setdefault(n, np.c_[arr(t["x"]), arr(t["y"]), arr(t["z"])])
        if t.get("type") == "mesh3d" and n == "Tunnels & caverns":
            tun.append(dict(v=np.c_[arr(t["x"]), arr(t["y"]), arr(t["z"])], i=arr(t["i"]).astype(int), j=arr(t["j"]).astype(int), k=arr(t["k"]).astype(int),
                            label=str(t.get("hovertext", t.get("text", "")))[:60]))
        if t.get("type") == "mesh3d" and "packer" in n:
            pk.append(dict(v=np.c_[arr(t["x"]), arr(t["y"]), arr(t["z"])], label=str(t.get("hovertext", t.get("text", "")))[:80], name=n))
    return bh, tun, pk
if __name__ == "__main__":
    bh, tun, pk = load()
    for k, v in bh.items(): print(k, v[0].round(1), v[-1].round(1))
    for t in tun: print("tunnel", t["label"], t["v"].min(0).round(1), t["v"].max(0).round(1))
    for p in pk[:3]: print("packer", p["label"])
