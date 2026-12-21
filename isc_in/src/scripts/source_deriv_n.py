import numpy as np, pandas as pd
c = np.load("data/source_interval_curves.npy", allow_pickle=True).item(); o = pd.read_csv("data/source_interval_grf.csv").set_index("source")
rows = []
for src in ["inj1p1","inj1p2","inj1p4","inj1p5","inj2p4"]:
    w = o.loc[src, "window_s"]; r = {"source": src, "window_s": w}
    for ph in ["pre","post"]:
        t, s, d, x = c[(src, ph)]
        for lab, (a, b) in {"mid": (w/100, w/3), "late": (w/10, w)}.items():
            k = (t >= a) & (t <= b) & (d > 0); v = np.polyfit(np.log(t[k]), np.log(d[k]), 1)[0]; r[f"n_{lab}_{ph}"] = 2 - 2*v
        r[f"dp_end_kPa_{ph}"] = s[-1]/0.102
    rows.append(r)
q = pd.DataFrame(rows); q.to_csv("data/source_interval_deriv_n.csv", index=False); print(q.round(2).to_string(index=False))
