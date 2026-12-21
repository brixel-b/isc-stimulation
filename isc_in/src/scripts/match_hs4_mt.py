"""Match HS4 moment tensors (FociMT, event IDs from the HS4 detection log) to the located catalogue in the GTS viewer.
Unique same-second matches calibrate MA vs log10(M0_rel); ambiguous seconds are resolved by the candidate whose MA best fits that line."""
import pandas as pd, numpy as np
c = pd.read_csv("data/seismic_catalogue_viewer.csv"); c = c[c.hs == "HS4"].reset_index(drop=True); c["t"] = pd.to_datetime(c.time_utc)
m = pd.read_csv("data/HS4_moment_tensors.csv"); m["t"] = pd.to_datetime(m.time)
m = m[[k for k in m.columns if k not in ("cat_idx","MA","Mr","x","y","z","t_min")]]
cands = [c.index[c.t == tt.floor("s")].tolist() for tt in m.t]
u = [i for i, cd in enumerate(cands) if len(cd) == 1]
b, a = np.polyfit(np.log10(m.M0_rel.values[u]), c.MA.values[[cands[i][0] for i in u]], 1)
pred = a + b*np.log10(m.M0_rel.values); sd = np.std(c.MA.values[[cands[i][0] for i in u]] - pred[u])
idx, conf, res = [], [], []
for i, cd in enumerate(cands):
    if not cd: cd = c.index[(c.t - m.t[i]).abs() <= pd.Timedelta("1.5s")].tolist()
    r = np.abs(c.MA.values[cd] - pred[i]); o = np.argsort(r)
    idx.append(cd[o[0]]); res.append(r[o[0]])
    conf.append("unique" if len(cd) == 1 else ("good" if (len(cd) > 1 and r[o[1]] - r[o[0]] > 2*sd and r[o[0]] < 2*sd) else "low"))
cc = c.loc[idx].reset_index(drop=True)
for k in ["MA", "Mr", "x", "y", "z", "t_min"]: m[k] = cc[k].values
m["match"] = conf; m["MA_resid"] = np.round(res, 3)
m.drop(columns="t").to_csv("data/HS4_moment_tensors.csv", index=False)
print(f"MA = {a:.2f} + {b:.2f} log10 M0_rel (n={len(u)}, sd={sd:.2f})"); print(m.match.value_counts().to_dict())
print("duplicate catalogue picks:", pd.Series(idx).duplicated().sum())
