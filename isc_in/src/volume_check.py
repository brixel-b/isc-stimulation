import numpy as np, pandas as pd, glob, os, re
d = pd.read_excel("data/pre_jan2017.xlsx", sheet_name="preHs_results", header=None)
r = d.index[d.iloc[:, 1] == "test_id"][0]; d.columns = d.iloc[r]; d = d.iloc[r+2:]; d = d[d.test_id.notna()]
wb = {}
for _, row in d.iterrows():
    tid = str(row.test_id).lower(); m = re.match(r"pt_(inj|prp|sbh)(\d)(\d)_(\d)", tid)
    if m: tid = f"pt_{m[1]}{m[2]}p{m[3]}_{m[4]}"
    wb[tid] = dict(Vsi=float(row.Vsi), dp=float(row.dp), logT=float(row.logT))
rows = []
for p in sorted(glob.glob("data/pre_q/q_pt_*.txt")):
    tid = os.path.basename(p)[2:-4]
    a = np.genfromtxt(p); a = a[~np.isnan(a[:, :2]).any(1)]; t, q = a[:, 0], a[:, 1]
    base = np.median(q[q < np.percentile(q, 50)])
    on = q > base + 20; idx = np.where(on)[0]
    if len(idx) == 0: rows.append(dict(test=tid, npulses=0)); continue
    groups = [g for g in np.split(idx, np.where(np.diff(idx) > 3)[0] + 1) if len(g) >= 2]
    ints = []
    for g in groups:
        a0, b0 = max(g[0]-2, 0), min(g[-1]+2, len(q)-1)
        ints.append(np.trapezoid(q[a0:b0+1]-base, t[a0:b0+1]))
    ints = np.array(ints)
    rows.append(dict(test=tid, npulses=len(ints), base=round(base, 2),
                     I_main=ints.max(), I_all=ints.sum(), peak=q.max(),
                     dur=t[groups[int(ints.argmax())][-1]]-t[groups[int(ints.argmax())][0]],
                     Vsi_wb_mL=wb[tid]["Vsi"]*1e6 if tid in wb else np.nan, in_wb=tid in wb))
o = pd.DataFrame(rows)
ok = o.in_wb & (o.npulses > 0)
fac = np.median(o.I_main[ok] / o.Vsi_wb_mL[ok]); o["V_flow_mL"] = o.I_main / fac
o["dlogV"] = np.log10(o.V_flow_mL / o.Vsi_wb_mL)
print(f"factor = {fac:.2f} units*s per mL  ->  1 unit = {1/fac:.4f} mL/s")
pd.set_option("display.width", 200)
print(o.round(3).to_string(index=False))
print("\nworkbook tests without a flow file:", sorted(set(wb) - set(o.test)))
o.to_csv("data/pre_injected_volume_check.csv", index=False)
