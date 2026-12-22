"""Cut the logged post-stimulation constant-rate tests with no raw record whose SOURCE is a PRP or SBH interval, from Bernard's continuous
log posths_mon.txt (5-20 Mar 2017, PRP1-3 and SBH4 intervals, unfiltered columns; 1 Hz). Same rules as cut_pre.py: start = source pressure
onset near the flow-log time (BK_file_ID), end = source shut-in (drop > max(1 kPa, 10 % of dp)) or next logged test minus 60 s.
Validated: 6 existing post monitoring records are reproduced exactly (0.0 kPa) when cut at their start times."""
import os, numpy as np, pandas as pd
d = pd.read_pickle(os.environ.get("POSTHS_PKL", "/home/claude/audit_work/prehs/posths_mon_clean.pkl")); C = list(d.columns)
DS = d.rolling(31, center=True, min_periods=1).median()   # detection only on a 31 s running median (sensor noise 0.6-1.1 kPa); records are cut from the raw values
def onset(col, t_ref, pre=300, look=600, k=5, floor=0.3, hold=10):
    b = DS.loc[t_ref - pd.Timedelta(seconds=pre): t_ref - pd.Timedelta(seconds=60), col]; base, sd = b.median(), b.diff().std() / np.sqrt(2)
    w = DS.loc[t_ref - pd.Timedelta(seconds=60): t_ref + pd.Timedelta(seconds=look), col]; run = ((w - base > max(k * sd, floor)).astype(int).rolling(hold).sum() == hold)
    if not run.any(): return None
    i = w.index.get_loc(run.idxmax()) - hold + 1; return w.index[max(i - 1, 0)]
INV = pd.read_csv("/mnt/user-data/uploads/9ef2f4e9-ISC_hydraulic_tests_post_stimulation.csv", dtype={"BK_file_ID": str}); INV["t_log"] = pd.to_datetime(INV.date + " " + INV.start.fillna("00:00"))
ok = lambda x: isinstance(x, str) and x.strip().isdigit() and len(x.strip()) == 6
INV["t_bk"] = pd.to_datetime([f"{r.date} {r.BK_file_ID[:2]}:{r.BK_file_ID[2:4]}:{r.BK_file_ID[4:]}" if ok(r.BK_file_ID) else None for r in INV.itertuples()], errors="coerce")  # invalid IDs (e.g. 085869) -> NaT
ALL = INV.sort_values("t_log"); OUT = "/home/claude/audit_work/prehs/cut_post"; os.makedirs(OUT, exist_ok=True); rows = []
T = INV[INV.test_type.fillna("").str.contains("CRI") & INV.analysis_file.isna()]
for r in T.itertuples():
    col = r.interval.replace(".", "_").replace("SBH4_1", "SBH4_P1")
    if col not in C: continue
    ref = r.t_bk if pd.notna(r.t_bk) else r.t_log; flags = [] if pd.notna(r.t_bk) else ["no flow-log time"]
    t0 = onset(col, ref); 
    if t0 is None: t0 = ref; flags.append("no clear onset (start = flow-log time)")
    nxt = ALL[ALL.t_log > r.t_log + pd.Timedelta(minutes=1)].t_log.min(); w = DS.loc[t0 + pd.Timedelta(seconds=30): nxt, col]
    drop = w - w.rolling(30, min_periods=1).max(); dp_ = w - DS.loc[t0, col]; cut = w.index[(drop < -np.maximum(1.0, 0.10 * dp_.abs())).values]
    t1 = cut[0] if len(cut) else nxt - pd.Timedelta(seconds=60)
    if not len(cut): flags.append("no shut-in found: next test")
    s = d.loc[t0:t1]
    if len(s) < 2: rows.append(dict(test_id=r.test_id, rate=r.BK_measured_rate_mL_min, start=t0, end=t1, dur_s=0, flags='; '.join(flags + ['EMPTY: end before start (overlapping log entries)']))); continue
    out = pd.DataFrame(s.values - s.values[0], columns=[c.lower() for c in C]); out.insert(0, "e_time", (s.index - t0).total_seconds().astype(int))
    fn = f"{OUT}/cri_post_{r.test_id.replace('.', '')}_mon.txt"; assert not os.path.exists(fn); out.to_csv(fn, sep="\t", index=False)
    rows.append(dict(test_id=r.test_id, rate=r.BK_measured_rate_mL_min, start=t0, end=t1, dur_s=int((t1 - t0).total_seconds()), src_dp_end=round(float(out[col.lower()].iloc[-1]), 1), flags="; ".join(flags)))
S = pd.DataFrame(rows); S.to_csv("/home/claude/audit_work/prehs/cut_post_mon_summary.csv", index=False); print(S.to_string(index=False))
