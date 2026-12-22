"""Cut the logged post-stimulation constant-rate tests with no raw record whose SOURCE is an INJ interval, from Bernard's continuous logs
posths_inj_1.txt (INJ1/INJ2) and posths_mon.txt (PRP1-3, SBH4), 1 Hz. Same rules as cut_post_mon.py: start = source-pressure onset near
the flow-log time (31 s running median, baseline + max(5 sd, 0.5 kPa) held 10 s), end = source shut-in (drop of the running median by
max(1 kPa, 10 % of dp), stepped back to the last raw maximum) or next logged test minus 60 s. Writes one *_inj and one *_mon file per test,
each from its own log, in the format of the originals. Validated: all 30 existing post records reproduce exactly from the two logs."""
import os, numpy as np, pandas as pd
I = pd.read_pickle("posths_inj_clean.pkl"); M = pd.read_pickle("posths_mon_clean.pkl"); D = I.join(M, how="outer"); S = D.rolling(31, center=True, min_periods=1).median()
def onset(col, t_ref):
    b = S[col].loc[t_ref - pd.Timedelta(seconds=600): t_ref - pd.Timedelta(seconds=120)].dropna(); base = b.median(); sd = D[col].loc[b.index].diff().std() / np.sqrt(2)
    w = S[col].loc[t_ref - pd.Timedelta(seconds=120): t_ref + pd.Timedelta(seconds=900)].dropna(); up = (w - base > max(5 * sd, 0.5)).astype(int).rolling(10).sum() == 10
    return w.index[w.index.get_loc(up.idxmax()) - 10] if up.any() else None
INV = pd.read_csv("/mnt/user-data/uploads/9ef2f4e9-ISC_hydraulic_tests_post_stimulation.csv", dtype={"BK_file_ID": str}); INV["t_log"] = pd.to_datetime(INV.date + " " + INV.start.fillna("00:00"))
ok = lambda x: isinstance(x, str) and x.strip().isdigit() and len(x.strip()) == 6 and int(x[2:4]) < 60 and int(x[4:]) < 60
INV["t_bk"] = pd.to_datetime([f"{r.date} {r.BK_file_ID[:2]}:{r.BK_file_ID[2:4]}:{r.BK_file_ID[4:]}" if ok(r.BK_file_ID) else None for r in INV.itertuples()], errors="coerce")
ALL = INV.sort_values("t_log"); OUT = "cut_post_inj"; os.makedirs(OUT, exist_ok=True); rows = []
for r in INV[INV.test_type.fillna("").str.contains("CRI") & INV.analysis_file.isna() & INV.interval.str.startswith("INJ")].itertuples():
    col = r.interval.replace(".", "_"); ref = r.t_bk if pd.notna(r.t_bk) else r.t_log; flags = [] if pd.notna(r.t_bk) else ["no flow-log time"]
    t0 = onset(col, ref)
    if t0 is None: rows.append(dict(test_id=r.test_id, rate=r.BK_measured_rate_mL_min, flags="no pressure onset found: not cut", notes=r.notes)); continue
    nxt = ALL[ALL.t_log > r.t_log + pd.Timedelta(minutes=1)].t_log.min(); w = S[col].loc[t0 + pd.Timedelta(seconds=60): nxt].dropna()
    drop = w - w.rolling(30, min_periods=1).max(); dp_ = w - S[col].loc[t0]; c = w.index[(drop < -np.maximum(1.0, 0.10 * dp_.abs())).values]
    t1 = D[col].loc[c[0] - pd.Timedelta(seconds=90): c[0]].dropna().idxmax() if len(c) else nxt - pd.Timedelta(seconds=60)
    if not len(c): flags.append("no shut-in found: next test")
    if t1 <= t0: rows.append(dict(test_id=r.test_id, rate=r.BK_measured_rate_mL_min, flags="EMPTY: end before start", notes=r.notes)); continue
    for kind, F in (("inj", I), ("mon", M)):
        s = F.loc[F.index.asof(t0):t1]; s = s.set_axis(s.index.where(s.index >= t0, t0))
        out = pd.DataFrame(s.values - s.values[0], columns=[c_.lower() for c_ in F.columns]); out.insert(0, "e_time", (s.index - t0).total_seconds().astype(int))
        fn = f"{OUT}/cri_post_{r.test_id}_{kind}.txt"; assert not os.path.exists(fn); out.to_csv(fn, sep="\t", index=False)
    src = I[col].loc[t0:t1]
    rows.append(dict(test_id=r.test_id, rate=r.BK_measured_rate_mL_min, start=t0, end=t1, dur_s=int((t1 - t0).total_seconds()), src_dp_end=round(float(src.iloc[-1] - src.iloc[0]), 1), flags="; ".join(flags), notes=r.notes))
T = pd.DataFrame(rows); T.to_csv("cut_post_inj_summary.csv", index=False); print(T.drop(columns=["notes"]).to_string(index=False))
