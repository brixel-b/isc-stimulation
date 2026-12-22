"""Input amendment 1 (audit/AMEND_pre_records_20261222.md): recut the pre records of PRP2-2, INJ1-1 and PRP1-1 from Bernard's continuous
logs. Writes <OUT>/{prp2p2,inj1p1,prp1p1}/cri_<k>_{inj,mon}_bu.txt in the format of the originals.
usage: python3 -I recut_amend1.py <prehs_inj_clean.pkl> <prehs_mon_clean.pkl> <OUT dir>"""
import sys, os, numpy as np, pandas as pd
I = pd.read_pickle(sys.argv[1]).drop(columns=["Elapsed_Time"], errors="ignore"); M = pd.read_pickle(sys.argv[2]); OUT = sys.argv[3]
D = I.join(M, how="outer"); S = D.rolling(31, center=True, min_periods=1).median()   # D and S for detection only
def onset(col, t_ref):
    b = S[col].loc[t_ref - pd.Timedelta(seconds=600): t_ref - pd.Timedelta(seconds=120)].dropna(); base = b.median(); sd = D[col].loc[b.index].diff().std() / np.sqrt(2)
    w = S[col].loc[t_ref - pd.Timedelta(seconds=120): t_ref + pd.Timedelta(seconds=1200)].dropna(); up = (w - base > max(5 * sd, 0.5)).astype(int).rolling(10).sum() == 10
    return w.index[w.index.get_loc(up.idxmax()) - 10]
def shutin(col, t0, t_max):
    w = S[col].loc[t0 + pd.Timedelta(seconds=60): t_max].dropna(); dp = w - S[col].loc[t0]; drop = w - w.rolling(30, min_periods=1).max()
    c = w.index[(drop < -np.maximum(1.0, 0.10 * dp.abs())).values]
    if not len(c): return t_max
    r = D[col].loc[c[0] - pd.Timedelta(seconds=90): c[0]].dropna(); return r.idxmax()   # back to the last raw maximum before the drop (the median lags)
JOBS = {"prp2p2": ("PRP2_P2", "2017-01-11 08:19:48", "shut", None), "prp1p1": ("PRP1_P1", "2017-01-10 09:26:00", "shut", None),
        "inj1p1": ("INJ1_P1", "2017-01-13 16:08:00", "same_end", 104799)}
log = []
for k, (col, ref, endrule, old_len) in JOBS.items():
    t0 = onset(col, pd.Timestamp(ref))
    if endrule == "shut": t1 = shutin(col, t0, t0 + pd.Timedelta(hours=3))
    else: t1 = pd.Timestamp("2017-01-13 16:09:28") + pd.Timedelta(seconds=old_len)   # original record t = 0 (traced) + its length
    os.makedirs(f"{OUT}/{k}", exist_ok=True)
    for kind, F in (("inj", I), ("mon", M)):   # each file from its own log and its own time stamps, as the originals
        cols = list(F.columns); s = F.loc[F.index.asof(t0):t1]; s = s.set_axis(s.index.where(s.index >= t0, t0)); out = pd.DataFrame(s.values - s.values[0], columns=[c.lower() for c in cols]); out.insert(0, "e_time", (s.index - t0).total_seconds().astype(int))
        fn = f"{OUT}/{k}/cri_{k}_{kind}_bu.txt"; assert not os.path.exists(fn); out.to_csv(fn, sep="\t", index=False)
    src = (I if col in I.columns else M)[col].loc[t0:t1]; log.append(dict(record=k, t0=str(t0), end=str(t1), length_s=int((t1 - t0).total_seconds()), source_dp_end=round(float(src.iloc[-1] - src.iloc[0]), 1), source_dp_max=round(float(src.max() - src.iloc[0]), 1)))
L = pd.DataFrame(log); L.to_csv(f"{OUT}/recut_log.csv", index=False); print(L.to_string(index=False))
