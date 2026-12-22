"""Trace every existing post-stimulation raw record (monitoring part: PRP1-3, SBH4) to Bernard's continuous log posths_mon.txt; report the
match, its t = 0, and the source-pressure onset where the source is a PRP/SBH interval. INJ parts cannot be checked (no posths_inj log)."""
import pandas as pd, numpy as np
M = pd.read_pickle("posths_mon_clean.pkl"); idx = M.index; tsec = (idx - idx[0]).total_seconds().values; C = list(M.columns)
INV = pd.read_csv("/mnt/user-data/uploads/9ef2f4e9-ISC_hydraulic_tests_post_stimulation.csv")
R = "/home/claude/audit_work/raw/5d0fccf0-postCri/postCri/01_raw files/"
S = M.rolling(31, center=True, min_periods=1).median()
def onset(col, t_ref):
    b = S[col].loc[t_ref - pd.Timedelta(seconds=600): t_ref - pd.Timedelta(seconds=120)]; base, sd = b.median(), M[col].loc[b.index].diff().std() / np.sqrt(2)
    w = S[col].loc[t_ref - pd.Timedelta(seconds=120): t_ref + pd.Timedelta(seconds=900)]; up = (w - base > max(3 * sd, 1.0)).astype(int).rolling(10).sum() == 10
    return w.index[w.index.get_loc(up.idxmax()) - 10] if up.any() else None
rows = []
for r in INV[INV.analysis_file.notna()].itertuples():
    k, L = r.analysis_file.split("_"); f = f"{R}{k}/cri_{k}_mon_{L}_bu.txt"
    try: rec = pd.read_csv(f, sep="\t")
    except FileNotFoundError: f = f"{R}{k}/cri_{k}_mon_{L}.txt"; rec = pd.read_csv(f, sep="\t")
    n = min(int(rec.e_time.max()), 900); rr = rec[rec.e_time <= n].set_index("e_time")[[c.lower() for c in C]]
    guess = pd.Timestamp(f"{r.date} {r.start}"); best = None
    for t0 in pd.date_range(guess - pd.Timedelta(minutes=30), guess + pd.Timedelta(minutes=30), freq="1s"):
        i0 = idx.searchsorted(t0)
        if i0 >= len(idx) or idx[i0] != t0: continue
        j = np.searchsorted(tsec, tsec[i0] + n, side="right"); s = M.iloc[i0:j]
        m = pd.DataFrame(s.values - s.values[0], index=tsec[i0:j] - tsec[i0], columns=rr.columns).reindex(rr.index).values; ok = np.isfinite(m).all(axis=1)
        if ok.mean() < 0.9: continue
        err = float(np.median(np.abs(m[ok] - rr.values[ok])))
        if best is None or err < best[1]: best = (t0, err)
        if err < 1e-3: break
    src = k[:4].upper() + "_" + k[4:].upper(); on = onset(src, best[0]) if (best and src in C) else None
    rows.append(dict(record=r.analysis_file, test_id=r.test_id, logged=guess.strftime("%d %H:%M"), record_t0=best[0].strftime("%d %H:%M:%S") if best else None,
                     match_kPa=round(best[1], 4) if best else None, src_onset=on.strftime("%H:%M:%S") if on is not None else ("INJ source: not in log" if src not in C else "none"),
                     t0_minus_onset_s=int((best[0] - on).total_seconds()) if on is not None and best else None, rate_used=r.rate_used_mL_min))
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv("audit_post_starts.csv", index=False)
