"""Input amendment 2 (audit/AMEND2_new_pairs_20261222.md, tag inputs-amend2-20261222): cut the records of the new same-rate pairs from
Bernard's continuous logs, with the amendment-1 rules: t = 0 at the source-pressure onset near the flow-log time (31 s running median,
baseline + max(5 sd, 0.5 kPa) held 10 s, sample before it); end at the shut-in (running median falls below its running maximum since t = 0 by max(1 kPa, 10 % of dp) and stays below for 60 s, stepped
back to the last raw maximum within 90 s), else the next logged test minus 60 s. Each *_inj / *_mon file from its own log and own
time stamps, dp = P - P(t = 0). Writes <OUT>/{pre,post}/<k>/cri_<k>_{inj,mon}[_<letter>]_bu.txt and <OUT>/recut_log.csv.
usage: python3 -I recut_amend2.py <dir with prehs_inj_clean.pkl, prehs_mon_clean.pkl, posths_inj_clean.pkl, posths_mon_clean.pkl> <OUT>"""
import sys, os, numpy as np, pandas as pd
P, OUT = sys.argv[1], sys.argv[2]
LOG = {"pre": (pd.read_pickle(f"{P}/prehs_inj_clean.pkl").drop(columns=["Elapsed_Time"], errors="ignore"), pd.read_pickle(f"{P}/prehs_mon_clean.pkl")),
       "post": (pd.read_pickle(f"{P}/posths_inj_clean.pkl"), pd.read_pickle(f"{P}/posths_mon_clean.pkl"))}
INV = {"pre": pd.read_csv("/mnt/user-data/uploads/85cbd6f8-ISC_hydraulic_tests_pre_stimulation.csv", dtype={"BK_file_ID": str}),
       "post": pd.read_csv("/mnt/user-data/uploads/9ef2f4e9-ISC_hydraulic_tests_post_stimulation.csv", dtype={"BK_file_ID": str})}
JOBS = [("pre", "SW_CRI_INJ11_1", "inj1p1", ""), ("pre", "SW_CRI_PRP21_1", "prp2p1", ""), ("pre", "SW_CRI_SBH41_3", "sbh4p1", ""),
        ("pre", "SW_CRI_INJ21_1", "inj2p1", ""), ("pre", "SW_CRI_INJ22_1", "inj2p2", ""), ("pre", "SW_CRI_PRP32_2", "prp3p2", ""),
        ("post", "SW_CRI_SBH41_5", "sbh4p1", "g"), ("post", "SW_CRI_PRP32_1", "prp3p2", "a"),
        ("post", "SW_CRI_INJ12_1", "inj1p2", "c")]
rows = []
for camp, tid, k, letter in JOBS:
    I, M = LOG[camp]; D = I.join(M, how="outer"); S = D.rolling(31, center=True, min_periods=1).median()
    inv = INV[camp]; r = inv[inv.test_id == tid].iloc[0]; col = r.interval.replace(".", "_").replace("SBH4_1", "SBH4_P1")
    bk = r.BK_file_ID if isinstance(r.BK_file_ID, str) and r.BK_file_ID.isdigit() else None
    ref = pd.Timestamp(f"{r.date} {bk[:2]}:{bk[2:4]}:{bk[4:]}") if bk else pd.Timestamp(f"{r.date} {r.start}")
    b = S[col].loc[ref - pd.Timedelta(seconds=600): ref - pd.Timedelta(seconds=120)].dropna(); base = b.median(); sd = D[col].loc[b.index].diff().std() / np.sqrt(2)
    w = S[col].loc[ref - pd.Timedelta(seconds=120): ref + pd.Timedelta(seconds=900)].dropna(); up = (w - base > max(5 * sd, 0.5)).astype(int).rolling(10).sum() == 10
    if not up.any(): rows.append(dict(campaign=camp, test_id=tid, key=k, status="NO SOURCE RISE (excluded by rule 3)")); continue
    t0 = w.index[w.index.get_loc(up.idxmax()) - 10]
    allt = inv.assign(t=pd.to_datetime(inv.date + " " + inv.start.fillna("00:00"))).t; nxt = allt[allt > pd.Timestamp(f"{r.date} {r.start}") + pd.Timedelta(minutes=1)].min()
    ww = S[col].loc[t0 + pd.Timedelta(seconds=60): nxt].dropna(); dp = ww - S[col].loc[t0]; drop = ww - ww.cummax()
    lo = (drop < -np.maximum(1.0, 0.10 * dp.abs())).astype(int); c = ww.index[(lo.rolling(60).sum() == 60).values]; c = c - pd.Timedelta(seconds=59)   # drop must hold 60 s (fix 22 Dec: a 1-2 kPa noise dip ended PRP2-1 pre after 3 min)
    t1 = D[col].loc[c[0] - pd.Timedelta(seconds=90): c[0]].dropna().idxmax() if len(c) else nxt - pd.Timedelta(seconds=60)
    src = D[col].loc[t0:t1].dropna(); rise = float(src.max() - src.iloc[0])
    status = "OK" if rise > max(5 * sd, 0.5) else "NO SOURCE RISE (excluded by rule 3)"
    if letter == "check" or status != "OK": rows.append(dict(campaign=camp, test_id=tid, key=k, t0=str(t0), end=str(t1), length_s=int((t1 - t0).total_seconds()), source_rise_kPa=round(rise, 1), status=status if letter != "check" or status != "OK" else "OK (not cut: not in amendment)")); continue
    suf = f"_{letter}" if letter else ""; d = f"{OUT}/{camp}/{k}"; os.makedirs(d, exist_ok=True)
    for kind, F in (("inj", I), ("mon", M)):
        s = F.loc[F.index.asof(t0):t1]; s = s.set_axis(s.index.where(s.index >= t0, t0))
        o = pd.DataFrame(s.values - s.values[0], columns=[c_.lower() for c_ in F.columns]); o.insert(0, "e_time", (s.index - t0).total_seconds().astype(int))
        fn = f"{d}/cri_{k}_{kind}{suf}_bu.txt"; assert not os.path.exists(fn); o.to_csv(fn, sep="\t", index=False)
    rows.append(dict(campaign=camp, test_id=tid, key=k + suf, t0=str(t0), end=str(t1), length_s=int((t1 - t0).total_seconds()), source_rise_kPa=round(rise, 1), status=status))
L = pd.DataFrame(rows); L.to_csv(f"{OUT}/recut_log.csv", index=False); print(L.to_string(index=False))
