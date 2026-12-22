"""For every existing pre-stimulation raw record: find where it was cut from the continuous logs (exact match), and compare its t = 0 with
the onset of the source pressure rise (running-median detector) and the logged/flow-log times."""
import pandas as pd, numpy as np
I = pd.read_pickle("prehs_inj_clean.pkl").drop(columns=["Elapsed_Time"]); M = pd.read_pickle("prehs_mon_clean.pkl")
INV = pd.read_csv("/mnt/user-data/uploads/85cbd6f8-ISC_hydraulic_tests_pre_stimulation.csv", dtype={"BK_file_ID": str})
R = "/home/claude/audit_work/raw/007b0a32-preCri/preCri/01_raw files/"
def locate(rec, D, cols, guess):
    r = pd.read_csv(rec, sep="\t"); r = r[r.e_time <= 900].set_index("e_time")[cols]; idx = D.index; best = None
    for t0 in pd.date_range(guess - pd.Timedelta(hours=3), guess + pd.Timedelta(hours=3), freq="1s"):
        i0 = idx.searchsorted(t0)
        if i0 >= len(idx) or idx[i0] != t0: continue
        v0 = D.iloc[i0][[c.upper() for c in cols]].values
        # quick reject on first few samples
        s = D.iloc[i0:i0 + 905][[c.upper() for c in cols]]; e = (s.index - t0).total_seconds()
        m = pd.DataFrame(s.values - v0, index=e, columns=cols).reindex(r.index); err = float(np.nanmedian(np.abs(m.values - r.values)))
        if best is None or err < best[1]: best = (t0, err)
        if err < 1e-3: break
    return best
def onset(D, col, t_ref):
    S = D[col].rolling(31, center=True, min_periods=1).median()
    b = S.loc[t_ref - pd.Timedelta(seconds=600): t_ref - pd.Timedelta(seconds=120)]; base, sd = b.median(), D[col].loc[b.index].diff().std() / np.sqrt(2)
    w = S.loc[t_ref - pd.Timedelta(seconds=120): t_ref + pd.Timedelta(seconds=900)]; up = (w - base > max(5 * sd, 0.5)).astype(int).rolling(10).sum() == 10
    return w.index[w.index.get_loc(up.idxmax()) - 10] if up.any() else None
rows = []
for r in INV[INV.analysis_file.notna()].itertuples():
    af = r.analysis_file; k = af.split("_")[0]; suf = "_2" if af.endswith("_2") else ""
    src = k[:4].upper() + "_" + k[4:].upper(); inj = src.startswith("INJ"); D, F = (I, f"{R}{k}/cri_{k}_inj{suf}_bu.txt") if inj else (M, f"{R}{k}/cri_{k}_mon{suf}_bu.txt")
    cols = [src.lower()]; guess = pd.Timestamp(f"{r.date} {r.start}")
    t0, err = locate(F, D, cols, guess); on = onset(D, src, t0)
    bk = pd.Timestamp(f"{r.date} {r.BK_file_ID[:2]}:{r.BK_file_ID[2:4]}:{r.BK_file_ID[4:]}") if isinstance(r.BK_file_ID, str) and r.BK_file_ID.isdigit() and int(r.BK_file_ID[4:]) < 60 else pd.NaT
    rows.append(dict(record=af, test_id=r.test_id, logged=guess.strftime("%d %H:%M"), record_t0=t0.strftime("%d %H:%M:%S"), match_kPa=round(err, 4),
                     onset=on.strftime("%d %H:%M:%S") if on is not None else None, t0_minus_onset_s=int((t0 - on).total_seconds()) if on is not None else None,
                     t0_minus_logged_min=round((t0 - guess).total_seconds() / 60, 1), rate_used=r.rate_used_mL_min))
print(pd.DataFrame(rows).to_string(index=False)); pd.DataFrame(rows).to_csv("audit_pre_starts.csv", index=False)
