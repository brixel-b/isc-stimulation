"""Cut the 22 logged pre-stimulation constant-rate tests that have no raw record out of Bernard's continuous log prehs_inj.txt (INJ1/INJ2
intervals only, absolute kPa). Same format as the existing raw files: e_time (s from injection start) and dp = P - P(start) per interval.
Start: onset of the source pressure rise (INJ sources) near the flow-log time (BK_file_ID, else logged start); PRP/SBH sources have no
pressure in this file -> flow-log time, flagged. End: source shut-in (sharp drop) for INJ sources, else the next logged test start
(any interval) minus 60 s, flagged. Validated: existing records are reproduced exactly (0.0 kPa) when cut at their start times."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from onset import onset, d
INV = pd.read_csv("/mnt/user-data/uploads/85cbd6f8-ISC_hydraulic_tests_pre_stimulation.csv", dtype={"BK_file_ID": str})
INV["t_log"] = pd.to_datetime(INV.date + " " + INV.start.fillna("00:00"))
INV["t_bk"] = [pd.Timestamp(f"{r.date} {str(r.BK_file_ID).zfill(6)[:2]}:{str(r.BK_file_ID).zfill(6)[2:4]}:{str(r.BK_file_ID).zfill(6)[4:6]}") if isinstance(r.BK_file_ID, str) and r.BK_file_ID.strip().isdigit() and len(r.BK_file_ID.strip()) == 6 else pd.NaT for r in INV.itertuples()]
ALL = INV.sort_values("t_log"); C = [c for c in d.columns if c != "Elapsed_Time"]; OUT = "/home/claude/audit_work/prehs/cut"; os.makedirs(OUT, exist_ok=True)
T = INV[INV.test_type.fillna("").str.contains("CRI") & INV.analysis_file.isna()]; rows = []
for r in T.itertuples():
    col = r.interval.replace(".", "_"); ref = r.t_bk if pd.notna(r.t_bk) else r.t_log; flags = []
    if pd.isna(r.t_bk): flags.append("no flow-log time")
    nxt = ALL[ALL.t_log > r.t_log + pd.Timedelta(minutes=1)].t_log.min()
    if col in C:
        t0, base, sd = onset(col, ref)
        if t0 is None: t0 = ref; flags.append("no clear onset")
        w = d.loc[t0 + pd.Timedelta(seconds=60): nxt if pd.notna(nxt) else t0 + pd.Timedelta(days=3), col]
        drop = w - w.rolling(30, min_periods=1).max(); dp_ = w - d.loc[t0, col]
        cut = w.index[(drop < -np.maximum(1.0, 0.10 * dp_.abs())).values]
        t1 = cut[0] if len(cut) else (nxt - pd.Timedelta(seconds=60) if pd.notna(nxt) else w.index[-1])
        if not len(cut): flags.append("no shut-in found: next test")
    else:
        t0 = ref; flags.append("source not in file: start = flow-log/logged time"); t1 = nxt - pd.Timedelta(seconds=60) if pd.notna(nxt) else t0 + pd.Timedelta(hours=6); flags.append("end = next test")
    s = d.loc[t0:t1, C]; e = (s.index - t0).total_seconds().astype(int)
    if len(s) < 2: rows.append(dict(test_id=r.test_id, interval=r.interval, rate=r.rate_logged_mL_min, ref=ref, start=t0, end=t1, dur_s=0, n=0, flags="; ".join(flags + ["EMPTY: end before start"]), file="")); continue
    out = pd.DataFrame(s.values - s.values[0], columns=[c.lower() for c in C]); out.insert(0, "e_time", e)
    fn = f"{OUT}/cri_pre_{r.test_id}.txt"; assert not os.path.exists(fn); out.to_csv(fn, sep="\t", index=False)
    rows.append(dict(test_id=r.test_id, interval=r.interval, rate=r.rate_logged_mL_min, ref=ref, start=t0, end=t1, dur_s=int((t1 - t0).total_seconds()),
                     src_dp_end=float(out[col.lower()].iloc[-1]) if col in C else np.nan, n=len(out), flags="; ".join(flags), file=os.path.basename(fn)))
S = pd.DataFrame(rows); S.to_csv("/home/claude/audit_work/prehs/cut_summary.csv", index=False); print(S.drop(columns=["file", "ref"]).to_string(index=False))
