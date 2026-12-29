"""pre_cri_corr_v1 (29 Dec 2026; input correction approved by Bernard 12:27, after inj_start_check_v1): corrected pre-stimulation cross-hole
records for the five sources whose raw files start after the injection began (INJ1-1, INJ2-5, INJ1-4, INJ2-3, INJ1-3).
The originals (isc_in/src/data/pre_cri/...) are not changed. New files: isc_in/src/data/pre_cri_corr_v1/<src>/cri_<src>_{inj,mon}_bu.txt,
same format (tab, e_time + channels, dp in kPa).
  - inj file: all ten INJ channels rebuilt from the continuous log (preHS_inj_p.txt, SHA-256 828aaa0a...), dp = log - baseline (median
    over [logged start - 10 min, start - 2 min]), e_time = 0 at the true rise (first sample > 3 kPa above the baseline in the source
    channel; inj_start_check_v1), up to the raw file's end + lag; 1 s resampling by linear interpolation of the log (gaps of 2-4 s).
  - mon file: the raw file's monitoring channels unchanged, e_time + lag (they moved <= 1.7 kPa before the raw start), with the
    lag-second head filled by zeros.
  - e_time in the corrected files: 0 ... t_end_raw + lag.
usage (repository root): python3 -I -B isc_in/src/scripts/pre_cri_corr_v1.py <preHS_inj_p.txt>"""
import sys, json, hashlib, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]; sys.path.insert(0, str(ROOT))
from paths import OUT, FIELD_DATA
SRC = ["inj1p1", "inj2p5", "inj1p4", "inj2p3", "inj1p3"]
RAW = FIELD_DATA / "pre_cri" / "preCri" / "01_raw files"; NEW = FIELD_DATA / "pre_cri_corr_v1"; assert not NEW.exists(); NEW.mkdir()
L = pd.read_csv(sys.argv[1], parse_dates=["Datetime"], encoding="utf-8"); C = pd.read_csv(OUT / "inj_start_check_v1.csv", encoding="utf-8")
C = C[C.campaign == "pre"].set_index("test"); INV = pd.read_csv(FIELD_DATA / "inventory_pre_CRI.csv", encoding="utf-8")
rec = dict(log_sha256=hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest(), sources={})
for s in SRC:
    r = INV[INV.analysis_file == s].iloc[0]; tg = pd.Timestamp(f"{r.date} {r.start}:00"); c = C.loc[s]; lag = int(round(c.lag_s)); rise = float(c.true_rise_s)
    raw_i = pd.read_csv(RAW / s / f"cri_{s}_inj_bu.txt", sep="\t", encoding="utf-8"); raw_m = pd.read_csv(RAW / s / f"cri_{s}_mon_bu.txt", sep="\t", encoding="utf-8")
    t_end = int(raw_i.e_time.max()) + lag; t = np.arange(0, t_end + 1, dtype=float)
    wb = L[(L.Datetime >= tg - pd.Timedelta("10min")) & (L.Datetime < tg - pd.Timedelta("2min"))]; base = wb.median(numeric_only=True)
    w = L[(L.Datetime >= tg - pd.Timedelta("1min")) & (L.Datetime <= tg + pd.Timedelta(seconds=rise + t_end + 60))]; tl = (w.Datetime - tg).dt.total_seconds().values - rise
    out = pd.DataFrame({"e_time": t.astype(int)})
    for ch in L.columns[1:]:
        out[ch.lower().replace(".", "_")] = np.round(np.interp(t, tl, w[ch].values - base[ch]), 5)
    out.to_csv((NEW / s).mkdir() or NEW / s / f"cri_{s}_inj_bu.txt", sep="\t", index=False)
    m = pd.DataFrame({"e_time": t.astype(int)})
    for ch in raw_m.columns[1:]:
        m[ch] = np.interp(t, raw_m.e_time.values + lag, raw_m[ch].values, left=0.0)
    m.to_csv(NEW / s / f"cri_{s}_mon_bu.txt", sep="\t", index=False)
    col = s[:4] + "_" + s[4:]; chk = float(np.interp(raw_i.e_time.values[-1] + lag, t, out[col]) - raw_i[col].values[-1])
    rec["sources"][s] = dict(lag_s=lag, built_kPa=float(c.built_at_raw_t0_kPa), t_end=t_end, end_dp_raw=float(raw_i[col].values[-60:].mean()), end_dp_corr=float(out[col].values[-60:].mean()),
                             end_difference_kPa=chk)
    print(s, rec["sources"][s])
json.dump(rec, open(NEW / "pre_cri_corr_v1.json", "x", encoding="utf-8"), indent=1)
