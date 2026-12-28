"""post_volume_check_v1 (28 Dec 2026, DESCRIPTIVE): are the post-stimulation pulse-test volumes ("Shut-in V" in posths_pt_summary.txt,
used for compliance c_obs) Bronkhorst volumes? For each post pulse test of the six stimulated intervals in the audited test table
(audit/inputs_amend2/ISC_hydraulic_tests_post_stimulation_amend2r2.csv, BK_file_ID), V_BK = median measured flow [% of full scale]
x full scale (meter C, 666.67 mL/min) x injection duration from isc_in/src/data/bronkhorst_post_summary.csv; matched to the hytool
tests by interval and pulse amplitude (|dP difference| < 1 kPa). Also: pre v_in_2 / integral of the logged signal (pre_volume_check_v1)
compared with the Bronkhorst conversion factor 666.67/60/100 = 0.1111 mL per (% s).
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/post_volume_check_v1.py"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT, FIELD_DATA
import numpy as np, pandas as pd
OCSV = OUT / "post_volume_check_v1.csv"; assert not OCSV.exists()
B = pd.read_csv(FIELD_DATA / "bronkhorst_post_summary.csv")
P = pd.read_csv(ROOT / "audit" / "inputs_amend2" / "ISC_hydraulic_tests_post_stimulation_amend2r2.csv")
P = P[(P.test_class == "PT") & P.interval.isin(["INJ1.P1", "INJ1.P2", "INJ1.P3", "INJ1.P4", "INJ1.P5", "INJ2.P1"])]
S = pd.read_csv(FIELD_DATA / "post_pt_mar2017" / "posths_pt_summary.txt", sep="\t", encoding="utf-8"); S.columns = [c.strip() for c in S.columns]
FS = 666.67; rows = []
for _, r in P.iterrows():
    iv = "inj" + r.interval[3] + "p" + r.interval[-1]
    b = B[(B.bk == r.BK_file_ID) & (B.date == int(str(r.date).replace("-", "")))] if pd.notna(r.BK_file_ID) else B.iloc[:0]
    vbk = float(b.flow_pct.iloc[0]) / 100 * FS / 60 * float(b.inj_dur_s.iloc[0]) if len(b) and np.isfinite(b.flow_pct.iloc[0]) else np.nan
    s = S[(S.int == iv) & ((S.dp - r.dP_kPa).abs() < 1.0)]
    rows.append(dict(interval=iv, test_id=r.test_id, date=r.date, dP_table=r.dP_kPa, BK=r.BK_file_ID, V_BK_mL=vbk,
                     hytool_test=s.test.iloc[0] if len(s) else "", shutin_V_mL=float(s.shut_in_v.iloc[0]) * 1e6 if len(s) else np.nan))
R = pd.DataFrame(rows); R["ratio_shutin_over_BK"] = R.shutin_V_mL / R.V_BK_mL; R.to_csv(OCSV, index=False, encoding="utf-8")
print(R.round(3).to_string()); m = R.ratio_shutin_over_BK[np.isfinite(R.ratio_shutin_over_BK) & (R.V_BK_mL > 3)]
print("post shut-in V / V_BK: median", round(float(m.median()), 3), "range", round(float(m.min()), 3), round(float(m.max()), 3), "n", len(m))
V = pd.read_csv(OUT / "pre_volume_check_v1.csv"); print("pre v_in_2 / (0.1111 x signal integral): median", round(float((V.v2_over_I / (FS / 60 / 100)).median()), 3))
