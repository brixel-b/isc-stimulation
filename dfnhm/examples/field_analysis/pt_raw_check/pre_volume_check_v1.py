"""pre_volume_check_v1 (28 Dec 2026, DESCRIPTIVE): where the pre-stimulation injected volumes (v_in_1, v_in_2 in Bernard's overview
sheet, used for compliance c_obs1/c_obs2) come from. Integrates the logged injection signal of each pre pulse test
(isc_in/src/data/pre_pt_flowlogs/q_pt_<int>_<n>.txt, copied from the preHS_pt archive folder "mass_injected"; columns t [s], signal (NA rows dropped),
t, setpoint %) above its pre-injection baseline (median of the first 6 samples; samples > baseline + 2) and compares with v_in_1/v_in_2.
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/pre_volume_check_v1.py"""
import sys, warnings
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT, FIELD_DATA
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
OCSV = OUT / "pre_volume_check_v1.csv"; assert not OCSV.exists()
O = pd.read_excel(FIELD_DATA / "post_pt_mar2017" / "prehs_permanent_setup_pt_overview_check.xlsx").iloc[1:]
O = O[O.test_id.astype(str).str.match(r"PT_INJ\d\d_\d+$")]
rows = []
for _, r in O.iterrows():
    b, p, n = r.test_id[6], r.test_id[7], r.test_id.split("_")[-1]; f = FIELD_DATA / "pre_pt_flowlogs" / f"q_pt_inj{b}p{p}_{n}.txt"
    if not f.exists(): continue
    d = np.genfromtxt(f, usecols=(0, 1)); d = d[np.isfinite(d).all(1)]; t, q = d[:, 0], d[:, 1]; dq = q - np.median(q[:6]); on = dq > 2.0
    I = float(np.trapezoid(np.where(on, dq, 0), t)); v1, v2 = float(r["v_in_1"]) * 1e6, float(r["v_in_2"]) * 1e6
    rows.append(dict(test_id=r.test_id, v_in_1_mL=v1, v_in_2_mL=v2, dt_sheet_s=r["dt"], signal_integral=I, v1_over_I=v1 / I, v2_over_I=v2 / I,
                     t_on=float(t[on].max() - t[on].min()) if on.any() else np.nan, peak_signal=float(dq.max())))
R = pd.DataFrame(rows); R.to_csv(OCSV, index=False, encoding="utf-8"); print(R.round(3).to_string())
print("v2/I median", R.v2_over_I.median().round(4), "IQR", R.v2_over_I.quantile([.25, .75]).round(4).tolist())
