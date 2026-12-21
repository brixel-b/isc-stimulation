# XR reproduction gate: FAILED (21 Dec 2026), run stopped as the plan requires

Gate (xr_prereg.md): the XR code with the v12 windows (ts/te columns of data/cri_paired_D_v12.csv) must reproduce the v12 T0, T1 within
0.05 log10 for >= 20 of the 23 v12-usable pairs. Result: 11/23 (out/xr/gate.csv). No main fit was made.

Descriptive diagnosis (no results computed):
1. Data are not the cause. The v12 binned records (data/rawcri_v12/v12_diag.pkl) equal the raw records binned by XR to within
   0.97-1.01 (median 1.00). XR fitted to the v12 binned data still misses in the same way (27/46 campaign fits within 0.05).
2. The v12 values cannot be reproduced by the repository's own fit code either: dfnhm/dfnhm/analysis.py fit_theis on the v12 binned data
   with the table windows gives 30/46 within 0.05. Its internal window rule (_valid_window: cut where the derivative falls below 0.5 of its
   peak, dp >= 0.1 kPa) shortens the window in 27 of 46 fits, so the table's ts/te are not the windows actually fitted. The script that
   produced the v12 table is not in the repository (SCRIPTS.md, known gaps).
3. The XR fit is implemented correctly: on the same data and the same effective window it reproduces analysis.fit_theis exactly
   (max |d log10 T| 0.0000 over 46 fits).
Misses are 0.05-0.10 log10, mostly positive (v12 T lower), largest for INJ2-4 and INJ1-4 sources.

Proposed amendment (needs Bernard's approval before any main fit): replace the gate reference by analysis.fit_theis on the same data
and windows (an implementation check, which passes 46/46), and record that the stored v12 values are not reproducible from the repository.
