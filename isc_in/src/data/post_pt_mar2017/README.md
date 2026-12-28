# Post-stimulation pulse tests (March 2017) and pulse-test bookkeeping — copies from Bernard's postHS_pt.zip (uploaded 28 Dec 2026)

Byte-identical copies (SHA-256 in MANIFEST_post_pt_mar2017_data_20261228.sha256) of the files used by
dfnhm/examples/field_analysis/pt_raw_check/*.py, so the same-method pulse-test refits run from the repository alone:
- dp_input/<interval>/pt_<interval>_<test>.txt: post-stimulation pulse tests of the six stimulated intervals (t [s], dp, dp/dp0; tab).
- matlab/process_<interval>_<test>.m: Bernard's hytool settings per test (Ceff, Vs, rw, deleted points, fit window).
- posths_pt_summary.txt: hytool results per post test (trans_1 = T with observed compliance).
- prehs_permanent_setup_pt_overview_check.xlsx: pre-stimulation tests, compliance (c_obs2), volume (v_w), T_jgr_2.
- SciAdv_preHsPulstests_injectionInterval.xlsx, SciAdv_prepost_pulsteTests_check_rev3.csv: source of pre_post_interval_k.csv.
Pre-stimulation pulse-test records are in ../pre_pt/. Run the scripts with this folder as the argument.
