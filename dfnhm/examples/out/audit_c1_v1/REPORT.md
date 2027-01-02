# Code audit C1: readiness of the v16u10 rebuild (v16u9 at calibration C1)

Auditor: independent, report only. Repository `/home/claude/isc-stimulation` (branch `inv1`, HEAD 8e04feb2), read on 2 Jan 2027.
Nothing in the repository was modified. Scratch checks (read-only, `python3 -I -B`, `allow_pickle=False`): `/home/claude/audit_c1/cmp.py`, `cmp2.py`, `cmp3.py`, `ds.py`, `fl.py`.
Paths below are relative to `dfnhm/examples/field_analysis/windows/` unless they start with `dfnhm/` or `out/` (= `dfnhm/examples/out/`).

## Verdicts at a glance

| Item | Verdict | One line |
|---|---|---|
| 1 Calibration handling | **FAIL** | scen_v30 applies C1 correctly; every other script in the chain hardcodes the C0 file and C0 state folders, and most outputs do not record the calibration |
| 2 Tolerances / QC gates | **FAIL** | robust_cal_summary's missing absolute floor wrongly marks the robustness run invalid; several checks cannot fail |
| 3 Sealed segments in path code | **FAIL** | 6 scripts besides pathmaps_v1 take widest paths through closed segments; published descriptive numbers are affected |
| 4 Network / pair selection | **FAIL** | at C1 the registered field-like rule appears to keep only network 27; 9 scripts hardcode {27,199,218,247} or {27,218,199} |
| 5 Reuse of robust C1 states | **RISK** (usable, with conditions) | same code path as scen_v29; C0 rerun matches to ≤ 4.4e-13; there is no seq script for C1 |
| 6 Other | **RISK** | unrecorded environment knobs, incomplete QC records, a figure script that copies over a frozen figure, NaN handling |

---

## A. Findings that would change a paper number

### A1 (items 4, 1). At C1 the field-like set changes, but downstream scripts hardcode the C0 set — FAIL
`fieldlike_v16u9_v1.py` applies the rule s1 > 0.02 and dS < −0.02 to K9o2. I re-implemented it in `audit_c1/fl.py` (s1 as in `scen_sig_v3.sigs`, dS as in fieldlike). It reproduces the frozen C0 result exactly: {27, 199, 218, 247}, and s1 matches `out/gk9c_summary_v3_signatures.json` to 4 decimals. Applied to `out/robust_cal_v1/s+3.5_H20_L1` (C1), **only network 27 is field-like**:

| net | s1 C0 → C1 | dS C0 → C1 |
|---|---|---|
| 199 | 0.023 → 0.0069 | −0.070 → −0.057 |
| 218 | 0.058 → 0.0058 | −0.084 → −0.058 |
| 247 | 0.0385 → 0.0223 | −0.0202 → **−0.0198** |

This is my re-implementation, not the script of record, so confirm it with a fieldlike v2 run.

The C0 classification was already fragile: network 247 passed the dS cut by 1.6e-4 and network 199 passed the s1 cut by 0.003. These are not floating-point ties, but they sit one rounding step from the cut (standing rule 2 in spirit).

The network set is hardcoded rather than read from the fieldlike output:
- {27,199,218,247}: `pathmaps_v1.py:15`, `verify_seq_v1.py:26`, `verify_transient_v1.py:28`, `fbg_structures_v2.py:88`, `barrier_v3.py:9` (default), `bneck_checks_v2.py:19` (default `--seeds`), `fig_hs_prescribed_v2.py:21`, `fig_seq_v16u9_dates_v1.py:17`.
- {27,218,199} (247 missing): `seis_seq_v16u9_v1.py:21`, `connectivity_seq_v2.py:30`.
- Only `fig_seq_v16u9_dates_v1.py:18` asserts that its set equals the fieldlike output. That is the right pattern: at C1 it would stop instead of plotting the wrong networks.

**Fix:** write `fieldlike_v16u10_v1.py` with inputs as arguments, and have every downstream script read the set from its output. Register before running what happens if the set drops to 1 network (for example: report all 9 networks, with field-like networks flagged). Store the margins (s1 − 0.02, −0.02 − dS) in the output.

### A2 (item 3). Widest paths through hydraulically closed segments — FAIL
pathmaps_v1 has the known bug (Kruskal over all segments, `pathmaps_v1.py:26-34`). Checked on disk: 10 of 216 pair-states have a bottleneck at log T = −15 (network 199, prp1p1, every step). The same pattern, a spanning tree over all segments with no `T > t_connect` mask, appears in:

| Script:lines | Affected output (checked) |
|---|---|
| `bottleneck_locations_v1.py:16-43` (reads pathmaps) | `share_background`, `logT_median`, `moved`, and the distance quantiles include the 10 sealed pair-states |
| `verify_seq_v1.py:43-61` (`wp_bottleneck_med`, `wp_len_med`) | network 199 HS2/HS4/HS5/HS3/HS8: the medians include a −15 value and a sealed path length, so **fig_seq_verify_v9 panel f** is biased low for 199 |
| `xh_flowpaths_v2.py:55-75, 80-96` | network 199: 40 pair-states with a −15 bottleneck; source prp1p1 is isolated (`inv_binding_logT` −15 pre and post), so all its pair, flow-share and logC results are artefacts. Network 218: 5 pair-states (to inj2p3, pre). logC comes from the legacy `dfnhm.flow.solve` through the 1e-15 couplings |
| `xh_flowpaths_v1.py:40-65` | same pattern (older v26 states) |
| `bottleneck_e1_v2.py:11` (`routes_v1.forest`) | 125 of 1548 pre′ bottlenecks ≤ −14; dB reaches +11 log, and these dominate the Spearman values 0.43 / 0.53 of `out/bottleneck_e1_v2.json`, which CLAUDE.md lists as a current result. Also not tie-robust (`argsort(-w)` on unrounded floats) |
| `barrier_v3.py:25-63` | the greedy barrier takes the lowest-w path segment first, so a closed segment would be the first candidate. Only `interim_log_*.txt` exist in `out/barrier_v3/`; no final outputs |
| `fbg_structures_v2.py:105-131` | same code; checked, 0 of 72 rows affected |

Correct handling:
- `critbond_tr_v2.py:60` (`T >= 1e-14`, reports "not connected").
- `redbond_v1.py:35` (1e-14). Its critical bond at 1e-16 (`:47`) is deliberate and labelled.
- `cp_upscale_v3.py` variants P and S1 (1e-14); S3 at 1e-16 is a labelled sensitivity.
- `bneck_checks_v2.py:111,153` (amendment 1).
- scen_v30's K9o2 bridge search (`scen_v30.py:151-166`) is correct by design: bridges exist to open sealed segments, and the gain is measured against the pre′ tree.

Boundary mismatch: the solver removes `T <= t_connect` (`dfnhm/dfnhm/steady.py:37`), while critbond, redbond and cp_upscale keep `T >= 1e-14` and bneck_checks skips `< 1e-14`. A segment at exactly 1e-14 is handled inconsistently.

**Fix:** one shared helper, e.g. `dfnhm/paths_graph.py: widest_tree(si, sj, logT, bh, t_connect=1e-14)`, which masks `T <= t_connect`, uses the tie-robust order and returns "disconnected" explicitly. Use it in every new version. Rerun, as v2, pathmaps, bottleneck_locations, verify_seq, xh_flowpaths and bottleneck_e1, and state which published numbers move.

### A3 (item 2). The robustness run is marked invalid because of a tolerance bug — FAIL
`robust_cal_summary_v1.py:62`: `abs(a-b) <= REL*max(|a|,|b|,1e-300)` has no real absolute floor, and `arr_close` (`:68`) uses `atol=0.0`. `out/robust_cal_v1/summary.json` has `valid: false`, because 8 of 9 networks "do not reproduce".

My comparison (`audit_c1/cmp.py`):
- every npz array agrees to ≤ 4.4e-13 relative;
- every JSON number that differs by more than 1e-6 relative differs by ≤ 2.2e-16 absolute. All are in `gm.*.err.*` (for example, network 218 GK9o2m err HS1: 0 vs 2.2e-16) and `conditioning.*.dev`;
- no string, integer or bridge choice differs.

With a floor of about 1e-12 on residual-type quantities, C0 reproduces in all 9 networks and the registered verdict stands as **NOT ROBUST (R3)**.

R3 fails on a near-threshold reading: the local-gain contribution to dT is 0.03095 at C0 against the 0.03 cut (margin 0.001, 8 of 9 networks same sign) and 0.0036 at C1. R1 and R2 pass.

**Fix:** an amendment, logged before use and labelled as decided after seeing the result. Compare with `|a−b| <= atol + REL*max(|a|,|b|)`, atol = 1e-12 (or atol per key: 1e-12 for `err` and `dev`). Report the R3 margin alongside the reading.

---

## B. Findings that would break reproducibility of the rebuild

### B1 (item 1). Hardcoded calibration and state folders — FAIL
The C0 file `out/p2n/v16u8_L160_noflow/2a_choice.json` is hardcoded at:
- `scen_v29.py:10`, `scen_v29_seq.py:53` (both frozen)
- `pathmaps_v1.py:12`, `verify_seq_v1.py:12`, `verify_transient_v1.py:12`, `bneck_checks_v2.py:29`, `seis_seq_v16u9_v1.py:20`, `barrier_v3.py:14`, `fbg_structures_v2.py:78`
- `xh_flowpaths_v1.py:28`, `xh_flowpaths_v2.py:42`, `critbond_tr_v1.py:19`, `critbond_tr_v2.py:22`, `redbond_v1.py:17`, `cp_upscale_v3.py:28`

C0 state folders are hardcoded:
- `scen_gk9_v29_seq`: `pathmaps_v1.py:13`, `verify_seq_v1.py:13`, `verify_transient_v1.py:13`, `bneck_checks_v2.py:23`, `seis_seq_v16u9_v1.py:21,56`, `connectivity_seq_v2.py:18,31`, `barrier_v3.py:15`, `fbg_structures_v2.py:81`, `fig_seq_v16u9_dates_v1.py:19`, `fig_hs_prescribed_v2.py:21`
- `scen_gk9_v29_link`: `xh_flowpaths_v2.py:47`, `critbond_tr_v2.py:17`, `fieldlike_v16u9_v1.py:9`, `gk9c_summary_v3.py:11`, `robust_cal_summary_v1.py:73`, `check_scen_v30.py:12`
- other: `bneck_checks_v2.py:23` and `bottleneck_locations_v1.py:12` (pathmaps_v1 output folder)

Outputs that record the calibration: only scen_v29, scen_v29_seq, scen_v30 (`cal`) and bneck_checks_v2 (`info.CAL`). No record of the calibration in: pathmaps, bottleneck_locations, verify_seq, verify_transient, seis_seq, connectivity_seq, barrier, fbg, xh_flowpaths, critbond, redbond, cp_upscale, fieldlike, gk9c_summary.

Scripts the rebuild also needs, missing from the list:
- `gk9c_summary_v3.py` and `scen_sig_v3.py`: they supply s1 to fieldlike.
- `verify_transient_v1.py`: input of `fig_field_model_netrise_v2.py` and of fig_seq_verify panel d.
- `fig_seq_v16u9_dates_v1.py`: panels a–c.
- `fig_hs_prescribed_v2.py`.
- `redbond_v1.py` and `cp_upscale_v3.py` are **not v16u9 at all**: they use sitesec_v16 with no LINK_FILE and `out/scen_gk9_v28` (`redbond_v1.py:13,21`, `cp_upscale_v3.py:15,31`). `bottleneck_e1_v2.py` is E1 (`scen_gk9_v25`).

Environment and module constants: `p2n_core.ENV` carries no calibration, and `inv1_core.configure` (`dfnhm/examples/inv1_core.py:30-32`) sets M14_SHIFT, RATE_FAC = 20/H and LINE from CAL_FILE after `network_env`, so the calibration wins. But sitesec_v17 freezes `M14_SHIFT`, `LINE` and `FAC` as module constants at first import (`sitesec_v17.py:39,45,78`), and so does `proto_domain.FAC` (`proto_domain.py:18`). A second calibration in the same interpreter would silently mix: the generator keeps the old shift, while scen_v30's pre′ uses the new `SH`. `preprime.build(fw, shift)` does not check that `fw` was built with `shift`.

**Fix:** one `--cal-file` (or `--cal`) argument plus `--states DIR` and `--out DIR` in every v16u10 script. Store `cal` and the SHA-256 of the choice file and of each input state file in each output. In scen and preprime, after setup, `assert Z.M14_SHIFT == shift and Z.LINE == bool(LINE) and PD.FAC == 20/H`.

### B2 (item 1). scen_v30 applies the calibration correctly; H cannot change states — PASS (with a note)
- Shift reaches sitesec through env (generator T shift at `sitesec_v17.py:255`, interval conditioning at `:277`) and enters pre′ and the opening amplitude directly (`scen_v30.py:102,119`).
- LINE reaches sitesec through env (`:45,136,160`).
- H only sets RATE_FAC = 20/H, which is used as `PD.FAC` in the source rate (`scen_v30.py:211`) and in the ring conditioning, which is off (`COND=0`, `sitesec_v17.py:43,216`).
- The data agree: C2 arrays are bitwise equal to C0 in all 9 networks, gain matching is identical, features differ (`audit_c1/cmp2.py`). This is expected.
- Consequence for the design: C2 = {3.0, 40, 1} tests only the injection-rate scaling, not the states.
- Bridge targets are identical at C0 and C1 in all 9 networks.

### B3 (item 5). Can the robust C1 states be reused? — RISK
- `scen_v30.py` = `scen_v29.py` plus the `--cal` argument, the output folder and `cal.source`; `diff` shows no other change.
- The C0 rerun on the server matches `scen_gk9_v29_link` to ≤ 4.4e-13 with identical discrete choices. numpy 2.5.3, scipy 1.18.1 and Python 3.13.18 are recorded for both.
- The link file hash is identical; K9_BUDGET 5, gains `rule` and GTOL 0.01 are identical.
- All gain matchings converged.
- The manifest `MANIFEST_robust_cal_v1_20270102.sha256` verifies; the only failing line is the archive line, which is not a path.

So `out/robust_cal_v1/s+3.5_H20_L1` can stand as the v16u10 final states (G2, K9o2, GK9o2m, GK9o2), with two caveats:
1. A rerun on another machine will differ at about 1e-13 (BLAS or CPU). Bitwise equality holds only on the same server and stack. `settings()` records neither BLAS, nor CPU, nor the git commit, and r.json has no code version.
2. There is no C1 step-by-step state. `scen_v29_seq.py` hardcodes C0 (`:53`) and its output folder (`:52`). It also writes only pre and after_* (no G2, K9o2, GK9o2). At C0 its after_HS1 equals GK9o2m bitwise, with identical features (checked on 4 networks, `cmp3.py`).

A `scen_v30_seq.py` (the seq diff applied to scen_v30) run on the server should therefore reproduce robust C1 GK9o2m exactly. Use that as its gate.

### B4 (item 6). Unrecorded environment knobs — RISK
The model reads about 70 environment variables; `p2n_core.ENV` and `v9_best_config.json` fix about 30. The rest fall through from the caller's shell and are not stored: e.g. `DELTA, EV_DIST, F_CLOSE, F_OPEN, LAM, M14_A/B/SIG, SUB_DS, SM_CELL, DSCALE, BG_*, DZ_ALPHA, C_IV, T_INJ2P4, V15_DZ_SEAL_S1, BRIDGE_FILE, DFN_LMIN, DT_PER_DEC`.

In addition:
- `setup_env` copies any `OVR_*` variable from the shell (`p2n_core.py:25`).
- CAL_FILE goes to `/tmp/p2n_cal_<pid>.json` (`:26`). That is a hardcoded `/tmp`, and it fails on Windows unless `P2N_TMP` is set.
- The server recipe filters `RuntimeWarning` out of the log (`REPRODUCE_robust_cal.md:15`) and runs a venv rather than the conda env named in CLAUDE.md.

**Fix:** in each run's `qc`, store every environment variable that the model modules read (a whitelist dumped from `os.environ`). Refuse to run if an unexpected `OVR_*` or knob is set.

### B5. Working-folder and path handling — RISK
- `setup_env` calls `os.chdir(EX)` (`p2n_core.py:29`). A relative `--out` in scen_v30/v29_seq is created in the start folder (`scen_v30.py:50`) but opened after the chdir (`:204,234`). A relative `LINK_FILE` is resolved against EX; the usage line of `scen_v29_seq.py:8` (`../../out/...`) points outside the repository.
- No chain script hardcodes `/home`. Only bottleneck_locations, robust_cal_summary and check_scen_v30 use `paths.py`; the others build paths from `__file__`, which is acceptable.
- `verify_transient_v1.py:13` reads `os.environ["HS_RAW"]` directly instead of `data_dir()`.

**Fix:** `os.path.abspath` on `--out` and `LINK_FILE` at parse time; use `paths.py` in v16u10 scripts.

---

## C. Hygiene

**QC records (standing rule 1) — RISK**
- scen_v30 / v29_seq gate the transient mass balance on only 4 sources (`QC_SOURCES`, `scen_v30.py:48,214`). The other sources' solves are not checked.
- `settings()` (`dfnhm/dfnhm/qc.py:23-26`) reports `DT_PER_DEC` from the environment, while the grid is the literal 12 (`scen_v30.py:212`). It omits pandas, networkx, BLAS and the git commit.
- `converged` of the gain matching is stored but not gated (`scen_v30.py:188-190`). All runs on disk converged.
- `xh_flowpaths_v2.py`: steady solves with the legacy `dfnhm.flow.solve` and no `steady_qc`, contrary to the note at the top of `steady.py`. The transient `run_mass` is stored but not gated (`:121`).
- pathmaps_v1, bottleneck_locations, fieldlike, gk9c_summary and connectivity_seq store no QC, settings or input hashes.

**Checks that cannot fail — RISK**
- `robust_cal_summary_v1.py:30`: `all(...)` over `qc.transient` is vacuously true for a states-only record. For a full record it is tautological, because scen raises before writing if a gate fails. It should assert the expected set of states × sources.
- Same for `bneck_checks_v2.py:198,206`.
- `qc.range_check` passes when n = 0 (`qc.py:53-57`).

**check_scen_v30** (`:17`): the exact `!=` on JSON would report a failure for any NaN (nan ≠ nan). There is no NaN in the current files, so no effect now.

**NaN handling — RISK**
- `robust_cal_summary_v1.py:42-44`: an all-NaN feature gets the reading "TOO LARGE".
- `:85` `np.nanmedian` silently drops networks, and R2 relies on it.
- `verify_seq_v1.py:21` `fillna(0)` counts a missing field rise as "no rise".
- `bneck_checks_v2.py:164,201-202`: a perturbation that removes the onset becomes None and drops out of the |d| medians, biasing check 4 toward small effects.
- `dfnhm/dfnhm/derivfit.py:130,136,173`: `except Exception: continue` silently drops fits.

**Determinism (rule 2) — RISK**
- `cp_upscale_v3.py` and `redbond_v1.py` use `nx.maximum_spanning_tree` on unrounded weights, with networkx's own tie order.
- `bottleneck_e1_v2` uses an unrounded `argsort`.
- The tie-robust scripts are scen_v30, pathmaps, critbond_tr_v2, xh_flowpaths_v2, fbg and barrier (rounded to 9 decimals, then segment id).

**Process state — PASS/RISK**
- Pool with `maxtasksperchild=1` in scen_v30 and bneck_checks is good.
- With `--np 1`, scen_v30 loops seeds in one process (safe only because the calibration is fixed per process); `cp_upscale_v3.py:137` loops seeds in one process.
- `xh_flowpaths_v2.py:47,108,122` patches `type(net).outer_nodes` on the class.
- `bneck_checks_v2.py:149` permanently replaces `fw.properties` and `M.pairs`.
- `bottleneck_e1_v2.py:11` `exec`s a slice of `routes_v1.py`.

**Figures**
- `fig_seq_verify_v10.py` writes `fig_seq_verify_v9` (`:77`). Both it and `fig_field_model_netrise_v2.py:35` `shutil.copy` into `figures_out/paper/`, overwriting without a check. Only `chattr +i` stops this, and that exists on Linux only; on Windows the frozen figure would be replaced silently.
- Neither figure is in SCRIPTS.md.
- SCRIPTS.md names the stage-2 output `out/p2n_pp_v16u9/`; the real folder is `out/p2n_pp_v16u9_s2/`, and its `2a_choice.json` does contain C1 = {3.5, 20, 1} (hash in `MANIFEST_p2n_pp_v16u9_s2_20270102.sha256`).

**Minor**
- `bneck_checks_v2.py:19` defaults `--out` to the v1 folder.
- `scen_sig_v3.py` imports `STRUCT` from the base `sitesec`, not sitesec_v17.
- The scen_v30 CALTAG rounds the shift to 0.1 (3.25 and 3.2 would collide; the run refuses rather than overwrite).

---

## Prioritised fix list
1. **Field-like set at C1** (A1): write fieldlike v2 with arguments and run it on the C1 states. Register before running what is done if only network 27 qualifies. Replace every hardcoded network list with a read of that output plus an assert.
2. **Closed-segment helper** (A2): a shared `widest_tree(..., t_connect=1e-14)` returning "disconnected". Rerun pathmaps, bottleneck_locations, verify_seq (panel f), xh_flowpaths and bottleneck_e1 as new versions, and list the numbers that change.
3. **Tolerance amendment** (A3): add an absolute floor in robust_cal_summary, rerun it as v2, and report "NOT ROBUST (R3)" as valid together with the R3 margin (0.031 vs 0.03).
4. **Calibration as input** (B1): `--cal-file`, `--states`, `--out` in every v16u10 script. Record `cal` and the input hashes. Assert that sitesec/proto_domain module constants equal the calibration.
5. **Complete the chain**: add gk9c_summary/scen_sig, verify_transient, fig_seq_v16u9_dates and fig_hs_prescribed. Port redbond and cp_upscale to v16u9 (sitesec_v17 + LINK_FILE). Write `scen_v30_seq.py` and gate it on bitwise equality of after_HS1 with `robust_cal_v1/s+3.5_H20_L1` GK9o2m (run on the same server).
6. **QC completeness**: gate all sources; record the git commit, BLAS, pandas and networkx, and the full environment whitelist; gate on matching convergence; use `steady.solve` + `steady_qc` in the xh_flowpaths successor; make the summary QC checks assert the expected states × sources.
7. **Hygiene**: absolute paths for `--out` and LINK_FILE; make figure scripts refuse to overwrite paper figures; fix the NaN handling noted above; tie-robust trees in cp_upscale and redbond; update SCRIPTS.md.

Facts taken from the repository only: CLAUDE.md, SCRIPTS.md, RESULTS.md, REPRODUCE_robust_cal.md, code and outputs. Nothing came from user memory.
