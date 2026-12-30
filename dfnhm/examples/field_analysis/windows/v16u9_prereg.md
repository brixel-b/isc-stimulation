# v16u9 as the reference model — pre-registration, 30 Dec 2026

Decision: Bernard, 30 Dec 10:55 ("Adopt it as the reference model"); plan approved 11:10 (Claude Doc "Adopt v16u9 (inj2p4 linking
fracture) as the reference model"). Written and committed before any run below. Tag `v16u9-prereg-20261230` (Bernard, laptop).

## Model
v16u9 = v16u8 + one fixed open fracture through inj2p4: INJ2 pick 23.14 m, dip direction/dip 058/53 (the only pick in the interval;
identified by Bernard 08:46), in-section trace from the model S3.2 trace to the S3.1 trace (T-junction), extended 0.02 m past each core
(out/link_inj2p4_v1.json, make_link_inj2p4_v1.py). Code: sitesec_v17 (LINK_FILE hook; unset = sitesec_v16), scen_v29 (= scen_v28 with
sitesec_v17 + LINK_FILE). Transmissivity by the existing rules (M14 trend, then the inj2p4 interval conditioning shared by all crossing
open fractures). Build check passed (out/v16u9_build_check_v1, commit 5a2425ed). The descriptive first look (scen_v29, out/scen_gk9_v29_link,
commit e371081e) was run before this registration; it is labelled descriptive and is reused below only through the checks in 1 and 2.

## 1. Global calibration check (pass/fail rule)
- Objective exactly as p2n_run.py Phase 2a (`_grid_job`: features at zero element multipliers, residuals `p2n_core.residuals`, objective
  = mean squared residual, `noresp` = fitted responding pairs silent in the model), on the 8 calibration networks of the v16u8 choice
  (seeds 4, 7, 9, 12, 13, 17, 19, 20), 160 m domain, closed edge (P2N_BC noflow), IV_T0 unset (as the original calibration), with
  OVR_SITESEC = sitesec_v17 and LINK_FILE.
- Grid: M14 shift {2.5, 3.0, 3.5} × H {10, 20, 40} m, line source (the v16u8 choice: shift 3.0, H 20, line 1).
- Gate first: the same code WITHOUT LINK_FILE at (3.0, 20, line 1) must reproduce the v16u8 per-seed objectives
  (out/p2n/v16u8_L160_noflow/2a/+3.0_20_1_<seed>.pkl, our own outputs) to 1e-9. If the gate fails: no reading.
- Choice as p2n_run (`choose`): smallest median objective over the 8 seeds.
- Reading: **CALIBRATION KEPT** if (3.0, 20) has the smallest median objective; else **CALIBRATION MOVED**: stop, report, and run the full
  Phase 2a grid on the server (new registration). Line 0 is not rechecked (assumption, stated).

## 2. Reference states (only if CALIBRATION KEPT)
- out/scen_gk9_v29_link is then what the registered gk9c procedure gives for v16u9. Reproduction check: scen_v29 re-run for networks 27 and
  231 into a new folder; every array of seg_<seed>.npz equal (numpy.array_equal) and every state value of r<seed>.json equal.
  Reading: **REPRODUCED** / **NOT REPRODUCED** (then: report the differences; no further step until Bernard decides).
- QC as stored by scen_v29 (transient mass balance gated, conditioning, matching, settings, link hash).

## 3. Field-like criterion of the 9 networks (descriptive, no exclusion)
s1 (scen_sig_v3, ON-test onsets) and dS (median logS change over pairs with Theis fits before and after) on state K9o2 of scen_v28 (v16u8)
and scen_v29 (v16u9); field-like if s1 > 0.02 and dS < −0.02 (ensemble_e1_summary rule). The networks were selected on scen_v24 K9o;
this check only reports which networks pass under v16u8 and v16u9 with the current states.

## 4. Results redone on v16u9 (new versions; registered rules unchanged)
a. Onset scaling, model part (onsetscale_prereg.md part O): model onsets re-tabulated from scen_v29 (as fig_onset_distance_v1 from
   scen_v28) -> onsetscale_o rules and readings (within-source exponent b, cluster bootstrap over sources, field − model differences; the
   r > 10 m differences read UNDERPOWERED when the interval is wider than 4, as registered — audit 30 Dec item 3).
b. Critical-bond types of the field pairs (onsetscale part C1b rules and readings) with the tie-robust rule (decided 30 Dec 11:10): the
   maximum spanning tree by Kruskal with the explicit key (round(log10 T, 9) descending, segment id ascending), parallel edges kept by
   the same key, bottleneck = smallest key on the path; a bond is flagged TIED when another path edge has the same rounded log T and a
   different type. Computed for v16u8 and v16u9 (same rule), so the comparison isolates the link.
c. GK9o2m signature summary (gk9c_prereg.md readings: CONSISTENT / TOO SMALL / TOO LARGE per outcome; local-gain contribution rule)
   on scen_v29.
d. Field–model comparison of the intermediate-arrival measures per pair (windowed log T, log S, flow dimension n; onset), pre' and
   GK9o2m, 9-network medians, v16u8 and v16u9 (descriptive, as compare_v16u9_v1 but per pair and with medians over networks). t50 is not
   in the state records and is left out.
e. Figures: onset field–model figure and onset–distance figure redrawn from v16u9 (new versions).

For every registered reading: report the v16u8 value and the v16u9 value side by side and flag any reading that changes.

## Outputs and freezing
New folders and file names only (never overwritten); chattr +i; SHA-256 manifests at the repository root; QC record in every output.
