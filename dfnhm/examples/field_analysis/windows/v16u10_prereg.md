# v16u10: rebuild of the v16u9 reference at calibration C1. Pre-registration (DRAFT for Bernard's approval, 2 Jan 2027)

Status: draft, not approved. Nothing below has been run except where marked "done". Tag v16u10-prereg-<date> after approval.
Revision 2 (2 Jan, ~05:10, before approval): server procedure moved to REPRODUCE_v16u10.md (separate git worktree; the first draft's
`git checkout` would have failed on the server's untracked stage-2 outputs); run time corrected; input hashes added.

## Why
The recalibration on pre' (stage 2, out/p2n_pp_v16u9_s2/2a_choice.json) moved the best calibration from C0 (+3.0 / 20 m / line) to
C1 (+3.5 / 20 m / line). The robustness test (robust_cal_prereg.md, summary v2 with amendment 1) is valid and NOT ROBUST on R3: the local
contribution to dlog T, present at C0, is absent at C1. At C1 only network 27 of the 9 passes the field-like rule (fieldlike_v2_c1).
The independent audit (out/audit_c1_v1) found hardcoded C0 inputs, widest paths through closed segments and incomplete QC. v16u10 is
v16u9 at C1, rebuilt with those fixed. It becomes the reference; v16u9 (C0) is kept as a sensitivity case.

## Model (unchanged except the calibration)
v16u8 networks, sitesec_v17, LINK_FILE out/link_inj2p4_v1.json, IV_T0=refit_v2, P2N_BC=noflow, 160 m section, K9_BUDGET=5, calibration
C1 from out/p2n_pp_v16u9_s2/2a_choice.json (M14_SHIFT 3.5, H 20, LINE 1). No other setting changes.

## Networks (Bernard, 2 Jan 03:48: option a)
All 9 networks (27, 59, 87, 194, 199, 202, 218, 231, 247) are analysed and reported. Each carries its field-like flag and margins from
out/fieldlike_v2_c1/fieldlike.json (C1: only 27 field-like). No analysis is restricted to field-like networks unless its registration
says so, and then the all-network result is reported beside it. Every script reads the network set and flags from that file and asserts
it (no hardcoded lists).

## Stage 1a: step-by-step states (Hetzner)
- Final states G2, K9o2, GK9o2m, GK9o2: reused from out/robust_cal_v1/s+3.5_H20_L1 (scen_v30, QC passed, frozen; audit item 5). Done.
- Step-by-step states: scen_v30_seq.py (commit 3214d1b7) for all 9 networks, run on the Hetzner server that built the reference, in a
  clean git worktree at the registration commit (REPRODUCE_v16u10.md). Inputs checked by SHA-256 before the run: calibration
  2a_choice.json 820d7fb9..., link file 386cf56c..., reference records as in MANIFEST_robust_cal_v1_20270102.sha256. Expected run time
  about 10-30 min (cloud end-to-end test: 6 min for one network on one core, 7 states, 12 QC'd sources per state).
  Gate: pre and the state after the last stimulation must equal the reference b_pre/s_pre and b_GK9o2m/s_GK9o2m bitwise, else the run
  stops. The gate is not relaxed: if it fails on the server, the run stops and is reported. (Cloud tests, descriptive, before
  registration: (i) networks 27 and 199 differ from the server's states by at most 5.4e-14 relative, with identical bridges, so the
  bitwise gate stops in the cloud, as designed; (ii) end-to-end run of network 27 with a scratch copy whose gate tolerance was 1e-12:
  all 7 states, 12 sources per state, all transient QC passed (max mass error 9.6e-8), final_equals_GK9o2m true, provenance complete;
  its after_HS1 features equal the reference GK9o2m features within 4.3e-8 relative and its pre features within 2.1e-8.)
- QC: transient mass balance on every source of every state, gated (TOL_MASS); settings, time grid, scheme, mesh; provenance (git commit,
  input SHA-256, environment, library versions).
- Output out/scen_gk9_v30_seq/s+3.5_H20_L1/v16u8, archived, checked and frozen as before (extract_results.py, manifest).

## Stage 1b: readings and diagnostics on v16u10 (cloud)
New versions, each taking --cal-file / --states / --fieldlike / --out (rebuild_io_v2) and using dfnhm.paths_graph (open segments only) for
every widest path or bottleneck. The same definitions and readings as their v16u9 versions; no new criteria.
1. gk9c_summary_v4 + scen_sig: readings of G2, K9o2, GK9o2m against the field (CONSISTENT / TOO SMALL / TOO LARGE), local-gain contribution.
2. verify_seq_v2 and fig_seq_verify_v11: step-by-step reconstruction against the stimulation records.
3. pathmaps_v2, bottleneck_locations_v2.
4. bneck_checks_v3: checks 1-4 of bneck_checks_prereg.md (+ amendment 1) on v16u10, same thresholds; check 4 on Hetzner.
5. seis_seq_v2, connectivity_seq_v3, verify_transient_v2, fig_field_model_netrise_v3.
6. xh_flowpaths_v3 with the gated steady solver (steady.solve + steady_qc).
Not rebuilt unless a paper claim needs them (then registered first): redbond, cp_upscale (still on v16u8), bottleneck_e1 (to be redone
with paths_graph; its current Spearman values are withdrawn: 125 of 1,548 bottlenecks were closed segments).

Reporting rule, fixed now: every paper model number comes from v16u10. The v16u9 (C0) value is given beside it as a sensitivity case.
Where the two differ in a registered reading, the paper states both and says the reading depends on the calibration.

## Stage 2: can the model constrain D2? (separate pre-registration, after stage 1 is verified)
Question: at C1, how often does a network show the field connectivity signature (earlier onsets, apparent S down), and which bridges
produce it? Planned: an ensemble of networks built with the v16u10 model (v16u9 code at C1; size, generator seeds and selection to be registered), the field-like
fraction with its 95 % interval, and leave-one-out bridge ablation on the networks that show the signature. Registered before it runs.

## Already known at registration (disclosed)
C1 final-state readings (robust_cal_v1): all 9 readings TOO SMALL; G2 dlog T / field 0.38; K9o2 dlog D 0.114 > G2 0.076; local gain not
added to dlog T (0.0036, 5 of 9). Field-like at C1: only 27 (247 misses dS by 0.0002). Checks 1-3 of the bottleneck diagnostic at C0.
