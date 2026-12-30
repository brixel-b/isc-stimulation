# Sensitivity of critical-bond types to the fault-core parameterisation: pre-registration (30 Dec 2026)

Approved by Bernard 30 Dec 2026 02:50 ("yes", after the synthesis caveat: "critical bonds on cores depend on how sealed core gaps are
parameterised"). Written and committed before running. Known before: onsetscale C1b (critical bonds of field pairs before stimulation:
core 63 %, background >= 8 m 15 %, < 8 m 13 %, damage 9 %; 467 pair-networks, 46 not connected). Generator settings (v16u8): S1 cores
open patches log T uniform(-10.5, -9.0) + N(0, 0.5) per 3 m patch, open fraction 0.4, closed patches sealed at log T -15 (below the graph
cut 1e-14, so absent from the graph); S3 cores log T -7 + N(0, 0.5) per 5 m patch, all open; segment T in out/scen_gk9_v28 include the
conditioning multipliers.

## Procedure
Networks, environment, build and checks as onsetscale_c / percband (wrapper after setup_env; seg_i/seg_j equal to seg_<seed>.npz).
State pre only (T from b_pre). Pairs: field pairs with an onset before stimulation (onsetscale part O pairs). Graph: segments with
T >= 1e-14, boreholes as conduits; critical bond = weakest segment of the widest path (maximum spanning tree, computed once per network and
scenario; ties by rounded log T then segment id). Type as onsetscale (core, background >= 8 m, background < 8 m, damage, borehole), and for
core bonds the family (S1, S3) and whether the segment is an open patch or a closed (sealed) patch.

Scenarios (log10 T changes applied to segment T before building the graph):
- BASE: unchanged. Gate: BASE must reproduce onsetscale C1b counts exactly; otherwise stop and report.
- S1+1, S1-1: S1 core open-patch segments x 10, / 10.
- S1gap-13, S1gap-12: S1 core closed patches given log T -13 or -12 (conductive constrictions, as the generator's gap_logT option)
  instead of -15.
- S3+1, S3-1: S3 core segments x 10, / 10.

## Readings
- Per scenario: share of core critical bonds (connected pairs), with the family split; share of pairs connected.
- CORE CONTROL ROBUST if the core share is >= 50 % in every scenario; FAMILY-SPECIFIC if it is >= 50 % in all but drops below 50 % in a
  scenario that changes one family only; SENSITIVE if it falls below 50 % in two or more scenarios. Descriptive: which family carries the
  core bonds in BASE.

## QC and rules
QC record (key qc) in the output: dfnhm.qc.settings(), environment, seeds, scenario definitions, input hashes. No flow is solved.
Outputs out/coregap/ (c_bonds.csv, summary.json); new names; frozen with chattr +i and a SHA-256 manifest. Tags (Bernard, laptop):
coregap-prereg-20261230 on this commit; coregap-results-20261230 on the results commit. Anything decided after seeing results is descriptive.
