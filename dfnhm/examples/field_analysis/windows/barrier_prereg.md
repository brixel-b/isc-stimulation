# barrier_prereg (31 Dec 2026): pre'' = pre' + a local barrier on the INJ1-1 -> PRP3-1 route (v16u9b)

Committed before running `barrier_v1.py`. Bernard (00:49): local barrier, not a zone-wide change; 5 m length budget; no mapped
feature to place it on ("heterogeneity along the fault and/or a generally low transmissivity"), so placement is by the rules below.
Motivation (prp3p1_margin_v2, STRONG): pre' gives 19-34 kPa at PRP3-1 in the January INJ1-1 test, field shows no change beyond drift.
Networks: 27, 199, 218, 247 (field-like v16u9). Model settings as seq_flowpaths_v3 / scen_v29_seq. Results labelled DESCRIPTIVE
where the choice was made after seeing results (the motivation is); the acceptance criteria below are fixed now.

## Stage 1: build the barrier (barrier_v1.py)
1. States from out/scen_gk9_v29_seq/v16u8/seg_<seed>.npz. Excluded from sealing: borehole segments; any segment whose aperture
   differs between pre and any step state (stimulation patches and bridges); protected segments = the widest paths (max spanning
   tree on log T, ties by segment id, as seq_flowpaths_v3) in pre of every field pair that RESPONDS in January (out/windows/pairs.csv)
   and is simulated by the model (M.pairs).
2. Loop: widest path INJ1-1 -> PRP3-1 in the current pre''; among its segments that are not excluded, seal the one with the smallest
   log T (ties by rounded log T, then segment id) by setting its aperture to give log T = -15 (as sealed fractures); run the January
   INJ1-1 source transient (as prp3p1_margin) and test the PRP3-1 response with the windows library and the field noise (M.sig).
   Stop when PRP3-1 does not respond. Budget: total sealed length <= 5 m; if the budget is reached with PRP3-1 still responding,
   the network FAILS (no barrier). If no candidate is left on the widest path, FAIL.
3. QC: transient mass balance (dfnhm.qc.transient_qc) of every INJ1-1 solve, gated; settings stored.
4. January check (pre''): all 12 January sources simulated in pre'' and pre' (same code); per pair the model response flag; report
   pairs whose flag changes between pre' and pre'', separately for field RESPONDS / NO RESPONSE / ND pairs.
Output: out/barrier_v1/barrier_<seed>.json (sealed segment ids, lengths, log T before), summary.json, jan_check.csv.

## Stage 2 (separate script, own commit, after Stage 1 is reviewed): sequence with the barrier
The barrier segments are sealed in pre'' and in every step state (they are outside all patches and bridges by construction); the
prescribed stimulation changes are unchanged (no recalibration). All repeat cross-hole tests are rerun as scen_v29_seq (QC gated).

## Acceptance (fixed now)
A network's pre'' is ACCEPTED if (a) stage 1 succeeds within 5 m, (b) INJ1-1 -> PRP3-1 does not respond in pre'', after HS2 and after
HS1 (stage 2), and (c) no field-RESPONDS January pair loses its model response in pre''. Otherwise it is reported and not used.
Reported for accepted networks (stage 2): field-like criteria (fieldlike_v16u9_v1 rules) and the main results (dated changes, step
increments) against v16u9.
