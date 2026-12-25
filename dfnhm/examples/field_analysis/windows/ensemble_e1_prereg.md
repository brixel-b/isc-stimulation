# Ensemble E1: how common is a field-like bridge configuration? (fixed 25 Dec 2026, before any run)

Status: DESCRIPTIVE (procedure fixed before running; no registration of a decision rule). Requested by Bernard (25 Dec, 07:36).

## Question
In v16u8 networks (G1 generator, default parameters, step-A scaling +3.0 / H 20 / line source, 160 m domain, closed edge), how often does a
realistic, best-placed reactivation (K9o: <= 5 m of sealed fracture per stimulation, hydraulic bridge rule of scen_v18) reproduce the field
cross-hole signature, and what do the field-like networks look like when pooled?

## Procedure (scen_v24.py = scen_v18 + topology screen first)
- Seeds 51-250 (new; G1 used 27-50, scaling 3-26). Model v16u8, P2N_BC=noflow, K9_BUDGET 5 m, states K0 and K9o, relative to pre'
  (generator-sealed fractures closed).
- Topology screen (step C rule): a seed is used if <= 2 field-responding pairs have no flow path (log T > -14) with the step-A choice.
  Failing seeds are recorded (passes=false) and not simulated.
- Signatures: scen_sig_v3 (s1-s6). Theis dlog T, dlog S per pair (pairs fitted in pre' and K9o); dlog D = median of per-pair dlog T - dlog S;
  onset-based dlog D_app = median of per-pair log(t_on pre' / t_on K9o) over field both-epoch pairs (signature filter).

## Outputs and summary (ensemble_e1_summary.py, written before the run)
1. n seeds screened, n passing.
2. Field-like networks: s1 > 0.02 and dlog S < -0.02 (as used on 24-25 Dec); share among passing seeds with a Clopper-Pearson 95 % interval.
   Also reported: share with s1 > 0.02 alone and with dlog S < -0.02 alone; the 13 G1 networks (1 field-like) are reported separately, not pooled.
3. Pooled pair-level comparison over the field-like networks: median per-pair dlog T, dlog S, dlog D, onset change, with a bootstrap over
   networks and sources (resample networks, then sources within them), against the field values with the source bootstrap.
4. Bridge description per field-like network: stimulations with a bridge, sealed length, targets.

## Not decided by this run
Whether the bridge mechanism enters the paper as more than a proof of concept; that is Bernard's decision after seeing the summary.
