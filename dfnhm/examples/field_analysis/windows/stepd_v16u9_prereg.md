# Step D baseline on the v16u9 reference, 9 field-like networks, with a v16u8 control — registration (1 Jan 2027)

Approved by Bernard, 1 Jan 2027 02:35 (plan "Step D baseline re-scored on v16u9"). Tag stepd9-prereg-20270101 (Bernard, laptop) before the run;
stepd9-results-20270101 after. Measures and bars are those of baseline_prereg.md (24 Dec 2026, tag baseline-prereg-20261224), unchanged.

## Why
Modelling v3 states two baseline results that were computed on v16u8 only: step D not adequate (D1 onset RMS 0.59 against <= 0.5, 13 networks
27-50) and the model more channelled than the field (83 % of accepted model fits at the lower bound n = 1, field median n 1.29, 7/37 fits at
the bound). The reference is now v16u9 (30 Dec) and the paper uses 9 field-like networks. This registration re-scores step D on them.

## Sets (both on networks 27, 59, 87, 194, 199, 202, 218, 231, 247)
| Set | Pre-stimulation state | Switches |
|---|---|---|
| v16u9 (primary) | b_pre, s_pre of out/scen_gk9_v29_link/v16u8/seg_<seed>.npz | P2N_BC=noflow, OVR_SITESEC=sitesec_v17, IV_T0=refit_v2, LINK_FILE=out/link_inj2p4_v1.json |
| v16u8ctl (control) | b_pre, s_pre of out/scen_gk9_v28/v16u8/seg_<seed>.npz | P2N_BC=noflow, OVR_SITESEC=sitesec_v16, IV_T0=refit_v2, no LINK_FILE |

The states are the registered ones, read from the frozen files (not rebuilt), so they are exactly those of the stimulation results.
The network is rebuilt with the switches only to run the flow model; its segment topology (seg_i, seg_j) must equal the stored one,
else the run stops. Global scaling: out/p2n/v16u8_L160_noflow/2a_choice.json (+3.0, H 20 m, line source), as in both scen runs.

## Measures and bars (unchanged from baseline_prereg.md, section 3-4)
D1 onset RMS over field-responding pairs in the section (model-silent pair = 1.0 log), all (primary) and held-out: ensemble median <= 0.5.
D2 share of field-silent pairs also silent in the model, all (primary) and held-out: ensemble median >= 0.6.
D3 per-source median Barker n (free in [1, 3], field window, fit accepted if rms_p <= 0.1 and rms_d <= 0.2) for INJ1-1, INJ1-4, INJ2-4: ensemble median < 2.
D4 edge flags: ensemble median <= 10 % for both.
Verdict per set: BASELINE ADEQUATE if D1-D4 are met, else BASELINE NOT ADEQUATE with the failed bars.

## Channelling measure (added, defined now)
Share of accepted model fits (all fitted pairs, all networks pooled) with n <= 1.001 ("at the lower bound"), and their median n; against the
field (7/37 at the bound, median 1.29, TW analysis). On the 24 Dec records (out/baseline_v1/v16u8) this definition gives 0.824 of 484 fits,
the value reported as 83 %. Reported, no bar.

## Attribution (descriptive)
v16u9 vs v16u8ctl on the same networks = effect of the link. v16u8ctl on the 9 vs the 24 Dec step D on the 13 = effect of the ensemble
(and of the refit interval T, IV_T0=refit_v2, which the 24 Dec run did not use). Reported as differences of ensemble medians, no test.

## Already known (disclosed)
- The 24 Dec readings on 13 networks (summary above). Only network 27 is in both ensembles; the 8 E1 networks were never scored in step D.
- The 9 networks were selected on stimulation signatures (s1 > 0.02 and dS < -0.02), not on onsets or silent pairs.
- v16u9 first look (30 Dec): inj2p4 pairs' onset misfit 0.30 -> 0.29 (pre), response agreement 74.9 -> 81.9 %, computed on the same 9
  networks with another onset rule; D1-D3 themselves have not been computed on these networks.

## QC (standing rule)
Each record stores qc: dfnhm.qc.settings(), SITE_DX, L_MIN, time grid (t_min 1 s, 12 steps per decade, t_max = t* per source), the link
file's SHA-256 (v16u9), and transient_qc for sources inj1p1, inj1p4, inj2p4, prp1p2 on the state used, gated with dfnhm.qc.gate().
A failed check stops the network's run.

## Run
Script baseline_v2.py (committed with this file; smoke test on network 27 up to the model run, writing nothing and printing no measure, because stored states exist only for the 9 networks). Outputs out/stepd_v16u9_v1/<set>/r<seed>.json and summary.json, frozen with chattr +i and
MANIFEST_stepd9_20270101.sha256 at the repository root. Nothing after the run changes a measure, bar or ensemble; anything added is descriptive.
