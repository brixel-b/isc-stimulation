# Phase 2a global calibration of the v16u9 reference on its pre′ baseline — registration (1 Jan 2027)

Approved by Bernard, 1 Jan 2027 (option 1 at 11:53: keep pre′ and recalibrate; plan "Recalibrate the global scaling on the pre′ baseline
of v16u9"). Tag p2npp-prereg-20270101 (Bernard, laptop) before the server run; p2npp-results-<date> after.

## Why
The global calibration (+3.0 shift, H 20 m, line source; out/p2n/v16u8_L160_noflow/2a_choice.json, 23 Dec) was fitted on G1: generator-sealed
fractures carry flow, sitesec_v15 with JGR interval T, no inj2p4 link. Every stimulation result (G2, K9o2, GK9o2m, v16u9, stepd9) starts
from pre′ of v16u9: sealed fractures closed along their whole length (median 25 % of network length, stepd_g1_v1), refit interval T for the
six stimulated intervals, inj2p4 link. Step D on the same 9 networks: G1 0.61, pre′ 0.68 (descriptive, 1 Jan). This run calibrates exactly
the model in use.

## Procedure (as registered on 22-23 Dec, p2n_prereg.md and p2n_v16u8_prereg.md, except the state)
- Grid: shift −0.5 to +4.0 in 0.5 steps; H 5, 10, 20, 40, 60, 80, 120 m; line source 0 and 1; networks 4, 7, 9, 12, 13, 17, 19, 20
  (the screened networks of the 23 Dec calibration) = 1,120 cells.
- Cell objective: mean squared residual over the fitted rows (onsets, Theis log T and log S of the fitted pairs) at multipliers 0;
  noresp = fitted responding pairs silent in the model (reported). Choice: smallest median objective over the 8 networks.
- Edge rule: if the best shift is at the edge of the grid, add a shift 0.5 beyond it (all H, lines, networks), up to 4 times.
- Ties (standing rule 2): objective rounded to 1e-9, then line, shift, H ascending.
- Changed: each cell is scored on pre′ at that cell's shift (preprime.build; the conditioning T0 × 10^shift is shared over the open
  fractures), with the v16u9 set-up: v16u8 generator, sitesec_v17, IV_T0=refit_v2, LINK_FILE=out/link_inj2p4_v1.json, P2N_BC=noflow,
  160 m section.

## Checks done before registration
- preprime.build reproduces the registered pre′ states of out/scen_gk9_v29_link for the 9 field-like networks at +3.0/H 20/line 1
  bit for bit (b and s, relative difference 0.0; check_preprime_v1.py, out/preprime_check_v1.json). Interval conditioning: max |dev|
  1.34e-8 log over 153 cases. The check's own bar of 1e-8 was set too tight and is reported as failed in the file; the states are
  identical, so the registered states themselves carry this floating-point floor. (The docs' "within 1e-8" is corrected to 1.4e-8.)
- Smoke test of one cell (+3.0, H 20, line 1, network 4): QC passed, 48 s on one core. Values not printed.

## QC (standing rule)
Each cell stores dfnhm.qc.settings(), SITE_DX, L_MIN, scheme, time grid, the switches, and transient_qc for inj1p1, inj1p4, inj2p4,
prp1p2 on pre′, gated with dfnhm.qc.gate(): a failed cell writes no file, and the run stops before the choice.

## Reading (fixed now)
- Report: the chosen (shift, H, line), its median objective, the runner-up and margin, the rank and objective of the 23 Dec choice
  (+3.0, 20, 1) on pre′, the noresp of both.
- If the choice equals +3.0/H 20/line 1: the calibration holds on pre′; the stimulation results need no rebuild.
- If it differs: stop. The rebuild (states, field-like selection, E1) is a separate plan and registration. Nothing is rebuilt here.

## Run
p2n_run_v2.py on the Hetzner server (REPRODUCE_p2n_pp.md). Outputs out/p2n_pp_v16u9/2a/<shift>_<H>_<line>_<seed>.json (JSON, no
pickles), 2a_summary.csv, 2a_choice.json; copied back as a tarball, unpacked with extract_results.py, frozen with chattr +i and
MANIFEST_p2n_pp_v16u9_<date>.sha256. Nothing after the run changes the grid, objective, networks or rule.
