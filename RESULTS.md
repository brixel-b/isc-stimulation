# Results register (21 Dec 2026, updated after XR)

Each claim the paper may make, with its number, where it comes from and its status. Scripts and outputs: SCRIPTS.md. Status: **ready** (can be written), **provisional** (needs the listed step), **dropped** (not to be claimed).

| # | Claim | Number | Source (tag) | Status |
|---|---|---|---|---|
| F1 | Main backbone order preserved (ranks of distance-corrected speed before vs after) | H1: Kendall τ 0.87, n 41, permutation p < 0.0001 (post hoc without log r: τ 0.82) | XS (xs-results-20261216) | ready |
| F2 | Existing connections became faster: model-free response time t50 shorter | H2: apparent diffusivity D_a = r²/(4 t50) ×1.46 [1.18, 1.68] (t50 about 32 % shorter), n 41 pairs, 7 sources; Wilcoxon p 6×10⁻⁸; source sign-flip p 0.0078 | XS (xs-results-20261216) | ready; no fit window involved |
| F3 | Weakly coupled pairs gained most strength (convergence) | H3: Spearman ρ(Δlog s, pre log s) −0.47 vs noise-only null 2.5 % −0.34, p 0.005, n 42 | XS | ready |
| F4 | New couplings do not sit preferentially near the seismicity | H4: OR 1.10 per SD of seismic share, p 0.97, not supported | XS | ready (negative); supports "largely without seismicity" |
| F5 | New couplings far outnumber lost ones | 13 new vs 2 lost after rate rescaling (primary 12 vs 2, p 0.013) | XS, descriptive | ready |
| F6 | No overall shift in transmission ratio | H5: ×1.15, source-level p 0.17; H6 marginal (ρ −0.34 vs −0.33) | XS-2 (xs2-results-20261216) | ready |
| F7 | Cross-hole diffusivity rose | CS curve shift: log D +0.52 (×3.3), KR p 0.028, 18/19 up, 4 sources; agrees with derivative peak times (ρ 0.82) and model-free t50 (ρ 0.65). Not established without INJ1-1 (p 0.17) | CS (cs-results-20261221) | ready as supporting; state the INJ1-1 sensitivity |
| F8 | Stimulated intervals gained; tighter ones gained more (consistent descriptive trend) | slope of log(k/k0) on log k0 −0.46, R² 0.75, OLS p 0.026, permutation p 0.01 (n 6); α = 1e-5: −0.37, p 0.10 (perm. 0.06); leave-one-out −0.35 to −0.56, p 0.03–0.11 (perm. 0.008–0.07); fig_k_k0_robustness_v2 | PR (pr-results-20261216); audit M2 | ready as descriptive trend, n 6, both p values (Bernard 22 Dec) |
| F9 | Cross-hole transmissivity rose; storativity change not established | CS: log T +0.32 (×2.1), KR p 0.009, Holm 0.018, 19/19 pairs up, 4 sources; S −0.13 (p 0.39). Sensitivities: same-shape pairs only supported (Holm 0.035); without INJ1-1 p 0.078; pressure only Holm 0.068. Cross-checks: derivative plateau ratio agrees (median difference −0.01). Theis fits (v12 not reproducible; XR common windows biased low) are not used | CS (cs-results-20261221) | ready with caveats: 4 sources; INJ1-1 rate changed ×4 (linearity assumed) |
| F10 | Size of single-hole changes | per-interval Δlog k in out/pr/intervals.csv, about ±0.5 log | PR | provisional: compliance between Jan and Mar and post C_eff for PRP1-2 to confirm |
| F11 | Ceiling permeability k* | log k* −13.4 [−14.8, −10.6] | PR, descriptive | provisional: tentative extrapolation only |
| F12 | Most seismic stimulations (HS4, HS5) gave the smallest local gains | INJ1-4 +0.25, INJ1-3 +0.29 (α = 1e-5: +0.10, +0.54; still the two smallest of six) | PR | descriptive; caveats: n 6, INJ1-4 post fit POOR, partly confounded with F8 (Bernard 22 Dec) |
| F13 | Changes at unstimulated intervals not controlled by distance or stimulation pressure | P1 and P2 not supported on refit data | dk_conn (dkconn-results-20261215, rerun on PR) | ready (negative) |
| F14 | Flow geometry changed at one pair | one clear change of flow path (INJ2-4 → INJ1-5), plus two pairs flagged by the rule that noise or late-time scatter may explain (INJ2-4 → INJ2-2, INJ2-1); fig_cs_changed_v3 | CS shape classes | descriptive (Bernard 22 Dec) |
| M1 | Models predict pre-stimulation cross-hole pressure responses out of sample | kappa 0.53 (M-B), 0.55 (v15), p < 10⁻⁴ | pairs test P1 (pairs-results-20261215) | ready |
| M2 | Opening at event locations reproduces the network diffusivity gain and S drop; rotated clouds give about a third | 46/48 networks; weakens with a no-flow edge (p 0.08) | v6 ensembles (v6-final) and later checks | provisional: rescore against revised field targets |
| M3 | Stimulation merges intervals into the connected cluster rather than rerouting the backbone | conductive fraction +0.4 to 2.7 %; most opening off the backbone | perc/P2M analyses | provisional: backbone checks (uniform conductance, key-bridge flow share) |
| M4 | Which pairs gain couplings | M-B p 0.030, v15 p 0.067 | pairs test P2 | dropped (not robust) |
| M5 | Which individual links changed most | swap tests p 0.6–0.7 | v6 checks | dropped |
| M6 | Which stimulation enhanced connectivity most | Phase 3 attribution | p3-mb / p3-v15 results | forward hypothesis only, not a result |
| D1 | Network-scale log(D/D0) vs log D0 trend | — | — | dropped (Bernard, Dec 2026) |

Campaign facts used throughout: stimulations 8–15 Feb 2017; post pulse and single-hole tests 6–10 and 13–15 Mar; post cross-hole tests 7 Mar (one) and 15–16 Mar; changes measured are residual, 19–26 days and more after stimulation.

Decision 22 Dec 2026 (Bernard): F7 and F9 stay on the pre-registered 19 usable pairs (4 sources; always worded "19 pairs from 4 sources"). Sensitivity with all 22 determinable pairs, including the 3 shape-changed ones: T +0.32 (KR p 0.015, 22/22 up), D +0.51 (p 0.071, 20/22 up), S −0.19 (p 0.18); audit/cs_all22_sensitivity_20261222. F14 reworded (Bernard 22 Dec).

Input amendment 1 (22 Dec 2026, approved by Bernard; audit/AMEND_pre_records_20261222.md, tag inputs-amend1-20261222): pre records of PRP2-2 (wrong test; now SW_CRI_PRP22_2, 50 mL/min, same rate as post), INJ1-1 (start 61 s late) and PRP1-1 (not in the logs) recut from the continuous logs. Results side by side (frozen -> amended; tag amend1-xs-results-20261222): H1 tau 0.87 (n 41) -> 0.86 (n 46); H2 x1.46 [7 sources, sign-flip 0.008] -> x1.39 [8 sources, 0.004]; H3 rho -0.47 (p 0.005) -> -0.56 (p 0.001); H4 OR 1.10 not supported -> same; new vs lost (primary) 12 vs 2 -> 13 vs 1; H5 x1.15 -> x1.39, no shift (source p 0.10); H6 rho -0.34 -> -0.51, supported. CS preview without bootstrap (audit/inputs_amend1/cs_a1_quick.csv): only the 5 INJ1-1 pairs move (T within 0.02, D within 0.07); T +0.32 (p 0.009), D +0.52 (p 0.028), S -0.13 (p 0.38) on 19 pairs; 22-pair sensitivity T +0.32 (p 0.020), D +0.51 (p 0.071). Full CS run with bootstrap still to be completed. Which set becomes the main result: Bernard's decision.
