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
| F7 | Diffusion became faster (cross-hole) | XR refit (16 usable pairs, 3 sources): log D +0.12, source-level p 0.36; pair-level Wilcoxon p 0.039; 12/16 up. Old v12 values (+0.43, p 0.040) are not reproducible from the repository | XR (xr-results-20261221) | provisional: direction consistent, size and significance not established; INJ1-1 pairs excluded by the common-window rule (see F9) |
| F8 | Stimulated intervals gained; tighter ones gained more | slope of log(k/k0) on log k0 −0.46, R² 0.75, p 0.026 (n 6) | PR (pr-results-20261216) | ready |
| F9 | Cross-hole transmissivity rose, storativity fell | XR: log T +0.08 (p 0.64), log S −0.06 (p 0.58), both NOT ESTABLISHED; all sensitivities agree (Holm p ≥ 0.47) | XR (xr-results-20261221) | not established. The common-window rule drops pairs whose response arrives and peaks much earlier after stimulation (all 8 INJ1-1 pairs), i.e. the largest changes; per-campaign windows (S4) give log D +0.27 (p 0.16) |
| F10 | Size of single-hole changes | per-interval Δlog k in out/pr/intervals.csv, about ±0.5 log | PR | provisional: compliance between Jan and Mar and post C_eff for PRP1-2 to confirm |
| F11 | Ceiling permeability k* | log k* −13.4 [−14.8, −10.6] | PR, descriptive | provisional: tentative extrapolation only |
| F12 | Most seismic stimulations (HS4, HS5) gave the smallest local gains | INJ1-4 +0.25, INJ1-3 +0.29 | PR | ready, descriptive |
| F13 | Changes at unstimulated intervals not controlled by distance or stimulation pressure | P1 and P2 not supported on refit data | dk_conn (dkconn-results-20261215, rerun on PR) | ready (negative) |
| M1 | Models predict pre-stimulation coupling out of sample | kappa 0.53 (M-B), 0.55 (v15), p < 10⁻⁴ | pairs test P1 (pairs-results-20261215) | ready |
| M2 | Opening at event locations reproduces the network diffusivity gain and S drop; rotated clouds give about a third | 46/48 networks; weakens with a no-flow edge (p 0.08) | v6 ensembles (v6-final) and later checks | provisional: rescore against revised field targets |
| M3 | Stimulation merges intervals into the connected cluster rather than rerouting the backbone | conductive fraction +0.4 to 2.7 %; most opening off the backbone | perc/P2M analyses | provisional: backbone checks (uniform conductance, key-bridge flow share) |
| M4 | Which pairs gain couplings | M-B p 0.030, v15 p 0.067 | pairs test P2 | dropped (not robust) |
| M5 | Which individual links changed most | swap tests p 0.6–0.7 | v6 checks | dropped |
| M6 | Which stimulation enhanced connectivity most | Phase 3 attribution | p3-mb / p3-v15 results | forward hypothesis only, not a result |
| D1 | Network-scale log(D/D0) vs log D0 trend | — | — | dropped (Bernard, Dec 2026) |

Campaign facts used throughout: stimulations 8–15 Feb 2017; post pulse and single-hole tests 6–10 and 13–15 Mar; post cross-hole tests 7 Mar (one) and 15–16 Mar; changes measured are residual, 19–26 days and more after stimulation.
