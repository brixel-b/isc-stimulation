# v9 — best model (designated 3 December 2026)

**Terms.** *Interval pair*: a cross-hole source interval and a monitoring interval (formerly "link"). *Realisation*: one random draw of the network (formerly "network"). *Targeted zones*: openings on the fault zones each stimulation targeted (formerly "real zones"). *Control* (C1): the same openings on a different fault zone (formerly "misplaced zone"). File and variable names keep the old terms. *Coverage*: number of realisations in which an interval pair passes the v1.3 fit; per-pair claims use pairs covered by ≥ 5 realisations (decision 3 Dec 2026).

2D stochastic DFN toy model of the Grimsel ISC stimulation experiments: how local, injection-induced changes in the hydraulic
properties of stimulated fault patches affect network-scale flow and connectivity. Conditioned to match **trends and patterns,
not individual values**. Kinematic ("static time-lapse"): openings are imposed and apertures frozen during the synthetic tests;
there is no hydro-mechanical coupling, so the stimulation injections themselves are not simulated.

- Code version: git tag **`v9-best`** (repository `audited`, branch `v9`). `git checkout v9-best` returns to this exact version.
- Earlier versions: tags `v6-final`, `v7-final`, `v8-final`.
- Full history of methods, decisions and corrections: the running log (Claude Docs, "ISC DFN log").

## How to run (from `dfnhm/examples`)

| Command | What it does | Time (8 cores) |
|---|---|---|
| `python run_v9_best.py verify` | rebuilds 4 held-out networks from seed and checks them against the archived run | < 1 min |
| `python run_v9_best.py analyse` | pre-registered held-out tests T1–T4 + reported statistics on the archived run | 5–15 min |
| `python run_v9_best.py figures` | all v9 key figures into `figures_out/` | 15–30 min |
| `python run_v9_best.py simulate --tag _v9_rerun` | re-simulates the held-out ensemble (targeted zones and control: other fault zone) with the fixed v9 parameters | 1–1.5 h |
| `python run_v9_best.py all --tag _v9_rerun` | simulate + analyse + figures for a new tag | 1.5–2 h |
| `python run_v9_best.py recalibrate` | the full original pipeline (`run_v9.py`: calibration, λ grid, held-out, sensitivities); run it in a fresh copy, since it resumes from existing outputs | ~8 h |

`simulate` never overwrites: a new `--tag` is required. Reproducibility was checked: networks rebuilt from seed give interval
transmissivities identical to 1e-15 log and identical openings for every stimulation.

Requirements: Python ≥ 3.10, numpy, scipy, pandas, matplotlib (the same environment as the v7–v9 laptop runs).

## Model definition

**Network.** 80 × 80 m section in the INJ/PRP plane (`sitesec.py`), fault cores S1 (×3) and S3 (×2) explicit, power-law
damage-zone and background fractures (`concept_model.py`), Barton–Bandis apertures under a fixed stress field, grid 0.5 m,
boreholes as line sources.

**Transmissivity structure (M14).** Each non-core fracture gets log T = −9.4 − 2.4 log x + 1.9 ε from its 3D perpendicular
distance x to the nearest core (Bernard's single-hole trend; x_2D = 1.04 x_3D for S1, 1.01 for S3; x ≥ 0.05 m). Cores:
S1 −8.6, S3 −7.7, σ 1.41. Clipped to [−13.5, −5.4], then one overall shift. Intervals conditioned to the permanent-setup
pulse-test T0.

**Stimulation rule (v8 rule, rev 1a).** For each stimulation (HS2, HS4, HS5, HS3, HS8, HS1), the targeted fault zone's core
within 1.5 m of the injection interval gets an aperture increase δ, solved so the model interval matches the pulse-test gain
(b1 − b0). For HS5 the S3.2 trace misses INJ1.P3, so the fractures crossing the interval are added. Beyond 1.5 m, on the same
zone only: δ·exp(−(d − 1.5)/λ). No other fracture is changed.

**Fitted parameters (4).**

| Parameter | Value | How |
|---|---|---|
| M14 shift | +4.0 log | pre-stimulation cross-hole calibration (grid −0.5 to 4.0; at the grid edge) |
| source height H | 5 m | same calibration (5/10/20/40) |
| line vs point source | line | same calibration |
| λ (stimulation reach) | 5 m | mean field ΔlogD (0.427) on calibration seeds 3–26 |

**Fixed from data.** Pulse-test apertures (pre and post), interval T0, off-fault T trend and scatter, shear-zone T, field link
table v12 (23 usable interval pairs, Theis protocol v1.3), Krietsch et al. (2019) stress tensor.

**Main assumptions.** 2D section of a 3D system; kinematic openings; openings on fault cores only; no closure anywhere;
damage-zone density assumed (not data-derived); +4 shift absorbs 2D connectivity and the single-hole/cross-hole scale effect.
The full register (F1–F11, M1–M14) is in the log.

## Procedure (pre-registered)

1. Calibration on pre-stimulation data only (seeds 3–8).
2. λ chosen on calibration realisations (seeds 3–26).
3. Held-out tests on realisations 27–50:
   - T1: ΔlogT within [0.155, 0.309];
   - T2: ΔlogS within [−0.315, −0.061];
   - T3: fraction of interval pairs with rising flow dimension within [0.43, 0.84] and median Δn > 0;
   - T4: targeted zones > control (other fault zone, C1) in ≥ 90 % of realisations with Wilcoxon p < 0.01.
4. Sensitivities (trend without ND's tests; σ = 1.0; σ = 2.5), each recalibrated, held-out 27–42.

## Results (`out/concept_campaign/v9_results_table.csv`)

| | field | v9 | no ND | σ 1.0 | σ 2.5 |
|---|---|---|---|---|---|
| ΔlogD | 0.43 | 0.48 | 0.45 | 0.44 | 0.44 |
| T1 ΔlogT | 0.24 | 0.28 ✓ | 0.27 ✓ | 0.29 ✓ | 0.27 ✓ |
| T2 ΔlogS | −0.19 | −0.17 ✓ | −0.12 ✓ | −0.14 ✓ | −0.13 ✓ |
| T3 rising n | 0.65 | 0.50 ✓ (weak) | 0.33 ✗ | 0.30 ✗ | 0.17 ✗ |
| T4 vs control | | 21/24 ✗ | 14/16 ✗ | 14/16 ✗ | 13/16 ✗ |
| per-pair ρ, all fitted pairs | | +0.51 | +0.55 | +0.40 | +0.53 |
| per-pair ρ, pairs fitted in ≥ 5 realisations | | +0.38 (9 pairs, p 0.31) | | | |
| λ (m) | | 5 | 6 (edge) | 6 (edge) | 6 (edge) |

Reported, not tested: log(D/D0) vs D0 slope −0.40 (field −0.39; control −0.18). Post-hoc backbone diagnostic: the targeted-zone
advantage survives accounting for backbone share.

**Supports:** bulk D, T, S changes; "slow interval pairs gain most"; location of opening matters.
**Does not support:** flow-dimension rise; reductions on interval pairs (the model cannot produce them); per-pair agreement (weak on well-covered pairs); absolute T (needs the +4 shift);
seismicity, deformation and stimulation-period pressure patterns (not modelled).

## Files

- Model: `sitesec.py`, `concept_model.py`, `kinematic.py`, `proto_domain.py`, `../dfnhm/` (flow solver, fitting)
- Pipeline: `calib_v9.py`, `run_v9.py`, `run_v9_best.py`, `v9_best_config.json`
- Analysis: `analyse_v9.py` (T1–T4), `analyse_v7.py` (helpers), `backbone_v9.py` (post-hoc)
- Figures: `fig_v9_key.py` (v9_null, v9_split, v9_links), `fig4_dfn_v9.py`, `plot_interval_T_stim_v9.py`,
  `fig_fits_vs_model_v8.py` (FTAG=_v9_test), `fig_v9_lam_backbone.py`, `fig_v9_D0.py`, `fig_v9_Tmaps.py`, `fig_v9_transects_fit.py`
- Archived results: `out/concept_campaign/site_v9_test_parts`, `site_v9_testC1_parts`, `site_v9s_*_test*_parts`,
  `v9_*_choice.json`, `calib_v9*_summary.csv`, `v9*_heldout.*`, `v9_backbone.*`, `v9_results_table.csv`
- Data: `data/` (field link table v12, pulse-test apertures, interval coordinates, σ table), `data/rawcri_v12/` (field fits for figures)

## Post-processing after designation (3–4 Dec 2026; git tag `v9-best-postproc`)

All post-hoc, definitions logged before computing; networks rebuilt from seed in the cloud (no new transient runs).

| Analysis | Script | Main result |
|---|---|---|
| Q1 change vs distance | `q1_distance_v9.py` | field: pairs with a stimulated end +0.54, others (2–9 m away) +0.18 |
| Coverage diagnosis | (log) | quality gate rejects short derivative spans; not a bug |
| Q2 active flow network | `q2_connectivity_v9.py`, `fig_q2_v9.py` | superseded by Q2b (ad hoc measures) |
| Q2b backbone and channelling | `q2b_backbone_v9.py`, `fig_q2b_v9.py` | section permeability +0.18 (control +0.075) log; d_Q/P21 +7.9 % (control −0.4 %); backbone unchanged |
| Q2c robustness | `q2c_robust_v9.py` | channelling decrease holds in all sensitivity variants; vanishes without the core contrast (mechanism) |
| Q2d network families | `q2c_robust_v9.py fam_*` | holds in sparse, dense, short, long families at section scale |
| d_Q verification | `verify_dQ.py` | analytical cases to 1e-9; boundary convention irrelevant |
| Q4 evidence tables | `q4_evidence_v9.py` | all recorded monitoring intervals pressurised; clear permanent change only where peak ≥ 1.8 MPa (post hoc) |
| Supplementary figure | `fig_q5_robustness.py` | q5_robustness |

The flow-channelling indicator is the 2D form of d_Q (Maillot et al., 2016, WRR 52, 8526–8545): d_Q = (1/A)(Σ L_f Q_f)² / Σ L_f Q_f², normalised by P21.

## Protected outputs and post-processing (6 December 2026)

- Code tag **`v9-postproc-2026-12-06`**: v9 model code unchanged from `v9-best`, plus all post-processing and figure scripts of 4–6 Dec
  (`dfnhm/examples/*_v9*.py`, `postproc_2026-12-06/`). The v9P scenario wrapper (`sitesec_path.py`) adds a scenario without changing `sitesec.py`.
- **Outputs**: 446 files (all `site_v9*_parts` runs incl. sensitivities and v9P, all `*v9*` tables in `out/concept_campaign`, v9 figures and
  tables in `figures_out/`) are listed with SHA-256 checksums in `MANIFEST_v9_outputs.sha256` and made immutable on disk (`chattr +i`).
- **Check**: `python check_v9_outputs.py` (all files present and unchanged). **Restore**: unpack `v9_outputs_2026-12-06.tar.gz` in the repository root.
- **Back to v9 in one command**: `git checkout v9-postproc-2026-12-06`, then `cd dfnhm/examples && python run_v9_best.py verify`.
- New scenarios (v10 onward) run on branch `v10` and write only to new `site_v10*` tags; they never modify v9 files.
- To edit a protected file deliberately: `chattr -i <file>` first (root).
