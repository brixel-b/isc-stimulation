# Audit of isc_dfn_v4_final (2026-12-01)

All switches below default to the v4 behaviour. With default settings the patched code reproduces
the original results (seed 3: max |Δlog D| = 1e-6 over all links, no response flips).

## Code changes

| File | Change | Default |
|---|---|---|
| `dfnhm/dfnhm/model.py` | `LinearTransient.solve(dt, rhs, refine=3)`: cached LU + iterative refinement, used by `run()` and the QC | always on (no effect on v4 results) |
| `dfnhm/examples/sitesec.py` | `BH_STORE=field`: packed intervals get a field-like compliance `C_IV` (default 1e-10 m³/Pa, ≈20 L at 5e-9 1/Pa) instead of the matrix-storage share | `model` |
| `dfnhm/examples/sitesec.py` | `SM_DIST=area`: matrix storage per unit rock area (Ss/ρg divided by the local fracture-length density, 2 m cells) instead of per metre of fracture | `length` |
| `dfnhm/examples/sitesec.py` | `DT_PER_DEC`: time steps per decade in the cross-hole tests | `12` |
| `dfnhm/examples/sitesec.py` | `T_INJ2P4`: INJ2.P4 interval T (the 5e-6 used is a lower bound). No effect found: the source pressure is controlled by the network beyond 0.5 m | `5e-6` |
| `dfnhm/examples/proto_domain.py` | `MATCH_SRC_DP=1`: each test is rescaled (linear model) so the model source overpressure equals the field value, pre and post | off |
| `dfnhm/examples/concept_model.py` | `BG_BUFFER=1`: background fracture centres also in a buffer of lmax/2 (20 m) at the same density | off |
| `dfnhm/examples/run_var.sh` | Runs one 16+16 ensemble chunk with extra settings, e.g. `./run_var.sh _c_match events MATCH_SRC_DP=1` | |

## Checks run on v4

- Coupled HM solver (the −950 MPa / Picard problem in the earlier version): not used anywhere in the v4 pipeline.
- Linear solves vs an exact subtraction-free (GTH) solver, seed 3: the 1 cm segment floor is necessary
  (without it, contrast 6e15 and LU errors up to 110 %); with it, contrast 1.4e12 and errors ≤ 8e-6 (steady),
  ≤ 2.4e-6 (transient, dt 1 s – 1e6 s). The floor itself changes interval responses by ≤ 0.003 log units.
- QC: mass balance and residuals ~1e-7 with v4 settings. The relative-residual criterion is not meaningful when
  the source pressure is huge (see below): it reaches the machine-precision floor (~1e-4) and refinement cannot lower it.
- Interval snapping: ≤ 0.17 m (line sources).
- Boundary outflow: 75–99 % of the injected volume leaves through the 80 m edge in the long tests (INJ2.P4, INJ1.P1, INJ1.P4 post).
- Source overpressures vs field (median over 16 networks, pre): INJ2.P4 3.9 MPa vs 0.09 MPa (≈40×, up to 4.8 GPa
  in one network), INJ1.P4 1.1 vs 0.26 MPa; others within a factor of ~3, several too low. INJ2.P4 has 12 of the 36 field links.
- Viscosity: 1e-3 Pa·s everywhere in the code (consistent); field comparisons use ratios, so μ cancels.
- Background fracture density without buffer: outer 5 m band ≈ 0.46 m/m² vs ≈ 0.6 in the interior (6 networks).

## Ensemble sensitivity (16 real + 16 rotated networks, seeds 3–18; `results/audit_variants_table.csv`)

| Variant | Δρ (real − rot) | swap p | magnitude p | real resp_pre |
|---|---|---|---|---|
| v4 settings | +0.34 | 0.020 | 0.005 | 0.66 |
| field-like interval storage | +0.34 | 0.036 | 0.006 | 0.66 |
| matrix storage per rock area | +0.35 | 0.064 | 0.006 | 0.68 |
| 4× finer test time steps | +0.27 | 0.124 | 0.002 | 0.67 |
| source pressure matched to field | −0.16 | 0.984 | <0.001 | 0.54 |
| *authors: no-flow edge* | −0.01 | 0.546 | 0.013 | 0.77 |
| *authors: fault taper from 25 m* | −0.00 | 0.500 | 0.005 | 0.77 |

The magnitude result (opening at the catalogue events increases D more than the rotated rule) holds in every variant.
The event-specificity result (Δρ, swap test) does not: it disappears with either boundary variant, weakens with finer
time steps, and reverses when source pressures are matched to the field.
