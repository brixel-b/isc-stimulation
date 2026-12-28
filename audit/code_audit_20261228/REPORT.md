# Independent code and numerics audit: DFN solver, QC, convergence, GK9o states (network 27)

Auditor: Claude (independent subagent). Date: 28–29 Dec 2026. Clone: `/home/claude/audit_clone_20261228`, branch `inv1`, HEAD `99484164`.
Machine: 2-core Intel Xeon (AVX-512), Python 3.13.18, numpy 2.5.3, scipy 1.18.1, the versions the repository lists.
I worked only from the repository. All new files are under `audit/code_audit_20261228/`: scripts in `scripts/`, logs in `logs/`, outputs in `qc/`, `feat27/`, `mesh27/`, `k9/` and `repro27/`.

**Side effect, now undone.** I ran every script with `python3 -I` but without `-B`. Python's bytecode cache therefore rewrote 14 tracked `__pycache__/*.pyc` files (list in `logs/pyc_rewritten_by_interpreter.txt`). I put them back with `git checkout -- <those files>`. `git status` now shows no change outside `audit/code_audit_20261228/`. Later runs should add `-B` or set `PYTHONDONTWRITEBYTECODE=1`.

Severity scale used below:
- **Critical**: results are wrong relative to their stated definition.
- **Major**: results could be materially affected.
- **Minor**: robustness or clarity.

---

## Summary of findings (ranked)

| # | Severity | Finding | Item |
|---|---|---|---|
| C1 | **Critical** | The G "gain-matched" opening matches a pooled harmonic cubic mean that is dominated by sealed fractures closed to T = 1e-15. In 31 of 54 interval–network cases, including 3 of the 6 intervals of network 27, the opening is about 1e-7 m. The interval's parallel-sum transmissivity, which is the repository's own definition, then changes by 0.00–0.02 log instead of the 0.85–2.58 log targets. | 5 |
| M1 | Major | K9o bridge selection depends on 1-ULP differences between logT values that are mathematically equal. The frozen 231 bridge for HS8 is not reproduced in this workspace. Rounding logT to 1e-9 makes the selection deterministic, and adds one bridge each in 194 and 231. | 5 |
| M2 | Major | The steady solver `flow.solve` (no scaling, no refinement) fails its own QC on field-like states: backward error 1–2e-3 against a tolerance of 1e-8, and nodal pressures off by up to 2.4 kPa in a 10 kPa dipole. Flux shares are still accurate to ≤ 1.5e-7. | 1, 2, 4 |
| M3 | Major | No mesh test has ever passed the pre-registered 0.02-log criterion. The production SITE_DX of 0.25 m carries about 0.02–0.03 log (p95) numerical uncertainty on logT, logS and changes, with tails up to 0.26 log. NUM1 never covered onsets, nor the v16u8 closed-edge model. | 3 |
| m1 | Minor | `transient_qc` is an algebraic identity of the scheme. It measures linear-solve round-off only and cannot detect time-discretisation error: backward Euler (BE) at 12 steps/decade passes at 1e-8 while its log dp is off by up to 0.38 log. | 2, 4 |
| m2–m12 | Minor | `steady_qc` cannot handle internal sources; spurious V_out with zero drained nodes; non-zero-gain test on ULP noise; mismatch between `decade_grid` and the docstrings; K9_BUDGET default; misleading check name; `np.savez` overwrite; Barker n tails; recorded DT setting; and others (see items). | 1–6 |

Network 27 specifically:
- The solver and time scheme are correct.
- The QC numbers reproduce exactly.
- The K9o bridges are robust: they are identical under the deterministic tie-break.
- The scen_v26 reproduction agrees with the frozen files to ≤ 3e-16 m in apertures and ≤ 6e-7 in features.
- However, the G and GK9o states do not contain the local gains they are described as containing, at inj1p1, inj1p4 and inj2p1 (C1).

---

## 1. Solver: `dfnhm/dfnhm/flow.py`, `dfnhm/dfnhm/model.py`

### What I checked
- `flow.py`:
  - `conductance` (l. 35–38), `segment_flux` (l. 41–48), `laplacian` (l. 51–57), `nodal_sum` (l. 60–63) and `solve` (l. 73–111).
  - Units and sign conventions follow the module docstring (l. 1–13).
- `model.py`, `LinearTransient` (l. 421–516):
  - storage assembly (l. 433–442);
  - `_factor` and LU caching (l. 455–461);
  - `_step`, covering BE and TR-BDF2 (l. 463–473);
  - `run_mass` (l. 475–487), `solve` with iterative refinement (l. 489–500), `run` (l. 502–516);
  - `decade_grid` (l. 411–418).
- Production set-up: `p2n_core.py` (TIME_SCHEME=trbdf2, SITE_DX=0.25), `inv1_core.Forward`, and `P2N_BC=noflow`.

### Derivations (all agree with the code)

**System.** Let C be the nodal capacitance (`nodal_sum(l·s)`, m²/Pa per m) and A the Laplacian of the conductances G = T/max(l, L_MIN), with T = b³/(12μ). The equation solved is C ẋ + A_ff x = q.
- x is the overpressure. Outer (drained) nodes are eliminated as x = 0.
- Units: C ẋ is m²/s, A x is (m²/(Pa·s))·Pa = m²/s, and q is m³/s per m. The units are consistent.
- Sign convention: A_ff x is the outflow from each node and q > 0 is injection.
- Σᵢ (A_ff)ᵢⱼ is the conductance from node j to the drained nodes, so `colsum @ x` is the boundary outflow. This is correct.

**TR-BDF2 with γ = 2 − √2.**
- Trapezoidal stage over γΔt: C(x_g − x)/(γΔt) + ½A(x_g + x) = q. Multiplying by 2 gives (A + C/h) x_g = (C/h) x + 2q − A x, with h = γΔt/2. This is code l. 469.
- BDF2 stage: x₁ − d Δt f(x₁) = c₁ x_g − c₂ x, with d = (1−γ)/(2−γ), c₁ = 1/(γ(2−γ)) and c₂ = (1−γ)²/(γ(2−γ)). This gives (A + C/(dΔt)) x₁ = q + C/(dΔt)(c₁x_g − c₂x).
- For γ = 2 − √2, dΔt = (1 − 1/√2)Δt = h. Both stages therefore share one matrix, as the code (l. 470–472) and its comment claim. c₁ − c₂ = 1, so the stage is consistent.

**Discrete mass balance (used in `run_mass`).** Sum the two stages with 1ᵀ:
- 1ᵀC x₁ = 1ᵀC x + Δt Q (c₁γ + d) − Δt [d·out(x₁) + c₁γ·½(out(x_g) + out(x))].
- c₁γ + d = (1 + 1 − γ)/(2 − γ) = 1, so V_out matches l. 484 exactly. BE (l. 484, first branch) is also correct.
- Consequence: the balance holds *identically* for any Δt when the linear solves are exact (see m1).

**Order of accuracy, measured** (network 27, pre', v16u8; `feat27_compare.py`). The p95 of |log₁₀ dp − log₁₀ dp₉₆| at fixed times on all grids is 1.03e-3, 2.45e-4 and 4.9e-5 for 12, 24 and 48 steps/decade. The successive ratios are 4.2 and 5.0, which is second order as expected. For GK9o the values are 1.8e-4, 4.3e-5 and 8.5e-6.

**Picard transient** (`flow.solve` with finite dt, used by `simulate`). (A + C/dt)p = q + C/dt·p_k − dV/dt is the correct linearisation of V(p) ≈ V(p_k) + C(p − p_k). The Dirichlet outflow includes the node's own storage term, which is correct for a pressure-controlled well. This path is not used for the cross-hole features.

**Fixed-pressure nodes and closed edges.**
- With `P2N_BC=noflow` there are **0 outer nodes** (`n_outer = 0` in `qc/qc27_audit.json`). The transient system is fully closed and non-singular because C > 0 at every node, and it has no Dirichlet nodes.
- Steady solves on these networks need explicit Dirichlet nodes; flowchange_multi_v2 uses a well dipole.
- `flow.solve` (steady) drops clusters with no Dirichlet node through `components(net)` over *all* segments. Clusters joined only by T = 1e-15 sealed segments are kept "live", which makes the matrix extremely ill-conditioned (see M2).

**L_MIN floor** (0.01 m, `DFN_LMIN`).
- It is applied only to the conductance. Storage uses the true length, which is acceptable.
- In network 27, 1,545 of 78,522 segments are floored.
- Conductance range: minimum 4.1e-19, median 1.8e-12, maximum 1.0e-4. Max/median is 5.6e7 and max/min is 2.5e14.
- Changing the floor to 1 mm (DFN_LMIN=0.001) changes the v16u8 network-27 features by at most p95/max:

  | State | log t_on | logT | logS | log dp_end |
  |---|---|---|---|---|
  | pre' | 0.0022 / 0.0055 | 0.0003 / 0.0007 | 0.0007 / 0.0018 | 0.0049 / 0.0052 |
  | GK9o | ≤ 0.0004 | ≤ 0.0004 | ≤ 0.0004 | ≤ 0.0004 |

  The floor is immaterial.

**LU caching.** `decade_grid(1, 3600, 12)` has 11 distinct Δt values but 6 cache keys after `round(dt, 12)`. Each LU is reused for Δt values that differ in the last bits. Iterative refinement against the *actual* Δt corrects this, so it is harmless. Refinement reaches about 1e-13 relative residual in at most 3 sweeps.

### Commands
```
cd audit/code_audit_20261228
P2N_TMP=$PWD/tmp python3 -I scripts/feat27_time.py {pre|GK9o} {12|24|48|96} trbdf2 feat27/<state>_trbdf2_dt<DT>.json
P2N_TMP=$PWD/tmp python3 -I scripts/feat27_time.py {pre|GK9o} 12 be feat27/<state>_be_dt12.json
DFN_LMIN=0.001 P2N_TMP=$PWD/tmp python3 -I scripts/feat27_time.py {pre|GK9o} 12 trbdf2 feat27/lmin1mm_<state>_trbdf2_dt12.json
python3 -I scripts/feat27_compare.py feat27/compare_time.json
```
Before using `feat27_time.py`, I checked it against the frozen file: at 12 steps/decade it reproduces all frozen `r27.json` feature values of pre' and GK9o, with 0 mismatches.

### Findings
- **M2 (major).** `flow.solve` in steady mode has no equilibration and no refinement (l. 105–107).
  - *Evidence.* On network 27 (pre' and GK9o, three dipoles as flowchange_multi_v2), `steady_qc` gives a componentwise backward error of **1.07e-3 to 1.99e-3**, against TOL_STEADY = 1e-8. Nodal pressures differ from a reference solve by up to **2.4 kPa (inj2p4→inj1p5, pre') out of a 10 kPa dipole**. The reference uses symmetric diagonal scaling and 5 refinement sweeps, and reaches a backward error of 2.4e-15 to 1.0e-14.
  - *What is not affected.* Segment flux shares |q|/Q differ by at most **1.5e-7**, and no segment crosses the 1 % share threshold. Flux-based maps are therefore unaffected.
  - *What is affected.* Nodal-pressure outputs of steady solves in nodes weakly connected through sealed segments.
  - *Fix.* Scale Aff by D^-1/2, factor, run 2–3 refinement sweeps (as `LinearTransient.solve` already does), and call `qc.steady_qc` plus `gate` in every steady analysis.
- **m2 (minor).** `LinearTransient.scheme` reads `TIME_SCHEME` from the environment at every step (l. 450–453). A process that changes the variable switches schemes in the middle of a run. *Fix:* fix the scheme in `__init__`.
- **m3 (minor).** `decade_grid` puts `per_decade − 1` steps in the first decade and `per_decade` in later ones (11, then 12). Spacing is linear within a decade, so Δt/t is 0.82 at the first step of each decade. With TR-BDF2 this is converged (see item 3), but the docstring should say so.
- **m4 (minor).** `inv1_core.Forward.simulate` and `scen_v2x.run()` hard-code `fw.grid(1.0, dur, 12)`. `qc.settings()` records `DT_PER_DEC` from the environment, a value that is never used. *Fix:* read `DT_PER_DEC` in one place, or record the literal value used.

## 2. QC thresholds: `dfnhm/dfnhm/qc.py`

### What I checked
`steady_qc` (l. 29–44), `transient_qc` (l. 47–50), the thresholds (l. 20), and the amendment note (l. 11–15, and `num1.py` AMENDMENT 1).

### Assessment
- **Steady backward error, 1e-8.** The threshold is appropriate: a well-scaled solve reaches about 1e-14. The production steady solver does not meet it on field-like states (M2), and no scenario or flow-change script calls the gate. `qc_fieldlike_v1.py` itself states that "the current scenario scripts do not store QC".
- **Dirichlet balance, 1e-4.** Measured 1.6e-8 to 2.8e-8 on the network-27 dipoles. The threshold is loose but harmless.
- **Transient mass balance, 1e-5.**
  - The balance is scheme-consistent; the derivation in item 1 is exact for BE and TR-BDF2.
  - Because it is an identity of the discrete scheme, it measures only round-off: the linear residuals, and 1ᵀA ≠ 0 in floating point.
  - Measured values:
    - Network 27: ≤ 3.7e-8 for 24 source × state runs per scheme.
    - Frozen `qc_fieldlike_v1.json`: maximum 3.45e-6 (network 231, pre', inj2p4).
    - NUM1: maximum 4.4e-6.
  - **The amendment from 1e-6 to 1e-5 is defensible as a round-off tolerance.** For network 231, about half of the 3.45e-6 comes from a spurious V_out = −4.96e-7 m³ in a network with *zero* drained nodes: the column sums are ≈ 3.7e-16 × diagonal instead of 0. The other half is stored-volume drift from 1ᵀA ≠ 0. Neither is a model error.
  - The amendment was made after a gate failure during a pre-registered run. It was logged before any delta was computed, which is acceptable.
  - The value of the threshold does not matter for accuracy (m1).

### Findings
- **m1 (minor; interpretation).** `transient_qc` cannot detect time-discretisation error. BE at 12 steps/decade passes with a mass error of 4e-10 to 2.7e-8, yet against converged TR-BDF2 (96 steps/decade) its log dp_end is off by p95 0.14 and up to 0.38 log, and its onsets by up to 0.05 log (`feat27/compare_time.json`). "QC passed" must not be cited as evidence of accuracy. Convergence evidence has to come from item 3. *Fix:* rename the check to "mass-balance round-off check" and pair it with a step-doubling check.
- **m5 (minor).** `run_mass` computes the outflow as `x @ colsum` even when there are no drained nodes. *Fix:* compute colsum from the explicit conductances of segments to outer nodes, or set it to exactly 0 when `outer_nodes` is empty.
- **m6 (minor).** `steady_qc` ignores internal sources. With a source at a free well node, `dir_balance` is 1.0 by construction and `rel_residual` equals the source term. On network 27, all four such solves "fail" (dir_balance 1.0, rel_residual 1–3e-3). *Fix:* pass q, then use residual = div − q and balance = |Σ out_dir + Σq| / Σ|·|.
- **m7 (minor).** The docstring documents the signature `transient_qc(lt, times, q, x_all=None)`, but the code has no `x_all` argument.

## 3. Mesh and time-step convergence (NUM1, NUM1b, NUM1c, NUM1d, trend)

### What I checked
- `num1.py`, `num1b.py`, `num1c.py` and `num1d.py`; the outputs in `out/num1*`; the summaries in `figures_out/num1*_summary.json`.
- My recomputation of the summaries from the per-variant JSON matches the stored p95 values.
- The recorded `n_seg` confirms that each mesh variant really changed the mesh.

### What NUM1 shows
NUM1 tested v11/M-B-type networks 27, 36 and 46, with a tunnel boundary, inv1 fixed-window features (logdp, logT, logS) and the INV1 states. Entries are p95, with max in brackets.

| Test | logdp | logT | logS | dlogT | dlogS | Verdict |
|---|---|---|---|---|---|---|
| NUM1 V2 (BE, 48 vs 12 steps/decade) | 0.014 | 0.059 | 0.133 | 0.080 | 0.148 | time FAIL (6 status mismatches) |
| NUM1 V3 (dx 0.25 vs 0.5, legacy scatter) | 0.57 | 0.51 | 1.02 | 0.57 | 0.81 | mesh FAIL |
| NUM1 V4 (floor 1 mm) | 0.0009 | 0.001 | 0.0019 | 0.001 | 0.0025 | PASS |
| NUM1b W1 vs W0 (dx 0.25 vs 0.5, λ = 0.5) | 0.145 | 0.150 | 0.104 | 0.111 | 0.078 | MESH FAIL |
| NUM1b W2 vs W1 (0.125 vs 0.25) | 0.011 | 0.016 | **0.030** (0.18) | 0.015 | **0.027** | descriptive |
| NUM1c (BE, fixed feature grid) X2 vs X0 | 0.014 | 0.035 | 0.101 | 0.048 | 0.106 | TIME FAIL; production DT "NONE" |
| **NUM1d (TR-BDF2) Y2 vs Y0** | 0.003 (0.058) | 0.005 (0.27) | 0.012 (0.20) | 0.010 (**0.40**) | 0.018 (0.36) | TIME PASS; production DT 12 |
| NUM1d mesh 0.125 vs 0.25 at DT 24 | 0.011 | 0.017 (0.26) | **0.031** | 0.016 | **0.032** | descriptive; above 0.02 |

### My tests on the production model (v16u8, network 27, closed edge, pre' and GK9o or K9o, downstream features of scen_v26)
p95 / max |Δ| in log units, with n pairs in brackets. Commands are listed under item 1 and below.

| Feature | Time, pre' 12 vs 96 | Time, GK9o 12 vs 96 | Mesh, pre' 0.25 vs 0.125 | Mesh, K9o 0.25 vs 0.125 | Mesh, K9o − pre change |
|---|---|---|---|---|---|
| onset log t_on (windows_lib) | 0.0065 / 0.020 (86) | 0.0072 / 0.011 (100) | 0.014 / 0.053 | 0.008 / 0.011 | 0.019 / 0.042 |
| ON-test onset ton_on | 0.0066 / 0.020 | 0.0072 / 0.011 | 0.014 / 0.053 | 0.008 / 0.015 | – |
| Theis logT (field window) | 0.0056 / 0.009 (21) | 0.0021 / 0.008 (41) | **0.024** / 0.028 | 0.002 / 0.012 | **0.027** / 0.030 |
| Theis logS | 0.0013 / 0.006 | 0.0019 / 0.005 | **0.020** / 0.022 | 0.004 / 0.013 | **0.024** / 0.024 |
| Barker n | 0.017 / **0.10**, 1 status flip | 0.014 / 0.020 | 0.002 / 0.047 | 0.002 / 0.005 | – |
| log dp at t* | 0.001 / 0.010 | 0.0001 / 0.002 | – | – | – |

Other numbers from these runs:
- Successive time halvings, pre': 0.0051 → 0.0018 → 0.0003 for onset; 0.0042 → 0.0014 → 0.0003 for logT.
- Mesh from 0.5 to 0.25 for pre': logT p95 0.012 and logS p95 0.012. The difference is **not shrinking** with refinement, which looks like a stochastic re-meshing effect rather than a convergent error.
- BE at 12 steps/decade against TR-BDF2 at 96: onset p95 0.034 (max 0.05), logT 0.026, log dp_end 0.14 (max 0.38). This confirms that the TR-BDF2 switch was necessary.

### Findings
- **M3 (major).**
  - *Mesh.* No mesh comparison ever passed the pre-registered rule: NUM1 and NUM1b failed, and the 0.125-vs-0.25 checks are only descriptive with logS and dlogS p95 of 0.030–0.032. SITE_DX = 0.25 m therefore carries a numerical uncertainty of about **±0.02–0.03 log (p95)** on logT, logS and their changes, and up to 0.05 log on onsets. A few pairs reach 0.18–0.26 log (NUM1b/d tails).
  - *Time.* Time is converged at 12 steps/decade with TR-BDF2 for all downstream features except Barker n tails.
  - *Coverage.* NUM1 never tested onsets or the v16u8/closed-edge field-like networks. My network-27 tests partly fill that gap, but only for one network.
  - *Consequence.* These levels are small compared with the field effects being claimed (T +0.32, D +0.52 log). They are *not* small compared with the "storage change not established" result (S −0.13) or with the model-vs-field contrasts of about 0.1–0.2 log (s3 +0.12, ΔS −0.18).
  - *Fix.* Report 0.03 log as the model numerical floor. Treat model–field differences under about 0.05 log as unresolved. Optionally use the 0.125 m mesh, or average over 2–3 mesh seeds, for the 9 networks.
- **m8 (minor).** Barker n is not time-converged in the tails at 12 steps/decade: max 0.10, plus one status flip. If n is used in any claim, use 24 steps/decade.

### Commands (mesh)
```
cd audit/code_audit_20261228
env K9_BUDGET=5 SCEN=K9o P2N_BC=noflow P2N_TMP=$PWD/tmp OVR_ENV_OVERRIDE='{"SITE_DX": "0.5"}' python3 -I scripts/scen_v26_audit.py v16u8 --np 1 --seeds 27 --out $PWD/mesh27/dx0.5
# likewise dx0.125 (OVR_ENV_OVERRIDE='{"SITE_DX": "0.125"}') and dx0.25 (no override)
python3 -I scripts/mesh27_compare.py mesh27/compare_mesh.json
```
Segment counts: 48,303 at 0.5 m, 78,522 at 0.25 m and 139,194 at 0.125 m. `scen_v26_audit.py` is scen_v26 unchanged except for optional instrumentation, which is off in these runs.

## 4. Mass balance: network 27, pre' and GK9o

### What I ran
- `scripts/qc27_audit.py` uses the set-up of `qc_fieldlike_v1.py`: v16u8, 160 m, noflow, field rates, `fw.grid(1, t*, 12)`, and apertures and storage from `out/scen_v27_store/v16u8/seg_27.npz`.
- It covers all 12 sources (not only the 4 in qc_fieldlike_v1), both TR-BDF2 and BE, plus steady solves.
- `scripts/steady27_audit.py` runs the dipole steady accuracy check.
```
cd audit/code_audit_20261228
P2N_TMP=$PWD/tmp python3 -I scripts/qc27_audit.py $PWD/qc/qc27_audit.json      # 79 s
P2N_TMP=$PWD/tmp python3 -I scripts/steady27_audit.py $PWD/qc/steady27_audit.json
```

### Results
- **Agreement with the frozen file.** All 8 frozen entries for network 27 in `out/qc_fieldlike_v1.json` (pre' and GK9o × inj1p1, inj1p4, inj2p4, prp1p2) are reproduced to every printed digit. Examples: 1.468073e-09 for pre' inj1p1, 3.681280e-08 for GK9o inj2p4, and the same V_stored to 13 digits.
- **Maximum relative mass error over all 12 sources:**

  | Scheme | pre' | GK9o |
  |---|---|---|
  | TR-BDF2 | 9.3e-9 | 3.7e-8 |
  | BE | 1.3e-8 | 2.7e-8 |

  All runs are below 1e-5. Drained nodes: 0. Max |colsum|/diag: 3.7e-16.
- **Apertures.** `b_*` in `scen_v27_store` equal `scen_gk9_v26` exactly for pre, G, K9o and GK9o.
- **Steady radial solves** (p = 0 on the 0.5 m edge band, well Dirichlet 1e5 Pa): `steady_qc` rel_residual 9.1e-4 to 1.9e-3, so **ok = False** in all 4 cases. dir_balance is 1.6e-8 to 2.8e-8 and out_vs_flux ≤ 3.2e-9.
- **Steady solves with a source at a free well node:** dir_balance is 1.0 by construction (m6).
- **Dipoles:** see M2. Backward error is 1.1e-3 to 2.0e-3 with `flow.solve` and 2.4e-15 to 1.0e-14 with the scaled and refined reference. Flux-share error is ≤ 1.5e-7.

The findings for this item are m1, m5, m6 and M2.

## 5. Opening and bridge code (scen_v18, v25, v26, v27; `mechanics.py`)

### What I checked
- Line numbers below are for scen_v26; v25 is offset by −4 and v27 by +2.
- `widest_tree` (l. 96–108), `tree_path` (l. 109–115) and the K9o selection (l. 295–306). v18 has the same logic with a fixed 5.0 m budget (l. 287–295).
- G: `ivb` (l. 231–233), `gains` (l. 235), `matched` (l. 236–249).
- GK9o = `np.maximum(INCG['G'][0], INC6['K9o'])` (l. 318).
- `props` with Barton-Bandis and storage (l. 259–271).
- `mechanics.bb_invert` (l. 212–220) and `barton_bandis` (l. 238–257).

**Logic against the docstrings.**
- Barton-Bandis is correctly implemented: dv = V_m σ/(K_ni V_m + σ) and K_n = K_ni/(1 − dv/V_m)².
- `bb_invert` solves the quadratic f K b₀² + ((1−f)σ − f K b) b₀ − bσ = 0 correctly. The round trip b → b₀ → b is exact to **6.9e-15 relative** on all sub-cells, so an opening changes only the compliance, as the docstring says.
- Segment aperture is the length-weighted harmonic cubic mean (correct for sub-cells in series). Segment storage is the length-weighted mean plus s_m.
- GK9o is the maximum of the increments, as documented.
- K9o: the gain is in log T between the full-reactivation and pre' trees, and the eligible sealed length is 0 < sL ≤ K9_BUDGET.

### C1 (critical): the G gains are matched on a metric dominated by closed sealed fractures
- *How `ivb` works.* It pools *all* interval sub-cells of *all* fractures crossing the interval into one harmonic cubic mean (l. 233), which treats parallel fractures as if they were in series.
- *Why it fails in pre'.* In pre', sealed fractures are closed to field T = 1e-15 (b ≈ 1.07e-7 m). Wherever one sealed fracture crosses an interval, the mean is set by that fracture. Example: network 27, inj1p1 has an interval mean of 1.78e-7 m, while the median cell aperture is 3.3e-4 m.
- *Consequence.* The bisection "matches" the target by opening every cell by about 1e-7 m. This doubles the sealed fracture's aperture and does nothing to the open fractures.
- *Comparison with the repository's own definition.* `sitesec_v15.interval_T` (l. 323–326) defines interval transmissivity as "a pulse test would see it": the sum over fractures of the per-fracture median T. I computed that measure (`scripts/scen_v26_audit5.py`, outputs `k9/gdiag5_<seed>.json`):

  | Network 27 | Target | Harmonic gain, G | Parallel-sum gain, G | Parallel-sum gain, GK9o | Amplitude (m) |
  |---|---|---|---|---|---|
  | inj1p1 (HS2), 3 of 14 fractures sealed | 1.006 | 1.006 | **0.000** | **0.000** | 1.2e-7 |
  | inj1p4 (HS4), 1 of 4 sealed | 0.850 | 0.850 | **0.000** | **0.000** | 9.8e-8 |
  | inj2p1 (HS1), 1 of 12 sealed | 1.373 | 1.373 | **0.003** | 1.217 | 2.0e-7 |
  | inj1p3, inj1p2, inj1p5 (no sealed) | 1.06 / 2.58 / 2.41 | matched | matched | matched | 2–4e-4 |

- *All nine networks.* In **31 of 54** interval–network cases the parallel-sum G gain is 0.00–0.02 log instead of the target, and every interval crossed by a sealed fracture is affected.
- *GK9o also overshoots the harmonic targets.* In network 27: HS2 1.12 against 1.01, HS4 1.15 against 0.85, HS1 1.70 against 1.37 (recorded in `r27.json` under `gm/GK9o`). Bridge cells overlap interval cells (5–8 cells per interval).
- *What this means.* G and GK9o do not represent "each stimulated interval's model gain = its pulse-refit gain" (docstring l. 55–56, `gk9_prereg.md` §A). Any claim that attributes GK9o signatures to "local gains plus bridges" is not supported for these intervals.
- *Fix.* Define the interval gain with `interval_T`: the parallel sum of per-fracture transmissivities, using the per-fracture harmonic or median. Alternatively, exclude closed sealed fractures from `CELLS`. Then rerun G and GK9o for the 9 networks into new versioned folders.

### M1 (major): K9o bridge selection is sensitive to floating-point ties
**Cause, found on network 231, HS8** (`scripts/scen_v26_audit{,2,3}.py`, outputs `k9/`):
- 34 segments have logT mathematically equal to −7.334. After the harmonic-mean and log10 arithmetic over different sub-cell lengths, they take the three values −7.333999999999999, −7.334 and −7.3340000000000005.
- In `widest_tree`, a path through a 1-ULP-lower bottleneck counts as strictly narrower (`w > best[v]`), so the documented tie-break "fewest segments" never applies.
- In this workspace, the full-reactivation path to inj2p5 has 190 segments and **9.40 m** of sealed length, which is over the 5 m budget, so HS8 has no bridge. Its bottleneck is segment 396 at −7.334.
- The fewest-segment alternative has 90 segments, **3.34 m** of sealed length, and its bottleneck at segment 54823 is −7.3340000000000005, one ULP lower.
- The frozen `scen_gk9_v26/r231.json` (made on another machine) chose this alternative: HS8 → inj2p5, gain 0.1446, sealed length 3.34 m.

**Demonstration.**
- *Bridges in this workspace, unperturbed.* 8 of 9 networks reproduce the frozen bridges. 231 differs at HS8.
- *Raw tie-break under perturbation.* Random ±4-ULP perturbations of logT flip 231 HS8 in 2 of 5 draws. They also create spurious "gain 0.0" bridges (27: HS5 and HS8; 194: HS1). These come from `gain <= 0` tested on ULP noise; on a single machine, unchanged segments give exactly 0.
- *Platform source.* numpy dispatches log10 and pow to AVX-512 SIMD kernels here (`np.show_runtime`: X86_V4, AVX512_SPR), which is a plausible reason the last bits differ between machines.

**Minimal deterministic tie-break** (tested as `AUDIT_QUANT=9` in `scen_v26_audit.py`):
```python
LTp = np.where(bhseg, LTp, np.round(LTp, 9)); LTf = np.where(bhseg, LTf, np.round(LTf, 9))   # before widest_tree
...
gain = round(float(bf_[nd] - bp_[nd]), 9) if np.isfinite(bp_[nd]) else float('inf')
if path is None or gain <= 1e-9: continue
key = (-gain, round(sL, 9), w)                       # larger gain, then shorter sealed length, then well name
if 0 < sL <= BUDGET and (best is None or key < best_key): best, best_key = (w, gain, sL, path), key
```
- With this fix, the choice is identical in 3 of 3 perturbation draws for 27, 194 and 231.
- It reproduces the frozen bridges exactly for **7 of 9 networks** (27, 59, 87, 199, 202, 218, 247) and gives 231 HS8 → inj2p5 as frozen.
- It **adds** one bridge each that the frozen states lack: 194 HS3 → prp1p3 (3.5 m sealed) and 231 HS2 → prp1p1 (1.5 m).
- The frozen GK9o and K9o states of 194 and 231 therefore depend on ties and should be regenerated.

**Additional observations.**
- The bridge *target* label also changes with the mesh. For network 27 HS3 the target is inj2p5, prp1p2 and prp2p2 at 0.5, 0.25 and 0.125 m, always with the same gain (0.722) and the same sealed length (3.97 m), so the bridge is effectively the same. At 0.5 m an extra HS8 bridge appears (gain 0.008). Opened length is 12.82–12.92 m.
- The "widest path" is strongly non-unique beyond the bottleneck, so the "sealed length on the widest path" depends on the tie-break. A more defensible definition is lexicographic: bottleneck first, then minimum sealed length, then hops. That is a definition change and would need a new pre-registration.

### Minor findings for item 5
- **m9.** The `K9_BUDGET` default is 10 m in v25–v27 but the documented runs use 5 m (v18 hard-codes 5). An omitted variable silently changes the state. *Fix:* default to 5, or require the variable.
- **m10.** `check_pre_matches_baseline_props` is 4.2 log by construction, because pre' closes the sealed fractures. The name suggests a failed check. *Fix:* rename it, or compare against pre' properties.
- **m11.** `np.savez` (l. 335) has no overwrite guard (the JSON uses `open(fn, 'x')`). *Fix:* check that the file does not exist.
- **Other properties of the G matching.** The bisection caps the amplitude at 5e-3 m without a flag; the largest amplitude seen is 6e-4 m. The Gauss-Seidel loop stops after 6 sweeps without a convergence flag; network 27 converged in 1 sweep. *Fix:* record and assert convergence.

## 6. Reproduction of network 27 from scratch (scen_v26)

### Command
Run from `dfnhm/examples/field_analysis/windows`; it took 3 min 01 s:
```
env K9_BUDGET=5 SCEN=G,K9o,GK9o P2N_BC=noflow P2N_TMP=/home/claude/audit_clone_20261228/audit/code_audit_20261228/tmp OMP_NUM_THREADS=1 \
  python3 -I scen_v26.py v16u8 --np 1 --seeds 27 --out /home/claude/audit_clone_20261228/audit/code_audit_20261228/repro27/scen_gk9_v26_r27
python3 -I audit/code_audit_20261228/scripts/compare_repro27.py <frozen seg_27.npz> <new seg_27.npz> <frozen r27.json> <new r27.json>
```
The run printed `v16u8 27 done {'G': 47.1, 'K9o': 12.9, 'GK9o': 59.2}`.

### Results (`logs/compare_repro27.log`)
- **npz arrays.**
  - `seg_i`, `seg_j`, `bh`, `pairs`, `pair_nodes`, `rho_g` and `mu` are exactly equal.
  - `b_pre`, `b_G`, `b_K9o` and `b_GK9o` are **not bit-identical**: max |Δ| = 2.9e-16 m. They pass `numpy.allclose(rtol=1e-12, atol=0)`.
- **JSON.**
  - Both files have the same 2,840 leaves. 348 differ numerically; 335 of these are among the 2,531 state values.
  - The largest difference is **6.0e-7** (GK9o inj2p4>prp1p1 logT). Gain-matched G values differ by about 1e-15.
  - Bridges, targets, sealed lengths and opened lengths are identical.
  - No status changes: response flags, fit acceptance and onset censoring all match.
- **Interpretation.** This is platform last-bit noise (libm or SIMD), not a code difference. REPRODUCE_fieldlike.md reported bit-identity for v25 on 25 Dec in this workspace. The frozen v26 files were evidently made on another machine.

---

## Overall verdict

- **Solver.** The finite-volume graph discretisation, sign conventions, units, Dirichlet elimination, closed-edge handling, conductance floor, and BE and TR-BDF2 stage formulas are correct.
  - TR-BDF2 at 12 steps/decade is second-order accurate.
  - The features used downstream are time-converged to about 0.01 log (p95), except Barker n tails.
  - Mass balance holds to ≤ 4e-8 on network 27, and the frozen QC numbers reproduce exactly.
  - The transient solver can be trusted for paper claims, with two caveats. Mesh uncertainty of about 0.02–0.03 log (p95, tails 0.05–0.26) must be stated as the numerical floor (M3). The steady solver must get scaling and refinement before nodal-pressure outputs are used (M2); flux maps are fine.
- **GK9o states of network 27.**
  - They are *numerically* trustworthy: they reproduce to ≤ 6e-7 in features, and the bridges are tie-robust under a deterministic tie-break.
  - They are *not* the states the documentation says they are. For inj1p1, inj1p4 and inj2p1, the "gain-matched" local opening leaves the interval's parallel-sum transmissivity unchanged (0.00–0.003 log against 0.85–1.37 log targets), because the matching metric is dominated by closed sealed fractures (C1).
  - Until G is re-matched on a parallel-sum interval transmissivity and GK9o is regenerated, GK9o should not support claims about "local gains plus bridges". The same applies, more strongly, to networks 194 and 231, whose bridges also depend on floating-point ties (M1).
