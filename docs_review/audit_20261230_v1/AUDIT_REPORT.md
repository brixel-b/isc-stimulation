# Independent audit, 30 Dec 2026: onsetscale (O, C), percband, coregap

Scope: code against its pre-registration, the coregap masks, determinism, gates and statistics. Read-only. Scratch scripts are in
/tmp/audit_1230/ (masks.py, ties.py, ties_rand.py, seal15.py, pspan.py, c2_recount.py). Networks were rebuilt with the coregap pattern
(env vars, C.setup_env, wrapper after setup_env, seg_i/seg_j checked against the npz; all 9 passed). No repository file was touched.

Severity scale: A = bug that changes a reading (or its meaning); B = bug with no effect on readings; C = deviation from prereg; D = minor.

---

## 1. coregap: the S1gap scenarios rest on a false premise and lower the closed patches instead of raising them (A, meaning of reading)

The prereg says S1 closed patches are "sealed at log T −15 (below the graph cut 1e-14, so absent from the graph)". That is true of the
generator (concept_model_v15.py l.228, `seg_logT = -15` and `seg_sealed = ~op`). It is **not true of b_pre** in scen_gk9_v28. sitesec_v16
(l.244–246) overwrites every core segment with the m14 core trend (`M14_CORE[fam] + sigma*eps`, clipped to [floor, cap] + shift), whatever its
patch state. With SEALED_IMP=0 (v16u8), the sealed override at l.270 never runs, and it excludes cores in any case. `net.seg_sealed` therefore
survives only as a generator label.

Recomputed from b_pre (T = rho_g b³/12mu) with the rebuilt masks:

| seed | S1 closed-patch segs | log T median | min | S1 open log T median | other graph edges: min log T | other edges in [−13, −12] |
|---|---|---|---|---|---|---|
| 27 | 2004 | −5.61 | −10.34 | −5.68 | −10.50 | 0 |
| 59 | 2040 | −5.64 | −9.69 | | −10.50 | 0 |
| 87 | 1885 | −5.56 | −10.50 | | −10.50 | 0 |
| 194 | 1918 | −5.52 | −10.25 | | −10.50 | 0 |
| 199–247 | 1980–2168 | −5.52 to −5.68 | ≥ −10.50 | | −10.50 | 0 |

(Seed 27: closed and open S1 distributions are almost the same, 5–95 % about −8.1 to −3.3. Non-core sealed fractures are at −15, so they are
absent from the graph.)

Consequences:
- **BASE already treats closed patches as conductive.** This is why BASE puts 9.4 % (44/467) of critical bonds on "closed patches", at log T
  about −7.8. That output contradicted the prereg premise and could have stopped the run.
- **S1gap-13 / -12 lower about 60 % of S1 core segments by about 7 log units.** They do not raise them. They are "near-sealing" scenarios, and
  the names are wrong (S1closed→−13 / −12 would be correct). The edges stay in the graph because 1e-13 ≥ TMIN 1e-14, so connectivity never
  changes (n_connected 467 in every scenario).
- **Why −13 and −12 match to every decimal:** every modified edge gets the same value, and both values lie below every other graph edge
  (the minimum of the rest is −10.50, and no segment has log T in [−13, −12]). Kruskal's edge order is therefore the same in both scenarios,
  so the MST is the same. The bond choice key (rounded log T, then id) also orders the same way. The only output that differs is the reported
  logT of the 38 closed-patch critical bonds (−13 vs −12). In effect there are 6 distinct scenarios, not 7.
- **The intended perturbation was not tested.** I ran a descriptive (unregistered) check with S1 closed patches truly sealed (1e-15, dropped
  from the graph). Core share = 206/429 = **48.0 %**, and 84/513 pairs become disconnected (seed by seed: 0, 3, 23, 2, 5, 4, 8, 23, 16). Under
  the registered rule, that one-family scenario below 50 % would give **FAMILY-SPECIFIC**, not ROBUST.
- Masks otherwise correct: S1/S3 by zone family of core fractures, open = ~seg_sealed (patch_T interval segments count as open), S3 all open
  (0 sealed). TMIN drops only the −15 non-core sealed segments (16 664 in seed 27). No scenario pushes an edge below TMIN (S1−1 min −11.5).

Fix: write coregap_v2 with a pre-registered amendment. State that closed patches in b_pre carry trend T. Define the scenarios as (i) S1
closed → sealed (dropped), (ii) S1 closed → −12 and −10 (restriction), and (iii) S1 closed raised by +1. Rename S1gap. Treat a gate on
"BASE closed-patch critical bonds = 0" as a premise check.

## 2. Widest-path critical bonds depend on floating-point ties (insertion order), in onsetscale_c C1 and coregap (A for margins, readings stand; violates standing rule 2)

`nx.maximum_spanning_tree` sorts edges by raw T with a stable sort, so ties go to graph insertion order. The parallel-edge rule (`T[e] > existing`)
also keeps the first edge on a tie. The "rounded log T, then segment id" rule applies only to picking the bottleneck **on** the chosen MST
path, not to the MST itself. The prereg ("tie-robust") and CLAUDE.md rule 2 are therefore not met. Exact ties are common: 21–24 % of graph
edges share an exact T. Examples are the trend floor log T −10.5 (7415 segments in seed 27; 22 BASE critical bonds sit there), the cap −2.4,
boreholes, fracture-level values and the S1gap constant.

Effect, recomputed (same graph, other insertion orders: reversed, plus 5 random permutations):
- BASE / onsetscale C1b: 14/513 pair types change under reversal. Core count ranges 283–294, i.e. 60.6–63.0 % (registered order 294 is the
  maximum seen). C1b reading MIXED is unchanged.
- coregap S1gap-13: core 237–244, i.e. **50.7–52.2 %** (registered order 244 is again the maximum). The threshold is 234/467, so the margin is
  3 pairs in the worst sampled order. The ROBUST reading stands under every order I tried, but only just. Insertion order appears to favour core.
- Cross-machine: the ties are exact and the insertion order is fixed, so results are reproducible across machines with identical npz files. They
  are still arbitrary.

Fix: run Kruskal with an explicit key (round(log10 T, 9), segment id) and resolve parallel edges by the same key. Better, report a bottleneck
type only when all minimum-T edges on any widest path share it, and otherwise "tied". Re-run C1b and coregap as v2 (descriptive or amendment).

## 3. onsetscale_o: the r > 10 m field-minus-model difference ignores the UNDERPOWERED cap (A, secondary readings)

Prereg O3: "O1 and O2 repeated on pairs with r > 10 m … if it is wider than 4 (in b), the reading is UNDERPOWERED". In the code, the cap is
passed only to `reading()` for O1/O2 slopes (l.44). The diff block (l.51–62) always reads SAME/DIFFERENT. Reported:
r_gt_10m/diff/before [−3.14, 3.33] (width 6.47) and after [−1.41, 2.73] (width 4.14) both say SAME SCALING. **Both should be UNDERPOWERED.**
The primary reading is unaffected: all/field/before b = 0.55 [−0.21, 1.15], NOT PERCOLATION-LIKE, FASTER THAN NORMAL.

Other checks on O (all fine):
- FE estimator correct (within-source demeaning).
- The cluster bootstrap relabels repeated sources (`s#k`), so duplicates are separate clusters. Correct.
- Draws with zero within-variance are skipped (n_boot_ok 3986–4000, reported).
- The diff is paired over pairs present in both.
- Model pairs with fewer than 5 networks are NaN upstream (2 rows).
- The strict r > 10 matches "r > 10 m".

D (statistics): a percentile cluster bootstrap with 4–9 clusters undercovers. r_gt_10m/model/before uses 4 sources, and its definite readings
(NOT PERCOLATION-LIKE, CONSISTENT…) are fragile. The same RNG seed is used in every cell (common random numbers; harmless).

## 4. percband P: the spanning criterion cannot be met, and the band fit is not identified (A/C: reading not informative)

The code follows the prereg literally. "Touches both faces" means reaching within 0.5 m of the minimum or maximum of B's **corner**
projections onto d. For an oblique d (phi = −57.7°), each extreme is a single corner, so a fracture must reach a 0.5 m triangle at a box
corner. Seed 27 rebuilt: S1 damage fractures in B = 242, median projected extent 0.4–0.6 m, B extent 43–46 m. Number touching the min / max
region = 0 / 0 for both directions (S3: 1 / 0). So P(f) = 0 for every f ≤ 3, in all four cases.

`curve_fit` on nine zeros returns an arbitrary point: f50 = 8.63, s = 1.34, identical for S1/S3 × both directions. f10/f90 are meaningless.
"BELOW BAND" is the right side qualitatively (P(3) = 0, so any band lies above 3), but the reported band is an optimiser artefact.

Fix (v2, descriptive): define spanning between the two box faces orthogonal to d in a d-aligned box, or between opposite axis faces. Treat
all-zero or all-one P as "band not identified (> 3 / < 0.25)" instead of fitting.

## 5. percband D/B: multiplicity and weak signals (C/D)

- Four registered permutation tests (D1, D2, D3, B2) plus the P readings, with no correction registered. Only D3 passes (p = 0.0193; stat
  0.175; per-network rho 0.07, 0.61, 0.31, 0.09, −0.75, 0.25, 0.54, 0.36, 0.10). Holm over the D family (3 tests) needs p < 0.0167, and over
  all 4 tests p < 0.0125: **D3 does not survive**. It stands only as registered (uncorrected) and should be reported as such.
- dDE is negative for 153/153 pairs but tiny (−0.038 to −9e-5, median −0.017). D3 correlates a near-constant small shift.
- The pair sets differ by state (about 21 pairs with model logS per network pre, about 41 post), so D1 and D2 compare different, response-selected pairs.
- D code checked: the pivot column order (GK9o2m < pre) gives the right DE_post/DE_pre; the block-cut-tree path and the within-network
  permutation are correct; D1/D2 NOT SUPPORTED recomputed.
- B1 = 100 % is trivially met: R ≈ 10^3.7 against R* ≈ 29, because r_max is set by floor-T segments. It is uninformative. B2 is NOT
  SUPPORTED (rho −0.03, p 0.43); implementation matches the prereg (n = 34 connected of 38).

## 6. onsetscale_c C2 (coordinator's question): bridges counted per segment (D, reporting caveat; reading unchanged)

The prereg says "K9o2 bridge segments … same classes", so counting segments follows its wording. It is not a deviation, but it weights long,
finely segmented fractures (e.g. 194/HS5 background-long 38.3 m ×27, 218/HS4 background-short 7.4 m ×27). Recount from c_critbond.csv, using
(class, length to 0.1 m) as a fracture proxy:

| count | n | background-short | background-long | damage | small share | reading |
|---|---|---|---|---|---|---|
| segments (registered) | 668 | 0.693 | 0.243 | 0.064 | 0.757 | SMALL |
| distinct fracture per path | 70 | 0.743 | 0.186 | 0.071 | 0.814 | SMALL |
| distinct fracture per network | 43 | 0.698 | 0.233 | 0.070 | 0.768 | SMALL |

SMALL-FRACTURE CONTROL stands under every counting. Report the per-fracture shares alongside. All 38 paths carry bridges. No core segment
is a bridge: K9o2 apparently never "bridges" on cores, so the C2 classes exclude core by construction, which is worth a sentence.

## 7. Gates and QC (B/C/D)

- coregap gate compares only the marginal counts plus the not-connected count, not pair by pair. I checked per pair: BASE equals onsetscale
  C1b for 513/513 pairs. No effect. Suggest a per-pair equality gate. The gate did not test the premise of item 1.
- onsetscale_c has no gate beyond the asserts. The seg_i/seg_j check is present and correct (fix 1 as logged; the fix is only the wrapper
  order, confirmed in code).
- QC deviations (C, minor):
  - onsetscale_c qc has no input hashes (the prereg asks for "input file hashes": onset_distance_v1.csv, seg_*.npz, r*.json).
  - coregap qc has no environment dict and no npz hashes.
  - percband hashes CSV/JSON inputs but not the npz files.
  - No run stores hashes of the scen_gk9_v28 npz it reads.
- onsetscale C1b reading rule ignores the core class. MIXED hides a 63 % core majority (prereg design; the description should say so).
- C3: clipped length by 200-point sampling (error ≤ 0.5 % of length) and the core distance by 400-point sampling. Acceptable.

## Verdicts
- **onsetscale (O):** primary reading stands (field before: NOT PERCOLATION-LIKE, FASTER THAN NORMAL). The two r > 10 m diff readings should
  be UNDERPOWERED (item 3).
- **onsetscale (C):** C1b MIXED and C2 SMALL-FRACTURE CONTROL stand. Core share is tie-dependent (60.6–63.0 %). The per-fracture recount
  does not change C2.
- **percband:** P "BELOW BAND" is uninformative: the criterion cannot be met and the band is not identified. D1/D2/B2 NOT SUPPORTED stand.
  D3 SUPPORTED stands only uncorrected and fails Holm.
- **coregap:** "CORE CONTROL ROBUST" stands as coded (min 52.2 %; 50.7 % under other tie orders). The S1gap scenarios do not test what was
  registered, and a true seal of S1 closed patches gives 48.0 % (FAMILY-SPECIFIC, descriptive). The reading should not be used as evidence of
  robustness to the core-gap parameterisation.
