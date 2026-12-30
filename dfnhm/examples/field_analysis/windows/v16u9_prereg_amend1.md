# v16u9 pre-registration — amendment 1 (30 Dec 2026, 11:20), logged before use

Context: the part-1 reproduction gate (calcheck_v16u9_v1, out/calcheck_v16u9_v1, frozen, reading "GATE FAILED: no reading") reproduced
the 23 Dec v16u8 calibration objectives on all 8 seeds with absolute differences 5.7e-10 to 1.7e-8 (relative <= 8.4e-9). The registered
tolerance of 1e-9 (absolute) was too strict for code that has changed since 23 Dec (sitesec_v15 -> v16 -> v17 paths, audit fixes); the
p2n reproducibility gate uses 1e-6. Decided by Bernard 30 Dec 11:18 ("Amend tolerance to 1e-6").

Amendment: the part-1 gate passes if every per-seed objective agrees within a RELATIVE tolerance of 1e-6. The gate values are those
already computed (out/calcheck_v16u9_v1/jobs/nolink_*.json, frozen); they are not recomputed. Everything else in part 1 is unchanged:
grid, objective, seeds, choice and reading. The grid is run by calcheck_v16u9_v2.py (output out/calcheck_v16u9_v2).
Bernard also chose to run the grid on the Hetzner server (11:18); see the run note in the running log.
