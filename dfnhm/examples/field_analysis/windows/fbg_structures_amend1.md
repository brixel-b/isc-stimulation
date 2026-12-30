# Amendment 1 to fbg_structures_prereg.md (31 Dec 2026), logged before running fbg_structures_v2.py

fbg_structures_v1.py stopped at the steady QC gate before writing any output: network 247, state after_HS4, HS5-source radial
steady solve, max imbalance 1.64e-6 Q against the 1e-6 Q tolerance (componentwise residual 1.9e-14, passes). Nothing was read out.

Change (scope, not tolerance): part B4 (flow share near the sensors) is reported only for networks whose two steady solves both pass
the unchanged gate (1e-8 componentwise, 1e-6 Q imbalance). For a network that fails, B4 is left empty and the failed QC record is
kept in summary.json under `qc.failed_excluded`. Parts A, B1-B3 need no solve and run for all four networks. The gate is still
applied (dfnhm.qc.gate) to every solve whose result is used. The tolerance is not changed.
