# Amendment 2 to fbg_structures_prereg.md (31 Dec 2026), logged before running fbg_structures_v3.py

Following the decision rule of steady247_prereg.md: steady247_diag_v1 showed that the network-247 failure (after_HS4, imbalance 1.64e-6 Q)
is round-off relative to a very small Q (8.9e-11 m3/s; worst node next to log T -2 segments); extended-precision residual refinement
passes the unchanged gate (7.3e-7 Q) and changes flow shares by at most 2.5e-6. Change: fbg_structures_v3 = v2 with the steady solver
steady_refined_v3 (= v2's scaled LU, then refinement with the residual in np.longdouble, up to 30 steps, keeping the iterate with the
smallest imbalance; gate unchanged) for all four networks, so B4 is computed for 247. Parts A, B1-B3 unchanged. Output out/fbg_structures_v3/.
