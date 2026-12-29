# Steady solver fix (29 Dec 2026; audit 28 Dec M2 and m6, audit 29 Dec MA5)

New module `dfnhm/dfnhm/steady.py` (flow.solve and dfnhm.qc.steady_qc unchanged, so older results reproduce):
- `steady.solve`: same problem and live-cluster rule as flow.solve; pressures solved relative to the lowest fixed value; free block
  scaled symmetrically (D^-1/2 A D^-1/2), factored once, 5 refinement sweeps. Optional `t_connect` (remove segments with T <= value;
  not used by default).
- `steady.steady_qc`: internal sources in the balance (m6); maximum principle checked when there is no internal source; componentwise
  error with pressures relative to the lowest fixed value, denominator floored at 1e-12 of its largest value.

**Cause found.** The main error of flow.solve came from the pressure offset: p0 = 3e5 Pa carried through the solve on top of a 1e4 Pa
signal, with conductances spanning ~14 decades. Removing the offset alone removes the out-of-range heads (0 of 75,636 live nodes in
every radial case, against 14,000-14,700 with flow.solve in this check).

**Amendment to the gate (decided after seeing the development runs, steady_fix_check_v1-v3; logged here before any analysis uses it).**
The gated componentwise error (threshold 1e-8, unchanged) is taken over free nodes whose head is >= 1e-6 of the largest head. On
edge-drained solves 2-6 nodes next to the zero-head edge carry heads of ~5e-8 of the source head and componentwise errors of 2-7e-8
that more refinement does not reduce (5, 20 and 60 sweeps give the same value). The error over all free nodes, the number of nodes above
1e-8 and the largest absolute nodal residual over the largest segment flux (<= 4.2e-7) are reported with every solve.

**Verification** (out/steady_fix_check_v4.json; network 27, pre' and GK9o of scen_v27_store; 3 dipoles, 3 edge-drained radial solves,
3 internal-source solves per state):
- new solver: all 18 cases pass; componentwise error 3e-16 (dipoles), 0.8-2.2e-9 (radial and source); no head out of range;
- flow.solve: all 18 fail the new QC (componentwise 7e-7 to 7.6e-4; 10-14,700 heads out of range);
- an independent solve of the same offset-free system without scaling (scipy spsolve) gives the same L_h1 and L_h10
  (9,866.1 m and 6,950.1 m, pre', inj1p4) and heads within 0.0094 of the source head.

**Correction to audit pass 2, MA5.** The audit's reference solve kept the p0 offset; its L_h1 of 11,096 m (pre', inj1p4) is therefore
not a reference. With the fixed solver L_h1 = 9,866 m against 9,833 m from xh_mean_v2's masked heads (+0.3 %), not +11-12 %. MA5's
conclusion that v2's steady heads were solver failures stands (the masked nodes were real failures); its size estimate does not.
L_h10 changes by -0.7 % (7,001 -> 6,950 m).

Steady analyses from now on use `steady.solve` and gate on `steady.steady_qc` (xh_mean_v3 and any flow-path, bottleneck or invasion
re-analysis).
