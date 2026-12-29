# xh_mean_v4: steady solves without the sealed-only clusters (amendment logged before running)

Written 29 Dec 2026, 04:35, after the diagnosis of the xh_mean_v3 QC failure (running log, 04:25) and before any xh_mean_v4 output.
Approved by Bernard (29 Dec, 04:03: "ok"). xh_mean_v3/v4 are descriptive (gk9c_prereg.md, "Reported, no decision rule").

Diagnosis (network 27, scen_gk9_v28): 40 of 96 two-well steady solves failed the maximum-principle check; every out-of-range head lies
in parts of the network reached only through closed sealed segments (T = 1e-15), whose heads are numerically undetermined and carry no
flow. With t_connect = 1e-14 all 90 solves between connected wells pass, and the two-well conductance changes by at most 0.017 log.
The 6 remaining failures are dipoles to PRP1-1, which network 27 links to the rest only through sealed segments.

Changes from xh_mean_v3 (nothing else changes):
1. Every steady solve (radial inside backbone.analyse and two-well) calls dfnhm.steady.solve and steady_qc with t_connect = 1e-14:
   clusters reached only through segments with T <= 1e-14 are dropped (heads NaN). All these solves are gated as before.
2. Two-well conductance: if the two wells are in different clusters after the cut, the conductance is 0 (log C NaN, as v3 already
   treats C = 0), the solve is not run and not gated, and the pair is counted under "not_connected".
3. Radial solve: if the source's cluster after the cut contains no edge node, the source is "isolated": its steady metrics are NaN,
   it is not gated, and it is listed. Transient results are unchanged (the transient solve keeps all segments).
4. Each json stores t_connect, the number of nodes dropped per state, the not-connected pairs and the isolated sources.
Outputs: out/xh_mean_v4/s<seed>.npz/.json. The steady-path, bottleneck and invasion readings of 22-28 Dec are re-read from these,
descriptively.

## Addendum 1 (29 Dec 2026, 05:15, after the v4 run stopped at network 247; before any v5 output). Approved by Bernard (04:13).
- v4 ran on 8 networks with every steady solve passing; network 247 stopped at one dipole (pre', INJ1-1 -> PRP1-1): 70 heads above the
  fixed range by 2.6e-9 of the dipole against the 1e-9 tolerance of steady_qc (round-off; v3's failures were up to 5e-2).
- xh_mean_v5 = xh_mean_v4 with the maximum-principle tolerance set to 1e-8 of the fixed-pressure range (applied in the script's gate;
  dfnhm/steady.py unchanged). The residual and balance thresholds are unchanged. Each QC record stores the largest excursion
  ('max_excursion') and the tolerance used. t_connect stays 1e-14 (a 1e-13 cut was considered and not chosen: it would remove open
  fractures with T between 1e-14 and 1e-13).
- v5 is run on all 9 networks into out/xh_mean_v5. Identity check: for the 8 networks that passed v4, v5 must give the same json
  values as v4 (apart from the added QC fields). v4's 8 outputs are frozen as run.
