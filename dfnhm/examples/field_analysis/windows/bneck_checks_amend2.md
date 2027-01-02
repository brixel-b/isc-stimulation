# bneck_checks amendment 2 (2 Jan 2027, ~10:05), written after bneck_checks_v3 stopped at the steady QC gate on C1 network 87 and BEFORE any
C1 summary or reading was computed (steady files of 7 networks were written; none was read beyond the run log lines).

What happened: in network 87 the HS5 step connects INJ1-3 to PRP1-1, PRP1-2, PRP1-3, PRP2-1 and PRP2-2: these pairs are disconnected on the
open graph before HS5 and connected after it (check on out/pathmaps_v2_c1 with dfnhm.paths_graph). The descriptive share of the step's change
in pair conductance carried by the path (check 2 addition) needs the pre-step conductance, which is zero: the solve fails the gate.
Amendment: for an "after" pair-state whose pair is disconnected in the pre-step state, the share is undefined: no pre-step solve, the
pair-state is flagged "connection_created" and counted in summary.json. Checks 1-3 themselves (breadth, f, S of the after state) are
unaffected and computed as before. Script bneck_checks_v4.py = v3 + this rule; C1 is rerun for all 9 networks into out/bneck_checks_v4_c1.
The partial out/bneck_checks_v3_c1 (7 networks) is kept and frozen; v4's rows for networks without a created connection must equal it.
