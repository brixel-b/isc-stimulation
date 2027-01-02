# pairclass amendment 1 (2 Jan 2027, ~09:35), written after pairclass_v1 stopped at the steady QC gate and BEFORE any result was seen
(v1 writes its outputs only at the end; nothing was written or printed except the gate message).

What happened: in network 218 a class-C model pair is not connected on the open graph (T > 1e-14) in pre: the two-point steady solve gives
zero flow at one end (two-end balance 2.0). The prereg did not foresee disconnected pairs in the conductance part.
Amendment: before each steady solve, connectivity is checked on the open graph (dfnhm.paths_graph, the definition of the solver). If the pair
is disconnected in pre or in the state, no solve is made: dlogCeff is left empty and the pair is flagged (disconnected_pre,
disconnected_state; "connection created" if disconnected in pre and connected in the state). The counts of flagged pairs are reported per
state and class. Fitted dT, dS and onset readings are unchanged. Everything else in the prereg is unchanged. Script pairclass_v2.py.
