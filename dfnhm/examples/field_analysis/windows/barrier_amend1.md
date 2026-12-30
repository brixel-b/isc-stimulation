# Amendment 1 to barrier_prereg.md (31 Dec 2026), logged before running barrier_v2.py (Bernard 00:54 "yes try A")

barrier_v1 failed in all four networks: every non-borehole, unchanged segment of the INJ1-1 -> PRP3-1 widest route lies on the widest
route of a January-responding pair (barrier_diag_v1). Change to stage 1, rule 1-2 (protection by response instead of by path membership):
1. Excluded from sealing, as before: borehole segments and segments changed by any stimulation step (patches, bridges).
2. Kept pairs = field RESPONDS in January (out/windows/pairs.csv) AND model responds in pre' (r<seed>.json). Their widest routes in pre'
   are used only to decide which sources to re-check.
3. Loop: on the current INJ1-1 -> PRP3-1 widest path, take the weakest candidate (rounded log T, then segment id) not yet rejected; seal
   it (log T -15); re-run the January transient of INJ1-1 (all its observation intervals) and of every other source with a kept pair
   whose pre' widest route contains the segment. If any kept pair stops responding, unseal it, mark it rejected and take the next
   candidate on the same path. If none is lost, keep the seal; stop when INJ1-1 -> PRP3-1 does not respond.
4. FAIL if the sealed length would exceed 5 m, if every candidate on the current path is rejected, or after 300 candidate trials.
5. Everything else of barrier_prereg.md (QC gate, January check of all 12 sources, stage 2, acceptance criteria) is unchanged.
Output out/barrier_v2/.
