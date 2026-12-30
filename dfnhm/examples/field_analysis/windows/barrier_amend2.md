# Amendment 2 to barrier_prereg.md (31 Dec 2026), logged before running barrier_v3.py

barrier_v2 (amendment 1) built a barrier in network 27 (4 segments, 0.94 m) that silences INJ1-1 -> PRP3-1, but the January check then
showed two kept pairs lost (INJ1-4 -> INJ2-2, INJ1-4 -> PRP3-1): amendment 1 re-checked only the sources whose kept-pair widest routes
contained the sealed segment, and three of the four seals were off those routes yet still cut INJ1-4's responses. Bernard's choice A
was "seal only if every January-responding pair keeps its model response"; amendment 1's shortcut did not implement it fully.
Change (rule 3 of amendment 1): after each trial seal, re-run the January transients of ALL sources that have a kept pair (not only those
whose routes contain the segment). Everything else unchanged. barrier_v2 outputs are kept as the record (network 27 only; it would not
be accepted under criterion (c)). Output out/barrier_v3/.
