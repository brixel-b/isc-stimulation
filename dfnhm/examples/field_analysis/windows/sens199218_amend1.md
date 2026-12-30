# Amendment 1 to sens199218_prereg.md (31 Dec 2026), logged before running sens199218_v2.py

sens199218_v1.py stopped at part 3: out/connectivity_seq_v2.json holds model connectivity for networks 27, 199 and 218 only (247 was
never in that run). It had written dates.csv and increments.csv (parts 1-2, kept as the v1 record; not read before this amendment).
Change: in part 3, ALL = the networks present in connectivity_seq_v2 (27, 199, 218); parts 1, 2, 4 unchanged (ALL = 27, 199, 218, 247).
sens199218_v2.py writes to out/sens199218_v2/.
