# verify_transient amendment 1 (2 Jan 2027, before running v2)
verify_transient is DESCRIPTIVE (verify_transient_prereg.md). Stage 1b reruns it at the C1 reference (v16u10), as the other stage-1b items.
Changes, none to the rules: verify_transient_v2.py takes --cal-file, --states, --seeds, --out; asserts that the step states were built with that
calibration; writes outputs only after the QC gate; records provenance. Networks at C1: all 9 (27, 59, 87, 194, 199, 202, 218, 231, 247), as the
other stage-1b items at C1 (at C1 only 27 is field-like, so the C0 set 27/199/218/247 has no special status there; it is also reported).
Reproduction first: v2 at C0 on 27, 199, 218, 247 must equal out/verify_transient_v1 (check_verify_transient_v2.py) before the C1 run.
Known from verify_seq: network 87, INJ1-3 has no open path to the model edge before HS5. The transient solve still has a solution there (storage
takes the injected volume), so no skip is added; if its QC gate fails, the run stops and a further amendment is logged before any rerun.
