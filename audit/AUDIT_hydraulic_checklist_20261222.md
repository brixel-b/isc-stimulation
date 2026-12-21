# Audit of all hydraulic field data and results (checklist, 22 Dec 2026)

Requested by Bernard 22 Dec 00:20: audit all hydraulic field data, before and after stimulation, single- and cross-hole: all pulse tests
and all constant-rate injection tests. Done by Claude (no independent agent was requested), from a clean clone of
github.com/brixel-b/isc-stimulation at the commit of this checklist, with the uploaded archives re-extracted into new, empty folders.
This checklist is committed before any audit step; findings go to audit/AUDIT_hydraulic_report_20261222.md. Severity: CRITICAL (a
reported number or claim is wrong), MAJOR (a result cannot be reproduced or rests on an unverified input), MINOR (documentation, wording).
Nothing is fixed silently: each fix is a separate commit referenced in the report.

## A. Inventory and provenance
A1. List every pulse test and constant-rate injection (single-hole and cross-hole), pre and post, from the inventories
    (ISC_hydraulic_tests_inventory.xlsx, ISC_hydraulic_tests_{pre,post}_stimulation.csv, field_log_post_16032017.txt, preHs_jan2017_pt.xlsx).
A2. Match each test to a raw file; list tests without data and files without a logged test.
A3. Check dates, start times, intervals, rates and volumes in the analysis tables against the logs (rates Qpre/Qpost of the 36 pairs,
    pulse dp and volumes).
A4. Record SHA-256 of every archive and raw file used; note where scripts read from outside the repository (e.g. /tmp).

## B. Pulse tests (single hole, before and after)
B1. Re-extract the pre and post pulse archives into new folders; rerun pr.py (equal compliance) and pr2.py (compliance per test).
B2. Compare tests.csv, intervals.csv, result.json with the frozen outputs (identical, or differences explained).
B3. Recount flags (POOR, INCOMPLETE) and the known metadata problems (row-shifted summary, conflicting C_eff, logged pulse vs record
    start, PRP1-2 numbering, doubled volume); confirm each is handled as documented.
B4. Recompute the k vs k0 statistics (slope, R², p, k*) and the space-time panel values from intervals.csv.

## C. Constant-rate cross-hole tests (before and after)
C1. Verify every manifest of FLD3, XS, XS-2, XST, XR, CS, cs_abs (sha256sum -c).
C2. Rerun FLD3, XS, XS-2, XR (main), CS (main estimates; bootstrap on a subset), XST/XR/CS statistics; compare with frozen outputs.
C3. Check the pair inputs (source, observer, r, pre_test, post_test, Qpre, Qpost) against the logs and interval geometry.
C4. Check the raw-record handling: time origin, units (kPa, mL/min), rate normalisation, records used as recorded.

## D. Constant-rate single-hole tests
D1. Inventory of single-hole constant-rate injections (incl. the source-interval pressure of each cross-hole test), pre and post.
D2. State what has been analysed and used, and what has not.

## E. Code, process, numbers
E1. Review fld3.py, xs.py, xs2.py, pr.py, pr2.py, xr.py, cs.py, the R scripts: definitions, units, sign conventions, edge cases.
E2. Process: each *-prereg tag precedes its results commit; amendments approved and tagged before use; post hoc work labelled.
E3. Trace every number in RESULTS.md and in the five project documents' latest status sections to an output file.
E4. Report with findings by severity, fixes made, and what remains open.
