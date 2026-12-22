# Input amendment 1: three pre-stimulation constant-rate records recut from the continuous logs (22 Dec 2026)

Approved by Bernard 22 Dec 2026 02:34 ("yes" to: recut PRP2-2, INJ1-1 and PRP1-1 from the logs, trace the remaining post records, then
rerun FLD3, XS, XS-2 and CS as tagged amendments). Committed and tagged (`inputs-amend1-20261222`) before any rerun.

## Why
Tracing every existing pre record to Bernard's continuous logs (prehs_inj.txt, prehs_mon.txt; audit/pre_record_trace) showed:
- PRP2-2 pre: the record is test SW_CRI_PRP22_2 (11 Jan 2017, injection from 08:20, 50 mL/min logged, 51.4 by the flow meter, dP 667 kPa),
  not SW_CRI_PRP22_1 (10 Jan, 10 mL/min) as the inventory states; it starts 5 min after the injection started.
- INJ1-1 pre (FS_CRI_INJ11_1, 13 Jan, 50 mL/min): t = 0 is 60 s after the onset of the source pressure rise.
- PRP1-1 pre (SW_CRI_PRP11_1, 10 Jan, 400 mL/min): the record is not found in the logs (source rise 141 kPa in 735 s; log about 58 kPa;
  inventory dP 95 kPa).
The other 11 pre records and 30 of 31 post records match the logs exactly (0.0 kPa) and start within 35 s of the source onset where the
source is in the logs.

## What changes (inputs only; methods, windows, thresholds and tests unchanged)
1. New records, same format as the originals (e_time from injection start; dp = P - P(t = 0) per interval; one *_inj file with INJ1/INJ2,
   one *_mon file with PRP1-3/SBH4), cut from the cleaned logs (repeated or backward time stamps at file joins removed; nothing else changed):
   - PRP2-2: test of 11 Jan; t = 0 at the onset of the PRP2-2 rise; end at the shut-in.
   - INJ1-1: t = 0 at the onset of the INJ1-1 rise; same absolute end as the original record.
   - PRP1-1: test of 10 Jan; t = 0 at the onset of the PRP1-1 rise; end at the shut-in.
   Onset: first sample after which the 31 s running median stays above the pre-test baseline by max(5 sd, 0.5 kPa) for 10 s (the sample
   before it). Shut-in: first drop of the running median below its 30 s maximum by max(1 kPa, 10 % of dp).
2. Primary (same-rate) source set in XS and XS-2, by the pre-registered rule (same rate before and after): PRP2-2 moves from the
   rate-changed list to the primary list (10 primary sources instead of 9). Nothing else in the lists changes.
3. Pre inventory: a corrected copy (originals untouched): PRP2-2 analysis_file moved to SW_CRI_PRP22_2, rate_used 50 mL/min.
4. The original raw tree and inventory stay in place; the reruns read a separate tree in which only these three records are replaced.

## Reruns (new output folders; the frozen outputs stay for comparison)
FLD3 -> out/fld3_a1, XS -> out/xs_a1, XS-2 -> out/xs2_a1, CS main and S2 -> out/cs_a1 (with the fixed bootstrap seed), CS statistics.
Expected effects: PRP2-2 becomes a same-rate source in FLD3/XS (primary set may change); INJ1-1 pairs shift slightly at early time
(CS: 5 pairs); PRP1-1 pairs change. Results are reported side by side with the frozen ones; adopting them as main results is Bernard's
decision after he has seen them.

## Extension (approved by Bernard 22 Dec 2026 11:49): S2b, S2c and S2d
The pre-registered seismicity tests S2b, S2c and S2d read the FLD3 response classes. They are rerun unchanged on the amendment-1 FLD3
classes (out/fld3_a1/pairs.csv) into out/s2b_a1, out/s2c_a1, out/s2d_a1 (summaries figures_out/s2*_summary_a1.json); the frozen 12 Dec
results stay for comparison. Code change: environment overrides for input and output paths only (S2_SUFFIX, FLD3_OUT).
Also decided by Bernard at 11:49: FLD3b is not pursued; the claim is worded "added cross-hole pressure responses where the S1 zones were
poorly connected".
