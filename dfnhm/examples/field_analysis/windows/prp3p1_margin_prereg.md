# prp3p1_margin_prereg (31 Dec 2026): is INJ1-1 -> PRP3-1 a strong contradiction of the model's starting state?

Committed before running `prp3p1_margin_v1.py`. Bernard (00:41 "yes ok"). DESCRIPTIVE check of check E's one STRONG case.
Known before: field January (INJ1-1 test, 104,799 s, source +521 kPa): PRP3-1 noise 1.11 kPa, change at end +1.16 kPa, maximum +2.5 kPa,
trend value 0.81, class NO RESPONSE (March: NO RESPONSE). Model pre' of networks 27, 199, 218, 247: responds, onsets 8,981-25,862 s.

## M. Model amplitude (pre' state, networks 27, 199, 218, 247)
Rebuild each network as seq_flowpaths_v3 / scen_v29_seq (p2n_core, v16u8 calibration, sitesec_v17, link_inj2p4_v1, IV_T0 refit_v2,
noflow); state pre from out/scen_gk9_v29_seq/v16u8/seg_<seed>.npz (b_pre, s_pre); simulate the January INJ1-1 source exactly as
scen_v29_seq run() (Q = FAC x Qpre x MLMIN / H, time grid 1 s to t*, 12 per decade; all observation intervals of that source).
QC: dfnhm.qc.transient_qc on the solve, gated; settings stored. Reproduction check: the windows-library response flag and log t_on for
INJ1-1 -> PRP3-1 must equal those stored in r<seed>.json (|d log t_on| <= 0.01); if not, the network is flagged and not interpreted.
Report per network: model dp at PRP3-1 at t* (end of the test) and its maximum, the time when dp first exceeds 1 x and 5 x the field
noise (1.11 and 5.5 kPa), and the noise value the model's detection used (pre_sigma).

## F. Field record (January, corrected file isc_in/src/data/pre_cri_corr_v1/inj1p1/cri_inj1p1_mon_bu.txt)
PRP3-1 and reference intervals = the monitoring intervals classed NO RESPONSE to INJ1-1 in January (cri_pre_responses.csv), excluding
PRP3-1. Per channel: linear trend over the test (kPa/day) and the median of the last hour. Common-mode-corrected PRP3-1 = PRP3-1 minus
the median of the reference channels at each time (only if there are >= 2 references); its change over the last hour vs the first hour.

## Decision (fixed now)
STRONG stands if the model dp at PRP3-1 at t* >= 5.5 kPa in >= 3 of 4 networks AND the field corrected end change is < 2 x noise
(2.2 kPa). Otherwise the case is downgraded to AMBIGUOUS and no barrier model (pre'') is built for it.
Output: out/prp3p1_margin_v1/summary.json, model.csv, field.csv, traces.npz.
