# verify_transient_prereg (31 Dec 2026): metric 2 of verify_seq redone with a transient model response to each stimulation's injection history

Committed before running `verify_transient_v1.py`. Bernard (02:04-02:05): metric 2 compared steady low-pressure model ratios with transient,
high-pressure field responses; "ok" to the transient version. DESCRIPTIVE. Remaining known mismatch: the model is linear (no pressure-dependent
aperture), so paths opened only at high pressure cannot appear.

Model: v16u9 states, networks 27, 199, 218, 247, settings as seq_flowpaths_v3. For stimulation k with source s_k, in the state after step k (primary)
and before step k (secondary):
1. Unit response: the forward code's constant-rate response at the 8 monitoring intervals to 1 mL/min at s_k (fw.fxh, TR-BDF2, 12 steps per
   decade, 1 s to the length of that day's injection record); transient QC (dfnhm.qc.transient_qc) stored and gated.
2. Rate history: the field cleaned flow of that day (injection protocol .dat, L/min x 1000 = mL/min, negative values = venting kept), averaged in
   60 s bins from injection start; model pressure at each interval = superposition of the unit response over the rate steps.
3. Per injection period (the hs_monitor_v4 periods): model net rise = level at period end minus level at period start minus the 10-min pre-period
   trend times the period length, as the field rule (levels = 1-min medians of the model curve sampled at 10 s).
4. Per interval: model value = largest net rise over the periods; field value = largest net rise over the periods (hs_monitor_v4 periods.csv, not
   clipped). Spearman correlation over the monitoring intervals present in the model, per network and stimulation.
Report also the model's largest net rise (kPa) per interval against the field's, for scale.
Output: out/verify_transient_v1/metrics.csv, per_interval.csv, summary.json (with qc). Figure: fig_seq_verify_v2 with panel d from this metric
(the steady version stays in fig_seq_verify_v1 / SI).
