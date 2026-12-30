# Constraints on the step-by-step decomposition from the stimulation-day data — rules (written before running any of the checks)

31 Dec 2026, 00:50. Bernard (30 Dec 23:39): run all checks; order left to Claude. All analyses DESCRIPTIVE (no test, no p-value).
Inputs as hs_monitor_prereg.md (same archives and SHA-256 prefixes, HS_RAW folder) plus out/hs_monitor_v3 (frozen), out/windows/pairs.csv,
out/onset/pairs.csv, isc_in/src/data/cri_pre_responses.csv and cri_post_responses.csv, the Stimulation Log Book (jacking pressures),
out/scen_gk9_v29_seq (networks 27, 199, 218, 247), and the FBG files of the HS5 archive. Order: A, B, C, D, E, F, G.

## A. Day-to-day starting pressures (script hs_constraints_v1.py, part A)
Per monitoring channel and stimulation day: start level = median of the monitoring pressure over the first 15 min of the day's file
(all before injection); end level = median of the last 30 min of the file. Noise as hs_monitor_v3 (SD of the detrended 15 min before
injection). Change of the start level against the HS2 day (8 Feb, before any stimulation): 'raised' if > max(5 SD, 5 kPa).
Reported for each day: start level, change vs 8 Feb, previous day's end level, and the fraction of the previous day's end-level excess
(over its own start) still present at the next day's start. Gaps between days (weekend 11-12 Feb) are noted, not interpolated.

## B. Low-pressure responses to the cycle 1.1 steps (part B)
Window = injection start t0 (injection pressure >= 0.3 MPa) to the start of the first injection period of hs_monitor_v3
(flow >= 0.2 L/min), truncated at the first time the injection pressure exceeds 0.8 x the logged jacking pressure
(HS2 4.8, HS4 7.0, HS5 6.5, HS3 4.5, HS8 5.0, HS1 3.8 MPa; HS1 lower value used). Response = monitoring level at the window end
minus the level at t0 (1 min medians) >= max(5 SD, 5 kPa), with the rise starting after t0 (>= 3 SD for 3 bins).
Reported: rise (kPa), onset (min after t0), maximum injection pressure in the window, and the January class of the same pair.

## C. Detection limit of the 'during only' pairs (part C)
For each pair classed HYDRAULIC in hs_monitor_v3: response ratio during stimulation = rise in its first responding period /
(maximum injection pressure in that period - injection pressure level at t0 (median of the first 2 min after t0)).
Predicted amplitude in a repeat test = ratio x source overpressure of that test (dp_max_kPa of the source row in
cri_pre_responses / cri_post_responses; largest over the tests of that source). Detectable if predicted >= 5 x the noise of the
monitoring interval in that test (noise_kPa of the obs row; median over tests of that source). Reported for January and March.
Pairs whose predicted amplitude is below detection are labelled 'during only, not testable' instead of 'during only'.

## D. Eligibility matrix (point 1; part D)
Lasting changes = field pairs of out/windows/pairs.csv with a class change from NO RESPONSE to RESPONDS (gained) or a finite
onset change dlog_ton >= 0.1 (earlier onset) in out/onset/pairs.csv. For each such pair (A, B) and stimulation k:
ELIGIBLE if A or B is the stimulated interval of k, or A or B is a monitoring interval classed HYDRAULIC during k (hs_monitor_v3)
or responding in its last period; NOT REACHED if both A and B are monitoring intervals with no response during k and neither is the
stimulated interval; UNKNOWN otherwise (an endpoint not monitored during k). Output: pair x stimulation matrix and, per pair,
the number of eligible stimulations.

## E. Model starting-state contradictions (point 2; part E)
For each source (stimulated interval) -> monitoring pair: STRONG contradiction if the field class in January is NO RESPONSE, the
pair is not HYDRAULIC during its own stimulation (hs_monitor_v3) and the model connects it ('resp') in pre' in >= 1 of the 4 networks;
WEAK if January is NO RESPONSE but the pair responds during the stimulation, and the model connects it in pre'. Also: pairs that
respond in January but are not connected in the model's pre'. Counts by network.

## F. FBG strain during HS5 (part F, script hs_fbg_v1.py)
Read the three FBG files (FBS1-3: sensor depths, time vector, strain per sensor). For 10 Feb 2017 from 08:00 to 17:00: strain change
of each sensor relative to the median of the 15 min before HS5 injection start. Report the sensors with the largest absolute change,
the time each first exceeds 5 SD of its pre-injection noise, and the onsets of the HS5 responses at PRP1-2 and PRP2-2 (hs_monitor_v3,
same threshold logic). Descriptive comparison of timing (strain before, with or after the pressure response). Sensor positions are
taken from the files' depth vectors; borehole geometry is not used here (no distance claims).

## G. Check sheet of the 48 classifications (part G)
One figure: 48 thumbnails (6 stimulations x 8 monitoring intervals), each with its hs_monitor_v3 class, responding periods, January
and March class of the pair, for Bernard to confirm or correct by eye. Corrections by Bernard are logged as such and do not
overwrite hs_monitor_v3.
