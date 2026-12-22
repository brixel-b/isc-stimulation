# Cross-hole response onset (ON): pre-registration — 22 Dec 2026, APPROVED by Bernard 22:52-22:55 (3 sigma from the noisier epoch, held 60 s; individually earlier = >= 0.1 log and >= 60 s; verdict on the 56 both pairs, amplitude grid as interpretation)

Field data only. Written before any onset time was computed; only record start times and lengths were inspected
(all records start at injection start; lengths 0.2-62 h).

## 1. Question
Do the cross-hole pressure responses start earlier after stimulation? The onset is early-time information, so it is the response time
least affected by the tunnel boundary (modelling plan v2, step 1; choice of onset as primary: Bernard, 22 Dec 22:47).

## 2. Data and pairs
- Raw 1 Hz records (preCri / postCri, '01_raw files'), input amendment 1 (main input set), the FLD3 pairs and their post tests,
  rates Q_pre / Q_post, common duration t* = min(pre, post record length) and noise sigma_pre / sigma_post, all as in
  out/fld3_a1/pairs.csv (sigma = 1.4826 x MAD of the record minus its 300 s running median on [0, t*]).
- Primary set: FLD3 3 sigma 'both' pairs (56; 9 sources). Gained pairs (20) are reported separately (onset after only).

## 3. Definitions (identical before and after)
- Smoothed record: 60 s centred running median of dp; baseline b = median of the first 10 s; rate-normalised pressure
  p~(t) = (smoothed dp(t) - b) / Q.
- Threshold, one per pair, the same in both epochs: theta = 3 x max(sigma_pre / Q_pre, sigma_post / Q_post). Using the larger of the
  two keeps the post tests at a higher rate (INJ1-1: 50 -> 200 mL/min) from looking earlier because their noise counts for less.
- Onset t_on: first time in [0, t*] at which p~ exceeds theta and stays above it for >= 60 s. Censored (no onset) if never reached.
  Onsets before 20 s are recorded as 'immediate' (<= 20 s, within the smoothing and baseline time); a pair immediate in both epochs is
  dropped.
- Change per pair: dlog t_on = log10(t_on,pre / t_on,post); > 0 = earlier after stimulation. A pair counts as individually earlier
  (or later) only if |dlog t_on| >= 0.1 and |t_on,pre - t_on,post| >= 60 s (timing resolution of the smoothing).
- Amplitude change, for interpretation: dlog A = log10(A_post / A_pre), A = p~ averaged over the last 10 % of [0, t*].
- Boundary flag: where the 15 Dec boundary rule (tag boundary-prereg-20261215) found a boundary time t_b in that epoch and t_on > t_b,
  the onset is flagged (a drained boundary can only delay an onset, not create one).

## 4. Reading (primary set)
Same tests as XS H2: Wilcoxon signed-rank on dlog t_on, one-sided (> 0), AND source-cluster sign-flip test (mean dlog t_on per
source, all 2^k patterns), one-sided.
- EARLIER ONSET SUPPORTED if both p < 0.05.
- NOT SUPPORTED if the median dlog t_on <= 0.
- otherwise WEAK.
Reported beside it: median ratio, counts individually earlier / later / unchanged, per source.

Interpretation grid (stated now). At a fixed normalised threshold the onset also depends on amplitude: a pair that became more
transmissive with unchanged diffusivity responds with a smaller normalised pressure and reaches the threshold later.
- Earlier onset with equal or smaller normalised amplitude: faster diffusion (the amplitude cannot explain it).
- Earlier onset with larger normalised amplitude: faster diffusion or better connection; not separable from the onset alone.
- Later onset with smaller amplitude: consistent with higher T at unchanged D.
Counts of pairs in each cell are reported, no verdict.

## 5. Alongside (descriptive, no verdict)
- t50 (XS H2 definition) recomputed on [0, min(t*, t_b)] where a boundary was found, to show whether H2 (x1.39) depends on the
  late, boundary-affected part of the records.
- Results by source, with INJ1-1 and INJ1-4 (least affected by the tunnel) shown first.
- Gained pairs: post onset times and their distance to the source.

## 6. Not blind, and caveats
Known before this registration: XS H2 (t50 x1.39), the 15 Dec boundary times (earlier after stimulation at INJ2-4), the FLD3 classes.
Onset depends on the noise level and the threshold (3 sigma fixed here, as FLD3). Normalising by Q assumes linear response (INJ1-1
rate x4). Short tests (0.2-0.3 h) can censor distant pairs in both epochs.

## 7. Procedure
New scripts onset.py (and a figure script); outputs out/onset/, frozen (chattr +i, SHA-256 manifest). Tags onset-prereg-DATE after
approval and before computing any onset; onset-results-DATE after.
