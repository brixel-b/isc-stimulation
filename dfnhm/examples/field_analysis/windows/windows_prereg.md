# Boundary-free windows and calibration targets (TW): pre-registration — 22 Dec 2026, APPROVED by Bernard 23:04 (option A; GO thresholds; fit cut-offs 0.1 / 0.2)

Field data only. Modelling plan v2, step 1 (second half). Nothing in this registration has been computed; the onset results of
22 Dec (onset-results-20261222) and the 15 Dec boundary times are known.

## 1. Purpose
Fix, reproducibly and before any recalibration, (a) where each pre-stimulation cross-hole record is free of the tunnel boundary and
(b) the targets the step-2 networks will be conditioned on. They replace the v12 target table (producing script missing). The same
script will later be applied unchanged to simulated records, so field and model are measured the same way.

## 2. Data
Amendment-1 raw records (1 Hz), pre-stimulation tests of the FLD3 sources (12), every observation interval recorded; rates, t* and
noise as in out/fld3_a1/pairs.csv. Post records are processed identically (for the change; not calibration targets).

## 3. Definitions
- Rate-normalised pressure p~ as in the onset test (60 s running median, baseline = median of the first 10 s, divided by Q), resampled
  on 20 log-spaced times per decade (median within each bin).
- Bourdet derivative of p~ with smoothing L = 0.2 log units on those times.
- Response class: FLD3 pre class (3 sigma): RESPONDS / NO RESPONSE / not determinable.
- Onset (calibration version): as the onset test, but with the pre-only threshold 3 sigma_pre / Q_pre (the onset test used the noisier
  of the two epochs because it compared epochs; calibration uses one epoch).
- Window end t_end = the boundary time by the 15 Dec primary rule (derivative maximum after the onset, followed by a >= 30 % drop),
  recomputed on these records; if no boundary is found, t_end = t*.
- Window = [t_on, t_end]. Usable if it spans >= 0.5 log units (a factor 3.2 in time) and holds >= 8 log-spaced samples.
- Fit in the window: dfnhm.derivfit.fit_curve unchanged (pressure and derivative together), Theis (n = 2) as the main target and
  generalised radial flow (n free) alongside, distance r = 3D distance between interval midpoints. A fit counts if the RMS log residual
  of p~ is <= 0.1 and of the derivative is <= 0.2 in the window.

## 4. Targets for step 2 (per pre-stimulation pair)
- All pairs: response class.
- Responding pairs: onset t_on.
- Responding pairs with a usable window and a counted fit: Theis T and S in the window.
- Held-out pairs: as Phase 2b (the PRP-observed pairs), so calibration and validation stay comparable; with more pairs than the v12
  table, this is applied as: every pair whose observer is a PRP interval is held out.
- S1 intervals (for the GO rule): those in an S1 structure in sitesec.STRUCT (INJ1-1, INJ1-2, INJ1-5, INJ2-1, INJ2-2, PRP2-1, PRP3-1).
- T and S from the Theis fit: C (kPa per mL/min) -> T = (1 mL/min in m3/s) / (4 pi C rho g / 1000), S = 4 T t_c / r^2.

## 5. Readings (feasibility of step 2, decided now)
- GO if >= 20 responding pairs have a usable window and a counted Theis fit, from >= 5 sources, including >= 4 pairs that involve an
  S1 interval (as source or observer).
- NO GO otherwise: step 2 is rethought before any calibration (e.g. onset and class only as targets, or keep a boundary).
Reported beside it: per source, the window length and how often the boundary ends it; Theis vs n-free fits; the pre/post change of T
and S on pairs usable in both epochs (descriptive, compared with the curve-shifting result).

## 6. The INJ2-4 question (decision needed before approval)
The tunnel boundary arrives clearly earlier after stimulation at INJ2-4, while its onsets barely change; the change there may lie on
the path to the tunnel. Dropping the tunnel from the model therefore also drops that signal.
- **Option A (recommended):** drop the tunnel; windows end at the boundary; the earlier boundary arrival stays a field result (15 Dec)
  that the 2D models do not try to reproduce.
- **Option B:** replace the tunnel with a generic far boundary (one distance and one conductance, calibrated) and add the boundary
  time as a target; keeps the signal, adds two parameters and the questions about the AU tunnel geometry.
- **Option C:** keep the drained tunnel as now; use only early-time targets. Simplest, but keeps the boundary you were uncomfortable with.

## 7. Procedure
New script windows.py; outputs out/windows/ (targets table, per-pair windows, figure), frozen (chattr +i, SHA-256 manifest). Tags
windows-prereg-DATE after approval and before computing; windows-results-DATE after.
