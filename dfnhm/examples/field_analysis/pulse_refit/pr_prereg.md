# PR — refit of all pre/post pulse tests (Cooper–Bredehoeft–Papadopulos): pre-registration (16 Dec 2026)

Requested by Bernard 16 Dec 14:26 ("re-fit all the data to the pulse test solution"). Choices approved 16 Dec (question card):
compliance equal pre/post per interval (primary); all 17 intervals. Nothing fitted before tag pr-prereg-20261216.

## Why
posths_pt_summary.txt (postHS_pt.zip) has its parameter columns shifted by one row relative to the test labels from ~INJ2-5 on
(checked against the test inventory: e.g. row 'prp1p2_a' carries PRP1-1's 16 kPa pulse). The post T of up to 8 unstimulated
intervals, and hence data/aperture_all_intervals.csv dlogk, may use another test's parameters. PRP1-2 post pulses decay 2–5×
faster than pre, yet dlogk = −1.12.

## Data (fixed loading rules)
- Pre PRP: preHs_<int>_<n>_raw.txt (cols: t [s], dp [kPa], dp/dp0). PRP3-1 has no such file: pt_prp3p1_<n>.txt (t, p) normalised
  as y = (p − b)/(p0 − b), b = median of the last 5 % of the record, p0 = first sample.
- Pre INJ: pt_<int>_<n>.txt (t, dp, dp/dp0; comma). Re-cut variants pt_<int>_<n>a.txt are excluded (same test, different cut).
- Post: postHS_pt/_dp input/<int>/pt_<int>_<x>.txt (t, dp, dp/dp0) for every interval.
- Byte-identical files: keep one (preHs_prp1p2_3_raw.txt = _2).
- INJ2-4: no pre pulse test → post only, no change computed.

## Model and fit
- y(t) = F(α, t/τ), Cooper, Bredehoeft & Papadopulos (1967): F = (8α/π²) ∫ exp(−βu²/α) / (u f(u)) du, β = t/τ,
  f = [uJ0 − 2αJ1]² + [uY0 − 2αY1]². Numerical integration in ln u (validated: α = 1e−3, β = 1 → 0.573).
- Window: t > 0 up to the first sample with y < 0.02 (or the end). Least squares on y, equal weights.
- α on a half-decade grid 1e−10 … 1e−1; for each α, τ optimised (bounded, log τ); best (α, τ) by SSE.
- τ = C_s ρ g / (π T) with C_s the system compliance → with C_s equal pre/post per interval, Δlog T = log10(τ_pre / τ_post).
- Interval value per campaign: median log τ over its tests; spread = range over tests.
- Flags: INCOMPLETE if y at the last fitted sample > 0.1 (τ is then a lower bound → T upper bound); POOR if R² < 0.95;
  FAST if the window holds < 5 samples (τ unresolved at the record's sampling).

## Outputs and comparisons (descriptive)
- Per test: α, τ, R², flags. Per interval: Δlog T (refit) vs dlogk in data/aperture_all_intervals.csv; sign agreement; list of
  intervals whose sign or magnitude (|difference| > 0.5 log) changes.
- Sensitivity: α fixed at 1e−5 for all tests.
- Agreement with the cross-hole source injectivity change (XS-2, 8 source intervals): Spearman ρ, sign agreement.
- Re-run on corrected values (same code, same rules, labelled 're-run on refit data'): dk_connectivity P1, P2 and the descriptive
  distance / pressure correlations; fig_dk_vs_k0 convergence statistics (Δlog vs log k0; log k0 unchanged = original pre fits,
  noted as a limitation since absolute T is not refitted here).
- Not done here: absolute T (needs reliable per-test injected volumes; post summary volumes are in the shifted table).
