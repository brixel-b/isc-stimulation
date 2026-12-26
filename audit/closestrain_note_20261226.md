# Note on closestrain_v1 (26 Dec 2026, written after seeing the output)
The pre-registration names three closing intervals (INJ2-5, PRP1-1, INJ2-2) but codes them as Delta log T <= -0.3. INJ2-2 is -0.296
(shown as -0.30), so the code left it out and the printed verdict ("CONSISTENT WITH COMPRESSIVE CLOSURE", at 5 and 10 m) rests on
INJ2-5 alone at 5 m (PRP1-1 has no sensor within 5 m) and on INJ2-5 plus one PRP1-1 sensor at 10 m. With the three named intervals,
as the text intends: INJ2-2 has positive cumulative residual strain (+6.8 at 5 m, +2.2 at 10 m), so the reading is INCONCLUSIVE at both
radii. The intended reading (three named intervals) is the one to report. Further: the single PRP1-1 sensor within 10 m reads -149
microstrain (one sensor; possible artefact, not screened beyond the deform_v1 rules); PRP2-2, the interval with the largest gain
(+2.6 log), has strongly compressive residual strain nearby (-54 at 5 m), which runs against a simple "compression = closure" link.
