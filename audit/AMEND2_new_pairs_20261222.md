# Input amendment 2: new same-rate sources from the continuous logs (22 Dec 2026; APPROVED by Bernard 12:04, option 2 for INJ1-1)

## Why
With all four continuous logs parsed (prehs_inj, prehs_mon, posths_inj_1, posths_mon; every existing record traced), logged tests
without archived records can now be cut. Some give same-rate pre/post pairs for sources that are not yet in the primary set.

## Inclusion rule (fixed before any analysis)
1. Same rate as in XS: post/pre rate (rate_used: logged or set-point rate, as the existing primary set) within 0.98-1.02.
2. One pre/post test pair per source. Sources already in the primary set keep their current pair (no swapping).
3. Both records must show a source pressure rise (onset found by the cut rule); otherwise the source is excluded and listed.
4. Rate ratio 1.02-1.05: not primary; added to the rate-changed (secondary) list, rescaled as the existing rate-changed sources.

## Resulting candidates (from the inventories; no responses examined)
| Source | Pre test | Post test | Rates (mL/min) | Pre length | Status under the rule |
|---|---|---|---|---|---|
| INJ1-1 | SW_CRI_INJ11_1 (10 Jan, cut) | SW_CRI_INJ11_1 (inj1p1_a) | 100 / 100 | 18 min | new primary pair (INJ1-1 is now rate-changed 50/200) |
| PRP2-1 | SW_CRI_PRP21_1 (11 Jan, cut) | SW_CRI_PRP21_1 (prp2p1_a) | 400 / 400 | 2.3 h | new primary source |
| SBH4-1 | SW_CRI_SBH41_3 (11 Jan, cut) | SW_CRI_SBH41_5 (7 Mar, cut) | 100 / 100 | 32 min | new primary source |
| INJ1-2 | SW_CRI_INJ12_2 (inj1p2) | SW_CRI_INJ12_1 (8 Mar, cut) | 1.00 / 1.00 | — | excluded by rule 3 if no source rise (logged "Q not high enough") |
| INJ2-1 | SW_CRI_INJ21_1 (cut) | SW_CRI_INJ21_2 (inj2p1_b) | 4.8 / 5.0 | 18 min | secondary (ratio 1.04) |
| INJ2-2 | SW_CRI_INJ22_1 (cut) | SW_CRI_INJ22_1 (inj2p2_a) | 4.8 / 5.0 | 20 min | secondary (ratio 1.04) |
| PRP3-2 | SW_CRI_PRP32_2 (cut) | SW_CRI_PRP32_1 (8 Mar, cut) | 9.6 / 10 | 3.8 h | secondary (ratio 1.04) |
Note: the flow-meter rates of PRP2-2 (51.4 / 49.98, ratio 0.97) differ from the logged rates (50 / 50) used for the primary set;
the rule keeps the logged rates throughout, as the existing analyses do.

## INJ1-1 (Bernard 12:04, option 2)
Both 100 mL/min tests last about 18 min. FLD3, XS, XS-2 and S2b-S2d use the new 100/100 pair, and the rate-changed 50/200 pair leaves
those analyses (no double counting). CS keeps the long 50/200 pair (FS_CRI_INJ11_1 / FS_CRI_INJ11_1 post, amendment-1 record) as now,
because the short records cannot give the 1 log-cycle overlap CS needs; the without-INJ1-1 sensitivity stays reported. Methods must
state that INJ1-1 enters through two different test pairs, one per analysis.

## Records
All new records cut from the logs with the amendment-1 method (each *_inj and *_mon file from its own log; t = 0 at the source
pressure onset; end at the shut-in or the next logged test), into a separate raw tree; the existing records are unchanged.

## Reruns
FLD3, XS, XS-2 and S2b-S2d with the added sources (outputs *_a2). CS: pair list extended with the new primary sources PRP2-1 and SBH4-1 × observers
that respond in both campaigns (FLD3 class "both", 3 sigma, amendment-2 run), all other CS rules unchanged; outputs out/cs_a2. Amendment-1 results stay for
comparison; adoption as main results is Bernard's decision.

## Expected limits and disclosure
- Short pre records (18-32 min for INJ1-1 and SBH4-1) restrict the window t* = min(pre, post); many pairs may be not determinable.
- Not blind: the single-hole injectivity of the INJ pre tests was already seen (22 Dec); the cross-hole responses of the new pairs
  have not been examined.

## Revision 1 (Bernard 22 Dec 13:27, option 1), before rerunning
The first run (outputs out/fld3_a2, commit 2e874da) failed the FLD3 reproduction gate (18/23): with the 18-min 100/100 records, the five
INJ1-1 gate pairs that respond in both campaigns on the long records came out "gained" (3) or "neither" (2). Option 2 for INJ1-1 is
withdrawn: INJ1-1 keeps its long 50/200 pair (amendment-1 record) in every analysis, as a rate-changed (secondary) source in XS.
The amendment then adds: primary PRP2-1 (400/400), SBH4-1 (100/100), INJ1-2 (1.00/1.00, post source rise 1.4 kPa, included by rule 3);
secondary INJ2-1, INJ2-2, PRP3-2 (ratio 1.04). Everything else unchanged. Outputs *_a2r; the failed run stays frozen for the record.
CS pair list: the new primary sources × observers with FLD3 class "both" (3 sigma) in the a2r run.

## Revision 2 (Bernard 22 Dec 13:34), before rerunning
Revision 1 (outputs out/fld3_a2r, commit 5b63228) passed the gate, but the same-rate rule replaced INJ1-2's rate-changed pair
(1 -> 16.67 mL/min, long) by a 1/1 mL/min pair whose post test barely raised the source (1.4 kPa); its six gained responses became
"neither" or not determinable. Principle adopted: every source already in FLD3 keeps its current pair (amendment-1 inputs unchanged);
the amendment only adds sources new to FLD3. Primary: PRP2-1 (400/400), SBH4-1 (100/100). Secondary (rate-changed list): INJ2-1, INJ2-2,
PRP3-2 (ratio 1.04), alongside INJ1-1 and INJ1-2 as before. The post test SW_CRI_INJ12_1 is cut but not used. Outputs *_a2r2.
CS pair list: PRP2-1 and SBH4-1 × observers with FLD3 class "both" (3 sigma) in the a2r2 run.
CS pair table (rev 2): data/cri_paired_D_v12.csv + PRP2-1 -> INJ2-1, INJ2-2, INJ2-3 (the only "both" pairs of the new primary sources at 3 sigma;
SBH4-1 has none). File audit/inputs_amend2/cri_paired_D_v12_amend2r2.csv. Preview without bootstrap first, as for amendment 1.
