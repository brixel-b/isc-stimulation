# CS implementation check: FAILED (21 Dec 2026), run stopped as the plan requires

Check (cs_prereg.md): 36 synthetic pairs (Theis and bounded, t_c 300 and 3000 s, record 30 000 s, noise = median field sigma 0.089 kPa),
known shifts dlog T in {-0.3, 0, +0.5} and dlog D in {-0.5, 0, +0.7}; pass if every recovered shift is within 0.05 log10 and every pair is
SAME SHAPE. Result: 32/36 (out/cs/check.csv). No field record was shifted.

All four failures are t_c = 3000 s made 3x slower (dlog D = -0.5) in a 30 000 s record: two estimates off by 0.045-0.06 log10 in T
(D within 0.045), two not determinable. Descriptive diagnosis: in these cases the post response rises above 5 sigma + q only after
5 700-14 000 s, so the usable overlap at the true shift is 0.29-0.59 log cycle. Every passing case has an overlap of about 1 log cycle or
more. The estimator is correct where the records overlap enough; the plan's determinability limit (0.5 log cycle) is too permissive.

Proposed amendment (needs Bernard's approval before any field record is shifted): determinable only if the overlap after shifting is
>= 1.0 log cycle (instead of 0.5) and >= 6 bins; the check then passes if every determinable synthetic case is within 0.05 log10 and SAME
SHAPE, and every case declared not determinable has a true overlap < 1.0 log cycle (no silent errors).
