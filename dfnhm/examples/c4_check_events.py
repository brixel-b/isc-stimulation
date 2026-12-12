"""Descriptive robustness check (post hoc, 12 Dec 2026): S2c without the 4 large C4 events near FBS2 that Villiger (2020, ch. 4) treats as
artificial (cemented-borehole effect). Identified in the fs8_moment catalogue as the HS4 events with MA > -3.35 located at
x 52.6-52.9, y 99.9-100.0, z 16.8-16.9 (eno 17024, 17253, 17497, 18649; 13:45-13:51 UTC, MA -2.98..-3.19), the only large events in the C4
region. seis_share recomputed exactly as FLD3 (share of HS events within 2 m of the straight source-observer path), S2c primary and S4
(both only) re-tested with the S2c code (seed and permutations as S2c). -> out/c4_checks/s2c_no_fbs2_events.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import fs8_moment as F, s2b, s2c
FN = 'out/c4_checks/s2c_no_fbs2_events.json'; assert not os.path.exists(FN)
ART = [17024, 17253, 17497, 18649]; keep = ~np.isin(F.E.eno.values, ART); assert (~keep).sum() == 4
P = F.P0[keep]; T = s2c.prep()
T['seis_share'] = [float(np.mean(F.segdist(P, F.mid(s), F.mid(o)) <= 2.0)) for s, o in zip(T.source, T.obs)]
rng = np.random.default_rng(s2c.SEED); E5 = [0, 5, 10, 15, 20, 25, np.inf]
p0 = s2b.test(s2c.stratify(T, E5), s2c.NPERM, rng)
T4 = T.copy(); T4.loc[T4.class_3 == 'gained', 'grp'] = 'OTHER'; p4 = s2b.test(s2c.stratify(T4, E5), s2c.NPERM, rng)
out = dict(removed=ART, primary=dict(T=p0[0], p=p0[1]), S4_both_only=dict(T=p4[0], p=p4[1]), original=dict(primary_p=3.0e-5, S4_p=4.0e-5))
json.dump(out, open(FN, 'x'), indent=1); print(json.dumps(out))
