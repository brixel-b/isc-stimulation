# Injection rates [mL/min].
# Pre-stimulation: corrected 27 Nov 2026 from flow logs (preHS_injection_rates.mat), Bronkhorst files and the pre-HS summary
#   (FMA/FMB rates rescaled to full scale 1.67/16.67 mL/min). Post-stimulation: from the MATLAB processing scripts.
Q = {'inj1p1':50,'inj1p2':1.0,'inj1p3':17,'inj1p4':200,'inj1p5':1.67,'inj1p5_2':0.88,'inj2p3':1.67,'inj2p4':666.67,'inj2p5':50,
     'prp1p1':400,'prp1p2':50,'prp1p3':50,'prp2p2':10.0,'prp3p2':50,
     'inj1p1_d':200,'inj1p3_a':50,'inj1p4_a':333.34,'inj1p4_b':200,'inj1p5_h':33.34,'inj2p4_a':666.67,'inj2p4_b':666.67,
     'inj2p5_a':50,'inj2p5_b':16.67,'prp1p1_a':400,'prp1p2_a':50,'prp1p3_a':50,'prp1p3_b':50,'prp1p3_c':50,'prp2p2_a':50,
     # post-stimulation, added 27 Nov 2026 from the March 2017 Bronkhorst files (measured flow x meter full scale; matched by interval + duration)
     'inj1p1_a':100,'inj1p1_c':33.33,'inj1p2_b':16.67,'inj1p3_b':16.67,'inj1p5_e':16.65,'inj1p5_g':1.67,'inj1p5_j':6.65,
     'inj2p1_b':5.0,'inj2p1_c':33.3,'inj2p1_d':133.3,'inj2p2_a':5.0,'inj2p3_a':1.67,'prp2p1_a':400,
     # from the post-stimulation field log (16.03.2017 rev1): XW_CRI_INJ23_1 FMB 50%; XW_CRI_INJ15_2 FMC 2.5%; SBH41_6 FMC 7.5% (log: not analysable)
     'inj2p3_b':8.33,'inj1p5_i':16.65,'sbh4p1_f':50}
# still unknown: prp1p1_b (no CRI on PRP1.1 other than prp1p1_a in the field log).
# field log marks as not analysable (NA): inj1p5_h (XW_CRI_INJ15_1, 'might have jacked the fracture'), sbh4p1_f. inj2p5_b corrected 400 -> 16.67 (SW_CRI_INJ25_2, BK 131152).
OLD_Q = {'inj1p1':200,'inj1p3':50,'inj1p4':200,'inj2p4':666.67,'inj2p5':33.34,'prp1p2':50,'prp1p3':50,'prp2p2':50}
