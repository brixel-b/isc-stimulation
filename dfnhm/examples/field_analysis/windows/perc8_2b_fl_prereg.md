# PERC8 and PERC2b on the 9 field-like networks (25 Dec 2026)

Requested by Bernard (20:24 "PERC8?", 20:28 "yes", 20:29 plots). Re-application of the pre-registered PERC8 (perc8_forward_v12.py,
9 Dec) and PERC2b (perc2b_intrinsic.py, 9 Dec) to the G1 field-like networks 27, 59, 87, 194, 199, 202, 218, 231, 247.
Definitions and rules unchanged except "Adaptations". Written and committed before any output. n = 9 networks: ">= 80 %" = 8/9;
bootstraps resample the 9 networks.

## PERC8 (radial critical path / invasion percolation and pressure signatures)
States: pre' and GK9o (post). 1) Invasion percolation to 25 m from every interval of the main cluster (INJ = inj*, OBS = prp*) and
30 random nodes on fault-core segments (rng 8000 + seed, length-weighted); binding segment, r_b, T*; categories as PERC4/8.
Rule RC: f_reloc(INJ) - f_reloc(OBS) with network-bootstrap CI: > 0 & CI > 0 INJECTION > CONTROL; < 0 & CI < 0 CONTROL > INJECTION; else
NO DIFFERENCE FROM CONTROL. 2) Signature: constant-rate injection at each injection interval, same rate pre/post, t = 1..1e4 s (decade
grid 12), pressures at the source and all other intervals; t_sep (first time |Delta log derivative| > 0.1 for 3 consecutive points,
censored 2e4 s) and r_b* exactly as PERC7. S1 single-hole, S2 cross-hole: rho(log t_sep, log r_b*) >= 0.5 SIGNATURE, 0.3-0.5 WEAK,
< 0.3 NONE. 3) tau_c = minimum diffusive time of flight sum L/sqrt(T/s) (pre state) from the source to the nearer of the pre/post binding
segments; S1tau/S2tau same thresholds; Delta rho = rho_tau - rho_rb (bootstrap): CI > 0 TIME OF FLIGHT BETTER; CI < 0 DISTANCE BETTER;
else COMPARABLE.
Adaptations: (a) storage per segment = the pre-stimulation storage of the calibrated G1 model in BOTH states (the saved GK9o state holds
apertures only; storage coupled to opening is not stored) -> the signature isolates the aperture change; (b) closed edge (G1) instead of
the drained tunnel; (c) random control nodes: fault-core segments inside the bounding box of all intervals, +5 m (the 80 m model used
[25, 55]^2 m around the site); (d) segment log T = log10(rho g b^3 / 12 mu) with borehole segments at max + 5 (PERC8 used b^3/12mu, a
constant shift, ranks unchanged).

## PERC2b (intrinsic percolation state and backbones)
Populations: core = segments of explicit fault traces (net.fr.is_fault), stochastic = all other non-borehole segments; borehole
segments excluded. G (geometry, identical in all states): random thinning of stochastic fractures (cores removed), keep probability
f = 0.20..1.00 step 0.05, 40 draws; spanning per direction LR, TB, either, both; f_c at S = 0.5; p/p_c,emp = 1/f_c. Rule (W = full box,
'either' and 'both'): median p_emp > 1.25 ABOVE; 0.80-1.25 NEAR; < 0.80 or 'does not span' in >= 50 % BELOW. Conductive (full box, states
pre', G, K9o, GK9o; rules on pre' -> GK9o): invasion log T*_LR, T*_TB; Delta > +0.05 in >= 8/9 RAISED; < -0.05 in >= 8/9 LOWERED; else
UNCHANGED; T* at or below the floor (-10.45) pre in >= 50 % -> SEALED-CONTROLLED. Channelling d_Q/P21 (fracture-based Maillot form,
perc2b dQ unchanged) per direction: relative change < -10 % in >= 8/9 MORE CHANNELLED; > +10 % LESS CHANNELLED; else UNCHANGED.
Adaptations: (a) box 160 m (G1 domain); finite-size windows W = 40 m (4 disjoint windows tiling the central 80 m square [40, 120]^2),
80 m (4 windows with origins (20,20), (60,20), (20,60), (60,60)), 160 m (full box, faces = model side nodes); (b) windows are cut from
the segment graph (segments with both ends inside; the inside end of a segment crossing a window edge is a face node of that edge),
instead of re-clipping fractures and rebuilding the network; (c) A = L^2 with L = 160 m in d_Q.

Scripts: perc8_fl_v1.py -> out/perc8_fl_v1/; perc2b_fl_v1.py -> out/perc2b_fl_v1/; summaries and figure after the runs.
