# Volume test of the added aperture (26 Dec 2026; Bernard 22:50 "can we do this?"). Written before any per-HS area or volume
# ratio was computed (injected/vented totals were looked at first, to check the data exist).
Idea (Willis-Richards et al. 1996 void-space argument, adapted to a planar shear zone): fluid retained after a stimulation fills the
void it created. If n fractures on the stimulated patch of area A each open permanently by db, retained volume V_ret >= n*db*A.
Data: V_inj = integral of positive cleaned_flow_lpm, V_vent = integral of negative cleaned_flow_lpm (protocol files /tmp/hs_x, HS1-HS5,
HS8), V_ret = V_inj - |V_vent|. Area A from located events of that stimulation (isc_in/src/data/seismic_catalogue_viewer.csv): best-fit
plane by PCA; A = pi*(2 s1)*(2 s2) (2-sigma ellipse of the in-plane coordinates); convex-hull area in the plane as sensitivity.
n = logged fractures in the injection interval (hs_injection.csv), and n = 1 as sensitivity.
Statistic: db_vol = V_ret/(n*A), compared with the pulse-test db of the same interval (additive_model_v1.json, refit and original).
Direction of bias: V_ret includes leak-off and unrecovered elastic storage, and the seismic cloud may under-sample the slipped area,
so db_vol is an UPPER BOUND on the permanent added aperture.
Reading: CONSISTENT if pulse db <= db_vol (2-sigma ellipse, logged n) for every HS with >= 30 located events; INCONSISTENT if pulse db
exceeds db_vol by more than a factor 2 for >= 2 of them; else MIXED. Also reported (descriptive): RFR_obs = V_cloud/V_ret with V_cloud
the 2-sigma ellipsoid volume, for comparison with Willis-Richards et al.'s fitted 2,000-10,500:1. DESCRIPTIVE consistency check.
Script: voltest_v1.py -> out/voltest_v1.json
