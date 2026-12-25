# Seismicity follow-ups: (A) do the model bridges lie in the event cloud? (B) seismic vs aseismic gain (26 Dec 2026, descriptive)

Requested by Bernard (00:58, "go with your recommendations": candidates 1 and 2 of the list sent at 00:58). Written and committed before
any output. Descriptive, with readings stated in advance.

## A. Bridges vs events (model, 9 field-like networks)
- Bridges: segments whose aperture differs between pre' and K9o (out/scen_gk9_v25/v16u8/seg_<seed>.npz), borehole segments excluded.
  The bridges were placed geometrically (sealed sub-cells on the widest path to another interval, <= 5 m), not from seismicity.
- Events: model-domain projected events of all six stimulations (fw.Z.EV; events within +-3 m of the section), as scenario K2.
- d_ev = 2D distance from a segment midpoint to the nearest event. Null pool: sealed segments (pre' log T <= -14.5), not borehole, not
  bridge. Stratified null: 2000 draws of the same number of segments as the bridges, matched in 1 m bins of distance to the nearest
  stimulated interval (fw.Z.XY of the six injection intervals). Per network: p = fraction of null medians <= the bridges' median d_ev
  (small p = bridges closer to events than comparable sealed segments). Also reported: fraction of bridge segments with an event within
  1 m (EV_DIST of scenario K2) vs the null mean.
- Reading: BRIDGES INSIDE THE EVENT CLOUD if p < 0.05 in >= 7/9 networks; BRIDGES AWAY FROM EVENTS if p > 0.95 in >= 7/9; else NO
  DIFFERENCE. Networks with fewer than 5 bridge segments are excluded (count rule then on the included networks, >= 7/9 scaled: 78 %).

## B. Seismic vs aseismic gain (field, six stimulations)
- Per stimulation: injected volume V (isc_in/src/data/hs_injection.csv), events and magnitudes MA (seismic_catalogue_viewer.csv; all
  located events, no completeness cut, plus a sensitivity with the per-stimulation Mc of hs_seismic_vs_permeability.csv), summed
  moment M0 = sum 10^(1.5 MA + 9.1) N m (MA treated as moment magnitude; stated assumption), seismic efficiency
  eta = sum M0 / (G V) with G = 20 GPa (McGarr-type ratio; G is an assumption and only scales eta), and the ADOPTED interval gain
  (equal-compliance pulse refit, out/pr/intervals.csv, dlogT_refit, of the injected interval).
- Reading: Spearman rho (n = 6) between log eta and the gain. INVERSE (gain mostly aseismic) if rho <= -0.6; POSITIVE if rho >= 0.6;
  else NO CLEAR RELATION. Descriptive S1 vs S3 contrast reported (median eta and gain per family).

Script: seis2_v1.py -> out/seis2_v1/ (A per network and B table, summary.json); figure fig_seis2_v1.
