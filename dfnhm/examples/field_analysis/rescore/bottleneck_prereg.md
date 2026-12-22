# Bottleneck test (BN): pre-registration — 22 Dec 2026, APPROVED by Bernard 20:48 (H1 cut-offs 0.30 / 0.10; H2 within source, distance-adjusted, 0.3 log; paths through rock only)

## Why
In the v10-v12 models (descriptive, concept campaign), pairs whose path bottleneck opened by > 0.1 log had median dlogD 0.50-0.64,
against 0.08-0.21 for the others; those models placed fitted openings along paths between boreholes. Today's flow-path test found that
openings matching the measured local gains (G) give no cross-hole change. This test asks, on the current best networks, (H1) whether
the cross-hole speed-up of a pair follows the opening of its bottleneck, and (H2) whether the pairs that gained a response in the field
were bottleneck-limited before stimulation in the model.

## Variables (defined once)
- Pair: source interval -> observation interval.
- Pair bottleneck B: over all paths through fracture segments between the two interval nodes (borehole segments excluded, so a path
  cannot run along a borehole past a packer), the largest achievable value of the smallest log10 T on the path ("widest path";
  computed on the maximum spanning tree of log10 T, parallel segments between the same two nodes reduced to the most transmissive).
  B is the critical constriction between the two intervals. T = rho g b^3 / (12 mu) from the state's segment apertures.
- dB = B after - B before, for one state (log units; > 0 = the constriction opened).
- Speed-up s = log10(t50 before / t50 after) on the XS H2 pairs (46), from the rescoring per-pair outputs (noise-free, primary),
  i.e. the field t50 procedure applied to the model records. > 0 = faster.
- Pair distance d: straight distance between the two interval nodes.
- Field classes: FLD3, amendment 1, 3 sigma: gained (20 pairs: response after, none before), both (56: response before and after).
- States: A, B, E1 (46 um), E2, G, GE (as the rescoring, extended-opening and flow-path tests; nothing rebuilt differently).

## Networks
Primary: the five best (held-out whitened RMS <= 1.2: M-B 34, 36, 41; v15 35, 36). Secondary: all 18 (counts scaled to >= 80 %).

## H1 (mechanism in the models): pairs whose bottleneck opens more speed up more
Per network: Spearman rho between dB and s over all H2 pairs x 6 states (pairs with t50 defined before and after).
- SUPPORTED: median rho >= 0.30 and rho > 0 in >= 4 of 5 networks.
- NOT SUPPORTED: median rho < 0.10, or rho > 0 in <= 2 of 5.
- otherwise INCONCLUSIVE.
Reported beside it (descriptive): rho per state; median s for pairs with dB > 0.1 vs dB <= 0.1 (the v10-v12 contrast).

## H2 (link to the field): gained pairs were bottleneck-limited before stimulation
Per network, on the FLD3 gained and both pairs present in the model:
1. B_pre adjusted for distance: residual of B_pre on log10 d (least squares, per network), because B falls with distance and the
   gained pairs are not at the same distances as the both pairs.
2. Within each source having both classes: median residual (gained) - median residual (both); network value = median over sources
   (sources differ in how tight they are; comparing within source removes that).
- SUPPORTED: network value <= -0.3 (a factor 2 in T tighter) in >= 4 of 5 networks and median over networks <= -0.3.
- NOT SUPPORTED: network value > 0 in >= 3 of 5, or median over networks > -0.1.
- otherwise INCONCLUSIVE.
Reported beside it: the same without the distance adjustment; a within-source label permutation p per network (2000 draws).

## Descriptive only (no reading)
For the gained pairs: in which states their bottleneck opens (dB > 0.1), and the distance of their bottleneck segment to the nearest
located event and to the nearest S1 stimulation interval.

## Not blind, and limits
The v10-v12 contrast is known and motivates H1; the field classes are known. The results describe the model networks: H2 asks whether
the calibrated networks place constrictions where the field gained responses; it cannot show that those constrictions opened in the rock.
Field FLD3 classes include the 3 sigma detection threshold, so 'gained' can also mean 'response grew above detection'.

## Cost, outputs, procedure
Seconds per network (spanning trees only; the t50 values exist). New scripts bottleneck_sim.py, bottleneck_analyse.py; outputs
out/bottleneck/, frozen (chattr +i, SHA-256 manifest). Tags bottleneck-prereg-DATE after approval and before running;
bottleneck-results-DATE after.
