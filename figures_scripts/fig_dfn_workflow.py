"""Detailed DFN workflow, Phase 2 (baseline network inversion) and Phase 3 (kinematic reconstruction of the stimulation sequence).
Every step lists: what is done (plain), choices (C), assumptions (A), decision rules / gates (D), known issues (!), with status.
Values from p2_baseline.py, p2m_metrics.py, sitesec_v13 / concept_model, v13 calibration, and the running log (13 Dec 2026)."""
import os, textwrap, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
OUT = "/home/claude/audited/figures_out/dfn_workflow_1"; assert not os.path.exists(OUT + ".png")
INK, INK2 = "#222222", "#6b6b6b"
TAG = {"C": ("#2a6fdb", "choice"), "A": ("#c26a00", "assumption"), "D": ("#8e44ad", "decision rule / gate"), "!": ("#c0392b", "known issue / open")}
ST = {"done": ("#16a085", "done"), "run": ("#2a6fdb", "running"), "next": ("#8a8a8a", "next"), "draft": ("#c26a00", "draft, to pre-register")}
P2 = [
 ("Inputs", "done", ["Geological model: S1/S3 fault surfaces, boreholes, tunnel (GTS).",
   "Pre-stimulation cross-hole tests: per pair log T, log S (derivative-based Theis fits), log Δp; single-hole interval T."]),
 ("2.1  Model frame", "done", ["C: 2D section = best-fit plane through the INJ/PRP boreholes; 80 m domain.",
   "A: flow is in-plane; out-of-plane connections are not represented.",
   "A: intervals are nodes of the section (projected midpoints)."]),
 ("2.2  Fracture network (stochastic geometry)", "done", ["C: S1/S3 cores deterministic, from the fault traces in the plane.",
   "C: damage zones: density decays as e^(−d/1.5 m); lengths power law α 2.5, 0.5–8 m; set mixture.",
   "C: background: Poisson segments, p21 0.8 m⁻¹, α 2.3, 1–40 m; sets 60° / 140° ± 15° + 20 % uniform; 30 % sealed.",
   "A: straight segments; no termination (T-junction) rules.",
   "!: 60° set ~absent in the borehole logs (2 % vs 45 %); sealed fraction untraced (logs: 17 % filled).",
   "!: geometric p/p_c ≈ 1 for every seed: set by the generator density, not by data."]),
 ("2.3  Hydraulic properties", "done", ["C: transmissivity by the M14 rule: field trend with distance from the fault + correlated scatter on 0.5 m arc-length bins.",
   "C: storage from Barton–Bandis normal compliance at in-situ normal stress + water compressibility; cubic law T(b).",
   "A: linear, uncoupled transient flow: apertures fixed during a test (low test pressures, 0.03–0.2 MPa)."]),
 ("2.4  Numerics (verified)", "done", ["C: node-centred finite volumes, Δx 0.25 m; TR-BDF2, 12 steps per decade.",
   "D: mesh and time convergence passed (NUM1b, NUM1d); mass-balance QC 10⁻⁵.",
   "C: boundary B0: tunnel drained (buffer 1.5 m); other edges as in v13."]),
 ("2.5  Global calibration → model frozen (v13)", "done", ["C: source shift +3.5, H 5 m, point source (score 0.60; runner-up 0.61).",
   "D: no further tuning (Bernard, 12 Dec): remaining misfit goes into the error model.",
   "!: model flattens 4–6× early vs field (BC1, post hoc): a known structural limit."]),
 ("2.6  Network selection", "done", ["C: candidate seeds 27–50 in order.",
   "D: admissible if ≤ 2 fitted pairs give no model response at the prior centre; first 10 kept: 27, 31–36, 39–41.",
   "Rejected 5 of 15 (28–30, 37, 38); selection does not shift geometric p/p_c (1.02 vs 1.03)."]),
 ("2.7  Inversion of the baseline", "run", ["C: parameters: log multipliers on elements S1.0–S1.3, S3.1, S3.2, damage zones S1/S3, interval T and S, tunnel; prior N(0, 1).",
   "C: misfit on curve features (log T, log S, log Δp per pair), not full curves (twin TW1 favoured curves; set aside).",
   "A: error = data σ + model-error floor 0.35 log (size of the structured residuals).",
   "C: trust-region fit, ≤ 30 evaluations; starts 8 / 8 / 2 per network; 9 PRP-observed pairs held out."]),
 ("2.8  Uncertainty and validity", "run", ["C: RML on networks 27, 31, 32, 33 (10 samples each): data and prior perturbed, refit (central-difference Jacobian).",
   "C: twin on network 47: synthetic data from a known truth + noise, 10 RML samples.",
   "D: element RESOLVED if SD ≤ 0.3 log; twin VALID if 80 % intervals cover ≥ 70 % of the 19 true values.",
   "D: no re-tuning after the readout: a failed twin or validation is reported."]),
 ("2.9  Connectivity of the baseline (P2M)", "next", ["Metrics M1–M5: threshold (p/p_c, T*), flow backbone, seismic share vs 48 rotated clouds, local bottleneck per HS interval, invasion-percolation constrictions.",
   "D: readings R1–R6 fixed before any output (e.g. R1 NEAR THRESHOLD if median p/p_c in [1, 1.5] and pair-d spread < 1 log).",
   "!: R1 geometric half reflects the generator; report rejection rate 5 / 15."]),
 ("Outputs → Phase 3", "next", ["Ensemble of fitted baseline networks (best fits + RML bands); resolved elements; held-out prediction skill; constriction map."]),
]
P3 = [
 ("Inputs", "draft", ["Phase-2 baseline ensemble; measured local gains (Bernard's tests: Δb per stimulated interval); seismicity (activated area per stimulation); FBG strain (C4)."]),
 ("3.1  Local-change hypothesis (H-Δb)", "draft", ["C: one uniform hydraulic aperture increase Δb ≈ 46 µm at every stimulation, fixed from the field fit before running (RMS 0.16 log, R² 0.93).",
   "C: per-interval replay (6 increments) kept as a comparison only.",
   "A: shear dilation sets the gain; T follows from the cubic law.",
   "!: HS4 differs: our tests ~+60 µm, Krietsch Δlog T = 0."]),
 ("3.2  Spatial extent of the change", "draft", ["C: A (local, main): gain applied near the stimulated interval, fading over a few metres.",
   "C: B (patch, bracket): gain over the seismically activated fault patch (S3 211–285 m², S1 68–137 m²).",
   "D: claims made only if they hold under both A and B."]),
 ("3.3  Kinematic sequence", "draft", ["C: chronological: HS2 → HS4 → HS5 → HS3 → HS8 → HS1; changes cumulative.",
   "A: kinematic: changes prescribed, not computed from hydro-mechanical coupling (no jacking, no pressure-dependent aperture).",
   "A: no fracture growth except the C4 bound."]),
 ("3.4  C4 (new structure, HS4 step)", "draft", ["C: added once, on the main variant only, at its upper bound: hydraulic aperture 0.1 mm (closed case = main result).",
   "A: FBG residual opening (> 0.1 mm) is mechanical, so 0.1 mm is an upper bound; Villiger: no immediate hydraulic connection."]),
 ("3.5  Metrics after each step", "draft", ["Same P2M function as the baseline (M1–M5), with the cumulative event clouds for M3.",
   "Tracks: T*, backbone, d_int of each HS interval, next constriction, new connections."]),
 ("3.6  Attribution", "draft", ["C: step increment + leave-one-out (full sequence minus one stimulation).",
   "D: a stimulation is 'most important' only if first in ≥ 80 % of networks × RML samples; otherwise 'not resolved'."]),
 ("3.7  Test against the post-stimulation field data", "draft", ["Compare end state with: new couplings (S2d), pair diffusivity change (×2.7 median), interval T after stimulation.",
   "D: reported as consistent or not; no adjustment after seeing results."]),
 ("Rules for the whole phase", "draft", ["D: variants fixed and tagged before running (A main, B bracket, C4 once); all variants reported.",
   "D: no parameter tuned against post-stimulation data."]),
 ("Outputs", "draft", ["Connectivity build-up per stimulation; attribution (or 'not resolved'); consistency with the field data; inputs to Discussion D1–D3."]),
]
SIDE = [("Sensitivity checks (outside the main line)", ["Orientation from the borehole logs: stage A geometry (~1–2 h), stage B refit only if metrics move.",
        "λ = 1–2 m scatter correlation; termination (T-junction) rules (not planned); BG_BUFFER edge effect (to check)."])]

W, H = 11.0, 15.2; fig = plt.figure(figsize=(W, H)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
FS, LH, WRAP = 6.4, 0.118, 96
def draw_col(x0, wd, steps, ytop, head):
    ax.text(x0, ytop + 0.12, head, fontsize=10.5, fontweight="bold", color=INK, va="bottom")
    y = ytop - 0.05; prev = None
    for title, st, lines in steps:
        rows = []
        for l in lines:
            k = l[:2] if l[:2] in ("C:", "A:", "D:", "!:") else None; body = l[3:] if k else l
            wr = textwrap.wrap(body, WRAP); rows += [(k[0] if k else None, i == 0, t) for i, t in enumerate(wr)]
        h = 0.30 + LH * len(rows) + 0.06
        if prev is not None: ax.annotate("", xy=(x0 + wd / 2, y), xytext=(x0 + wd / 2, prev), arrowprops=dict(arrowstyle="-|>", color="#9a9a9a", lw=0.9))
        top = y; ax.add_patch(FancyBboxPatch((x0, y - h), wd, h, boxstyle="round,pad=0,rounding_size=0.06", fc="white", ec="#8a8a8a", lw=0.7))
        ax.text(x0 + 0.1, y - 0.17, title, fontsize=7.6, fontweight="bold", color=INK, va="center")
        sc, sl = ST[st]; ax.text(x0 + wd - 0.1, y - 0.17, sl, fontsize=6.0, color="white", va="center", ha="right",
                                  bbox=dict(boxstyle="round,pad=0.18", fc=sc, ec="none"))
        yy = y - 0.36
        for k, first, t in rows:
            if k and first: ax.text(x0 + 0.12, yy, {"C": "C", "A": "A", "D": "D", "!": "!"}[k], fontsize=5.8, fontweight="bold", color="white", va="center", ha="center",
                                   bbox=dict(boxstyle="round,pad=0.12", fc=TAG[k][0], ec="none"))
            ax.text(x0 + 0.27, yy, t, fontsize=FS, color=TAG[k][0] if k in ("!",) else INK, va="center"); yy -= LH
        prev = y - h; y = y - h - 0.2
    return y
ytop = H - 0.75
ax.text(0.3, H - 0.25, "DFN workflow: Phase 2 (baseline network inversion) and Phase 3 (kinematic reconstruction of the stimulation sequence)", fontsize=11, fontweight="bold", color=INK, va="center")
lx = 0.3
for k, (c, lab) in TAG.items():
    ax.text(lx, H - 0.52, k, fontsize=6.0, fontweight="bold", color="white", va="center", ha="center", bbox=dict(boxstyle="round,pad=0.12", fc=c, ec="none")); ax.text(lx + 0.13, H - 0.52, lab, fontsize=6.6, color=INK2, va="center"); lx += 0.35 + 0.065 * len(lab)
lx += 0.3
for k, (c, lab) in ST.items():
    ax.text(lx, H - 0.52, lab, fontsize=6.0, color="white", va="center", bbox=dict(boxstyle="round,pad=0.18", fc=c, ec="none")); lx += 0.3 + 0.07 * len(lab)
wd = 5.25; y2 = draw_col(0.3, wd, P2, ytop - 0.15, "Phase 2 · Baseline network inversion (Invert)")
y3 = draw_col(0.3 + wd + 0.2, wd, P3, ytop - 0.15, "Phase 3 · Kinematic reconstruction of the stimulation sequence (Reconstruct)")
x0 = 0.3 + wd + 0.2; title, lines = SIDE[0]; rows = [t for l in lines for t in textwrap.wrap(l, WRAP)]; h = 0.3 + LH * len(rows) + 0.06
ax.add_patch(FancyBboxPatch((x0, y3 - 0.1 - h), wd, h, boxstyle="round,pad=0,rounding_size=0.06", fc="#f6f6f6", ec="#b0b0b0", lw=0.7, ls=(0, (3, 2))))
ax.text(x0 + 0.1, y3 - 0.1 - 0.17, title, fontsize=7.6, fontweight="bold", color=INK, va="center")
for i, t in enumerate(rows): ax.text(x0 + 0.27, y3 - 0.1 - 0.36 - i * LH, t, fontsize=FS, color=INK, va="center")
ax.annotate("", xy=(x0 + 0.02, ytop - 0.6), xytext=(0.3 + wd - 0.02, ytop - 0.6 - 0.0), arrowprops=dict(arrowstyle="-|>", color="#9a9a9a", lw=0.9, connectionstyle="arc3,rad=0"))
ax.text(0.3 + wd + 0.1, ytop - 0.52, "", fontsize=6)
lowest = min(y2, y3 - 0.1 - h); fig.set_size_inches(W, H); ax.set_ylim(lowest - 0.1, H)
fig.set_size_inches(W, H - lowest + 0.1)
fig.savefig(OUT + ".png", dpi=220); fig.savefig(OUT + ".pdf"); print("lowest", lowest)
