const fs = require('fs');
const { Document, Packer, Paragraph, TextRun, ImageRun, HeadingLevel, AlignmentType, PageBreak, Table, TableRow, TableCell,
        WidthType, ShadingType, BorderStyle, LevelFormat, Footer, PageNumber } = require('docx');
const F = '/home/claude/audited/figures_out/', B = '/home/claude/audited/dfnhm/benchmarks/';
const SIZES = JSON.parse(fs.readFileSync('/home/claude/argdoc/sizes.json'));
const FONT = 'Arial';
function img(path, widthPx) {
  const [w, h] = SIZES[path];
  return new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 80, after: 40 },
    children: [new ImageRun({ type: 'png', data: fs.readFileSync(path), transformation: { width: widthPx, height: Math.round(widthPx * h / w) } })] });
}
const cap = (t) => new Paragraph({ spacing: { after: 120 }, children: [new TextRun({ text: t, italics: true, size: 17, color: '555555' })] });
const p = (runs, opts = {}) => new Paragraph({ spacing: { after: 100, line: 264 }, alignment: AlignmentType.JUSTIFIED, ...opts,
  children: (Array.isArray(runs) ? runs : [runs]).map(r => typeof r === 'string' ? new TextRun(r) : new TextRun(r)) });
const claim = (t) => new Paragraph({ spacing: { after: 120 }, border: { left: { style: BorderStyle.SINGLE, size: 18, color: '257DE0', space: 8 } },
  indent: { left: 200 }, children: [new TextRun({ text: t, bold: true, size: 22 })] });
const h1 = (t, first = false) => new Paragraph({ heading: HeadingLevel.HEADING_1, pageBreakBefore: !first, children: [new TextRun(t)] });
const tag = (t, color) => new Paragraph({ spacing: { after: 60 }, children: [new TextRun({ text: t, size: 17, color, bold: true })] });
const A = (t) => tag(t, '2E7D32'), Bn = (t) => tag(t, 'B26A00'), C = (t) => tag(t, '8E3B46');

function table(rows, widths) {
  const total = widths.reduce((a, b) => a + b, 0);
  const border = { style: BorderStyle.SINGLE, size: 4, color: 'BBBBBB' }; const borders = { top: border, bottom: border, left: border, right: border };
  return new Table({ width: { size: total, type: WidthType.DXA }, columnWidths: widths,
    rows: rows.map((r, i) => new TableRow({ children: r.map((c, j) => new TableCell({ borders, width: { size: widths[j], type: WidthType.DXA },
      shading: i === 0 ? { fill: 'EFEFEF', type: ShadingType.CLEAR } : undefined, margins: { top: 40, bottom: 40, left: 80, right: 80 },
      children: [new Paragraph({ children: [new TextRun({ text: c, size: 16, bold: i === 0 })] })] })) })) });
}

const children = [
  new Paragraph({ heading: HeadingLevel.TITLE, children: [new TextRun('Stimulation-induced changes in fracture-network flow at the Grimsel ISC')] }),
  new Paragraph({ spacing: { after: 200 }, children: [new TextRun({ text: 'Arguments supported by field observations and the v9 2D DFN model, one per page. Working document, 4 December 2026.', size: 22, color: '555555' })] }),
  new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun('How to read this document')] }),
  p('Each page states one argument, shows the figure(s) that support it and discusses what the field data and the simulations each contribute. Arguments 1–5 are the solid core: tested on held-out realisations and against a control. Arguments 6–8 are useful negatives: they show what local opening alone does not explain. Arguments 9–10 are known limitations of the model that frame open questions.'),
  new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun('Data and model')] }),
  p([{ text: 'Field. ', bold: true }, 'Cross-hole constant-rate tests before and after the hydraulic stimulations (HS1–HS8), fitted with the Theis method (protocol v1.3, quality grades A–C). 23 of 36 source–monitoring interval pairs are usable (grade A or B before and after). Pulse tests give the interval transmissivity before and after each stimulation; the seismic catalogue gives the induced events of each stimulation.']),
  p([{ text: 'Model (v9). ', bold: true }, 'A 2D stochastic discrete fracture network of an 80 × 80 m section (fault cores, damage zones, background fractures), kinematic: no hydro-mechanical coupling. Each stimulation raises the transmissivity of the fractures of its fault zone to the measured pulse-test gain within 1.5 m of the injection interval, decaying with distance as exp(−(d − 1.5)/λ), λ = 5 m. The same synthetic cross-hole tests and the same fitting protocol are applied to the model. λ and the transmissivity structure were calibrated on realisations 3–26; every result shown here is from the held-out realisations 27–50. The model is conditioned to trends and patterns, not to individual values.']),
  new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun('Terms')] }),
  p([{ text: 'Interval pair: ', bold: true }, 'a source interval and a monitoring interval of one cross-hole test. ', { text: 'Realisation: ', bold: true }, 'one stochastic network. ', { text: 'Targeted zones: ', bold: true }, 'the model run in which each stimulation opens fractures in the fault zone that was actually stimulated. ', { text: 'Control (other fault zone): ', bold: true }, 'the same openings placed on a randomly chosen other fault zone near the injection interval. ', { text: 'D, T, S_app: ', bold: true }, 'hydraulic diffusivity, transmissivity and apparent storage of an interval pair from the Theis fit; t_c = r²/4D is the characteristic time.']),

  // 1
  h1('1. Local opening explains the network-scale rise in D and its inverse dependence on D₀'),
  A('SOLID · held-out realisations, against a control'),
  claim('Raising transmissivity near the stimulated intervals is enough to reproduce how much interval-pair diffusivity increases, and why poorly connected pairs gain most.'),
  img(F + 'v9_dD_vs_D0_style.png', 600), cap('log(D/D₀) after HS1 vs pre-stimulation D₀: (a) field, 23 usable pairs; (b) v9 targeted zones, 127 realisation × pair values; (c) control. Bins: mean ± s.e.; fit with bootstrap 95 % band (resampling realisations for the model).'),
  img(F + 'tc_three_models.png', 560), cap('The same relation with characteristic times from Theis, Cooper–Jacob and Barker (GRF) fits.'),
  p('In the field, D rises after stimulation (median log D/D₀ = +0.40) and the gain is largest for the pairs that were least connected before: log(D/D₀) ∝ −0.39 log D₀ (Spearman −0.58). The model, run on realisations not used for calibration, reproduces both the size and the slope with the targeted zones (median +0.35, slope −0.40), but only half the slope with the control (−0.18). The relation does not depend on how the characteristic time is defined: Theis, Cooper–Jacob and GRF give slopes of −0.39, −0.44 and −0.64 in the field and −0.44, −0.34 and −0.53 in the model. A proposed physical reading is a series-resistance effect: in a poorly connected pair the travel time is dominated by low-transmissivity fractures near the intervals, so raising transmissivity there shortens t_c most. No network-wide change and no seismicity-guided opening are needed to explain this trend.'),

  // 2
  h1('2. It matters which fault zones are stimulated'),
  A('SOLID · pre-registered held-out tests'),
  claim('The model gets the right network response only when the openings are placed on the fault zones that were actually stimulated.'),
  img(F + 'v9_null.png', 600), cap('(a) Mean Δlog D per realisation, targeted zones vs control (21 of 24 above 1:1). (b) Mean Δlog D of earlier versions and sensitivity runs against the field (grey band: field ± 95 % CI). (c) Build-up through the stimulation sequence.'),
  p('Every held-out realisation was run twice, once with the openings on the targeted zones and once on another fault zone near the same interval (control). The targeted runs match the field mean change in transmissivity (Δlog T 0.28, pass) and in apparent storage (Δlog S −0.17, pass). In 21 of 24 realisations the targeted zones give a larger rise in D than the control (88 %, p = 0.0003); the pre-registered threshold was 90 %, so this test formally fails, narrowly. The control still produces a rise in D, because any opening near an injection interval helps, but it gives only half the D₀ dependence (slope −0.18 against −0.40) and almost no change in flow channelling (argument 4). Panel c shows that in the model most of the gain comes with the later stimulations (HS5, HS8, HS1), which opened the fault zones crossed by most interval pairs. The field contribution is the stimulation sequence and the interval gains; the model contribution is the counterfactual that the field cannot provide.'),

  // 3
  h1('3. The stimulation reaches about 5 m (half strength) and fades by about 13 m'),
  A('SOLID · fitted on hydraulics, checked independently on seismicity'),
  claim('The decay length fitted to the cross-hole data and the spread of the induced seismicity give the same reach.'),
  img(F + 'args_reach.png', 470), cap('Cumulative distance of each stimulation’s catalogue events to its injection interval (3D), with the v9 opening profile w(d) and its reach R50 = 5 m and R10 = 13 m.'),
  img(F + 'v9_lambda_backbone.png', 520), cap('(a) Calibration of the decay length λ on realisations 3–26: λ = 5 m matches the field mean Δlog D (6 m in the sensitivity runs). (b) Δlog D per held-out realisation vs the share of added aperture that falls on the flowing backbone.'),
  p('The decay length λ was chosen only from the cross-hole diffusivity changes (panel a). It implies that half of the interval gain is left 5 m away and a tenth 13 m away. The induced events, which were not used in the calibration, lie mostly within that range: median distances per stimulation are 1.5–8.5 m and 95th percentiles 3.9–12.7 m. HS4 is compact (most events within 2.5 m), while HS1 and HS8 spread furthest. The agreement in scale supports a stimulated volume of a few metres to about ten metres around each interval. Two cautions: model distances are measured along the fault trace in the 2D section while event distances are 3D, and seismicity marks slip, not necessarily a change in transmissivity.'),

  // 4
  h1('4. Flow is redistributed rather than new paths created'),
  A('SOLID · steady-flow analysis, robust to sensitivities and network families'),
  claim('Stimulation raises section permeability by concentrating flow in fewer, better paths, not by adding new flowing fractures.'),
  img(F + 'q2b_backbone.png', 560), cap('(a) Change in section permeability; (b) change in channelling d_Q/P21 (Maillot et al. 2016); (c) change in backbone length. B1: head drop between opposite faces; B2: injection at each cross-hole source.'),
  img(F + 'q5_robustness.png', 600), cap('(a) Sensitivity runs and the mechanism test (no core–near-core contrast); (b, c) network families; (d) verification of d_Q against analytical cases.'),
  p('Section permeability rises by +0.18 log with the targeted zones and +0.075 with the control. The flowing backbone keeps the same length (within ±3 %), while channelling increases with the targeted zones (d_Q/P21 +7.9 %) and not with the control (−0.4 %). The effect holds in every sensitivity run and every network family (sparse, dense, short and long faults). Setting the near-core transmissivity equal to the core removes most of the effect, so the mechanism is the contrast between cores and their stimulated surroundings: opened near-core fractures join the cores into fewer, more transmissive paths. In the field, the strongest improvements lie on paths through the dense event clouds of HS4, HS5 and HS8 (seismicity figure, panel a), consistent with better use of existing paths. The field also gained responding pairs (0.16 to 0.27 of all source–monitoring combinations in an earlier analysis), so new connections at detection level cannot be excluded there; the model statement concerns the flowing backbone, not detection.'),

  // 5
  h1('5. The numerical results are robust'),
  A('SOLID · benchmarks and checks'),
  claim('The conclusions do not depend on numerical choices in the flow solver.'),
  img(B + 'benchmark_results.png', 430), cap('Flow (F1–F5) and geomechanics (M1–M4) benchmarks of the solver against analytical and semi-analytical solutions.'),
  table([
    ['Check', 'Result'],
    ['Flow benchmarks F1–F5', 'errors 0.02–1.5 %'],
    ['Geomechanics benchmarks M1–M4', 'errors 0–1.7 % (not used by v9)'],
    ['Channelling indicator d_Q', 'exact on analytical cases; invariance error 7e-5'],
    ['Minimum segment length 1 cm → 1 mm', 'T1–T4, ρ, Q2b identical; largest change 0.004 log'],
    ['Transient mass balance (42 cases)', 'median 1.7e-8; ≤ 3e-7 with an open boundary'],
    ['Three t_c definitions', 'same trend and slope (argument 1)'],
    ['Network families, sensitivity runs', 'same section-scale results (argument 4)'],
  ], [4400, 5240]),
  p('The flow solver reproduces the analytical solutions it relies on to within 1.5 %. An external audit questioned the 1 cm minimum segment length; a pre-registered rerun of all held-out realisations with 1 mm left every reported number unchanged. The mass balance closes to about 10⁻⁸ except in closed clusters at very high pressure, where round-off grows (10⁻⁴), far below anything visible in the curves.', { spacing: { before: 120, after: 100, line: 264 } }),

  // 6
  h1('6. Opening reproduces the average storage decrease, but not where it happens'),
  Bn('USEFUL NEGATIVE · what opening alone does not explain'),
  claim('The model matches the mean decrease in apparent storage, but concentrates it in a few pairs and does not tie it to the seismicity along the paths.'),
  img(F + 'args_distributions.png', 600), cap('Change per interval pair after HS1: field (23), v9 targeted zones (127), control (133). Thick line: mean; dotted: median.'),
  img(F + 'pattern_field_v9_maps.png', 520), cap('Δlog S_app of each interval pair in the view plane: (a) field with stimulation events; (b) v9 targeted zones (median over realisations); (c) control.'),
  p('Means agree well: Δlog T +0.24 in the field and +0.29 in the model, Δlog D +0.43 and +0.46, Δlog S_app −0.19 and −0.17. The distributions do not: in the field most pairs lose storage (median −0.23), whereas in the model most pairs barely change (median −0.06) and a few lose a lot. In the field the largest decreases sit on paths through the dense event clouds of HS4, HS5 and HS8 (seismicity figure, panel b: slope −0.28, p = 0.006 on all 36 pairs; −0.22, p = 0.14 on the 23 usable pairs). The model reproduces neither the pattern nor that link. A process that spreads the storage change along the seismically active paths, such as shear-induced changes or matrix storage, would be needed; the kinematic opening rule only acts close to the intervals.'),

  // 7
  h1('7. Pairs that lost connection are not explained by flow rerouting'),
  Bn('USEFUL NEGATIVE · pre-registered definition'),
  claim('Decreases in connectivity seen in the field point to local closure, not to redistribution of flow.'),
  img(F + 'v9_less_connected_linlog.png', 600), cap('Synthetic cross-hole curves before and after stimulation: (a) the only v9 case that loses connection (realisation 40, INJ1.P4 → PRP1.P3); (b, c) the typical case, unchanged arrival and a lower plateau.'),
  p('Defined before computing as a longer t_c (log D/D₀ < −0.16) together with a smaller pressure response, a loss of connection occurs in 1 of 127 model values and in none of the control, against 1 of 23 field pairs (3 of 23 with log D/D₀ < 0). A smaller pressure response alone is common in the model (116 of 127), but it comes with an unchanged or earlier arrival: the stimulated fractures drain the injected water more easily, which lowers the plateau without slowing the signal. Because the v9 rule only raises transmissivity, a slower path can arise only through rerouting, and it almost never does. The field decreases are better explained by local closure, which the field data document independently: the PRP1.P2 interval lost transmissivity (−1.12 log), PRP1.P1 and PRP1.P2 closed, and the fibre-optic strain shows compaction near the stimulated zones.'),

  // 8
  h1('8. Changes at individual interval pairs are not predictable from structure alone'),
  Bn('USEFUL NEGATIVE · claims should be made at network scale'),
  claim('The model reproduces network-scale statistics, not the response of each interval pair.'),
  img(F + 'args_pairs.png', 560), cap('Field value of each interval pair vs the v9 distribution for that pair (median, 16–84 % and 5–95 % of realisations), pairs fitted in at least 5 realisations; targeted zones and control.'),
  p('Only 9 interval pairs are fitted in at least 5 realisations with the targeted zones (11 with the control); the long INJ1.P1 pairs never pass the fit-quality grading in the model. On these pairs, field and model do not correlate significantly (Spearman +0.40 for S_app, −0.10 for T, +0.38 for D; permutation p 0.28–0.81), and the control does about as well as the targeted zones. The field value falls outside the model’s 5–95 % range in 6 of 9 pairs for S_app and 4 of 9 for T and D, where about 1 in 10 would be expected: the spread between realisations is too narrow for individual pairs. The model therefore supports statements about distributions and trends across the network, and the paper should not use it to explain individual pairs.'),

  // 9
  h1('9. Limitation: travel time scales with distance in the field, not in the model'),
  C('LIMITATION · descriptive, not pre-registered'),
  claim('The field behaves roughly diffusively; in the model the fault cores connect intervals almost at once whatever the distance.'),
  img(F + 'tc_vs_r.png', 600), cap('log t_c vs log r for the three fitting methods, field and v9, before and after stimulation, with power-law fits and lines of normal diffusion (t_c = r²/4D) for D = 10⁻² to 10¹ m²/s.'),
  p('In the field, t_c grows with distance roughly as r² (exponent 1.7–4.0 depending on the method, ±1–1.6), close to the lines of normal diffusion, with D around 10⁻² to 10⁻¹ m²/s before stimulation and 10⁻¹ to 10⁰ after. In the model, t_c hardly depends on distance (exponent 0.0–0.6), so the apparent D grows with distance (about r^1.7). The model pairs span only 4.5–13 m, but the field over the same range still gives an exponent of about 1.9. Stimulation shortens t_c by a similar factor at all distances in both, which is why the D/D₀ results agree despite this mismatch. Likely causes are fault cores that are too continuous in 2D and the fixed-pressure edges of the 80 m section (argument 10).'),

  // 10
  h1('10. Limitation: model responses level off too early'),
  C('LIMITATION · boundary hypothesis, not yet tested'),
  claim('Synthetic pressure curves reach a steady level within 1–3 h; field curves keep rising for tens of hours.'),
  img(F + 'crosshole_prepost_1_field.png', 560), cap('Field cross-hole tests, 23 usable interval pairs, before (grey) and after (blue) stimulation: (a) lin-lin, (b) log-log.'),
  img(F + 'crosshole_prepost_4_field_v9_inj2p4_prp3p2.png', 560), cap('INJ2.P4 → PRP3.P2, field and v9 (median and 16–84 % of realisations), each normalised by its own final pre-stimulation Δp.'),
  p('In the model, half of the injected water leaves through the fixed-pressure edges of the section after about 800 s and all of it after 1–3 h; the fault cores carry 59 % of that outflow. From then on every synthetic pressure stays flat, whereas the field curves keep rising beyond 10⁵ s. The early plateau probably also explains why many model curves are too short to pass the fit-quality grading (argument 8) and why t_c hardly depends on distance (argument 9). The size of the post-stimulation drop is still right: the field plateau of INJ2.P4 → PRP3.P2 falls to about 0.4 of its pre-stimulation value, the model median to about 0.5. A test with a larger section (160 × 160 m) on a few realisations would show whether the plateaus, the distance scaling and the coverage improve.'),
];

const doc = new Document({
  creator: 'Bernard Brixel', title: 'ISC stimulation: arguments from field data and v9 simulations',
  styles: {
    default: { document: { run: { font: FONT, size: 20 } } },
    paragraphStyles: [
      { id: 'Title', name: 'Title', basedOn: 'Normal', run: { font: FONT, size: 40, bold: true }, paragraph: { spacing: { before: 0, after: 120 }, keepNext: true } },
      { id: 'Heading1', name: 'Heading 1', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: FONT, size: 28, bold: true }, paragraph: { spacing: { before: 0, after: 80 }, keepNext: true, outlineLevel: 0 } },
      { id: 'Heading2', name: 'Heading 2', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: FONT, size: 24, bold: true }, paragraph: { spacing: { before: 200, after: 80 }, keepNext: true, outlineLevel: 1 } },
    ] },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 1000, bottom: 1000, left: 1134, right: 1134 } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ children: [PageNumber.CURRENT], size: 16, color: '888888' })] })] }) },
    children }],
});
Packer.toBuffer(doc).then(b => { fs.writeFileSync('/home/claude/argdoc/ISC_arguments_v9.docx', b); console.log('written'); });
