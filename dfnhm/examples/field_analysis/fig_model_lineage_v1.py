"""fig_model_lineage_v1.py (2 Jan 2027): lineage of the ISC DFN models, states and calibrations, 1 Dec 2026 – 2 Jan 2027.
Documentation figure (not a paper figure). Sources: "Model versions and their assumptions" table of the Claude Doc "ISC modelling (v3)",
HISTORY.md, and the running log (29 Dec – 2 Jan: audit, pre', v16u9, stepd9, recalibration on pre', robustness test).
Solid arrow: built on (code, networks or state). Dashed arrow: informed by (a finding or a correction). Status as recorded on 2 Jan 2027.
usage: python3 -I fig_model_lineage_v1.py OUT_STEM   (writes OUT_STEM.png with Graphviz dot, 200 dpi)"""
import sys
import graphviz

FONT = "DejaVu Sans"
ST = {  # fill, border, style, font colour
    'current':     ('#e3f1e4', '#2e7d32', 'filled,bold', '#1b3d1d'),
    'provisional': ('#eef6e6', '#6a9a3a', 'filled,dashed', '#2f4a17'),
    'running':     ('#fff3d6', '#c98a00', 'filled,dashed,bold', '#5a3e00'),
    'comparison':  ('#e1ecf7', '#3a6ea5', 'filled', '#1d3652'),
    'superseded':  ('#f0f0f0', '#9a9a9a', 'filled', '#555555'),
    'withdrawn':   ('#fbe6e6', '#b22222', 'filled,dashed', '#6b1515'),
}


def lab(title, lines, date):
    rows = ''.join(f'<TR><TD ALIGN="LEFT"><FONT POINT-SIZE="9.5">{l}</FONT></TD></TR>' for l in lines)
    return (f'<<TABLE BORDER="0" CELLSPACING="1" CELLPADDING="1"><TR><TD ALIGN="LEFT"><B>{title}</B>  '
            f'<FONT POINT-SIZE="9" COLOR="#666666">{date}</FONT></TD></TR>{rows}</TABLE>>')


g = graphviz.Digraph('lineage', format='png')
g.attr(rankdir='TB', fontname=FONT, nodesep='0.25', ranksep='0.32', dpi='200', newrank='true', pad='0.25',
       label='<<B>ISC DFN modelling: lineage of models, states and calibrations (1 Dec 2026 – 2 Jan 2027)</B>>',
       labelloc='t', fontsize='17')
g.attr('node', shape='box', style='rounded,filled', fontname=FONT, fontsize='11', margin='0.09,0.05')
g.attr('edge', fontname=FONT, fontsize='9', color='#444444', arrowsize='0.7')


def N(c, k, st, title, lines, date):
    f, b, s, fc = ST[st]
    c.node(k, lab(title, lines, date), fillcolor=f, color=b, style='rounded,' + s, fontcolor=fc)


with g.subgraph(name='cluster_p1') as c:
    c.attr(label='<<B>Phase 1 · site versions fitted to the<BR/>network-scale change (1–12 Dec)</B>>', style='rounded', color='#bbbbbb', fontsize='12')
    N(c, 'v4', 'superseded', 'v4', ['site-conditioned ensembles, 352 networks', '80 µm opening within 1 m of events'], '1 Dec')
    N(c, 'v56', 'superseded', 'v5–v6 (audited, v6-final)', ['ΔlogD +0.43 vs field +0.43'], '2 Dec')
    N(c, 'v7', 'superseded', 'v7 protocol runs', ['laptop runs'], '2 Dec')
    N(c, 'v89', 'superseded', 'v8, v9', ['v8 local patches (~20 % of the change)', 'v9 + along-zone opening, 5 m reach'], '3 Dec')
    N(c, 'v1012', 'superseded', 'v10–v12 packages', ['v11 adds the drained tunnel', 'v12 targets table'], '6–7 Dec')
    N(c, 'inv1', 'superseded', 'INV1 time-lapse inversion (v12)', ['data constrain the total change,', 'not where it happened'], '7–8 Dec')
    N(c, 'diag', 'superseded', 'Diagnostics', ['percolation, transient, field laws (8–9 Dec)', 'channelling, boundary, numerics (11–12 Dec)'], '8–12 Dec')
with g.subgraph(name='cluster_p2') as c:
    c.attr(label='<<B>Phase 2 · calibrated baselines with element<BR/>inversion, 80 m with drained tunnel (12–22 Dec)</B>>', style='rounded', color='#bbbbbb', fontsize='12')
    N(c, 'v13', 'superseded', 'v13 generator + calibration, RML1', ['sealed fractures carry flow', '~2 m choke at every interval;', 'inversion resolved no zone'], '12–13 Dec')
    N(c, 'v15', 'superseded', 'v15 (corrected logs)', ['Phase 2a/2b calibration, Phase 3', 'fails acceptance; κ 0.55 out of sample'], '13–15 Dec')
    N(c, 'mb', 'superseded', 'M-B (v13 generator)', ['Phase 2a/2b, Phase 3; κ 0.53', 'comparison (G0) up to step E'], '13–24 Dec')
    N(c, 'resc', 'withdrawn', 'Rescoring, extended openings', ['rule A/B, E1/E2, G, GE: all too small', 'G and GE states withdrawn (29 Dec audit)'], '22 Dec')
with g.subgraph(name='cluster_p3') as c:
    c.attr(label='<<B>Phase 3 · framework v2: conditioned v16u8 networks, no inversion, 160 m closed edge (22 Dec – )</B>>', style='rounded', color='#bbbbbb', fontsize='12')
    N(c, 'geo', 'current', 'v16u8 geometry', ['Terzaghi-corrected logs INJ1, INJ2, PRP1–3 (from v15)', 'tunnel removed; basis of all current networks'], '23 Dec')
    N(c, 'stepA', 'superseded', 'Step A: Phase 2a calibration on G1', ['+3.0 / H 20 / line 1 (objective 2.175); M-B compared', 'G1: sealed fractures carry flow', 'now C0 of the robustness test'], '23 Dec')
    N(c, 'stepCD', 'superseded', 'Steps C, D: screen and baseline', ['D1 onset RMS 0.59: NOT ADEQUATE', '83 % of fits at n = 1 (13 networks)'], '23–24 Dec')
    N(c, 'stepE', 'superseded', 'Step E scenarios', ['K0–K3x; bridge versions K6–K9o (v14–v18)', 'K9o: first state with earlier onsets'], '24 Dec')
    N(c, 'e1', 'current', 'Ensemble E1', ['200 seeds → 112 pass topology → 8 field-like', '9 networks: 27 + 59, 87, 194, 199, 202, 218, 231, 247', 'calibration networks 4, 7, 9, 12, 13, 17, 19, 20'], '25 Dec')
    N(c, 'gk25', 'superseded', 'GK9o v25', ['K9o, then G + K9o on the 9 networks'], '25 Dec')
    N(c, 'gk26', 'withdrawn', 'GK9o v26 / v27; drain, closure, channel', ['G matched to same-method refit gains', 'no tested mechanism slows PRP1-2', 'G states withdrawn (gains not reproduced)'], '28 Dec')
    N(c, 'audit', 'superseded', 'Code audit', ['G did not reproduce the measured gains', 'fixes: G2 (≤ 2e-14), K9o2, GK9o2m'], '29 Dec')
    N(c, 'gk9c', 'comparison', 'gk9c on v16u8 (scen_v28)', ['G2, K9o2, GK9o2m; drained-edge test', 'GK9o2m dlog T 0.135: TOO SMALL', 'kept for comparison only'], '29 Dec')
    N(c, 'prep', 'current', 'pre′ pre-stimulation state', ['sealed sub-cells closed outside the borehole', '(median 23 % of segments); shared conditioning', 'storage rule MA4; registered after the audit'], '29–30 Dec')
    N(c, 'v16u9', 'current', 'v16u9 — REFERENCE MODEL', ['v16u8 + inj2p4 link (3.41 m, S3.2–S3.1)', 'sitesec_v17; interval T0 = refit_v2', 'states out/scen_gk9_v29_link'], '30 Dec')
    N(c, 'steps', 'provisional', 'v16u9 step-by-step states', ['GK9o2m increments HS2, HS4, HS5, HS3, HS8, HS1', 'transient Spearman 0.43–0.88; pre″ barrier rejected'], '31 Dec')
    N(c, 'read', 'provisional', 'Headline readings (gk9c_summary_v3)', ['G2, K9o2, GK9o2m: all TOO SMALL', 'local contribution ADDED for dlog T only'], '1 Jan')
    N(c, 'stepd9', 'provisional', 'Step D re-scored (stepd9)', ['D1 0.66 (held-out 0.83): NOT ADEQUATE', '79 % of fits at n = 1; G1 check 0.61'], '1 Jan')
    N(c, 'recal', 'current', 'Recalibration on pre′ (stages 1 and 2)', ['step A grid and objective; 8 E1 calibration networks', '→ +3.5 / H 20 / line 1 (objective 2.638)', '23 Dec choice ranks 5th (3.159)', 'point sources at +3.5, +4.0 excluded (QC)'], '1–2 Jan')
    N(c, 'robust', 'running', 'Robustness test (running)', ['C0 +3.0/20/1 · C1 +3.5/20/1 · C2 +3.0/40/1', 'decides whether the readings hold and', 'whether the states are rebuilt at C1'], '2 Jan')


def E(a, b, t='', dashed=False, constraint=True):
    g.edge(a, b, label=t, style='dashed' if dashed else 'solid', color='#8a8a8a' if dashed else '#444444',
           constraint='true' if constraint else 'false')


E('v4', 'v56'); E('v56', 'v7'); E('v7', 'v89'); E('v89', 'v1012'); E('v1012', 'inv1'); E('inv1', 'diag', dashed=True)
E('diag', 'v13', dashed=True); E('v13', 'v15'); E('v13', 'mb'); E('v15', 'resc'); E('mb', 'resc')
E('v15', 'geo', dashed=True, constraint=False); E('mb', 'stepA', dashed=True, constraint=False)
E('geo', 'stepA'); E('stepA', 'stepCD'); E('stepCD', 'stepE'); E('stepE', 'e1', 'K9o'); E('geo', 'e1')
E('e1', 'gk25'); E('gk25', 'gk26'); E('gk26', 'audit', dashed=True); E('resc', 'audit', dashed=True, constraint=False)
E('audit', 'gk9c'); E('audit', 'prep'); E('gk9c', 'v16u9', '+ link'); E('prep', 'v16u9')
E('v16u9', 'steps'); E('v16u9', 'read', '23 Dec calibration'); E('v16u9', 'stepd9')
E('prep', 'recal'); E('stepA', 'recal', dashed=True, constraint=False); E('e1', 'recal', dashed=True, constraint=False)
E('recal', 'robust', 'C1'); E('read', 'robust', dashed=True)

keys = [('current', 'current, used now'), ('provisional', 'valid at the 23 Dec calibration only'), ('running', 'in progress'),
        ('comparison', 'kept for comparison'), ('superseded', 'superseded (frozen, reproducible from its tag)'), ('withdrawn', 'withdrawn (not valid)')]
rows = ''.join(f'<TR><TD BGCOLOR="{ST[k][0]}" COLOR="{ST[k][1]}" BORDER="2" WIDTH="26"> </TD><TD ALIGN="LEFT"><FONT POINT-SIZE="10.5" COLOR="{ST[k][3]}">{t}</FONT></TD></TR>'
               for k, t in keys)
g.node('key', f'<<TABLE BORDER="1" COLOR="#bbbbbb" CELLBORDER="0" CELLSPACING="4" CELLPADDING="3" STYLE="ROUNDED">'
              f'<TR><TD COLSPAN="2" ALIGN="LEFT"><B>Status on 2 Jan 2027</B></TD></TR>{rows}'
              f'<TR><TD COLSPAN="2" ALIGN="LEFT"><FONT POINT-SIZE="10.5">solid arrow: built on (code, networks or state)<BR ALIGN="LEFT"/>'
              f'dashed arrow: informed by (a finding or a correction)<BR ALIGN="LEFT"/>dashed border: provisional, running or withdrawn<BR ALIGN="LEFT"/></FONT></TD></TR></TABLE>>',
       shape='plaintext', style='')
g.edge('resc', 'key', style='invis')

out = g.render(sys.argv[1], cleanup=True)
print(out)
