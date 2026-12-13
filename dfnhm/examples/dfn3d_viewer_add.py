"""Insert the illustrative v15 network 27 disc DFN into a copy of the GTS Plotly viewer. Usage: python3 -I add_dfn.py ORIG.html MESHES.npz OUT.html
New traces are appended after the existing ones, so the index lists used by the viewer's buttons stay valid; one button is added."""
import sys, os, json, numpy as np
src, npz, dst = sys.argv[1:4]; assert not os.path.exists(dst)
s = open(src).read(); M = np.load(npz)
i = s.index('Plotly.newPlot('); j = s.index('[', i); dec = json.JSONDecoder()
data, k = dec.raw_decode(s[j:]); n0 = len(data); endpos = j + k - 1; assert s[endpos] == ']'
r = lambda a: np.round(np.asarray(a, float), 3).tolist()
def mesh(tag, name, group, vis, show, **kw):
    p, f = M[tag + '_p'], M[tag + '_f']
    return dict(type='mesh3d', x=r(p[:, 0]), y=r(p[:, 1]), z=r(p[:, 2]), i=f[:, 0].tolist(), j=f[:, 1].tolist(), k=f[:, 2].tolist(),
                name=name, legendgroup=group, showlegend=show, visible=vis, flatshading=True,
                lighting=dict(ambient=0.45, diffuse=0.8, specular=0.25, roughness=0.6, fresnel=0.1), lightposition=dict(x=-100, y=200, z=300), **kw)
def lines(seg, name, group, vis, color, width=2):
    x, y, z = [], [], []
    for a, b in seg: x += [a[0], b[0], None]; y += [a[1], b[1], None]; z += [a[2], b[2], None]
    rr = lambda v: [None if q is None else round(float(q), 3) for q in v]
    return dict(type='scatter3d', mode='lines', x=rr(x), y=rr(y), z=rr(z), line=dict(color=color, width=width), name=name, legendgroup=group,
                showlegend=False, visible=vis, hoverinfo='skip')
new = []
for ver, vis, lab in (('box', True, 'clipped to borehole box'), ('full', 'legendonly', 'full 2D model window')):
    g = f'dfn_v15_r27_{ver}'
    new.append(mesh(f'cond_{ver}', f'Model DFN v15 r27, {lab} – open fractures (log T)', g, vis, True, intensity=r(M[f'cond_{ver}_logT']), intensitymode='cell',
                    colorscale='Viridis', cmin=-11, cmax=-5, showscale=(ver == 'box'),
                    colorbar=dict(title=dict(text='model DFN<br>log T (m²/s)'), x=0.99, xanchor='right', y=0.08, yanchor='bottom', len=260, lenmode='pixels', thickness=14, tickvals=[-11, -9, -7, -5]),
                    hovertemplate='model DFN v15 r27<br>log T = %{intensity:.2f}<extra></extra>'))
    new.append(mesh(f'seal_{ver}', f'Model DFN v15 r27, {lab} – sealed fractures', g, vis, False, color='rgb(150,150,150)', opacity=0.35,
                    hovertemplate='model DFN v15 r27<br>sealed fracture<extra></extra>'))
    new.append(lines(np.r_[M[f'cond_{ver}_edges'], M[f'seal_{ver}_edges']], 'DFN outlines', g, vis, 'rgb(45,50,56)', 2))
g = 'dfn_section'
sp, sf = M['section_box_p'], M['section_box_f']
new.append(dict(type='mesh3d', x=r(sp[:, 0]), y=r(sp[:, 1]), z=r(sp[:, 2]), i=sf[:, 0].tolist(), j=sf[:, 1].tolist(), k=sf[:, 2].tolist(), color='rgb(91,155,213)',
                opacity=0.3, name='2D modelling section (within borehole box)', legendgroup=g, showlegend=True, visible=True, flatshading=True,
                hovertemplate='2D modelling section<extra></extra>'))
new.append(lines(M['section_box_edges'], 'section outline', g, True, 'rgb(42,111,219)', 4))
W = M['section_window']; Wc = np.r_[W, W[:1]]
new.append(dict(type='mesh3d', x=r(W[:, 0]), y=r(W[:, 1]), z=r(W[:, 2]), i=[0, 0], j=[1, 2], k=[2, 3], color='rgb(91,155,213)', opacity=0.2,
                name='2D modelling section (full model window)', legendgroup='dfn_section_full', showlegend=True, visible='legendonly',
                hovertemplate='2D modelling section, model window<extra></extra>'))
new.append(dict(type='scatter3d', mode='lines', x=r(Wc[:, 0]), y=r(Wc[:, 1]), z=r(Wc[:, 2]), line=dict(color='rgb(42,111,219)', width=4), legendgroup='dfn_section_full',
                showlegend=False, visible='legendonly', hoverinfo='skip'))
ins = ''.join(',' + json.dumps(t, separators=(',', ':')) for t in new)
s2 = s[:endpos] + ins + s[endpos:]
# button: model DFN (clipped version + section) on/off, appended to the toggle menu (the updatemenu with restyle buttons)
idx = list(range(n0, n0 + 3)) + list(range(n0 + 6, n0 + 8))
btn = {"args": [{"visible": "legendonly"}, idx], "args2": [{"visible": True}, idx], "label": "Model DFN on/off", "method": "restyle"}
m = s2.index('"label":"Boreholes on\\u002foff"'); b0 = s2.rindex('"buttons":[', 0, m) + len('"buttons":[')
s2 = s2[:b0] + json.dumps(btn) + ', ' + s2[b0:]
fix = ('<script>window.addEventListener("load",function(){setTimeout(function(){var g=document.querySelector(".js-plotly-plot");'
       'if(g&&window.Plotly){Plotly.restyle(g,{"colorbar.y":0.08,"colorbar.yanchor":"bottom"},[%d]);}},800);});</script>' % n0)
k = s2.rindex('</body>'); s2 = s2[:k] + fix + s2[k:]
s2 = s2.replace('GTS borehole viewer</title>', 'GTS borehole viewer + model DFN</title>', 1)
open(dst, 'w').write(s2); print('traces', n0, '->', n0 + len(new), 'size MB', round(len(s2) / 1e6, 1))
