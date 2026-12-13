"""Publication 3D figure: v9 DFN (realisation 38) on the model plane, S1/S3 fault surfaces, tunnels, model intervals (line sources).
Builds one standalone HTML per camera (pub3d_a/b/c.html); shot_pub3d.py renders them and assembles the panels."""
import json, numpy as np
s = open('along_S1.html').read(); i = s.find("Plotly.newPlot"); j = s.find("[", i)
data, k = json.JSONDecoder().raw_decode(s[j:]); rest = s[j + k:]; pre = rest[:len(rest) - len(rest.lstrip(', '))]
lay, k2 = json.JSONDecoder().raw_decode(rest[len(pre):]); tail = rest[len(pre) + k2:]
D = json.load(open('dfn38_3d.json'))
OR, GR = '#e66101', '#2e8b3a'
new = []
# tunnels (all pieces), neutral grey
for q in range(0, 7):
    t = dict(data[q]); t.update(visible=True, color='#9a9a9a', opacity=0.55, showlegend=False, hoverinfo='skip', lighting=dict(ambient=0.75, diffuse=0.5, specular=0.05)); t.pop('hovertemplate', None); new.append(t)
# fault surfaces + outlines, single colour per family
labels = []
for q in range(69, 81, 2):
    t = dict(data[q]); nm = t['name'].split()[0]; c = OR if nm.startswith('S1') else GR
    t.update(visible=True, colorscale=[[0, c], [1, c]], opacity=0.18, showscale=False, showlegend=False, hoverinfo='skip', lighting=dict(ambient=0.9, diffuse=0.3, specular=0.0)); t.pop('hovertemplate', None); new.append(t)
    o = dict(data[q + 1]); o.update(visible=True, line=dict(color=c, width=1.5), showlegend=False); new.append(o)
    X, Y, Zz = (np.array([v for v in o[a] if v is not None], float) for a in 'xyz'); m = np.argmax(Zz); labels.append((nm, X[m], Y[m], Zz[m] + 2, c))
# model plane and edge
for q in (110, 111):
    t = dict(data[q]); t.update(visible=True, showlegend=False)
    if q == 110: t.update(color='#bcd6f2', opacity=0.35)
    else: t['line'] = dict(color='#4a7fb5', width=3)
    new.append(t)
# DFN on the plane
for key, c, w in (('bg', '#7d7d7d', 1.6), ('S1_dmg', '#f2a35e', 2), ('S3_dmg', '#79b985', 2), ('S1_core', OR, 6), ('S3_core', GR, 6)):
    X, Y, Zz = D[key]; new.append(dict(type='scatter3d', mode='lines', x=X, y=Y, z=Zz, line=dict(color=c, width=w), hoverinfo='skip', showlegend=False))
# model intervals: black line sources; injection intervals marked
X = []; Y = []; Zz = []
for k_, v in D['iv'].items():
    a, b = v['xyz']; X += [a[0], b[0], None]; Y += [a[1], b[1], None]; Zz += [a[2], b[2], None]
new.append(dict(type='scatter3d', mode='lines', x=X, y=Y, z=Zz, line=dict(color='black', width=7), hoverinfo='skip', showlegend=False))
inj = [(k_, np.mean(v['xyz'], 0), v['hs']) for k_, v in D['iv'].items() if v['hs']]
P = np.array([p for _, p, _ in inj])
new.append(dict(type='scatter3d', mode='markers', x=P[:, 0].tolist(), y=P[:, 1].tolist(), z=P[:, 2].tolist(), marker=dict(size=5, color='#ffd23f', line=dict(color='black', width=1), symbol='diamond'), hoverinfo='skip', showlegend=False))
# fault labels at the top of each surface outline
new.append(dict(type='scatter3d', mode='text', x=[v[0] for v in D['flab'].values()], y=[v[1] for v in D['flab'].values()], z=[v[2] + 1.5 for v in D['flab'].values()], text=list(D['flab']),
                textfont=dict(size=15, color='black', family='Arial'), hoverinfo='skip', showlegend=False))
noax = dict(visible=False, showgrid=False, zeroline=False, showbackground=False)
sc = dict(lay['scene']); sc.update(xaxis=dict(noax, range=lay['scene']['xaxis']['range']), yaxis=dict(noax, range=lay['scene']['yaxis']['range']), zaxis=dict(noax, range=lay['scene']['zaxis']['range']), bgcolor='white')
CAM = {'a': dict(eye=dict(x=-1.9, y=0.35, z=0.25)),          # along strike, side view
       'b': dict(eye=dict(x=1.25, y=1.55, z=1.05)),         # oblique from above
       'c': None}                                           # near face-on to the plane (as the previous renders)
n = np.array([-0.5490457131009908, 0.35587528393425816, 0.7562417518294899]); e0 = np.array([1.5900088092310856, 1.0031611958810451, 0.6823046252562388])
e = 1.2 * n * np.linalg.norm(e0) + 0.6 * e0; e = e / np.linalg.norm(e) * np.linalg.norm(e0); CAM['c'] = dict(eye=dict(zip('xyz', e.tolist())))
a_ = s.find('plotly.js v'); st = s.rfind('<script', 0, a_); en = s.find('</script>', a_) + 9; PLOTLY = s[st:en]
for p, cam in CAM.items():
    L = dict(paper_bgcolor='white', plot_bgcolor='white', showlegend=False, margin=dict(l=0, r=0, t=0, b=0), scene=dict(sc, camera=dict(cam, up=dict(x=0, y=0, z=1), projection=dict(type='orthographic'))))
    html = f"""<html><head><meta charset="utf-8">{PLOTLY}</head><body style="margin:0">
<div id="g" style="width:1200px;height:1000px"></div><script>Plotly.newPlot('g', {json.dumps(new)}, {json.dumps(L)}, {{displayModeBar:false}});</script></body></html>"""
    open(f'pub3d_{p}.html', 'w').write(html)
print('ok', len(new))
