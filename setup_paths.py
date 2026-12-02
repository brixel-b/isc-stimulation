"""Run once after unzipping: rewrites the absolute paths of the original workspace (/home/claude/...) to this folder.
    python setup_paths.py            # in the unzipped folder"""
import os, pathlib
ROOT = pathlib.Path(__file__).resolve().parent
MAP = [('/home/claude/isc_in/src/data', ROOT / 'data'), ('/home/claude/gts/ISC_interval_coordinates.csv', ROOT / 'data' / 'ISC_interval_coordinates.csv'),
       ('/home/claude/dfnhm/field', ROOT / 'dfnhm' / 'field'), ('/home/claude/dfnhm/examples', ROOT / 'dfnhm' / 'examples'), ('/home/claude/figs', ROOT / 'figures_out')]
(ROOT / 'figures_out').mkdir(exist_ok=True); n = 0
for p in list(ROOT.rglob('*.py')) + list(ROOT.rglob('*.sh')):
    if p.name == 'setup_paths.py': continue
    s = p.read_text(); t = s
    for a, b in MAP: t = t.replace(a, str(b))
    if t != s: p.write_text(t); n += 1
print(f'paths rewritten in {n} files; figures will be written to {ROOT / "figures_out"}')
