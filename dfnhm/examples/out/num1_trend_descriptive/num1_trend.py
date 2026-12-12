"""descriptive, post hoc (12 Dec): NUM1 mesh trend dx 1.0/0.5/0.25/0.125 on network 27 (base dt, base floor)."""
import os, sys, json
sys.path.insert(0, '/home/claude/audited/dfnhm/examples'); import num1
dx, sd, fn = sys.argv[1], int(sys.argv[2]), sys.argv[3]
num1.VAR['T'] = dict(SITE_DX=dx); r = num1.child('T', sd); r['dx'] = dx
assert not os.path.exists(fn); json.dump(r, open(fn, 'w'))
