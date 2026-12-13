"""Reproducibility check of the frozen v13 chain (13 Dec 2026, before route B / v15). Re-runs one sample of each phase into a scratch
folder (never into out/) and compares every number with the frozen file. Usage: python3 reproduce_v13_sample.py SCRATCH_DIR
  calib : calib_v13 grid point (shift +3.5, H 5, point source, seed 3)    vs out/concept_campaign/calib_v13/+3.5_5_0_3.pkl
  p2    : portability features (r27, x = 0.2) and best-fit misfit (r27)   vs out/p2_baseline_reference.json and the best fit json
  p2m   : connectivity metrics of the r27 best fit                         vs out/p2m/baseline_r27_best.json
  p3    : Phase 3 steps r27, variant A, base and HS2                       vs out/p3/steps_r27_A_{base,HS2}.json
Each part runs in its own process (the model modules read their settings from the environment at import)."""
import os, sys, json, glob, pickle, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
TOL = 1e-7   # = the Phase 2 portability tolerance (cross-machine floating-point noise ~1e-9 relative)
def cmp(a, b, path='', out=None):
    out = [] if out is None else out
    if isinstance(a, dict):
        for k in set(a) | set(b):
            if k not in a or k not in b: out.append((path + '/' + str(k), 'key missing')); continue
            cmp(a[k], b[k], path + '/' + str(k), out)
    elif isinstance(a, (list, tuple)) and not isinstance(a, str):
        if len(a) != len(b): out.append((path, 'length')); return out
        for i, (x, y) in enumerate(zip(a, b)): cmp(x, y, f'{path}[{i}]', out)
    elif isinstance(a, (int, float, np.floating, np.integer)) and not isinstance(a, bool):
        x, y = float(a), float(b)
        if not (np.isnan(x) and np.isnan(y)) and abs(x - y) > TOL * max(1, abs(y)): out.append((path, f'{x!r} vs {y!r}'))
    elif a != b: out.append((path, f'{a!r} vs {b!r}'))
    return out
def j(x): return json.loads(json.dumps(x, default=float))
def part(name, S):
    if name == 'calib':
        import calib_v13 as C; d = os.path.join(S, 'calib'); os.makedirs(d, exist_ok=True); C.run((d, dict(BC='tunnel', TUN_BUF='1.5'), 3.5, 5, 0, 3))   # as run_v13_calib.py passes them
        return cmp(j(pickle.load(open(os.path.join(d, '+3.5_5_0_3.pkl'), 'rb'))), j(pickle.load(open(os.path.join(HERE, 'out/concept_campaign/calib_v13/+3.5_5_0_3.pkl'), 'rb'))))
    if name == 'p2':
        import p2_baseline as PB; R, I = PB.R, PB.I; I.SIG_FLOOR_MODEL = PB.FLOOR; n1 = len(I.NAMES1)
        f = R.model_feats(27, 'pre', np.full(n1, 0.2)); cur = {f'{p[0]}>{p[1]}|{k}': v for p, dd in f.items() for k, v in dd.items()}
        bad = cmp(j(cur), json.load(open(os.path.join(HERE, 'out/p2_baseline_reference.json'))))
        b = min([json.load(open(g)) for g in glob.glob(os.path.join(HERE, 'out/p2_baseline/fit_r27_*.json'))], key=lambda r: r['cost'])
        O1 = R.field_obs(False); fx = R.model_feats(27, 'pre', np.array(b['x']))
        return bad + cmp(j(dict(fitted=R.evaluate(fx, O1, R.rows_of(O1, R.KEEP)), heldout=R.evaluate(fx, O1, R.rows_of(O1, lambda p: not R.KEEP(p))))),
                         dict(fitted=b['fitted'], heldout=b['heldout']))
    if name == 'p2m':
        import p2m_metrics as PM; PM.setup_env(); import inv1_core as I
        b0 = min([json.load(open(g)) for g in glob.glob(os.path.join(HERE, 'out/p2_baseline/fit_r27_*.json'))], key=lambda r: r['cost']); x = np.array(b0['x'])
        fw = PM.forward(27); ev, rot = PM.projected_events(fw); b, _ = fw.properties(x[:I.NE], x[I.NE:2 * I.NE], x[2 * I.NE])
        r = PM.state_metrics(fw, b, ev, rot); r.update(seed=27, state='best'); return cmp(j(r), json.load(open(os.path.join(HERE, 'out/p2m/baseline_r27_best.json'))))
    if name == 'p3':
        import p3_reconstruct as P3; P3.OUT = os.path.join(S, 'p3'); os.makedirs(P3.OUT, exist_ok=True); P3.PM.setup_env()
        P3.members = (lambda f: (lambda best: [m for m in f(best) if m[0] == 27 and m[1] == 'best']))(P3.members)
        P3.ORDER_RUN = None; out = []
        orig = list(P3.ORDER)
        import types
        fw = P3.PM.forward(27); MK = P3.masks(fw, 'A'); sd, nm, x = P3.members(False)[0]
        for step in ('base', 'HS2'):
            inc = np.zeros(len(fw.u['sid'])) if step == 'base' else P3.increment(fw, MK, step)
            b, _, _ = P3.props(fw, x, inc); done = orig[:orig.index(step) + 1] if step != 'base' else []
            ev, rot = P3.PM.projected_events(fw, done) if done else (None, None)
            r = P3.PM.state_metrics(fw, b, ev, rot); r['C'], r['C_iv'] = P3.c_metric(fw, b)
            r.update(seed=sd, variant='A', step=step, opened_len={h: float(fw.u['l'][MK[h]].sum()) for h in orig})
            out += cmp(j(r), json.load(open(os.path.join(HERE, f'out/p3/steps_r27_A_{step}.json'))), step)
        return out
if __name__ == '__main__':
    S = os.path.abspath(sys.argv[1])
    if len(sys.argv) > 2:
        bad = part(sys.argv[2], S); print(json.dumps(dict(part=sys.argv[2], n_diff=len(bad), first=bad[:5]))); sys.exit(0)
    assert not os.path.exists(S); os.makedirs(S); res = {}
    for p in ('calib', 'p2', 'p2m', 'p3'):
        o = subprocess.run([sys.executable, __file__, S, p], capture_output=True, text=True, cwd=HERE)
        line = [l for l in o.stdout.splitlines() if l.startswith('{"part"')]; res[p] = json.loads(line[-1]) if line else dict(error=o.stderr[-800:])
        print(p, res[p], flush=True)
    json.dump(res, open(os.path.join(S, 'reproduce_result.json'), 'x'), indent=1)
    print('ALL REPRODUCED' if all(r.get('n_diff') == 0 for r in res.values()) else 'DIFFERENCES - see above')
