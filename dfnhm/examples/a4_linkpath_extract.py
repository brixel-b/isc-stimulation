"""DESCRIPTIVE (15 Dec 2026, Bernard 11:47): Phase 3 link features after EVERY stimulation step, for the figure equivalent to the
earlier fig4_dfn (panels d-e), on the A4 runs (same code paths as p3_model.py: field-equivalent increments, variant masks).
Per admissible network (best fit) and step (pre, HS2..HS1): logT, logS (windowed Theis via inv1_core.features) of every field pair;
pre with the pre-stimulation test design, steps with the post-stimulation design (as part_field).
Usage: python3 a4_linkpath_extract.py mb|v15 A|B [--shard i/n] -> out/a4_linkpath_<model>_<var>/r<seed>.json
Variant BASEPOST (added 15 Dec ~12:40): the UNSTIMULATED state simulated with the POST-stimulation test design, to separate the
effect of the test design (rates, windows) from the effect of the stimulation: out/a4_linkpath_<model>_BASEPOST/r<seed>.json"""
import os, sys, json, numpy as np
MODEL, VAR = sys.argv[1], sys.argv[2]; SH = sys.argv[sys.argv.index('--shard') + 1] if '--shard' in sys.argv else '0/1'
sys.argv = ['p3_model.py', MODEL, 'steps']                      # import p3_model for its environment and A4 patches (no run)
import p3_model as PMOD
P3, PM, I = PMOD.P3, PMOD.PM, PMOD.I
OUT = os.path.join(PMOD.HERE, 'out', f'a4_linkpath_{MODEL}_{VAR}'); os.makedirs(OUT, exist_ok=True)
si, sn = map(int, SH.split('/'))
for k, (sd, nm, x) in enumerate(P3.members(False)):
    if k % sn != si: continue
    fn = os.path.join(OUT, f'r{sd}.json')
    if os.path.exists(fn): continue
    fw = PM.forward(sd); MK = P3.masks(fw, VAR if VAR != 'BASEPOST' else 'A'); res = {}
    for step in (['pre'] + P3.ORDER if VAR != 'BASEPOST' else ['base_postdesign']):
        post = step != 'pre'; inc = np.zeros(len(fw.u['sid'])) if (not post or VAR == 'BASEPOST') else P3.increment(fw, MK, step)
        b, s, _ = P3.props(fw, x, inc); sol = fw.LT(fw.m, b=b, s=s); simd = {}
        for src in sorted({p[0] for p in fw.pairs}):
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
            obs = [o for (s_, o) in fw.pairs if s_ == src]; t = np.asarray(fw.grid(1.0, dur, 12)); xh = fw.fxh(fw.m, src, obs, Q, t, sol)
            Pn = fw.m.net.nodes[fw.m.net.wells[src]]
            for o in obs: simd[(src, o)] = (t, np.asarray(xh['dp_obs'][o]) / 1e3, Q, float(np.hypot(*(fw.m.net.nodes[fw.m.net.wells[o]] - Pn))))
        feat = I.features(simd, fw.F, post, fw.H, fw.m.fluid.rho_g)
        res[step] = {f'{p[0]}>{p[1]}': [v['logT'], v['logS'], v['dp_end']] for p, v in feat.items()}
    with open(fn, 'x') as f: json.dump(dict(model=MODEL, variant=VAR, seed=sd, steps=res), f, default=float)
    print(fn, flush=True)
