"""A4 §4-6 (tag v15-A4-prereg-20261215): Phase 3 (p3_prereg.md, p3_reconstruct.py unchanged) on both conceptual models, with the
v15_prereg.md §5 changes for both models: (a) increments in field-equivalent apertures, model increment = field increment x 10^(F/3)
(H-db 46 um, the C4 bound 0.1 mm and the replay increments); (b) SECONDARY variant 'S' (sensitivity, no verdicts): measured interval
dlogT (Krietsch 2020 Table 6.1, log10 T1/T0) applied as a uniform multiplier 10^(dlogT/3) on the apertures of every sub-cell of the
variant-A patch (cumulative: largest multiplier where patches overlap). Plus the A4 §4 tunnel sensitivity on the step metrics of
variant A, best fits only (TA: logT_tunnel - 1; TB: TUN_BUF 0.5 m).
usage: python p3_model.py mb|v15 steps|loo|field|secondary [--shard i/n]   |   python p3_model.py mb|v15 tunnel TA|TB [--shard i/n]
outputs: out/p3_<model>/ (as p3_reconstruct.py), out/p3_<model>/secondary_r<seed>_<step>.json, out/p3_<model>_tun/steps_r<seed>_A_<step>_<var>.json"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
import a4_model_env as E
model, part = sys.argv[1], sys.argv[2]; var = sys.argv[3] if part == 'tunnel' else None
shard = (0, 1)
if '--shard' in sys.argv: i, n = sys.argv[sys.argv.index('--shard') + 1].split('/'); shard = (int(i), int(n))
P, F = E.setup(model, var)
import p3_reconstruct as P3, p2m_metrics as PM, inv1_core as I
I.SIG_FLOOR_MODEL = P.FLOOR
FAC = 10.0 ** (F / 3); P3.P2 = P.OUT; P3.OUT = os.path.join(HERE, 'out', f'p3_{model}'); os.makedirs(P3.OUT, exist_ok=True)
P3.DB = 46e-6 * FAC; P3.C4_BMAX = 1e-4 * FAC                     # (a) field-equivalent increments
_inc = P3.increment
def increment(fw, MK, upto, skip=None, db=None, c4=None):        # (a) also for the replay increments (field units in Z.A)
    return _inc(fw, MK, upto, skip=skip, db=({h: v * FAC for h, v in db.items()} if db is not None else None), c4=c4)
P3.increment = increment
K = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'villiger2020', 'hs_krietsch_table6_1.csv'), comment='#').set_index('experiment')
DLT = {h: float(np.log10(K.loc[h, 'T1_m2s'] / K.loc[h, 'T0_m2s'])) for h in P3.ORDER}
_ARGS = dict(model=model, F=F, FAC=FAC, DB_model=P3.DB, C4_model=P3.C4_BMAX)

def mine(k): return k % shard[1] == shard[0]

def props_mult(fw, x, mult):
    """as P3.props but with a multiplicative aperture factor per sub-cell instead of an additive increment"""
    mT, mS, tun = x[:I.NE], x[I.NE:2 * I.NE], x[2 * I.NE]; u, m = fw.u, fw.m; e = fw.el; fT = np.ones(len(e)); fS = np.ones(len(e)); k = e >= 0
    fT[k] = 10.0 ** np.asarray(mT)[e[k]]; fS[k] = 10.0 ** np.asarray(mS)[e[k]]
    ls = m.net.seg_len; n = len(ls); b = fw.b0 * fT ** (1 / 3) * np.where(u['bh'], 1.0, mult)
    bseg = (np.bincount(u['sid'], u['l'] * b ** -3.0, n) / ls) ** (-1 / 3); bseg = np.where(fw.tun_seg, bseg * 10.0 ** (tun / 3), bseg)
    return bseg

def part_secondary():
    for k, (sd, nm, x) in enumerate(P3.members(False)):
        if not mine(k): continue
        fw = None
        for step in ['base'] + P3.ORDER:
            fn = os.path.join(P3.OUT, f'secondary_r{sd}_{step}.json')
            if os.path.exists(fn): continue
            if fw is None: fw = PM.forward(sd); E.check_env(fw); MK = P3.masks(fw, 'A')
            mult = np.ones(len(fw.u['sid']))
            if step != 'base':
                for h in P3.ORDER:
                    mult = np.where(MK[h], np.maximum(mult, 10.0 ** (DLT[h] / 3)), mult)
                    if h == step: break
            b = props_mult(fw, x, mult); done = P3.ORDER[:P3.ORDER.index(step) + 1] if step != 'base' else []
            ev, rot = PM.projected_events(fw, done) if done else (None, None)
            r = PM.state_metrics(fw, b, ev, rot); r['C'], r['C_iv'] = P3.c_metric(fw, b); r.update(seed=sd, variant='S', step=step, dlogT=DLT, **_ARGS)
            P3.save(fn, r); print(fn, flush=True)

def part_tunnel():
    out = os.path.join(HERE, 'out', f'p3_{model}_tun'); os.makedirs(out, exist_ok=True)
    for k, (sd, nm, x) in enumerate(P3.members(False)):
        if not mine(k): continue
        fw = None; x = x.copy()
        if os.path.exists(os.path.join(out, f'steps_r{sd}_A_NODRAIN_{var}.json')): continue
        if var == 'TA': x[2 * I.NE] -= 1.0
        for step in ['base'] + P3.ORDER:
            fn = os.path.join(out, f'steps_r{sd}_A_{step}_{var}.json')
            if os.path.exists(fn): continue
            if fw is None:
                fw = PM.forward(sd); E.check_env(fw, var); MK = P3.masks(fw, 'A')
                if len(fw.m.net.outer_nodes) == 0:        # (logged 15 Dec) no drained node under TB: recorded, not computed
                    P3.save(os.path.join(out, f'steps_r{sd}_A_NODRAIN_{var}.json'), dict(seed=sd, tunnel=var, no_drained=True)); print(sd, 'NO DRAINED NODES', flush=True); break
            inc = np.zeros(len(fw.u['sid'])) if step == 'base' else P3.increment(fw, MK, step)
            b, _, _ = P3.props(fw, x, inc); done = P3.ORDER[:P3.ORDER.index(step) + 1] if step != 'base' else []
            ev, rot = PM.projected_events(fw, done) if done else (None, None)
            r = PM.state_metrics(fw, b, ev, rot); r['C'], r['C_iv'] = P3.c_metric(fw, b); r.update(seed=sd, variant='A', step=step, tunnel=var, **_ARGS)
            P3.save(fn, r); print(fn, flush=True)

def sharded(fn_part):
    """run an original P3 part on this shard's members only (P3.members filtered)"""
    _m = P3.members
    def members(with_rml):
        M = _m(with_rml); seeds = sorted({s for s, _, _ in M})
        return [u for u in M if mine(seeds.index(u[0]) if not with_rml else M.index(u))]
    P3.members = members
    try: fn_part()
    finally: P3.members = _m

if __name__ == '__main__':
    _sf = os.path.join(P3.OUT, f'_a4_settings_{model}.json')
    if not os.path.exists(_sf): json.dump(_ARGS, open(_sf, 'x'), indent=1)
    {'steps': lambda: sharded(P3.part_steps), 'loo': lambda: sharded(P3.part_loo), 'field': lambda: sharded(P3.part_field),
     'secondary': part_secondary, 'tunnel': part_tunnel}[part]()
