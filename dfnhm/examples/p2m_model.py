"""A4 §3-4 (tag v15-A4-prereg-20261215): P2M on both conceptual models, definitions unchanged (p2m_metrics.state_metrics, readings
R1-R6 as p2m_metrics.baseline), with the A4 count rule for v15 (>= 80 % of networks supported, <= 20 % not). Plus the tunnel-coupling
sensitivity (descriptive): best fits only, TA = logT_tunnel - 1, TB = TUN_BUF 0.5 m; R1-R5 recomputed per variant.
usage: python p2m_model.py mb|v15 states [--shard i/n] | summary | tunnel TA|TB [--shard i/n] | tunnel_summary
outputs: out/p2m_<model>/baseline_r<seed>_<state>.json, figures_out/p2m_<model>_summary.json;
         out/p2m_<model>_tun/<var>_r<seed>.json, figures_out/p2m_<model>_tunnel_summary.json   (never overwritten)"""
import os, sys, json, glob, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
from scipy.stats import spearmanr
import a4_model_env as E
model, part = sys.argv[1], sys.argv[2]; var = sys.argv[3] if part == 'tunnel' else None
shard = (0, 1)
if '--shard' in sys.argv: i, n = sys.argv[sys.argv.index('--shard') + 1].split('/'); shard = (int(i), int(n))
P, F = E.setup(model, var)
import p2m_metrics as PM, inv1_core as I, run_inv1_field as RF
I.SIG_FLOOR_MODEL = P.FLOOR
P2 = P.OUT; OUT = os.path.join(HERE, 'out', f'p2m_{model}'); OUTT = os.path.join(HERE, 'out', f'p2m_{model}_tun')
SUM = os.path.join(HERE, 'figures_out', f'p2m_{model}_summary.json'); SUMT = os.path.join(HERE, 'figures_out', f'p2m_{model}_tunnel_summary.json')
adm = json.load(open(os.path.join(P2, 'select.json')))['admissible']
HSI, S1HS, S3HS = PM.HSI, PM.S1HS, PM.S3HS

def best_x(sd): return np.array(min([json.load(open(f)) for f in glob.glob(os.path.join(P2, f'fit_r{sd}_*.json'))], key=lambda r: r['cost'])['x'])

def units():
    U = []
    for sd in adm:
        U.append((sd, 'best', best_x(sd)))
        for f in sorted(glob.glob(os.path.join(P2, f'rml_r{sd}_k*.json'))): U.append((sd, os.path.basename(f)[:-5], np.array(json.load(open(f))['x'])))
    return U

def run(units_, out_dir, name_fn, tunnel=None):
    os.makedirs(out_dir, exist_ok=True); cur = None
    for k, (sd, nm, x) in enumerate(units_):
        if k % shard[1] != shard[0]: continue
        fn = os.path.join(out_dir, name_fn(sd, nm))
        if os.path.exists(fn): continue
        if cur != sd: fw = PM.forward(sd); RF._FWS[sd] = fw; E.check_env(fw, tunnel); ev, rot = PM.projected_events(fw); cur = sd
        x = x.copy()
        if tunnel == 'TA': x[2 * I.NE] -= 1.0
        if len(fw.m.net.outer_nodes) == 0:            # (logged 15 Dec) TB can leave a network without any drained node: recorded, not computed
            with open(fn, 'x') as f: json.dump(dict(model=model, seed=sd, state=nm, tunnel=tunnel, no_drained=True), f, indent=1)
            print(fn, 'NO DRAINED NODES', flush=True); continue
        b, _ = fw.properties(x[:I.NE], x[I.NE:2 * I.NE], x[2 * I.NE]); r = PM.state_metrics(fw, b, ev, rot)
        r.update(model=model, seed=sd, state=nm, tunnel=tunnel)
        with open(fn, 'x') as f: json.dump(r, f, indent=1, default=float)
        print(fn, flush=True)

def count_rule(k, n, yes, no, mid):
    return yes if k >= 0.8 * n else (no if k <= 0.2 * n else mid)

def readings(B):
    """R1-R6 exactly as p2m_metrics.baseline, with the A4 count rule (identical to 8/10, 2/10 for 10 networks)."""
    S = dict(admissible=adm, n=len(adm)); s_ = list(B)
    ppc = np.median([B[s]['p_pc'] for s in s_]); spread = np.median([np.subtract(*np.percentile(list(B[s]['pair_d'].values()), [90, 10])) for s in s_])
    S['R1'] = dict(p_pc_median=float(ppc), pair_d_spread_median=float(spread), verdict='NEAR THRESHOLD' if (1.0 <= ppc <= 1.5 and spread < 1) else ('MIXED' if (1.0 <= ppc <= 1.5 or spread < 1) else 'NOT NEAR'))
    above = [np.median([v['share'] > v['null_p95'] for v in B[s]['M3'].values()]) > 0.5 for s in s_]; k = int(sum(above))
    S['R2'] = dict(n_networks_above_p95=k, verdict=count_rule(k, len(s_), 'MODEL REPRODUCES', 'DOES NOT', 'PARTIAL'))
    c = [np.median([B[s]['M4'][h]['d_int'] for h in S1HS if h in B[s]['M4']]) < np.median([B[s]['M4'][h]['d_int'] for h in S3HS if h in B[s]['M4']]) for s in s_]; k = int(sum(c))
    S['R3'] = dict(n_networks=k, verdict=count_rule(k, len(s_), 'SUPPORTED', 'NOT SUPPORTED', 'MIXED'),
                   dint_S1_minus_S3=[float(np.median([B[s]['M4'][h]['d_int'] for h in S1HS if h in B[s]['M4']]) - np.median([B[s]['M4'][h]['d_int'] for h in S3HS if h in B[s]['M4']])) for s in s_])
    Fd = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'cri_paired_D_v12.csv')); dD = {f'{r.source}>{r.obs}': float(r.dlogD_theis) for r in Fd[Fd.usable.astype(bool)].itertuples()}
    O0, O1 = RF.field_obs(False), RF.field_obs(True); dP = {f'{k[0][0]}>{k[0][1]}': O1[k][0] - O0[k][0] for k in O0 if k[1] == 'logdp' and k in O1}
    rh = lambda s, ref: spearmanr([B[s]['pair_d'][p] for p in B[s]['pair_d'] if p in ref], [ref[p] for p in B[s]['pair_d'] if p in ref])[0]
    m1 = float(np.median([rh(s, dD) for s in s_])); S['R4'] = dict(median_rho=m1, median_rho_dp=float(np.median([rh(s, dP) for s in s_])),
                                                                    verdict='SUPPORTED' if m1 <= -0.3 else ('NOT SUPPORTED' if m1 >= 0 else 'WEAK'))
    rb = lambda s, hs: np.median([B[s]['M5'][HSI[h]]['r_b'] for h in hs if HSI[h] in B[s]['M5']]); k = int(sum(rb(s, S1HS) < rb(s, S3HS) for s in s_))
    S['R5'] = dict(n_networks=k, verdict=count_rule(k, len(s_), 'SUPPORTED', 'NOT SUPPORTED', 'MIXED'))
    K = pd.read_csv(os.path.join(HERE, '..', '..', 'data', 'villiger2020', 'hs_krietsch_table6_1.csv'), comment='#').set_index('experiment')
    nc = {h: np.median([B[s]['M5'][HSI[h]]['next_constriction'] for s in s_ if HSI[h] in B[s]['M5'] and B[s]['M5'][HSI[h]]['next_constriction'] is not None]) for h in HSI}
    S['R6'] = dict(rho=float(spearmanr([np.log10(K.loc[h, 'T1_m2s']) for h in HSI], [nc[h] for h in HSI])[0]), next_constriction=nc, direction_expected='rho > 0', n=6)
    S['L90_median'] = float(np.median([np.median([v['L90'] for v in B[s]['M2'].values()]) for s in s_]))
    return S

if __name__ == '__main__':
    if part == 'states': run(units(), OUT, lambda sd, nm: f'baseline_r{sd}_{nm}.json')
    elif part == 'tunnel': run([(sd, 'best', best_x(sd)) for sd in adm], OUTT, lambda sd, nm: f'{var}_r{sd}.json', var)
    elif part == 'summary':
        assert not os.path.exists(SUM); B = {sd: json.load(open(os.path.join(OUT, f'baseline_r{sd}_best.json'))) for sd in adm}
        S = readings(B); S['model'] = model; S['n_rml_states'] = len(glob.glob(os.path.join(OUT, 'baseline_r*_rml_*.json')))
        with open(SUM, 'x') as f: json.dump(S, f, indent=1, default=float)
        print(json.dumps({k: v for k, v in S.items() if k.startswith('R')}, indent=1, default=float))
    elif part == 'tunnel_summary':
        assert not os.path.exists(SUMT); out = {}
        for v in ('base', 'TA', 'TB'):
            B = {sd: json.load(open(os.path.join(OUT, f'baseline_r{sd}_best.json') if v == 'base' else os.path.join(OUTT, f'{v}_r{sd}.json'))) for sd in adm}
            nd = [sd for sd in B if B[sd].get('no_drained')]; B = {sd: r for sd, r in B.items() if not r.get('no_drained')}
            R = readings(B); out[v] = {k: R[k] for k in ('R1', 'R2', 'R3', 'R4', 'R5', 'L90_median')}; out[v].update(n_networks=len(B), no_drained=nd)
        with open(SUMT, 'x') as f: json.dump(out, f, indent=1, default=float)
        print(json.dumps({v: {k: (x.get('verdict') if isinstance(x, dict) else x) for k, x in d.items()} for v, d in out.items()}, indent=1, default=float))
