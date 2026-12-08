"""TQ1: tunnel-inflow validation of the INV1 states (pre-registered 8 Dec 2026 ~18:45, Docs log; written and committed before any model
prediction was computed. The field records were seen as Bernard's figure fig_tunnel_inflow_pre&postHS.png before this definition).

Field data (OneDrive, Analyses/11 AU_Tunnel, files auQ_{pre,post}HS_{fs,xw}_cri_{inj1p1,inj1p4,inj2p4}.txt; copies in data/tunnelQ/):
    AU-tunnel inflow change dQ_tun(t) [mL/min] (column Qml_filtNorm, t = dT [min] since test start) during the constant-rate tests from
    INJ1.P1, INJ1.P4 and INJ2.P4, pre (Jan 2017) and post (Mar 2017) stimulation.
Metric: capture fraction c = dQ_tun(t_c) / Q_inj, t_c = 200 min for every test (mean of the record within +-5 min), common to all six tests
    and before the end of the shortest one (inj1p4, about 202-225 min). Q_inj = the rates used by INV1 (Forward.src).
    Change per source: Delta = log10(c_post / c_pre).
Model: per realisation (the 14 INV1 used), the same tests (rates, durations) on three states: PRE (stage-1 best, pre design), POST (stage 1 +
    stage 2 best, post design) and NO-CHANGE (stage-1 best, post design). Model tunnel inflow = flow into the drained tunnel nodes (all fixed
    nodes of the model are tunnel nodes); c_model = that flow / Q at t_c (dimensionless, so the 2D thickness scaling cancels). Ensemble median.
Tests:
  T1 direction: INV1 (POST vs PRE) has the same sign of Delta as the field for all 3 sources -> PASS (2/3 -> PARTIAL).
  T2 skill: E = sum over sources |Delta_model - Delta_field|; INV1 BETTER than NO-CHANGE (NO-CHANGE vs PRE) if E_INV1 < E_NOCHANGE.
     This is the held-out test of the stage-2 changes.
  T3 ranking: does INV1 put the largest Delta on the same source as the field? (descriptive)
  T4 magnitude (descriptive): log10(c_model / c_field) for PRE; the bucket may collect only part of the tunnel inflow, so magnitudes are weak
     evidence and changes (T1, T2) are primary.
  python tunnel_capture_v1.py -> figures_out/tq1_summary[_k].json and tq1_capture[_k].png/.pdf"""
import os, sys, csv, glob, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
FIG = os.path.join(HERE, 'figures_out'); DATA = os.path.join(HERE, '..', '..', 'data', 'tunnelQ'); TC_MIN = 200.0
SRC = {'inj1p1': ('fs', 'INJ1.P1'), 'inj1p4': ('xw', 'INJ1.P4'), 'inj2p4': ('fs', 'INJ2.P4')}


def field():
    out = {}
    for s, (kind, _) in SRC.items():
        for camp in ('pre', 'post'):
            R = list(csv.DictReader(open(os.path.join(DATA, f'auQ_{camp}HS_{kind}_cri_{s}.txt')), delimiter='\t'))
            t = np.array([float(r['dT']) for r in R]); q = np.array([float(r['Qml_filtNorm']) for r in R]); m = np.abs(t - TC_MIN) <= 5
            out[(s, camp)] = float(q[m].mean())
    return out


def model(seed):
    import inv1_core as I
    S = os.path.join(HERE, 'out', 'inv1_field')
    best = lambda pre: min((json.load(open(f)) for f in glob.glob(os.path.join(S, pre + '_*.json'))), key=lambda r: r['cost'])
    x1, x2 = np.array(best(f'main1_r{seed}')['x']), np.array(best(f'main2_r{seed}')['x']); ne = I.NE
    fw = I.Forward(seed); net = fw.m.net; from dfnhm.flow import L_MIN; res = {}
    for state in ('pre', 'post', 'nochange'):
        mT, mS = x1[:ne].copy(), x1[ne:2 * ne].copy()
        if state == 'post': mT += x2[:ne]; mS += x2[ne:2 * ne]
        post_design = state != 'pre'; b, s_ = fw.properties(mT, mS, x1[2 * ne]); sol = fw.LT(fw.m, b=b, s=s_)
        cond = (b ** 3 / (12 * fw.m.fluid.mu)) / np.maximum(net.seg_len, L_MIN); fi = np.array([sol.pos.get(k, -1) for k in net.seg_i]); fj = np.array([sol.pos.get(k, -1) for k in net.seg_j])
        edge = (fi >= 0) != (fj >= 0); free_end = np.where(fi >= 0, fi, fj)[edge]; ce = cond[edge]
        for src in SRC:
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post_design else q0) * fw.PD.MLMIN / fw.cc.H
            t = np.asarray(fw.grid(1.0, max(dur, TC_MIN * 60 * 1.01), 12)); x = np.zeros(len(sol.free)); qv = np.zeros(len(sol.free)); qv[sol.pos[net.wells[src]]] = Q; flux = [0.0]
            for k in range(1, len(t)):
                dt = t[k] - t[k - 1]; x = sol.solve(dt, sol.Cf / dt * x + qv); flux.append(float(np.sum(ce * x[free_end])))
            f = np.interp(np.log(TC_MIN * 60), np.log(t[1:]), np.array(flux[1:])); res[f'{src}|{state}'] = float(f / Q)
    return res


if __name__ == '__main__':
    used = json.load(open(os.path.join(FIG, 'inv1_field_summary_3.json')))['G1']['used']
    Fq = field(); Qr = {}
    import inv1_core as I; fw0 = I.Forward(used[0])
    for s in SRC: Qr[s] = (fw0.src[s][0], fw0.src[s][1])
    cf = {s: (Fq[(s, 'pre')] / Qr[s][0], Fq[(s, 'post')] / Qr[s][1]) for s in SRC}
    M = {seed: model(seed) for seed in used}
    med = lambda k: float(np.median([M[x][k] for x in used]))
    out = dict(t_c_min=TC_MIN, field=dict(dQ_ml_min={f'{s}|{c}': Fq[(s, c)] for s in SRC for c in ('pre', 'post')}, rate_ml_min=Qr,
                                           capture={s: dict(pre=cf[s][0], post=cf[s][1]) for s in SRC}), per_realisation=M)
    D = {}
    for s in SRC:
        fpre, fpost = cf[s]; dF = float(np.log10(fpost / fpre)) if fpre > 0 and fpost > 0 else float('nan')
        mpre, mpost, mnc = med(f'{s}|pre'), med(f'{s}|post'), med(f'{s}|nochange')
        D[s] = dict(field_delta=dF, inv1_delta=float(np.log10(mpost / mpre)), nochange_delta=float(np.log10(mnc / mpre)),
                    model_capture_pre=mpre, model_capture_post=mpost, model_capture_nochange=mnc,
                    T4_log_model_over_field_pre=float(np.log10(mpre / fpre)) if fpre > 0 else float('nan'))
    out['per_source'] = D
    ok = [s for s in SRC if np.isfinite(D[s]['field_delta'])]
    agree = sum(np.sign(D[s]['inv1_delta']) == np.sign(D[s]['field_delta']) for s in ok)
    out['T1'] = dict(n=len(ok), agree=int(agree), verdict='PASS' if agree == len(ok) == 3 else ('PARTIAL' if agree >= 2 else 'FAIL'))
    Ei = sum(abs(D[s]['inv1_delta'] - D[s]['field_delta']) for s in ok); En = sum(abs(D[s]['nochange_delta'] - D[s]['field_delta']) for s in ok)
    out['T2'] = dict(E_inv1=float(Ei), E_nochange=float(En), verdict='INV1 BETTER' if Ei < En else 'NO-CHANGE BETTER OR EQUAL')
    out['T3'] = dict(field_largest=max(ok, key=lambda s: D[s]['field_delta']), inv1_largest=max(ok, key=lambda s: D[s]['inv1_delta']))
    stem = os.path.join(FIG, 'tq1_summary'); k = 1
    while os.path.exists(stem + '.json'): stem = os.path.join(FIG, f'tq1_summary_{k}'); k += 1
    json.dump(out, open(stem + '.json', 'w'), indent=1)
    print(json.dumps({k: out[k] for k in ('field', 'per_source', 'T1', 'T2', 'T3')}, indent=1)); print('written', stem)
