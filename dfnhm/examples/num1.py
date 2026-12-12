"""NUM1: numerical convergence of the cross-hole forward model (time step, mesh, conductance floor) with mass balance.
Pre-registered 12 Dec 2026 before any NUM1 output, following the audit proposal logged 11 Dec ("12/24/48 steps per decade; 0.5 vs 0.25 m
segments; 1 cm vs 1 mm floor; accept if delta < 0.02 log") and Bernard's go-ahead for the numerics work (12 Dec 12:27).

Networks: 27, 36, 46. States: PRE = INV1 stage-1 fit x1; POST = x1 + INV1 stage-2 best fit x2 (adjoint_loc_v1.load_state), as INV1.
Forward: inv1_core.Forward.simulate (36 field pairs, 7 sources), features() -> logdp, logT, logS per pair; change = POST - PRE.
Variants (each in its own process; environment set before import):
  V0 base     DT 12/decade, SITE_DX 0.5 m, DFN_LMIN 0.01 m (the v11/INV1 settings)
  V1 dt24     DT 24            V2 dt48   DT 48
  V3 dx025    SITE_DX 0.25 m   V4 lmin1mm  DFN_LMIN 0.001 m
  V5 dx025_dt48                V6 lmin1mm_dt48
  (time steps: Forward.grid is replaced by decade_grid(a, b, n) with n = DT; the mesh variant rebuilds the network, so element
   assignment follows the new sub-cells.)
Also reported: max transient mass error per variant.
Measure: |feature(variant) - feature(V0)| over all pairs, both states, and for the change; rows where either fit is NaN are counted
separately (n_status_mismatch).
Readings (pre-registered):
  - axis converged if, for its finest single-axis variant (time V2, mesh V3, floor V4), the 95th percentile of |delta| is <= 0.02 log
    for each of logdp, logT, logS and for each change (dlogdp, dlogT, dlogS), and n_status_mismatch == 0.
  - NUM1 PASS if all three axes converge; otherwise FAIL naming the axis (then: fix that discretisation and rerun CH1c before step 2).
  - QC gate: every simulated source in every variant has transient relative mass-balance error <= 1e-6 (dfnhm.qc.transient_qc);
    any failure stops the run.
Also reported (descriptive): max |delta|, medians, V5/V6 combined variants, run times.

AMENDMENT 1 (12 Dec 12:42, approved by Bernard, before any NUM1 delta was computed): the run stopped at the QC gate on V0_base r46
(inj2p4 pre, mass error 1.08e-6 > 1e-6). Diagnosis: float64 linear-residual floor (~1e-6 of rhs), not a model error. Transient
mass-balance threshold raised to 1e-5 (dfnhm/qc.py TOL_MASS); the run resumes, keeping the two completed outputs (V0_base r27, r36,
which passed the stricter gate). All readings unchanged.

  python num1.py run    -> out/num1/{variant}_r{seed}.json   (refuses to overwrite)
  python num1.py        -> figures_out/num1_summary.json     (refuses to overwrite)"""
import os, sys, json, subprocess, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
OUT, SUM = os.path.join(HERE, 'out', 'num1'), 'figures_out/num1_summary.json'
SEEDS = [27, 36, 46]
VAR = dict(V0_base=dict(), V1_dt24=dict(DT='24'), V2_dt48=dict(DT='48'), V3_dx025=dict(SITE_DX='0.25'), V4_lmin1mm=dict(DFN_LMIN='0.001'),
           V5_dx025_dt48=dict(SITE_DX='0.25', DT='48'), V6_lmin1mm_dt48=dict(DFN_LMIN='0.001', DT='48'))
FEAT = ('logdp', 'logT', 'logS'); TOL = 0.02


def child(var, seed):
    """runs inside a fresh process with the variant's environment"""
    sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
    import inv1_core as I
    if 'SITE_DX' in VAR[var]:                                                  # configure() (called again in Forward) sets SITE_DX 0.5
        _cfg = I.configure; I.configure = lambda: (_cfg(), os.environ.update(SITE_DX=VAR[var]['SITE_DX']))[0]
    from adjoint_loc_v1 import load_state
    from dfnhm.model import decade_grid
    from dfnhm import qc, flow
    t0 = time.time(); fw = I.Forward(seed); n = int(VAR[var].get('DT', 12)); fw.grid = lambda a, b, _n=12: decade_grid(a, b, n)
    x1, x2 = load_state(seed); NE = I.NE; net = fw.m.net; res = dict(var=var, seed=seed, settings=qc.settings(), n_nodes=len(net.nodes),
                                                                      n_seg=len(net.seg_len), L_MIN=flow.L_MIN, DT=n, feat={}, qc=[])
    for post, mT, mS in ((False, x1[:NE], x1[NE:2 * NE]), (True, x1[:NE] + x2[:NE], x1[NE:2 * NE] + x2[NE:2 * NE])):
        sim = fw.simulate(mT, mS, x1[2 * NE], post); F = I.features(sim, fw.F, post, fw.H, fw.m.fluid.rho_g)
        res['feat']['POST' if post else 'PRE'] = {f'{s}|{o}': v for (s, o), v in F.items()}
        b, s_ = fw.properties(mT, mS, x1[2 * NE]); sol = fw.LT(fw.m, b=b, s=s_)
        for src in sorted({p[0] for p in fw.pairs}):
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
            r = qc.transient_qc(sol, np.asarray(fw.grid(1.0, dur, 12)), {net.wells[src]: Q}); r.update(src=src, post=post); res['qc'].append(r)
    qc.gate(*res['qc']); res['minutes'] = (time.time() - t0) / 60
    return res


def run():
    os.makedirs(OUT, exist_ok=True)
    for var in VAR:
        for sd in SEEDS:
            fn = os.path.join(OUT, f'{var}_r{sd}.json')
            if os.path.exists(fn): print('kept', var, sd); continue      # amendment 1: resume
            env = {**os.environ, **{k: v for k, v in VAR[var].items() if k in ('DFN_LMIN', 'DT_PER_DEC')}}
            subprocess.run([sys.executable, __file__, 'child', var, str(sd), fn], check=True, env=env); print(var, sd, flush=True)


def summary():
    assert not os.path.exists(SUM), SUM
    R = {(v, s): json.load(open(os.path.join(OUT, f'{v}_r{s}.json'))) for v in VAR for s in SEEDS}
    def deltas(v):
        d = {k: [] for k in FEAT + tuple('d' + f for f in FEAT)}; mism = 0
        for s in SEEDS:
            A, B = R[('V0_base', s)]['feat'], R[(v, s)]['feat']
            for pair in A['PRE']:
                for f in FEAT:
                    a0, a1, b0, b1 = A['PRE'][pair][f], A['POST'][pair][f], B['PRE'][pair][f], B['POST'][pair][f]
                    for x, y in ((a0, b0), (a1, b1)):
                        if np.isfinite(x) and np.isfinite(y): d[f].append(abs(y - x))
                        elif np.isfinite(x) != np.isfinite(y): mism += 1
                    if all(np.isfinite([a0, a1, b0, b1])): d['d' + f].append(abs((b1 - b0) - (a1 - a0)))
        return {k: dict(p95=float(np.percentile(v_, 95)), max=float(np.max(v_)), median=float(np.median(v_)), n=len(v_)) for k, v_ in d.items()}, mism
    out = dict(tol=TOL, variants={}, qc_max_mass_error=max(q['rel_mass_error'] for r in R.values() for q in r['qc']),
               minutes={v: float(np.mean([R[(v, s)]['minutes'] for s in SEEDS])) for v in VAR}, n_seg={v: R[(v, SEEDS[0])]['n_seg'] for v in VAR})
    for v in VAR:
        if v == 'V0_base': continue
        st, mm = deltas(v); out['variants'][v] = dict(stats=st, n_status_mismatch=mm, converged=bool(mm == 0 and all(x['p95'] <= TOL for x in st.values())))
    ax = dict(time='V2_dt48', mesh='V3_dx025', floor='V4_lmin1mm'); out['axes'] = {a: out['variants'][v]['converged'] for a, v in ax.items()}
    out['VERDICT'] = 'PASS' if all(out['axes'].values()) else 'FAIL: ' + ', '.join(a for a, ok in out['axes'].items() if not ok)
    json.dump(out, open(SUM, 'w'), indent=1); print(json.dumps(dict(VERDICT=out['VERDICT'], axes=out['axes'], qc=out['qc_max_mass_error'],
                                                                  p95={v: {k: round(x['p95'], 4) for k, x in d['stats'].items()} for v, d in out['variants'].items()},
                                                                  mism={v: d['n_status_mismatch'] for v, d in out['variants'].items()}), indent=1))


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == 'child':
        r = child(a[1], int(a[2])); assert not os.path.exists(a[3]); json.dump(r, open(a[3], 'w'))
    elif a and a[0] == 'run': run()
    else: summary()
