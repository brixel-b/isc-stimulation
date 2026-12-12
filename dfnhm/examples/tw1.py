"""TW1: does fitting full curves (pressure and derivative in the field windows) resolve more than fitting features (INV1: logT, logS, logdp)?
Linearised twin comparison. Pre-registered 12 Dec 2026 before any TW1 output (Bernard approved 16:25); runs after BC1 and uses BC1's
adopted boundary (figures_out/bc1_summary.json -> decision.ADOPT).

Model: v13 (sitesec_v13, M14_EPS_LAMBDA 0.5, SITE_DX 0.25, TIME_SCHEME trbdf2, FEAT_GRID fixed), v13 calibration (CAL_FILE), BC1 boundary.
Twins: networks 47 (the RML1 twin) and 27. Synthetic truth = the legacy INV1 fits of that network (x1 pre, x2 change): plausible values only.
Parameters: 19 pre (9 logT, 9 logS, tunnel) + 18 change (as INV1), prior N(0, PRIOR_SD = 1) on all, centred at the truth (linearised).
Jacobian: central differences, h = 0.05, at the truth (pre params affect PRE and POST; change params POST only).
Data and sigma:
  FEATURES  exactly INV1's rows (data_layout, field pairs): logT/logS where the field has a Theis fit (sd from the field CI, floor 0.05),
            logdp for all pairs (sd = dp_sigma_log at the truth dp); each combined with the model floor 0.1 (hypot), PRE and POST.
  CURVES    for every field pair and campaign with a finite field window [ts, te]: the curve at fixed log-time points (20 per decade)
            inside the window (t >= ts), log10 dp and log10 Bourdet derivative (L 0.2);
            (rows fixed at the truth: dp >= 10 x field sigma, and derivative > 0 for derivative rows)
            sd per point = hypot(sigma_kPa / (ln10 dp), 0.1) for dp, hypot(2 x that, 0.1) for the derivative; correlation along the curve
            handled by inflating all curve sd by sqrt(20/2) (each decade = 2 independent points); PRE and POST.
Outputs per twin and data type: posterior SD of the 18 change parameters (linearised, Cpost = (J'WJ + I)^-1), n resolved (SD <= 0.3, the
RML1 rule), SD of the best principal combination of the change block, median change SD.
Decision (pre-registered): CURVES are adopted for the refits if, on BOTH twins, they resolve >= 2 more change elements than FEATURES or
reduce the median change SD by >= 30 %. Otherwise FEATURES stay. Caveat: linearised resolution is optimistic for both (RML1 Jacobian
check worst 0.32); the comparison is relative.
  python tw1.py run   -> out/tw1/J_{type}_r{seed}.npz, figures_out/tw1_summary.json"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..'))
OUT, SUM, H_FD, TWINS = 'out/tw1', 'figures_out/tw1_summary.json', 0.05, [47, 27]
BCMAP = dict(B0_base={}, B1_buf05=dict(TUN_BUF='0.5'), B2_buf30=dict(TUN_BUF='3.0'), B3_skin1=dict(TUN_SKIN='-1'), B4_skin2=dict(TUN_SKIN='-2'),
             B5_skin3=dict(TUN_SKIN='-3'), B6_edge=dict(BC='edge'))


def env():
    ad = json.load(open('figures_out/bc1_summary.json'))['decision']['ADOPT']
    os.environ.update(SITESEC='sitesec_v13', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', CAL_FILE='out/concept_campaign/v13_calibration.json',
                      ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25', **BCMAP[ad]}))
    return ad


def curve_rows(sim, F, post, sig):
    from dfnhm import derivfit as DF
    from scipy.interpolate import PchipInterpolator
    ts_c, te_c = ('ts_post', 'te_post') if post else ('ts_pre', 'te_pre'); y, s, ok = [], [], []
    for r in F.itertuples():
        p = (r.source, r.obs)
        if p not in sim or not (np.isfinite(getattr(r, ts_c)) and np.isfinite(getattr(r, te_c))): continue
        t, dp, Q, _ = sim[p]; ts, te = float(getattr(r, ts_c)), float(getattr(r, te_c)); pos = t > 0
        q = 10 ** ((np.arange(0, int(np.floor(np.log10(te) * DF.NBIN)) + 1) + 0.5) / DF.NBIN); q = q[(q >= 1) & (q <= te)]
        pv = PchipInterpolator(np.log(t[pos]), dp[pos])(np.log(q)); td, dd = DF.bourdet(q, np.maximum(pv, 1e-12)); dd = np.interp(np.log(q), np.log(td), dd) if len(td) else np.full(len(q), np.nan)
        sg = sig.get((r.source, r.obs, 'post' if post else 'pre'), 0.03); inf = np.sqrt(DF.NBIN / 2)
        for k in range(len(q)):
            if q[k] < ts: continue
            y.append(np.log10(max(pv[k], 1e-12))); s.append(inf * np.hypot(sg / (np.log(10) * max(pv[k], 1e-12)), 0.1)); ok.append(pv[k] >= 10 * sg)
            y.append(np.log10(max(dd[k], 1e-12))); s.append(inf * np.hypot(2 * sg / (np.log(10) * max(pv[k], 1e-12)), 0.1)); ok.append(pv[k] >= 10 * sg and dd[k] > 0)
    return np.array(y), np.array(s), np.array(ok, bool)


def feature_rows(fw, sim, post, I):
    feat = I.features(sim, fw.F, post, fw.H, fw.m.fluid.rho_g); rows = I.data_layout(fw.F, post, set(feat)); y, s = [], []
    for p, k, sd in rows:
        v = feat[p][k]; y.append(v if np.isfinite(v) else np.nan)
        sd = I.dp_sigma_log(feat[p]['dp_end']) if k == 'logdp' else sd; s.append(np.hypot(sd, I.SIG_FLOOR_MODEL))
    return np.array(y), np.array(s)


def run_twin(seed):
    import pandas as pd, inv1_core as I
    from adjoint_loc_v1 import load_state
    fw = I.Forward(seed); x1, x2 = load_state(seed); NE = I.NE; n1, n2 = len(x1), len(x2)
    SG = pd.read_csv('../../data/field_sigma_v13.csv').dropna(subset=['sigma']); sig = {(r.source, r.obs, r.campaign): float(r.sigma) for r in SG.itertuples()}
    def data(th):
        a, b = th[:n1], th[n1:]; pre = fw.simulate(a[:NE], a[NE:2 * NE], a[2 * NE], False)
        post = fw.simulate(a[:NE] + b[:NE], a[NE:2 * NE] + b[NE:], a[2 * NE], True)
        fy0, fs0 = feature_rows(fw, pre, False, I); fy1, fs1 = feature_rows(fw, post, True, I)
        cy0, cs0, co0 = curve_rows(pre, fw.F, False, sig); cy1, cs1, co1 = curve_rows(post, fw.F, True, sig)
        return dict(F=(np.r_[fy0, fy1], np.r_[fs0, fs1], np.isfinite(np.r_[fy0, fy1])), C=(np.r_[cy0, cy1], np.r_[cs0, cs1], np.r_[co0, co1]))
    th0 = np.r_[x1, x2]; d0 = data(th0); J = {k: np.zeros((len(d0[k][0]), len(th0))) for k in ('F', 'C')}
    for i in range(len(th0)):
        e = np.zeros(len(th0)); e[i] = H_FD; dp_, dm_ = data(th0 + e), data(th0 - e)
        for k in ('F', 'C'):
            if len(dp_[k][0]) != len(d0[k][0]) or len(dm_[k][0]) != len(d0[k][0]): raise RuntimeError(f'row count changed for param {i} ({k})')
            J[k][:, i] = (dp_[k][0] - dm_[k][0]) / (2 * H_FD)
        print(seed, i, flush=True)
    res = {}
    for k in ('F', 'C'):
        ok = np.all(np.isfinite(J[k]), 1) & d0[k][2]; Jw = J[k][ok] / d0[k][1][ok][:, None]
        Cp = np.linalg.inv(Jw.T @ Jw + np.eye(len(th0))); C2 = Cp[n1:, n1:]; sd = np.sqrt(np.diag(C2)); ev = np.linalg.eigvalsh(C2)
        res[k] = dict(n_rows=int(ok.sum()), change_sd=sd.tolist(), n_resolved=int((sd <= 0.3).sum()), median_change_sd=float(np.median(sd)),
                      best_combination_sd=float(np.sqrt(ev.min())), pre_sd=np.sqrt(np.diag(Cp[:n1, :n1])).tolist())
        np.savez(f'{OUT}/J_{k}_r{seed}.npz', J=J[k], y=d0[k][0], s=d0[k][1], ok=ok)
    return res


def main():
    assert not os.path.exists(SUM) and not os.path.exists(OUT); os.makedirs(OUT); ad = env()
    from multiprocessing import Pool
    with Pool(2) as p: R = dict(zip(TWINS, p.map(run_twin, TWINS)))
    better = {s: (R[s]['C']['n_resolved'] >= R[s]['F']['n_resolved'] + 2) or (R[s]['C']['median_change_sd'] <= 0.7 * R[s]['F']['median_change_sd']) for s in TWINS}
    out = dict(boundary=ad, twins={str(s): R[s] for s in TWINS}, curves_better=better, DECISION='CURVES' if all(better.values()) else 'FEATURES')
    json.dump(out, open(SUM, 'w'), indent=1)
    print(json.dumps(dict(DECISION=out['DECISION'], **{f'{s}_{k}': dict(n_rows=R[s][k]['n_rows'], n_res=R[s][k]['n_resolved'], med_sd=round(R[s][k]['median_change_sd'], 3),
          best_comb=round(R[s][k]['best_combination_sd'], 3)) for s in TWINS for k in ('F', 'C')}), indent=1))


if __name__ == '__main__':
    main()
