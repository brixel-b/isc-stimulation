"""INV1 (inversion 1, pre-registered in the Docs log on 7 Dec 2026): forward model, data vector and objective.

Base network: v11 (BC tunnel, TUN_BUF 1.5 m, M14_SHIFT / H / LINE from out/concept_campaign/v11_calibration.json), realisation SEED.
Unknowns are log10 multipliers relative to v11 on groups of sub-cells (elements), applied to transmissivity (aperture^3) and,
independently, to storage (computed from the unmodified aperture):
    E0-E5 shear-zone cores S1.0 S1.1 S1.2 S1.3 S3.1 S3.2 | E6 S1 damage zone | E7 S3 damage zone | E8 interval fractures
plus (stage 1 only) a tunnel-skin multiplier on the transmissivity of segments touching the drained tunnel nodes.
Background fractures and the borehole segments stay at v11.

Data per stage (pre = stage 1, post = stage 2), field test design (rates, durations, fit windows):
    log10 T_app and log10 S_app of the Theis fit (protocol v1.3 fit_curve, n = 2) between the FIELD ts and te of the pair
        (fixed windows: deliberate deviation from re-diagnosing each simulated curve, so the objective is smooth),
        for the pairs with a field Theis fit in that campaign;
    log10 (dp at the field te / Q) for all 36 pairs.
Noise: sigma_data = field Theis CI95(log D)/1.96 (floor 0.05) for log T and log S; 0.5 kPa on dp (in log units).
Objective weights: sigma_total = sqrt(sigma_data^2 + 0.1^2) (model-error floor). Prior: N(0, 1) on every log multiplier."""
import pathlib as _pl, os, sys, json
_HERE = _pl.Path(__file__).resolve().parent; _ROOT = _HERE.parents[1]
import numpy as np, pandas as pd

ELEM = ['S1.0', 'S1.1', 'S1.2', 'S1.3', 'S3.1', 'S3.2', 'dmg_S1', 'dmg_S3', 'interval']
NE = len(ELEM)
NAMES1 = [f'logT_{e}' for e in ELEM] + [f'logS_{e}' for e in ELEM] + ['logT_tunnel']
NAMES2 = [f'dlogT_{e}' for e in ELEM] + [f'dlogS_{e}' for e in ELEM]
SIG_FLOOR_MODEL = 0.1; SIG_MIN_THEIS = 0.05; DP_NOISE_KPA = 0.5; DP_MIN_KPA = 0.03; PRIOR_SD = 1.0; FAIL_RESID_LOG = 2.0


def configure():
    """v11 environment (must run before sitesec is imported)."""
    C = json.load(open(_HERE / 'v9_best_config.json')); cal = json.load(open(os.environ.get('CAL_FILE', str(_HERE / 'out' / 'concept_campaign' / 'v11_calibration.json'))))   # 12 Dec: CAL_FILE
    os.environ.update({**C['network_env'], 'BC': 'tunnel', 'TUN_BUF': '1.5', 'M14_SHIFT': str(cal['M14_SHIFT']), 'RATE_FAC': str(20 / cal['H']),
                       'LINE': str(cal['LINE']), 'SAVE_CURVES': '0', 'TAG': '_inv1', 'OMP_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'})
    if os.environ.get('ENV_OVERRIDE'): os.environ.update(json.loads(os.environ['ENV_OVERRIDE']))   # 12 Dec (v13): e.g. {"SITE_DX": "0.25", "TUN_SKIN": "-2"}
    return cal


class Forward:
    def __init__(self, seed):
        self.cal = configure()
        if str(_HERE) not in sys.path: sys.path.insert(0, str(_HERE))
        import importlib; Z = importlib.import_module(os.environ.get('SITESEC', 'sitesec'))   # 12 Dec: SITESEC=sitesec_v13 for M14_EPS_LAMBDA
        import proto_domain as PD, concept_campaign as cc
        from dfnhm.mechanics import barton_bandis
        from dfnhm.model import LinearTransient, fast_crosshole, decade_grid
        from scipy.spatial import cKDTree
        self.Z, self.PD, self.cc, self.LT, self.fxh, self.grid = Z, PD, cc, LinearTransient, fast_crosshole, decade_grid
        S = Z.setup(seed); u = S['sub']; m = S['model']; net = m.net; self.S, self.u, self.m = S, u, m
        nb = ~u['bh']; core = u['core'] & nb
        # element of every sub-cell (-1 = fixed at v11: background, borehole)
        el = np.full(len(u['sid']), -1)
        el[core] = u['zone'][core]
        dmg = S['fz'][u['sid']] & ~u['core'] & nb
        _, ix = cKDTree(u['mid'][core]).query(u['mid'][dmg]); fam = u['zone'][core][ix]
        el[np.where(dmg)[0]] = np.where(fam <= 3, 6, 7)
        R_INT = float(os.environ.get('R_INT', 2.0)); iv = np.zeros(len(el), bool)
        for k in Z.IVS:
            nd = net.wells[k]; fids = np.unique(net.seg_fid[(net.seg_i == nd) | (net.seg_j == nd)])
            iv |= np.isin(u['fid'], fids) & (u['dist'][k] <= R_INT) & nb
        el[iv] = 8; self.el = el
        self.len_share = {ELEM[e]: float(u['l'][el == e].sum() / u['l'][nb].sum()) for e in range(NE)}
        self.len_share['fixed_background'] = float(u['l'][(el == -1) & nb].sum() / u['l'][nb].sum())
        b, comp = barton_bandis(S['bz'], u['sn'], m.mech); b = np.where(u['bh'], S['B_BH'], b); comp = np.where(u['bh'], 0.0, comp)
        self.b0, self.st0 = b, comp + b * m.fluid.c_w
        dr = np.asarray(S['drained']); self.tun_seg = np.isin(net.seg_i, dr) | np.isin(net.seg_j, dr)
        F = pd.read_csv(_ROOT / 'data' / 'cri_paired_D_v12.csv'); self.F = F
        self.pairs = list(zip(F.source, F.obs)); self.H = float(self.cal['H'])
        self.src = {s: (float(g.Qpre.iloc[0]), float(g.Qpost.iloc[0]), float(g.window_s.max())) for s, g in Z.LINKS.groupby('source')}
        self.win = {(r.source, r.obs): float(r.window_s) for r in Z.LINKS.itertuples()}

    def properties(self, mT, mS, tun):
        """segment aperture and storage for element log multipliers mT, mS (length NE) and tunnel skin log multiplier."""
        u, m = self.u, self.m; e = self.el; fT = np.ones(len(e)); fS = np.ones(len(e)); k = e >= 0
        fT[k] = 10.0 ** np.asarray(mT)[e[k]]; fS[k] = 10.0 ** np.asarray(mS)[e[k]]
        ls = m.net.seg_len; n = len(ls); b = self.b0 * fT ** (1 / 3)
        bseg = (np.bincount(u['sid'], u['l'] * b ** -3.0, n) / ls) ** (-1 / 3)
        bseg = np.where(self.tun_seg, bseg * 10.0 ** (tun / 3), bseg)
        sseg = np.bincount(u['sid'], u['l'] * self.st0 * fS, n) / ls + self.S['s_m']
        return bseg, sseg

    def simulate(self, mT, mS, tun, post, pairs=None):
        """field-design tests -> {pair: (t [s], dp [kPa], Q [m3/s per m], r [m])}"""
        PD, Z, net = self.PD, self.Z, self.m.net; pairs = pairs or self.pairs
        b, s = self.properties(mT, mS, tun); sol = self.LT(self.m, b=b, s=s); out = {}
        for src in sorted({p[0] for p in pairs}):
            q0, q1, dur = self.src[src]; Q = PD.FAC * (q1 if post else q0) * PD.MLMIN / self.cc.H
            obs = [o for (s_, o) in pairs if s_ == src]; t = np.asarray(self.grid(1.0, dur, 12))
            xh = self.fxh(self.m, src, obs, Q, t, sol); P = net.nodes[net.wells[src]]
            for o in obs: out[(src, o)] = (t, np.asarray(xh['dp_obs'][o]) / 1e3, Q, float(np.hypot(*(net.nodes[net.wells[o]] - P))))
        return out


def features(sim, F, post, H, rho_g):
    """data features of simulated curves (fixed field windows) -> dict pair -> dict(logT, logS, logdp)"""
    from dfnhm import derivfit as DF
    ts_c, te_c = ('ts_post', 'te_post') if post else ('ts_pre', 'te_pre'); out = {}
    for r in F.itertuples():
        p = (r.source, r.obs)
        if p not in sim: continue
        t, dp, Q, rr = sim[p]; ts, te = float(getattr(r, ts_c)), float(getattr(r, te_c))
        pos = t > 0; dp_end = float(np.interp(np.log(te), np.log(t[pos]), dp[pos]));   # grid starts at t = 0
        f = dict(logdp=np.log10(max(dp_end, DP_MIN_KPA) / (Q * H)), dp_end=dp_end)
        if os.environ.get('FEAT_GRID', 'bins') == 'fixed':   # 12 Dec (NUM1c): curve evaluated at fixed log-time points (NBIN per decade,
            from scipy.interpolate import PchipInterpolator    # bin centres), PCHIP in log t, independent of the solver's time steps
            k0, k1 = 0, int(np.floor(np.log10(te) * DF.NBIN)); tb = 10 ** ((np.arange(k0, k1 + 1) + 0.5) / DF.NBIN); tb = tb[(tb >= 1.0) & (tb <= te)]
            pb = PchipInterpolator(np.log(t[pos]), dp[pos])(np.log(tb))
        else:
            tb, pb = DF.logbin(t, dp, 1.0, te * (1 + 1e-9), model_grid=True)
        th = DF.fit_curve(tb, pb, ts, te, rr, False) if np.sum((tb >= ts) & (tb <= te) & (pb > 0)) >= 6 else None
        if th is not None:
            T = Q * rho_g / (4 * np.pi * th['C_kPa'] * 1e3) * H; S = T / (th['D'])
            f.update(logT=float(np.log10(T)), logS=float(np.log10(S)))
        else: f.update(logT=np.nan, logS=np.nan)
        out[p] = f
    return out


def data_layout(F, post, pairs_fit):
    """rows of the data vector: (pair, kind) with sigma_data; Theis rows only where the field has a Theis fit in that campaign"""
    rows = []; Tc, ci = ('T1', 'theis_ci_post') if post else ('T0', 'theis_ci_pre')
    for r in F.itertuples():
        p = (r.source, r.obs)
        if p not in pairs_fit: continue
        if np.isfinite(getattr(r, Tc)):
            sd = max(float(getattr(r, ci)) / 1.96, SIG_MIN_THEIS) if np.isfinite(getattr(r, ci)) else SIG_MIN_THEIS
            rows += [(p, 'logT', sd), (p, 'logS', sd)]
        rows.append((p, 'logdp', None))
    return rows


def residuals(feat, obs, rows):
    """whitened data residuals (sigma_total). obs: dict (pair, kind) -> (value, sigma_data)"""
    r = []
    for p, k, _ in rows:
        y, sd = obs[(p, k)]; v = feat[p][k]
        st = np.hypot(sd, SIG_FLOOR_MODEL)
        r.append((v - y) / st if np.isfinite(v) else FAIL_RESID_LOG / st)
    return np.asarray(r)


def dp_sigma_log(dp_kpa):
    return DP_NOISE_KPA / (np.log(10) * max(dp_kpa, DP_MIN_KPA))
