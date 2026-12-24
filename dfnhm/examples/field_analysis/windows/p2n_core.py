"""Step 2 (P2N) core: forward model and objective (p2n_prereg.md, tag p2n-prereg-20261222, approved by Bernard 22 Dec 23:12).
Forward model = inv1_core.Forward with the Phase 2b environment of p2_mb.py (M-B) or p2_v15.py (v15), with ONE change: the boundary.
inv1_core.configure() hard-wires BC=tunnel; here it is wrapped so that BC=edge (fixed pressure on the domain edge) and SITE_L (80 m, or
160 m if the boundary check fails, by amendment of the run only). The tunnel multiplier is removed (18 unknowns: log T and log S of
the 9 elements); with BC=edge no segment touches drained tunnel nodes, so the tunnel term is inert and fixed at 0.
Pairs, rates and durations: the FLD3 amendment-1 pairs (out/fld3_a1/pairs.csv), pre-stimulation rate and t* per source.
Features: windows_lib.process / fit (exact copies of windows.py) on the simulated record resampled to 1 Hz, the field noise sigma_pre
setting the onset threshold; Theis log T, log S in the FIELD window of each pair (field onset .. field window end).
Residuals: (model - field) / 0.35 for log onset, log T, log S; a missing model onset or Theis fit costs a fixed 1 log."""
import os, sys, json, numpy as np, pandas as pd
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); WD = os.path.dirname(os.path.abspath(__file__))
for p in (EX, WD, os.path.dirname(EX)): sys.path.insert(0, p) if p not in sys.path else None
SIG = 0.35; PEN = 1.0; NE = 9; MLMIN = 1e-6 / 60.0
ENV = dict(
    mb=dict(SITESEC='sitesec_v15', GEN='v13', SEALED_IMP='0', IV_COND='shifted', IV_NEAREST='1', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed',
            ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'})),
    v15=dict(SITESEC='sitesec_v15', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'})),
    # v16u8 (23 Dec 2026, p2n_v16u8_prereg.md): v15 generator (log-based orientation), sealed fractures carry flow, damage-zone lmax 8 m,
    # upper-bound intensity (whole logged in-section P21 in fractures >= lmin); transmissivity, boundary and procedure as M-B
    v16u8=dict(SITESEC='sitesec_v15', GEN='v15', SEALED_IMP='0', DZ_LMAX='8', V15_BG_P21='0.818', V15_DZ_PEAK_S1='1.723', V15_DZ_PEAK_S3='2.757',
               IV_COND='shifted', IV_NEAREST='1', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', ENV_OVERRIDE=json.dumps({'SITE_DX': '0.25'})))

def setup_env(model, cal, site_l=80):
    """model: mb | v15; cal: dict(M14_SHIFT, H, LINE). Must run before inv1_core / sitesec are imported in this process."""
    os.environ.update(ENV[model]); os.environ.update({k[4:]: v for k, v in os.environ.items() if k.startswith('OVR_')});   # 24 Dec: OVR_<NAME> overrides an ENV value (descriptive tests)
    fn = os.path.join(os.environ.get('P2N_TMP', '/tmp'), f'p2n_cal_{os.getpid()}.json')
    json.dump(dict(M14_SHIFT=float(cal['M14_SHIFT']), H=float(cal['H']), LINE=int(cal['LINE'])), open(fn, 'w')); os.environ['CAL_FILE'] = fn
    os.environ['P2N_SITE_L'] = str(site_l)
    os.chdir(EX); import inv1_core as I
    _orig = I.configure
    def configure_edge():
        c = _orig(); os.environ['BC'] = os.environ.get('P2N_BC', 'edge');   # P2N_BC (23 Dec, descriptive edge tests): edge | faultnoflow | noflow
        os.environ['SITE_L'] = os.environ['P2N_SITE_L']; return c
    I.configure = configure_edge
    return I

P = pd.read_csv(os.path.join(EX, 'out', 'fld3_a1', 'pairs.csv'))
TG = pd.read_csv(os.path.join(EX, 'out', 'windows', 'targets.csv'))
WP = pd.read_csv(os.path.join(EX, 'out', 'windows', 'pairs.csv'))

class Model:
    def __init__(self, I, seed):
        import windows_lib as WL
        self.WL = WL; self.fw = I.Forward(seed); net = self.fw.m.net; W = net.wells
        if os.environ.get('P2N_BC', 'edge') == 'edge': assert len(self.fw.S['drained'] if self.fw.S['drained'] is not None else []) == 0, 'BC is not edge'
        d = P[P.pre_3.isin(['RESPONDS', 'NO RESPONSE'])]
        self.pairs = [(s, o) for s, o in zip(d.source, d.obs) if s in W and o in W]
        self.missing = sorted({f'{s}>{o}' for s, o in zip(d.source, d.obs)} - {f'{s}>{o}' for s, o in self.pairs})
        g = P.groupby('source'); self.fw.src = {s: (float(x.Qpre.iloc[0]), float(x.Qpost.iloc[0]), float(x.tstar.max())) for s, x in g}
        self.q = {s: v[0] for s, v in self.fw.src.items()}
        self.sig = {(r.source, r.obs): float(r.pre_sigma) for r in P.itertuples()}
        self.r = {(r.source, r.obs): float(r.r) for r in WP.itertuples()}
        self.win = {(r.source, r.obs): (float(r.ton_pre), float(r.tend_pre)) for r in WP.itertuples() if np.isfinite(r.ton_pre)}

    def features(self, x):
        """x: 18 log multipliers (9 T, 9 S) -> {pair: dict(resp, log_ton, logT, logS, boundary_before_field_end)}"""
        x = np.asarray(x, float); sim = self.fw.simulate(x[:NE], x[NE:2 * NE], 0.0, False, self.pairs); out = {}
        for p, (t, dp, Q, rr) in sim.items():
            q0 = self.q[p[0]]; tst = self.fw.src[p[0]][2]; t1 = np.arange(0.0, np.floor(tst) + 1.0)
            x1 = np.interp(t1, np.r_[0.0, t[t > 0]], np.r_[0.0, dp[t > 0]])
            R = self.WL.process(t1, x1, q0, self.sig[p], tst); f = dict(resp=bool(np.isfinite(R['ton'])), log_ton=np.log10(R['ton']) if np.isfinite(R['ton']) else np.nan,
                                                                        logT=np.nan, logS=np.nan, bnd_early=False, up_early=False)
            if p in self.win:
                ts, te = self.win[p]
                if R['boundary'] and np.isfinite(R['tend']) and R['tend'] < te: f['bnd_early'] = True
                import edge_lib as EL; f['up_early'] = bool(EL.up_early(R['tb'], R['pb'], R['ton'], te))   # closed-edge check (23 Dec)
                th = self.WL.fit(R['tb'], R['pb'], ts, te, self.r[p], False)
                if th is not None:
                    T = self.WL.QM3 / (4 * np.pi * th['C_kPa'] * 1000 / 9810.0); S = 4 * T * th['tc'] / self.r[p] ** 2
                    f.update(logT=float(np.log10(T)), logS=float(np.log10(S)))
            out[p] = f
        return out

def rows(heldout, avail):
    """data rows (pair, kind, field value) for the fitted (heldout=False) or held-out set; responding pairs present in the model
    (avail = Model.pairs; pairs whose interval is outside the 2D section, i.e. SBH4, are listed in Model.missing and not used)"""
    out = []; avail = set(avail)
    for r in TG.itertuples():
        p = (r.source, r.obs)
        if r.pre_class != 'RESPONDS' or bool(r.heldout) != heldout or p not in avail: continue
        if np.isfinite(r.ton): out.append((p, 'log_ton', float(np.log10(r.ton))))
        if np.isfinite(r.logT): out += [(p, 'logT', float(r.logT)), (p, 'logS', float(r.logS))]
    return out

def residuals(feat, rws):
    return np.array([((feat[p][k] - y) / SIG) if (p in feat and np.isfinite(feat[p][k])) else PEN / SIG for p, k, y in rws])

def kappa(feat, heldout=True):
    a, b = [], []
    for r in TG.itertuples():
        p = (r.source, r.obs)
        if bool(r.heldout) != heldout or r.pre_class not in ('RESPONDS', 'NO RESPONSE') or p not in feat: continue
        a.append(r.pre_class == 'RESPONDS'); b.append(feat[p]['resp'])
    a, b = np.array(a), np.array(b); n = len(a)
    if n == 0: return np.nan
    po = np.mean(a == b); pe = np.mean(a) * np.mean(b) + np.mean(~a) * np.mean(~b)
    return float((po - pe) / (1 - pe)) if pe < 1 else np.nan
