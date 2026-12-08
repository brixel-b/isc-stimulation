"""ADJ1: adjoint localisation of the cross-hole responses (pre-registered 8 Dec 2026 ~16:45, Docs log; definitions and decision rules
committed before any result was computed).

Model state per realisation (the 14 INV1 G1-passing realisations, inv1_field_summary_3.json 'used'):
    PRE  = INV1 stage-1 best (lowest-cost start) properties, pre-stimulation test design (rates, durations)
    POST = stage-1 best + stage-2 best changes, post-stimulation test design
Response of pair (source A, observer B): r = log10 dp_B(t_resp) on the field test design of that campaign, for
    t_resp = te (field window end; primary) and t_mid = sqrt(ts * te) (secondary, earlier time).
Sensitivities (exact discrete adjoint of dfnhm LinearTransient, implicit Euler on the forward model's own time grid):
    K_T[e] = d r / d log10 T_e   for every network segment e (transmissivity)
    K_S[e] = d r / d log10 s_e   for every network segment e (specific storage)
Element Jacobian (the linearised INV1 Jacobian of the logdp rows): J_T[pair, E] = sum_e K_T[e] * f_eE, f_eE = length fraction of
    segment e made of sub-cells of element E (E = the 9 INV1 elements; 'background' = the rest).
Metrics and decision rules:
  L1 separability of S3.1 and interval: cosine between the J_T columns of S3.1 and interval over the 36 pairs (t_resp = te),
     per realisation and state. Median |cos| >= 0.9 -> INSEPARABLE (test geometry cannot separate the two); <= 0.6 -> SEPARABLE; else PARTIAL.
     Reported for PRE (primary) and POST.
  L2 consistency with the field change (descriptive ranking): per element E, Spearman rho over the 36 pairs between the field
     Delta logdp (post minus pre, field_obs) and J_T[:, E] (PRE state); median over realisations. An element is CONSISTENT with a
     T increase if median rho >= 0.4.
  L3 channelisation: effective sampled length L_eff = (sum_e |K_T[e]|)^2 / sum_e (K_T[e]^2 / len_e) per pair; per realisation the median
     over pairs of log10(L_eff POST / L_eff PRE). CHANNELISED if the median over realisations < -0.05 and >= 80 % of realisations are < 0;
     BROADENED if the mirror conditions hold; else NO CLEAR CHANGE.
  L4 PRP diagnosis: element share w = sum_E |J_T[:, E]| / sum_e |K_T[e]| (PRE). If the median share of the 6 PRP-observed (held-out)
     pairs is lower than that of the other pairs by > 0.1 -> PRP pairs sample mainly fixed background.
Pairs whose simulated dp at t_resp is below the INV1 floor DP_MIN_KPA (0.03 kPa) have no defined sensitivity and are excluded
  (implementation detail fixed 8 Dec 16:55 during verification, before any result).
Verification before use (task 56): (a) r from this solver equals the INV1 forward feature logdp (|diff| < 1e-6) on realisation 27;
  (b) K_T and K_S agree with central finite differences (step 1e-4 in log10) for 10 random segments within 2 % (or abs 1e-6).
  python adjoint_loc_v1.py verify | run SEED [SEED ...] | evaluate   -> out/adj1/ (never overwritten), figures_out/adj1_*"""
import os, sys, json, glob, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
OUT = os.path.join(HERE, 'out', 'adj1'); FIG = os.path.join(HERE, 'figures_out'); LN10 = np.log(10)


def load_state(seed):
    import run_inv1_field as RF
    S = os.path.join(HERE, 'out', 'inv1_field')
    best = lambda pre: min((json.load(open(f)) for f in glob.glob(os.path.join(S, pre + '_*.json'))), key=lambda r: r['cost'])
    x1, x2 = np.array(best(f'main1_r{seed}')['x']), np.array(best(f'main2_r{seed}')['x']); return x1, x2


class Adjoint:
    def __init__(self, seed):
        import inv1_core as I
        self.I = I; self.fw = I.Forward(seed); self.seed = seed; fw = self.fw; net = fw.m.net
        self.ne = I.NE; u = fw.u; n = len(net.seg_len)
        # length fraction of each segment per element (sub-cells u map to segments via u['sid'])
        self.f = np.zeros((n, self.ne + 1))
        for e in range(-1, self.ne):
            k = fw.el == e; self.f[:, e if e >= 0 else self.ne] = np.bincount(u['sid'][k], u['l'][k], n)
        self.f /= np.maximum(self.f.sum(1, keepdims=True), 1e-300)

    def setup(self, state, x1, x2):
        I, fw, ne = self.I, self.fw, self.ne
        mT, mS, tun = x1[:ne].copy(), x1[ne:2 * ne].copy(), x1[2 * ne]
        if state == 'post': mT += x2[:ne]; mS += x2[ne:2 * ne]
        b, s = fw.properties(mT, mS, tun); self.b, self.s = b, s
        self.sol = fw.LT(fw.m, b=b, s=s); return self.sol

    def responses(self, state, pairs, t_resp_of):
        """dict pair -> dict(t_resp key -> (r, K_T, K_S))"""
        fw, sol = self.fw, self.sol; net = fw.m.net; PD = fw.PD; post = state == 'post'; out = {}
        mu = fw.m.fluid.mu; T = self.b ** 3 / (12 * mu); from dfnhm.flow import L_MIN
        cond = T / np.maximum(net.seg_len, L_MIN); i_, j_ = net.seg_i, net.seg_j
        fi = np.array([sol.pos.get(k, -1) for k in i_]); fj = np.array([sol.pos.get(k, -1) for k in j_])
        cseg = 0.5 * net.seg_len * self.s                                    # storage per segment end (nodal_sum halves)
        for src in sorted({p[0] for p in pairs}):
            q0, q1, dur = fw.src[src]; Q = PD.FAC * (q1 if post else q0) * PD.MLMIN / fw.cc.H
            t = np.asarray(fw.grid(1.0, dur, 12)); nfree = len(sol.free)
            qv = np.zeros(nfree); qv[sol.pos[net.wells[src]]] = Q
            X = np.zeros((len(t), nfree + 1))                                  # last column = fixed nodes (0)
            for k in range(1, len(t)):
                dt = t[k] - t[k - 1]; X[k, :nfree] = sol.solve(dt, sol.Cf / dt * X[k - 1, :nfree] + qv)
            for (s_, o) in [p for p in pairs if p[0] == src]:
                b = sol.pos[net.wells[o]]; out[(s_, o)] = {}
                for key, tr in t_resp_of((s_, o)).items():
                    lt = np.log(t[1:]); m = int(np.clip(np.searchsorted(lt, np.log(tr)), 1, len(lt) - 1)) + 1   # t[m-1] <= tr <= t[m]
                    w = (np.log(tr) - np.log(t[m - 1])) / (np.log(t[m]) - np.log(t[m - 1])); w = float(np.clip(w, 0, 1))
                    dp = (1 - w) * X[m - 1, b] + w * X[m, b]
                    if not dp > self.I.DP_MIN_KPA * 1e3:                       # no response (below the INV1 floor): sensitivity undefined
                        out[(s_, o)][key] = (np.nan, None, None); continue
                    r = np.log10(dp / 1e3)
                    g = {m - 1: (1 - w) / (dp * LN10), m: w / (dp * LN10)}        # dr/dx_k[b]
                    KT = np.zeros(len(cond)); KS = np.zeros(len(cond)); mu_next = np.zeros(nfree); dt_next = None
                    for k in range(m, 0, -1):
                        dt = t[k] - t[k - 1]; rhs = (sol.Cf / dt_next * mu_next) if dt_next else np.zeros(nfree)
                        if k in g: rhs = rhs.copy(); rhs[b] += g[k]
                        mu_k = sol.solve(dt, rhs); mua = np.append(mu_k, 0.0); xk = X[k]; xkm = X[k - 1]
                        KT -= LN10 * cond * (mua[fi] - mua[fj]) * (xk[fi] - xk[fj])
                        KS -= LN10 * cseg * (mua[fi] * (xk[fi] - xkm[fi]) + mua[fj] * (xk[fj] - xkm[fj])) / dt
                        mu_next, dt_next = mu_k, dt
                    if 0 in g: pass                                            # x_0 = 0 is fixed: no parameter dependence
                    out[(s_, o)][key] = (float(r), KT, KS)
        return out


def t_resp_factory(F, post):
    ts_c, te_c = ('ts_post', 'te_post') if post else ('ts_pre', 'te_pre'); W = {}
    for r in F.itertuples():
        te = float(getattr(r, te_c)); ts = float(getattr(r, ts_c)); W[(r.source, r.obs)] = dict(te=te, tmid=float(np.sqrt(ts * te)) if ts > 0 else te / 10)
    return lambda p: W[p]


def verify(seed=27):
    import inv1_core as I
    x1, x2 = load_state(seed); A = Adjoint(seed); res = {}
    for state in ('pre', 'post'):
        A.setup(state, x1, x2); post = state == 'post'; tr = t_resp_factory(A.fw.F, post)
        pairs = A.fw.pairs; R = A.responses(state, pairs, tr)
        ne = I.NE; mT, mS, tun = x1[:ne] + (x2[:ne] if post else 0), x1[ne:2 * ne] + (x2[ne:2 * ne] if post else 0), x1[2 * ne]
        feat = I.features(A.fw.simulate(mT, mS, tun, post), A.fw.F, post, A.fw.H, A.fw.m.fluid.rho_g)
        d = [abs(R[p]['te'][0] - np.log10(feat[p]['dp_end'])) for p in pairs if np.isfinite(R[p]['te'][0])]
        res[f'{state}_n_responding'] = len(d)
        res[f'{state}_resp_maxdiff'] = float(max(d))
    # finite differences on segments (pre state, 3 pairs)
    A.setup('pre', x1, x2); rng = np.random.default_rng(1); tr = t_resp_factory(A.fw.F, False)
    Rall = A.responses('pre', A.fw.pairs, tr); pairs = [q for q in A.fw.pairs if np.isfinite(Rall[q]['te'][0])][:3]; R0 = {q: Rall[q] for q in pairs}; tot = {p: np.abs(R0[p]['te'][1]) for p in pairs}
    p = pairs[0]; segs = np.r_[np.argsort(-tot[p])[:5], rng.choice(len(tot[p]), 5, replace=False)]; h = 1e-4; rows = []
    b0, s0 = A.b.copy(), A.s.copy()
    for e in segs:
        for kind in ('T', 'S'):
            vals = []
            for sgn in (+1, -1):
                b, s = b0.copy(), s0.copy()
                if kind == 'T': b[e] *= 10 ** (sgn * h / 3)
                else: s[e] *= 10 ** (sgn * h)
                A.b, A.s = b, s; A.sol = A.fw.LT(A.fw.m, b=b, s=s); vals.append(A.responses('pre', [p], tr)[p]['te'][0])
            fd = (vals[0] - vals[1]) / (2 * h); ad = R0[p]['te'][1 if kind == 'T' else 2][e]
            rows.append(dict(seg=int(e), kind=kind, adjoint=float(ad), fd=float(fd), ok=bool(abs(ad - fd) <= max(0.02 * abs(fd), 1e-6))))
    A.b, A.s = b0, s0
    res['fd'] = rows; res['fd_all_ok'] = all(r['ok'] for r in rows); res['PASS'] = res['fd_all_ok'] and res['pre_resp_maxdiff'] < 1e-6 and res['post_resp_maxdiff'] < 1e-6
    return res


def run(seed):
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'adj1_r{seed}.npz')
    if os.path.exists(fn): print('exists, skipped', fn); return
    x1, x2 = load_state(seed); A = Adjoint(seed); D = {}
    for state in ('pre', 'post'):
        A.setup(state, x1, x2); R = A.responses(state, A.fw.pairs, t_resp_factory(A.fw.F, state == 'post'))
        for i, p in enumerate(A.fw.pairs):
            for key in ('te', 'tmid'):
                r, KT, KS = R[p][key]; D[f'{state}|{p[0]}|{p[1]}|{key}|r'] = np.array([r])
                if KT is None: continue
                D[f'{state}|{p[0]}|{p[1]}|{key}|KT'] = KT.astype(np.float32); D[f'{state}|{p[0]}|{p[1]}|{key}|KS'] = KS.astype(np.float32)
    net = A.fw.m.net
    D['seg_len'] = net.seg_len; D['seg_i'] = net.seg_i; D['seg_j'] = net.seg_j; D['nodes'] = net.nodes; D['felem'] = A.f.astype(np.float32)
    D['wells'] = np.array([f'{k}:{v}' for k, v in net.wells.items()])
    np.savez_compressed(fn + '.part.npz', **D); os.replace(fn + '.part.npz', fn); print('written', fn)


if __name__ == '__main__':
    a = sys.argv[1]
    if a == 'verify':
        r = verify(); os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, 'adj1_verify.json')
        k = 1
        while os.path.exists(fn): fn = os.path.join(OUT, f'adj1_verify_{k}.json'); k += 1
        json.dump(r, open(fn, 'w'), indent=1); print(json.dumps({k: v for k, v in r.items() if k != 'fd'}), fn)
        for x in r['fd']: print(x)
    elif a == 'run':
        for s in sys.argv[2:]: run(int(s))
