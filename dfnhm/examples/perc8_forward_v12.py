"""PERC8: radial critical path / invasion percolation and pressure signatures on the v12 FORWARD runs (spatially local, mechanistic
stimulation), user-approved 9 Dec 2026 02:59; pre-registered before any run. Same definitions as PERC4/5/7 unless stated.
Networks: v12 realisations 27-50 (out/concept_campaign/site_v12_test_parts), states PRE = in-situ initial, POST = after all six
stimulations (v8_apply upto the last of SS.ORDER), as in cpa_tests_v12.py. Segment log T = log10(b^3/12mu) (cpa_tests convention);
borehole line-source segments set to max + 5 (interval = conductive line source, as cpa_tests/perc_v9).
1 (behaviours, control): invasion percolation (perc4 invasion_from) from every interval of the main cluster (INJ = inj*, OBS = prp*) and
   30 random nodes on fault-core segments in [25, 55]^2 m (rng 8000 + seed), to 25 m; binding segment, r_b, T*; categories as PERC4 gallery.
   Rule RC (as PERC5): f_reloc(INJ) - f_reloc(OBS), network bootstrap CI: > 0 & CI > 0 -> INJECTION > CONTROL; < 0 & CI < 0 ->
   CONTROL > INJECTION; else NO DIFFERENCE FROM CONTROL. Descriptive: category counts, median r_b PRE/POST, f_reloc(RND-core).
2 (signature): for the 10 injection intervals, constant-rate injection at the interval, same rate PRE/POST, t = 1..1e4 s (decade grid 12),
   LinearTransient on insitu(b, storage) of each state (storage changes are physical here); pressures at the source and all other intervals.
   t_sep and r_b* exactly as PERC7. Rules S1/S2 as PERC7 (>= 0.5 SIGNATURE, 0.3-0.5 WEAK, < 0.3 NONE).
3 (time of flight): tau_c = minimum diffusive time of flight sum L/sqrt(T/s) (PRE state, Dijkstra) from the source to the binding
   constriction(s) (the PRE and POST binding segments; the smaller). Rules S1tau/S2tau with the same thresholds on rho(log t_sep, log tau_c).
   Comparison: Delta rho = rho_tau - rho_rb (network bootstrap): CI > 0 -> TIME OF FLIGHT BETTER; CI < 0 -> DISTANCE BETTER; else COMPARABLE.
Declared expectation: with local changes, S1 more likely than in INV1 (PERC7 NONE); cpa_tests_v12 found Delta D linked to Delta tau (0.55).
  python perc8_forward_v12.py -> figures_out/perc8_summary[_k].json + _rows*.csv"""
import os, sys, json, pickle, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
sys.argv, ARGS = ['x'], sys.argv[1:]; exec(open('perc_v9.py').read().split("if __name__")[0])
os.environ.update(DPATH_UM=str(json.load(open(f'{OUT}/v12_choices.json'))['dpath_um']), CTRL='0'); assert 'sitesec' not in sys.modules
from perc4_radial_theory import invasion_from
from perc7_signature import tsep, TCENS
TAG = '_v12_test'; SEEDS = list(range(27, 51)); NR = 30


def run(sd):
    import sitesec_v12, sitesec as SS
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components, dijkstra
    from dfnhm.model import LinearTransient, fast_crosshole, decade_grid
    assert SS.BC == 'tunnel' and SS._v8_inc is sitesec_v12._v8_inc_v12
    X_ = pickle.load(open(f'{OUT}/site{TAG}_parts/patch_{sd}.pkl', 'rb')); dl = {h: v * 1e-6 for h, v in X_['qc']['v8']['delta_um'].items()}
    S = SS.setup(sd); m = S['model']; net = m.net; bh = np.asarray(S['bh'], bool)
    si, sj, n = np.asarray(net.seg_i), np.asarray(net.seg_j), len(net.nodes); X = np.asarray(net.nodes); L = np.maximum(np.asarray(net.seg_len), 1e-6)
    mid = 0.5 * (X[si] + X[sj]); fid = np.asarray(net.seg_fid); core = np.asarray(net.fr.is_fault)[fid] & ~bh
    lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
    W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
    src = [(k, 'INJ' if k.startswith('inj') else 'OBS', v) for k, v in W0.items() if lab[v] == main_]
    rng = np.random.default_rng(8000 + sd); idx = np.flatnonzero(((mid >= 25) & (mid <= 55)).all(1) & (lab[si] == main_) & core)
    src += [(f'RND-core-{i}', 'RND-core', int(si[p])) for i, p in enumerate(rng.choice(idx, NR, replace=True, p=L[idx] / L[idx].sum()))]
    ST = {}
    for st, bz in (('pre', S['bz']), ('post', SS.v8_apply(S, dl, 'real', upto=SS.ORDER[-1]))):
        b, sto = SS.insitu(S, bz); lT = np.log10(b ** 3 / (12 * m.fluid.mu)); ST[st] = dict(b=b, s=sto, lT=np.where(bh, lT.max() + 5, lT))
    o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
    a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
    Dseg = 10 ** ST['pre']['lT'] / np.maximum(ST['pre']['s'], 1e-300); Wt = coo_matrix((L / np.sqrt(Dseg), (si, sj)), shape=(n, n)).tocsr()
    rows = []
    for k, cls, s0 in src:
        d = np.hypot(*(X - X[s0]).T); r = dict(seed=sd, k=k, cls=cls)
        for st in ('pre', 'post'):
            Tq, rq, sq = invasion_from(n, ptr, a_to, ST[st]['lT'][a_seg], a_seg, s0, d); j = np.flatnonzero(rq >= 25)
            if not j.size: r[f'bseg_{st}'] = -1; r[f'rb_{st}'] = np.nan; r[f'T_{st}'] = np.nan; continue
            jb = int(np.argmin(Tq[:j[0] + 1])); r[f'bseg_{st}'] = int(sq[jb]); r[f'rb_{st}'] = float(np.hypot(*(mid[sq[jb]] - X[s0]))); r[f'T_{st}'] = float(Tq[jb])
        if cls == 'INJ' and r['bseg_pre'] >= 0 and r['bseg_post'] >= 0:
            tof = dijkstra(Wt, directed=False, indices=s0)
            r['tau_c'] = float(min(min(tof[si[r[f'bseg_{q}']]], tof[sj[r[f'bseg_{q}']]]) for q in ('pre', 'post')))
        rows.append(r)
    # transient signature for the injection intervals
    wells = [k for k, v in W0.items() if lab[v] == main_]; tt = np.asarray(decade_grid(1.0, 1.0e4, 12)); Q = 1e-6; sim = {}
    for st in ('pre', 'post'):
        sol = LinearTransient(m, b=ST[st]['b'], s=ST[st]['s'])
        for k in [w for w in wells if w.startswith('inj')]:
            out = fast_crosshole(m, k, [o_ for o_ in wells if o_ != k], Q, tt, sol); t_ = np.asarray(out['t']); mk = t_ > 0
            sim[(k, st)] = (t_[mk], np.asarray(out['dp_well'])[mk] / Q, {o_: np.asarray(v)[mk] / Q for o_, v in out['dp_obs'].items()})
    orows = []
    for r in rows:
        if r['cls'] != 'INJ' or (r['k'], 'pre') not in sim or r['bseg_pre'] < 0 or r['bseg_post'] < 0: continue
        same = r['bseg_pre'] == r['bseg_post']; r['rb_star'] = max(r['rb_pre'] if same else min(r['rb_pre'], r['rb_post']), 0.5)
        t_, p0, o0 = sim[(r['k'], 'pre')]; _, p1, o1 = sim[(r['k'], 'post')]; r['tsep_src'] = tsep(t_, p0, p1)
        for ob in o0:
            if o0[ob][-1] <= 1e-12 or o1[ob][-1] <= 1e-12: continue
            orows.append(dict(seed=sd, k=r['k'], obs=ob, dist=float(np.hypot(*(X[W0[ob]] - X[W0[r['k']]]))), rb_star=r['rb_star'],
                              tau_c=r.get('tau_c', np.nan), tsep_obs=tsep(t_, o0[ob], o1[ob])))
    return rows, orows


def main():
    from scipy.stats import spearmanr
    FIG = 'figures_out'; R, O = [], []
    from multiprocessing import Pool
    with Pool(2) as P:
        for rows, orows in P.imap_unordered(run, SEEDS): R += rows; O += orows; print('done', rows[0]['seed'], flush=True)
    R = pd.DataFrame(R); O = pd.DataFrame(O); seeds = np.array(SEEDS); rng = np.random.default_rng(42)
    R['same'] = R.bseg_pre == R.bseg_post; R['reloc'] = (~R.same) & (R.bseg_pre >= 0) & (R.bseg_post >= 0)
    R['dT'] = R.T_post - R.T_pre; R['dr'] = R.rb_post - R.rb_pre
    R['cat'] = np.select([R.same & (R.dT > 0.05), R.same & (R.dT < -0.05), R.same, ~R.same & (R.dr > 0.5), ~R.same & (R.dr < -0.5)],
                         ['opened in place', 'tightened in place', 'unchanged', 'moved outward', 'moved inward'], 'moved, similar distance')
    def boot(df, f):
        v = [f(pd.concat([df[df.seed == s] for s in rng.choice(seeds, len(seeds), replace=True)])) for _ in range(2000)]
        return np.nanpercentile(v, [2.5, 97.5]).tolist()
    fc = lambda d: d[d.cls == 'INJ'].reloc.mean() - d[d.cls == 'OBS'].reloc.mean(); dc = float(fc(R)); cc = boot(R, fc)
    RC = dict(f_INJ=float(R[R.cls == 'INJ'].reloc.mean()), f_OBS=float(R[R.cls == 'OBS'].reloc.mean()), f_RND_core=float(R[R.cls == 'RND-core'].reloc.mean()),
              diff=dc, ci=cc, verdict='INJECTION > CONTROL' if dc > 0 and cc[0] > 0 else ('CONTROL > INJECTION' if dc < 0 and cc[1] < 0 else 'NO DIFFERENCE FROM CONTROL'),
              categories_INJ=R[R.cls == 'INJ'].cat.value_counts().to_dict(), median_rb_INJ=[float(R[R.cls == 'INJ'].rb_pre.median()), float(R[R.cls == 'INJ'].rb_post.median())])
    I_ = R[(R.cls == 'INJ') & R.tsep_src.notna()] if 'tsep_src' in R else R.iloc[:0]
    rho = lambda d, x, y: spearmanr(np.log10(d[x]), np.log10(d[y]), nan_policy='omit')[0]
    v = lambda r_, nm: f'{nm} SIGNATURE' if r_ >= 0.5 else ('WEAK' if r_ >= 0.3 else 'NONE')
    out = {}
    for lab_, df, y in (('S1', I_, 'tsep_src'), ('S2', O, 'tsep_obs')):
        for x, nm in (('rb_star', 'rb'), ('tau_c', 'tau')):
            r_ = float(rho(df, x, y)); out[f'{lab_}_{nm}'] = dict(rho=r_, ci=boot(df, lambda d: rho(d, x, y)), verdict=v(r_, 'SINGLE-HOLE' if lab_ == 'S1' else 'CROSS-HOLE'))
        dd = boot(df, lambda d: rho(d, 'tau_c', y) - rho(d, 'rb_star', y))
        out[f'{lab_}_compare'] = dict(diff=out[f'{lab_}_tau']['rho'] - out[f'{lab_}_rb']['rho'], ci=dd,
                                      verdict='TIME OF FLIGHT BETTER' if dd[0] > 0 else ('DISTANCE BETTER' if dd[1] < 0 else 'COMPARABLE'))
    out['first_step_src'] = float(np.mean(I_.tsep_src <= 1 + 1e-9)); out['first_step_obs'] = float(np.mean(O.tsep_obs <= 1 + 1e-9))
    out['censored_src'] = float(np.mean(I_.tsep_src >= TCENS))
    Sm = dict(seeds=SEEDS, RC=RC, signature=out, n_INJ=len(I_), n_pairs=len(O))
    st_ = os.path.join(FIG, 'perc8_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc8_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float); R.to_csv(st_ + '_rows.csv', index=False); O.to_csv(st_ + '_rowsobs.csv', index=False)
    print(json.dumps({k: v for k, v in Sm.items() if k != 'seeds'}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
