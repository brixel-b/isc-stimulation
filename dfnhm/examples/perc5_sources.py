"""PERC5: generality of the radial critical-path / invasion-percolation results (user-approved 9 Dec 2026 00:54; pre-registered before any run).
Networks: the 14 INV1 networks, PRE/POST INV1 transmissivities. Inference unit = network (14); sources within a network are not independent,
so every CI is a network-block bootstrap (2000 resamples, seeded).
Sources (per network):
  INJ  = injection intervals inj1p1..inj2p5 (main cluster);  OBS = observation intervals prp* (main cluster; not stimulated: CONTROL);
  RND  = 200 random source nodes inside [25, 55]^2 m (so a 25 m circle fits in the box), main cluster only:
         100 drawn on fault-core segments (RND-core), 100 on non-core segments (RND-other), segments drawn with probability ~ length,
         source = the segment's first node; rng seed 5000 + network seed.
Per source and state: invasion percolation (perc4 invasion_from) to 25 m -> T*(R) for R = 5..25 m, binding segment and its distance r_b;
  radial conductance G(20) (perc3 radial_G).  relocated = binding segment (R = 25 m) differs PRE vs POST.
  Changed segments: |log T_post - log T_pre| > 0.05.  d_ch = distance from the source to the nearest changed-segment midpoint.
  NOTE: INV1 multipliers act on whole elements (fault cores, damage zones), so the changed set is structure-wide; d_ch is in effect the
  distance to a stimulated structure. Stated as a limitation.
Rules
  RC (control): f_reloc(INJ) - f_reloc(OBS), pooled; network-bootstrap 95 % CI. diff > 0 and CI > 0 -> INJECTION > CONTROL;
     diff < 0 and CI < 0 -> CONTROL > INJECTION; else NO DIFFERENCE FROM CONTROL.
  RG (generic constrictions): median r_b PRE of RND-core minus that of INJ: |diff| <= 1 m -> GENERIC (core property); else BOREHOLE-SPECIFIC.
     CI reported (descriptive).
  RD (reach): Spearman over RND sources (pooled) between d_ch and relocated; network-bootstrap CI. rho <= -0.3 and CI upper < 0 ->
     DECAYS WITH DISTANCE; else NO DECAY. Secondary (same rule, reported): d_ch vs |Delta T*(20)|.
  RP (critical path, generality): Spearman over RND sources x states of log G(20) vs T*(20): >= 0.7 HOLDS GENERALLY; 0.4-0.7 PARTIAL; else FAILS.
  python perc5_sources.py -> figures_out/perc5_summary[_k].json + _rows.csv"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import spearmanr
from perc4_radial_theory import invasion_from
from perc3_radial import radial_G
RAD = [5, 10, 15, 20, 25]; NR = 100


def main():
    import inv1_core as I; I.configure()
    import adjoint_loc_v1 as J
    FIG = os.path.join(HERE, 'figures_out'); used = json.load(open(os.path.join(FIG, 'perc3_summary.json')))['used']
    rows = []
    for seed in used:
        fw = I.Forward(seed); net = fw.m.net; X = np.asarray(net.nodes)
        si, sj, ln, n = np.asarray(net.seg_i), np.asarray(net.seg_j), np.asarray(net.seg_len, float), len(net.nodes)
        fid = np.asarray(net.seg_fid); core = np.asarray(net.fr.is_fault)[fid]; mid = 0.5 * (X[si] + X[sj])
        lab = connected_components(coo_matrix((np.ones(len(si)), (si, sj)), shape=(n, n)), directed=False)[1]
        W0 = {k: int(v) for k, v in net.wells.items()}; main_ = np.bincount(lab[list(W0.values())]).argmax()
        src = [(k, 'INJ' if k.startswith('inj') else 'OBS', v) for k, v in W0.items() if lab[v] == main_]
        rng = np.random.default_rng(5000 + seed)
        inwin = ((mid >= 25) & (mid <= 55)).all(1) & (lab[si] == main_)
        for cls, m in (('RND-core', inwin & core), ('RND-other', inwin & ~core)):
            idx = np.flatnonzero(m); pick = rng.choice(idx, NR, replace=True, p=ln[idx] / ln[idx].sum())
            src += [(f'{cls}-{i}', cls, int(si[p])) for i, p in enumerate(pick)]
        o = np.argsort(np.r_[si, sj], kind='stable'); a_from = np.r_[si, sj][o]; a_to = np.r_[sj, si][o]
        a_seg = np.r_[np.arange(len(si)), np.arange(len(si))][o]; ptr = np.r_[0, np.cumsum(np.bincount(a_from, minlength=n))]
        x1, x2 = J.load_state(seed); ne = I.NE; TL = {}
        for st in ('pre', 'post'):
            mT = x1[:ne] + (x2[:ne] if st == 'post' else 0); mS = x1[ne:2 * ne] + (x2[ne:2 * ne] if st == 'post' else 0)
            b, _ = fw.properties(mT, mS, x1[2 * ne]); TL[st] = np.log10(fw.m.fluid.rho_g * b ** 3 / (12 * fw.m.fluid.mu))
        chg = np.abs(TL['post'] - TL['pre']) > 0.05; cm = mid[chg]
        for k, cls, s in src:
            d = np.hypot(*(X - X[s]).T); dch = float(np.min(np.hypot(*(cm - X[s]).T))) if chg.any() else np.nan
            r = dict(seed=seed, k=k, cls=cls, dch=dch)
            for st in ('pre', 'post'):
                Tq, rq, sq = invasion_from(n, ptr, a_to, TL[st][a_seg], a_seg, s, d)
                for R in RAD:
                    j = np.flatnonzero(rq >= R); r[f'T{R}_{st}'] = float(Tq[:j[0] + 1].min()) if j.size else np.nan
                j = np.flatnonzero(rq >= 25)
                if j.size:
                    jb = int(np.argmin(Tq[:j[0] + 1])); bs = int(sq[jb]); r[f'bseg_{st}'] = bs; r[f'rb_{st}'] = float(np.hypot(*(mid[bs] - X[s])))
                else:
                    r[f'bseg_{st}'] = -1; r[f'rb_{st}'] = np.nan
                g = radial_G(n, si, sj, ln, 10 ** TL[st], s, d >= 20); r[f'logG20_{st}'] = float(np.log10(g)) if g and g > 0 else np.nan
            rows.append(r)
        print(seed, len(src), 'sources', flush=True)
    D = pd.DataFrame(rows); D['reloc'] = (D.bseg_pre != D.bseg_post) & (D.bseg_pre >= 0); D['adT20'] = (D.T20_post - D.T20_pre).abs()
    rng = np.random.default_rng(42); seeds = np.array(used)
    def boot(f, B=2000):
        v = []
        for _ in range(B):
            ss = rng.choice(seeds, len(seeds), replace=True); v.append(f(pd.concat([D[D.seed == s] for s in ss])))
        return np.nanpercentile(v, [2.5, 97.5]).tolist()
    # RC
    fc = lambda df: df[df.cls == 'INJ'].reloc.mean() - df[df.cls == 'OBS'].reloc.mean()
    dc = float(fc(D)); cc = boot(fc)
    RC = dict(f_INJ=float(D[D.cls == 'INJ'].reloc.mean()), f_OBS=float(D[D.cls == 'OBS'].reloc.mean()), diff=dc, ci=cc,
              f_RND_core=float(D[D.cls == 'RND-core'].reloc.mean()), f_RND_other=float(D[D.cls == 'RND-other'].reloc.mean()),
              verdict='INJECTION > CONTROL' if dc > 0 and cc[0] > 0 else ('CONTROL > INJECTION' if dc < 0 and cc[1] < 0 else 'NO DIFFERENCE FROM CONTROL'))
    # RG
    fg = lambda df: df[df.cls == 'RND-core'].rb_pre.median() - df[df.cls == 'INJ'].rb_pre.median()
    dg = float(fg(D)); cg = boot(fg)
    RG = dict(median_rb_pre={c: float(D[D.cls == c].rb_pre.median()) for c in ('INJ', 'OBS', 'RND-core', 'RND-other')},
              frac_rb_le5_pre={c: float((D[D.cls == c].rb_pre <= 5).mean()) for c in ('INJ', 'OBS', 'RND-core', 'RND-other')},
              diff=dg, ci=cg, verdict='GENERIC' if abs(dg) <= 1.0 else 'BOREHOLE-SPECIFIC')
    # RD
    RNDm = D.cls.str.startswith('RND')
    def fr(df, y='reloc'):
        q = df[df.cls.str.startswith('RND')]; ok = q.dch.notna() & q[y].notna()
        return spearmanr(q.dch[ok], q[y][ok].astype(float))[0]
    rd = float(fr(D)); cd = boot(fr); rd2 = float(fr(D, 'adT20')); cd2 = boot(lambda df: fr(df, 'adT20'))
    RD = dict(rho_reloc=rd, ci=cd, verdict='DECAYS WITH DISTANCE' if rd <= -0.3 and cd[1] < 0 else 'NO DECAY',
              rho_absdT20=rd2, ci2=cd2, verdict2='DECAYS WITH DISTANCE' if rd2 <= -0.3 and cd2[1] < 0 else 'NO DECAY',
              frac_dch_zero=float((D[RNDm].dch < 0.5).mean()), dch_quartiles=np.nanpercentile(D[RNDm].dch, [25, 50, 75]).tolist())
    # RP
    q = D[RNDm]; T = np.r_[q.T20_pre, q.T20_post]; G = np.r_[q.logG20_pre, q.logG20_post]; ok = np.isfinite(T) & np.isfinite(G)
    rp = float(spearmanr(T[ok], G[ok])[0])
    RP = dict(rho=rp, n=int(ok.sum()), verdict='HOLDS GENERALLY' if rp >= 0.7 else ('PARTIAL' if rp >= 0.4 else 'FAILS'))
    Sm = dict(used=used, n_sources=int(len(D)), RC=RC, RG=RG, RD=RD, RP=RP)
    st_ = os.path.join(FIG, 'perc5_summary'); k = 1
    while os.path.exists(st_ + '.json'): st_ = os.path.join(FIG, f'perc5_summary_{k}'); k += 1
    json.dump(Sm, open(st_ + '.json', 'w'), indent=1, default=float); D.to_csv(st_ + '_rows.csv', index=False)
    print(json.dumps({k: v for k, v in Sm.items() if k != 'used'}, indent=1, default=float)); print('written', st_)


if __name__ == '__main__':
    main()
