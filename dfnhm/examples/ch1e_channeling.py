"""CH1e: headline test with positive controls and the measured local gains (pre-registered in the Docs log 11 Dec 2026, 19:15;
approved by Bernard 19:17 with the default choices). Protocol as CH1c (test-specific transient fields, field rate and duration,
region = where the PRE test reached >= 1 % of the source dp, per-fracture time-integrated flow V_f, metrics d_Q / C = 1/d_Q, L90,
overlap O, J90; same readings). 14 INV1 networks, 7 sources. Boundary iii (as fitted) main, ii (edges at 0) check.

States
  PRE            INV1 stage-1 best fit
  POST_INV1      INV1 stage-1 + stage-2 best fit (= CH1c POST; reproduction check against out/ch1c to 1e-6)
  POST_LOCAL     POST_INV1 on a patched zero-stress aperture field: the v8 patch (sitesec._v8_inc, placement 'real', LAM = 0),
                 one increment per stimulation solved by sitesec.v8_solve so that each stimulated interval's model interval
                 aperture rises by the measured pulse-test gain (aperture_all_intervals b1 - b0), stimulation order, max of increments.
  POST_LOCAL_EXT the same with LAM = 5 m (extension along the same zone, delta * exp(-(d - 1.5)/LAM)).
  PC1            per source: POST_INV1 + 2 log T on the fractures of the PRE-test region whose mean node pressure at te is above the
                 regional median of fracture pressures and whose flow share is < 1 %, taken by decreasing pressure until their
                 length reaches 10 % of the region length; fractures touching the source interval and borehole fractures excluded.
  PC2            per source: POST_INV1 - 2 log T on the fracture with the largest PRE-test flow share (same exclusions).
Implementation choices fixed here before any result (not in the pre-registration text):
  - patch: zero-stress apertures bz + increments (v8 rule) -> Barton-Bandis in-situ aperture -> INV1 multipliers applied on top
    (b = b0_patched * fT^(1/3)); storage of the sub-cells kept at the INV1 value (compressibility change of the patch ignored).
  - the v8_solve target is evaluated in the v11 frame (interval_T on bz), as in v8/v9; the achieved model interval gain
    relative to INV1 PRE (sum over crossing fractures of the median sub-cell T, INV1 multipliers included) is reported per interval.
  - controls change T by multiplying the in-situ aperture of the selected fractures' sub-cells by 10^(+-2/3).
  - admissibility: whitened RMS on the INV1 fitted pairs (variant B: PRP-observed pairs held out), post campaign, boundary iii,
    computed exactly as run_inv1_field.evaluate; ratio to POST_INV1; admissible if <= 1.10.
  - null: the CH1c permutation distributions (out/ch1c/ch1c_r{seed}.json, PERM) for the same boundary variant.
  - AMENDMENT 3 (after one network's patch/admissibility diagnostics, before any channeling metric was read): in POST_LOCAL and
    POST_LOCAL_EXT the INV1 stage-2 change of the 'interval' element is set to 0 (pre value), so that the stimulated intervals rise by
    the measured gain (the pre-registered target) rather than measured + the INV1 interval change (network 27: +1.17 on all intervals).
  - ensemble admissibility of a local state: admissible in >= 11/14 networks (the >= 11/14 convention of the other readings);
    per-network ratios are reported, and readings restricted to the admissible networks are reported beside the main ones.
Readings (fixed in the pre-registration)
  POWER OK if PC1 or PC2 reads REROUTED BEYOND RANDOM (per-network median O over sources below the CH1c permutation p5) in >= 11/14
  networks (iii); else METRICS NOT DIAGNOSTIC (headline not testable with these metrics).
  HEADLINE HOLDS if POWER OK and every admissible local state reads NO CLEAR CHANGE and NOT BEYOND RANDOM in iii, same reading in ii.
  HEADLINE FAILS if any admissible local state reads REROUTED BEYOND RANDOM, CHANNELISED or DE-CHANNELISED in iii.
  (otherwise: INCONCLUSIVE, e.g. no admissible local state.)
  python ch1e_channeling.py run [seeds]  -> out/ch1e/ch1e_r{seed}.json (refuses to overwrite)
  python ch1e_channeling.py              -> figures_out/ch1e_summary.json (refuses to overwrite)"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
OUT = os.path.join(HERE, 'out', 'ch1e_a3'); SUM = 'figures_out/ch1e_summary.json'   # amendment 3: out/ch1e/ch1e_r27.json (pre-amendment, superseded) kept
CH1C = os.path.join(HERE, 'out', 'ch1c'); CH1C = os.path.join(HERE, 'out', 'ch1c')
SEEDS = [27, 31, 32, 33, 35, 36, 39, 40, 41, 43, 45, 46, 47, 49]
SOURCES = ['inj1p1', 'inj1p4', 'inj2p4', 'inj2p5', 'prp1p1', 'prp1p2', 'prp1p3']
FREG = 0.01; ADMIT = 1.10; PC_DLOG = 2.0; PC1_LEN = 0.10; PC1_SHARE = 0.01
STATES_LOCAL = ('POST_LOCAL', 'POST_LOCAL_EXT')


def run(seed):
    import inv1_core as I, run_inv1_field as RF   # sitesec must be imported only after inv1_core.configure() (via Forward): it reads BC etc. at import
    from adjoint_loc_v1 import load_state
    from ch1c_channeling import boundary_nodes
    os.makedirs(OUT, exist_ok=True); fn = os.path.join(OUT, f'ch1e_r{seed}.json')
    assert not os.path.exists(fn), f'{fn} exists'
    fw = RF.fwd(seed); from dfnhm.mechanics import barton_bandis; Z = fw.Z; assert Z.BC == 'tunnel', Z.BC; net = fw.m.net; u = fw.u; S = fw.S; x1, x2 = load_state(seed); NE = I.NE; mu = fw.m.fluid.mu
    l = net.seg_len; fid = net.seg_fid; nf = int(fid.max()) + 1; b0_inv1 = fw.b0.copy()
    mS1, tun1 = x1[NE:2 * NE], x1[2 * NE]; pre_mT = x1[:NE]; post_mT = pre_mT + x2[:NE]
    IEL = I.ELEM.index('interval'); loc_mT = post_mT.copy(); loc_mT[IEL] = pre_mT[IEL]   # amendment 3: local states drop the INV1 interval change
    # ---- patched in-situ apertures (v8 rule on zero-stress apertures, solved in the v11 frame)
    b0_patch, patch_info = {}, {}
    for st, lam in (('POST_LOCAL', 0.0), ('POST_LOCAL_EXT', 5.0)):
        Z.LAM = lam
        dl, ok = Z.v8_solve(S)
        bz = Z.v8_apply(S, dl, 'real'); b, _ = barton_bandis(bz, u['sn'], fw.m.mech); b = np.where(u['bh'], S['B_BH'], b)
        b0_patch[st] = b; patch_info[st] = dict(lam=lam, delta_um={h: float(v) * 1e6 for h, v in dl.items()}, solved=ok,
                                                patched_len_share=float(u['l'][(bz - S['bz']) > 0].sum() / u['l'][~u['bh']].sum()))
    Z.LAM = 0.0

    def ivT(b0, mT):   # model interval T as a pulse test sees it, INV1 multipliers included (sitesec.interval_T rule)
        e = fw.el; fT = np.ones(len(e)); k = e >= 0; fT[k] = 10.0 ** np.asarray(mT)[e[k]]; T = (b0 * fT ** (1 / 3)) ** 3
        return {kk: float(np.sum([np.median(T[c]) for c in cf.values() if len(c)])) for kk, cf in S['ivcell'].items() if cf}
    it_pre = ivT(b0_inv1, pre_mT)
    for st in STATES_LOCAL:
        it = ivT(b0_patch[st], loc_mT); patch_info[st]['model_interval_dlogT_vs_INV1_PRE'] = {k: float(np.log10(it[k] / it_pre[k])) for k in sorted(it) if k in it_pre}
    it = ivT(b0_inv1, post_mT); patch_info['POST_INV1'] = dict(model_interval_dlogT_vs_INV1_PRE={k: float(np.log10(it[k] / it_pre[k])) for k in sorted(it) if k in it_pre})
    patch_info['measured_dlogT'] = {k: float(Z.A.loc[k, 'dlogk']) for k in sorted(it_pre) if k in Z.A.index}   # dlog k = dlog T (same packer length)

    # ---- admissibility (boundary iii, as fitted)
    obs = RF.field_obs(True); rows = RF.rows_of(obs, RF.KEEP); adm = {}
    for st, b0 in (('POST_INV1', b0_inv1), ('POST_LOCAL', b0_patch['POST_LOCAL']), ('POST_LOCAL_EXT', b0_patch['POST_LOCAL_EXT'])):
        fw.b0 = b0; f = I.features(fw.simulate(post_mT if st == 'POST_INV1' else loc_mT, mS1 + x2[NE:2 * NE], tun1, True), fw.F, True, fw.H, fw.m.fluid.rho_g); fw.b0 = b0_inv1
        adm[st] = RF.evaluate(f, obs, rows)
    for st in STATES_LOCAL:
        adm[st]['ratio'] = adm[st]['rms_whitened'] / adm['POST_INV1']['rms_whitened']; adm[st]['admissible'] = bool(adm[st]['ratio'] <= ADMIT)

    cell_fid = u['fid']; bh_f = np.unique(cell_fid[u['bh']])
    R = dict(seed=seed, patch=patch_info, admissibility=adm)
    for var in ('iii', 'ii'):
        bn = boundary_nodes(fw, var); net._drained = bn; assert set(np.asarray(net.outer_nodes).tolist()) == set(bn.tolist())
        bset = np.zeros(len(net.nodes), bool); bset[bn] = True

        def test(b0, mT, post, src):
            b, s = _props(fw, b0, mT, mS1, tun1)
            T = b ** 3 / (12 * mu); sol = fw.LT(fw.m, b=b, s=s)
            q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * (q1 if post else q0) * fw.PD.MLMIN / fw.cc.H
            t = np.asarray(fw.grid(1.0, dur, 12)); _, rec = sol.run(t, q={net.wells[src]: Q}, record=list(sol.free))
            P = np.zeros((len(t), len(net.nodes))); P[:, sol.free] = rec
            G = T[None, :] * np.abs(P[:, net.seg_i] - P[:, net.seg_j])
            pe = P[-1]; fl = T * (pe[net.seg_i] - pe[net.seg_j]) / l
            into = np.sum(np.where(bset[net.seg_j] & ~bset[net.seg_i], fl, 0)) - np.sum(np.where(bset[net.seg_i] & ~bset[net.seg_j], fl, 0))
            return dict(V=np.trapezoid(G, t, axis=0), pe=pe, ps=pe[net.wells[src]], bshare=float(into / Q))

        def met(x, mask):
            Sf = np.bincount(fid[mask], l[mask], nf); V = np.bincount(fid[mask], x[mask], nf); k = Sf > 0; Sk, Vk = Sf[k], V[k]; ids = np.flatnonzero(k)
            if Vk.sum() <= 0: return dict(dQ=np.nan, L90=np.nan), None
            dQ = Vk.sum() ** 2 / np.sum(Vk ** 2 / Sk) / Sk.sum(); o = np.argsort(-(Vk / Sk)); cum = np.cumsum(Vk[o]) / Vk.sum(); n90 = np.searchsorted(cum, 0.9) + 1
            w = np.zeros(nf); w[ids] = Vk / Vk.sum(); bb = np.zeros(nf, bool); bb[ids[o[:n90]]] = True
            return dict(dQ=float(dQ), L90=float(Sk[o][:n90].sum() / Sk.sum())), (w, bb)

        res = {st: {} for st in ('PRE', 'POST_INV1') + STATES_LOCAL + ('PC1', 'PC2')}
        for src in SOURCES:
            pre = test(b0_inv1, pre_mT, False, src)
            reg = (pre['pe'][net.seg_i] >= FREG * pre['ps']) & (pre['pe'][net.seg_j] >= FREG * pre['ps'])
            mp, wp = met(pre['V'], reg); res['PRE'][src] = dict(mp, bshare=pre['bshare'], region_segments=int(reg.sum()))
            def score(st, b0, st_src=src):
                r = test(b0, loc_mT if st in STATES_LOCAL else post_mT, True, st_src)
                m, w = met(r['V'], reg); O = J = np.nan
                if wp is not None and w is not None:
                    O = float(np.minimum(wp[0], w[0]).sum()); J = float((wp[1] & w[1]).sum() / max((wp[1] | w[1]).sum(), 1))
                res[st][st_src] = dict(m, O=O, J90=J, bshare=r['bshare'])
            score('POST_INV1', b0_inv1)
            for st in STATES_LOCAL: score(st, b0_patch[st])
            if var != 'iii': continue
            # ---- positive controls (iii only), selected from the PRE test of this source
            src_f = np.unique(fid[(net.seg_i == net.wells[src]) | (net.seg_j == net.wells[src])]); excl = np.isin(np.arange(nf), np.r_[src_f, bh_f])
            Sf = np.bincount(fid[reg], l[reg], nf); Vf = np.bincount(fid[reg], pre['V'][reg], nf); inreg = Sf > 0
            pn = 0.5 * (pre['pe'][net.seg_i] + pre['pe'][net.seg_j]); Pf = np.bincount(fid[reg], (pn * l)[reg], nf) / np.where(inreg, Sf, 1)
            share = Vf / max(Vf.sum(), 1e-300); medP = np.median(Pf[inreg])
            cand = np.flatnonzero(inreg & ~excl & (Pf > medP) & (share < PC1_SHARE)); cand = cand[np.argsort(-Pf[cand], kind='stable')]
            if len(cand):
                n1 = int(np.searchsorted(np.cumsum(Sf[cand]), PC1_LEN * Sf[inreg].sum())) + 1; sel1 = cand[:n1]
                score('PC1', np.where(np.isin(cell_fid, sel1), b0_inv1 * 10 ** (PC_DLOG / 3), b0_inv1))
                res['PC1'][src].update(n_fractures=int(len(sel1)), len_share=float(Sf[sel1].sum() / Sf[inreg].sum()))
            else: res['PC1'][src] = dict(dQ=np.nan, L90=np.nan, O=np.nan, J90=np.nan, n_fractures=0)
            c2 = np.flatnonzero(inreg & ~excl)
            if len(c2):
                f2 = c2[np.argmax(share[c2])]; score('PC2', np.where(cell_fid == f2, b0_inv1 * 10 ** (-PC_DLOG / 3), b0_inv1))
                res['PC2'][src].update(fracture=int(f2), pre_share=float(share[f2]))
            else: res['PC2'][src] = dict(dQ=np.nan, L90=np.nan, O=np.nan, J90=np.nan)
        R[var] = res
    net._drained = boundary_nodes(fw, 'iii')
    json.dump(R, open(fn + '.part', 'w'), default=float); os.replace(fn + '.part', fn); print('written', fn, flush=True); return R


def _props(fw, b0, mT, mS, tun):
    """inv1_core.Forward.properties with the in-situ sub-cell aperture b0 passed in (storage kept at the INV1 value)."""
    keep = fw.b0; fw.b0 = b0
    try: return fw.properties(mT, mS, tun)
    finally: fw.b0 = keep


def lg(a, b): return float(np.log10(a / b)) if (a == a and b == b and a > 0 and b > 0) else np.nan
def reading(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]; med = float(np.median(v)); npos = int(np.sum(v > 0)); nneg = int(np.sum(v < 0))
    if med > 0.05 and npos >= 11: return 'CHANNELISED'
    if med < -0.05 and nneg >= 11: return 'DE-CHANNELISED'
    return 'NO CLEAR CHANGE'


def summary():
    assert not os.path.exists(SUM), f'{SUM} exists'
    Rs = [json.load(open(os.path.join(OUT, f'ch1e_r{s}.json'))) for s in SEEDS]
    C = {s: json.load(open(os.path.join(CH1C, f'ch1c_r{s}.json'))) for s in SEEDS}
    out = dict(reproduction={}, admissibility={}, patch={}, states={})
    # reproduction of CH1c POST (V_reg) for iii and ii
    worst = 0.0
    for r in Rs:
        for var in ('iii', 'ii'):
            for k in SOURCES:
                a = r[var]['POST_INV1'][k]['dQ']; b = C[r['seed']][var]['POST'][k]['V_reg']['dQ']
                if np.isfinite(a) and np.isfinite(b): worst = max(worst, abs(a - b) / max(abs(b), 1e-300))
    out['reproduction'] = dict(max_rel_diff_dQ=worst, PASS=bool(worst <= 1e-6))
    for st in STATES_LOCAL:
        ratios = [r['admissibility'][st]['ratio'] for r in Rs]
        out['admissibility'][st] = dict(ratio_median=float(np.median(ratios)), n_admissible=int(sum(r['admissibility'][st]['admissible'] for r in Rs)), n=len(Rs),
                                        per_network={str(r['seed']): round(r['admissibility'][st]['ratio'], 3) for r in Rs})
        meas, mod = [], []
        for r in Rs:
            d = r['patch'][st]['model_interval_dlogT_vs_INV1_PRE']; mm = r['patch']['measured_dlogT']
            for k in d:
                if mm.get(k) is not None and k.startswith('inj') and k in ('inj1p1', 'inj1p2', 'inj1p3', 'inj1p4', 'inj1p5', 'inj2p1'): meas.append(mm[k]); mod.append(d[k])
        out['patch'][st] = dict(model_interval_dlogT_median=float(np.median(mod)) if mod else None, measured_dlogT_median=float(np.median(meas)) if meas else None,
                                patched_len_share_median=float(np.median([r['patch'][st]['patched_len_share'] for r in Rs])))
    for var in ('iii', 'ii'):
        out['states'][var] = {}
        for st in ('POST_INV1',) + STATES_LOCAL + (('PC1', 'PC2') if var == 'iii' else ()):
            per, below, Om = [], [], []
            for r in Rs:
                dC = np.nanmedian([lg(r[var]['PRE'][k]['dQ'], r[var][st][k]['dQ']) for k in SOURCES])
                O = np.nanmedian([r[var][st][k]['O'] for k in SOURCES])
                po = np.array([np.nanmedian([pp[k]['O'] for k in SOURCES]) for pp in C[r['seed']][var]['PERM']])
                per.append(dC); Om.append(O); below.append(bool(O < np.nanpercentile(po, 5)))
            out['states'][var][st] = dict(dlogC_median=float(np.nanmedian(per)), n_pos=int(np.sum(np.array(per) > 0)), n_neg=int(np.sum(np.array(per) < 0)),
                                          concentration=reading(per), moved_share_median=float(1 - np.nanmedian(Om)), n_below_p5=int(sum(below)), n=len(Rs),
                                          rerouting='REROUTED BEYOND RANDOM' if sum(below) >= 11 else 'NOT BEYOND RANDOM',
                                          per_network_dlogC={str(r['seed']): round(float(v), 4) for r, v in zip(Rs, per)},
                                          per_network_O={str(r['seed']): round(float(v), 4) for r, v in zip(Rs, Om)})
    out['states_admissible_networks_only'] = {}
    for st in STATES_LOCAL:
        ok = [r for r in Rs if r['admissibility'][st]['admissible']]; d = {}
        for var in ('iii', 'ii'):
            per = [np.nanmedian([lg(r[var]['PRE'][k]['dQ'], r[var][st][k]['dQ']) for k in SOURCES]) for r in ok]
            bl = [bool(np.nanmedian([r[var][st][k]['O'] for k in SOURCES]) < np.nanpercentile([np.nanmedian([pp[k]['O'] for k in SOURCES]) for pp in C[r['seed']][var]['PERM']], 5)) for r in ok]
            d[var] = dict(n=len(ok), dlogC_median=float(np.nanmedian(per)) if per else None, n_below_p5=int(sum(bl)))
        out['states_admissible_networks_only'][st] = d
    s3 = out['states']['iii']; s2 = out['states']['ii']
    power = any(s3[p]['rerouting'] == 'REROUTED BEYOND RANDOM' for p in ('PC1', 'PC2'))
    adm = [st for st in STATES_LOCAL if out['admissibility'][st]['n_admissible'] >= 11]
    def nochange(d, st): return d[st]['concentration'] == 'NO CLEAR CHANGE' and d[st]['rerouting'] == 'NOT BEYOND RANDOM'
    if not power: verdict = 'METRICS NOT DIAGNOSTIC'
    elif any(not nochange(s3, st) for st in adm): verdict = 'HEADLINE FAILS'
    elif adm and all(nochange(s3, st) and nochange(s2, st) for st in adm): verdict = 'HEADLINE HOLDS'
    else: verdict = 'INCONCLUSIVE'
    out['readings'] = dict(POWER_OK=power, admissible_states=adm, admissible_rule='state admissible if >= 11/14 networks have RMS ratio <= 1.10', VERDICT=verdict)
    json.dump(out, open(SUM, 'x'), indent=1, default=float); print(json.dumps(out['readings'], indent=1)); print(json.dumps({v: {s: {k: d[k] for k in ('dlogC_median', 'concentration', 'moved_share_median', 'n_below_p5', 'rerouting')} for s, d in out['states'][v].items()} for v in out['states']}, indent=1))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'run':
        from multiprocessing import Pool
        with Pool(2) as p: p.map(run, [int(s) for s in sys.argv[2:]] or SEEDS)
        sys.exit()
    summary()
