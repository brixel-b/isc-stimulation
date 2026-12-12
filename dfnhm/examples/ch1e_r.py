"""CH1e-R: the CH1e readings recomputed over RML1 posterior samples (pre-declared in the CH1e pre-registration, 11 Dec 19:15: "once RML1
exists, the CH1e readings are recomputed over 10 RML samples per RML network (CH1e-R, same rules)").
Fixed here before running (12 Dec, after RML1 results, before any CH1e-R output):
  - networks: the 4 RML1 networks (36, 46, 39, 27); samples: RML1 refits k = 0..9 (central-difference set, out/rml1/main_r{s}_k{k:02d}_ctr.json);
    each sample replaces the INV1 stage-2 best fit x2 (stage-1 x1 unchanged, as in RML1); everything else exactly as ch1e_channeling.run
    (amendment 4 code, tag ch1e-amend4-2026-12-11).
  - null: the CH1c permutation distribution of each network (as in CH1e).
  - "same rules" scaled to 40 (network, sample) states by the same proportion as 11/14 (0.786): >= 32/40.
    POWER OK if PC1 or PC2 has O below the p5 null in >= 32/40; a local state is admissible if its RMS ratio <= 1.10 in >= 32/40;
    concentration CHANNELISED / DE-CHANNELISED if |median dlogC| > 0.05 with >= 32/40 of the same sign; rerouting REROUTED BEYOND
    RANDOM if >= 32/40 below p5; verdict logic as CH1e.
  - the CH1c reproduction check does not apply (POST differs from INV1 best fit).
  python ch1e_r.py run   -> out/ch1e_r/k{kk}/ch1e_r{seed}.json  (refuses to overwrite)
  python ch1e_r.py       -> figures_out/ch1e_r_summary.json     (refuses to overwrite)"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); os.chdir(HERE)
import ch1e_channeling as E
NETS = [36, 46, 39, 27]; KS = range(10); OUTR = os.path.join(HERE, 'out', 'ch1e_r'); SUM = 'figures_out/ch1e_r_summary.json'; RULE = 32


def one(job):
    seed, k = job
    import adjoint_loc_v1 as A, numpy as np
    x1, _ = A.load_state(seed); xs = np.array(json.load(open(os.path.join(HERE, 'out', 'rml1', f'main_r{seed}_k{k:02d}_ctr.json')))['x'])
    A.load_state = lambda s, _x1=x1, _xs=xs: (_x1, _xs)
    E.OUT = os.path.join(OUTR, f'k{k:02d}'); E.run(seed); return seed, k


def summary():
    assert not os.path.exists(SUM), f'{SUM} exists'
    C = {s: json.load(open(os.path.join(E.CH1C, f'ch1c_r{s}.json'))) for s in NETS}
    R = [(s, k, json.load(open(os.path.join(OUTR, f'k{k:02d}', f'ch1e_r{s}.json')))) for s in NETS for k in KS]
    out = dict(n_states=len(R), rule=RULE, admissibility={}, states={})
    for st in E.STATES_LOCAL:
        ok = [r['admissibility'][st]['admissible'] for _, _, r in R]
        out['admissibility'][st] = dict(n_admissible=int(sum(ok)), ratio_median=float(np.median([r['admissibility'][st]['ratio'] for _, _, r in R])))
    for var in ('iii', 'ii'):
        out['states'][var] = {}
        for st in ('POST_INV1',) + E.STATES_LOCAL + (('PC1', 'PC2') if var == 'iii' else ()):
            dC, below, Om = [], [], []
            for s, k, r in R:
                d = np.nanmedian([E.lg(r[var]['PRE'][x]['dQ'], r[var][st][x]['dQ']) for x in E.SOURCES]); O = np.nanmedian([r[var][st][x]['O'] for x in E.SOURCES])
                po = np.array([np.nanmedian([pp[x]['O'] for x in E.SOURCES]) for pp in C[s][var]['PERM']])
                dC.append(d); Om.append(O); below.append(bool(O < np.nanpercentile(po, 5)))
            dC = np.array(dC); med = float(np.nanmedian(dC))
            conc = 'CHANNELISED' if (med > .05 and (dC > 0).sum() >= RULE) else 'DE-CHANNELISED' if (med < -.05 and (dC < 0).sum() >= RULE) else 'NO CLEAR CHANGE'
            out['states'][var][st] = dict(dlogC_median=med, n_pos=int((dC > 0).sum()), concentration=conc, moved_share_median=float(1 - np.nanmedian(Om)),
                                          n_below_p5=int(sum(below)), rerouting='REROUTED BEYOND RANDOM' if sum(below) >= RULE else 'NOT BEYOND RANDOM',
                                          by_network={str(s): dict(dlogC_median=float(np.nanmedian(dC[[i for i, (ss, _, _) in enumerate(R) if ss == s]])),
                                                                   n_below_p5=int(sum(b for (ss, _, _), b in zip(R, below) if ss == s))) for s in NETS})
    s3, s2 = out['states']['iii'], out['states']['ii']
    power = any(s3[p]['rerouting'] == 'REROUTED BEYOND RANDOM' for p in ('PC1', 'PC2'))
    adm = [st for st in E.STATES_LOCAL if out['admissibility'][st]['n_admissible'] >= RULE]
    def nc(d, st): return d[st]['concentration'] == 'NO CLEAR CHANGE' and d[st]['rerouting'] == 'NOT BEYOND RANDOM'
    v = 'METRICS NOT DIAGNOSTIC' if not power else 'HEADLINE FAILS' if any(not nc(s3, st) for st in adm) else 'HEADLINE HOLDS' if adm and all(nc(s3, st) and nc(s2, st) for st in adm) else 'INCONCLUSIVE'
    out['readings'] = dict(POWER_OK=power, admissible_states=adm, VERDICT=v)
    json.dump(out, open(SUM, 'x'), indent=1, default=float); print(json.dumps(out['readings'], indent=1))
    print(json.dumps({v_: {st: {kk: d[kk] for kk in ('dlogC_median', 'concentration', 'moved_share_median', 'n_below_p5', 'rerouting')} for st, d in out['states'][v_].items()} for v_ in out['states']}, indent=1))
    print(json.dumps(out['admissibility']))


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'run':
        from multiprocessing import Pool
        with Pool(2, maxtasksperchild=1) as p:
            for s, k in p.imap_unordered(one, [(s, k) for s in NETS for k in KS]): print('done', s, k, flush=True)
        sys.exit()
    summary()
