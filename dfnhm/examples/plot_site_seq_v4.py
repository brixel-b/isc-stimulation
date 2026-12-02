import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]  # project root
import os
"""Site-specific section: path figures in the same layout as plot_seq.py (both stimulation rules) + S/T link figure."""
import glob, pickle, json, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import concept_campaign as cc
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']; DATE = dict(HS2='8 Feb', HS4='9 Feb', HS5='10 Feb', HS3='13 Feb', HS8='14 Feb', HS1='15 Feb')
R90 = dict(HS4=3.1, HS2=7.2, HS3=9.6, HS5=11.3, HS8=12.1, HS1=15.1)
P = pd.read_csv(str(_ROOT / "data") + '/cri_paired_D.csv'); KEYS = list(zip(P.source, P.obs))
FLD = dict(cc.FIELD); FLD.update(resp_pre=0.366, resp_post=0.473, new=0.143, lost=0.036, up=np.nan, down=np.nan); FLD['dS'] = float(np.log10(P.S1 / P.S0).median()); FLD['dT'] = float(np.log10(P.T1 / P.T0).median()); FLD['dD'] = float(np.log10(P.D1 / P.D0).median())
COL = dict(events_rot='#8a8a8a', events='#d1651f'); NAME = dict(events_rot='rotated event clouds (null)', events='openings at catalogue events')
def load(mode):
    import re
    return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{cc.OUT}/site{os.environ.get('SITE_TAG', '_v3')}_parts/{mode}_[0-9]*.pkl')}
def q(v): v = np.array(v, float); v = v[np.isfinite(v)]; return np.percentile(v, [10, 50, 90]) if len(v) else [np.nan] * 3
def linkchg(R, s, h, i):   # field links: median log change (i: 1 D, 2 S, 3 T)
    L0, L1 = R[s]['links0'], R[s]['snaps'][h]['links']
    v = [np.log10(L1[k][i] / L0[k][i]) for k in KEYS if L0[k][0] and L1[k][0] and L0[k][i] > 0 and L1[k][i] > 0]
    return np.median(v) if v else np.nan
RS = {m: load(m) for m in ('events_rot', 'events')}
x = np.arange(7); lab = ['pre'] + [f'{h}\n{DATE[h]}' for h in ORDER]; dx = dict(events_rot=-0.08, events=0.08)
MET = [('resp_post', 'a  pairs responding (7 sources × 16 receivers)', 'resp_pre'), ('new', 'b  new links', None), ('up', 'c  strengthened', None), ('down', 'd  weakened', None), ('dlog_tc', 'e  Δ mean log t_c', None)]
fig, axs = plt.subplots(2, 3, figsize=(16, 9), layout='constrained'); axs = axs.ravel()
for i, (k, name, k0) in enumerate(MET):
    a = axs[i]
    for mode, R in RS.items():
        seeds = sorted(R); vals = []
        for st in ['pre'] + ORDER:
            if st == 'pre': vals.append(q([R[s]['snaps'][ORDER[0]]['m'][k0] for s in seeds]) if k0 else [0, 0, 0])
            else: vals.append(q([R[s]['snaps'][st]['m'][k] for s in seeds]))
        vals = np.array(vals); a.fill_between(x + dx[mode], vals[:, 0], vals[:, 2], color=COL[mode], alpha=0.13, lw=0)
        a.plot(x + dx[mode], vals[:, 1], 'o-', color=COL[mode], lw=2, ms=5, label=f'model, {NAME[mode]} (median, 10–90%)')
    if np.isfinite(FLD[k]): a.plot(6.45, FLD[k], '*', ms=16, color='#ffd23f', mec='k', label='field (after all six, same 112 pairs)')
    if k0: a.plot(-0.3, FLD[k0], '*', ms=16, color='#ffd23f', mec='k')
    a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_title(name, loc='left', fontsize=10.5); a.set_xlim(-0.5, 6.7)
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
axs[0].legend(fontsize=7.5, loc='lower right')
a = axs[5]
for mode, R in RS.items():
    seeds = sorted(R); prev = np.zeros(len(seeds)); prevD = np.zeros(len(seeds))
    for h in ORDER:
        curD = np.array([linkchg(R, s, h, 1) for s in seeds]); inc = np.nanmedian(curD - prevD); prevD = curD
        a.plot(R90[h], inc, 'o' if mode == 'events' else 's', color=COL[mode], ms=9 if mode == 'events' else 7, mfc=COL[mode] if mode == 'events' else 'white', mew=1.6)
        if mode == 'events': a.annotate(h, (R90[h], inc), xytext=(5, 4), textcoords='offset points', fontsize=8)
    a.plot([], [], 'o' if mode == 'events' else 's', color=COL[mode], mfc=COL[mode] if mode == 'events' else 'white', mew=1.6, label=NAME[mode])
a.axhline(0, color='0.7', lw=0.8); a.set_xlabel('seismic cloud radius, 90% of events (m)'); a.set_ylabel('increment of median Δlog D on the field links')
a.legend(fontsize=7.5); a.set_title('f  What each stimulation adds in the real sequence', loc='left', fontsize=10.5)
for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
n = len(RS['events'])
fig.suptitle(f'Site DFN, intervals as line sources: sequential stimulation, {n} networks per rule (real intervals, S1/S3 traces, field protocol, pulse-test T)', fontsize=11.5)
fig.savefig(f'{cc.OUT}/site_stim_path{os.environ.get('SITE_TAG', '_v3')}.png', dpi=130)
fig2, bx = plt.subplots(1, 3, figsize=(16, 4.4), layout='constrained')
for a, i, name, fk in ((bx[0], 2, 'a  median link Δlog S_app', 'dS'), (bx[1], 3, 'b  median link Δlog T', 'dT'), (bx[2], 1, 'c  median link Δlog D', 'dD')):
    for mode, R in RS.items():
        seeds = sorted(R); v = np.array([[0, 0, 0]] + [q([linkchg(R, s, h, i) for s in seeds]) for h in ORDER])
        a.fill_between(x + dx[mode], v[:, 0], v[:, 2], color=COL[mode], alpha=0.13, lw=0); a.plot(x + dx[mode], v[:, 1], 'o-', color=COL[mode], lw=2, ms=5, label=f'model, {NAME[mode]}')
    a.plot(6.45, FLD[fk], '*', ms=16, color='#ffd23f', mec='k', label='field (Theis, after all six)'); a.axhline(0, color='0.7', lw=0.8)
    a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_title(name + ' (36 field links)', loc='left', fontsize=10.5); a.set_xlim(-0.5, 6.7)
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
bx[0].legend(fontsize=7.5, loc='lower left')
fig2.savefig(f'{cc.OUT}/site_stim_STD{os.environ.get('SITE_TAG', '_v3')}.png', dpi=130)
# best-matching seeds (event rule): rms of per-link dlogD against the field
fD = np.log10(P.D1 / P.D0).values; R = RS['events']; sc = {}
for s in R:
    L0, L1 = R[s]['links0'], R[s]['snaps']['HS1']['links']; e = [np.log10(L1[k][1] / L0[k][1]) - fD[j] for j, k in enumerate(KEYS) if L0[k][0] and L1[k][0]]
    sc[s] = (np.sqrt(np.mean(np.square(e))), len(e))
best = sorted([s for s in sc if sc[s][1] >= 24], key=lambda s: sc[s][0])[:3]
print('best seeds (rms dlogD, n links):', [(s, round(sc[s][0], 2), sc[s][1]) for s in best]); json.dump(best, open(f'{cc.OUT}/site_best_seeds{os.environ.get('SITE_TAG', '_v3')}.json', 'w'))
