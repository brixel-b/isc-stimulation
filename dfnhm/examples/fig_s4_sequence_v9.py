"""Figure S4 for v9 (4 Dec 2026): sequential stimulation, held-out realisations 27-50, targeted zones vs control: other fault zone.
Panels a-e: per-stage metrics saved by the v9 runs (7 sources x 16 receivers = 112 interval pairs, field detection protocol v1.3).
Panel f: increment of the median dlogD added by each stimulation on the 23 usable interval pairs (v12 table) vs the seismic cloud radius R90.
Replaces plot_site_seq_v4.py (v5/v6: openings at catalogue events vs rotated clouds, 48 realisations, old pair table)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2]
import os, glob, re, pickle, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import concept_campaign as cc
FIG = str(_ROOT / 'figures_out')
ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']; DATE = dict(HS2='8 Feb', HS4='9 Feb', HS5='10 Feb', HS3='13 Feb', HS8='14 Feb', HS1='15 Feb')
R90 = dict(HS4=3.1, HS2=7.2, HS3=9.6, HS5=11.3, HS8=12.1, HS1=15.1)
P = pd.read_csv(str(_ROOT / 'data') + '/cri_paired_D_v12.csv'); KEYS = list(zip(P.source, P.obs)); U = P.usable.values.astype(bool)
FLD = dict(cc.FIELD); FLD.update(resp_pre=0.366, resp_post=0.473, new=0.143, lost=0.036, up=np.nan, down=np.nan)
def load(pat): return {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{cc.OUT}/{pat}')}
RS = {'targeted': load('site_v9_test_parts/patch_[0-9]*.pkl'), 'control': load('site_v9_testC1_parts/patch_mis_[0-9]*.pkl')}
COL = dict(targeted='#d1651f', control='#8a8a8a'); NAME = dict(targeted='targeted zones', control='control: other fault zone')
def q(v): v = np.array(v, float); v = v[np.isfinite(v)]; return np.percentile(v, [10, 50, 90]) if len(v) else [np.nan] * 3
def pairchg(R, s, h):   # median dlogD over the usable interval pairs fitted in both states
    L0, L1 = R[s]['links0'], R[s]['snaps'][h]['links']
    v = [np.log10(L1[k][1] / L0[k][1]) for j, k in enumerate(KEYS) if U[j] and L0[k][0] and L1[k][0] and L0[k][1] > 0 and L1[k][1] > 0]
    return np.median(v) if v else np.nan
x = np.arange(7); lab = ['pre'] + [f'{h}\n{DATE[h]}' for h in ORDER]; dx = dict(control=-0.08, targeted=0.08)
MET = [('resp_post', 'a  interval pairs responding (7 sources × 16 receivers)', 'resp_pre'), ('new', 'b  newly responding pairs', None),
       ('up', 'c  pairs with shorter t_c', None), ('down', 'd  pairs with longer t_c', None), ('dlog_tc', 'e  Δ mean log t_c', None)]
fig, axs = plt.subplots(2, 3, figsize=(16, 9), layout='constrained'); axs = axs.ravel()
for i, (k, name, k0) in enumerate(MET):
    a = axs[i]
    for mode in ('control', 'targeted'):
        R = RS[mode]; seeds = sorted(R); vals = []
        for st in ['pre'] + ORDER:
            if st == 'pre': vals.append(q([R[s]['snaps'][ORDER[0]]['m'][k0] for s in seeds]) if k0 else [0, 0, 0])
            else: vals.append(q([R[s]['snaps'][st]['m'][k] for s in seeds]))
        vals = np.array(vals); a.fill_between(x + dx[mode], vals[:, 0], vals[:, 2], color=COL[mode], alpha=0.13, lw=0)
        a.plot(x + dx[mode], vals[:, 1], 'o-', color=COL[mode], lw=2, ms=5, label=f'model, {NAME[mode]} (median, 10–90 %)')
    if np.isfinite(FLD[k]): a.plot(6.45, FLD[k], '*', ms=16, color='#ffd23f', mec='k', label='field (after all six, same 112 pairs)')
    if k0: a.plot(-0.3, FLD[k0], '*', ms=16, color='#ffd23f', mec='k')
    a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_title(name, loc='left', fontsize=10.5); a.set_xlim(-0.5, 6.7)
    for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
axs[0].legend(fontsize=7.5, loc='lower right')
a = axs[5]; inc_tab = {}
for mode in ('control', 'targeted'):
    R = RS[mode]; seeds = sorted(R); prevD = np.zeros(len(seeds))
    for h in ORDER:
        curD = np.array([pairchg(R, s, h) for s in seeds]); inc = np.nanmedian(curD - prevD); prevD = curD; inc_tab[(mode, h)] = inc
        t = mode == 'targeted'
        a.plot(R90[h], inc, 'o' if t else 's', color=COL[mode], ms=9 if t else 7, mfc=COL[mode] if t else 'white', mew=1.6)
        if t: a.annotate(h, (R90[h], inc), xytext=(5, 4), textcoords='offset points', fontsize=8)
    a.plot([], [], 'o' if mode == 'targeted' else 's', color=COL[mode], mfc=COL[mode] if mode == 'targeted' else 'white', mew=1.6, label=NAME[mode])
a.axhline(0, color='0.7', lw=0.8); a.set_xlabel('seismic cloud radius, 90 % of events (m)'); a.set_ylabel('increment of median Δlog D, 23 usable interval pairs')
a.legend(fontsize=7.5); a.set_title('f  What each stimulation adds in the real sequence', loc='left', fontsize=10.5)
for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
n = len(RS['targeted'])
fig.suptitle(f'v9 DFN, intervals as line sources: sequential stimulation, {n} held-out realisations per placement (targeted zones vs control: other fault zone)', fontsize=11.5)
for e in ('png', 'pdf'): fig.savefig(f'{FIG}/figS4_sequence_v9.{e}', dpi=200)
# summary for the log
for k, _, k0 in MET:
    for mode in ('targeted', 'control'):
        R = RS[mode]; s_ = sorted(R)
        pre = np.median([R[s]['snaps'][ORDER[0]]['m'][k0] for s in s_]) if k0 else 0
        print(f'{k:10s} {mode:9s} pre {pre:.3f} after HS1 {np.median([R[s]["snaps"]["HS1"]["m"][k] for s in s_]):+.3f}  field {FLD[k]}')
print({f'{m}:{h}': round(float(v), 3) for (m, h), v in inc_tab.items()})
