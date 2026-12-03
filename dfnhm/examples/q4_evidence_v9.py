"""Q4 evidence tables (definitions logged 4 Dec 2026 00:50 before computing; option 1 approved 00:36).
Part 1: one row per stimulation. Part 2: interval categories A-D (pressurised during stimulation x lasting pulse-test change).
Part 3: interval pairs (no category) with field dlogD and v9 results. Inputs: hs_pressure_response.csv, fbg_hs_windows.csv (rawcri),
aperture_all_intervals.csv, v9_seis_reach.csv, q1_distance.csv, q2_direct_indirect.csv, v9 held-out runs."""
import glob, re, pickle, sys, numpy as np, pandas as pd
import analyse_v7 as V
RAW = sys.argv[1] if len(sys.argv) > 1 else '/home/claude/rawcri'
O = 'out/concept_campaign'; ORDER = ['HS2', 'HS4', 'HS5', 'HS3', 'HS8', 'HS1']
INJ = dict(HS2='inj1p1', HS3='inj1p2', HS5='inj1p3', HS4='inj1p4', HS8='inj1p5', HS1='inj2p1')
ZONE = dict(inj1p1='S1.2', inj1p2='S1.1', inj1p3='S3.2', inj1p4='S3.1', inj1p5='S1.0', inj2p1='S1.3')
H = pd.read_csv(f'{RAW}/stim/hs_pressure_response.csv'); H['resp'] = H.max_dp_kPa > 10 * H.noise_kPa
FB = pd.read_csv(f'{RAW}/stim/fbg_hs_windows.csv')
AP = pd.read_csv('../../data/aperture_all_intervals.csv', index_col=0); AP['dlogT'] = 3 * np.log10(AP.b1_um / AP.b0_um)
SR = pd.read_csv(f'{O}/v9_seis_reach.csv').set_index('stim')
R = {int(re.findall(r'_(\d+)\.pkl', f)[0]): pickle.load(open(f, 'rb')) for f in glob.glob(f'{O}/site_v9_test_parts/patch_[0-9]*.pkl')}
s = sorted(R); key = lambda c: c.lower().replace('_', 'p')
rows = []
for h in ORDER:
    g = H[(H.hs == h) & H.resp].sort_values('max_dp_kPa', ascending=False)
    fb = FB[FB.hs == h]; k = fb.d_end.abs().idxmax() if len(fb) else None
    m = np.nanmedian(np.nanmean(V.arr(R, s, h, 1)[:, V.U], 1))
    rows.append(dict(stim=h, interval=INJ[h].upper().replace('P', '.P', 1), zone=ZONE[INJ[h]],
                     responding='; '.join(f"{c.replace('_', '.')} {v / 1e3:.2f} MPa" if v >= 1000 else f"{c.replace('_', '.')} {v:.0f} kPa" for c, v in zip(g.channel, g.max_dp_kPa)) or 'none',
                     n_events=int(SR.loc[h, 'n']), ev_d50_m=SR.loc[h, 'd50'], ev_d95_m=SR.loc[h, 'd95'],
                     fbg_largest_residual=(f"{fb.loc[k, 'bh']} {fb.loc[k, 'depth']:.1f} m: {fb.loc[k, 'd_end']:+.2f}" if k is not None else 'n/a'),
                     pulse_dlogT=round(AP.loc[INJ[h], 'dlogT'], 2), v9_cum_dlogD=round(m, 2)))
P1 = pd.DataFrame(rows); P1.to_csv(f'{O}/q4_part1_stimulations.csv', index=False)
TH = 0.3; rows = []
for iv in ['prp1p1', 'prp1p2', 'prp1p3', 'prp2p1', 'prp2p2', 'prp3p1', 'prp3p2']:
    ch = iv[:4].upper() + '_' + iv[-1]; g = H[(H.channel == ch) & H.resp]
    pres = len(g) > 0; d = AP.loc[iv, 'dlogT']; chg = abs(d) > TH
    cat = 'A' if pres and chg else 'B' if pres else 'C' if chg else 'D'
    rows.append(dict(interval=iv.upper()[:4] + '.' + iv.upper()[4:], group='monitoring', pressurised_by=', '.join(g.hs) or 'none',
                     peak=f"{g.max_dp_kPa.max():.0f} kPa" if pres else '-', pulse_dlogT=round(d, 2), changed=chg, category=cat, borderline=abs(abs(d) - TH) < 0.1))
for iv in ['inj2p2', 'inj2p3', 'inj2p5']:
    d = AP.loc[iv, 'dlogT']; rows.append(dict(interval=iv.upper()[:4] + '.' + iv.upper()[4:], group='not recorded during stimulation', pressurised_by='not recorded',
                                             peak='-', pulse_dlogT=round(d, 2), changed=abs(d) > TH, category='-', borderline=abs(abs(d) - TH) < 0.1))
for h in ORDER:
    iv = INJ[h]; d = AP.loc[iv, 'dlogT']; rows.append(dict(interval=iv.upper()[:4] + '.' + iv.upper()[4:], group='stimulated', pressurised_by=f'{h} (injection)',
                                                          peak='-', pulse_dlogT=round(d, 2), changed=abs(d) > TH, category='A (by construction)', borderline=False))
P2 = pd.DataFrame(rows); P2.to_csv(f'{O}/q4_part2_intervals.csv', index=False)
Q1 = pd.read_csv(f'{O}/q1_distance.csv'); Q2 = pd.read_csv(f'{O}/q2_direct_indirect.csv')
dr = Q2.groupby(['source', 'obs']).direct_pre.apply(lambda x: x.dropna().astype(bool).mean()).rename('direct_frac').reset_index()
P3 = Q1[Q1.usable].merge(dr, on=['source', 'obs'], how='left')[['source', 'obs', 'endpoint_stim', 'd_link', 'field', 'v9', 'v9_n', 'C1', 'direct_frac']]
P3.to_csv(f'{O}/q4_part3_pairs.csv', index=False)
pd.set_option('display.width', 250); print(P1.to_string(index=False)); print(); print(P2.to_string(index=False)); print(); print(P3.round(2).to_string(index=False))
