"""Print the rate-conversion constants actually used by the v16u8 forward model (PD.FAC, cc.H, MLMIN) and the mechanical height."""
import os, sys, json
REPO = '/home/claude/audit_clone_20261228'; EX = os.path.join(REPO, 'dfnhm', 'examples'); WD = os.path.join(EX, 'field_analysis', 'windows')
os.environ['P2N_BC'] = 'noflow'; os.environ['P2N_TMP'] = sys.argv[1]; sys.path[:0] = [WD, EX, os.path.dirname(EX), os.path.join(EX, 'field_analysis')]
import p2n_core as C
CAL = json.load(open(os.path.join(EX, 'out', 'p2n', 'v16u8_L160_noflow', '2a_choice.json'), encoding='utf-8')); I = C.setup_env('v16u8', CAL, 160)
M = C.Model(I, 27); fw = M.fw
print('RATE_FAC env', os.environ.get('RATE_FAC'), 'PD.FAC', fw.PD.FAC, 'cc.H', fw.cc.H, 'mech.height', fw.m.mech.height, 'CAL H', CAL['H'], 'MLMIN', fw.PD.MLMIN)
q = 50.0; print('Q model per m for 50 mL/min:', fw.PD.FAC * q * fw.PD.MLMIN / fw.cc.H, ' = q*MLMIN/H_cal:', q * fw.PD.MLMIN / CAL['H'])
print('SITE_DX', os.environ.get('SITE_DX'), 'BC', os.environ.get('BC'), 'TIME_SCHEME', os.environ.get('TIME_SCHEME'), 'SS_M', os.environ.get('SS_M'), 'M14_SHIFT', os.environ.get('M14_SHIFT'))
print('n src', len(fw.src), sorted(fw.src.items())[:3]); print('pairs', len(M.pairs), 'missing', M.missing)
print('Model.q == Qpre?', all(abs(M.q[s] - fw.src[s][0]) < 1e-12 for s in M.q))
