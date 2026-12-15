"""A4 (v15_amendment_A4.md, tag v15-A4-prereg-20261215): model environments for P2M and Phase 3 on both conceptual models.
setup(model) sets the model environment exactly as its Phase 2b run (by importing p2_mb / p2_v15), installs the trace-length hook
for the geometric p/p_c on concept_model_v15 (as v15_char.py / mb_r36_metrics.py), and returns (P2 output dir, calibrated F).
Optional tunnel variant (A4 §4): 'TA' (handled by the caller: logT_tunnel - 1) or 'TB' (TUN_BUF 0.5 m via ENV_OVERRIDE)."""
import os, sys, json, importlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
MODELS = {'mb': 'p2_mb', 'v15': 'p2_v15'}

def setup(model, tunnel=None):
    assert model in MODELS and tunnel in (None, 'TA', 'TB')
    P = importlib.import_module(MODELS[model])
    if tunnel == 'TB': os.environ['ENV_OVERRIDE'] = json.dumps({**json.loads(os.environ['ENV_OVERRIDE']), 'TUN_BUF': '0.5'})
    import p2m_metrics as PM, concept_model_v15 as CM
    if not getattr(CM, '_a4_hooked', False):
        _s, _b = CM._seg, CM.build
        def seg(c, strike, l): PM._REC.append(np.asarray(l, float).copy()); return _s(c, strike, l)
        def build(*a, **k): PM._REC.clear(); return _b(*a, **k)
        CM._seg, CM.build, CM._a4_hooked = seg, build, True
    PM.setup_env = lambda: None                      # the v13 environment of the original module must not be applied
    F = float(json.load(open(os.environ['CAL_FILE']))['M14_SHIFT'])
    return P, F

def check_env(fw, tunnel=None):
    """assert the built forward model carries the intended tunnel settings"""
    S = sys.modules[os.environ['SITESEC']]
    assert S.BC == 'tunnel' and S.TUN_BUF == (0.5 if tunnel == 'TB' else 1.5), (S.BC, S.TUN_BUF)
