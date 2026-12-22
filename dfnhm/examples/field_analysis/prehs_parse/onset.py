import pandas as pd, numpy as np
d = pd.read_pickle(__import__("os").environ.get("PREHS_PKL", "/home/claude/audit_work/prehs/prehs_inj_clean.pkl"))
def onset(col, t_ref, pre=300, look=900, k=5, floor=0.3, hold=10):
    """first sample after t_ref-60 s where the source pressure stays > baseline + max(k*sd, floor) for `hold` s; returns the sample before it"""
    b = d.loc[t_ref - pd.Timedelta(seconds=pre): t_ref - pd.Timedelta(seconds=60), col]; base, sd = b.median(), b.diff().std() / np.sqrt(2)
    w = d.loc[t_ref - pd.Timedelta(seconds=60): t_ref + pd.Timedelta(seconds=look), col]; up = (w - base > max(k * sd, floor)).astype(int)
    run = up.rolling(hold).sum() == hold
    if not run.any(): return None, base, sd
    i = w.index.get_loc(run.idxmax()) - hold + 1; return w.index[max(i - 1, 0)], base, sd
