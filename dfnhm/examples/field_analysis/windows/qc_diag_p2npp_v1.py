"""qc_diag_p2npp_v1.py (2 Jan 2027): DIAGNOSTIC (descriptive, not a result) of the stage-2 QC failures of the recalibration on pre'
(p2n_run_v4.py stopped: 21 cells failed the transient mass balance, all at line 0, shifts +3.5 and +4.0). The log keeps only the first
200 characters of each failure, so the failing source is not recorded. This script rebuilds ONE cell exactly as p2n_run_v4.grid_job does
(same environment, same pre' state) and computes ONLY the transient mass-balance QC of every scored source, on the registered time grid
(t_min 1 s, 12 steps per decade) and on finer grids, to find which source fails and whether the failure is a time-discretisation effect.
It computes no objective and no features: nothing here can inform the choice.
usage (from dfnhm/examples/field_analysis/windows): OMP_NUM_THREADS=1 python3 -I -B qc_diag_p2npp_v1.py SHIFT H LINE SEED OUT.json"""
import os, sys, json
from pathlib import Path
import numpy as np

WD = Path(__file__).resolve().parent; EX = WD.parents[1]; ROOT = EX.parents[1]
sys.path[:0] = [str(WD), str(EX), str(EX.parent), str(ROOT)]
from paths import OUT as OUTROOT  # noqa: E402

sh, H, ln, sd = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); fo = Path(sys.argv[5])
assert fo.is_absolute() and not fo.exists(), fo
LINK = OUTROOT / 'link_inj2p4_v1.json'
os.environ.update(dict(P2N_BC='noflow', OVR_SITESEC='sitesec_v17', IV_T0='refit_v2', LINK_FILE=str(LINK)))   # = p2n_run_v4.ENVV
import p2n_core as C, preprime_v2  # noqa: E402
from dfnhm.qc import transient_qc, settings, TOL_MASS  # noqa: E402

I = C.setup_env('v16u8', dict(M14_SHIFT=sh, H=H, LINE=ln), 160); M = C.Model(I, sd); fw = M.fw; net = fw.m.net
assert fw.Z.__name__ == 'sitesec_v17'
P = preprime_v2.build(fw, sh); b, s = P['b'], P['s']
rw = C.rows(False, M.pairs); srcs = sorted({p[0] for p, k, y in rw})
sol = fw.LT(fw.m, b=b, s=s)
GRIDS = [(1.0, 12), (1.0, 24), (1.0, 48), (0.1, 12), (0.1, 24)]      # (t_min s, steps per decade); first = registered
rec = []
for src in srcs:
    q0, q1, dur = fw.src[src]; Q = fw.PD.FAC * q0 * fw.PD.MLMIN / fw.cc.H
    for t0, pd in GRIDS:
        t = np.asarray(fw.grid(t0, dur, pd)); r = transient_qc(sol, t, {int(net.wells[src]): Q})
        r.update(src=src, t_min=t0, per_decade=pd, n_steps=int(len(t)), t_max=float(t[-1]))
        rec.append({k: (float(v) if isinstance(v, (np.floating, float)) else v) for k, v in r.items()})
        print(f"{src:>8} t_min {t0:>4} per_dec {pd:>3} n {len(t):>4} rel_mass_error {r['rel_mass_error']:.3e} ok {r['ok']}", flush=True)
out = dict(cell=dict(shift=sh, H=H, line=ln, seed=sd), tol_mass=TOL_MASS, settings=settings(), sources=srcs, records=rec,
           min_cell_storage=float(P['min_cell_storage']), n_neg_cells=int(P['n_neg_cells']),
           note='diagnostic only: no objective or feature computed')
fo.write_text(json.dumps(out, indent=1, default=str), encoding='utf-8'); print('wrote', fo)
