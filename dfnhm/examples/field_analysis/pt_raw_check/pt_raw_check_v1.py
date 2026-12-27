"""pt_raw_check_v1 (28 Dec 2026, DESCRIPTIVE): recompute pre/post pulse-test transmissivity of the six stimulated intervals from
Bernard's individual-test tables (postHS_pt.zip, uploaded 28 Dec) and compare with isc_in/src/data/pre_post_interval_k.csv.
Pre: SciAdv_preHsPulstests_injectionInterval.xlsx (col 6 = T_jgr_2 per test, as in prehs_permanent_setup_pt_overview_check.xlsx).
Post: posths_pt_summary.txt, trans_1 (observed compliance c_obs). Gains in T only (no T->k conversion, so interval length cancels).
usage (from the repository root): python3 -I dfnhm/examples/field_analysis/pt_raw_check/pt_raw_check_v1.py <extracted postHS_pt dir>"""
import sys, json, warnings
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4]; sys.path[:0] = [str(ROOT)]
from paths import OUT, FIELD_DATA
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")
D = Path(sys.argv[1]); OCSV = OUT / "pt_raw_check_v1.csv"; OJ = OUT / "pt_raw_check_v1.json"
assert not OCSV.exists() and not OJ.exists()
IV = ["inj1p1", "inj1p2", "inj1p3", "inj1p4", "inj1p5", "inj2p1"]
pre = pd.read_excel(D / "SciAdv_preHsPulstests_injectionInterval.xlsx", header=None).dropna(subset=[1])[[1, 4, 6]]
pre.columns = ["int", "L", "T"]
post = pd.read_csv(D / "posths_pt_summary.txt", sep="\t", encoding="utf-8"); post.columns = [c.strip() for c in post.columns]
K = pd.read_csv(FIELD_DATA / "pre_post_interval_k.csv", index_col=0, encoding="utf-8")
M = json.loads((OUT / "additive_model_v1.json").read_text(encoding="utf-8"))["grimsel"]; J = dict(zip(M["intervals"], zip(M["logT0"], M["G_original"])))
rows = []
for iv in IV:
    a = np.log10(pre.loc[pre["int"] == iv, "T"].astype(float)); b = post[post["int"] == iv]; lb = np.log10(b["trans_1"])
    rows.append(dict(interval=iv, n0=len(a), L_pre=float(pre.loc[pre["int"] == iv, "L"].iloc[0]), L_post=float(b["length"].iloc[0]),
                     logT0=a.mean(), sd0=a.std(ddof=1), n1=len(b), logT1=lb.mean(), sd1=lb.std(ddof=1), post_tests=" ".join(b["test"]),
                     G_raw=lb.mean() - a.mean(), logT0_used=J[iv][0], G_used=J[iv][1], n1_used=int(K.loc[iv, "n1"]), se1_used=K.loc[iv, "se1"]))
R = pd.DataFrame(rows).set_index("interval"); R["dG"] = R.G_raw - R.G_used; R["dlogT0"] = R.logT0 - R.logT0_used
R.to_csv(OCSV, encoding="utf-8"); print(R.round(3).to_string())
out = {}
for lab, x, g in (("used", R.logT0_used, R.G_used), ("raw", R.logT0, R.G_raw)):
    r = stats.linregress(x, g); C = 9810 / (12 * 1.2e-3); b0 = np.cbrt(10 ** x / C) * 1e6
    out[lab] = dict(slope=r.slope, slope_se=r.stderr, R2=r.rvalue ** 2, p=r.pvalue, db_um=list(np.round(b0 * (10 ** (g / 3) - 1), 1)))
r = stats.linregress(R.logT0.drop("inj1p1"), R.G_raw.drop("inj1p1")); out["raw_without_inj1p1"] = dict(slope=r.slope, slope_se=r.stderr, R2=r.rvalue ** 2, p=r.pvalue)
OJ.write_text(json.dumps(out, indent=1), encoding="utf-8"); print(json.dumps(out, indent=1))
