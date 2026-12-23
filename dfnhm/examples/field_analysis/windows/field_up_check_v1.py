"""Field check of the closed-edge (upward) rule (edge_lib.up_early; 23 Dec 2026; DESCRIPTIVE). Applies the rule to the field records in
their own TW windows (same processing as windows.py: windows_lib.process), pre and post, to see how often the field itself shows the
signature. The rule is only usable as a model check if the field rate is low.
usage (from dfnhm/examples): python3 field_analysis/windows/field_up_check_v1.py -> out/field_up_check_v1.json"""
import os, sys, json, numpy as np, pandas as pd
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); os.chdir(EX); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
os.environ.setdefault("FLD3_RAW", "/home/claude/audit_work/raw_a1")
import fld3 as F3, windows_lib as WL, edge_lib as EL
FN = os.path.join(EX, "out", "field_up_check_v1.json"); assert not os.path.exists(FN)
P = pd.read_csv(os.path.join(EX, "out", "fld3_a1", "pairs.csv")); W = pd.read_csv(os.path.join(EX, "out", "windows", "pairs.csv")).set_index(["source", "obs"])
C = {}; out = []
for x in P.itertuples():
    for c, test, Q, sg, cls in (("pre", x.source, x.Qpre, x.pre_sigma, x.pre_3), ("post", x.post_test, x.Qpost, x.post_sigma, x.post_3)):
        if cls != "RESPONDS" or not np.isfinite(sg): continue
        w = W.loc[(x.source, x.obs)]
        if not bool(w.get(f"usable_{c}", False)): continue
        k = (c, x.source, test)
        if k not in C: C[k] = F3.load(c, x.source, test)
        t, v = C[k][x.obs]; R = WL.process(t, v, Q, sg, x.tstar)
        out.append(dict(source=x.source, obs=x.obs, epoch=c, ton=R["ton"], tend=R["tend"], up=bool(EL.up_early(R["tb"], R["pb"], R["ton"], R["tend"]))))
D = pd.DataFrame(out); res = dict(rule=EL.__doc__.split("\n")[1:4], n=len(D), by_epoch={e: dict(n=int((D.epoch == e).sum()), up=int(D[D.epoch == e].up.sum())) for e in ("pre", "post")},
                                  flagged=D[D.up][["source", "obs", "epoch"]].values.tolist())
json.dump(res, open(FN, "x"), indent=1, default=str); print(json.dumps(res["by_epoch"]), res["flagged"])
