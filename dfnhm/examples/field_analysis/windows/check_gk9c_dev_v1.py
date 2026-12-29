"""check_gk9c_dev_v1 (29 Dec 2026, gk9c_prereg.md development check, states only, before the tag): checks C-a, C-b, C-d, C-e on
out/scen_gk9_v28_dev (built with --states-only; no transient run, no cross-hole feature computed).
  C-a  every interval's gain within 0.01 log of its target in G2 and GK9o2m, except GK9o2m cases flagged 'bridge_exceeds_target'
  C-b  K9o2 bridges vs the frozen scen_gk9_v26 bridges (descriptive: the conditioning changed at six intervals, MA3)
  C-d  network 27 built twice (second copy in argv[1]) gives identical apertures and storage (max relative difference)
  C-e  pre' interval T equals its conditioning target at every interval (max |log difference|)
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B check_gk9c_dev_v1.py <repeat dir> -> out/scen_gk9_v28_dev/checks_v1.json"""
import os, sys, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D = os.path.join(EX, "out", "scen_gk9_v28_dev", "v16u8")
FN = os.path.join(EX, "out", "scen_gk9_v28_dev", "checks_v1.json"); assert not os.path.exists(FN)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; out = dict(Ca=[], Cb={}, Ce={})
for sd in SEEDS:
    r = json.load(open(os.path.join(D, f"r{sd}.json"), encoding="utf-8")); o = json.load(open(os.path.join(EX, "out", "scen_gk9_v26", "v16u8", f"r{sd}.json"), encoding="utf-8"))
    for st in ("G2", "GK9o2m"):
        g = r["gm"][st]
        for h, e in g["err"].items():
            fl = g.get("flags", {}).get(h, ""); out["Ca"].append(dict(seed=sd, state=st, stim=h, gain=g["gains"][h], target=g["targets"][h], err=e, flag=fl, ok=abs(e) <= 0.0100001 or fl == "bridge_exceeds_target"))
    old = o["seal"]["k9"]; new = r["k9"]
    out["Cb"][sd] = {h: dict(old=(old[h].get("target"), round(old[h].get("gain", 0), 4), round(old[h].get("sealed_len", 0), 2)),
                             new=(new[h].get("target"), round(new[h].get("gain", 0), 4), round(new[h].get("sealed_len", 0), 2)),
                             same_target=old[h].get("target") == new[h].get("target")) for h in new}
    out["Ce"][sd] = max(abs(c["dev"]) for c in r["conditioning"].values() if "dev" in c)
    out.setdefault("all_sealed_intervals", {})[sd] = [k for k, c in r["conditioning"].items() if c["all_sealed"]]
a = np.load(os.path.join(D, "seg_27.npz")); b = np.load(os.path.join(sys.argv[1], "v16u8", "seg_27.npz"))
out["Cd"] = {k: float(np.max(np.abs(a[k] - b[k]) / np.maximum(np.abs(a[k]), 1e-300))) for k in a.files}
out["Cd_max"] = max(out["Cd"].values()); ra = json.load(open(os.path.join(D, "r27.json"))); rb = json.load(open(os.path.join(sys.argv[1], "v16u8", "r27.json")))
out["Cd_bridges_identical"] = ra["k9"] == rb["k9"]
out["summary"] = dict(Ca_pass=all(c["ok"] for c in out["Ca"]), Ca_n=len(out["Ca"]), Ca_flagged=[(c["seed"], c["stim"], round(c["gain"], 3), c["target"]) for c in out["Ca"] if c["flag"]],
                      Ca_max_abs_err_unflagged=max(abs(c["err"]) for c in out["Ca"] if not c["flag"]), Ce_max=max(out["Ce"].values()), Cd_max=out["Cd_max"],
                      Cd_bridges_identical=out["Cd_bridges_identical"], Cb_n_same=sum(v["same_target"] for d in out["Cb"].values() for v in d.values()), Cb_n=sum(len(d) for d in out["Cb"].values()))
json.dump(out, open(FN, "x", encoding="utf-8"), indent=1, default=str)
print(json.dumps(out["summary"], indent=1))
for sd, d in out["Cb"].items(): print(sd, {h: (v["old"][0], v["new"][0], v["old"][1], v["new"][1]) for h, v in d.items() if not v["same_target"] or v["old"][0]})
