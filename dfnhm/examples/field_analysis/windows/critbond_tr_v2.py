"""critbond_tr_v2 (30 Dec 2026, 12:20) = critbond_tr_v1 with one implementation fix before any reading: the TIED flag is cast to bool
before negation (v1 stopped at the summary: object column with NaN for not-connected pairs; its CSVs are kept in out/critbond_tr_v1).
--- v1 docstring ---
critbond_tr_v1 (30 Dec 2026; v16u9_prereg.md part 4b, commit 355118f4): critical-bond types of the field pairs before stimulation
with the TIE-ROBUST rule, for v16u8 (sitesec_v16, out/scen_gk9_v28) and v16u9 (sitesec_v17 + LINK_FILE, out/scen_gk9_v29_link).
Rule: graph of segments with T >= 1e-14; between two nodes the parallel edge with the largest key is kept, key = (round(log10 T, 9),
-segment id); maximum spanning tree by Kruskal over edges sorted by that key (descending), union-find; bottleneck of the tree path =
edge with the smallest (round(log10 T, 9), segment id); TIED if another path edge has the same rounded log T and a different type.
Types and readings as onsetscale_c C1b (core, background-long >= 8 m, background-short, damage, borehole; LONG-FRACTURE CONTROL /
SMALL-FRACTURE CONTROL / MIXED), plus the share of core bonds and the critlink classes (core:<name>, link:S3.1-S3.2, ...).
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B critbond_tr_v2.py VARIANT (v16u8|v16u9) -> out/critbond_tr_v2/<VARIANT>.*"""
import os, sys, json, hashlib, numpy as np, pandas as pd
VAR = sys.argv[1]; assert VAR in ("v16u8", "v16u9")
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
ENV = dict(P2N_BC="noflow", IV_T0="refit_v2", OVR_SITESEC="sitesec_v16" if VAR == "v16u8" else "sitesec_v17")
if VAR == "v16u9": ENV["LINK_FILE"] = os.path.join(EX, "out", "link_inj2p4_v1.json")
os.environ.update(ENV); SD_DIR = os.path.join(EX, "out", "scen_gk9_v28" if VAR == "v16u8" else "scen_gk9_v29_link", "v16u8")
OUT = os.path.join(EX, "out", "critbond_tr_v2"); os.makedirs(OUT, exist_ok=True); F_C, F_S = (os.path.join(OUT, f"{VAR}.{e}") for e in ("csv", "json"))
for f in (F_C, F_S): assert not os.path.exists(f), f
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; TMIN = 1e-14; LONG = 8.0
ON = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
ONP = ON[(ON.campaign == "before") & np.isfinite(ON.t_field) & (ON.t_field > 0)][["source", "obs"]].drop_duplicates()

def find(par, x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x

rows = []
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    assert fw.Z.__name__ == ENV["OVR_SITESEC"]
    Z = np.load(os.path.join(SD_DIR, f"seg_{sd}.npz")); assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj), "network differs from states"
    pop = CAP["pop"]; fid = np.asarray(net.seg_fid); flen = np.asarray(net.fr.length, float); zone = np.asarray(net.fr.zone)
    T = float(Z["rho_g"]) * Z["b_pre"] ** 3 / (12 * float(Z["mu"])); lr = np.round(np.log10(np.maximum(T, 1e-300)), 9)
    corename = {f: fw.Z.FNAMES[zone[f]] for f in np.unique(fid) if str(pop[f]) == "core"}
    cnodes = {}
    for f, nm in corename.items():
        m = fid == f; cnodes.setdefault(nm, set()).update(si[m].tolist() + sj[m].tolist())
    def typ(e):
        p = str(pop[fid[e]])
        return ("background-long" if flen[fid[e]] >= LONG else "background-short") if p == "background" else p
    def cls(e):
        f = int(fid[e]); p = str(pop[f])
        if p == "core": return f"core:{corename[f]}"
        if p == "borehole": return "borehole"
        m = fid == f; nn = set(si[m].tolist() + sj[m].tolist()); touched = sorted(n for n, cs in cnodes.items() if nn & cs); fams = sorted({x[:2] for x in touched})
        if {"S3.1", "S3.2"} <= set(touched): return "link:S3.1-S3.2"
        if fams == ["S1", "S3"]: return "link:S1-S3"
        if len([x for x in touched if x[:2] == "S1"]) >= 2: return "link:S1-S1"
        return f"touch:{touched[0]}" if len(touched) == 1 else "free"
    # parallel edges: keep the largest key (rounded log T, then smallest segment id)
    best = {}
    for e in np.flatnonzero(T >= TMIN):
        a, b = int(si[e]), int(sj[e])
        if a == b: continue
        k = (a, b) if a < b else (b, a); cand = (lr[e], -int(e))
        if k not in best or cand > best[k][0]: best[k] = (cand, int(e))
    E = sorted(((key, e, k) for k, (key, e) in best.items()), reverse=True)   # descending key: largest rounded log T first, ties by smaller id
    par = {}; adj = {}
    for key, e, (a, b) in E:
        par.setdefault(a, a); par.setdefault(b, b); ra, rb = find(par, a), find(par, b)
        if ra != rb: par[ra] = rb; adj.setdefault(a, []).append((b, e)); adj.setdefault(b, []).append((a, e))
    comp_root = lambda x: find(par, x) if x in par else None
    for s_name, o_name in zip(ONP.source, ONP.obs):
        if s_name not in net.wells or o_name not in net.wells: continue
        s, t = int(net.wells[s_name]), int(net.wells[o_name]); rec = dict(seed=sd, source=s_name, obs=o_name)
        if comp_root(s) is None or comp_root(t) is None or comp_root(s) != comp_root(t): rec.update(type="not connected"); rows.append(rec); continue
        prev = {s: (None, None)}; stack = [s]
        while stack:
            u = stack.pop()
            if u == t: break
            for v, e in adj.get(u, ()):
                if v not in prev: prev[v] = (u, e); stack.append(v)
        es = []; u = t
        while prev[u][0] is not None: es.append(prev[u][1]); u = prev[u][0]
        k = min(es, key=lambda e: (lr[e], e)); ty = typ(k)
        tied = any(e != k and lr[e] == lr[k] and typ(e) != ty for e in es)
        rec.update(type=ty, cls=cls(k), tied=bool(tied), logT=float(lr[k]), length=float(flen[fid[k]]), n_path=len(es))
        rows.append(rec)
    print(VAR, sd, "done", flush=True)
D = pd.DataFrame(rows); D.to_csv(F_C, index=False, encoding="utf-8")
Cn = D[D.type != "not connected"].copy(); Cn["tied"] = Cn["tied"].astype(bool); c = Cn.type.value_counts(); n = int(len(Cn)); sh = {k: float(v / n) for k, v in c.items()}
small = sh.get("damage", 0) + sh.get("background-short", 0)
rd = "LONG-FRACTURE CONTROL" if c.idxmax() == "background-long" else ("SMALL-FRACTURE CONTROL" if small > 0.5 else "MIXED")
S = dict(variant=VAR, prereg="v16u9_prereg.md part 4b (commit 355118f4); onsetscale_prereg.md C1b rules", n_connected=n, n_not_connected=int((D.type == "not connected").sum()),
         counts={k: int(v) for k, v in c.items()}, shares=sh, reading_C1b=rd, core_share=sh.get("core", 0.0), tied_share=float(Cn.tied.mean()),
         core_share_untied=float((Cn[~Cn.tied].type == "core").mean()), classes={k: int(v) for k, v in Cn.cls.value_counts().items()},
         qc=dict(settings=qc.settings(), env=ENV, seeds=SEEDS, tmin=TMIN, long_m=LONG,
                 inputs={p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ["out/onset_distance_v1.csv"] + [os.path.relpath(os.path.join(SD_DIR, f"seg_{sd}.npz"), EX) for sd in SEEDS]}))
json.dump(S, open(F_S, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1, default=float))
