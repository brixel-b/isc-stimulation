"""coregap (30 Dec 2026; PRE-REGISTERED, coregap_prereg.md, commit c7f18717): critical-bond types of field pairs before stimulation under
changes of the fault-core transmissivities. No flow solved.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B coregap.py -> out/coregap/c_bonds.csv, summary.json"""
import os, sys, json, hashlib, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2").items(): os.environ[k] = v
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "coregap"); os.makedirs(OUT, exist_ok=True); CSV, JS = os.path.join(OUT, "c_bonds.csv"), os.path.join(OUT, "summary.json")
assert not os.path.exists(CSV) and not os.path.exists(JS)
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; TMIN = 1e-14; LONG = 8.0
SCEN = {"BASE": None, "S1+1": ("S1open", +1.0), "S1-1": ("S1open", -1.0), "S1gap-13": ("S1gap", -13.0), "S1gap-12": ("S1gap", -12.0),
        "S3+1": ("S3", +1.0), "S3-1": ("S3", -1.0)}
ON = pd.read_csv(os.path.join(EX, "out", "onset_distance_v1.csv"), encoding="utf-8")
ONP = ON[(ON.campaign == "before") & np.isfinite(ON.t_field) & (ON.t_field > 0)][["source", "obs"]].drop_duplicates()
REF = pd.read_csv(os.path.join(EX, "out", "onsetscale", "c_critbond.csv"), encoding="utf-8"); REF = REF[REF.set == "b"]
rows = []
for sd in SEEDS:
    CAP.clear(); M = C.Model(I, sd); fw = M.fw; net = fw.m.net; si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j)
    Z = np.load(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"seg_{sd}.npz"))
    assert np.array_equal(Z["seg_i"], si) and np.array_equal(Z["seg_j"], sj), "network differs from scen_gk9_v28"
    pop = CAP["pop"]; fid = np.asarray(net.seg_fid); flen = np.asarray(net.fr.length, float); zone = np.asarray(net.fr.zone)
    famf = np.array([fw.Z.FNAMES[z][:2] if z >= 0 else "" for z in zone]); coref = pop == "core"
    seal = np.asarray(net.seg_sealed, bool)
    s1c = coref[fid] & (famf[fid] == "S1"); s3c = coref[fid] & (famf[fid] == "S3")
    T0 = float(Z["rho_g"]) * Z["b_pre"] ** 3 / (12 * float(Z["mu"]))
    for scn, op in SCEN.items():
        T = T0.copy()
        if op is not None:
            kind, v = op
            if kind == "S1open": m = s1c & ~seal; T[m] *= 10 ** v
            elif kind == "S1gap": m = s1c & seal; T[m] = 10 ** v
            else: m = s3c; T[m] *= 10 ** v
        G = nx.Graph()
        for e in np.flatnonzero(T >= TMIN):
            a, b = int(si[e]), int(sj[e])
            if a != b and (not G.has_edge(a, b) or T[e] > G[a][b]["T"]): G.add_edge(a, b, T=float(T[e]), seg=int(e))
        Tm = nx.maximum_spanning_tree(G, weight="T"); comp = {v: k for k, cs in enumerate(nx.connected_components(Tm)) for v in cs}
        for s_name, o_name in zip(ONP.source, ONP.obs):
            if s_name not in net.wells or o_name not in net.wells: continue
            s, t = int(net.wells[s_name]), int(net.wells[o_name]); rec = dict(seed=sd, scenario=scn, source=s_name, obs=o_name)
            if s not in comp or t not in comp or comp[s] != comp[t]: rec["type"] = "not connected"; rows.append(rec); continue
            p = nx.shortest_path(Tm, s, t); es = [Tm[a][b]["seg"] for a, b in zip(p[:-1], p[1:])]
            k = min(es, key=lambda e: (round(float(np.log10(T[e])), 9), e)); pp = str(pop[fid[k]]); L = float(flen[fid[k]])
            ty = ("background-long" if L >= LONG else "background-short") if pp == "background" else pp
            rec.update(type=ty, length=L, logT=float(np.log10(T[k])), family=(famf[fid[k]] if ty == "core" else ""), closed_patch=bool(seal[k]) if ty == "core" else None)
            rows.append(rec)
    print(sd, "done", flush=True)
D = pd.DataFrame(rows); D.to_csv(CSV, index=False, encoding="utf-8")
B = D[D.scenario == "BASE"]; gate_counts = B[B.type != "not connected"].type.value_counts().to_dict(); ref_counts = REF[REF.crit_before != "not connected"].crit_before.value_counts().to_dict()
gate = (gate_counts == ref_counts) and int((B.type == "not connected").sum()) == int((REF.crit_before == "not connected").sum())
S = dict(prereg="coregap_prereg.md (commit c7f18717)", gate_base_reproduces_onsetscale=bool(gate), gate_counts=gate_counts, ref_counts=ref_counts,
         qc=dict(settings=qc.settings(), seeds=SEEDS, scenarios={k: v for k, v in SCEN.items()}, tmin=TMIN,
                 inputs={p: hashlib.sha256(open(os.path.join(EX, p), "rb").read()).hexdigest() for p in ("out/onset_distance_v1.csv", "out/onsetscale/c_critbond.csv")}), scenarios={})
if not gate:
    S["reading"] = "GATE FAILED: BASE does not reproduce onsetscale C1b; no reading"
else:
    for scn in SCEN:
        U = D[D.scenario == scn]; Cn = U[U.type != "not connected"]; n = len(Cn)
        core = Cn[Cn.type == "core"]
        S["scenarios"][scn] = dict(n_connected=n, share_connected=float(n / len(U)), shares={k: float(v / n) for k, v in Cn.type.value_counts().items()},
                                   core_share=float(len(core) / n), core_S1_share=float((core.family == "S1").sum() / n), core_S3_share=float((core.family == "S3").sum() / n),
                                   core_closed_patch_share=float(core.closed_patch.fillna(False).astype(bool).sum() / n))
    below = [k for k, v in S["scenarios"].items() if v["core_share"] < 0.5]
    S["below_50"] = below
    S["reading"] = "CORE CONTROL ROBUST" if not below else ("FAMILY-SPECIFIC" if len(below) == 1 else "SENSITIVE")
json.dump(S, open(JS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps({k: v for k, v in S.items() if k != "qc"}, indent=1, default=float))
