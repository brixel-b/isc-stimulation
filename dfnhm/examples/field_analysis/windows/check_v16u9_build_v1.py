"""check_v16u9_build_v1 (30 Dec 2026; implementation check before any v16u9 flow run, pass/fail): build the 9 networks as v16u8
(sitesec_v16) and as v16u9 (sitesec_v17 + LINK_FILE out/link_inj2p4_v1.json) and check that the ONLY change is the added linking
fracture: (1) every v16u8 fracture is present in v16u9 with the same end points; (2) v16u9 has exactly one fracture more, the link,
kept after pruning; (3) the link meets the S3.1 and the S3.2 cores and the inj2p4 borehole segment (so it shares the inj2p4
conditioning); (4) T0 of every interval is unchanged. Also reported: number of fractures sharing the inj2p4 conditioning before/after,
and the in-situ log T of the link cells.
usage: python3 -I -B check_v16u9_build_v1.py VARIANT SEED   (one network per process; VARIANT v16u8|v16u9) -> out/v16u9_build_check_v1/"""
import os, sys, json, numpy as np
VAR, SD = sys.argv[1], int(sys.argv[2]); assert VAR in ("v16u8", "v16u9")
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); sys.path[:0] = [WD, EX, os.path.dirname(EX)]
OUT = os.path.join(EX, "out", "v16u9_build_check_v1"); os.makedirs(OUT, exist_ok=True); F = os.path.join(OUT, f"{VAR}_{SD}.json"); assert not os.path.exists(F)
env = dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16" if VAR == "v16u8" else "sitesec_v17", IV_T0="refit_v2")
if VAR == "v16u9": env["LINK_FILE"] = os.path.join(EX, "out", "link_inj2p4_v1.json")
os.environ.update(env)
import p2n_core as C
from dfnhm import qc
CAL = json.load(open(os.path.join(EX, "out", "p2n", "v16u8_L160_noflow", "2a_choice.json"), encoding="utf-8")); I = C.setup_env("v16u8", CAL, 160)
import concept_model_v15 as CM
CAP = {}; _bd = CM.build
def _wb(*a, **k): m, info = _bd(*a, **k); CAP["pop"] = np.asarray(info["pop"]); return m, info
CM.build = _wb
M = C.Model(I, SD); fw = M.fw; net = fw.m.net; Z = fw.Z; S = fw.S; assert Z.__name__ == env["OVR_SITESEC"]
si, sj = np.asarray(net.seg_i), np.asarray(net.seg_j); fid = np.asarray(net.seg_fid); pop = CAP["pop"]; xy = np.asarray(net.fr.xy, float); zone = np.asarray(net.fr.zone)
cn = {}
for f in np.unique(fid):
    if str(pop[f]) == "core": m = fid == f; cn.setdefault(Z.FNAMES[zone[f]], set()).update(si[m].tolist() + sj[m].tolist())
rec = dict(variant=VAR, seed=SD, n_fr=int(len(xy)), xy=np.round(xy, 6).tolist(), pop=[str(p) for p in pop], T0_IV={k: float(v) for k, v in S["T0_IV"].items()},
           ivnf_inj2p4=int(S["ivnf"]["inj2p4"]), qc=dict(settings=qc.settings(), env=env))
if VAR == "v16u9":
    L = json.load(open(env["LINK_FILE"], encoding="utf-8"))["pieces"][0]["xy"]; lk = np.asarray(L) + np.r_[Z.SHIFT, Z.SHIFT]
    d = np.abs(xy - lk[None, :]).max(1); f = int(np.argmin(d)); rec["link_fid"] = f; rec["link_match_m"] = float(d[f])
    m = fid == f; nn = set(si[m].tolist() + sj[m].tolist()); rec["link_touches"] = sorted(k for k, s in cn.items() if nn & s)
    ivf = [int(x) for x in S["ivzone"]["inj2p4"].keys()]; rec["link_in_inj2p4_conditioning"] = f in ivf; rec["inj2p4_fractures"] = ivf
    sub = S["sub"]; cells = np.asarray(sub["fid"]) == f; fl = fw.m.fluid
    bz = np.asarray(S["bz"]); T = fl.rho_g * bz[cells] ** 3 / (12 * fl.mu); rec["link_logT_cells"] = dict(n=int(cells.sum()), min=float(np.log10(T).min()), median=float(np.median(np.log10(T))), max=float(np.log10(T).max()))
    rec["link_len_m"] = float(np.hypot(*(xy[f, 2:] - xy[f, :2]))); rec["link_n_segments"] = int(m.sum()); rec["link_min_seg_m"] = float(np.asarray(net.seg_len)[m].min())
json.dump(rec, open(F, "x", encoding="utf-8")); print(VAR, SD, {k: v for k, v in rec.items() if k not in ("xy", "pop", "T0_IV", "qc", "inj2p4_fractures")})
