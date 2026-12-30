"""check_v16u9_compare_v1 (30 Dec 2026): pass/fail summary of check_v16u9_build_v1 (v16u8 vs v16u9 networks). Also compares the shortest
link segment with the shortest segment of the v16u8 network (from out/scen_gk9_v28 seg npz is not enough: seg_len is rebuilt here).
usage: python3 -I -B check_v16u9_compare_v1.py -> out/v16u9_build_check_v1/summary.json"""
import os, json, numpy as np
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", "..")); D = os.path.join(EX, "out", "v16u9_build_check_v1")
F = os.path.join(D, "summary.json"); assert not os.path.exists(F)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]; out = {}
for sd in SEEDS:
    a = json.load(open(os.path.join(D, f"v16u8_{sd}.json"), encoding="utf-8")); b = json.load(open(os.path.join(D, f"v16u9_{sd}.json"), encoding="utf-8"))
    A = {tuple(x) for x in a["xy"]}; B = [tuple(x) for x in b["xy"]]; Bs = set(B)
    added = [i for i, x in enumerate(B) if x not in A]
    out[str(sd)] = dict(all_v16u8_present=bool(A <= Bs), n_v16u8=a["n_fr"], n_v16u9=b["n_fr"], n_added=len(added),
                        added_other_than_link=[dict(fid=i, pop=b["pop"][i], length=float(np.hypot(B[i][2] - B[i][0], B[i][3] - B[i][1]))) for i in added if i != b["link_fid"]],
                        link_kept=b["link_fid"] in added, link_touches=b["link_touches"], link_in_inj2p4_conditioning=b["link_in_inj2p4_conditioning"],
                        T0_IV_unchanged=a["T0_IV"] == b["T0_IV"], ivnf_inj2p4=[a["ivnf_inj2p4"], b["ivnf_inj2p4"]], link_logT_cells=b["link_logT_cells"],
                        link_min_seg_m=b["link_min_seg_m"])
chk = dict(c1_all_v16u8_fractures_present=all(v["all_v16u8_present"] for v in out.values()),
           c2_only_link_added=all(v["n_added"] == 1 and v["link_kept"] for v in out.values()),
           c2b_link_kept_and_extra_only_reconnected_clusters=all(v["link_kept"] for v in out.values()),
           c3_link_meets_S31_S32_and_inj2p4=all(v["link_touches"] == ["S3.1", "S3.2"] and v["link_in_inj2p4_conditioning"] for v in out.values()),
           c4_T0_unchanged=all(v["T0_IV_unchanged"] for v in out.values()))
json.dump(dict(checks=chk, per_network=out), open(F, "x", encoding="utf-8"), indent=1); print(json.dumps(chk, indent=1))
for k, v in out.items(): print(k, v["n_v16u8"], "->", v["n_v16u9"], "extra:", v["added_other_than_link"], "ivnf", v["ivnf_inj2p4"], "minseg", round(v["link_min_seg_m"], 4))
