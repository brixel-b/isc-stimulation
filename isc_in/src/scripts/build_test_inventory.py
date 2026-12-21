"""Inventory of pre- and post-stimulation pulse (PT) and constant-rate injection (CRI) tests.
Sources: summary_of_preHShydrotesting.xlsx (pre), hydrotest_log_long_16032017_rev1.txt (post field log),
March 2017 Bronkhorst files (data/bronkhorst_post_summary.csv), preHS_injection_rates.mat / BK 155435 (pre flow logs),
scripts/common_q.py (rates used in the analysis). Writes data/inventory_*.csv (tidy tables for the xlsx step)."""
import sys, os, re, datetime as dt, numpy as np, pandas as pd, openpyxl
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from common_q import Q
FS = {"A": 1.67, "B": 16.67, "C": 666.67}
iv = lambda bh, i: f"{bh}.P{i}"
def bhname(s):
    s = str(s).upper().replace(" ", "")
    for k, v in (("INJ15.001", "INJ1"), ("INJ15.002", "INJ2"), ("PRP16.001", "PRP1"), ("PRP16.002", "PRP2"), ("PRP16.003", "PRP3"), ("SBH15.004", "SBH4")):
        if s.startswith(k): return v
    return s
fmt_t = lambda t: t.strftime("%H:%M") if isinstance(t, (dt.time, dt.datetime)) else (None if t in (None, "") else str(t))
fmt_d = lambda d: d.strftime("%Y-%m-%d") if isinstance(d, dt.datetime) else d
bkid = lambda b: None if b in (None, "", "N/A", "#N/A") else (f"{int(b):06d}" if isinstance(b, (int, float)) else str(b).strip())

# ---------------- analysis-file mapping (which logged test each analysed data file is) ----------------
PRE_MAP = {"inj1p1": "FS_CRI_INJ11_1", "inj1p2": "SW_CRI_INJ12_2", "inj1p3": "SW_CRI_INJ13_4", "inj1p4": "XW_CRI_INJ14_1",
           "inj1p5": "SW_CRI_INJ15_1", "inj1p5_2": "SW_CRI_INJ15_3", "inj2p3": "SW_CRI_INJ23_1", "inj2p4": "FS_CRI_INJ24_1",
           "inj2p5": "SW_CRI_INJ25_1", "prp1p1": "SW_CRI_PRP11_1", "prp1p2": "SW_CRI_PRP12_1", "prp1p3": "SW_CRI_PRP13_1",
           "prp2p2": "SW_CRI_PRP22_1", "prp3p2": "SW_CRI_PRP32_1"}
PRE_SRC = {"inj1p1": "flow log (preHS_injection_rates.mat), 50.0 mL/min", "inj1p3": "flow log (preHS_injection_rates.mat), median 17.0 mL/min",
           "inj1p4": "flow log (preHS_injection_rates.mat), 200 mL/min", "inj1p5": "flow log (preHS_injection_rates.mat), 1.67 mL/min",
           "inj2p4": "flow log (preHS_injection_rates.mat), 666.7 mL/min", "prp2p2": "Bronkhorst file 155435, 10.0 mL/min",
           "inj1p5_2": "pre-HS summary (0.88 mL/min)", "prp1p1": "pre-HS summary set-point (medium confidence)"}
POST_MAP = {"inj1p1_a": "SW_CRI_INJ11_1", "inj1p1_c": "SW_CRI_INJ11_3", "inj1p1_d": "FS_CRI_INJ11_1", "inj1p2_b": "SW_CRI_INJ12_3",
            "inj1p3_a": "SW_CRI_INJ13_1", "inj1p3_b": "SW_CRI_INJ13_2", "inj1p4_a": "SW_CRI_INJ14_1", "inj1p4_b": "XW_CRI_INJ14_1",
            "inj1p5_e": "SW_CRI_INJ15_8", "inj1p5_g": "SW_CRI_INJ15_10", "inj1p5_h": "XW_CRI_INJ15_1", "inj1p5_i": "XW_CRI_INJ15_2",
            "inj1p5_j": "XW_CRI_INJ15_3", "inj2p1_b": "SW_CRI_INJ21_2", "inj2p1_c": "SW_CRI_INJ21_3", "inj2p1_d": "SW_CRI_INJ21_4",
            "inj2p2_a": "SW_CRI_INJ22_1", "inj2p3_a": "SW_CRI_INJ23_1", "inj2p3_b": "XW_CRI_INJ23_1", "inj2p4_a": "SW_CRI_INJ24_1",
            "inj2p4_b": "FS_CRI_INJ24_1", "inj2p5_a": "SW_CRI_INJ25_1", "inj2p5_b": "SW_CRI_INJ25_2", "prp1p1_a": "SW_CRI_PRP11_1",
            "prp1p2_a": "SW_CRI_PRP12_1", "prp1p3_a": "SW_CRI_PRP13_1", "prp1p3_b": "SW_CRI_PRP13_2", "prp1p3_c": "XW_CRI_PRP13_1",
            "prp2p1_a": "SW_CRI_PRP21_1", "prp2p2_a": "SW_CRI_PRP22_1", "sbh4p1_f": "SW_CRI_SBH41_6"}
PAIRED = {"inj1p1", "inj1p4", "inj2p4", "inj2p5", "prp1p1", "prp1p2", "prp1p3", "inj1p1_d", "inj1p4_b", "inj2p4_b", "inj2p5_a",
          "prp1p1_a", "prp1p2_a", "prp1p3_a", "prp1p3_c"}
inv = lambda m: {v: k for k, v in m.items()}

# ---------------- PRE: pre-HS summary workbook ----------------
wb = openpyxl.load_workbook("/mnt/user-data/uploads/d81a0592-summary_of_preHShydrotesting.xlsx", data_only=True, read_only=True)
pt, cri = [], []
for ws in wb.worksheets:
    sec, hdr = None, None
    for row in ws.iter_rows(values_only=True):
        r = list(row)
        if r[0] and isinstance(r[0], str) and r[0].strip().isupper() and all(c is None for c in r[1:4]): sec, hdr = r[0].strip(), None; continue
        if r[0] == "BH_ID": hdr = [c for c in r]; continue
        if not hdr or not r[0] or str(r[0]).startswith("-") or r[2] in (None, "#N/A"): continue
        d = dict(zip(hdr, r)); bh = bhname(d["BH_ID"]); I = iv(bh, d["Int"])
        if sec.startswith("PULSE"):
            pt.append(dict(campaign="pre", date=fmt_d(d["Date"]), time=fmt_t(d.get("Time")), interval=I, test_id=d["Test_ID"],
                           flowmeter=None, setpoint_pct=None, P_ini_kPa=d.get("P_ini"), P_max_kPa=d.get("P_max"), dP_kPa=d.get("Delta_P"),
                           injected_volume_mL=d.get("Q_H2O"), BK_file_ID=bkid(d.get("BKFile_ID")), analysable=None, repeat_of=None, notes=None))
        elif "CONSTANT RATE" in sec:
            typ = "FS_CRI" if sec.startswith("FULL") else ("XW_CRI" if sec.startswith("CROSS") else "SW_CRI")
            fm = (d.get("Flow_m") or "").replace("FM", "") or None
            cri.append(dict(campaign="pre", date=fmt_d(d["Date"]), start=fmt_t(d.get("Time")), end=None, duration_min=None, interval=I,
                            test_id=d["Test_ID"], test_type=typ, flowmeter=fm, setpoint_pct=d.get("Q_in_a") if isinstance(d.get("Q_in_a"), (int, float)) else None,
                            rate_logged_mL_min=d.get("Q_in_b") if isinstance(d.get("Q_in_b"), (int, float)) else None,
                            BK_file_ID=bkid(d.get("BKFile_ID")), BK_measured_flow_pct=None, BK_injection_duration_s=None,
                            P_ini_kPa=d.get("P_ini") if isinstance(d.get("P_ini"), (int, float)) else None,
                            P_max_kPa=d.get("P_max") if isinstance(d.get("P_max"), (int, float)) else None, dP_kPa=None,
                            analysable=None, notes=d.get("Obs.") or d.get("Obs")))
pre_pt = pd.DataFrame(pt).drop_duplicates("test_id"); pre_pt = pre_pt[pre_pt.interval.str.match(r"^(INJ|PRP|SBH)\d\.P\d$")]
pre_cri = pd.DataFrame(cri); pre_cri = pre_cri[pre_cri.interval.str.match(r"^(INJ|PRP|SBH)\d\.P\d$")].copy()
# one row per physical test: XW rows duplicating an SW row (same BK file) become aliases
alias = {}
for _, r in pre_cri[pre_cri.test_type == "XW_CRI"].iterrows():
    m = pre_cri[(pre_cri.test_type == "SW_CRI") & (pre_cri.BK_file_ID == r.BK_file_ID) & (pre_cri.interval == r.interval)]
    if len(m) and not pd.isna(r.BK_file_ID): alias[m.iloc[0].test_id] = r.test_id
    elif pd.isna(r.BK_file_ID):
        m = pre_cri[(pre_cri.test_type == "SW_CRI") & (pre_cri.date == r.date) & (pre_cri.interval == r.interval)]
        if len(m): alias[m.iloc[0].test_id] = r.test_id; pre_cri.loc[pre_cri.test_id == m.iloc[0].test_id, "start"] = pre_cri.loc[m.index[0], "start"] or r.start
pre_cri = pre_cri[~pre_cri.test_id.isin(alias.values())].copy()
pre_cri["also_listed_as"] = pre_cri.test_id.map(alias)
pre_cri.loc[pre_cri.dP_kPa.isna() & pre_cri.P_max_kPa.notna() & pre_cri.P_ini_kPa.notna(), "dP_kPa"] = pre_cri.P_max_kPa - pre_cri.P_ini_kPa
# measured flows for the pre tests that have a log
meas = {"FS_CRI_INJ11_1": (7.5, 23760), "SW_CRI_INJ13_4": (102.2, 6880), "XW_CRI_INJ14_1": (30.0, 14040), "SW_CRI_INJ15_1": (100.1, 1440),
        "FS_CRI_INJ24_1": (100.0, 228960), "SW_CRI_PRP22_1": (60.0, 10729), "SW_CRI_PRP22_2": (7.71, 1065)}
for k, (p, s) in meas.items():
    pre_cri.loc[pre_cri.test_id == k, ["BK_measured_flow_pct", "BK_injection_duration_s"]] = [p, s]
pre_cri.loc[pre_cri.test_id == "SW_CRI_PRP22_1", "BK_file_ID"] = "155435"
pre_cri.loc[pre_cri.test_id == "FS_CRI_INJ11_1", "start"] = "16:08"; pre_cri.loc[pre_cri.test_id == "FS_CRI_INJ24_1", "start"] = "15:59"
pre_cri.loc[pre_cri.test_id == "SW_CRI_INJ24_1", "start"] = "09:17"
m = inv(PRE_MAP)
pre_cri["analysis_file"] = pre_cri.test_id.map(m)
pre_cri["rate_used_mL_min"] = pre_cri.analysis_file.map(Q)
pre_cri["rate_source"] = [None if pd.isna(f) else PRE_SRC.get(f, "pre-HS summary set-point x meter full scale") for f in pre_cri.analysis_file]
pre_cri["in_before_after_pairs"] = pre_cri.analysis_file.isin(PAIRED).map({True: "yes", False: ""})

# ---------------- POST: field log ----------------
lines = open("data/field_log_post_16032017.txt", encoding="utf-8", errors="ignore").read().splitlines()
cols = ["DATE", "START", "END", "DURATION", "BH.TI", "TEST", "TESTid", "Qm", "Q%", "CycleT", "Pini", "Pmax", "dP", "P+", "P-", "A/NA", "BK_ID", "BKscript", "REPEATof", "ps_dP", "OBS."]
recs = []
for L in lines:
    if not re.match(r"\d\d\.\d\d\.\d{4}\t", L): continue
    parts = [p.strip() for p in L.split("\t")]
    vals = [p for p in parts if p != ""]
    if len(vals) < 8: continue
    # the log uses variable numbers of tabs; re-split on runs of tabs and map positionally
    vals = re.split(r"\t+", L.strip())
    recs.append(vals)
def num(x):
    try: return float(str(x).replace(",", "."))
    except Exception: return None
post_pt, post_cri = [], []
bk = pd.read_csv("data/bronkhorst_post_summary.csv", dtype=str); bk["bk"] = bk.bk.str.zfill(6)
bkf = bk.set_index("bk")
for v in recs:
    v = [x.strip() for x in v] + [""]*25
    date, start, end, dur, bhti, typ, tid = v[0], v[1], v[2], v[3], v[4], v[5], v[6]
    if typ in ("SW_PRI", "XW_PRI"): continue
    m = re.match(r"(INJ|PRP|SBH)\.?(\d)\.?(\d)", bhti.replace(" ", "")); I = f"{m.group(1)}{m.group(2)}.P{m.group(3)}" if m else bhti
    d = dt.datetime.strptime(date, "%d.%m.%Y").strftime("%Y-%m-%d")
    if tid == "ps_FS_CRI_INJ11_1": d = "2017-03-10"          # log typo (10.02.2017)
    qm, qp, cyc, pini, pmax, dp, pp, pm, ana, bkid_ = v[7], v[8], v[9], v[10], v[11], v[12], v[13], v[14], v[15], v[16]
    if typ.strip() == "PT":
        post_pt.append(dict(campaign="post", date=d, time=start, interval=I, test_id=tid.replace("ps_", ""), flowmeter=qm or None,
                            setpoint_pct=num(qp), P_ini_kPa=num(pini), P_max_kPa=num(pmax), dP_kPa=num(dp), injected_volume_mL=None,
                            BK_file_ID=bkid_ or None, analysable=ana or None, repeat_of=v[18] or None, notes=" ".join(v[20:]).strip() or None))
    else:
        b = bkid_ if bkid_ in bkf.index else {"090405": "090415", "190501": "190511"}.get(bkid_, bkid_)
        row = dict(campaign="post", date=d, start=start.replace(".", ":"), end=end if end != "N/A" else None, duration_min=num(dur), interval=I,
                   test_id=tid.replace("ps_", ""), test_type=typ, also_listed_as=None, flowmeter=qm or None, setpoint_pct=num(qp),
                   rate_logged_mL_min=None, BK_file_ID=b or None,
                   BK_measured_flow_pct=num(bkf.flow_pct.get(b)) if b in bkf.index else None,
                   BK_injection_duration_s=num(bkf.inj_dur_s.get(b)) if b in bkf.index else None,
                   P_ini_kPa=num(pini), P_max_kPa=num(pmax), dP_kPa=num(dp), analysable=ana or None, notes=" ".join(v[20:]).strip() or None)
        post_cri.append(row)
post_pt = pd.DataFrame(post_pt); post_cri = pd.DataFrame(post_cri)
m = inv(POST_MAP)
post_cri["analysis_file"] = post_cri.test_id.map(m)
post_cri["rate_used_mL_min"] = post_cri.analysis_file.map(Q)
post_cri["rate_source"] = [None if pd.isna(f) else ("field log + Bronkhorst file" if f in Q else "no rate") for f in post_cri.analysis_file]
post_cri["in_before_after_pairs"] = post_cri.analysis_file.isin(PAIRED).map({True: "yes", False: ""})
CRI_COLS = ["campaign", "date", "start", "end", "duration_min", "interval", "test_id", "test_type", "also_listed_as", "flowmeter", "setpoint_pct",
            "rate_logged_mL_min", "BK_file_ID", "BK_measured_flow_pct", "BK_injection_duration_s", "P_ini_kPa", "P_max_kPa", "dP_kPa", "analysable",
            "analysis_file", "rate_used_mL_min", "rate_source", "in_before_after_pairs", "notes"]
PT_COLS = ["campaign", "date", "time", "interval", "test_id", "flowmeter", "setpoint_pct", "P_ini_kPa", "P_max_kPa", "dP_kPa", "injected_volume_mL",
           "BK_file_ID", "analysable", "repeat_of", "notes"]
for df_ in (pre_pt, pre_cri, post_pt, post_cri):
    for c in ("P_ini_kPa", "P_max_kPa", "dP_kPa", "injected_volume_mL", "setpoint_pct"):
        if c in df_: df_[c] = pd.to_numeric(df_[c], errors="coerce")
srt = lambda df, t: df.sort_values(["date", t]).reset_index(drop=True)
out = {"pre_PT": srt(pre_pt[PT_COLS], "time"), "pre_CRI": srt(pre_cri.reindex(columns=CRI_COLS), "start"),
       "post_PT": srt(post_pt[PT_COLS], "time"), "post_CRI": srt(post_cri.reindex(columns=CRI_COLS), "start")}
for k, df in out.items(): df.to_csv(f"data/inventory_{k}.csv", index=False); print(k, len(df))
