"""Write hydraulic test inventory: one xlsx (README, Meters, Pre_PT, Pre_CRI, Post_PT, Post_CRI) and two csv files (pre, post)."""
import pandas as pd, numpy as np
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from openpyxl.comments import Comment
T = {k: pd.read_csv(f"data/inventory_{k}.csv", dtype={"BK_file_ID": str, "start": str, "time": str, "end": str}) for k in ("pre_PT", "pre_CRI", "post_PT", "post_CRI")}
for k in T: T[k]["BK_file_ID"] = T[k]["BK_file_ID"].map(lambda b: b if pd.isna(b) or not str(b).replace(".0", "").isdigit() else str(b).replace(".0", "").zfill(6))
FS = {"A": 1.67, "B": 16.67, "C": 666.67}
# ---- CSVs (computed rate columns included as values) ----
def add_rates(df):
    df = df.copy()
    fs = df.flowmeter.map(FS)
    i = list(df.columns).index("setpoint_pct") + 1
    df.insert(i, "meter_full_scale_mL_min", fs)
    df.insert(i + 1, "rate_from_setpoint_mL_min", (df.setpoint_pct/100*fs).round(3))
    j = list(df.columns).index("BK_measured_flow_pct") + 1
    df.insert(j, "BK_measured_rate_mL_min", (df.BK_measured_flow_pct/100*fs).round(3))
    return df
csv = {"pre": [T["pre_PT"].assign(test_class="PT"), add_rates(T["pre_CRI"]).assign(test_class="CRI")],
       "post": [T["post_PT"].assign(test_class="PT"), add_rates(T["post_CRI"]).assign(test_class="CRI")]}
for ph, (p, c) in csv.items():
    out = pd.concat([p, c], ignore_index=True)
    lead = ["campaign", "test_class"]; out = out[lead + [x for x in out.columns if x not in lead]]
    out.to_csv(f"ISC_hydraulic_tests_{ph}_stimulation.csv", index=False)
# ---- XLSX ----
ARIAL = "Arial"; HFILL = PatternFill("solid", fgColor="DCE6F1"); thin = Side(style="thin", color="BFBFBF")
wb = Workbook(); ws = wb.active; ws.title = "README"
readme = [
    ("ISC hydraulic testing inventory: pulse tests (PT) and constant-rate injection tests (CRI), pre- and post-stimulation", True),
    ("Grimsel Test Site, In-situ Stimulation and Circulation experiment. Pre-stimulation: 9-20 Jan 2017. Post-stimulation: 6-16 Mar 2017. Stimulations HS1-HS8: 8-15 Feb 2017.", False),
    ("", False),
    ("Sources", True),
    ("Pre_PT, Pre_CRI: summary_of_preHShydrotesting.xlsx (per-borehole sheets). XW_CRI rows that duplicate an SW_CRI test (same logger file) are merged; see 'also_listed_as'.", False),
    ("Post_PT, Post_CRI: field log hydrotest_log_long_16032017_rev1.txt. Periodic-rate tests (PRI) are not included.", False),
    ("BK_measured_flow_pct: median measured flow during injection, from the Bronkhorst logger files (post: March 2017 archive; pre: preHS_injection_rates.mat flow logs and Bronkhorst files 155435 / 081948).", False),
    ("rate_used_mL_min: injection rate used in the cross-hole analysis (scripts/common_q.py) for the data file named in 'analysis_file'.", False),
    ("", False),
    ("Calculated columns (formulas)", True),
    ("meter_full_scale_mL_min = full-scale range of the flow meter, looked up from the 'Meters' sheet.", False),
    ("rate_from_setpoint_mL_min = setpoint_pct / 100 x meter full scale.", False),
    ("BK_measured_rate_mL_min = BK_measured_flow_pct / 100 x meter full scale.", False),
    ("", False),
    ("Known corrections and caveats", True),
    ("The pre-HS summary used 1.6 / 16 mL/min as full scale for meters A / B; the logger files give 1.67 / 16.67 mL/min (Meters sheet). 'rate_logged_mL_min' keeps the summary's original value.", False),
    ("Pre-stimulation rates corrected against the MATLAB scripts: inj1p1 200 -> 50, inj1p3 50 -> 17, inj2p5 33.34 -> 50, prp2p2 50 -> 10 mL/min. Post: inj2p5_b 400 -> 16.67 mL/min.", False),
    ("Field-log date of the post-stimulation full-scale INJ1.P1 test corrected from 10.02.2017 to 10.03.2017. Field-log BK IDs 090405 and 190501 correspond to logger files 090415 and 190511.", False),
    ("Field log set-points disagree with the logger for SW_CRI_INJ15_3 (log 25%, logger 100%) and SW_CRI_INJ15_5 (log 25%, logger 7.5%); neither is used in the analysis.", False),
    ("Not analysable according to the field log (A/NA = NA): e.g. XW_CRI_INJ15_1 ('might have jacked the fracture'), SBH4.1 tests. A leak of ~80 mL/min from the INJ2 rod was logged during the INJ2.P4 tests on 13 and 16 Mar.", False),
    ("prp1p1 (pre, 400 mL/min) is taken from the summary set-point without a logger file (medium confidence).", False),
    ("", False),
    ("Column 'in_before_after_pairs' marks the tests that provide the 36 matched pre/post cross-hole pairs.", False),
]
for i, (t, b) in enumerate(readme, 1):
    c = ws.cell(i, 1, t); c.font = Font(name=ARIAL, bold=b, size=11 if i == 1 else 10); c.alignment = Alignment(wrap_text=True, vertical="top")
ws.column_dimensions["A"].width = 150
# Meters sheet
wm = wb.create_sheet("Meters")
for j, h in enumerate(["flowmeter", "full_scale_mL_min", "source"], 1):
    c = wm.cell(1, j, h); c.font = Font(name=ARIAL, bold=True); c.fill = HFILL
for i, (k, v) in enumerate(FS.items(), 2):
    wm.cell(i, 1, k).font = Font(name=ARIAL); c = wm.cell(i, 2, v); c.font = Font(name=ARIAL, color="0000FF")
    wm.cell(i, 3, "preHS_injection_rates.mat (qFMA, qFMB, qFMC)").font = Font(name=ARIAL)
for col, w in zip("ABC", (12, 18, 48)): wm.column_dimensions[col].width = w
LABEL = {"P_ini_kPa": "P_ini (kPa)", "P_max_kPa": "P_max (kPa)", "dP_kPa": "dP (kPa)", "setpoint_pct": "setpoint (% FS)",
         "BK_measured_flow_pct": "BK measured flow (% FS)", "BK_injection_duration_s": "BK injection duration (s)",
         "rate_logged_mL_min": "rate in pre-HS summary (mL/min)", "rate_used_mL_min": "rate used in analysis (mL/min)",
         "duration_min": "duration (min)", "injected_volume_mL": "injected volume (mL)", "meter_full_scale_mL_min": "meter full scale (mL/min)",
         "rate_from_setpoint_mL_min": "rate from set-point (mL/min)", "BK_measured_rate_mL_min": "BK measured rate (mL/min)"}
def sheet(name, df, cri):
    w = wb.create_sheet(name); cols = list(df.columns)
    if cri:
        i = cols.index("setpoint_pct") + 1; cols[i:i] = ["meter_full_scale_mL_min", "rate_from_setpoint_mL_min"]
        j = cols.index("BK_measured_flow_pct") + 1; cols[j:j] = ["BK_measured_rate_mL_min"]
    for j, h in enumerate(cols, 1):
        c = w.cell(1, j, LABEL.get(h, h)); c.font = Font(name=ARIAL, bold=True); c.fill = HFILL
        c.alignment = Alignment(wrap_text=True, vertical="center", horizontal="center"); c.border = Border(bottom=thin)
    L = {h: get_column_letter(j) for j, h in enumerate(cols, 1)}
    for i, (_, r) in enumerate(df.iterrows(), 2):
        for h in cols:
            c = w.cell(i, cols.index(h) + 1); c.font = Font(name=ARIAL, size=9)
            if h == "meter_full_scale_mL_min":
                c.value = f'=IF({L["flowmeter"]}{i}="","",INDEX(Meters!$B$2:$B$4,MATCH({L["flowmeter"]}{i},Meters!$A$2:$A$4,0)))'; c.number_format = "0.00"
            elif h == "rate_from_setpoint_mL_min":
                c.value = f'=IF(OR({L["setpoint_pct"]}{i}="",{L["meter_full_scale_mL_min"]}{i}=""),"",{L["setpoint_pct"]}{i}/100*{L["meter_full_scale_mL_min"]}{i})'; c.number_format = "0.00"
            elif h == "BK_measured_rate_mL_min":
                c.value = f'=IF(OR({L["BK_measured_flow_pct"]}{i}="",{L["meter_full_scale_mL_min"]}{i}=""),"",{L["BK_measured_flow_pct"]}{i}/100*{L["meter_full_scale_mL_min"]}{i})'; c.number_format = "0.00"
            else:
                v = r[h]
                if isinstance(v, float) and np.isnan(v): v = None
                if h in ("BK_file_ID", "start", "end", "time") and v is not None: v = str(v)
                c.value = v
                if isinstance(v, float): c.number_format = "0.00" if h not in ("BK_injection_duration_s", "duration_min") else "0"
            if h == "rate_used_mL_min" and c.value is not None: c.font = Font(name=ARIAL, size=9, bold=True)
    for h, j in zip(cols, range(1, len(cols) + 1)):
        w.column_dimensions[get_column_letter(j)].width = 40 if h in ("notes", "rate_source") else (16 if h in ("test_id", "also_listed_as", "repeat_of") else 12)
    w.row_dimensions[1].height = 42; w.freeze_panes = "A2"; w.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(df) + 1}"
    if "rate_used_mL_min" in L: w[f'{L["rate_used_mL_min"]}1'].comment = Comment("Rate entered in scripts/common_q.py for the data file in 'analysis_file'.", "analysis")
sheet("Pre_PT", T["pre_PT"], False); sheet("Pre_CRI", T["pre_CRI"], True)
sheet("Post_PT", T["post_PT"], False); sheet("Post_CRI", T["post_CRI"], True)
wb.save("ISC_hydraulic_tests_inventory.xlsx"); print("ok")
