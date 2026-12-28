"""fig_ambient_p_v1 (28 Dec 2026, DESCRIPTIVE; Bernard 14:20): interval pressure at the start of each hydraulic test (P_ini_kPa, test inventories)
against date, pre campaign (9-20 Jan 2017) and post campaign (6-16 Mar 2017); stimulations HS2-HS1 on 8-15 Feb lie in the gap. Each point is
the tested interval's own starting pressure (pulse and constant-rate tests); a point can carry recovery from earlier tests.
Inputs (copies are not modified): the two inventory CSVs (env FLD3_INV_PRE / FLD3_INV_POST as in fld3.py). Output: out/ambient_p_v1/points.csv.
usage (from dfnhm/examples): python3 field_analysis/onset/fig_ambient_p_v1.py"""
import os, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
EX = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")); ROOT = os.path.abspath(os.path.join(EX, "..", ".."))
sys.path[:0] = [os.path.join(EX, "field_analysis")]; import isc_style as ST
INV = [os.environ.get("FLD3_INV_PRE", "/mnt/user-data/uploads/85cbd6f8-ISC_hydraulic_tests_pre_stimulation.csv"),
       os.environ.get("FLD3_INV_POST", "/mnt/user-data/uploads/9ef2f4e9-ISC_hydraulic_tests_post_stimulation.csv")]
OUT = os.environ.get("XHM_DRYDIR") or os.path.join(EX, "out", "ambient_p_v1"); os.makedirs(OUT, exist_ok=True); FP = os.path.join(OUT, "points.csv"); assert not os.path.exists(FP)
D = pd.concat([pd.read_csv(f) for f in INV], ignore_index=True); D = D[np.isfinite(D.P_ini_kPa) & D.date.notna()].copy()
hm = D.time.fillna(D.start).fillna("12:00").astype(str).str.slice(0, 5); D["dt"] = pd.to_datetime(D.date + " " + hm, errors="coerce")
D["dt"] = D.dt.fillna(pd.to_datetime(D.date + " 12:00")); D = D.sort_values("dt")
T0P, T0Q = pd.Timestamp("2017-01-09"), pd.Timestamp("2017-03-06"); GAP = 15.0
D["x"] = np.where(D.campaign == "pre", (D.dt - T0P) / pd.Timedelta(days=1), GAP + 3 + (D.dt - T0Q) / pd.Timedelta(days=1))
D[["campaign", "interval", "test_class", "test_id", "dt", "P_ini_kPa", "x"]].to_csv(FP, index=False)
GROUPS = [("INJ1", ["INJ1.P1", "INJ1.P2", "INJ1.P3", "INJ1.P4", "INJ1.P5"]), ("INJ2", ["INJ2.P1", "INJ2.P2", "INJ2.P3", "INJ2.P4", "INJ2.P5"]),
          ("PRP1, PRP2", ["PRP1.P1", "PRP1.P2", "PRP1.P3", "PRP2.P1", "PRP2.P2"]), ("PRP3, SBH4", ["PRP3.P1", "PRP3.P2", "SBH4.P1"])]
COLS = ["#e66101", "#0072B2", "#2e8b3a", "#7b3294", "#999933"]
ST.apply(); INK, GREY = "#222222", "#9a9a9a"
H = 170; fig = ST.figure(180, H); pos = [(13, 118), (102, 118), (13, 66), (102, 66)]
for k, ((gname, ivs), (x0, y0)) in enumerate(zip(GROUPS, pos)):
    ax = ST.axes(fig, x0, y0, 66, 40)
    for c, iv in zip(COLS, ivs):
        V = D[D.interval == iv]; lab = iv.replace(".P", "-"); bold = iv == "PRP1.P2"
        for camp in ("pre", "post"):
            W = V[V.campaign == camp]
            ax.plot(W.x, W.P_ini_kPa, c=c, lw=1.4 if bold else 0.7, marker="o", ms=2.6 if bold else 2.0, mec="black" if bold else c, mew=0.3,
                    label=lab if camp == "pre" else None)
    ax.axvspan(12.5, GAP + 2.5, color="#f0f0f0", lw=0, zorder=0); ax.text((12.5 + GAP + 2.5) / 2, 0.5, "stimulation\n8–15 Feb", transform=ax.get_xaxis_transform(),
                                                                         ha="center", va="center", fontsize=5.4, color=INK)
    ax.set_xticks([0, 5, 10, GAP + 3, GAP + 8, GAP + 13]); ax.set_xticklabels(["9 Jan", "14 Jan", "19 Jan", "6 Mar", "11 Mar", "16 Mar"], fontsize=5.8)
    ax.set_xlim(-0.5, GAP + 14); ax.tick_params(labelsize=5.8); ax.set_ylabel("starting pressure (kPa)", fontsize=6.2); ax.set_title(gname, fontsize=6.8)
    ax.legend(loc="upper left", fontsize=5.0, frameon=False, ncol=2, handlelength=1.4, columnspacing=1.0, bbox_to_anchor=(1.0, 1.0) if False else None)
    lo, hi = D[D.interval.isin(ivs)].P_ini_kPa.agg(["min", "max"]); ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.55 * (hi - lo))
    ST.letter(ax, "abcd"[k], dx_mm=-10)
# e: zoom on the intervals at the S3 pressure level
ZI = ["INJ1.P3", "INJ1.P4", "INJ1.P5", "INJ2.P3", "INJ2.P4", "INJ2.P5", "PRP1.P2", "PRP1.P3", "PRP2.P2", "PRP3.P2"]
ZC = ["#999933", "#7b3294", "#CC79A7", "#2e8b3a", "#e66101", "#56B4E9", "#0072B2", "#882255", "#555555", "#117733"]
ax = ST.axes(fig, 13, 14, 112, 40)
for c, iv in zip(ZC, ZI):
    V = D[D.interval == iv]; bold = iv == "PRP1.P2"
    for camp in ("pre", "post"):
        W = V[V.campaign == camp]; ax.plot(W.x, W.P_ini_kPa, c=c, lw=1.4 if bold else 0.7, marker="o", ms=2.6 if bold else 2.0, mec="black" if bold else c, mew=0.3,
                                           label=iv.replace(".P", "-") if camp == "pre" else None)
ax.axvspan(12.5, GAP + 2.5, color="#f0f0f0", lw=0, zorder=0); ax.text((12.5 + GAP + 2.5) / 2, 0.5, "stimulation\n8–15 Feb", transform=ax.get_xaxis_transform(), ha="center", va="center", fontsize=5.4, color=INK)
ax.set_xticks([0, 5, 10, GAP + 3, GAP + 8, GAP + 13]); ax.set_xticklabels(["9 Jan", "14 Jan", "19 Jan", "6 Mar", "11 Mar", "16 Mar"], fontsize=5.8)
ax.set_xlim(-0.5, GAP + 14); ax.set_ylim(64, 88); ax.tick_params(labelsize=5.8); ax.set_ylabel("starting pressure (kPa)", fontsize=6.2)
ax.set_title("intervals at the S3 pressure level (zoom)", fontsize=6.8); ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=5.2, frameon=False, ncol=2, handlelength=1.4)
ST.letter(ax, "e", dx_mm=-10)
fig.text(0.5, 1.5 / H, "each point: the tested interval's pressure at the start of a pulse or constant-rate test (inventories); may include recovery from earlier tests",
         ha="center", va="bottom", fontsize=5.6, color=INK)
ST.save(fig, os.path.join(os.environ.get("XHM_DRYDIR") or os.path.join(ROOT, "figures_out", "paper"), "fig_ambient_p_v1")); plt.close(fig)
