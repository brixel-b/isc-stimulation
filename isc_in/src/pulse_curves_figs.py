"""Supplementary figures from the raw pulse tests.

S1  Normalised recovery curves H/H0 vs time, pre (grey) and post (blue), one panel per interval
S2  Radius of investigation before and after stimulation (Guyonnet et al., 1993, as used in Hytool)
"""
import re, numpy as np, pandas as pd, matplotlib.pyplot as plt
import refit_pulse_tests as R

C_PRE, C_POST, INK, INK2 = "#9a9a9a", "#257de0", "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.6,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.5, "ytick.major.width": 0.5})

files = R.pick_files()
fits = pd.read_csv("data/refit_pulse_tests.csv")
wb = pd.read_csv("data/pre_post_interval_k.csv", index_col=0)
fault = {"inj1p5": "s1.0", "inj1p2": "s1.1", "inj2p1": "s1.3", "inj1p3": "s3.2", "inj1p1": "s1.2", "inj1p4": "s3.1"}
order = list(wb.index)
excluded = set(fits.loc[~fits.use, "test"]) if "use" in fits else set()

# ---------------- S1: normalised curves ----------------------------------------
fig, axs = plt.subplots(4, 4, figsize=(7.48, 7.0), sharex=True, sharey=True, constrained_layout=True)
for ax, iv in zip(axs.flat, order):
    for tid, path in sorted(files.items()):
        if re.match(r"pt_(\w+?)_", tid)[1] != iv: continue
        t, h = R.read_curve(path)
        m = t > 0
        post = "post_pt" in path
        ls = ":" if tid in excluded else "-"
        ax.plot(t[m], h[m], ls, color=C_POST if post else C_PRE, lw=1.0 if post else 1.2, alpha=0.9,
                zorder=3 if post else 2)
    ax.set_xscale("log"); ax.set_xlim(0.5, 3e4); ax.set_ylim(-0.05, 1.05)
    ax.axhline(0.5, color="#dddddd", lw=0.5, zorder=0)
    ax.grid(True, which="major", lw=0.3, color="#ececec")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    d = wb.loc[iv]
    lab = f"{iv}" + (f" ({fault[iv]})" if iv in fault else "")
    sub = "stimulated" if d.dist == 0 else f"near field, {d.dist:.0f} m"
    ax.text(0.97, 0.96, f"{lab}\n{sub}\nΔlog k = {d.dlogk:+.1f}", transform=ax.transAxes, ha="right", va="top",
            fontsize=6.3, color=INK, linespacing=1.15,
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=5)
for ax in axs[-1]: ax.set_xlabel("time since pulse (s)")
for ax in axs[:, 0]: ax.set_ylabel(r"$H/H_0$")
axs.flat[0].plot([], [], "-", color=C_PRE, lw=1.2, label="pre-stimulation (Jan 2017)")
axs.flat[0].plot([], [], "-", color=C_POST, lw=1.0, label="post-stimulation (Mar 2017)")
axs.flat[0].plot([], [], ":", color=INK2, lw=1.0, label="excluded test")
fig.legend(loc="outside upper center", ncol=3, frameon=False, fontsize=7)
fig.savefig("figS_pulse_curves.png", dpi=300); fig.savefig("figS_pulse_curves.pdf")

# ---------------- S2: radius of investigation ----------------------------------
def roi(T, S, Cs, rw, t):
    """Guyonnet et al. (1993) radius of investigation for a slug/pulse test (as coded in Hytool csl_rpt)."""
    rc2 = Cs / np.pi
    cd = rc2 / (2 * rw ** 2 * S); t0 = rc2 / (2 * T)
    tdl = cd * t / t0
    x = tdl ** 0.462 / cd ** 0.495
    return np.where(x < 2.5, rw * 3.54 * tdl ** 0.462, rw * 8.37 * cd ** 0.495)

# Maximum distance at which the pulse can produce a detectable head change (volume balance).
# Instantaneous injection of volume V into a confined layer: h(r,t) = V/(4 pi T t) exp(-r^2 S / 4 T t).
# The peak at distance r (reached at t* = r^2 S / 4T) is h_max = V / (pi e S r^2), independent of T.
# Setting h_max = h_det (sensor resolution) gives r_max = sqrt(V / (pi e S h_det)).
H_DET = 0.02          # m of head (~0.2 kPa), resolution steps seen in the monitoring records
vol = {}
for f, sh in [("data/pre_jan2017.xlsx", "preHs_results"), ("data/post_summary.xlsx", "postHs_results")]:
    d = pd.read_excel(f, sheet_name=sh, header=None); r0 = d.index[d.iloc[:, 1] == "test_id"][0]
    d.columns = d.iloc[r0]; d = d.iloc[r0 + 2:]; d = d[d.test_id.notna()]
    for _, row in d.iterrows():
        tid = str(row.test_id).lower(); m_ = re.match(r"pt_(inj|prp)(\d)(\d)_(\d)", tid)
        if m_: tid = f"pt_{m_[1]}{m_[2]}p{m_[3]}_{m_[4]}"
        vol[tid] = float(row.Vsi)
rows = []
for _, f in fits[fits.use].iterrows():
    if f.test not in vol: continue
    rec = dict(test=f.test, interval=f.interval, campaign=f.campaign, V=vol[f.test])
    for lab, S in [("S4", 1e-4), ("S5", 1e-5), ("S6", 1e-6)]:
        rec["r_" + lab] = np.sqrt(vol[f.test] / (np.pi * np.e * S * H_DET))
    rows.append(rec)
roi_df = pd.DataFrame(rows); roi_df.to_csv("data/radius_of_investigation.csv", index=False)
g = roi_df.groupby(["interval", "campaign"])[["r_S4", "r_S5", "r_S6"]].median().reset_index()

# Structures intersected by each interval (Brixel thesis, Table 3.4). Intervals crossing two faults appear in both groups.
STRUCT = {"inj1p1": ["S1.2", "S1.3"], "inj1p2": ["S1.1"], "inj1p3": ["S3.2"], "inj1p4": ["S3.1"], "inj1p5": ["S1.0"],
          "inj2p1": ["S1.2", "S1.3"], "inj2p2": ["S1.1"], "inj2p3": ["S3.2"], "inj2p5": ["S3.1"],
          "prp1p1": ["S1.2", "S1.3"], "prp1p2": ["S3.2"], "prp1p3": ["S3.1"], "prp2p1": ["S1.3"],
          "prp2p2": ["S3.1", "S3.2"], "prp3p1": ["S1.1", "S1.2"], "prp3p2": ["S3.1", "S3.2"]}
STIM = {"S1.0": "inj1p5", "S1.1": "inj1p2", "S1.2": "inj1p1", "S1.3": "inj2p1", "S3.1": "inj1p4", "S3.2": "inj1p3"}
FAULTS = ["S1.0", "S1.1", "S1.2", "S1.3", "S3.1", "S3.2"]
gi = g.set_index(["interval", "campaign"])
fig, ax = plt.subplots(figsize=(3.4, 2.15), constrained_layout=True)
fig.get_layout_engine().set(rect=(0, 0.085, 1, 0.915), h_pad=0.01, w_pad=0.01)
mean_rows = []
for k, fz in enumerate(FAULTS):
    yi = len(FAULTS) - 1 - k
    members = [iv for iv in order if fz in STRUCT.get(iv, []) and iv in set(g.interval)]
    rec = dict(fault=fz, intervals=" ".join(members))
    for c, col, dy in [("pre", C_PRE, 0.15), ("post", C_POST, -0.15)]:
        vals = pd.DataFrame([gi.loc[(iv, c)] for iv in members if (iv, c) in gi.index])
        if vals.empty: continue
        gm = {q: 10 ** np.mean(np.log10(vals[q])) for q in ("r_S4", "r_S5", "r_S6")}
        ax.plot(vals.r_S5, [yi + dy] * len(vals), "o", color=col, ms=2.5, alpha=0.45, mew=0, zorder=2)
        ax.plot([gm["r_S4"], gm["r_S6"]], [yi + dy] * 2, color=col, lw=2.4, alpha=0.45, solid_capstyle="butt", zorder=1)
        ax.plot(gm["r_S5"], yi + dy, "D", color=col, ms=5.5, mec="white", mew=0.6, zorder=3)
        rec.update({f"{c}_n": len(vals), f"{c}_S5": gm["r_S5"], f"{c}_S4": gm["r_S4"], f"{c}_S6": gm["r_S6"]})
    mean_rows.append(rec)
ax.set_yticks(range(len(FAULTS))[::-1]); ax.set_yticklabels(FAULTS)
ax.set_xscale("log"); ax.set_xlim(1, 20)
ax.set_xticks([1, 2, 5, 10, 20]); ax.set_xticklabels(["1", "2", "5", "10", "20"])
ax.axvspan(9.9, 20, color="#fbefe8", zorder=0)
ax.set_ylim(-0.45, len(FAULTS) - 0.05)
ax.set_xlabel("max. distance of a detectable pressure change (m)", fontsize=6.5)
ax.grid(True, axis="x", which="major", lw=0.3, color="#e6e6e6")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.plot([], [], "D", color=C_PRE, label="pre-stimulation"); ax.plot([], [], "D", color=C_POST, label="post-stimulation")
ax.fill_between([], [], color="#fbefe8", label="no response in obs. intervals")
fig.legend(loc="outside upper center", ncol=3, fontsize=5.4, frameon=True, fancybox=False, edgecolor=INK2, borderpad=0.3)
fig.text(0.01, 0.0, r"diamond: geometric mean over intervals on the fault ($S=10^{-5}$); dots: intervals;"
         "\n" r"bar: $S=10^{-4}$–$10^{-6}$;  $r_{max}=\sqrt{V/(\pi e S h_{det})}$, $h_{det}$ = 0.2 kPa",
         fontsize=4.6, color=INK2, va="bottom", ha="left")
pd.DataFrame(mean_rows).to_csv("data/radius_by_fault.csv", index=False)
print(pd.DataFrame(mean_rows).round(1).to_string())
fig.savefig("figS_radius_of_investigation.png", dpi=300); fig.savefig("figS_radius_of_investigation.pdf")
print(g.round(2).to_string()); print(roi_df.V.describe())

# ---------------- S3: compressive storage (Vsi/dp) before and after ----------------
stor = R.load_storage()
srows = []
for tid, v in stor.items():
    iv = re.match(r"pt_(\w+?)_", tid)[1]
    srows.append(dict(test=tid, interval=iv, campaign=v["campaign"], logC=np.log10(v["Cs"] / (R.RHO * R.G)),
                      logT=v["logT_wb"]))
sd = pd.DataFrame(srows); sd.to_csv("data/storage_pre_post.csv", index=False)
fig, ax = plt.subplots(figsize=(4.6, 3.9), constrained_layout=True)
ivs = [iv for iv in order if iv in set(sd.interval)]
y = np.arange(len(ivs))[::-1].astype(float)
for yi, iv in zip(y, ivs):
    q = sd[sd.interval == iv]
    med = {}
    for c, col, dy in [("pre", C_PRE, 0.17), ("post", C_POST, -0.17)]:
        z = q[q.campaign == c].logC
        if len(z):
            ax.plot(10 ** z, [yi + dy] * len(z), "|", color=col, ms=6, mew=1.2, alpha=0.8)
            med[c] = z.median(); ax.plot(10 ** med[c], yi + dy, "o", color=col, ms=4.5, mec="white", mew=0.6, zorder=3)
    if len(med) == 2:
        ax.text(1.02, yi, f"{med['post'] - med['pre']:+.1f}", transform=ax.get_yaxis_transform(), fontsize=6,
                va="center", color=INK)
ax.set_xscale("log")
ax.set_yticks(y); ax.set_yticklabels([iv + (f" ({fault[iv]})" if iv in fault else "") for iv in ivs])
nstim = int(sum(wb.loc[ivs, "dist"] == 0))
ax.axhline(y[nstim - 1] - 0.5, color=INK2, lw=0.5, ls="--")
ax.text(1.02, y[0] + 0.9, "Δlog", transform=ax.get_yaxis_transform(), fontsize=6, color=INK2, va="center")
ax.set_xlabel(r"compressive storage $V_{si}/\Delta p$ (m$^3$/Pa)")
ax.grid(True, axis="x", which="major", lw=0.3, color="#e6e6e6")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.plot([], [], "o", color=C_PRE, label="pre-stimulation"); ax.plot([], [], "o", color=C_POST, label="post-stimulation")
ax.plot([], [], "|", color=INK2, ms=6, label="individual tests")
fig.legend(loc="outside upper center", ncol=3, fontsize=6.3, frameon=True, fancybox=False, edgecolor=INK2)
ax.set_ylim(y[-1] - 0.7, y[0] + 1.3)
fig.savefig("figS_storage.png", dpi=300); fig.savefig("figS_storage.pdf")

# ---------------- S4: dimensionless collapse ----------------------------------
# beta = pi T t / Cs with each test's own Hytool T and measured Cs. If stimulation changed only T,
# pre and post curves fall on the same Cooper type curve; a change of shape means the flow geometry changed.
fig, axs = plt.subplots(4, 4, figsize=(7.48, 7.0), sharex=True, sharey=True, constrained_layout=True)
bb = np.logspace(-3, 3, 200)
for ax, iv in zip(axs.flat, order):
    for a_ in (1e-1, 1e-3, 1e-6):
        ax.plot(bb, R.F(a_, bb), color="#cfcfcf", lw=0.8, zorder=0)
    for tid, path in sorted(files.items()):
        if re.match(r"pt_(\w+?)_", tid)[1] != iv or tid not in stor or np.isnan(stor[tid]["logT_wb"]): continue
        t, h = R.read_curve(path); m = t > 0
        beta = np.pi * 10 ** stor[tid]["logT_wb"] * t[m] / stor[tid]["Cs"]
        post = "post_pt" in path
        ax.plot(beta, h[m], ":" if tid in excluded else "-", color=C_POST if post else C_PRE,
                lw=1.0 if post else 1.2, alpha=0.9, zorder=3 if post else 2)
    ax.set_xscale("log"); ax.set_xlim(1e-3, 1e3); ax.set_ylim(-0.05, 1.05)
    ax.grid(True, which="major", lw=0.3, color="#ececec")
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    d = wb.loc[iv]
    lab = f"{iv}" + (f" ({fault[iv]})" if iv in fault else "")
    sub = "stimulated" if d.dist == 0 else f"near field, {d.dist:.0f} m"
    ax.text(0.97, 0.96, f"{lab}\n{sub}", transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=INK,
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.85), zorder=5)
for ax in axs[-1]: ax.set_xlabel(r"$\beta = \pi T t / C_s$")
for ax in axs[:, 0]: ax.set_ylabel(r"$H/H_0$")
axs.flat[0].plot([], [], "-", color=C_PRE, lw=1.2, label="pre-stimulation")
axs.flat[0].plot([], [], "-", color=C_POST, lw=1.0, label="post-stimulation")
axs.flat[0].plot([], [], "-", color="#cfcfcf", lw=0.8, label=r"Cooper type curves ($\alpha$ = 10$^{-1}$, 10$^{-3}$, 10$^{-6}$)")
fig.legend(loc="outside upper center", ncol=3, frameon=False, fontsize=7)
fig.savefig("figS_collapse.png", dpi=300); fig.savefig("figS_collapse.pdf")
print(sd.groupby(["interval", "campaign"]).logC.median().unstack().assign(d=lambda x: x.post - x.pre).round(2))
