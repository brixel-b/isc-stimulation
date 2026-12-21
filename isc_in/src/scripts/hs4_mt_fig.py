"""HS4 (S3.1, inj1p4): FociMT moment tensors matched to the located catalogue. a. section along S3.1 strike, b. stereonet of the
S3.1-aligned nodal plane, c. MA vs time, d. isotropic part vs misalignment with S3.1."""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from gts_geom import load; from fault_traces import fault_surfaces
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
m = pd.read_csv("data/HS4_moment_tensors.csv"); c = pd.read_csv("data/seismic_catalogue_viewer.csv"); c = c[c.hs == "HS4"]
bh, _, _ = load(); F = fault_surfaces(); p0 = np.array([48.43, 103.11, 17.52])     # inj1p4 / HS4 injection point
DD, DIP = 187.0, 72.0                                                               # S3.1 near p0 (plane fit, 10 m radius)
rk = np.where(m.plane_S3 == 1, m.rake1, m.rake2)
ddS = np.where(m.plane_S3 == 1, (m.strike1 + 90) % 360, (m.strike2 + 90) % 360); south = np.cos(np.radians(ddS)) < 0
nrm_, rev_ = (rk > -135) & (rk < -45), (rk > 45) & (rk < 135)       # sense on the S3.1-like plane, in a common frame:
m["kind"] = np.select([(nrm_ & south) | (rev_ & ~south), (rev_ & south) | (nrm_ & ~south)], ["south side down", "south side up"], "strike-slip")
COL = {"south side down": "#1f5fc9", "south side up": "#d4552a", "strike-slip": "#2e9e6a"}
sz = lambda ma: 6 + 60*(ma - c.MA.min())/(c.MA.max() - c.MA.min())
a_ = np.radians(DD); u = lambda X: (X[:, 0]-p0[0])*np.sin(a_) + (X[:, 1]-p0[1])*np.cos(a_)   # horizontal, towards dip direction
w = lambda X: (X[:, 0]-p0[0])*np.cos(a_) - (X[:, 1]-p0[1])*np.sin(a_)                      # along strike
fig, ax = plt.subplots(2, 2, figsize=(7.48, 6.6), layout="constrained", gridspec_kw={"width_ratios": [1.15, 1]}); ax = ax.ravel()
# a. section looking along strike
A = ax[0]; C = c[["x", "y", "z"]].values
A.scatter(u(C), C[:, 2], s=1.2, c="#bdbdbd", lw=0, zorder=1, label="HS4 located events")
for k, col in [("S3.1", "#3a9e5c"), ("S3.2", "#9fd3a8")]:
    G = F[k].reshape(-1, 3); G = G[np.isfinite(G).all(1)]; s = np.abs(w(G)) < 1.0
    o = np.argsort(G[s, 2]); A.plot(u(G[s])[o], G[s, 2][o], c=col, lw=1.4, zorder=2, label=f"{k} (viewer model)")
B = bh["INJ1"]; A.plot(u(B), B[:, 2], c="#7a7a7a", lw=0.8, zorder=2); A.text(u(B)[np.argmin(np.abs(B[:, 2]-(p0[2]+6)))]+0.3, p0[2]+6, "INJ1", fontsize=6.5, color="#555", ha="left", va="top")
A.scatter([0], [p0[2]], marker="*", s=110, c="#ffd23f", ec="k", lw=0.6, zorder=5, label="inj1p4 (HS4 injection)")
X = m[["x", "y", "z"]].values
for k in COL: s = m.kind == k; A.scatter(u(X[s]), X[s, 2], s=sz(m.MA[s]), c=COL[k], ec="w", lw=0.5, zorder=4, label=f"MT: {k}")
A.set_xlabel(f"horizontal distance towards {DD:.0f}° (m)"); A.set_ylabel("z (m, local)"); A.set_aspect("equal")
A.set_xlim(-7, 7); A.set_ylim(p0[2]-7, p0[2]+7); A.set_title("a. section along S3.1 strike (097°)", loc="left", fontsize=8.5, fontweight="bold")
A.legend(fontsize=6, loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, handletextpad=0.3, borderaxespad=0.0)
# b. lower-hemisphere equal-area poles of the S3.1-like nodal plane
S = ax[1]; S.add_patch(plt.Circle((0, 0), 1, fill=False, ec="k", lw=0.8)); S.plot([0, 0], [-1, 1], c="0.85", lw=0.5); S.plot([-1, 1], [0, 0], c="0.85", lw=0.5)
def pole(dd, dip):
    tr, pl = np.radians((np.asarray(dd) + 180) % 360), np.radians(90 - np.asarray(dip)); r = np.sqrt(2)*np.sin((np.pi/2 - pl)/2)
    return r*np.sin(tr), r*np.cos(tr)
def gc(dd, dip, n=181):
    tr = np.radians(dd); d_ = np.radians(dip); t = np.linspace(-np.pi/2, np.pi/2, n); sv = np.array([np.cos(tr+np.pi/2), np.sin(tr+np.pi/2)])
    v = np.c_[np.sin(t)*np.sin(tr+np.pi/2) + np.cos(t)*np.cos(d_)*np.sin(tr), np.sin(t)*np.cos(tr+np.pi/2) + np.cos(t)*np.cos(d_)*np.cos(tr), -np.cos(t)*np.sin(d_)]
    pl = np.arcsin(-v[:, 2]); az = np.arctan2(v[:, 0], v[:, 1]); r = np.sqrt(2)*np.sin((np.pi/2 - pl)/2); return r*np.sin(az), r*np.cos(az)
ddp = np.where(m.plane_S3 == 1, (m.strike1 + 90) % 360, (m.strike2 + 90) % 360); dpp = np.where(m.plane_S3 == 1, m.dip1, m.dip2)
for k in COL:
    s = (m.kind == k).values; px, py = pole(ddp[s], dpp[s]); S.scatter(px, py, s=18, c=COL[k], ec="w", lw=0.4, zorder=3)
gx, gy = gc(DD, DIP); S.plot(gx, gy, c="#3a9e5c", lw=1.2); px, py = pole(DD, DIP); S.scatter([px], [py], marker="s", s=40, c="#3a9e5c", ec="k", lw=0.6, zorder=4)
S.text(0, 1.05, "N", ha="center", va="bottom", fontsize=8, fontweight="bold"); S.set_aspect("equal"); S.set_xlim(-1.15, 1.15); S.set_ylim(-1.55, 1.18); S.axis("off")
n20 = int((m.ang_best < 20).sum())
S.text(0, -1.2, f"poles to the nodal plane closer to S3.1\nsquare + great circle: S3.1 ({DD:.0f}/{DIP:.0f})\n{n20} of {len(m)} within 20° of S3.1", fontsize=6.5, ha="center", va="top")
S.set_title("b. S3.1-like nodal planes (lower hemisphere)", loc="left", fontsize=8.5, fontweight="bold")
# c. MA vs time
T = ax[2]; tc = pd.to_datetime(c.time_utc); T.scatter(tc, c.MA, s=1.2, c="#bdbdbd", lw=0, label="all located HS4 events")
tm = pd.to_datetime(m.time)
for k in COL: s = m.kind == k; T.scatter(tm[s], m.MA[s], s=16, c=COL[k], ec="w", lw=0.4, zorder=3)
T.set_ylabel("$M_A$"); T.set_xlabel("time on 9 Feb 2017 (UTC)"); import matplotlib.dates as md; T.xaxis.set_major_formatter(md.DateFormatter("%H:%M"))
T.set_title("c. magnitude through the stimulation", loc="left", fontsize=8.5, fontweight="bold"); T.legend(fontsize=6, loc="upper left", frameon=False)
for sp in ("top", "right"): T.spines[sp].set_visible(False)
# d. ISO vs angle to S3.1 (full MTs)
D = ax[3]; f = m[m.solution == "full"]
for k in COL: s = f.kind == k; D.scatter(f.ang_best[s], f.ISO[s], s=sz(f.MA[s]), c=COL[k], ec="w", lw=0.4)
r = np.corrcoef(f.ang_best, f.ISO)[0, 1]
D.set_xlabel("angle between S3.1-like nodal plane and S3.1 (°)"); D.set_ylabel("isotropic part (%)")
D.text(0.97, 0.95, f"full MTs, n = {len(f)}\nr = {r:.2f}", transform=D.transAxes, ha="right", va="top", fontsize=6.5)
D.set_title("d. opening component vs alignment", loc="left", fontsize=8.5, fontweight="bold")
for sp in ("top", "right"): D.spines[sp].set_visible(False)
for ma in (-4.0, -3.5, -3.0): D.scatter([], [], s=sz(ma), c="w", ec="0.4", lw=0.6, label=f"$M_A$ {ma}")
D.legend(fontsize=6, loc="lower left", frameon=False, title_fontsize=6)
fig.savefig("figS_HS4_moment_tensors.png", dpi=300, bbox_inches="tight"); fig.savefig("figS_HS4_moment_tensors.pdf", bbox_inches="tight")
print(m.kind.value_counts().to_dict(), "low-confidence matches:", (m.match == "low").sum())
