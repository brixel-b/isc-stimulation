import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
INK, INK2 = "#222222", "#6b6b6b"
plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans", "axes.linewidth": 0.6,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
F = {"inj1p1":1,"inj1p2":1,"inj1p3":3,"inj1p4":3,"inj1p5":1,"inj2p1":1,"inj2p2":1,"inj2p3":3,"inj2p4":3,"inj2p5":3,
     "prp1p1":1,"prp1p2":3,"prp1p3":3,"prp2p1":1,"prp2p2":3,"prp3p1":1,"prp3p2":3}
o = pd.read_csv("data/cri_paired_matched.csv")
best = o.sort_values("window_s").groupby(["source","obs"]).tail(1)
b = best[best.status=="both"].copy()
b["cls"] = [f"s{min(F[s],F[r])}–s{max(F[s],F[r])}" for s,r in zip(b.source,b.obs)]
pre = pd.read_csv("data/cri_pre_responses.csv"); post = pd.read_csv("data/cri_post_responses.csv")
pre, post = pre[pre.response], post[post.response]
m = pre.merge(post, on=["source","obs"], suffixes=("_pre","_post")); m["unm"] = m.tc_s_pre/m.tc_s_post
m["dur_ratio"] = m.duration_s_pre/m.duration_s_post
SD = 0.08
GREY, BLUE, ORANGE = "#9a9a9a", "#257de0", "#f47230"
fig, (A, C, B) = plt.subplots(1, 3, figsize=(7.48, 3.2), constrained_layout=True)
order = ["s1–s1","s1–s3","s3–s3"]; rng = np.random.default_rng(1)
L = np.log10
A.axhspan(-2*SD, 2*SD, color=GREY, alpha=.25, lw=0)
for i,c in enumerate(order):
    g = b[b.cls==c]; x = i + rng.uniform(-.14, .14, len(g))
    stim = g.source.isin(["inj1p1","inj1p4"])
    A.scatter(x[stim], L(g.D_ratio[stim]), s=26, c=BLUE, edgecolor="white", lw=.6, zorder=3)
    A.scatter(x[~stim], L(g.D_ratio[~stim]), s=26, c=GREY, edgecolor="white", lw=.6, zorder=3)
    if len(g): A.plot([i-.25, i+.25], [L(g.D_ratio).mean()]*2, c="k", lw=1.2)
    A.text(i, -0.45, f"n={len(g)}", ha="center", fontsize=6.5, color="0.3")
A.axhline(0, c="0.3", lw=.8)
A.set(ylim=(-0.55, 1.75), xlim=(-.6, 2.6), ylabel=r"log($D/D_0$) = log($t_{c,pre}/t_{c,post}$)")
A.set_xticks(range(3)); A.set_xticklabels(order, fontsize=7.5)
A.scatter([],[],s=26,c=BLUE,label="stimulated source"); A.scatter([],[],s=26,c=GREY,label="other source")
A.fill_between([],[],[],color=GREY,alpha=.25,label="repeat noise ±2σ")
A.legend(fontsize=5.8, loc="upper left", frameon=True, framealpha=1, edgecolor="0.8")

# panel c: duration bias
mm = m.merge(b[["source","obs","D_ratio"]], on=["source","obs"])
lng = mm.dur_ratio > 3
B.plot([-0.55, 1.75], [-0.55, 1.75], c="0.3", lw=.8)
B.scatter(L(mm.D_ratio[~lng]), L(mm.unm[~lng]), s=24, c=GREY, edgecolor="white", lw=.6, zorder=3, label="similar durations")
B.scatter(L(mm.D_ratio[lng]), L(mm.unm[lng]), s=24, c=ORANGE, edgecolor="white", lw=.6, zorder=3, label="pre >3× longer")
B.set(xlim=(-0.55, 1.75), ylim=(-0.55, 1.75), xlabel=r"log($D/D_0$), matched window", ylabel=r"log($D/D_0$), full durations")
B.legend(fontsize=5.8, loc="upper left", frameon=True, framealpha=1, edgecolor="0.8")

# panel b: log(D/D0) vs log D0, binned
Dm = pd.read_csv("data/cri_paired_D.csv")
from scipy import stats
C.axhspan(-2*SD, 2*SD, color=GREY, alpha=.25, lw=0); C.axhline(0, c="0.3", lw=.8)
st = Dm.source.isin(["inj1p1","inj1p4"]).values
lx, ly = L(Dm.D0.values), L(Dm.D_ratio.values)
U = pd.read_csv("data/cri_fit_uncertainty.csv").pivot_table(index=["source","obs"], columns="phase", values="sD")
RD = 0.071                                     # repeat-test sd of log(D/D0)
kk = list(zip(Dm.source, Dm.obs))
med = U.median()
g_ = lambda q, ph: U.loc[q, ph] if q in U.index else med[ph]
ex = 2*np.array([g_(q, "pre") for q in kk])
ey = 2*np.sqrt(np.array([g_(q, "pre")**2 + g_(q, "post")**2 for q in kk]) + RD**2)
for msk, c_ in [(st, BLUE), (~st, GREY)]:
    C.errorbar(lx[msk], ly[msk], xerr=ex[msk], yerr=ey[msk], fmt="none", ecolor=c_, elinewidth=.6, alpha=.45, capsize=0, zorder=2)
C.scatter(lx[st], ly[st], s=16, c=BLUE, edgecolor="white", lw=.5, alpha=.45, zorder=3)
C.scatter(lx[~st], ly[~st], s=16, c=GREY, edgecolor="white", lw=.5, alpha=.45, zorder=3)
edges = np.arange(-2.5, 0.01, 0.5)
BX, BY, BE, BN = [], [], [], []
for lo, hi in zip(edges[:-1], edges[1:]):
    k = (lx >= lo) & (lx < hi) if hi < 0 else (lx >= lo)
    if k.sum() < 2: continue
    BX.append(lx[k].mean()); BY.append(ly[k].mean()); BE.append(ly[k].std(ddof=1)/np.sqrt(k.sum())); BN.append(k.sum())
BX, BY, BE = map(np.array, (BX, BY, BE))
C.errorbar(BX, BY, yerr=BE, fmt="s", ms=6, c="k", mfc="k", mec="white", mew=.8, elinewidth=1.1, capsize=2.5, zorder=5)
for x_, y_, e_, n_ in zip(BX, BY, BE, BN): C.text(x_, y_ - e_ - 0.05, f"{n_}", ha="center", va="top", fontsize=6, color="0.25")
lr = stats.linregress(BX, BY); lr_all = stats.linregress(lx, ly); xx = np.linspace(-2.75, 0.2, 20)
rng_b = np.random.default_rng(7); boot = []
for _ in range(4000):
    ii = rng_b.integers(0, len(lx), len(lx)); bb = stats.linregress(lx[ii], ly[ii]); boot.append(bb.intercept + bb.slope*xx)
lo_, hi_ = np.percentile(np.array(boot), [2.5, 97.5], axis=0)
C.fill_between(xx, lo_, hi_, color=BLUE, alpha=.15, lw=0, zorder=2, label="fit, 95% CI")
C.plot(xx, lr_all.intercept + lr_all.slope*xx, c=BLUE, lw=1.2)
bs = [np.polyfit(lx[ii], ly[ii], 1)[0] for ii in (rng_b.integers(0, len(lx), len(lx)) for _ in range(4000))]
print("slope 95%% CI: %.2f to %.2f" % tuple(np.percentile(bs, [2.5, 97.5])))
C.text(-0.75, 0.78, f"$D/D_0 \\propto D_0^{{{lr_all.slope:.2f}}}$", color=BLUE, fontsize=8, ha="center")
C.set(xlim=(-2.75, 0.2), ylim=(-0.55, 1.75), xlabel=r"pre-stimulation log $D_0$ (m$^2$/s)")
print("binned:", np.round(BX,2), np.round(BY,2), BN, "slope binned %.2f, all %.2f" % (lr.slope, lr_all.slope))
C.errorbar([],[],yerr=[],fmt="s",c="k",ms=5,label="bin mean ± s.e.")
C.errorbar([],[],xerr=[],yerr=[],fmt="none",ecolor="0.5",elinewidth=.6,label="pair ±2σ")
C.legend(fontsize=5.8, loc="upper right", frameon=True, framealpha=1, edgecolor="0.8")

for ax in (A, B, C):
    for s in ["top","right"]: ax.spines[s].set_visible(False)
    ax.grid(True, lw=0.4, color="#e6e6e6"); ax.set_axisbelow(True)
for a_, l_ in zip((A, C, B), "abc"):
    a_.set_box_aspect(1.12)
    a_.annotate(l_ + ".", xy=(0, 1), xycoords="axes fraction", xytext=(-34, 4), textcoords="offset points",
                fontweight="bold", fontsize=9, ha="left", va="bottom")
fig.align_xlabels([A, C, B])
fig.savefig("figS_cri_diffusivity_theis.png", dpi=300, bbox_inches="tight", pad_inches=0.03)
fig.savefig("figS_cri_diffusivity_theis.pdf", bbox_inches="tight", pad_inches=0.03)
print(b.groupby("cls").D_ratio.agg(["size", lambda s: 10**np.log10(s).mean()]))
print("bias:", len(mm), "long:", lng.sum(), "geo mean unm/matched long %.2f short %.2f" % (10**np.log10(mm.unm/mm.D_ratio)[lng].mean(), 10**np.log10(mm.unm/mm.D_ratio)[~lng].mean()))
