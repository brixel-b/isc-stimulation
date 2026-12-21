"""Two-zone series (radial-composite, steady Thiem) model for the pulse-test permeability of the six stimulated intervals.
Near field (rw..r1, k_n) in series with the fault network (r1..R, k_net):  1/k_app = a/k_n + (1-a)/k_net,  a = ln(r1/rw)/ln(R/rw).
k_net = median cross-hole log k of all links touching the interval (pre and post pooled; the network value barely changed).
Pre-stimulation k_n is solved from k0; stimulation multiplies k_n by a common factor F. Free: r1, log F. Ceiling: k_net/(1-a)."""
import numpy as np, pandas as pd
from scipy import optimize
G = pd.read_csv("data/scale_gap_by_interval.csv"); K = pd.read_csv("data/pre_post_interval_k.csv", index_col=0)
H = pd.read_csv("data/hs_injection.csv").set_index("interval"); ST = ["inj1p5", "inj1p2", "inj2p1", "inj1p3", "inj1p1", "inj1p4"]
D = K.loc[ST, ["logk0", "logk1", "se0", "se1"]].copy(); D["zone"] = H.loc[ST, "shear_zone"].values
D["lk_net"] = [np.log10(np.nanmedian(10**G[(G.interval == iv)].k_xh.values)) for iv in ST]
RW, R = 0.07, 5.0                                                           # borehole radius; outer radius ~ median pulse-test radius (S = 1e-5)
def predict(p, d=D):
    r1, lF = p; a = np.log(r1/RW)/np.log(R/RW); kn, k0 = 10**d.lk_net.values, 10**d.logk0.values
    inv = (1/k0 - (1 - a)/kn)                                               # = a / k_near,pre
    kn0 = np.where(inv > 0, a/np.maximum(inv, 1e-300), np.inf)
    kn1 = kn0*10**lF; k1 = 1/(a/kn1 + (1 - a)/kn)
    return np.log10(k1), a, np.log10(kn/(1 - a)), np.log10(kn0)
def res(p): return predict(p)[0] - D.logk1.values
best = None
for r1 in (0.15, 0.3, 0.6, 1.0, 2.0):
    for lF in (1, 2, 3, 4):
        r = optimize.least_squares(res, [r1, lF], bounds=([RW*1.05, -1], [R*0.95, 8]))
        if best is None or r.cost < best.cost: best = r
p = best.x; lk1, a, ceil, lkn0 = predict(p); n = len(D); ss = (best.fun**2).sum()
aicc = n*np.log(ss/n) + 4 + 12/(n - 3)
D["lk1_series"] = lk1; D["ceiling"] = ceil; D["lk_near_pre"] = lkn0; D["lk_near_post"] = lkn0 + p[1]
D.round(3).to_csv("data/series_model_fit.csv")
pd.set_option("display.width", 200); print(D[["zone", "logk0", "logk1", "lk_net", "lk_near_pre", "lk_near_post", "lk1_series", "ceiling"]].round(2).to_string())
print(f"\nbest r1 = {p[0]:.2f} m (a = {a:.2f}), near-field enhancement F = 10^{p[1]:.2f}; rms log k1 = {np.sqrt(ss/n):.3f}; AICc = {aicc:.1f}")
# profile: how well constrained is r1?
for r1 in (0.1, 0.2, 0.5, 1.0, 2.0, 4.0):
    r = optimize.least_squares(lambda q: predict([r1, q[0]])[0] - D.logk1.values, [2.0], bounds=([-1], [8])); print(f"  r1 = {r1:4.1f} m: best log F {r.x[0]:.2f}, rms {np.sqrt(np.mean(r.fun**2)):.3f}")
# sensitivity to R
for RR in (2.0, 10.0):
    R = RR; r = optimize.least_squares(res, p, bounds=([RW*1.05, -1], [R*0.95, 8])); print(f"  R = {RR} m: r1 {r.x[0]:.2f}, log F {r.x[1]:.2f}, rms {np.sqrt(np.mean(r.fun**2)):.3f}")

# ---- hybrid: near field gains a constant aperture (cubic law), in series with the network
A_ = pd.read_csv("data/aperture_back_calc.csv", index_col=0); dkv = A_.loc[ST, "dk"].values; MU, RG = 1.2e-3, 9810.0; R = 5.0
b_of = lambda lk: (12*MU*10**(lk - dkv)/RG)**(1/3)*1e6; lk_of = lambda b: np.log10(RG*(b*1e-6)**3/(12*MU)) + dkv
def pred_h(p):
    r1, db = p; a = np.log(r1/RW)/np.log(R/RW); kn, k0 = 10**D.lk_net.values, 10**D.logk0.values
    inv = (1/k0 - (1 - a)/kn); lkn0 = np.log10(a/np.maximum(inv, 1e-300)); lkn1 = lk_of(b_of(lkn0) + db)
    return np.log10(1/(a/10**lkn1 + (1 - a)/kn)), a, lkn0, lkn1
best = None
for r1 in (0.15, 0.3, 0.6, 1.0, 2.0):
    for db in (20, 50, 100, 200):
        r = optimize.least_squares(lambda q: pred_h(q)[0] - D.logk1.values, [r1, db], bounds=([RW*1.05, 0], [R*0.95, 2000]))
        if best is None or r.cost < best.cost: best = r
ph = best.x; lk1h, ah, n0, n1 = pred_h(ph); ssh = (best.fun**2).sum(); aicch = n*np.log(ssh/n) + 4 + 12/(n - 3)
print(f"\nhybrid: r1 = {ph[0]:.2f} m (a = {ah:.2f}), near-field added aperture {ph[1]:.0f} um; rms {np.sqrt(ssh/n):.3f}; AICc {aicch:.1f}")
print(pd.DataFrame({"zone": D.zone, "obs": D.logk1, "hybrid": lk1h, "near_b0_um": b_of(n0), "near_b1_um": b_of(n1), "ceiling": predict([ph[0], 0])[2]}).round(2).to_string())
for r1 in (0.1, 0.2, 0.5, 1.0, 2.0, 4.0):
    r = optimize.least_squares(lambda q: pred_h([r1, q[0]])[0] - D.logk1.values, [50.0], bounds=([0], [2000])); print(f"  r1 = {r1:4.1f} m: db {r.x[0]:.0f} um, rms {np.sqrt(np.mean(r.fun**2)):.3f}")
D["lk1_hybrid"] = lk1h; D.round(3).to_csv("data/series_model_fit.csv")
pd.Series({"r1_F": p[0], "logF": p[1], "r1_h": ph[0], "db_h": ph[1]}).to_csv("data/series_model_params.csv")
