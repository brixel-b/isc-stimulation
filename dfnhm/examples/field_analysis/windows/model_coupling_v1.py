"""model_coupling_v1 (29 Dec 2026, DESCRIPTIVE; Bernard 16:59 "yes"): does the model show the field's coupling between near-well gains and
inter-well onset speed-ups (cpfield F2 secondary: rho 0.51)?
Model onsets: out/onset_fieldmodel_v1.csv (median over the 9 field-like networks, closed edge, states pre' and GK9o2m, same onset rule as
the field); model speed-up dlog_ton_model = log10(t_med before / t_med after). Model local gain per interval: the imposed G2 local gain
(scen_v28 r<seed>.json 'targets', log10; 0 for intervals without one), median over networks; pair gain = mean of source and observer.
Field: cpfield f1_units.csv (dlog_ton, L). Units: pairs present in both.
usage (from dfnhm/examples/field_analysis/windows): python3 -I -B model_coupling_v1.py -> out/model_coupling_v1.json/.csv"""
import os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
WD = os.path.dirname(os.path.abspath(__file__)); EX = os.path.abspath(os.path.join(WD, "..", ".."))
JS = os.path.join(EX, "out", "model_coupling_v1.json"); CSV = JS.replace(".json", ".csv"); assert not os.path.exists(JS)
SEEDS = [27, 59, 87, 194, 199, 202, 218, 231, 247]
G = pd.DataFrame([json.load(open(os.path.join(EX, "out", "scen_gk9_v28", "v16u8", f"r{s}.json"), encoding="utf-8"))["targets"] for s in SEEDS]).median()
gain = lambda k: float(G.get(k, 0.0)) if np.isfinite(G.get(k, 0.0)) else 0.0
M = pd.read_csv(os.path.join(EX, "out", "onset_fieldmodel_v1.csv")).pivot_table(index=["source", "obs"], columns="campaign", values="t_med").reset_index()
M["dlog_ton_model"] = np.log10(M["before"] / M["after"]); M["L_model"] = [0.5 * (gain(s) + gain(o)) for s, o in zip(M.source, M.obs)]
F = pd.read_csv(os.path.join(EX, "out", "cpfield", "f1_units.csv"))[["source", "obs", "dlog_ton", "L"]]
D = M.merge(F, on=["source", "obs"], how="inner").dropna(subset=["dlog_ton_model", "dlog_ton", "L"]); D.to_csv(CSV, index=False, encoding="utf-8")
r = lambda a, b: float(spearmanr(D[a], D[b])[0])
S = dict(n=int(len(D)), n_sources=int(D.source.nunique()), model_gains=G.round(3).to_dict(),
         rho_model_Lmodel_vs_model_speedup=r("L_model", "dlog_ton_model"), rho_field_L_vs_field_speedup=r("L", "dlog_ton"),
         rho_field_L_vs_model_speedup=r("L", "dlog_ton_model"), rho_model_vs_field_speedup=r("dlog_ton_model", "dlog_ton"),
         rho_Lmodel_vs_Lfield=r("L_model", "L"), median_speedup_model=float(D.dlog_ton_model.median()), median_speedup_field=float(D.dlog_ton.median()))
json.dump(S, open(JS, "x", encoding="utf-8"), indent=1, default=float); print(json.dumps(S, indent=1, default=float))
