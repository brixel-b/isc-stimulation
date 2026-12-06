"""Shut-in decay and backflow (pre-registered 6 Dec 2026, log rev 279)."""
import sys, glob, numpy as np, pandas as pd, h5py
SRC, OUT = sys.argv[1], sys.argv[2]
ORDER = ["HS2", "HS4", "HS5", "HS3", "HS8", "HS1"]; rows, per = [], []
for hs in ORDER:
    d = pd.read_csv(glob.glob(f"{SRC}/{hs}/{hs}/Injection_protocol/*.dat")[0]); t = d.time_datenum.values; q = d.cleaned_flow_lpm.values
    p = pd.Series(d.Injection_Pressure_MPa.values).rolling(31, center=True, min_periods=1).median().values
    base = np.nanmedian(p[t < t[0] + 120/86400]); dp = p - base; dt = np.diff(t, prepend=t[0])*1440
    Vinj = np.nansum(np.clip(q, 0, None)*dt); Vvent = np.nansum(np.where(q < -0.5, -q, 0)*dt)
    inj = q > 5; quiet = np.abs(q) <= 0.5
    i, n, T50 = 0, len(t), []
    qs = pd.Series(q).rolling(15, center=True, min_periods=1).median().values; quiet = np.abs(qs) <= 0.5   # 15 s median against meter noise
    while i < n - 1:
        if inj[i] and not inj[i + 1]:
            w = np.where(quiet[i + 1:i + 31])[0]
            if not len(w): i += 1; continue
            i = i + 1 + w[0] - 1; j = i + 1
            while j < n and quiet[j]: j += 1
            dur = (t[j - 1] - t[i + 1])*1440
            if dur >= 3:
                s = dp[i + 1:j]; tt = (t[i + 1:j] - t[i + 1])*1440; k = np.where(s <= s[0]/2)[0]
                t50 = tt[k[0]] if len(k) else np.nan
                T50.append(t50); per.append((hs, len(T50), round(t[i + 1], 6), dur, s[0], t50))
            i = j
        else: i += 1
    bf = {}
    for f in glob.glob(f"{SRC}/{hs}/{hs}/Backflow/*PRP*.mat"):
        with h5py.File(f, "r") as h:
            ks = []; h.visititems(lambda nm, o: ks.append(nm) if isinstance(o, h5py.Dataset) else None)
            vk = [k for k in ks if k.lower().endswith("volume")][0]; bf[f.split("_backflow_")[1][:-4]] = float(np.nansum(h[vk][()]))
    with h5py.File(glob.glob(f"{SRC}/{hs}/{hs}/Backflow/*Tunnel*")[0], "r") as h: tv = h["TunnelData/Volume"][0]; td = h["TunnelData/Datenum"][0]
    m = (td >= t[0]) & (td <= t[-1]); tdm, tvm = td[m], tv[m]
    b0 = tdm < tdm[0] + 10/1440; rate = np.polyfit((tdm[b0] - tdm[0])*1440, tvm[b0], 1)[0]
    texc = (tvm[-1] - tvm[0]) - rate*(tdm[-1] - tdm[0])*1440
    VPRP = sum(bf.values()); V1121 = bf.get("PRP11", 0) + bf.get("PRP21", 0)
    T50 = np.array(T50)
    rows.append((hs, len(T50), np.nanmedian(T50), T50[0] if len(T50) else np.nan, T50[-1] if len(T50) else np.nan, (T50[-1]/T50[0]) if len(T50) > 1 else np.nan,
                 Vinj, Vvent, Vvent/Vinj, VPRP, V1121, rate, texc, (Vvent + VPRP + texc)/Vinj, ",".join(sorted(bf))))
R = pd.DataFrame(rows, columns=["hs", "n_shutin", "t50_med_min", "t50_first", "t50_last", "t50_last_over_first", "V_inj_L", "V_vent_L", "f_inj",
                                "V_PRP_L", "V_PRP11_21_L", "tunnel_base_Lpmin", "tunnel_excess_L", "f_tot", "PRP_open"])
R.to_csv(OUT, index=False); pd.DataFrame(per, columns=["hs", "k", "t_start", "dur_min", "dp0_MPa", "t50_min"]).to_csv(OUT.replace(".csv", "_periods.csv"), index=False)
pd.set_option("display.width", 250); print(R.drop(columns="PRP_open").round(3).to_string(index=False))
print(pd.read_csv(OUT.replace(".csv", "_periods.csv")).round(2).to_string(index=False))
