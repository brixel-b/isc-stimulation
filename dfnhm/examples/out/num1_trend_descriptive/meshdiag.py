import os, sys, json, numpy as np
sys.path.insert(0, '/home/claude/audited/dfnhm/examples'); sys.path.insert(0, '/home/claude/audited/dfnhm'); os.chdir('/home/claude/audited/dfnhm/examples')
dx, seed = sys.argv[1], int(sys.argv[2])
import inv1_core as I
_c = I.configure; I.configure = lambda: (_c(), os.environ.update(SITE_DX=dx))[0]
fw = I.Forward(seed); net = fw.m.net; u = fw.u; l = net.seg_len
T0 = fw.b0 ** 3; fid = net.seg_fid
# per-fracture harmonic-ish: length-weighted mean log10 b0 over sub-cells, sub-cell count, storage
nf = int(fid.max()) + 1
out = dict(n_frac=nf, total_len=float(l.sum()), n_sub=int(len(u['sid'])), sub_len=float(u['l'].sum()),
           mean_logb_sub=float(np.average(np.log10(fw.b0), weights=u['l'])), sd_logb_sub=float(np.std(np.log10(fw.b0))),
           len_share=fw.len_share, wells={k: [float(x) for x in net.nodes[v]] for k, v in list(net.wells.items())[:4]},
           s_total=float((fw.S['s_m'] * l).sum()) if np.ndim(fw.S['s_m']) else float(fw.S['s_m']),
           fid_len_first5=[float(l[fid == f].sum()) for f in range(5)],
           logb_frac_first5=[float(np.average(np.log10(fw.b0[u['fid'] == f]), weights=u['l'][u['fid'] == f])) if (u['fid'] == f).any() else None for f in range(5)])
print(json.dumps(out))
