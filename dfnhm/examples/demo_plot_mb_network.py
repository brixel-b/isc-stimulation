"""Laptop check (22 Dec 2026): rebuild one M-B network from its seed (same settings as Phase 2b, via p2_mb) and plot it.
Nothing is fitted or simulated; it only tests that the environment, the dfnhm package and the site data load.
Usage (from dfnhm/examples):   python demo_plot_mb_network.py [seed]      default seed 27 (first M-B candidate)
In VS Code (Run in Interactive Window / Jupyter): set SEED below; the figure is shown inline and saved.
Writes figures_out/demo_mb_network_seed<seed>.png (a new file each time: _2, _3 ... if it exists)."""
import os, sys, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
SEED = 27                                            # change here when running in VS Code / Jupyter (no command-line argument there)
IN_NOTEBOOK = 'ipykernel' in sys.modules              # VS Code interactive window or Jupyter: show the figure inline
import matplotlib
if not IN_NOTEBOOK: matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a.isdigit()]   # ignores the kernel arguments VS Code/Jupyter put in sys.argv
    seed = int(args[0]) if args else SEED; t0 = time.time()
    backend = matplotlib.get_backend()
    import p2_mb                                     # sets the M-B environment (site section v15, generator v13, calibration file)
    R = p2_mb.R; fw = R.fwd(seed); net = fw.m.net; fr = net.fr
    nodes = np.asarray(net.nodes); seg = np.stack([nodes[np.asarray(net.seg_i)], nodes[np.asarray(net.seg_j)]], 1)
    fid = np.asarray(net.seg_fid); fault = np.asarray(fr.is_fault)[fid]; sealed = np.asarray(fr.sealed)[fid]
    bh = np.asarray(fw.S['bh'], bool) if 'bh' in fw.S else np.zeros(len(seg), bool)
    Sm = sys.modules[os.environ['SITESEC']]; iv = np.array([Sm.G['intervals'][k] for k in Sm.IVS]) + Sm.SHIFT
    print(f'seed {seed}: {len(fr.is_fault)} fractures, {len(seg)} segments, built in {time.time() - t0:.1f} s')

    if IN_NOTEBOOK: plt.switch_backend(backend)      # building the network imports plot_backbones.py, which forces 'Agg' and hides inline figures
    plt.rcParams.update({'font.size': 8, 'axes.edgecolor': '#8a8a8a', 'axes.linewidth': 0.7})
    fig, ax = plt.subplots(figsize=(6.2, 7.2)); c = 0.5 * (iv.min(0) + iv.max(0)); W = 19
    ax.add_collection(LineCollection(seg[sealed & ~fault & ~bh], colors='#c8c8c8', lw=0.5))
    ax.add_collection(LineCollection(seg[~sealed & ~fault & ~bh], colors='#555555', lw=0.7))
    ax.add_collection(LineCollection(seg[fault & ~bh], colors='#8e44ad', lw=2.4))
    for t in Sm.TUN: t = np.asarray(t) + Sm.SHIFT; ax.plot(t[:, 0], t[:, 1], color='#888888', lw=3, solid_capstyle='round')
    ax.scatter(iv[:, 0], iv[:, 1], s=16, facecolor='white', edgecolor='black', lw=0.8, zorder=5)
    for n, p in zip(Sm.IVS, iv):
        if n.endswith(('p1', 'p4')): ax.text(p[0] + 0.5, p[1] + 0.4, n.upper(), fontsize=6, zorder=6)
    ax.set_xlim(c[0] - W, c[0] + W); ax.set_ylim(c[1] - W, c[1] + W + 12); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    ax.plot([c[0] - W + 2, c[0] - W + 12], [c[1] - W + 2] * 2, color='black', lw=2); ax.text(c[0] - W + 7, c[1] - W + 3, '10 m', ha='center', fontsize=7)
    ax.set_title(f'M-B network, seed {seed} (geometry only)', loc='left', fontweight='bold', color='#8e44ad')
    fig.text(0.02, 0.015, 'Purple = fault cores; dark grey = open fractures; light grey = sealed; thick grey = tunnel; circles = packed intervals.',
             fontsize=6.5, color='#444444')
    fig.subplots_adjust(left=0.02, right=0.98, top=0.95, bottom=0.05)
    os.makedirs(os.path.join(HERE, 'figures_out'), exist_ok=True); base = os.path.join(HERE, 'figures_out', f'demo_mb_network_seed{seed}')
    out = base + '.png'; k = 2
    while os.path.exists(out): out = f'{base}_{k}.png'; k += 1
    fig.savefig(out, dpi=200); print('saved', out, f'({time.time() - t0:.1f} s in total)')
    if IN_NOTEBOOK: plt.show()
