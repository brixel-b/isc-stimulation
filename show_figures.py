"""Run any figure script of this repository in VS Code / Jupyter and show its figures inline (22 Dec 2026).

The scripts themselves are not changed (they are part of the frozen record and listed in the code manifests). For the duration of
the run, this runner:
  - ignores matplotlib.use('Agg') (most scripts force it, which hides inline figures);
  - ignores plt.close(...), so every figure is still open at the end and can be shown;
  - preview mode (default): writes nothing to the repository. Image files the script saves (.png .pdf .svg .jpg .tif .eps) go to a
    temporary folder instead, and the scripts' "assert not os.path.exists(<figure>)" guards are satisfied for those image files only,
    so already-frozen figures can be previewed without overwriting them. Data files (json, csv, npz ...) are written as usual.
  - preview=False: the script runs exactly as from the terminal (saves to figures_out, refuses to overwrite).

Usage in a VS Code Interactive Window or notebook cell (from anywhere):
    import sys; sys.path.insert(0, r'C:\\Users\\berna\\isc_runs\\isc-stimulation')
    from show_figures import run
    run('dfnhm/examples/fig_best_dfn_v2.py')                 # path relative to the repository root, or absolute
    run('dfnhm/examples/demo_plot_mb_network.py', '33')     # command-line arguments as strings
"""
import os, sys, runpy, tempfile, builtins

ROOT = os.path.dirname(os.path.abspath(__file__))
IMG = ('.png', '.pdf', '.svg', '.jpg', '.jpeg', '.tif', '.tiff', '.eps')


def run(script, *args, preview=True, show=True):
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.figure import Figure
    path = script if os.path.isabs(script) else os.path.join(ROOT, script)
    path = os.path.abspath(path); folder = os.path.dirname(path)
    backend = matplotlib.get_backend()
    tmp = tempfile.mkdtemp(prefix='isc_preview_')
    saved = []
    orig = dict(use=matplotlib.use, close=plt.close, savefig=Figure.savefig, exists=os.path.exists, argv=sys.argv[:], cwd=os.getcwd())

    def redirect(fn):
        if preview and isinstance(fn, (str, os.PathLike)) and str(fn).lower().endswith(IMG):
            return os.path.join(tmp, os.path.basename(str(fn)))
        return fn

    def savefig(self, fname, *a, **k):
        out = redirect(fname); saved.append(str(out)); return orig['savefig'](self, out, *a, **k)

    def exists(p):
        if preview and isinstance(p, (str, os.PathLike)) and str(p).lower().endswith(IMG): return orig['exists'](redirect(p))
        return orig['exists'](p)

    matplotlib.use = lambda *a, **k: None
    plt.close = lambda *a, **k: None
    Figure.savefig = savefig; os.path.exists = exists
    sys.argv = [path] + [str(a) for a in args]; sys.path.insert(0, folder); os.chdir(folder)
    before = set(plt.get_fignums())
    try:
        runpy.run_path(path, run_name='__main__')
    except SystemExit:
        pass
    finally:
        matplotlib.use, plt.close, Figure.savefig, os.path.exists = orig['use'], orig['close'], orig['savefig'], orig['exists']
        sys.argv = orig['argv']; os.chdir(orig['cwd'])
        if folder in sys.path: sys.path.remove(folder)
        try: plt.switch_backend(backend)
        except Exception: pass
    new = [n for n in plt.get_fignums() if n not in before]
    if preview and saved: print(f'preview: {len(saved)} image file(s) written to {tmp} (nothing saved in the repository)')
    if show:
        try:                                    # draw each figure to PNG and display that: works whatever backend the kernel is in
            import io
            from IPython.display import display, Image
            for n in new:
                buf = io.BytesIO(); orig['savefig'](plt.figure(n), buf, format='png', dpi=110, bbox_inches='tight'); display(Image(data=buf.getvalue()))
        except ImportError:
            plt.show()
    for n in new: orig['close'](n)
    return saved
