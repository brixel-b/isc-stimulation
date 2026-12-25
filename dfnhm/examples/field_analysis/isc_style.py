"""Shared style for all ISC paper figures (16 Dec 2026). Conventions taken from Fig. 1 v24 (fig_campaign_overview_v24.py):
7 pt DejaVu Sans, ink #222222 / secondary #6b6b6b, grey box spines #8a8a8a 0.9 pt, ticks 0.7 pt x 2.5 pt, bold panel letters 'a.' (9 pt)
outside the axes, no panel titles, frameless legends at 5.6-6 pt. Palettes agreed in the project.
Use: import isc_style as S; S.apply(); fig = S.figure(w_mm, h_mm); ax = S.axes(fig, x, y, w, h) [mm from bottom-left]; S.letter(ax, 'a');
S.save(fig, stem)  -> runs S.check(fig) first and refuses to save if any text overlaps another text or leaves the figure."""
import os, itertools, numpy as np, matplotlib
import matplotlib.pyplot as plt
import matplotlib.transforms as mtr

INK, INK2, SPC = "#222222", "#6b6b6b", "#8a8a8a"
PRE, POST = "#2166ac", "#b2182b"                     # before / after (also: decrease / increase)
HSC = {"HS4": "#8073ac", "HS5": "#542788", "HS1": "#f1b6da", "HS2": "#de77ae", "HS3": "#c51b7d", "HS8": "#8e0152"}
FAULT = {"S1": "#e66101", "S3": "#2e8b3a"}
MODEL = {"M-B": "#8e44ad", "v15": "#2a6fdb"}
QUAL = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442"]   # Okabe-Ito, colour-blind safe
MM = 1 / 25.4

def apply():
    plt.rcParams.update({"font.size": 7, "font.family": "DejaVu Sans", "axes.linewidth": 0.9, "axes.edgecolor": SPC, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2.5,
                         "ytick.major.size": 2.5, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
                         "legend.frameon": False, "legend.fontsize": 6, "axes.titlesize": 7, "savefig.dpi": 300, "pdf.fonttype": 42})

def figure(w_mm, h_mm):
    f = plt.figure(figsize=(w_mm * MM, h_mm * MM)); f._mm = (w_mm, h_mm); return f

def axes(fig, x, y, w, h, **kw):
    W, H = fig._mm; return fig.add_axes([x / W, y / H, w / W, h / H], **kw)

def letter(ax, s, dx_mm=-11, dy_mm=1.5):
    fig = ax.figure; W, H = fig._mm; bb = ax.get_position()
    fig.text(bb.x0 + dx_mm / W, bb.y1 + dy_mm / H, f"{s}.", fontsize=9, fontweight="bold", color="black", ha="left", va="bottom")

def fmt_p(p):
    if p >= 0.001: return f"{p:.3f}".rstrip("0").rstrip(".") if p < 0.01 else f"{p:.2f}"
    m, e = f"{p:.0e}".split("e"); return f"{m}×10{''.join('⁰¹²³⁴⁵⁶⁷⁸⁹'[int(c)] if c.isdigit() else '⁻' for c in str(int(e)))}"

def check(fig, ignore=()):
    """Return a list of problems: text-text overlaps and text outside the figure (tick labels included)."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); fb = fig.bbox; T = []
    skip = set()   # tick labels outside the view limits exist but are never drawn: exclude them (fix 16 Dec, false alarms)
    for ax_ in fig.axes:
        for axis in (ax_.xaxis, ax_.yaxis):
            drawn = {id(x) for tk in axis._update_ticks() for x in (tk.label1, tk.label2)}
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                for x in (tk.label1, tk.label2):
                    if id(x) not in drawn: skip.add(id(x))
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text().strip() or t in ignore or id(t) in skip: continue
        try: bb = t.get_window_extent(r)
        except Exception: continue
        if bb.width < 1: continue
        T.append((t, bb))
    prob = []
    for t, bb in T:
        if bb.x0 < fb.x0 - 0.5 or bb.y0 < fb.y0 - 0.5 or bb.x1 > fb.x1 + 0.5 or bb.y1 > fb.y1 + 0.5: prob.append(f"outside figure: '{t.get_text()[:40]}'")
    for (a, A), (b, B) in itertools.combinations(T, 2):
        if A.overlaps(B):
            ix = min(A.x1, B.x1) - max(A.x0, B.x0); iy = min(A.y1, B.y1) - max(A.y0, B.y0)
            if ix > 1.0 and iy > 1.0: prob.append(f"overlap: '{a.get_text()[:30]}' / '{b.get_text()[:30]}'")
    return prob

def save(fig, stem, pdf=None):
    """PNG only by default (Bernard, 25 Dec 2026). A vector PDF is written only with pdf=True or the environment variable
    ISC_PDF=1, e.g. for the final submission figures."""
    if pdf is None: pdf = os.environ.get("ISC_PDF") == "1"
    for e in ((".png", ".pdf") if pdf else (".png",)): assert not os.path.exists(stem + e), stem + e
    p = check(fig)
    if p: raise SystemExit("LAYOUT CHECK FAILED:\n  " + "\n  ".join(p))
    fig.savefig(stem + ".png", dpi=300)
    if pdf: fig.savefig(stem + ".pdf")
    print("saved (layout check passed)", stem)
