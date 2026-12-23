"""Shared --jpkpd output for the Paper 2 figure scripts (Springer JPKPD artwork).

Imported only when a figure script is run with --jpkpd. Springer: Arial or
Helvetica, lettering 8-12 pt at final size, no transparency in EPS.
  RC          rcParams for Arial text and Arial mathtext (sub/superscripts too)
  save(...)   checks text sizes and transparency, then writes
              figures/jpkpd/<name>.eps and figures/jpkpd/preview/<name>.png
"""
import os

import matplotlib
import numpy as np
from matplotlib._mathtext import SHRINK_FACTOR   # size ratio of a mathtext sub/superscript
from matplotlib.colors import to_rgba
from matplotlib.text import Text

FS = 8                                            # minimum lettering (pt)
RC = {"font.family": "Arial", "mathtext.fontset": "custom", "mathtext.rm": "Arial",
      "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold", "ps.fonttype": 42}
DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "jpkpd")


def _alphas(fig):
    """Visible artists drawn with 0 < alpha < 1 (must be none for EPS)."""
    bad = []
    for a in fig.findobj():
        if not a.get_visible():
            continue
        al = [a.get_alpha()] if a.get_alpha() is not None else []
        for g in ("get_facecolors", "get_edgecolors"):
            if hasattr(a, g):
                c = np.asarray(getattr(a, g)())
                al += list(c[:, 3]) if c.size else []
        for g in ("get_facecolor", "get_edgecolor", "get_color"):
            if hasattr(a, g) and not hasattr(a, g + "s") and not isinstance(a, Text):
                try:
                    al.append(to_rgba(getattr(a, g)())[3])
                except (ValueError, TypeError):
                    pass
        if any(0 < x < 1 for x in al if x is not None):
            bad.append(type(a).__name__)
    return bad


def save(fig, name, width_mm, tight=False):
    w = width_mm / 25.4
    pad = matplotlib.rcParams["savefig.pad_inches"]
    if tight:   # bbox "tight": rescale the figure until the cropped output is w wide
        for _ in range(8):
            bw = fig.get_tightbbox(fig.canvas.get_renderer()).padded(pad).width
            if abs(bw - w) < 1e-4:
                break
            fw, fh = fig.get_size_inches()
            fig.set_size_inches(fw * w / bw, fh * w / bw)
    fig.canvas.draw()
    texts = [t for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    sizes = [t.get_fontsize() for t in texts]
    subs = [t.get_fontsize() * SHRINK_FACTOR for t in texts if "$_" in t.get_text() or "$^" in t.get_text()]
    small = [f"{t.get_fontsize():g} pt {t.get_text()!r}" for t in texts if t.get_fontsize() < FS]
    bad = _alphas(fig)
    os.makedirs(os.path.join(DIR, "preview"), exist_ok=True)
    kw = {"bbox_inches": "tight"} if tight else {"bbox_inches": None}
    fig.savefig(os.path.join(DIR, f"{name}.eps"), format="eps", **kw)
    fig.savefig(os.path.join(DIR, "preview", f"{name}.png"), dpi=300, **kw)
    if tight:
        bb = fig.get_tightbbox(fig.canvas.get_renderer()).padded(pad)
        size = (bb.width, bb.height)
    else:
        size = tuple(fig.get_size_inches())
    print(f"[jpkpd] {name}: {size[0] * 25.4:.1f} x {size[1] * 25.4:.1f} mm | font "
          f"{sorted({t.get_fontname() for t in texts})} | text {min(sizes):g}-{max(sizes):g} pt"
          f" | smallest subscript {min(subs):.2f} pt" if subs else
          f"[jpkpd] {name}: {size[0] * 25.4:.1f} x {size[1] * 25.4:.1f} mm | font "
          f"{sorted({t.get_fontname() for t in texts})} | text {min(sizes):g}-{max(sizes):g} pt | no subscripts")
    print(f"[jpkpd] {name}: text < {FS} pt: {small or 'none'} | transparency: {bad or 'none'}")
    print(f"[jpkpd] wrote figures/jpkpd/{name}.eps and figures/jpkpd/preview/{name}.png")
