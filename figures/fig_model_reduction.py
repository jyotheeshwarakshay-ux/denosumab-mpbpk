#!/usr/bin/env python3
"""
Paper 2, Figure 1: reduction of the whole-body denosumab PBPK-TMDD model
to the clinical two-compartment QSS-TMDD form.

Schematic only. No data, no simulation: every element is the model structure
as described in the manuscript Methods and implemented in R/13-R/18.

Run with the project venv, as figures/fig4_kss_sse.py does:
    ~/pharmacometrics/.venv/bin/python figures/fig_model_reduction.py
Writes figures/fig_model_reduction.png at 400 dpi, 7.2 x 3.4 in (183 mm,
full page width). Smallest text 7 pt.
With --jpkpd: figures/jpkpd/Fig1.eps (+ preview PNG), 174 mm wide, Arial,
smallest text 8 pt (figures/_jpkpd.py); symbols as plain text (Kss, ka, Vc ...,
no subscripts); empty space below the captions trimmed. The PNG above is not written.
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.path import Path

JPKPD = "--jpkpd" in sys.argv   # Springer JPKPD artwork (figures/_jpkpd.py)
FS = 8 if JPKPD else 7          # smallest lettering
YMIN = 5.0 if JPKPD else 0.0   # --jpkpd: trim empty space below the captions


def sym(math, plain):
    return plain if JPKPD else math


GREY, BLUE, ORANGE, LIGHT = "#555555", "#4C72B0", "#C25E00", "#E8E8E8"

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": FS,
    "ytick.labelsize": FS, "legend.fontsize": FS,
    "savefig.dpi": 400, "savefig.bbox": "tight",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
if JPKPD:
    import _jpkpd
    plt.rcParams.update(_jpkpd.RC)


def box(ax, x, y, w, h, label, fc="white", ec=GREY, fs=FS, lw=0.8):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                 boxstyle="round,pad=0.4,rounding_size=1.2",
                 fc=fc, ec=ec, lw=lw, zorder=2))
    ax.text(x + w / 2, y + h / 2, label, ha="center", va="center",
            fontsize=fs, zorder=3)


def arrow(ax, x0, y0, x1, y1, lw=0.9, color=GREY, style="-|>"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style,
                 mutation_scale=8, lw=lw, color=color, zorder=4,
                 shrinkA=0, shrinkB=0))


def main():
    fig, ax = plt.subplots(figsize=(7.2, 3.4 * (50 - YMIN) / 50))
    ax.set_xlim(0, 100)
    ax.set_ylim(YMIN, 50)
    ax.axis("off")

    ax.text(14, 47.0, "Whole-body PBPK\u2013TMDD", ha="center", fontsize=9, fontweight="bold")
    ax.text(51, 47.0, "Lumped by time scale", ha="center", fontsize=9, fontweight="bold")
    ax.text(86, 47.0, "Clinical QSS-TMDD", ha="center", fontsize=9, fontweight="bold")

    # --- stage 1: whole-body PBPK (R/13-R/15) ---
    rows = ["lung", "liver", "muscle", "bone", "+ 11 more"]
    ys = [39.5, 35.3, 31.1, 26.9, 22.7]
    for t, yy in zip(rows, ys):
        box(ax, 1.5, yy, 14, 3.4, t if t.startswith("+") else f"{t}   v | i", fs=FS)
    box(ax, 19, 14.0, 9.5, 7.0, "lymph\nnode", fs=FS)
    ends = [20.6, 19.0, 17.4, 15.8, 14.2]          # spread down the node's left edge
    for yy, ye in zip(ys, ends):
        arrow(ax, 15.9, yy + 1.7, 18.6, ye, lw=0.5)
    ax.text(14, 6.5,
            "15 tissues, each with a vascular (v)\nand an interstitial (i) space; shared\n"
            "lymph node; splanchnic blood via liver",
            ha="center", fontsize=FS, color=GREY, style="italic", linespacing=1.4)

    arrow(ax, 29.5, 29, 33.0, 29, lw=1.4, color="black")
    ax.text(31.2, 30.6, "lump", ha="center", fontsize=FS, zorder=5,
            bbox=dict(fc="white", ec="none", pad=0.6))   # bone-central connector passes behind

    # --- stage 2: three time-scale groups (R/18) ---
    box(ax, 34.0, 34.5, 34, 8.2,
        "central  \u00b7  < 10 h\nplasma, lymph node, vascular spaces\nand fast interstitia of 10 tissues",
        fc=LIGHT, fs=FS)
    box(ax, 34.0, 25.0, 34, 6.4,
        "intermediate  \u00b7  56\u2013127 h\nskin, muscle, adipose, other", fc=LIGHT, fs=FS)
    box(ax, 34.0, 17.0, 34, 4.8, "bone interstitium  \u00b7  456 h", fc=LIGHT, fs=FS)
    arrow(ax, 51, 34.3, 51, 31.6, style="<|-|>", lw=0.7)
    # bone exchanges with central only (R/56e): routed along the left side
    ax.add_patch(FancyArrowPatch(path=Path([(33.6, 19.4), (32.3, 19.4), (32.3, 38.6), (33.6, 38.6)]),
                 arrowstyle="<|-|>", mutation_scale=8, lw=0.7, color=GREY, zorder=3,
                 shrinkA=0, shrinkB=0))
    ax.plot([31.7, 32.9], [29, 29], color="white", lw=8, zorder=3.5, solid_capstyle="butt")  # line jump under "lump"
    ax.text(51, 6.5,
            sym("amounts split by equilibrium proportions,\nwhich preserves V$_{ss}$",
                "amounts split by equilibrium proportions,\nwhich preserves Vss"),
            ha="center", fontsize=FS, color=GREY, style="italic", linespacing=1.4)

    arrow(ax, 69.0, 29, 73.6, 29, lw=1.4, color="black")
    ax.text(71.6, 24.5, "merge\nbone", ha="center", fontsize=FS, linespacing=1.2)

    # --- stage 3: clinical two-compartment QSS-TMDD (Choi et al.) ---
    box(ax, 75.5, 40.0, 10, 3.8, "depot", fs=FS)
    arrow(ax, 80.5, 39.8, 80.5, 36.8, lw=0.8)
    ax.text(81.6, 38.2, sym("k$_a$, F", "ka, F"), fontsize=FS, va="center")
    box(ax, 75.5, 29.5, 16, 7.0, sym("V$_c$", "Vc"), fc="white", fs=10)
    box(ax, 75.5, 18.0, 16, 6.0, sym("V$_p$", "Vp"), fc="white", fs=10)
    arrow(ax, 83.5, 29.3, 83.5, 24.1, style="<|-|>", lw=0.8)
    ax.text(84.8, 26.7, "Q", fontsize=8, va="center")
    arrow(ax, 92.2, 33.0, 98.5, 33.0, color=BLUE, lw=0.9)    # CL leaves the system
    ax.text(95.35, 33.9, "CL", fontsize=FS, color=BLUE, ha="center", va="bottom")
    ax.text(83.5, 12.6, sym("+ RANKL binding under QSS:\nK$_{ss}$, R$_0$, k$_{int}$, k$_{syn}$",
                "+ RANKL binding under QSS:\nKss, R0, kint, ksyn"),
            ha="center", fontsize=FS, color=ORANGE, linespacing=1.3)
    ax.text(83.5, 6.5, "the structure fitted clinically",
            ha="center", fontsize=FS, color=GREY, style="italic")

    if JPKPD:
        _jpkpd.save(fig, "Fig1", 174, tight=True)
        plt.close(fig)
        return
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "fig_model_reduction.png")
    fig.savefig(out)
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    main()
