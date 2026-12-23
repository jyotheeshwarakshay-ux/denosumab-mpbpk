"""Paper 2, Figure 2: lumping comparison - free plasma denosumab after 6, 60, 210 mg SC.

Input : results_summary/lumping_profiles.csv, lumping_deviation.csv (R/38_lumping_profiles.R)
Output: figures/fig_lumping_profiles.png (7.2 x 4.8 in, six panels, 400 dpi; smallest text 7 pt)
Four curves per panel: full PBPK-TMDD, 3-cmt lumped, 2-cmt lumped (R/18) and Choi 2025
clinical model (R/16). Base central plasma volume 3.126 L only. Free drug collapses once the
target dominates, so each panel's time axis ends shortly after the full model falls below the
0.001 ug/mL axis floor. Dotted line = 0.01 ug/mL, the end of R/18's comparison window.
Bottom row: 3-cmt and 2-cmt / full on a linear axis (0.7-1.3, +/-10 % band), from day 1;
vertical dotted line = where full falls below 0.01 ug/mL; curves past it in faint grey
(outside the comparison window). Reference line at 1.0 light grey, behind the curves. Choi left out of the ratio row
(up to 1739 % off; it would flatten the lumped curves).
Expected max |model/full - 1| (R/38, 3.126 L; day 1 while full > 0.01 ug/mL):
  3-cmt 0.1 / 0.5 / 1.3 %; 2-cmt 0.2 / 9.5 / 20.2 % at 6 / 60 / 210 mg.
Run from the project root: ~/pharmacometrics/.venv/bin/python figures/fig_lumping_profiles.py
With --jpkpd: figures/jpkpd/Fig2.eps (+ preview PNG), 174 mm wide, height in proportion, Arial,
smallest text 8 pt (figures/_jpkpd.py); the PNG above is not written.
"""
import csv
import math
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter

JPKPD = "--jpkpd" in sys.argv   # Springer JPKPD artwork (figures/_jpkpd.py)
FS = 8 if JPKPD else 7          # smallest lettering
W, H = (174 / 25.4, 4.8 * 174 / 25.4 / 7.2) if JPKPD else (7.2, 4.8)
PROFILE = "results_summary/lumping_profiles.csv"
DEV = "results_summary/lumping_deviation.csv"
OUT = "figures/fig_lumping_profiles.png"
PLASMA = "3.126"
DOSES = [6, 60, 210]
FLOOR, CUTOFF = 1e-3, 0.01                      # axis floor; R/18 comparison cutoff (ug/mL)
GREY, BLUE, ORANGE = "#555555", "#4C72B0", "#C25E00"   # as Figure 1
STYLE = {  # model: (label, colour, linestyle, width, z)
    "full":  ("full PBPK–TMDD", "black", "-", 1.6, 2),
    "3-cmt": ("3-cmt lumped", BLUE, (0, (5, 2)), 1.1, 4),
    "2-cmt": ("2-cmt lumped", ORANGE, (0, (1.2, 1.4)), 1.3, 3),
    "Choi":  ("Choi 2025 clinical", GREY, (0, (6, 2, 1.2, 2)), 1.0, 1),
}
EXPECTED = {("3-cmt", 6): 0.1, ("3-cmt", 60): 0.5, ("3-cmt", 210): 1.3,
            ("2-cmt", 6): 0.2, ("2-cmt", 60): 9.5, ("2-cmt", 210): 20.2}

prof = defaultdict(lambda: ([], []))
with open(PROFILE, newline="") as f:
    for r in csv.DictReader(f):
        if math.isclose(float(r["plasma_L"]), float(PLASMA)):
            t, c = prof[(int(r["dose_mg"]), r["model"])]
            t.append(float(r["time_day"]))
            c.append(float(r["free_ug_mL"]))
with open(DEV, newline="") as f:
    dev = {(r["model"], int(r["dose_mg"])): r for r in csv.DictReader(f)
           if math.isclose(float(r["plasma_L"]), float(PLASMA))}

plt.rcParams.update({"font.size": FS, "font.family": "sans-serif", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "ytick.minor.width": 0.4})
if JPKPD:
    import _jpkpd
    plt.rcParams.update(_jpkpd.RC)
fig, grid = plt.subplots(2, 3, figsize=(W, H), sharex="col",
                         gridspec_kw={"height_ratios": [1.45, 1]})
top, bot = grid[0], grid[1]
RATIO_LIM, BAND = (0.7, 1.3), 0.10

for j, dose in enumerate(DOSES):
    ax, rx = top[j], bot[j]
    tf, cf = prof[(dose, "full")]
    t_end = next(t for t, c in zip(tf, cf) if t > 1 and c < FLOOR)
    t_cut = max(t for t, c in zip(tf, cf) if t >= 1 and c > CUTOFF)      # end of R/18's window
    xmax = math.ceil(t_end * 1.12 / 10) * 10
    # top row: profiles (unchanged)
    ax.axhline(CUTOFF, color="#999999", ls=":", lw=0.6, zorder=0)
    for m, (lab, col, ls, lw, z) in STYLE.items():
        t, c = prof[(dose, m)]
        k = [i for i, x in enumerate(t) if x <= xmax and c[i] > 0]
        ax.plot([t[i] for i in k], [c[i] for i in k], color=col, ls=ls, lw=lw, zorder=z, label=lab)
    ax.set_yscale("log")
    ax.set_ylim(FLOOR, 60)
    ax.set_xlim(0, xmax)
    ax.yaxis.set_major_locator(FixedLocator([0.001, 0.01, 0.1, 1, 10]))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(NullFormatter())
    if j > 0:
        ax.tick_params(labelleft=False)
    ax.set_title(f"{dose} mg SC", fontsize=8, pad=4)
    # bottom row: model / full, lumped models only (Choi reaches 1739 %)
    rx.axhspan(1 - BAND, 1 + BAND, color="#e6e6e6", lw=0, zorder=0)
    rx.axhline(1.0, color="#b0b0b0", lw=0.4, zorder=0.5)   # light, behind the curves
    rx.axvline(t_cut, color="#999999", ls=":", lw=0.8, zorder=1)
    # full weight inside R/18's window (day 1 to cutoff); faint grey past it, where no deviation is quoted
    k_in = [i for i, (t, c) in enumerate(zip(tf, cf)) if 1 <= t <= t_cut]
    k_out = [i for i, (t, c) in enumerate(zip(tf, cf)) if t_cut <= t <= xmax and c > FLOOR]
    for m in ("3-cmt", "2-cmt"):
        lab, col, ls, lw, z = STYLE[m]
        cm = prof[(dose, m)][1]
        rx.plot([tf[i] for i in k_in], [cm[i] / cf[i] for i in k_in], color=col, ls=ls, lw=lw, zorder=z)
        rx.plot([tf[i] for i in k_out], [cm[i] / cf[i] for i in k_out], color="#c8c8c8", ls=ls, lw=0.8, zorder=2)
    rx.set_ylim(*RATIO_LIM)
    rx.set_yticks([0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3])
    rx.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.1f}"))
    if j > 0:
        rx.tick_params(labelleft=False)
    rx.set_xlabel("Time (days)")
    rx.text(t_cut, RATIO_LIM[1], " cutoff", ha="left", va="top", fontsize=FS, color="#777777")
    for a in (ax, rx):
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
top[0].set_ylabel("Free plasma denosumab (\u00b5g/mL)")
bot[0].set_ylabel("Lumped / full PBPK")
top[0].text(top[0].get_xlim()[1], CUTOFF * 1.12, "comparison cutoff", ha="right", va="bottom",
            fontsize=FS, color="#777777")
bot[0].text(0.98 * bot[0].get_xlim()[1], 1 - BAND - 0.015, "\u00b110%", ha="right", va="top",
            fontsize=FS, color="#777777")
h, l = top[0].get_legend_handles_labels()
fig.legend(h, l, loc="upper center", ncol=4, frameon=False, fontsize=FS, handlelength=2.6,
           bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(pad=0.4, rect=(0, 0, 1, 0.94 if JPKPD else 0.955))
fig.align_ylabels(grid[:, 0])
if JPKPD:
    _jpkpd.save(fig, "Fig2", 174)
else:
    fig.savefig(OUT, dpi=400)

# console check: deviation per panel, from R/38's table and recomputed from the profiles
print(f"Max |model/full - 1| per panel (plasma {PLASMA} L; day 1 while full > {CUTOFF} ug/mL):")
ok = True
for dose in DOSES:
    tf, cf = prof[(dose, "full")]
    w = [i for i, (t, c) in enumerate(zip(tf, cf)) if t >= 1 and c > CUTOFF]
    parts = []
    for m in ("3-cmt", "2-cmt", "Choi"):
        cm = prof[(dose, m)][1]
        recomputed = 100 * max(abs(cm[i] / cf[i] - 1) for i in w)
        table = float(dev[(m, dose)]["max_abs_dev_pct"])
        same = abs(recomputed - table) < 1e-6
        exp = EXPECTED.get((m, dose))
        match = same and (exp is None or round(table, 1) == exp)
        ok &= match
        parts.append(f"{m} {table:6.1f}%" + ("" if exp is None else f" {'OK' if match else 'MISMATCH (expected %.1f)' % exp}")
                     + ("" if same else " [profile recompute differs]"))
    print(f"  {dose:3d} mg (window to day {max(tf[i] for i in w):5.1f}): " + " | ".join(parts))
print("All lumped deviations match R/38." if ok else "WARNING: deviations differ from R/38.")
if not JPKPD:
    print("Wrote", OUT)
