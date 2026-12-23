"""Paper 2 - Figure 4: Kss estimates from the nlmixr2 SSE (best of two starts).

Input : results_summary/step6b_best_estimates.csv (written by R/35_export_kss_table.R)
Output: figures/fig4_kss_sse.png (3.5 x 2.9 in, 400 dpi; smallest text 7 pt)
One point per simulated trial (20 per group), median bar, median bias % above
each group, true Kss 1.56 nM (dashed) with a +/-30% band.
Expected medians (as R/33): A_M1 2.22, D_OR 2.19, D_M5 3.47, D_M1 4.55.
Run from the project root: python3 figures/fig4_kss_sse.py
With --jpkpd: figures/jpkpd/Fig4.eps (+ preview PNG), 84 mm wide (single column), Arial,
smallest text 8 pt (figures/_jpkpd.py); no green: +/-30% band light grey, truth line and
label black; points solid #6585b3 (= #4a6fa5 at alpha 0.85 on white), no transparency;
x labels on two lines. The PNG above is not written.
"""
import csv
import statistics
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator

JPKPD = "--jpkpd" in sys.argv   # Springer JPKPD artwork (figures/_jpkpd.py)
FS = 8 if JPKPD else 7          # smallest lettering
W, H = (84 / 25.4, 2.9 * 84 / 25.4 / 3.5) if JPKPD else (3.5, 2.9)
BAND_C, TRUTH_C = ("#e6e6e6", "black") if JPKPD else ("#cfe8cf", "#2e7d32")
PT = dict(facecolor="#6585b3") if JPKPD else dict(facecolor="#4a6fa5", alpha=0.85)
CSV = "results_summary/step6b_best_estimates.csv"
OUT = "figures/fig4_kss_sse.png"
JOBS = ["A_M1", "D_OR", "D_M5", "D_M1"]
LABELS = ["A / dropped", "D / none lost", "D / LLOQ/2", "D / dropped"]
TICKLABELS = [l.replace(" / ", "\n") for l in LABELS] if JPKPD else LABELS
EXPECTED = {"A_M1": 2.22, "D_OR": 2.19, "D_M5": 3.47, "D_M1": 4.55}

with open(CSV, newline="") as f:
    rows = list(csv.DictReader(f))
kss = {j: [float(r["KSS"]) for r in rows if r["job"] == j] for j in JOBS}
truth = float(rows[0]["kss_true"])

plt.rcParams.update({"font.size": FS, "font.family": "sans-serif", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "ytick.minor.width": 0.4})
if JPKPD:
    import _jpkpd
    plt.rcParams.update(_jpkpd.RC)
fig, ax = plt.subplots(figsize=(W, H))

ax.axhspan(truth * 0.7, truth * 1.3, color=BAND_C, lw=0, zorder=0)
ax.axhline(truth, color=TRUTH_C, ls="--", lw=0.8, zorder=1)

rng = np.random.default_rng(1)  # fixed jitter so the figure is reproducible
medians = {}
ymax = max(max(v) for v in kss.values())
for i, j in enumerate(JOBS):
    y = np.array(kss[j])
    x = i + rng.uniform(-0.15, 0.15, len(y))
    ax.scatter(x, y, s=9, edgecolor="white", linewidth=0.3, zorder=2, **PT)
    m = statistics.median(y)
    medians[j] = m
    ax.plot([i - 0.28, i + 0.28], [m, m], color="black", lw=1.4, zorder=3)
    ax.text(i, ymax * 1.18, f"{100 * (m / truth - 1):+.0f}%", ha="center", va="bottom", fontsize=FS)

ax.set_yscale("log")
ax.set_ylim(min(min(v) for v in kss.values()) * 0.8, ymax * 1.6)
ticks = [0.5, 1, 2, 5, 10]
ax.yaxis.set_major_locator(FixedLocator([t for t in ticks if ax.get_ylim()[0] <= t <= ax.get_ylim()[1]]))
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xticks(range(len(JOBS)))
ax.set_xticklabels(TICKLABELS, fontsize=FS)
ax.xaxis.set_minor_locator(NullLocator())
ax.set_xlim(-0.55, len(JOBS) - 0.45)
ax.set_ylabel("Estimated Kss (nM, log scale)")
ax.set_xlabel("Design / BLQ handling")
ax.text(len(JOBS) - 0.5, truth * 0.68, f"true Kss {truth:g} nM (±30%)", ha="right", va="top",
        fontsize=FS, color=TRUTH_C)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

fig.tight_layout(pad=0.4)
if JPKPD:
    _jpkpd.save(fig, "Fig4", 84)
else:
    fig.savefig(OUT, dpi=400)

print("Median Kss (truth %.2f):" % truth)
ok = True
for j, lab in zip(JOBS, LABELS):
    m = round(medians[j], 2)
    match = m == EXPECTED[j]
    ok &= match
    print(f"  {j:5s} {lab:14s} n={len(kss[j]):2d}  median {m:.2f}  bias {100 * (medians[j] / truth - 1):+.0f}%  "
          f"{'OK' if match else 'MISMATCH (expected %.2f)' % EXPECTED[j]}")
print("All medians match R/33." if ok else "WARNING: medians differ from R/33.")
if not JPKPD:
    print("Wrote", OUT)
