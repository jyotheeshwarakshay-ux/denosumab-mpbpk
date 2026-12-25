"""Paper 2 - Figure S1: Kss at the profile-likelihood maximum, per trial, three arms.

Input : results_summary/kss_profile_paired.csv (written by R/44_kss_paired.R; values are
        R/43's interpolated profile maxima)
Output: figures/figS1_kss_profile_maxima.png (3.5 x 2.9 in, 400 dpi; smallest text 7 pt)
One solid point per trial (20 per arm), thin grey lines joining the same trial across
arms, black median tick, true Kss 1.56 nM (black dashed). No title, no p values.
Expected medians (as R/43): A_M1 2.1505, D_OR 2.4032, D_M1 5.3723.
Run from the project root: python3 figures/figS1_kss_profile_maxima.py
With --jpkpd: figures/jpkpd/FigS1.eps (+ preview PNG), 84 mm wide (single column), Arial,
smallest text 8 pt (figures/_jpkpd.py). The PNG above is not written.
"""
import csv
import statistics
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter, NullLocator

JPKPD = "--jpkpd" in sys.argv   # Springer JPKPD artwork (figures/_jpkpd.py)
FS = 8 if JPKPD else 7          # smallest lettering
W, H = (84 / 25.4, 2.9 * 84 / 25.4 / 3.5) if JPKPD else (3.5, 2.9)
PT_C, LINE_C = "#6585b3", "#cccccc"   # solid, no transparency
TRUTH = 1.56
CSV = "results_summary/kss_profile_paired.csv"
OUT = "figures/figS1_kss_profile_maxima.png"
ARMS = ["A_M1", "D_OR", "D_M1"]
LABELS = ["Design A\nBLQ dropped", "Design D\nno data lost", "Design D\nBLQ dropped"]
EXPECTED = {"A_M1": 2.1505, "D_OR": 2.4032, "D_M1": 5.3723}

with open(CSV, newline="") as f:
    rows = list(csv.DictReader(f))
kss = {a: [float(r[a]) for r in rows] for a in ARMS}

plt.rcParams.update({"font.size": FS, "font.family": "sans-serif", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "ytick.minor.width": 0.4})
if JPKPD:
    import _jpkpd
    plt.rcParams.update(_jpkpd.RC)
fig, ax = plt.subplots(figsize=(W, H))

ax.axhline(TRUTH, color="black", ls="--", lw=0.8, zorder=1)
for r in rows:   # same trial across arms
    ax.plot(range(len(ARMS)), [float(r[a]) for a in ARMS], color=LINE_C, lw=0.4, zorder=2)
medians = {}
for i, a in enumerate(ARMS):
    ax.scatter([i] * len(kss[a]), kss[a], s=9, facecolor=PT_C, edgecolor="white", linewidth=0.3, zorder=3)
    medians[a] = statistics.median(kss[a])
    ax.plot([i - 0.22, i + 0.22], [medians[a]] * 2, color="black", lw=1.4, zorder=4)

ax.set_yscale("log")
ax.set_ylim(0.4, 12)
ax.yaxis.set_major_locator(FixedLocator([0.5, 1, 2, 5, 10]))
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xticks(range(len(ARMS)))
ax.set_xticklabels(LABELS, fontsize=FS)
ax.xaxis.set_minor_locator(NullLocator())
ax.set_xlim(-0.5, len(ARMS) - 0.5)
ax.set_ylabel("Kss at profile maximum (nM)")
ax.text(len(ARMS) - 0.55, TRUTH * 0.93, "true Kss", ha="right", va="top", fontsize=FS, color="black")
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

fig.tight_layout(pad=0.4)
if JPKPD:
    _jpkpd.save(fig, "FigS1", 84)
else:
    fig.savefig(OUT, dpi=400)

print("Median Kss at profile maximum (truth %.2f):" % TRUTH)
ok = True
for a in ARMS:
    m = round(medians[a], 4)
    ok &= m == EXPECTED[a]
    print(f"  {a:5s} n={len(kss[a]):2d}  median {medians[a]:.4f}  bias {100 * (medians[a] / TRUTH - 1):+.1f}%  "
          f"{'OK' if m == EXPECTED[a] else 'MISMATCH (expected %.4f)' % EXPECTED[a]}")
print("All medians match R/43." if ok else "WARNING: medians differ from R/43.")
print("Data range %.3f-%.3f nM (axis 0.4-12)" % (min(min(v) for v in kss.values()), max(max(v) for v in kss.values())))
if not JPKPD:
    print("Wrote", OUT)
