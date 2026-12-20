"""Paper 2 - Kss window: typical total and free denosumab after a 60 mg SC dose.

Input : results_summary/kss_window_typical_60mg.csv, kss_window_crossings.csv,
        blq_by_time_designD.csv (all written by R/37_kss_window_data.R)
Output: figures/fig_kss_window.png (3.5 x 2.9 in, 400 dpi; smallest text 7 pt)
Typical subject, first dosing interval (doses 2 and 3 cross ~55 h later).
Kss 1.56 nM and LLOQ 0.1361 nM as labelled lines; shaded span = the
Kss-informative window from free < Kss to total < LLOQ, with filled markers
at both crossings (R/37 crossing table); design A and D sampling times as tick rows
below the axis; design D BLQ % at 3000/3600/4200 h for interval 1 only (the
interval drawn; 1600 samples each). No red/green: total blue solid, free dark
orange dashed, Kss black dashed, LLOQ grey dotted.
Expected (as R/37): free < Kss from 3403.5 h, total < LLOQ from 4317.0 h,
window 913.5 h; interval-1 BLQ 9 / 19 / 35 % (pooled over doses 7 / 17 / 32).
Run from the project root: python3 figures/fig_kss_window.py
"""
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.ticker import FixedLocator, NullFormatter

PROFILE = "results_summary/kss_window_typical_60mg.csv"
CROSS = "results_summary/kss_window_crossings.csv"
BLQ = "results_summary/blq_by_time_designD.csv"
OUT = "figures/fig_kss_window.png"
KSS, LLOQ = 1.56, 0.1361
DESIGN_A = [12, 24, 72, 168, 336, 720, 1440, 2160]      # R/22 designs$A (h after each dose)
DESIGN_D = [12, 24, 168, 720, 2160, 3000, 3600, 4200]   # R/22 designs$D
LATE = [3000, 3600, 4200]
EXPECTED = {"free": 3403.5, "lloq": 4317.0, "window": 913.5, "blq": {3000: 9, 3600: 19, 4200: 35}}

with open(PROFILE, newline="") as f:
    rows = [r for r in csv.DictReader(f) if r["dose"] == "1" and float(r["time_h"]) > 0]
t = [float(r["time_after_dose_h"]) for r in rows]
total = [float(r["total_nM"]) for r in rows]
free = [float(r["free_nM"]) for r in rows]
with open(CROSS, newline="") as f:
    c1 = next(r for r in csv.DictReader(f) if r["dose"] == "1")
with open(BLQ, newline="") as f:
    blq_rows = {round(float(r["time_after_dose_h"])): r for r in csv.DictReader(f)}
blq = {k: float(r["pct_blq_dose1"]) for k, r in blq_rows.items()}          # interval 1 = the curve shown
t_free, t_lloq = float(c1["free_below_kss_interp_h"]), float(c1["total_below_lloq_interp_h"])

plt.rcParams.update({"font.size": 7, "font.family": "sans-serif", "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "ytick.minor.width": 0.4})
fig, ax = plt.subplots(figsize=(3.5, 2.9))

ax.axvspan(t_free, t_lloq, color="#e6e6e6", lw=0, zorder=0)   # free < Kss, total still >= LLOQ
ax.axhline(KSS, color="black", ls="--", lw=0.8, zorder=1)
ax.axhline(LLOQ, color="#777777", ls=":", lw=0.9, zorder=1)
ax.plot(t, total, color="#4a6fa5", lw=1.3, zorder=3, label="total")
ax.plot(t, free, color="#c25e00", lw=1.0, ls=(0, (4, 1.5)), zorder=3, label="free")

ax.set_yscale("log")
ax.set_ylim(0.01, 100)
ax.set_xlim(0, 4400)
ax.yaxis.set_major_locator(FixedLocator([0.01, 0.1, 1, 10, 100]))
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xticks([0, 1000, 2000, 3000, 4000])
ax.set_ylabel("Typical concentration (nM, log scale)")
ax.text(150, KSS * 1.12, f"Kss {KSS:g} nM", ha="left", va="bottom", fontsize=7, color="black")
ax.text(150, LLOQ * 1.12, f"LLOQ {LLOQ:g} nM", ha="left", va="bottom", fontsize=7, color="#555555")
# band label ends at the band's left edge, just below the Kss line (above it the curves run through)
ax.text(t_free - 70, KSS * 0.9, f"Kss-informative window · {t_lloq - t_free:.1f} h", ha="right", va="top", fontsize=7)
# crossings from R/37's table: free = Kss, total = LLOQ
ax.plot([t_free], [KSS], ls="", marker="o", ms=3.5, color="#c25e00", zorder=4, clip_on=False)
ax.plot([t_lloq], [LLOQ], ls="", marker="o", ms=3.5, color="#4a6fa5", zorder=4, clip_on=False)
ax.legend(loc="lower left", bbox_to_anchor=(0.12, 0.0), frameon=False, fontsize=7, handlelength=2.2)

# sampling designs as tick rows below the axis (x in data, y in axes fraction)
tr = mtransforms.blended_transform_factory(ax.transData, ax.transAxes)
for y, lab, xs in ((-0.17, "A", DESIGN_A), (-0.24, "D", DESIGN_D)):
    ax.plot(xs, [y] * len(xs), ls="", marker="|", ms=5, mew=0.8, color="black", transform=tr, clip_on=False)
    ax.text(-80, y, lab, ha="right", va="center", fontsize=7, transform=tr)
for x in LATE:   # design D % BLQ at its late samples (interval 1), one row below D
    ax.text(x, -0.31, f"{blq[x]:.0f}%", ha="center", va="center", fontsize=7, transform=tr)
# row label inside the row, ending before the first value (too wide for the left margin)
ax.text(2770, -0.31, "D: % below LLOQ", ha="right", va="center", fontsize=7, transform=tr)
ax.set_xlabel("Time after dose (h)", labelpad=40)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)

fig.tight_layout(pad=0.4)
fig.savefig(OUT, dpi=400)

ok = True
win = t_lloq - t_free
match = round(win, 1) == EXPECTED["window"]
ok &= match
print(f"  dose 1: window (free < Kss to total < LLOQ) {win:.1f} h  {'OK' if match else 'MISMATCH (expected %.1f)' % EXPECTED['window']}")
for key, val, exp in (("free < Kss from", float(c1["free_below_kss_interp_h"]), EXPECTED["free"]),
                      ("total < LLOQ from", float(c1["total_below_lloq_interp_h"]), EXPECTED["lloq"])):
    match = round(val, 1) == exp
    ok &= match
    print(f"  dose 1: {key} {val:.1f} h  {'OK' if match else 'MISMATCH (expected %.1f)' % exp}")
for x in LATE:
    match = round(blq[x]) == EXPECTED["blq"][x]
    ok &= match
    r = blq_rows[x]
    print(f"  design D BLQ at {x} h, interval 1: {blq[x]:.1f}% (n {r['n_per_dose']}, SE {float(r['se_dose1']):.2f})"
          f"  [pooled {float(r['pct_blq']):.1f}%]  {'OK' if match else 'MISMATCH (expected %d%%)' % EXPECTED['blq'][x]}")
print("All values match R/37." if ok else "WARNING: values differ from R/37.")
print("Wrote", OUT)
