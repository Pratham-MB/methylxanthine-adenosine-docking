"""Figures for the H2 presentation, built from h2_docking_scores.csv."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent / "06_figures"
OUT.mkdir(exist_ok=True)
CSV = Path(__file__).resolve().parent / "05_results" / "h2_docking_scores.csv"

COMPOUNDS = ["caffeine", "theophylline", "theobromine", "paraxanthine"]
NICE = {c: c.capitalize() for c in COMPOUNDS}
COLOURS = {
    "caffeine": "#6B8CFF",
    "theophylline": "#FF8A3D",
    "theobromine": "#4ADE80",
    "paraxanthine": "#C77DFF",
}
# ---- dark theme ----------------------------------------------------------
BG = "#232A33"
PANEL = "#2E3641"
FG = "#F2F4F7"
DIM = "#A8B2BF"
GRID = "#333C48"
AXIS = "#5A6675"
LIME = "#F4B740"

THRESHOLD = 0.5
INK = "#F2F4F7"
MUTED = "#A8B2BF"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 15,
    "axes.edgecolor": AXIS,
    "axes.labelcolor": INK,
    "axes.titlesize": 17,
    "text.color": INK,
    "xtick.color": DIM,
    "ytick.color": DIM,
    "figure.facecolor": BG,
    "axes.facecolor": BG,
    "savefig.facecolor": BG,
})

df = pd.read_csv(CSV)
df["compound"] = df["compound"].str.lower().str.strip()

stats = (df.groupby(["compound", "receptor"])["best_score"]
           .agg(["mean", "std", "min", "max", "count"]).reset_index())


def tidy(ax, spines=("top", "right")):
    for s in spines:
        ax.spines[s].set_visible(False)


# -- 1. grouped bar: mean score by compound and receptor --------------------

fig, ax = plt.subplots(figsize=(11, 5.8))

rows = []
for c in COMPOUNDS:
    for receptor in ["A1", "A2A"]:
        row = stats[(stats.compound == c) & (stats.receptor == receptor)].iloc[0]
        rows.append((c, receptor, row["mean"], row["std"]))
rows.sort(key=lambda r: r[2])

y = np.arange(len(rows))[::-1]
for yi, (c, receptor, mean, sd) in zip(y, rows):
    ax.errorbar(mean, yi, xerr=sd, fmt="none",
                ecolor=COLOURS[c], elinewidth=3, capsize=5, capthick=2, zorder=2)
    ax.plot(mean, yi, "o", ms=15, color=COLOURS[c],
            alpha=0.55 if receptor == "A1" else 1.0,
            markeredgecolor=BG, markeredgewidth=1.6, zorder=3)
    ax.text(mean + sd + 0.013, yi, f"{mean:.3f}", va="center", ha="right",
            fontsize=13, color=INK)

ax.set_yticks(y, [f"{NICE[c]}  ·  {r}" for c, r, _, _ in rows], fontsize=14)
ax.set_xlabel("Mean best-pose score, ± 1 SD  (kcal/mol)")
ax.set_xlim(-5.88, -5.26)
ax.invert_xaxis()
tidy(ax, spines=("top", "right", "left"))
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color=GRID, lw=1)
ax.set_axisbelow(True)
ax.set_title("Ranked by predicted affinity — stronger at the top",
             loc="left", pad=16)
ax.annotate(
    "note the axis: the whole chart spans 0.62 kcal/mol",
    xy=(0.02, 0.90), xycoords="axes fraction", ha="left",
    fontsize=12.5, color=MUTED,
)
fig.tight_layout()
fig.savefig(OUT / "fig_means.png", dpi=200, facecolor=BG)
plt.close(fig)


# -- 2. all 80 runs: reproducibility ----------------------------------------

fig, ax = plt.subplots(figsize=(11, 5.6))
positions, labels = [], []
pos = 0
rng = np.random.default_rng(7)
for c in COMPOUNDS:
    for receptor in ["A1", "A2A"]:
        vals = df[(df.compound == c) & (df.receptor == receptor)]["best_score"]
        jitter = rng.uniform(-0.17, 0.17, len(vals))
        ax.scatter(np.full(len(vals), pos) + jitter, vals,
                   s=70, color=COLOURS[c],
                   alpha=0.5 if receptor == "A1" else 0.9,
                   edgecolor=BG, linewidth=1.1, zorder=3)
        positions.append(pos)
        labels.append(receptor)
        pos += 1
    ax.text(pos - 1.5, -0.145, NICE[c], transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=14, color=INK)
    pos += 0.65

ax.set_xticks(positions, labels, fontsize=13)
ax.set_ylabel("Best-pose score (kcal/mol)")
tidy(ax)
ax.grid(axis="y", color=GRID, lw=1)
ax.set_axisbelow(True)
ax.set_title("Ten random seeds per group — the search is near-deterministic",
             loc="left", pad=16)
ax.text(0.995, 0.04,
        "mean within-group SD = 0.012 kcal/mol",
        transform=ax.transAxes, ha="right", fontsize=12, color=MUTED)
fig.tight_layout()
fig.subplots_adjust(bottom=0.20)
fig.savefig(OUT / "fig_runs.png", dpi=200, bbox_inches="tight", facecolor=BG)
plt.close(fig)


# -- 3. receptor preference, against the threshold --------------------------

fig, ax = plt.subplots(figsize=(11, 4.9))
diffs = []
for c in COMPOUNDS:
    a1 = stats[(stats.compound == c) & (stats.receptor == "A1")]["mean"].iloc[0]
    a2a = stats[(stats.compound == c) & (stats.receptor == "A2A")]["mean"].iloc[0]
    diffs.append(a2a - a1)

y = np.arange(len(COMPOUNDS))[::-1]
ax.axvspan(-THRESHOLD, THRESHOLD, color=FG, alpha=0.09, zorder=0)
ax.axvline(0, color=MUTED, lw=1, zorder=1)
ax.barh(y, diffs, height=0.5,
        color=[COLOURS[c] for c in COMPOUNDS], zorder=3)
for yi, d in zip(y, diffs):
    ax.text(d - 0.016 if d < 0 else d + 0.016, yi, f"{d:+.3f}",
            va="center", ha="right" if d < 0 else "left",
            fontsize=13, color=INK)

ax.set_yticks(y, [NICE[c] for c in COMPOUNDS])
ax.set_xlim(-0.62, 0.62)
ax.set_xlabel("A2A mean − A1 mean  (kcal/mol)", labelpad=10)
tidy(ax)
ax.grid(axis="x", color=GRID, lw=1)
ax.set_axisbelow(True)
ax.text(0.5, -0.42,
        f"← stronger at A2A      shaded band = ±{THRESHOLD} kcal/mol "
        "threshold      stronger at A1 →",
        transform=ax.transAxes, ha="center", fontsize=12.5, color=MUTED)
ax.set_title("No compound escapes the threshold band — none prefers a receptor",
             loc="left", pad=16)
fig.subplots_adjust(bottom=0.30)
fig.tight_layout(rect=(0, 0.08, 1, 1))
fig.savefig(OUT / "fig_preference.png", dpi=200, facecolor=BG)
plt.close(fig)


# -- 4. significant vs meaningful -------------------------------------------

fig, ax = plt.subplots(figsize=(11, 3.4))
total_spread = stats["mean"].max() - stats["mean"].min()
ax.barh([1], [THRESHOLD], height=0.42, color=DIM, alpha=0.40)
ax.barh([0], [total_spread], height=0.42, color=LIME)
ax.text(THRESHOLD + 0.012, 1, f"{THRESHOLD:.2f}  threshold declared before docking",
        va="center", fontsize=13, color=INK)
ax.text(total_spread + 0.012, 0,
        f"{total_spread:.3f}  largest difference we measured",
        va="center", fontsize=13, color=INK)
ax.set_yticks([0, 1], ["Observed", "Threshold"], fontsize=13)
ax.set_xlim(0, 0.95)
ax.set_xlabel("kcal/mol")
tidy(ax, spines=("top", "right", "left"))
ax.grid(axis="x", color=GRID, lw=1)
ax.set_axisbelow(True)
ax.set_title("Statistically certain, chemically negligible", loc="left", pad=14)
fig.tight_layout()
fig.savefig(OUT / "fig_threshold.png", dpi=200, facecolor=BG)
plt.close(fig)

print("wrote:", *[p.name for p in sorted(OUT.glob("fig_*.png"))])
print("\ngroup means")
print(stats.to_string(index=False, float_format="%.3f"))
print("\ntotal spread:", round(total_spread, 3))
