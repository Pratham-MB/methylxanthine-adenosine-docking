"""Where the docking result actually lives: neuron -> synapse -> receptor.

Writes fig_biology.png (light) and fig_biology_dark.png.
"""

from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import (Circle, FancyBboxPatch, FancyArrowPatch,
                                Polygon, Rectangle, Ellipse)

OUT = Path(__file__).resolve().parent / "06_figures"
OUT.mkdir(exist_ok=True)

THEMES = {
    "light": dict(bg="#FFFFFF", ink="#141A2E", dim="#5A6B85", soft="#EEF1F5",
                  membrane="#C9D3DE", cell="#DCE6F2", suffix=""),
    "dark":  dict(bg="#232A33", ink="#F2F4F7", dim="#A8B2BF", soft="#2E3641",
                  membrane="#4A5563", cell="#323B47", suffix="_dark"),
}

ADENOSINE = "#2BB3A3"
BLOCKER = "#6B8CFF"
A1_COL = "#C77DFF"
A2A_COL = "#FF8A3D"


def draw(theme: dict) -> None:
    bg, ink, dim = theme["bg"], theme["ink"], theme["dim"]
    soft, membrane, cell = theme["soft"], theme["membrane"], theme["cell"]

    fig, axes = plt.subplots(1, 3, figsize=(14.4, 5.0))
    fig.patch.set_facecolor(bg)
    for ax in axes:
        ax.set_facecolor(bg)
        ax.set_xlim(0, 10)
        ax.set_ylim(0, 10)
        ax.axis("off")

    font = "DejaVu Sans"
    head = dict(fontsize=15, fontweight="bold", color=ink, fontfamily=font)
    note = dict(fontsize=11.5, color=dim, fontfamily=font)

    # ---------------------------------------------------------------- panel 1
    ax = axes[0]
    ax.text(0.2, 9.5, "1.  In the brain", ha="left", va="top", **head)

    # dendrites
    rng = np.random.default_rng(3)
    soma = (2.6, 5.4)
    for angle in np.linspace(100, 260, 7):
        a = np.deg2rad(angle)
        x1, y1 = soma[0] + 0.95 * np.cos(a), soma[1] + 0.95 * np.sin(a)
        x2, y2 = soma[0] + 2.5 * np.cos(a), soma[1] + 2.5 * np.sin(a)
        ax.plot([x1, x2], [y1, y2], color=membrane, lw=2.4, solid_capstyle="round")
        for branch in (-22, 22):
            b = np.deg2rad(angle + branch)
            ax.plot([x2, x2 + 0.9 * np.cos(b)], [y2, y2 + 0.9 * np.sin(b)],
                    color=membrane, lw=1.8, solid_capstyle="round")

    ax.add_patch(Circle(soma, 1.0, facecolor=cell, edgecolor=membrane, lw=2.2, zorder=3))
    ax.add_patch(Circle(soma, 0.34, facecolor=membrane, edgecolor="none", zorder=4))

    # axon with myelin
    ax.plot([3.6, 8.0], [5.4, 5.4], color=membrane, lw=2.6, solid_capstyle="round", zorder=2)
    for x in (4.3, 5.4, 6.5):
        ax.add_patch(Ellipse((x, 5.4), 0.85, 0.62, facecolor=cell,
                             edgecolor=membrane, lw=1.8, zorder=3))
    # terminal
    ax.add_patch(Circle((8.3, 5.4), 0.62, facecolor=cell, edgecolor=membrane,
                        lw=2.2, zorder=3))
    # next cell
    ax.add_patch(Circle((9.5, 3.9), 0.85, facecolor=soft, edgecolor=membrane,
                        lw=1.8, zorder=2))

    ax.add_patch(FancyBboxPatch((7.35, 2.85), 2.45, 3.35,
                                boxstyle="round,pad=0.08,rounding_size=0.18",
                                facecolor="none", edgecolor=ADENOSINE,
                                lw=1.8, ls=(0, (4, 3)), zorder=5))
    ax.text(8.58, 6.55, "the synapse", ha="center", va="bottom",
            fontsize=11.5, color=ADENOSINE, fontfamily=font, fontweight="bold")
    ax.text(0.2, 1.6,
            "Adenosine builds up through the day and\nsettles on receptors here. That is what\nmakes you feel tired.",
            ha="left", va="bottom", **note)

    # ------------------------------------------------- shared synapse drawing
    def synapse(ax, blocked: bool):
        # presynaptic terminal above, postsynaptic membrane below
        ax.add_patch(Rectangle((0.6, 7.0), 8.8, 1.8, facecolor=cell,
                               edgecolor=membrane, lw=1.8, zorder=1))
        ax.text(5.0, 7.9, "presynaptic terminal", ha="center", va="center",
                fontsize=11, color=dim, fontfamily=font)

        # postsynaptic membrane as a bilayer band
        ax.add_patch(Rectangle((0.6, 3.1), 8.8, 0.92, facecolor=membrane,
                               edgecolor="none", zorder=2))
        ax.add_patch(Rectangle((0.6, 2.0), 8.8, 1.1, facecolor=cell,
                               edgecolor="none", zorder=1))
        ax.text(5.0, 2.45, "postsynaptic neuron", ha="center", va="center",
                fontsize=11, color=dim, fontfamily=font)

        # the two receptors, sitting in the membrane
        pockets = []
        for x, name, colour in ((2.7, "A1", A1_COL), (6.9, "A2A", A2A_COL)):
            ax.add_patch(FancyBboxPatch((x - 0.85, 2.95), 1.7, 1.25,
                                        boxstyle="round,pad=0.02,rounding_size=0.16",
                                        facecolor=colour, edgecolor="none",
                                        alpha=0.85, zorder=3))
            # binding pocket: a notch in the top face
            ax.add_patch(Polygon([[x - 0.42, 4.2], [x + 0.42, 4.2],
                                  [x + 0.26, 3.62], [x - 0.26, 3.62]],
                                 closed=True, facecolor=bg, edgecolor="none", zorder=4))
            ax.text(x, 3.28, name, ha="center", va="center", fontsize=13,
                    fontweight="bold", color="white", fontfamily=font, zorder=5)
            pockets.append(x)
        return pockets

    def adenosine_dot(ax, x, y, r=0.3, alpha=1.0, z=6):
        ax.add_patch(Circle((x, y), r, facecolor=ADENOSINE, edgecolor=bg,
                            lw=1.4, alpha=alpha, zorder=z))

    def blocker_hex(ax, x, y, r=0.38, z=6):
        angles = np.linspace(0, 2 * np.pi, 7) + np.pi / 6
        pts = [[x + r * np.cos(a), y + r * np.sin(a)] for a in angles]
        ax.add_patch(Polygon(pts, closed=True, facecolor=BLOCKER,
                             edgecolor=bg, lw=1.4, zorder=z))

    # ---------------------------------------------------------------- panel 2
    ax = axes[1]
    ax.text(0.2, 9.5, "2.  Normally, adenosine binds", ha="left", va="top", **head)
    pockets = synapse(ax, blocked=False)
    for x in pockets:
        adenosine_dot(ax, x, 3.95, r=0.32)
    for x, y in ((1.3, 5.9), (4.4, 6.3), (5.6, 5.4), (8.4, 6.1), (3.6, 5.2)):
        adenosine_dot(ax, x, y, r=0.27, alpha=0.75, z=5)
    ax.annotate("", xy=(pockets[0], 4.35), xytext=(pockets[0], 5.5),
                arrowprops=dict(arrowstyle="-|>", color=ADENOSINE, lw=2))
    ax.annotate("", xy=(pockets[1], 4.35), xytext=(pockets[1], 5.5),
                arrowprops=dict(arrowstyle="-|>", color=ADENOSINE, lw=2))
    ax.text(5.0, 0.95,
            "Adenosine (teal) settles into both receptors\nand the neuron quietens down.",
            ha="center", va="bottom", **note)

    # ---------------------------------------------------------------- panel 3
    ax = axes[2]
    ax.text(0.2, 9.5, "3.  A methylxanthine takes the seat", ha="left", va="top", **head)
    pockets = synapse(ax, blocked=True)
    for x in pockets:
        blocker_hex(ax, x, 3.95)
    # adenosine now floating, unable to dock
    for x, y in ((1.5, 5.6), (3.9, 6.2), (5.9, 5.6), (8.2, 6.0)):
        adenosine_dot(ax, x, y, r=0.27, alpha=0.75, z=5)
    for x in pockets:
        adenosine_dot(ax, x, 5.5, r=0.3, alpha=0.9, z=6)
        ax.plot([x, x], [5.15, 4.55], color=dim, lw=1.6, ls=(0, (3, 2)), zorder=5)
        for d in (-1, 1):
            ax.plot([x - 0.2 * d, x + 0.2 * d], [4.65, 5.05],
                    color="#D9534F", lw=2.4, solid_capstyle="round", zorder=7)
    ax.text(5.0, 0.95,
            "The compound (blue) occupies the same pocket, so\nadenosine cannot signal — and you feel awake.",
            ha="center", va="bottom", **note)

    fig.suptitle(
        "Every docking score in this hypothesis is a prediction about how well a compound holds that one seat",
        fontsize=14, color=ink, y=0.985, fontfamily=font)
    fig.subplots_adjust(top=0.90, bottom=0.04, left=0.015, right=0.985, wspace=0.08)
    out = OUT / f"fig_biology{theme['suffix']}.png"
    fig.savefig(out, dpi=200, facecolor=bg)
    plt.close(fig)
    print("wrote", out.name)


for name in ("light", "dark"):
    draw(THEMES[name])
