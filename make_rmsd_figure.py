"""Why paired RMSD fails on a near-symmetric ring: shape vs atom identity."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor

OUT = Path(__file__).resolve().parent / "06_figures"
OUT.mkdir(exist_ok=True)

import sys as _sys
LIGHT = "--light" in _sys.argv
BLUE = "#4C6EF5" if LIGHT else "#6B8CFF"
ORANGE = "#E8590C" if LIGHT else "#FF8A3D"
INK = "#141A2E" if LIGHT else "#F2F4F7"
MUTED = "#5A6B85" if LIGHT else "#A8B2BF"
BG = "#FFFFFF" if LIGHT else "#232A33"
SUFFIX = "_light" if LIGHT else ""

mol = Chem.MolFromSmiles("CN1C=NC2=C1C(=O)N(C(=O)N2C)C")   # caffeine
rdDepictor.Compute2DCoords(mol)
conf = mol.GetConformer()
pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
                for i in range(mol.GetNumAtoms())])
pts -= pts.mean(axis=0)

theta = np.pi                                   # the crystallographic flip
R = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
flipped = pts @ R.T

bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]


def draw_molecule(ax, coords, colour, alpha=1.0, lw=2.6, ms=46):
    for i, j in bonds:
        ax.plot([coords[i, 0], coords[j, 0]], [coords[i, 1], coords[j, 1]],
                color=colour, lw=lw, alpha=alpha, solid_capstyle="round", zorder=2)
    ax.scatter(coords[:, 0], coords[:, 1], s=ms, color=colour, alpha=alpha,
               edgecolor=BG, linewidth=0.9, zorder=3)


fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.4))
fig.patch.set_facecolor(BG)

# -- left: the two orientations occupy the same space -----------------------
draw_molecule(ax1, pts, BLUE, alpha=0.85)
draw_molecule(ax1, flipped, ORANGE, alpha=0.6)
ax1.set_title("What the eye sees", fontsize=17, color=INK, pad=14,
              fontweight="bold", fontfamily="DejaVu Sans")
ax1.text(0.5, -0.09,
         "The two crystal orientations fill the same pocket volume.\n"
         "Shape overlap: 0.652 Å",
         transform=ax1.transAxes, ha="center", va="top",
         fontsize=13.5, color=MUTED, fontfamily="DejaVu Sans")

# -- right: paired RMSD matches atom i to atom i ----------------------------
draw_molecule(ax2, pts, BLUE, alpha=0.5, lw=2.0, ms=34)
draw_molecule(ax2, flipped, ORANGE, alpha=0.4, lw=2.0, ms=34)
for i in range(0, mol.GetNumAtoms(), 2):
    ax2.plot([pts[i, 0], flipped[i, 0]], [pts[i, 1], flipped[i, 1]],
             color="#F87171", lw=1.3, ls=(0, (3, 2)), alpha=0.85, zorder=4)
ax2.set_title("What paired RMSD measures", fontsize=17, color=INK, pad=14,
              fontweight="bold", fontfamily="DejaVu Sans")
ax2.text(0.5, -0.09,
         "It pairs atom 1 with atom 1, straight across the flip.\n"
         "Paired RMSD: 3.382 Å",
         transform=ax2.transAxes, ha="center", va="top",
         fontsize=13.5, color=MUTED, fontfamily="DejaVu Sans")

for ax in (ax1, ax2):
    ax.set_aspect("equal")
    ax.axis("off")
    lim = np.abs(np.vstack([pts, flipped])).max() * 1.06
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim * 1.05)

fig.subplots_adjust(top=0.84, bottom=0.23, left=0.03, right=0.97, wspace=0.08)
fig.savefig(OUT / f"fig_rmsd{SUFFIX}.png", dpi=200, facecolor=BG)
print(f"wrote fig_rmsd{SUFFIX}.png")
