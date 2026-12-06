"""Four methylxanthine structures, aligned on the shared xanthine core."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
import io
from PIL import Image

OUT = Path(__file__).resolve().parent / "06_figures"
OUT.mkdir(exist_ok=True)

SMILES = {
    "caffeine":     "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
    "theophylline": "CN1C2=C(C(=O)N(C1=O)C)NC=N2",
    "theobromine":  "CN1C=NC2=C1C(=O)NC(=O)N2C",
    "paraxanthine": "CN1C=NC2=C1C(=O)N(C(=O)N2)C",
}
ORDER = ["caffeine", "theophylline", "theobromine", "paraxanthine"]
COLOURS = {
    "caffeine": "#6B8CFF",
    "theophylline": "#FF8A3D",
    "theobromine": "#4ADE80",
    "paraxanthine": "#C77DFF",
}
import sys as _sys
LIGHT = "--light" in _sys.argv
BG = "#FFFFFF" if LIGHT else "#232A33"
FG = "#141A2E" if LIGHT else "#F2F4F7"
DIM = "#5A6B85" if LIGHT else "#A8B2BF"
SUFFIX = "_light" if LIGHT else ""
METHYLS = {
    "caffeine": "N1, N3, N7",
    "theophylline": "N1, N3",
    "theobromine": "N3, N7",
    "paraxanthine": "N1, N7",
}

CORE = Chem.MolFromSmarts("[#7]1[#6](=[#8])[#7][#6]2[#7][#6][#7][#6]2[#6]1=[#8]")

template = Chem.MolFromSmiles(SMILES["caffeine"])
rdDepictor.Compute2DCoords(template)


def render(name: str, size=(520, 420)) -> Image.Image:
    mol = Chem.MolFromSmiles(SMILES[name])
    try:
        rdDepictor.GenerateDepictionMatching2DStructure(mol, template, refPatt=CORE)
    except Exception:
        rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(*size)
    opts = drawer.drawOptions()
    if not LIGHT:
        rdMolDraw2D.SetDarkMode(opts)
    opts.clearBackground = False
    opts.bondLineWidth = 3
    opts.addStereoAnnotation = False
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGBA")


fig, axes = plt.subplots(1, 4, figsize=(13.0, 3.9))
fig.patch.set_facecolor(BG)

for ax, name in zip(axes, ORDER):
    ax.imshow(render(name))
    ax.axis("off")
    ax.set_title(name.capitalize(), fontsize=17, color=COLOURS[name],
                 fontweight="bold", pad=10, fontfamily="DejaVu Sans")
    ax.text(0.5, -0.06, f"methyl groups at {METHYLS[name]}",
            transform=ax.transAxes, ha="center", va="top",
            fontsize=12.5, color=DIM, fontfamily="DejaVu Sans")

fig.suptitle("One shared xanthine core — the four differ only in where the methyl groups sit",
             fontsize=15, color=FG, y=0.99, fontfamily="DejaVu Sans")
fig.subplots_adjust(top=0.80, bottom=0.10, left=0.02, right=0.98, wspace=0.05)
fig.savefig(OUT / f"fig_structures{SUFFIX}.png", dpi=200, facecolor=BG)
print(f"wrote fig_structures{SUFFIX}.png")
