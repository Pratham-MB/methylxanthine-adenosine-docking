"""
Structure figure for H2.

Draws the four methylxanthines side by side with their methyl groups
highlighted and the ring nitrogens labelled, so the "only the methyl
positions differ" point is visible at a glance.

Run from inside the H2_Docking folder:

    python make_structure_figure.py

Outputs into 06_visuals/images/:
    h2_structures.png            clean version, for your opening slide
    h2_structures_with_scores.png   same, annotated with your docking means
"""

import csv
from io import BytesIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnchoredText
from PIL import Image

from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

# ---------------------------------------------------------------- settings

ROOT = Path.cwd()
FIG_DIR = ROOT / "06_visuals" / "images"
CSV_FILE = ROOT / "05_results" / "h2_docking_scores.csv"

FIG_DIR.mkdir(parents=True, exist_ok=True)

COMPOUNDS = [
    {
        "name": "Caffeine",
        "smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "cid": 2519,
        "source": "coffee, tea, energy drinks",
        "colour": (0.05, 0.80, 0.95),
    },
    {
        "name": "Theophylline",
        "smiles": "CN1C2=C(C(=O)N(C1=O)C)NC=N2",
        "cid": 2153,
        "source": "tea; asthma medication",
        "colour": (1.00, 0.58, 0.12),
    },
    {
        "name": "Theobromine",
        "smiles": "CN1C=NC2=C1C(=O)NC(=O)N2C",
        "cid": 5429,
        "source": "cocoa, chocolate",
        "colour": (0.15, 0.85, 0.50),
    },
    {
        "name": "Paraxanthine",
        "smiles": "CN1C=NC2=C1C(=O)N(C(=O)N2)C",
        "cid": 4687,
        "source": "main human caffeine metabolite",
        "colour": (0.68, 0.42, 0.95),
    },
]

PANEL_W, PANEL_H = 500, 420


# ---------------------------------------------------------------- numbering

def xanthine_numbering(mol):
    """
    Work out which nitrogen is N1, N3, N7 and N9 using the purine-2,6-dione
    connectivity, rather than relying on SMILES atom order.

      N1  sits between the two carbonyl carbons
      C2  is the carbonyl bonded to two nitrogens
      C6  is the carbonyl bonded to one nitrogen and one ring-fusion carbon
      N3  is the other nitrogen on C2
      C5  is the fusion carbon next to C6,  N7 is its five-ring nitrogen
      C4  is the other fusion carbon,       N9 is its five-ring nitrogen
    """
    carbonyls = [
        a.GetIdx() for a in mol.GetAtoms()
        if a.GetSymbol() == "C"
        and any(n.GetSymbol() == "O" and
                mol.GetBondBetweenAtoms(a.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 2
                for n in a.GetNeighbors())
    ]
    if len(carbonyls) != 2:
        raise ValueError(f"Expected 2 carbonyls, found {len(carbonyls)}")

    def ring_neighbours(idx, symbol):
        return [n.GetIdx() for n in mol.GetAtomWithIdx(idx).GetNeighbors()
                if n.GetSymbol() == symbol and n.IsInRing()]

    # C2 has two ring nitrogens; C6 has one
    c2 = c6 = None
    for idx in carbonyls:
        if len(ring_neighbours(idx, "N")) == 2:
            c2 = idx
        else:
            c6 = idx
    if c2 is None or c6 is None:
        raise ValueError("Could not distinguish C2 from C6")

    n1 = next(i for i in ring_neighbours(c2, "N") if i in ring_neighbours(c6, "N"))
    n3 = next(i for i in ring_neighbours(c2, "N") if i != n1)

    c5 = next(i for i in ring_neighbours(c6, "C")
              if mol.GetAtomWithIdx(i).GetDegree() == 3)
    c4 = next(i for i in ring_neighbours(c5, "C") if i != c6)

    n7 = next(i for i in ring_neighbours(c5, "N") if i not in (n1, n3))
    n9 = next(i for i in ring_neighbours(c4, "N") if i not in (n1, n3, n7))

    return {"N1": n1, "N3": n3, "N7": n7, "N9": n9}


def methyl_carbons(mol, nitrogens):
    """Indices of the methyl carbons hanging off each labelled nitrogen."""
    found = {}
    for label, n_idx in nitrogens.items():
        for nbr in mol.GetAtomWithIdx(n_idx).GetNeighbors():
            if nbr.GetSymbol() == "C" and not nbr.IsInRing() and nbr.GetDegree() == 1:
                found[label] = nbr.GetIdx()
    return found


# ---------------------------------------------------------------- drawing

# the shared xanthine core, used to draw all four in the same orientation
CORE = Chem.MolFromSmarts(
    "[#7]1[#6](=[#8])[#7][#6]2[#7][#6][#7][#6]2[#6]1=[#8]"
)

template = Chem.MolFromSmiles(COMPOUNDS[0]["smiles"])
rdDepictor.Compute2DCoords(template)


def trim(img, margin=12):
    """Crop the white border RDKit leaves around the drawing."""
    grey = img.convert("L")
    mask = grey.point(lambda v: 255 if v < 250 else 0)
    box = mask.getbbox()
    if box is None:
        return img
    left, upper, right, lower = box
    return img.crop((
        max(0, left - margin),
        max(0, upper - margin),
        min(img.width, right + margin),
        min(img.height, lower + margin),
    ))


def draw(entry):
    mol = Chem.MolFromSmiles(entry["smiles"])

    numbering = xanthine_numbering(mol)
    methyls = methyl_carbons(mol, numbering)

    # label every ring nitrogen with its position number
    for label, idx in numbering.items():
        atom = mol.GetAtomWithIdx(idx)
        atom.SetProp("atomNote", label)

    rdDepictor.Compute2DCoords(mol)
    try:
        # align on the shared core, not on caffeine itself: caffeine has an
        # extra methyl, so it is not a substructure of the other three
        rdDepictor.GenerateDepictionMatching2DStructure(
            mol, template, refPatt=CORE
        )
    except Exception as exc:
        print(f"  note: could not align {entry['name']} to the core ({exc})")

    highlight = list(methyls.values())
    bond_highlight = []
    for label, c_idx in methyls.items():
        bond = mol.GetBondBetweenAtoms(numbering[label], c_idx)
        if bond is not None:
            bond_highlight.append(bond.GetIdx())

    drawer = rdMolDraw2D.MolDraw2DCairo(PANEL_W, PANEL_H)
    opts = drawer.drawOptions()
    opts.addStereoAnnotation = False
    opts.annotationFontScale = 0.8
    opts.bondLineWidth = 2
    opts.padding = 0.08
    opts.highlightRadius = 0.32

    rdMolDraw2D.PrepareAndDrawMolecule(
        drawer, mol,
        highlightAtoms=highlight,
        highlightBonds=bond_highlight,
        highlightAtomColors={i: entry["colour"] for i in highlight},
        highlightBondColors={i: entry["colour"] for i in bond_highlight},
    )
    drawer.FinishDrawing()

    img = trim(Image.open(BytesIO(drawer.GetDrawingText())))

    present = sorted(methyls, key=lambda k: int(k[1:]))
    absent = sorted(
        (k for k in ("N1", "N3", "N7") if k not in methyls),
        key=lambda k: int(k[1:])
    )

    return img, present, absent


# ---------------------------------------------------------------- scores

scores = {}
if CSV_FILE.exists():
    with CSV_FILE.open() as fh:
        runs = list(csv.DictReader(fh))
    for entry in COMPOUNDS:
        key = entry["name"].lower()
        for receptor in ("A1", "A2A"):
            vals = [float(r["best_score"]) for r in runs
                    if r["compound"] == key and r["receptor"] == receptor]
            if vals:
                scores[(entry["name"], receptor)] = sum(vals) / len(vals)


# ---------------------------------------------------------------- figure

def pad_to(img, width, height):
    """Centre an image on a white canvas so every panel renders at one scale."""
    canvas = Image.new("RGB", (width, height), "white")
    canvas.paste(img, ((width - img.width) // 2, (height - img.height) // 2))
    return canvas


def build(with_scores, outfile):
    panels = [draw(entry) for entry in COMPOUNDS]

    max_w = max(p[0].width for p in panels)
    max_h = max(p[0].height for p in panels)
    panels = [(pad_to(img, max_w, max_h), present, absent)
              for img, present, absent in panels]

    fig = plt.figure(figsize=(12, 9.6))
    grid = fig.add_gridspec(
        2, 4, height_ratios=[1, 1],
        hspace=0.62, wspace=0.10,
        left=0.03, right=0.97, top=0.84, bottom=0.10,
    )

    for n, entry in enumerate(COMPOUNDS):
        row, col = divmod(n, 2)
        ax = fig.add_subplot(grid[row, col * 2:col * 2 + 2])

        img, present, absent = panels[n]

        ax.imshow(img)
        ax.axis("off")

        methyl_text = ", ".join(present)
        missing_text = (", ".join(f"{a}–H" for a in absent)
                        if absent else "no free N–H")

        ax.set_title(
            f"{entry['name']}   ·   CID {entry['cid']}",
            fontsize=14, fontweight="bold", pad=8,
            color=tuple(c * 0.75 for c in entry["colour"]),
        )

        caption = (f"methyls at {methyl_text}   ·   {missing_text}\n"
                   f"{entry['source']}")

        if with_scores:
            a1 = scores.get((entry["name"], "A1"))
            a2a = scores.get((entry["name"], "A2A"))
            if a1 is not None and a2a is not None:
                caption += (f"\ndocking score   A1 {a1:.2f}   "
                            f"A2A {a2a:.2f} kcal/mol")

        ax.text(0.5, -0.06, caption, transform=ax.transAxes,
                ha="center", va="top", fontsize=10.5, color="#333333",
                linespacing=1.45)

    heading = ("The four methylxanthines share one xanthine core and differ\n"
               "only in which ring nitrogens carry a methyl group")
    fig.suptitle(heading, fontsize=15, y=0.975, va="top", linespacing=1.5)

    fig.savefig(FIG_DIR / outfile, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"  wrote {FIG_DIR / outfile}")


print("Drawing structures...")
build(False, "h2_structures.png")

if scores:
    build(True, "h2_structures_with_scores.png")
else:
    print("  no docking CSV found, skipping the annotated version")

# ---------------------------------------------------------------- summary

print()
print("Methylation summary:")
for entry in COMPOUNDS:
    mol = Chem.MolFromSmiles(entry["smiles"])
    numbering = xanthine_numbering(mol)
    methyls = methyl_carbons(mol, numbering)
    present = sorted(methyls, key=lambda k: int(k[1:]))
    absent = [k for k in ("N1", "N3", "N7") if k not in methyls]
    print(f"  {entry['name']:<14} methyls: {', '.join(present):<14} "
          f"missing: {', '.join(absent) if absent else '-'}")
