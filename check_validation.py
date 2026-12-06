"""
Validation diagnostics for the A2A caffeine redocking.

Compares the docked pose against both crystallographic orientations
of caffeine in 5MZP, using measures that do not depend on atom naming.

Run from inside the H2_Docking folder:

    pymol -cq check_validation.py
"""

import math
from pathlib import Path

import numpy as np
from pymol import cmd

ROOT = Path.cwd()
OUT = ROOT / "05_results" / "validation_diagnostics.txt"

lines = []


def say(text=""):
    print(text)
    lines.append(text)


# ---------------------------------------------------------------- load

cmd.reinitialize()

cmd.load(str(ROOT / "01_receptors" / "A2A_AF.pdb"), "A2A_AF")
cmd.fetch("5MZP", async_=0)

rms = cmd.align("5MZP", "A2A_AF")[0]
say(f"Receptor alignment RMSD (5MZP onto AlphaFold A2A): {rms:.3f} A")
say()

cmd.create("crystal_A", "5MZP and resn CFF and alt A")
cmd.create("crystal_B", "5MZP and resn CFF and alt B")
cmd.load(str(ROOT / "03_validation" / "caffeine_A2A_redock.pdbqt"), "redock")

cmd.remove("redock and hydro")

for obj in ["redock", "crystal_A", "crystal_B"]:
    n = cmd.count_atoms(obj)
    say(f"{obj:<12} {n} heavy atoms")
    if n != 14:
        say(f"  WARNING: expected 14 for caffeine.")
say()


# ---------------------------------------------------------------- helpers

def coords(obj):
    return np.array(cmd.get_coords(obj), dtype=float)


def centroid(a):
    return a.mean(axis=0)


def plane_normal(a):
    """Best-fit plane normal via SVD on the centred coordinates."""
    centred = a - a.mean(axis=0)
    _, _, vt = np.linalg.svd(centred)
    return vt[2]


def plane_angle(a, b):
    """Angle between two best-fit planes, folded into 0-90 degrees."""
    na, nb = plane_normal(a), plane_normal(b)
    cosine = abs(float(np.dot(na, nb)))
    cosine = max(-1.0, min(1.0, cosine))
    return math.degrees(math.acos(cosine))


def nearest_distances(a, b):
    """For each atom in a, the distance to the closest atom in b."""
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    return d.min(axis=1)


def shape_overlap(a, b):
    """
    Symmetric nearest-atom agreement. Independent of atom naming
    and of which atom corresponds to which, so it measures whether
    the two molecules occupy the same space, not whether they are
    oriented the same way.
    """
    fwd = nearest_distances(a, b)
    rev = nearest_distances(b, a)
    both = np.concatenate([fwd, rev])
    return float(np.sqrt((both ** 2).mean())), float(both.max())


# ---------------------------------------------------------------- compare

docked = coords("redock")

say("=" * 62)
say("COMPARISON AGAINST EACH CRYSTAL ORIENTATION")
say("=" * 62)

for name in ["crystal_A", "crystal_B"]:
    ref = coords(name)

    say(f"\n{name}")

    # named-atom RMSD, as PyMOL computes it
    try:
        paired = cmd.rms_cur("redock", name, matchmaker=4)
        say(f"  rms_cur (matchmaker=4)       {paired:.3f} A")
    except Exception as exc:
        say(f"  rms_cur failed: {exc}")

    # position of the molecule as a whole
    sep = float(np.linalg.norm(centroid(docked) - centroid(ref)))
    say(f"  Centroid separation          {sep:.3f} A")

    # orientation of the ring system
    ang = plane_angle(docked, ref)
    say(f"  Ring-plane angle             {ang:.1f} deg")

    # do they occupy the same space?
    shape_rmsd, worst = shape_overlap(docked, ref)
    say(f"  Shape overlap (nearest-atom) {shape_rmsd:.3f} A")
    say(f"  Worst unmatched atom         {worst:.3f} A")

# ---------------------------------------------------------------- the two crystal poses

say()
say("=" * 62)
say("THE TWO CRYSTAL ORIENTATIONS COMPARED WITH EACH OTHER")
say("=" * 62)

a, b = coords("crystal_A"), coords("crystal_B")
sep = float(np.linalg.norm(centroid(a) - centroid(b)))
shape_rmsd, worst = shape_overlap(a, b)

say(f"\n  Centroid separation          {sep:.3f} A")
say(f"  Ring-plane angle             {plane_angle(a, b):.1f} deg")
say(f"  Shape overlap (nearest-atom) {shape_rmsd:.3f} A")

try:
    say(f"  rms_cur (matchmaker=4)       "
        f"{cmd.rms_cur('crystal_A', 'crystal_B', matchmaker=4):.3f} A")
except Exception as exc:
    say(f"  rms_cur failed: {exc}")

say()
say("  This is the reference scale. Two orientations that the")
say("  crystallographers consider the SAME binding mode give the")
say("  numbers above. Judge your docked pose against these, not")
say("  against the generic 2 A rule.")

# ---------------------------------------------------------------- pocket contacts

say()
say("=" * 62)
say("POCKET CONTACTS (does the pose make the right interactions?)")
say("=" * 62)

for obj in ["redock", "crystal_A", "crystal_B"]:
    say(f"\n{obj}")
    for resi, label in [(253, "ASN253"), (168, "PHE168")]:
        sel = f"A2A_AF and resi {resi} and not hydro"
        if not cmd.count_atoms(sel):
            say(f"  {label}: residue not found in the model")
            continue
        d = cmd.get_distance if False else None
        pairs = cmd.find_pairs(f"{obj}", sel, cutoff=5.0)
        close = cmd.select("_tmp", f"({sel}) within 4.5 of {obj}")
        say(f"  atoms of {label} within 4.5 A: {close}")
cmd.delete("_tmp")

# ---------------------------------------------------------------- save

OUT.parent.mkdir(exist_ok=True)
OUT.write_text("\n".join(lines), encoding="utf-8")

print()
print(f"Saved to {OUT}")

cmd.quit()
