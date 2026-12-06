"""
Package the H2 outputs for the rest of the team.

Picks the representative (median-scoring) pose for each of the eight
receptor-ligand combinations, converts them to SDF, and writes a short
README so nobody has to ask which seed was used.

Run from inside the H2_Docking folder:

    python package_handoff.py

Output goes to 07_handoff/.
"""

import csv
import shutil
import statistics
import subprocess
from datetime import date
from pathlib import Path

ROOT = Path.cwd()

CSV_FILE = ROOT / "05_results" / "h2_docking_scores.csv"
RUN_DIR = ROOT / "04_docking_runs"
RESULT_DIR = ROOT / "05_results"
FIG_DIR = ROOT / "06_visuals" / "images"

OUT = ROOT / "07_handoff"
POSE_DIR = OUT / "representative_poses"

RECEPTORS = ["A1", "A2A"]
COMPOUNDS = ["caffeine", "theophylline", "theobromine", "paraxanthine"]

# ---------------------------------------------------------------- load

if not CSV_FILE.exists():
    raise SystemExit(f"Missing {CSV_FILE}")

with CSV_FILE.open() as fh:
    runs = list(csv.DictReader(fh))

POSE_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- select

selected = []

for receptor in RECEPTORS:
    for compound in COMPOUNDS:
        group = [r for r in runs
                 if r["receptor"] == receptor and r["compound"] == compound]
        if not group:
            print(f"  no runs for {compound} / {receptor}, skipping")
            continue

        group.sort(key=lambda r: float(r["best_score"]))
        middle = group[len(group) // 2]

        scores = [float(r["best_score"]) for r in group]
        seed = middle["seed"]

        src = (RUN_DIR / receptor / compound
               / f"{compound}_{receptor}_seed{seed}.pdbqt")

        if not src.exists():
            print(f"  missing pose file: {src}")
            continue

        stem = f"{receptor}_{compound}"
        dst = POSE_DIR / f"{stem}.pdbqt"
        shutil.copy2(src, dst)

        # a second copy as SDF, which most tools read more easily
        sdf = POSE_DIR / f"{stem}.sdf"
        try:
            subprocess.run(
                ["obabel", str(dst), "-O", str(sdf)],
                capture_output=True, check=True,
            )
        except (subprocess.CalledProcessError, FileNotFoundError) as exc:
            print(f"  could not convert {stem} to SDF ({exc})")
            sdf = None

        selected.append({
            "receptor": receptor,
            "compound": compound,
            "representative_seed": seed,
            "representative_score": float(middle["best_score"]),
            "mean_score": round(statistics.mean(scores), 4),
            "sd": round(statistics.stdev(scores), 4),
            "n_seeds": len(scores),
            "pose_file": dst.name,
            "sdf_file": sdf.name if sdf else "",
        })

        print(f"  {receptor:<4} {compound:<13} seed {seed:>2}  "
              f"{float(middle['best_score']):>7.3f} kcal/mol")

# ---------------------------------------------------------------- manifest

manifest = OUT / "representative_poses.csv"
with manifest.open("w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(selected[0].keys()))
    writer.writeheader()
    writer.writerows(selected)

# ---------------------------------------------------------------- copy results

for name in ["h2_docking_scores.csv", "h2_summary_statistics.csv",
             "h2_statistics_report.txt", "validation_diagnostics.txt"]:
    src = RESULT_DIR / name
    if src.exists():
        shutil.copy2(src, OUT / name)
    else:
        print(f"  note: {name} not found, not included")

for name in ["h2_scores_barchart.png", "h2_scores_boxplot.png",
             "h2_structures.png", "h2_structures_with_scores.png"]:
    src = FIG_DIR / name
    if src.exists():
        shutil.copy2(src, OUT / name)

# ---------------------------------------------------------------- readme

def rank_table(receptor):
    rows = [s for s in selected if s["receptor"] == receptor]
    rows.sort(key=lambda s: s["mean_score"])
    lines = ["| Rank | Compound | Mean score (kcal/mol) | SD |",
             "| --- | --- | --- | --- |"]
    for i, row in enumerate(rows, 1):
        lines.append(f"| {i} | {row['compound']} | {row['mean_score']:.3f} "
                     f"| {row['sd']:.3f} |")
    return "\n".join(lines)


readme = f"""# H2 hand-off

Docking scores for four methylxanthines at the adenosine A1 and A2A
receptors. Prepared {date.today().isoformat()}.

## IMPORTANT: which receptor structures these used

These results come from docking into **AlphaFold-predicted models** of the
human A1 and A2A receptors, not into the experimental structures. The search
box was placed using 5MZP and 5N2S superposed onto those models.

If another hypothesis in this project docked into the experimental structures
instead, the two sets of scores are NOT directly comparable. Agree on one
source before combining results.

## Protocol in one paragraph

AutoDock Vina 1.2.7, rigid receptor, exhaustiveness 16, num_modes 9,
20 x 20 x 20 Angstrom box centred on the crystallographic ligand position.
Ten seeds per receptor-ligand pair, 80 runs total. Ligands prepared with
Meeko from PubChem 3D conformers, neutral species only.

## For H1 (structure validation)

Superposition of the experimental structures onto the AlphaFold models:

- A2A: 0.396 Angstrom over 1934 atoms (5MZP)
- A1: 0.621 Angstrom over 1648 atoms (5N2S)

Both well under the 2 Angstrom threshold.

## For H3 (ranking differences between receptors)

Rankings differ between receptors. Most negative score = best predicted
binding.

### A1

{rank_table("A1")}

### A2A

{rank_table("A2A")}

Per-compound receptor preference (negative = prefers A2A):

| Compound | A1 | A2A | Difference | Prefers |
| --- | --- | --- | --- | --- |
"""

for compound in COMPOUNDS:
    a1 = next((s["mean_score"] for s in selected
               if s["compound"] == compound and s["receptor"] == "A1"), None)
    a2a = next((s["mean_score"] for s in selected
                if s["compound"] == compound and s["receptor"] == "A2A"), None)
    if a1 is None or a2a is None:
        continue
    diff = a2a - a1
    readme += (f"| {compound} | {a1:.3f} | {a2a:.3f} | {diff:+.3f} "
               f"| {'A2A' if diff < 0 else 'A1'} |\n")

readme += """
**Caveat that must travel with these rankings.** The full spread is
0.248 kcal/mol at A1 and 0.367 at A2A, both below the 0.5 kcal/mol threshold
set in advance and roughly six times narrower than the measured affinity
range. The predicted ranking is also anti-correlated with published
affinities (Spearman rho = -0.4 at both receptors): theophylline is the
strongest binder experimentally and ranks last here. Treat the ordering as
provisional.

## For H4 and H5 (interactions and methyl-group effects)

`representative_poses/` holds the median-scoring pose for each of the eight
combinations, in PDBQT and SDF. `representative_poses.csv` records which seed
each came from, along with the mean and standard deviation across all ten.

Key pocket residues, UniProt numbering:

- A1: Asn254, Phe171
- A2A: Asn253, Phe168

Two findings relevant to H5:

1. Scores track methylation count more than interaction chemistry. Caffeine
   (three methyls) scores best at A2A; theophylline (two) scores worst at
   both. Vina's scoring function rewards buried hydrophobic surface, so
   removing a methyl may worsen the score for reasons of size alone. Any
   methyl-removal effect should be checked against that.
2. Caffeine binds A2A in two approximately flipped orientations in the
   crystal structure 5MZP (Cheng et al. 2017). Pose comparisons across these
   compounds should use shape-based measures, not atom-paired RMSD, which
   gives 3.38 Angstrom between the two crystal orientations despite a
   0.65 Angstrom spatial overlap.

## Files

- `h2_docking_scores.csv` - all 80 runs
- `h2_summary_statistics.csv` - group statistics
- `h2_statistics_report.txt` - full statistical output
- `validation_diagnostics.txt` - pose comparison data
- `representative_poses/` - the eight poses, PDBQT and SDF
- `representative_poses.csv` - which seed each pose came from
- PNG figures: score bar chart, box plot, and the structure figures
"""

(OUT / "README.md").write_text(readme, encoding="utf-8")

print()
print(f"Hand-off package written to {OUT}")
print(f"  {len(selected)} representative poses")
print(f"  README.md explains the protocol and the caveats")
