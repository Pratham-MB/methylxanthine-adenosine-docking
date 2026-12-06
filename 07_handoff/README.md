# H2 hand-off

Docking scores for four methylxanthines at the adenosine A1 and A2A
receptors. Prepared 2026-11-22.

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

| Rank | Compound | Mean score (kcal/mol) | SD |
| --- | --- | --- | --- |
| 1 | paraxanthine | -5.615 | 0.006 |
| 2 | caffeine | -5.503 | 0.009 |
| 3 | theobromine | -5.442 | 0.011 |
| 4 | theophylline | -5.367 | 0.022 |

### A2A

| Rank | Compound | Mean score (kcal/mol) | SD |
| --- | --- | --- | --- |
| 1 | caffeine | -5.789 | 0.008 |
| 2 | theobromine | -5.681 | 0.012 |
| 3 | paraxanthine | -5.533 | 0.007 |
| 4 | theophylline | -5.421 | 0.023 |

Per-compound receptor preference (negative = prefers A2A):

| Compound | A1 | A2A | Difference | Prefers |
| --- | --- | --- | --- | --- |
| caffeine | -5.503 | -5.789 | -0.286 | A2A |
| theophylline | -5.367 | -5.421 | -0.054 | A2A |
| theobromine | -5.442 | -5.681 | -0.239 | A2A |
| paraxanthine | -5.615 | -5.533 | +0.081 | A1 |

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
