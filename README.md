# Methylxanthines at adenosine A1 and A2A receptors

Molecular docking of caffeine and its three closest relatives against AlphaFold models of the
human adenosine A1 and A2A receptors — with an interactive dashboard for exploring all 80 runs.

**Headline result:** the four compounds produce statistically distinct docking scores with zero
overlap between any two — and every difference is smaller than the scoring function's own error.
Different on paper, equivalent in practice.

**Live dashboard:** https://methylxanthine-adenosine-docking.streamlit.app

![The four methylxanthines](06_figures/fig_structures_light.png)

---

## Background

Adenosine builds up in the brain while you are awake. When it binds to the A1 and A2A receptors,
you feel tired. Caffeine is shaped closely enough to occupy the same binding site without
activating it, so the tiredness signal never arrives — it blocks rather than stimulates.

Caffeine has three close relatives, and all three are also what your liver turns caffeine into.
The enzyme CYP1A2 removes one methyl group, and which one it removes decides the product:

| Compound | Structure | Where you meet it |
|---|---|---|
| Caffeine | 1,3,7-trimethylxanthine | coffee, tea, energy drinks |
| Paraxanthine | 1,7-dimethylxanthine | made in your liver (~84% of caffeine metabolism) |
| Theobromine | 3,7-dimethylxanthine | cocoa |
| Theophylline | 1,3-dimethylxanthine | traces in tea; an asthma medicine |

So the only chemical difference across the four is the position of one or two methyl groups.
Whether docking can resolve a difference that small is the question this work asks.

## The group project

This was a five-part study at SRH University Campus Munich. Each member took one hypothesis:

| | Question |
|---|---|
| H1 | Are AlphaFold's predicted receptor structures close enough to experimental ones to build on? |
| **H2** | **Do the four compounds differ in predicted binding score at each receptor?** |
| H3 | Does the top-ranked compound change between A1 and A2A? |
| H4 | Do all four make the same contacts in the pocket, or distinct interaction profiles? |
| H5 | Does methyl-group position explain the differences in pose and score? |

**This repository contains Hypothesis 2.**

## Results

### The compounds differ — statistically, beyond doubt

Tested within each receptor separately:

| | A1 | A2A |
|---|---|---|
| Kruskal–Wallis | H = 36.60, p = 5.6 × 10⁻⁸ | H = 36.61, p = 5.6 × 10⁻⁸ |
| η² | 0.980 | 0.991 |
| Pairwise significant (Bonferroni) | 6 of 6 | 6 of 6 |
| Signal-to-noise | 20.5× | 29.4× |

Every pairwise Mann–Whitney U came out at 0 or 100 — complete separation, with not a single
overlapping run between any two compounds.

### But the differences are chemically negligible

| | kcal/mol |
|---|---|
| Spread within A1 | 0.248 |
| Spread within A2A | 0.367 |
| Spread across all eight groups | 0.421 |
| **Threshold, fixed before any run** | **0.500** |

The threshold comes from AutoDock Vina's own accuracy against measured affinities. Nothing
cleared it. In binding terms, the entire spread corresponds to roughly a two-fold difference —
against a method whose error bar is about 2.3-fold.

### And no compound prefers a receptor

| Compound | A2A − A1 | Leans |
|---|---|---|
| Caffeine | −0.286 | A2A |
| Theobromine | −0.239 | A2A |
| Paraxanthine | +0.082 | A1 |
| Theophylline | −0.054 | neither |

The largest lean is about half the threshold.

## The validation control

![Why paired RMSD fails here](06_figures/fig_rmsd_light.png)

Redocking caffeine into the A2A crystal structure (5MZP) returned **3.6 Å** against the
experimental pose. The accepted pass mark is 2 Å, so by convention this was a failed redock —
which would have invalidated every result above.

Rather than accept that, the metric was tested against a known-correct answer. The crystal
structure models caffeine in two flipped orientations that crystallographers treat as a single
binding mode. Measured against each other with the same metric: **3.382 Å**.

The metric fails its own control. The near-symmetric xanthine ring causes paired RMSD to match
atoms to the wrong partners across the flip.

Measured by symmetric nearest-atom shape overlap instead — which asks whether the same space is
occupied, ignoring atom identity — the same pair gives **0.652 Å**, and the redocked pose
contacts the same two pocket residues (Asn253, Phe168) as the experimental pose.

The poses were sound. The measurement was not.

## The dashboard

A Streamlit app for exploring the data directly. Seven tabs:

- **Every run** — all 80 docking runs, filterable by compound and receptor
- **Group statistics** — means with ±1 SD, beside the numeric table
- **Receptor preference** — A2A minus A1 per compound, against the threshold band
- **Statistical tests** — recomputed live within each receptor from whatever is filtered
- **Validation** — the redocking diagnostics and the RMSD explainer
- **3D poses** — rotatable docked structures via py3Dmol, with the pocket residues labelled
- **Biology & figures** — what the score means physiologically, plus every figure in the project

A threshold slider recomputes the whole page, as a sensitivity check.

Hosted on Streamlit Community Cloud: **https://methylxanthine-adenosine-docking.streamlit.app**  
The app sleeps after a week without visitors; the first load after that takes about thirty seconds to wake.

### Running it locally

```bash
conda create -n streamlit python=3.11 -y
conda activate streamlit
pip install -r requirements.txt
streamlit run app.py
```

Opens at `http://localhost:8501`.

## Method

| | |
|---|---|
| Docking | AutoDock Vina 1.2.7, rigid receptor, exhaustiveness 16, 9 poses kept per run |
| Search box | 20 Å cube centred on the crystallographic ligand position |
| Receptors | AlphaFold models of human A1 (UniProt P30542) and A2A (P29274), protonated at pH 7.4 |
| Ligands | PubChem 3D conformers, prepared as neutral species with Meeko |
| Repeats | 10 fixed seeds (1–10) per receptor–ligand pair; 80 runs total |
| Statistics | Shapiro–Wilk, Levene, Kruskal–Wallis (primary), one-way ANOVA, Mann–Whitney U with Bonferroni, η² |

Seeds are written into each config file rather than taken from the system clock, so the entire
study reruns identically.

Levene's test failed at both receptors (p = 0.0036 and 0.00026) — theophylline's runs scatter
about three times as widely as paraxanthine's — so the non-parametric tests lead. The ANOVA is
reported alongside and agrees, so the conclusion does not depend on that choice.

## How the data was produced

Nine steps turn two receptor structures and four molecules into the 80 rows of
`05_results/h2_docking_scores.csv`.

1. **Receptor structures.** AlphaFold models for UniProt P30542 (A1) and P29274 (A2A),
   downloaded as `.pdb`.
2. **Receptor preparation.** Converted to PDBQT, which adds a partial charge and an atom type
   to every atom. Protonated at pH 7.4.
3. **Ligand structures.** PubChem 3D conformers for the four compounds, as neutral species.
4. **Ligand preparation.** Meeko converts each to PDBQT and marks which bonds may rotate during
   the search.
5. **Search box.** The crystal structures (5MZP for A2A, 5N2S for A1) each contain a ligand in
   the pocket. The centre of that ligand becomes the centre of a 20 Å cube, written into
   `03_validation/config_A1.txt` and `config_A2A.txt` along with `exhaustiveness = 16`.
6. **Docking.** `run_docking.py` loops over 4 compounds × 2 receptors × 10 seeds, calling
   `vina.exe --seed N` each time and writing to
   `04_docking_runs/<receptor>/<compound>/<compound>_<receptor>_seed<N>.pdbqt`.
   Total runtime about four and a half minutes.
7. **Score extraction.** Each output file holds nine poses, each headed by a line such as
   `REMARK VINA RESULT:    -5.789      0.000      0.000`. The script parses the **first** of
   these — the best pose of that run — plus the last, to record the spread across poses.
8. **The scores file.** One row per run:

   | Column | Meaning |
   |---|---|
   | `compound` | caffeine, theophylline, theobromine or paraxanthine |
   | `receptor` | A1 or A2A |
   | `seed` | the random seed, 1 to 10 |
   | `best_score` | best pose of that run, kcal/mol — **the value every analysis uses** |
   | `n_poses` | poses returned, always 9 |
   | `worst_score` | ninth-ranked pose of that run |
   | `pose_spread` | `worst_score − best_score`, within-run pose variation |

9. **Analysis.** `analyse_h2.py` reads that CSV and writes `h2_statistics_report.txt` and
   `h2_summary_statistics.csv`.

Everything downstream — the statistics, the figures, the dashboard and the slides — reads the
same CSV. No number is entered by hand anywhere.

## Reproducing the results

Two conda environments are needed, because PyMOL, RDKit and FFmpeg each bundle their own copies
of cairo, freetype and libpng and overwrite one another on Windows.

```bash
# docking, structures and video
conda create -n docking python=3.11 -y
conda activate docking
conda install -c conda-forge openbabel pymol-open-source gemmi -y
pip install meeko

# 2D figures
conda create -n figures python=3.11 -y
conda activate figures
pip install rdkit matplotlib pandas scipy

# the dashboard
conda create -n streamlit python=3.11 -y
conda activate streamlit
pip install -r requirements.txt
```

`vina.exe`, `vina_split.exe` and `ffmpeg.exe` are standalone binaries, not installed by conda.
They are excluded from this repository — download them from the AutoDock Vina and FFmpeg
releases and place them in the project root.

Then, in order:

```bash
conda activate docking  && python run_docking.py       # 80 runs, ~5 min
conda activate docking  && python check_validation.py  # redocking diagnostics
conda activate figures  && python analyse_h2.py        # statistics and charts
conda activate figures  && python make_structure_figure.py
conda activate docking  && python package_handoff.py   # builds 07_handoff
conda activate streamlit && streamlit run app.py
```

## How the animation was made

The video is a rendering of real docked structures, scripted end to end — not an animation
package, and not a molecular dynamics simulation. Every pose shown is a static docking result;
the camera moves and the ligand's approach is drawn in for clarity.

**`render_h2_video.py`** — the molecular section. For each of the eight median-seed poses it:

1. Loads the receptor and the docked ligand in PyMOL
2. Draws the protein as a ribbon, the ligand as sticks and spheres, and highlights the two
   pocket residues (Asn254/Phe171 in A1, Asn253/Phe168 in A2A)
3. Computes a wide camera view and a close one
4. Translates the ligand 30 Å away and hides it
5. Fades in the receptor alone, then returns the ligand in small increments
6. Pushes the camera in, orbits slightly, holds the still, fades out

Each frame is ray-traced by PyMOL and piped **straight into FFmpeg** rather than written to disk,
and encoded as H.264 at 1920×1080, 30 fps. Render modes are selected on the command line:

```bash
pymol -cq render_h2_video.py -- preview   # 960×540, 15 fps
pymol -cq render_h2_video.py -- HD30      # 1920×1080, 30 fps, ~2 hours
```

**`make_journey.py`** — the intro and outro, drawn with matplotlib rather than PyMOL, since the
coffee, gut, liver, blood–brain barrier, neuron and synapse are schematics rather than
structures.

**`assemble_video.py`** — concatenates intro, molecular section and outro into the final file,
stream-copying where possible and re-encoding only if the streams do not match.

The full HD render takes roughly two hours for about 7,000 ray-traced frames. The output file is
excluded from this repository by `.gitignore`.

## Data sources

- Receptor models: AlphaFold Protein Structure Database, UniProt P30542 and P29274
- Ligand structures: PubChem
- Crystal structures: RCSB PDB entries **5MZP** (A2A with caffeine) and **5N2S** (A1 with PSB36),
  used for the search box and the redocking validation only

## Repository layout

```
01_receptors/      AlphaFold structures, prepared as PDBQT
02_ligands/        the four compounds, from PubChem, prepared with Meeko
03_validation/     crystal structures, redocking, Vina config files
04_docking_runs/   all 80 output poses, by receptor and compound
05_results/        scores CSV, summary statistics, statistics report
06_figures/        figures used in the dashboard and report
06_visuals/        PyMOL renders and session files
07_handoff/        median-seed representative poses, shared with the team
app.py             the Streamlit dashboard
requirements.txt   dashboard dependencies

run_docking.py             runs all 80 docking jobs, writes the scores CSV
analyse_h2.py              statistics, summary tables and charts
check_validation.py        redocking diagnostics and the shape-overlap control
package_handoff.py         builds 07_handoff for the rest of the group
make_structure_figure.py   2D structure figures with RDKit
make_slide_figures.py      the four result charts
make_structures.py         aligned structure panel
make_rmsd_figure.py        the paired-RMSD explainer
make_biology_figure.py     neuron, synapse and receptor schematic
render_h2_video.py         PyMOL to FFmpeg molecular animation
make_journey.py            intro and outro sequences
assemble_video.py          concatenates the three video sections
```

Excluded from the repository by `.gitignore`: `*.exe` (Vina, FFmpeg), `*.mp4` (the rendered
video), `*.pse` (PyMOL sessions) and `*.cif`.

## Limitations

- **Rigid receptor.** Real pockets flex to accommodate a ligand, and that induced fit is part of
  what would differentiate these four. Holding the receptor rigid likely makes them look more
  alike than they are.
- **Predicted structures.** The receptors are AlphaFold models. They superpose on the crystal
  structures at 0.396 Å (A2A) and 0.621 Å (A1), so the folds are right, but the pocket geometry
  may be slightly off. Since all four ligands occupy the same pocket, such an error would shift
  all scores together rather than change the ranking.
- **Scoring function scope.** Vina was built to rank diverse compound libraries, not to resolve a
  congeneric series separated by one methyl group.

**Next step:** redock into the experimental structures (5MZP, 5N2S) with flexible pocket side
chains, and compare against the AlphaFold results.

## Tools

AutoDock Vina 1.2.7 · Meeko · AlphaFold · PyMOL · RDKit · FFmpeg ·
Python (pandas, NumPy, SciPy, matplotlib, Plotly, Streamlit, py3Dmol)

## Author

**Pratham Mandya Basavaraju** — MSc Applied Data Science & AI, SRH University Campus Munich

Hypothesis 2 of a five-part group project. Credit to my teammates for H1, H3, H4 and H5.
