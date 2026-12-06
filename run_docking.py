"""
H2 docking runs.

Docks four methylxanthines into the A1 and A2A receptors,
10 seeds each, and writes every score to a CSV.

Run from inside the H2_Docking folder:
    python run_docking.py
"""

import csv
import re
import subprocess
import time
from pathlib import Path

# ---------------------------------------------------------------- settings

VINA = "vina.exe"
COMPOUNDS = ["caffeine", "theophylline", "theobromine", "paraxanthine"]
RECEPTORS = ["A1", "A2A"]
SEEDS = list(range(1, 11))          # seeds 1 to 10
CPU = 4                             # lower this if your laptop struggles

LIGAND_DIR = Path("02_ligands")
CONFIG_DIR = Path("03_validation")
RUN_DIR = Path("04_docking_runs")
RESULT_DIR = Path("05_results")
OUT_CSV = RESULT_DIR / "h2_docking_scores.csv"

# ---------------------------------------------------------------- helpers


def best_score(pdbqt_path):
    """Pull the top pose's affinity out of a Vina output file."""
    with open(pdbqt_path) as fh:
        for line in fh:
            if line.startswith("REMARK VINA RESULT"):
                return float(line.split()[3])
    return None


def all_scores(pdbqt_path):
    """Pull every pose's affinity, so we can also see the spread."""
    scores = []
    with open(pdbqt_path) as fh:
        for line in fh:
            if line.startswith("REMARK VINA RESULT"):
                scores.append(float(line.split()[3]))
    return scores


# ---------------------------------------------------------------- main

def main():
    RESULT_DIR.mkdir(exist_ok=True)
    rows = []
    total = len(COMPOUNDS) * len(RECEPTORS) * len(SEEDS)
    done = 0
    started = time.time()

    for receptor in RECEPTORS:
        config = CONFIG_DIR / f"config_{receptor}.txt"
        if not config.exists():
            raise SystemExit(f"Missing config file: {config}")

        for compound in COMPOUNDS:
            ligand = LIGAND_DIR / f"{compound}.pdbqt"
            if not ligand.exists():
                raise SystemExit(f"Missing ligand file: {ligand}")

            out_dir = RUN_DIR / receptor / compound
            out_dir.mkdir(parents=True, exist_ok=True)

            for seed in SEEDS:
                out_file = out_dir / f"{compound}_{receptor}_seed{seed}.pdbqt"
                log_file = out_dir / f"{compound}_{receptor}_seed{seed}.log"

                cmd = [
                    VINA,
                    "--config", str(config),
                    "--ligand", str(ligand),
                    "--out", str(out_file),
                    "--seed", str(seed),
                    "--cpu", str(CPU),
                ]

                result = subprocess.run(cmd, capture_output=True, text=True)
                log_file.write_text(result.stdout + result.stderr)

                if result.returncode != 0:
                    print(f"  FAILED: {compound} / {receptor} / seed {seed}")
                    print(result.stderr[:400])
                    continue

                poses = all_scores(out_file)
                if not poses:
                    print(f"  No score found: {compound} / {receptor} / seed {seed}")
                    continue

                rows.append({
                    "compound": compound,
                    "receptor": receptor,
                    "seed": seed,
                    "best_score": poses[0],
                    "n_poses": len(poses),
                    "worst_score": poses[-1],
                    "pose_spread": round(poses[-1] - poses[0], 3),
                })

                done += 1
                elapsed = time.time() - started
                print(f"[{done:>3}/{total}] {receptor:<4} {compound:<13} "
                      f"seed {seed:>2}  ->  {poses[0]:>7.3f} kcal/mol"
                      f"   ({elapsed/60:.1f} min elapsed)")

    # ------------------------------------------------------------ write csv
    with open(OUT_CSV, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nFinished {len(rows)} runs in {(time.time()-started)/60:.1f} minutes.")
    print(f"Scores saved to: {OUT_CSV}")

    # ------------------------------------------------------------ quick peek
    print("\nMean best score per compound and receptor:")
    for receptor in RECEPTORS:
        print(f"\n  {receptor}")
        for compound in COMPOUNDS:
            vals = [r["best_score"] for r in rows
                    if r["compound"] == compound and r["receptor"] == receptor]
            if vals:
                mean = sum(vals) / len(vals)
                spread = max(vals) - min(vals)
                print(f"    {compound:<13} mean {mean:>7.3f}   "
                      f"range {spread:.3f}   n={len(vals)}")


if __name__ == "__main__":
    main()
