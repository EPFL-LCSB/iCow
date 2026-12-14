#!/usr/bin/env python3
"""Run each candidate context in registry order, stopping on a failed comparison."""
import argparse
import csv
import subprocess
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--models-dir", type=Path, default=Path(__file__).resolve().parents[2] / "models")
    args = parser.parse_args()
    with (args.input_dir / "tissues.tsv").open(newline="") as registry:
        contexts = [row["output_prefix"] for row in csv.DictReader(registry, delimiter="\t")]
    if len(contexts) != len(set(contexts)):
        raise ValueError("The tissue registry contains duplicate prefixes")
    occupied = [tissue for tissue in contexts if (args.output_dir / tissue).exists()]
    if occupied:
        raise FileExistsError("Choose a fresh output directory. Existing contexts: " + ", ".join(occupied))
    runner = Path(__file__).with_name("run_tissue.py")
    for tissue in contexts:
        subprocess.run([sys.executable, str(runner), "--tissue", tissue, "--input-dir", str(args.input_dir),
                        "--output-dir", str(args.output_dir), "--models-dir", str(args.models_dir)], check=True)


if __name__ == "__main__":
    main()
