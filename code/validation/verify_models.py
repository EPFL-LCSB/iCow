"""Verify the released model catalog and the archived CPLEX acceptance results."""
import argparse
import csv
import hashlib
import json
import logging
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read_table(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_file(job):
    row, load_model = job
    path = ROOT / row["path"]
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    if path.stat().st_size != int(row["bytes"]) or digest.hexdigest() != row["sha256"]:
        raise ValueError(f"Size or SHA-256 mismatch for {path}")
    if load_model:
        from cobra import Configuration
        from cobra.io import load_matlab_model, read_sbml_model

        Configuration().solver = "glpk"
        logging.getLogger("cobra").setLevel(logging.ERROR)
        loader = load_matlab_model if row["format"] == "mat" else read_sbml_model
        model = loader(str(path))
        dimensions = [len(model.reactions), len(model.metabolites), len(model.genes)]
        if min(dimensions) < 1:
            raise ValueError(f"Empty model in {path}")
        return dimensions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--load", action="store_true", help="Load every MAT and SBML using COBRApy.")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rows = read_table(ROOT / "models" / "manifest.tsv")
    outcomes = read_table(ROOT / "data" / "validation" / "accepted_tasks.tsv")
    summaries = read_table(ROOT / "data" / "validation" / "accepted_contexts.tsv")
    contexts = {r["model_id"]: r for r in summaries}
    if len(summaries) != 60 or len(contexts) != 60:
        raise ValueError("Expected 60 unique accepted contexts")
    expected = {(kind, name, ext) for kind, names in (("Parent", ["iCowV25"]), ("Atlas", contexts))
                for name in names for ext in ("mat", "xml")}
    if len(rows) != 122 or {(r["collection"], r["model_id"], r["format"]) for r in rows} != expected:
        raise ValueError("Catalog does not contain one MAT/SBML pair for each model")
    files_on_disk = {p.relative_to(ROOT).as_posix() for p in (ROOT / "models").rglob("*")
                     if p.is_file() and p.suffix.lower() in {".mat", ".xml", ".sbml"}}
    if files_on_disk != {r["path"] for r in rows} or len(files_on_disk) != 122:
        raise ValueError("Model directory differs from the catalog")
    task_keys = {(r["model_id"], r["task_id"]) for r in outcomes}
    task_counts = Counter(r["model_id"] for r in outcomes)
    if (len(outcomes) != 958 or len(task_keys) != 958 or set(task_counts) != set(contexts)
            or any(r["task_met"] != "True" for r in outcomes)
            or any(task_counts[k] != int(r["tasks"]) for k, r in contexts.items())):
        raise ValueError("Archived CPLEX task results do not match accepted contexts")
    jobs = [(r, args.load) for r in rows]
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for row, dimensions in zip(rows, executor.map(check_file, jobs)):
            if args.load and row["collection"] == "Atlas":
                summary = contexts[row["model_id"]]
                reference = [int(summary[k]) for k in ("reactions", "metabolites", "genes")]
                if dimensions != reference:
                    raise ValueError(f"{row['path']} loaded with {dimensions}, expected {reference}")
    print(json.dumps({"accepted_contexts": len(contexts), "recorded_task_outcomes": len(outcomes),
                      "sha256_verified": len(rows), "models_loaded": len(rows) if args.load else 0}))


if __name__ == "__main__":
    main()
