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

# Dimensions reported at the end of the merged reconstruction and alignment stages.
BROWN_SWISS = {
    "iCow.ch-V3": ("brownSwissV3", (8079, 6578, 2484), ("mat",)),
    "iCow.ch-V25-aligned": ("brownSwissStructural", (10974, 7435, 2401), ("mat", "xml")),
}



def read_table(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_thermodynamic_formulation(model, path):
    """Verify the solver formulation and reaction coverage of the Recon3 DGo run."""
    constraints, variables = model["A"].shape
    if (constraints, variables) != (76167, 78842):
        raise ValueError(f"Unexpected matTFA constraint matrix dimensions in {path}")
    for field in ("varNames", "var_lb", "var_ub", "vartypes", "f"):
        if model[field].size != variables:
            raise ValueError(f"matTFA variable vector {field} differs from the matrix width in {path}")
    for field in ("constraintNames", "constraintType", "rhs"):
        if model[field].size != constraints:
            raise ValueError(f"matTFA constraint vector {field} differs from the matrix height in {path}")
    if Counter(model["vartypes"].ravel()) != {"B": 21838, "C": 57004}:
        raise ValueError(f"Unexpected matTFA binary or continuous variable count in {path}")
    if Counter(model["rxnThermo"].ravel()) != {1: 5185, 0: 5734}:
        raise ValueError(f"Unexpected matTFA reaction coverage in {path}")


def native_mat_dimensions(path, variable):
    """Read native model identifiers, sparse matrices and gene rules from the MAT file."""
    from scipy.io import loadmat

    workspace = loadmat(path, simplify_cells=True)
    names = {name for name in workspace if not name.startswith("__")}
    if names != {variable}:
        raise ValueError(f"{path} should contain only {variable}, found {sorted(names)}")
    model = workspace[variable]
    counts = []
    for field in ("rxns", "mets", "genes"):
        ids = model[field].ravel()
        if any(not isinstance(value, str) or not value.strip() for value in ids):
            raise ValueError(f"{path}: expected nonempty MATLAB text identifiers in {field}")
        if len(set(ids)) != len(ids):
            raise ValueError(f"{path}: duplicate {field} identifiers")
        counts.append(len(ids))
    reactions, metabolites, genes = counts
    if (model["S"].shape != (metabolites, reactions)
            or model["rxnGeneMat"].shape != (reactions, genes)
            or model["grRules"].size != reactions):
        raise ValueError(f"Model matrix or gene-rule dimensions disagree with identifier vectors in {path}")
    if variable == "tfaCheckpoint":
        check_thermodynamic_formulation(model, path)
    return counts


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
        if row["collection"] == "BrownSwiss" and row["format"] == "mat":
            variable = BROWN_SWISS[row["model_id"]][0]
            return native_mat_dimensions(path, variable)
        if row["collection"] == "Thermodynamic":
            return native_mat_dimensions(path, "tfaCheckpoint")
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
    parser.add_argument("--load", action="store_true", help="Load all models, using SciPy for Brown Swiss RAVEN and matTFA structures and COBRApy for other files.")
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
    expected.update(("BrownSwiss", name, ext) for name, (_, _, formats) in BROWN_SWISS.items() for ext in formats)
    expected.add(("Thermodynamic", "iCowV25-matTFA", "mat"))
    supplied = {(row["collection"], row["model_id"], row["format"]) for row in rows}
    if len(rows) != len(expected) or supplied != expected:
        raise ValueError("Catalog differs from the required parent, atlas, Brown Swiss and thermodynamic model formats")
    files_on_disk = {p.relative_to(ROOT).as_posix() for p in (ROOT / "models").rglob("*")
                     if p.is_file() and p.suffix.lower() in {".mat", ".xml", ".sbml"}}
    if files_on_disk != {r["path"] for r in rows} or len(files_on_disk) != len(expected):
        raise ValueError("Model directory differs from the catalog")
    if any(Path(r["path"]).suffix.lower() != "." + r["format"] for r in rows):
        raise ValueError("Model filename extension differs from its catalog format")
    task_keys = {(r["model_id"], r["task_id"]) for r in outcomes}
    task_counts = Counter(r["model_id"] for r in outcomes)
    if (len(outcomes) != 958 or len(task_keys) != 958 or set(task_counts) != set(contexts)
            or any(r["task_met"] != "True" for r in outcomes)
            or any(task_counts[k] != int(r["tasks"]) for k, r in contexts.items())):
        raise ValueError("Archived CPLEX task results do not match accepted contexts")
    jobs = [(r, args.load) for r in rows]
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        for row, dimensions in zip(rows, executor.map(check_file, jobs)):
            if args.load:
                if row["collection"] == "Atlas":
                    summary = contexts[row["model_id"]]
                    reference = [int(summary[k]) for k in ("reactions", "metabolites", "genes")]
                elif row["collection"] == "BrownSwiss":
                    reference = list(BROWN_SWISS[row["model_id"]][1])
                else:
                    reference = [10919, 7432, 2655]  # Generic iCowV25 and its matTFA derivative.
                if dimensions != reference:
                    raise ValueError(f"{row['path']} loaded with {dimensions}, expected {reference}")
    print(json.dumps({"accepted_contexts": len(contexts), "recorded_task_outcomes": len(outcomes),
                      "sha256_verified": len(rows), "models_loaded": len(rows) if args.load else 0}))


if __name__ == "__main__":
    main()
