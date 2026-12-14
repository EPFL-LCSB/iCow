#!/usr/bin/env python3
"""Chunk 6 required task-constrained extraction and strict final freeze.

This atlas-mode extractor treats the Chunk 5 required task registry as the
source of truth. A model is finalized only when every applicable positive task
passes and every applicable negative task correctly fails.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
import re
import socket
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from cobra.flux_analysis import fastcc
from cobra.io import load_matlab_model, read_sbml_model, save_matlab_model, write_sbml_model
from cobra.util.array import create_stoichiometric_matrix
from cobra.util.solver import solvers as cobra_solvers
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix, hstack, lil_matrix

DEFAULT_MODEL = "iCowV25.mat"
STRICT_ALLOWED_SUPPORT = {"high_confidence", "non_gpr"}
WEIGHTS = {
    "high_confidence": 0.25,
    "non_gpr": 1.5,
    "uncertain": 2.0,
    "unknown": 4.0,
    "absent": 7.0,
    "parse_failure": 8.0,
    "not_scored": 4.0,
}


def parse_args(argv) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Extract strict functional tissue model with all required tasks enforced.")
    p.add_argument("--project-root", default=".")
    p.add_argument("--model", default=DEFAULT_MODEL)
    p.add_argument("--chunk5-dir", required=True)
    p.add_argument("--reaction-scores", required=True)
    p.add_argument("--output-dir", default=None)
    p.add_argument("--tissue-class", required=True)
    p.add_argument("--tissue-name", required=True)
    p.add_argument("--output-prefix", default=None)
    p.add_argument("--final-model-tag", default="", help="Optional tag inserted into final model filenames.")
    p.add_argument("--flux-threshold", type=float, default=1e-6)
    p.add_argument("--milp-time-limit", type=float, default=240.0)
    p.add_argument("--milp-gap", type=float, default=0.001)
    p.add_argument("--cobra-solver", default="auto")
    p.add_argument("--skip-fastcc", action="store_true")
    p.add_argument("--skip-milp", action="store_true")
    return p.parse_args(argv)


def slugify(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_").lower()
    return slug or "tissue"


def sanitize_model_tag(value: str) -> str:
    tag = re.sub(r"[^A-Za-z0-9]+", "_", str(value)).strip("_")
    return tag


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bool_series(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series.fillna(False)
    return series.astype(str).str.lower().isin(["true", "1", "yes"])


def split_semicolon(value: object) -> list[str]:
    if pd.isna(value) or not str(value).strip():
        return []
    return [part.strip() for part in str(value).split(";") if part.strip()]


def choose_solver(requested: str) -> str:
    available = set(cobra_solvers)
    if requested != "auto":
        if requested not in available:
            raise RuntimeError(f"Requested COBRA solver {requested!r} unavailable. Available: {sorted(available)}")
        return requested
    for candidate in ["cplex", "gurobi", "glpk", "scipy"]:
        if candidate in available:
            return candidate
    raise RuntimeError(f"No supported COBRA solver found. Available: {sorted(available)}")


def load_inputs(root: Path, args: argparse.Namespace, prefix: str):
    chunk5_dir = root / args.chunk5_dir
    media = pd.read_csv(chunk5_dir / f"{prefix}_media_components.tsv", sep="\t")
    tasks = pd.read_csv(chunk5_dir / f"{prefix}_task_definitions.tsv", sep="\t")
    protected = pd.read_csv(chunk5_dir / f"{prefix}_protected_reactions.tsv", sep="\t")
    core = pd.read_csv(chunk5_dir / f"{prefix}_core_reaction_candidates.tsv", sep="\t")
    scores = pd.read_csv(root / args.reaction_scores, sep="\t")
    summary_path = chunk5_dir / f"chunk5_{prefix}_required_task_summary.json"
    chunk5_summary = json.loads(summary_path.read_text())

    for col in ["chunk6_required_core", "chunk6_zero_penalty_support", "chunk6_validation_only"]:
        if col in core.columns:
            core[col] = bool_series(core[col])
        else:
            core[col] = False
    if "expected_outcome" not in tasks.columns:
        tasks["expected_outcome"] = "pass"
    tasks["expected_outcome"] = tasks["expected_outcome"].fillna("pass").astype(str)
    tasks["target_threshold"] = tasks["target_threshold"].astype(float)
    return media, tasks, protected, core, scores, chunk5_summary


def exchange_reactions(model):
    return [rxn for rxn in model.reactions if rxn.id.startswith("EX_")]


def apply_medium(model, media: pd.DataFrame, medium_id: str) -> None:
    for rxn in exchange_reactions(model):
        rxn.lower_bound = 0.0
        rxn.upper_bound = max(0.0, rxn.upper_bound)
    subset = media[media["medium_id"].eq(medium_id)]
    for _, row in subset.iterrows():
        rxn_id = row["exchange_rxn_id"]
        if rxn_id not in model.reactions:
            continue
        rxn = model.reactions.get_by_id(rxn_id)
        rxn.lower_bound = float(row["lower_bound"])
        rxn.upper_bound = float(row["upper_bound"])


def force_task_inputs(model, task_row: pd.Series, epsilon: float) -> tuple[list[str], list[str]]:
    forced = []
    missing = []
    for rxn_id in split_semicolon(task_row.get("required_input_rxns", "")):
        if rxn_id not in model.reactions:
            missing.append(rxn_id)
            continue
        rxn = model.reactions.get_by_id(rxn_id)
        rxn.lower_bound = min(rxn.lower_bound, -20.0)
        rxn.upper_bound = min(rxn.upper_bound, -epsilon)
        forced.append(rxn_id)
    return forced, missing


def validate_task(model, media: pd.DataFrame, task_row: pd.Series, epsilon: float) -> dict[str, object]:
    target = task_row["target_rxn_id"]
    expected = str(task_row.get("expected_outcome", "pass"))
    threshold = float(task_row.get("target_threshold", epsilon))
    common = {
        "task_id": task_row["task_id"],
        "task_name": task_row["task_name"],
        "layer": task_row.get("layer", ""),
        "tissue": task_row.get("tissue", ""),
        "expected_outcome": expected,
        "protection_level": task_row.get("protection_level", ""),
        "medium_id": task_row["medium_id"],
        "objective_rxn_id": target,
        "target_threshold": threshold,
    }
    with model as m:
        apply_medium(m, media, task_row["medium_id"])
        forced, missing_inputs = force_task_inputs(m, task_row, epsilon)
        if missing_inputs:
            task_met = expected == "fail"
            return {
                **common,
                "forced_input_rxns": ";".join(forced),
                "missing_required_input_rxns": ";".join(missing_inputs),
                "status": "missing_required_input_rxn",
                "objective_flux_max": None,
                "passes_threshold": False,
                "task_met": bool(task_met),
                "message": "Required input reaction absent from model.",
            }
        if target not in m.reactions:
            task_met = expected == "fail"
            return {
                **common,
                "forced_input_rxns": ";".join(forced),
                "missing_required_input_rxns": "",
                "status": "missing_target_rxn",
                "objective_flux_max": None,
                "passes_threshold": False,
                "task_met": bool(task_met),
                "message": "Target reaction absent from model.",
            }
        target_rxn = m.reactions.get_by_id(target)
        target_rxn.upper_bound = max(target_rxn.upper_bound, threshold, 50.0)
        if target != "ATPM":
            target_rxn.lower_bound = min(target_rxn.lower_bound, 0.0)
        m.objective = target_rxn
        m.objective_direction = "max"
        try:
            value = m.slim_optimize(error_value=None)
            status = str(m.solver.status)
        except Exception as exc:
            return {
                **common,
                "forced_input_rxns": ";".join(forced),
                "missing_required_input_rxns": "",
                "status": f"error:{type(exc).__name__}",
                "objective_flux_max": None,
                "passes_threshold": False,
                "task_met": bool(expected == "fail"),
                "message": str(exc),
            }
    passes = value is not None and not math.isnan(value) and value >= threshold - 1e-9
    task_met = passes if expected == "pass" else not passes
    return {
        **common,
        "forced_input_rxns": ";".join(forced),
        "missing_required_input_rxns": "",
        "status": status,
        "objective_flux_max": None if value is None else float(value),
        "passes_threshold": bool(passes),
        "task_met": bool(task_met),
        "message": "ok" if task_met else "required task criterion not met",
    }


def model_bounds_and_matrix(model, media: pd.DataFrame, medium_id: str):
    with model as m:
        apply_medium(m, media, medium_id)
        rxn_ids = [rxn.id for rxn in m.reactions]
        met_ids = [met.id for met in m.metabolites]
        S = csr_matrix(create_stoichiometric_matrix(m, array_type="lil"))
        lb = np.array([rxn.lower_bound for rxn in m.reactions], dtype=float)
        ub = np.array([rxn.upper_bound for rxn in m.reactions], dtype=float)
    return rxn_ids, met_ids, S, lb, ub


def task_support_milp(model, media, task_row, core, protected, epsilon, time_limit, mip_gap):
    rxn_ids, _met_ids, S, lb, ub = model_bounds_and_matrix(model, media, task_row["medium_id"])
    rxn_index = {rxn_id: i for i, rxn_id in enumerate(rxn_ids)}
    n = len(rxn_ids)
    target = task_row["target_rxn_id"]
    required_inputs = split_semicolon(task_row.get("required_input_rxns", ""))
    missing_inputs = [rxn_id for rxn_id in required_inputs if rxn_id not in rxn_index]
    if missing_inputs:
        return {
            "task_id": task_row["task_id"], "task_name": task_row["task_name"],
            "medium_id": task_row["medium_id"], "target_rxn_id": target,
            "milp_success": False, "milp_status": "missing_required_input_rxn",
            "milp_objective": None, "selected_optional_reactions": 0,
            "message": "Required input reaction absent: " + ";".join(missing_inputs),
        }, pd.DataFrame()
    if target not in rxn_index:
        return {
            "task_id": task_row["task_id"], "task_name": task_row["task_name"],
            "medium_id": task_row["medium_id"], "target_rxn_id": target,
            "milp_success": False, "milp_status": "missing_target_rxn",
            "milp_objective": None, "selected_optional_reactions": 0,
            "message": "Target reaction absent from model.",
        }, pd.DataFrame()

    for rxn_id in required_inputs:
        idx = rxn_index[rxn_id]
        lb[idx] = min(lb[idx], -20.0)
        ub[idx] = min(ub[idx], -epsilon)
    target_idx = rxn_index[target]
    ub[target_idx] = max(ub[target_idx], float(task_row["target_threshold"]), 50.0)
    if target != "ATPM":
        lb[target_idx] = min(lb[target_idx], 0.0)

    required_core = set(core.loc[bool_series(core["chunk6_required_core"]), "rxn_id"])
    zero_support = set(core.loc[bool_series(core["chunk6_zero_penalty_support"]), "rxn_id"])
    hard_or_soft = set()
    if len(protected):
        hard_or_soft = set(protected.loc[protected["effective_protection_level"].isin(["hard_protect", "soft_protect"]), "rxn_id"])
    always_active = {rxn for rxn in required_core | zero_support | hard_or_soft if rxn in rxn_index}
    optional = [rxn for rxn in rxn_ids if rxn not in always_active]
    m = len(optional)

    score_lookup = core.set_index("rxn_id")["reaction_support_class"].to_dict()
    name_lookup = core.set_index("rxn_id")["rxn_name"].to_dict() if "rxn_name" in core.columns else {}
    weights = np.array([WEIGHTS.get(str(score_lookup.get(rxn_id, "not_scored")), 4.0) for rxn_id in optional], dtype=float)
    c = np.concatenate([np.zeros(n), weights])
    integrality = np.concatenate([np.zeros(n, dtype=int), np.ones(m, dtype=int)])
    var_lb = np.concatenate([lb, np.zeros(m)])
    var_ub = np.concatenate([ub, np.ones(m)])
    constraints = [LinearConstraint(hstack([S, csr_matrix((S.shape[0], m))]), np.zeros(S.shape[0]), np.zeros(S.shape[0]))]

    if m:
        upper_link = lil_matrix((m, n + m), dtype=float)
        lower_link = lil_matrix((m, n + m), dtype=float)
        for row, rxn_id in enumerate(optional):
            j = rxn_index[rxn_id]
            y = n + row
            upper_link[row, j] = 1.0
            upper_link[row, y] = -ub[j]
            lower_link[row, j] = -1.0
            lower_link[row, y] = lb[j]
        constraints.append(LinearConstraint(upper_link.tocsr(), np.full(m, -np.inf), np.zeros(m)))
        constraints.append(LinearConstraint(lower_link.tocsr(), np.full(m, -np.inf), np.zeros(m)))

    def add_flux_lower(rxn_id: str, threshold: float):
        row = lil_matrix((1, n + m), dtype=float)
        row[0, rxn_index[rxn_id]] = 1.0
        constraints.append(LinearConstraint(row.tocsr(), np.array([threshold]), np.array([np.inf])))

    def add_flux_upper(rxn_id: str, threshold: float):
        row = lil_matrix((1, n + m), dtype=float)
        row[0, rxn_index[rxn_id]] = 1.0
        constraints.append(LinearConstraint(row.tocsr(), np.array([-np.inf]), np.array([threshold])))

    add_flux_lower(target, float(task_row["target_threshold"]))
    for rxn_id in required_inputs:
        add_flux_upper(rxn_id, -epsilon)

    result = milp(
        c=c,
        integrality=integrality,
        bounds=Bounds(var_lb, var_ub),
        constraints=constraints,
        options={"time_limit": time_limit, "mip_rel_gap": mip_gap, "disp": False},
    )
    success = bool(result.success)
    selected = []
    if success and m:
        y = result.x[n:]
        flux = result.x[:n]
        selected_by_binary = [rxn_id for rxn_id, val in zip(optional, y) if val > 0.5]
        selected_by_flux = [rxn_id for rxn_id in optional if abs(float(flux[rxn_index[rxn_id]])) > max(epsilon / 10.0, 1e-9)]
        selected = sorted(set(selected_by_binary) | set(selected_by_flux))
    support_rows = [{
        "task_id": task_row["task_id"],
        "task_name": task_row["task_name"],
        "rxn_id": rxn_id,
        "rxn_name": name_lookup.get(rxn_id, ""),
        "support_class": score_lookup.get(rxn_id, "not_scored"),
        "weight": WEIGHTS.get(str(score_lookup.get(rxn_id, "not_scored")), 4.0),
        "reason": "minimum_weight_task_support_milp",
        "task_dependency": f"{task_row['task_id']}->{task_row['target_rxn_id']}",
    } for rxn_id in selected]
    summary = {
        "task_id": task_row["task_id"],
        "task_name": task_row["task_name"],
        "medium_id": task_row["medium_id"],
        "target_rxn_id": target,
        "milp_success": success,
        "milp_status": int(result.status),
        "milp_objective": None if result.fun is None else float(result.fun),
        "selected_optional_reactions": len(selected),
        "message": result.message,
    }
    return summary, pd.DataFrame(support_rows)


def task_positive_dependency_rxns(tasks: pd.DataFrame) -> set[str]:
    positive = tasks[tasks["expected_outcome"].eq("pass")]
    deps: set[str] = set()
    for _, row in positive.iterrows():
        deps.add(row["target_rxn_id"])
        deps.update(split_semicolon(row.get("required_input_rxns", "")))
        deps.update(split_semicolon(row.get("anchor_rxns", "")))
    return {rxn for rxn in deps if rxn}


def select_full_inventory(core, protected, consistent_rxns: set[str], task_support_rxns: set[str], fastcc_medium: str) -> pd.DataFrame:
    prot_level = protected.set_index("rxn_id")["effective_protection_level"].to_dict() if len(protected) else {}
    prot_tasks = protected.set_index("rxn_id")["task_ids"].to_dict() if len(protected) else {}
    rows = []
    for _, row in core.iterrows():
        rxn_id = row["rxn_id"]
        support = str(row["reaction_support_class"])
        protection = prot_level.get(rxn_id, "none")
        reasons = []
        if bool(row.get("chunk6_required_core", False)):
            reasons.append("required_core")
        if rxn_id in task_support_rxns:
            reasons.append("task_support_milp")
        if rxn_id in consistent_rxns and support != "absent":
            reasons.append("flux_consistent_non_absent")
        if protection in {"hard_protect", "soft_protect"}:
            reasons.append(protection)
        selected = bool(reasons)
        removed = ""
        if not selected:
            if rxn_id not in consistent_rxns:
                removed = f"blocked_under_{fastcc_medium}"
            elif support == "absent" and protection not in {"hard_protect", "soft_protect"}:
                removed = "absent_unprotected"
            else:
                removed = "not_selected"
        rows.append({
            "rxn_index": row.get("rxn_index", ""),
            "rxn_id": rxn_id,
            "rxn_name": row.get("rxn_name", ""),
            "reaction_support_class": support,
            "reaction_support_score": row.get("reaction_support_score", ""),
            "reaction_median_cpm_gpr_score": row.get("reaction_median_cpm_gpr_score", ""),
            "parse_status": row.get("parse_status", ""),
            "has_gpr": row.get("has_gpr", ""),
            "effective_protection_level": protection,
            "task_ids": prot_tasks.get(rxn_id, ""),
            "fastcc_medium": fastcc_medium,
            "fastcc_consistent": rxn_id in consistent_rxns,
            "selected_in_full_model": selected,
            "full_selection_reasons": ";".join(sorted(set(reasons))),
            "full_removed_reason": removed,
        })
    return pd.DataFrame(rows)


def build_model_from_keep(model, keep_rxns: set[str], model_id: str, model_name: str, solver: str):
    m = model.copy()
    remove = [rxn for rxn in m.reactions if rxn.id not in keep_rxns]
    m.remove_reactions(remove, remove_orphans=True)
    m.id = model_id
    m.name = model_name
    m.solver = solver
    return m


def validation_frame(model, media: pd.DataFrame, tasks: pd.DataFrame, epsilon: float) -> pd.DataFrame:
    return pd.DataFrame([validate_task(model, media, row, epsilon) for _, row in tasks.iterrows()])


def unmet_positive_tasks(validation: pd.DataFrame) -> list[str]:
    return validation.loc[validation["expected_outcome"].eq("pass") & ~bool_series(validation["task_met"]), "task_id"].tolist()


def unmet_negative_tasks(validation: pd.DataFrame) -> list[str]:
    return validation.loc[validation["expected_outcome"].eq("fail") & ~bool_series(validation["task_met"]), "task_id"].tolist()


def write_model_pair(model, out: Path, stem: str) -> dict[str, str]:
    mat = out / f"{stem}.mat"
    xml = out / f"{stem}.xml"
    save_matlab_model(model, str(mat))
    write_sbml_model(model, str(xml))
    return {"mat": sha256_file(mat), "xml": sha256_file(xml)}


def reload_dimensions(mat_path: Path, xml_path: Path) -> dict[str, object]:
    mat_model = load_matlab_model(str(mat_path))
    xml_model = read_sbml_model(str(xml_path))
    mat_dims = {"reactions": len(mat_model.reactions), "metabolites": len(mat_model.metabolites), "genes": len(mat_model.genes)}
    xml_dims = {"reactions": len(xml_model.reactions), "metabolites": len(xml_model.metabolites), "genes": len(xml_model.genes)}
    return {"mat": mat_dims, "sbml": xml_dims, "dimensions_match": mat_dims == xml_dims}


def summarize_model(model, inventory: pd.DataFrame, validation: pd.DataFrame, selected_col: str) -> dict[str, object]:
    selected = inventory[bool_series(inventory[selected_col])] if selected_col in inventory.columns else pd.DataFrame()
    removed = inventory[~bool_series(inventory[selected_col])] if selected_col in inventory.columns else pd.DataFrame()
    return {
        "reactions": int(len(model.reactions)),
        "metabolites": int(len(model.metabolites)),
        "genes": int(len(model.genes)),
        "selected_reactions": int(len(selected)),
        "removed_reactions": int(len(removed)),
        "selected_by_support_class": selected["reaction_support_class"].value_counts(dropna=False).to_dict() if len(selected) else {},
        "removed_by_support_class": removed["reaction_support_class"].value_counts(dropna=False).to_dict() if len(removed) else {},
        "positive_tasks_met": int(validation[validation["expected_outcome"].eq("pass")]["task_met"].sum()) if len(validation) else 0,
        "positive_tasks_total": int(validation["expected_outcome"].eq("pass").sum()) if len(validation) else 0,
        "negative_tasks_met": int(validation[validation["expected_outcome"].eq("fail")]["task_met"].sum()) if len(validation) else 0,
        "negative_tasks_total": int(validation["expected_outcome"].eq("fail").sum()) if len(validation) else 0,
        "all_tasks_met": bool(bool_series(validation["task_met"]).all()) if len(validation) else False,
    }


def manifest(out: Path) -> pd.DataFrame:
    rows = []
    for path in sorted(out.iterdir()):
        if not path.is_file() or path.name == "MANIFEST.sha256.tsv":
            continue
        rows.append({"file": path.name, "sha256": sha256_file(path), "bytes": path.stat().st_size})
    return pd.DataFrame(rows)


def main(argv):
    args = parse_args(argv)
    root = Path(args.project_root).resolve()
    prefix = args.output_prefix or slugify(args.tissue_name)
    model_path = root / args.model
    chunk5_dir = root / args.chunk5_dir
    reaction_scores_path = root / args.reaction_scores
    if args.output_dir:
        out = Path(args.output_dir)
        if not out.is_absolute():
            out = root / out
    else:
        out = root / "results" / f"chunk6_required_extraction_{datetime.now().strftime('%Y%m%d_%H%M')}_{prefix}"
    out.mkdir(parents=True, exist_ok=True)

    print("[chunk6-required] loading inputs", flush=True)
    media, tasks, protected, core, scores, chunk5_summary = load_inputs(root, args, prefix)
    fastcc_medium = chunk5_summary.get("fastcc_medium", "global_viability_medium")
    positive_tasks = tasks[tasks["expected_outcome"].eq("pass")].copy()
    final_model_tag = sanitize_model_tag(args.final_model_tag)
    final_stem = f"iCow_{prefix}_{final_model_tag}_strict_functional_final" if final_model_tag else f"iCow_{prefix}_strict_functional_final"

    print("[chunk6-required] loading model", flush=True)
    model = load_matlab_model(str(model_path))
    solver = choose_solver(args.cobra_solver)
    print(f"[chunk6-required] using COBRA solver: {solver}", flush=True)
    model.solver = solver

    if args.skip_fastcc:
        print("[chunk6-required] skipping FASTCC", flush=True)
        consistent_rxns = {rxn.id for rxn in model.reactions}
    else:
        print(f"[chunk6-required] running FASTCC on {fastcc_medium}", flush=True)
        with model as fast_model:
            apply_medium(fast_model, media, fastcc_medium)
            fast_model.solver = solver
            consistent_model = fastcc(fast_model, flux_threshold=args.flux_threshold, zero_cutoff=args.flux_threshold / 10)
        consistent_rxns = {rxn.id for rxn in consistent_model.reactions}
        print(f"[chunk6-required] FASTCC retained {len(consistent_rxns)} reactions", flush=True)

    milp_summaries = []
    support_tables = []
    milp_summary_df = pd.DataFrame(columns=["task_id", "task_name", "medium_id", "target_rxn_id", "milp_success", "milp_status", "milp_objective", "selected_optional_reactions", "message"])
    milp_support_df = pd.DataFrame(columns=["task_id", "task_name", "rxn_id", "rxn_name", "support_class", "weight", "reason", "task_dependency"])
    all_task_support_rxns = set()
    if args.skip_milp:
        print("[chunk6-required] task-support MILP disabled; failed positive tasks will remain blocked", flush=True)

    print("[chunk6-required] selecting full task-constrained model", flush=True)
    full_inventory = select_full_inventory(core, protected, consistent_rxns, all_task_support_rxns, fastcc_medium)
    full_keep = set(full_inventory.loc[bool_series(full_inventory["selected_in_full_model"]), "rxn_id"])
    full_model = build_model_from_keep(model, full_keep, f"iCow_{prefix}_FullTaskConstrained", f"iCow {prefix} full task-constrained extraction", solver)
    full_validation = validation_frame(full_model, media, tasks, args.flux_threshold)

    print("[chunk6-required] building strict baseline", flush=True)
    inventory = full_inventory.copy()
    support = inventory["reaction_support_class"].astype(str)
    protection = inventory["effective_protection_level"].astype(str)
    selected_full = bool_series(inventory["selected_in_full_model"])
    strict_baseline = selected_full & (support.isin(STRICT_ALLOWED_SUPPORT) | protection.isin(["hard_protect", "soft_protect"]))
    inventory["selected_in_strict_baseline"] = strict_baseline
    inventory["selected_in_strict_final"] = strict_baseline
    inventory["strict_selection_reasons"] = ""
    inventory.loc[strict_baseline & support.isin(STRICT_ALLOWED_SUPPORT), "strict_selection_reasons"] = "strict_allowed_support"
    protect_mask = strict_baseline & protection.isin(["hard_protect", "soft_protect"])
    inventory.loc[protect_mask, "strict_selection_reasons"] = (
        inventory.loc[protect_mask, "strict_selection_reasons"].astype(str).str.strip(";") + ";hard_or_soft_protected"
    ).str.strip(";")
    inventory["strict_removed_reason"] = ""
    inventory.loc[selected_full & ~strict_baseline & support.eq("uncertain"), "strict_removed_reason"] = "strict_removed_uncertain"
    inventory.loc[selected_full & ~strict_baseline & support.eq("unknown"), "strict_removed_reason"] = "strict_removed_unknown"
    inventory.loc[selected_full & ~strict_baseline & support.eq("absent"), "strict_removed_reason"] = "strict_removed_absent"
    inventory.loc[selected_full & ~strict_baseline & inventory["strict_removed_reason"].eq(""), "strict_removed_reason"] = "strict_removed_not_allowed_support"
    inventory.loc[~selected_full, "strict_removed_reason"] = inventory.loc[~selected_full, "full_removed_reason"]

    rescue_rows = []
    strict_keep = set(inventory.loc[bool_series(inventory["selected_in_strict_final"]), "rxn_id"])
    strict_model = build_model_from_keep(model, strict_keep, f"iCow_{prefix}_StrictFunctionalCandidate", f"iCow {prefix} strict functional candidate", solver)
    strict_validation = validation_frame(strict_model, media, tasks, args.flux_threshold)

    for rescue_round in range(1, 4):
        failed_positive = unmet_positive_tasks(strict_validation)
        if not failed_positive:
            break
        print(f"[chunk6-required] rescue round {rescue_round}: {len(failed_positive)} failed positive tasks", flush=True)
        if not args.skip_milp:
            attempted = set(milp_summary_df["task_id"]) if len(milp_summary_df) else set()
            pending = positive_tasks[positive_tasks["task_id"].isin(failed_positive) & ~positive_tasks["task_id"].isin(attempted)]
            for _, task_row in pending.iterrows():
                print(f"[chunk6-required] rescue MILP {task_row['task_id']}", flush=True)
                summary, support = task_support_milp(
                    model, media, task_row, core, protected, args.flux_threshold,
                    args.milp_time_limit, args.milp_gap,
                )
                milp_summaries.append(summary)
                if len(support):
                    support_tables.append(support)
            milp_summary_df = pd.DataFrame(milp_summaries) if milp_summaries else milp_summary_df
            milp_support_df = pd.concat(support_tables, ignore_index=True) if support_tables else milp_support_df
        rescue_candidates = milp_support_df[milp_support_df["task_id"].isin(failed_positive)].copy()
        new_rxns = sorted(set(rescue_candidates["rxn_id"]) - strict_keep) if len(rescue_candidates) else []
        if not new_rxns:
            break
        for rxn_id in new_rxns:
            strict_keep.add(rxn_id)
        inventory.loc[inventory["rxn_id"].isin(new_rxns), "selected_in_strict_final"] = True
        add_map = rescue_candidates.groupby("rxn_id").agg({
            "task_id": lambda x: ";".join(sorted(set(map(str, x)))),
            "task_name": lambda x: ";".join(sorted(set(map(str, x)))),
            "support_class": "first",
            "weight": "first",
            "reason": "first",
            "task_dependency": lambda x: ";".join(sorted(set(map(str, x)))),
            "rxn_name": "first",
        }).reset_index()
        for _, row in add_map[add_map["rxn_id"].isin(new_rxns)].iterrows():
            rescue_rows.append({
                "rescue_round": rescue_round,
                "rxn_id": row["rxn_id"],
                "rxn_name": row.get("rxn_name", ""),
                "support_class": row["support_class"],
                "weight": row["weight"],
                "reason": "strict_positive_task_rescue_milp",
                "task_id": row["task_id"],
                "task_name": row["task_name"],
                "task_dependency": row["task_dependency"],
            })
        rescue_mask = inventory["rxn_id"].isin(new_rxns)
        inventory.loc[rescue_mask, "strict_selection_reasons"] = (
            inventory.loc[rescue_mask, "strict_selection_reasons"].astype(str).str.strip(";") + ";strict_positive_task_rescue_milp"
        ).str.strip(";")
        strict_model = build_model_from_keep(model, strict_keep, f"iCow_{prefix}_StrictFunctionalCandidate", f"iCow {prefix} strict functional candidate", solver)
        strict_validation = validation_frame(strict_model, media, tasks, args.flux_threshold)

    print("[chunk6-required] enforcing negative tasks", flush=True)
    positive_dependencies = task_positive_dependency_rxns(tasks)
    negative_pruned_rows = []
    for prune_round in range(1, 4):
        failed_negative = unmet_negative_tasks(strict_validation)
        if not failed_negative:
            break
        prune_targets = []
        for _, row in tasks[tasks["task_id"].isin(failed_negative)].iterrows():
            target = row["target_rxn_id"]
            if target in strict_keep and target not in positive_dependencies:
                prune_targets.append((row["task_id"], row["task_name"], target))
        if not prune_targets:
            break
        for task_id, task_name, target in prune_targets:
            if target in strict_keep:
                strict_keep.remove(target)
                negative_pruned_rows.append({
                    "prune_round": prune_round,
                    "task_id": task_id,
                    "task_name": task_name,
                    "rxn_id": target,
                    "reason": "negative_task_target_pruned",
                    "task_dependency": f"{task_id}->{target}",
                })
        pruned_ids = [r[2] for r in prune_targets]
        inventory.loc[inventory["rxn_id"].isin(pruned_ids), "selected_in_strict_final"] = False
        inventory.loc[inventory["rxn_id"].isin(pruned_ids), "strict_removed_reason"] = "negative_task_target_pruned"
        strict_model = build_model_from_keep(model, strict_keep, f"iCow_{prefix}_StrictFunctionalCandidate", f"iCow {prefix} strict functional candidate", solver)
        strict_validation = validation_frame(strict_model, media, tasks, args.flux_threshold)

    if len(milp_support_df):
        all_task_support_rxns = set(milp_support_df["rxn_id"])
        support_mask = full_inventory["rxn_id"].isin(all_task_support_rxns)
        full_inventory.loc[support_mask, "selected_in_full_model"] = True
        full_inventory.loc[support_mask, "full_selection_reasons"] = (
            full_inventory.loc[support_mask, "full_selection_reasons"].astype(str).str.strip(";") + ";task_support_milp"
        ).str.strip(";")
        inv_support_mask = inventory["rxn_id"].isin(all_task_support_rxns)
        inventory.loc[inv_support_mask, "full_selection_reasons"] = (
            inventory.loc[inv_support_mask, "full_selection_reasons"].astype(str).str.strip(";") + ";task_support_milp"
        ).str.strip(";")
        full_keep = set(full_inventory.loc[bool_series(full_inventory["selected_in_full_model"]), "rxn_id"])
        full_model = build_model_from_keep(model, full_keep, f"iCow_{prefix}_FullTaskConstrained", f"iCow {prefix} full task-constrained extraction", solver)
        full_validation = validation_frame(full_model, media, tasks, args.flux_threshold)

    all_tasks_met = bool(bool_series(strict_validation["task_met"]).all())
    failed_positive = unmet_positive_tasks(strict_validation)
    failed_negative = unmet_negative_tasks(strict_validation)
    freeze_status = "finalized" if all_tasks_met else "blocked_pending_task_curation"

    print("[chunk6-required] writing outputs", flush=True)
    reload_check = None
    final_hashes = None
    if freeze_status == "finalized":
        final_hashes = write_model_pair(strict_model, out, final_stem)
        reload_check = reload_dimensions(out / f"{final_stem}.mat", out / f"{final_stem}.xml")
        if not reload_check["dimensions_match"]:
            freeze_status = "blocked_reload_dimension_mismatch"

    rescue_df = pd.DataFrame(rescue_rows, columns=["rescue_round", "rxn_id", "rxn_name", "support_class", "weight", "reason", "task_id", "task_name", "task_dependency"])
    pruned_df = pd.DataFrame(negative_pruned_rows, columns=["prune_round", "task_id", "task_name", "rxn_id", "reason", "task_dependency"])
    inventory.to_csv(out / f"{prefix}_strict_functional_inventory.tsv", sep="\t", index=False)
    full_inventory.to_csv(out / f"{prefix}_full_task_constrained_inventory.tsv", sep="\t", index=False)
    full_validation.to_csv(out / f"{prefix}_full_task_validation.tsv", sep="\t", index=False)
    strict_validation.to_csv(out / f"{prefix}_final_task_validation.tsv", sep="\t", index=False)
    milp_summary_df.to_csv(out / f"{prefix}_task_support_milp_summary.tsv", sep="\t", index=False)
    milp_support_df.to_csv(out / f"{prefix}_task_support_milp_reactions.tsv", sep="\t", index=False)
    rescue_df.to_csv(out / f"{prefix}_rescue_reactions.tsv", sep="\t", index=False)
    pruned_df.to_csv(out / f"{prefix}_negative_pruned_reactions.tsv", sep="\t", index=False)
    inventory[~bool_series(inventory["selected_in_strict_final"])].to_csv(out / f"{prefix}_final_removed_reactions.tsv", sep="\t", index=False)
    inventory[bool_series(inventory["selected_in_strict_final"])].to_csv(out / f"{prefix}_final_reaction_inventory.tsv", sep="\t", index=False)

    package_availability = {m: importlib.util.find_spec(m) is not None for m in ["cobra", "optlang", "swiglpk", "gurobipy", "cplex", "memote", "scipy", "pandas", "numpy"]}
    summary = {
        "created_at": datetime.now().replace(microsecond=0).isoformat(),
        "host": socket.gethostname(),
        "project_root": str(root),
        "model": args.model,
        "model_sha256": sha256_file(model_path),
        "chunk5_dir": args.chunk5_dir,
        "chunk5_summary_sha256": sha256_file(chunk5_dir / f"chunk5_{prefix}_required_task_summary.json"),
        "reaction_scores": args.reaction_scores,
        "reaction_scores_sha256": sha256_file(reaction_scores_path),
        "tissue_class": args.tissue_class,
        "tissue_name": args.tissue_name,
        "tissue_label": f"{args.tissue_class}/{args.tissue_name}",
        "output_prefix": prefix,
        "final_stem": final_stem,
        "final_model_tag": final_model_tag,
        "freeze_status": freeze_status,
        "failed_positive_tasks": failed_positive,
        "failed_negative_tasks": failed_negative,
        "defaults": {
            "flux_threshold": args.flux_threshold,
            "fastcc_medium": fastcc_medium,
            "strict_allowed_support": sorted(STRICT_ALLOWED_SUPPORT),
            "strict_rule": "keep selected high_confidence/non_gpr plus hard/soft protected reactions; add MILP rescue only for failed positive tasks",
            "positive_task_policy": "all_positive_tasks_required",
            "negative_task_policy": "negative_tasks_must_fail",
            "milp_time_limit_seconds_per_task": args.milp_time_limit,
            "milp_gap": args.milp_gap,
            "cobra_solver": solver,
            "final_model_tag": final_model_tag,
            "skip_fastcc": args.skip_fastcc,
            "skip_milp": args.skip_milp,
        },
        "package_availability": package_availability,
        "hashes": {"final_model": final_hashes},
        "reload_check": reload_check,
        "counts": {
            "full": summarize_model(full_model, full_inventory.assign(selected_in_strict_final=full_inventory["selected_in_full_model"]), full_validation, "selected_in_strict_final"),
            "final": summarize_model(strict_model, inventory, strict_validation, "selected_in_strict_final"),
            "rescue_reactions": int(len(rescue_df)),
            "negative_pruned_reactions": int(len(pruned_df)),
            "milp_successful_positive_tasks": int(milp_summary_df["milp_success"].sum()) if len(milp_summary_df) and "milp_success" in milp_summary_df else 0,
            "milp_positive_tasks_total": int(len(milp_summary_df)),
        },
    }
    (out / f"chunk6_{prefix}_required_extraction_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    pointer = f"freeze_status={freeze_status}\n"
    if freeze_status == "finalized":
        pointer += f"final_mat={final_stem}.mat\nfinal_sbml={final_stem}.xml\n"
    else:
        pointer += "final_mat=NONE\nfinal_sbml=NONE\n"
        pointer += "failed_positive_tasks=" + ";".join(failed_positive) + "\n"
        pointer += "failed_negative_tasks=" + ";".join(failed_negative) + "\n"
    (out / "FINAL_MODEL_POINTER.txt").write_text(pointer)
    manifest(out).to_csv(out / "MANIFEST.sha256.tsv", sep="\t", index=False)
    print(out)

    return strict_model
