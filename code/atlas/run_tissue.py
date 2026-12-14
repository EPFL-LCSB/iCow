#!/usr/bin/env python3
"""Reconstruct one strict-expression tissue from frozen inputs and compare it with the published CPLEX release."""
import argparse
import json
import math
import platform
import time
from pathlib import Path
from types import SimpleNamespace

import cplex
import cobra
import numpy as np
import pandas as pd
import scipy
from scipy.sparse import csr_matrix
from cplex_adapter import canonical, cplex_solve

import extraction as mod

CURRENT={}; RECORDS=[]
ORIGINAL_SUPPORT=mod.task_support_milp
ORIGINAL_BUILD=mod.build_model_from_keep
ORIGINAL_VALIDATE=mod.validate_task

def dump(p,obj):
    s=json.dumps(obj,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x),allow_nan=False)+"\n"
    temp=p.with_suffix(p.suffix+".pending");temp.write_text(s);temp.replace(p)

def fixed_binary_check(out, x, integrality):
    p=cplex.Cplex()
    for setter in [p.set_log_stream,p.set_results_stream,p.set_warning_stream,p.set_error_stream]:setter(None)
    p.read(str(out/"formulation.sav"))
    inds=np.flatnonzero(integrality)
    vals=np.rint(x[inds])
    p.variables.set_lower_bounds([(int(i),float(v)) for i,v in zip(inds,vals)])
    p.variables.set_upper_bounds([(int(i),float(v)) for i,v in zip(inds,vals)])
    p.set_problem_type(p.problem_type.LP)
    p.parameters.simplex.tolerances.feasibility.set(1e-9)
    p.parameters.simplex.tolerances.optimality.set(1e-9)
    p.parameters.threads.set(1)
    p.parameters.timelimit.set(60)
    start=time.perf_counter();p.solve()
    status=p.solution.get_status()
    ok=status==p.solution.status.optimal and p.solution.is_primal_feasible()
    rec={"fixed_binary_feasible":bool(ok),"fixed_binary_status":p.solution.get_status_string(),
         "fixed_binary_native_status":status,"fixed_binary_check_seconds":time.perf_counter()-start}
    if ok:
        witness=np.array(p.solution.get_values())
        np.savez_compressed(out/"fixed_binary_solution.npz",x=witness)
        f=np.load(out/"formulation.npz")
        A=csr_matrix((f["A_data"],f["A_indices"],f["A_indptr"]),shape=tuple(f["A_shape"]))
        activity=A@witness
        residual=max(0.,float(np.max(f["constraint_lb"]-activity)),float(np.max(activity-f["constraint_ub"])))
        bound_residual=max(0.,float(np.max(f["var_lb"]-witness)),float(np.max(witness-f["var_ub"])))
        fixed_deviation=float(np.max(abs(witness[inds]-vals)))
        rec.update(fixed_binary_max_constraint_violation=residual,fixed_binary_max_bound_violation=bound_residual,
                   fixed_binary_max_fixed_deviation=fixed_deviation)
        rec["fixed_binary_feasible"]=bool(max(residual,bound_residual,fixed_deviation)<=1e-8)
    p.end()
    return rec

def solve_recorded(*,c,integrality,bounds,constraints,options):
    out=CURRENT["out"]/"solver_details"/CURRENT["task_id"]
    out.mkdir(parents=True,exist_ok=False)
    A,lo,hi,fingerprint=canonical(c,integrality,bounds,constraints)
    np.savez_compressed(out/"formulation.npz",c=c,integrality=integrality,var_lb=bounds.lb,var_ub=bounds.ub,
                        A_data=A.data,A_indices=A.indices,A_indptr=A.indptr,A_shape=A.shape,
                        constraint_lb=lo,constraint_ub=hi)
    result,extra=cplex_solve(c,integrality,bounds,constraints,options,out)
    rec={"prefix":CURRENT["prefix"],"task_id":CURRENT["task_id"],"solver":"cplex",
         "formulation_sha256":fingerprint,"variables":len(c),"binary_variables":int(np.count_nonzero(integrality)),
         "constraints":A.shape[0],"solver_success":bool(result.success),"objective":result.fun,
         "message":str(result.message),**extra}
    if result.x is not None:
        x=np.asarray(result.x);mask=np.asarray(integrality)==1;activity=A@x
        rec.update(max_constraint_violation=float(max(0.,np.max(lo-activity),np.max(activity-hi))),
                   max_variable_bound_violation=float(max(0.,np.max(bounds.lb-x),np.max(x-bounds.ub))),
                   max_integrality_violation=float(np.max(abs(x[mask]-np.rint(x[mask])))),
                   recomputed_objective=float(c@x),rounded_binary_objective=float(c[mask]@np.rint(x[mask])),
                   n_binary_selected=int(np.count_nonzero(x[mask]>.5)))
        np.savez_compressed(out/"solution.npz",x=x,constraint_activity=activity)
        CURRENT["last_x"]=x
        if result.success:
            rec.update(fixed_binary_check(out,x,integrality))
            if not rec["fixed_binary_feasible"]:
                result.success=False;result.status=4
                result.message="Solver solution rejected: rounded binary selection failed strict LP feasibility."
    elif result.success:
        result.success=False;result.status=4;result.message="Solver success without a primal solution."
    rec["accepted_for_support"]=bool(result.success)
    rec["success"]=bool(result.success)
    rec["status"]=int(result.status)
    RECORDS.append(rec);CURRENT["last_record"]=rec
    dump(out/"solver_result.json",rec)
    dump(CURRENT["out"]/"solver_records.json",RECORDS)
    print("[atlas-milp] "+json.dumps(rec),flush=True)
    return result

def support_wrapper(model,media,task_row,core,protected,epsilon,time_limit,mip_gap):
    CURRENT["task_id"]=str(task_row["task_id"]);CURRENT.pop("last_x",None)
    summary,support=ORIGINAL_SUPPORT(model,media,task_row,core,protected,epsilon,time_limit,mip_gap)
    if "last_x" in CURRENT:
        ids=[r.id for r in model.reactions]
        always=set(core.loc[mod.bool_series(core.chunk6_required_core)|mod.bool_series(core.chunk6_zero_penalty_support),"rxn_id"])
        always|=set(protected.loc[protected.effective_protection_level.isin(["hard_protect","soft_protect"]),"rxn_id"])
        optional=[r for r in ids if r not in always];x=CURRENT["last_x"];n=len(ids)
        assert len(x)==n+len(optional)
        ymap=dict(zip(optional,x[n:]));classes=core.set_index("rxn_id").reaction_support_class.to_dict()
        df=pd.DataFrame([{"rxn_id":r,"flux":x[i],"optional":r in ymap,"binary":ymap.get(r,np.nan),
             "selected_by_binary":bool(ymap.get(r,0)>.5),
             "selected_by_flux":r in ymap and abs(x[i])>max(epsilon/10,1e-9),
             "support_class":classes.get(r,"not_scored")} for i,r in enumerate(ids)])
        d=CURRENT["out"]/"solver_details"/CURRENT["task_id"]
        df.to_csv(d/"reaction_solution.tsv",sep="\t",index=False)
        rec=CURRENT["last_record"]
        rec["flux_only_selected_ids"]=df.loc[df.selected_by_flux&~df.selected_by_binary,"rxn_id"].tolist()
        rec["selected_optional_ids"]=sorted(support.rxn_id) if len(support) else []
        rec["target_flux"]=float(x[ids.index(task_row.target_rxn_id)])
        rec["target_threshold"]=float(task_row.target_threshold)
        dump(d/"solver_result.json",rec);dump(CURRENT["out"]/"solver_records.json",RECORDS)
    return summary,support

def build_model(*args,**kwargs):
    m=ORIGINAL_BUILD(*args,**kwargs)
    m.solver.problem.parameters.threads.set(1)
    return m

def validate_task(model,media,task_row,epsilon):
    model.solver.problem.parameters.threads.set(1)
    result=ORIGINAL_VALIDATE(model,media,task_row,epsilon)
    if str(result["status"])=="error:Infeasible":
        # Confirm mathematical infeasibility explicitly under the same task bounds.
        with model as m:
            mod.apply_medium(m,media,task_row["medium_id"])
            mod.force_task_inputs(m,task_row,epsilon)
            target=m.reactions.get_by_id(task_row["target_rxn_id"])
            threshold=float(task_row.get("target_threshold",epsilon))
            target.upper_bound=max(target.upper_bound,threshold,50.0)
            if target.id!="ATPM":target.lower_bound=min(target.lower_bound,0.)
            m.objective=target;m.objective_direction="max"
            value=m.slim_optimize(error_value=float("nan"))
            confirmed=str(m.solver.status)
        if confirmed=="infeasible":
            result.update(status="infeasible",objective_flux_max=None,passes_threshold=False,
                          task_met=str(task_row.get("expected_outcome","pass"))=="fail",
                          message="Mathematical infeasibility confirmed by explicit solver status.")
            with (CURRENT["out"]/"confirmed_infeasible_tasks.jsonl").open("a") as f:
                f.write(json.dumps(result)+"\n")
            return result
    if str(result["status"]).startswith("error:"):
        # Do not let the original negative-task pruning loop hide solver errors.
        dump(CURRENT["out"]/"validation_error.json",result)
        raise RuntimeError("Task validation error: "+json.dumps(result))
    return result


def verify_digest(path, expected):
    actual = mod.sha256_file(path)
    if actual != expected:
        raise ValueError(f"SHA-256 mismatch for {path} ({actual}, expected {expected})")


def compare_model(test, published):
    differences = {}
    for field in ("reactions", "metabolites", "genes"):
        actual = {entity.id for entity in getattr(test, field)}
        expected = {entity.id for entity in getattr(published, field)}
        if actual != expected:
            differences[field] = {"extra": sorted(actual - expected), "missing": sorted(expected - actual)}
    shared = []
    for reaction in test.reactions:
        if reaction.id not in published.reactions:
            continue
        other = published.reactions.get_by_id(reaction.id)
        coefficients = {m.id: value for m, value in reaction.metabolites.items()}
        expected_coefficients = {m.id: value for m, value in other.metabolites.items()}
        if (reaction.bounds != other.bounds or reaction.gene_reaction_rule != other.gene_reaction_rule
                or coefficients != expected_coefficients):
            shared.append(reaction.id)
    if shared:
        differences["changed_reaction_structure"] = shared
    return differences


def replay(args):
    inputs = args.input_dir.resolve()
    models = args.models_dir.resolve()
    registry = pd.read_csv(inputs / "tissues.tsv", sep="\t").output_prefix
    if args.tissue not in set(registry):
        raise ValueError(f"Unknown tissue. See {inputs / 'tissues.tsv'}")
    prefix = args.tissue
    data = inputs / prefix
    out = args.output_dir.resolve() / prefix
    out.mkdir(parents=True, exist_ok=False)
    CURRENT.update(prefix=prefix, out=out)
    for line in (data / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split("  ", 1)
        verify_digest(data / name, digest)
    settings = json.loads((data / f"chunk5_{prefix}_required_task_summary.json").read_text())
    expected = json.loads((data / "expected.json").read_text())
    generic = models / "generic/iCowV25.mat"
    verify_digest(generic, expected["model_sha256"])
    published = None
    if expected["accepted"]:
        (published,) = (models / "tissues").glob("*/" + expected["published_file"])
        verify_digest(published, expected["published_sha256"])
    scores = data / f"{prefix}_reaction_expression_scores.tsv"
    inputs_args = SimpleNamespace(chunk5_dir=str(data), reaction_scores=str(scores))
    media, tasks, protected, core, _, _ = mod.load_inputs(data, inputs_args, prefix)
    membership = pd.read_csv(data / "fastcc_baseline.tsv", sep="\t")
    consistent = set(membership.loc[mod.bool_series(membership.fastcc_consistent), "rxn_id"])
    baseline = set(membership.loc[mod.bool_series(membership.selected_in_strict_baseline), "rxn_id"])
    inventory = mod.select_full_inventory(core, protected, consistent, set(), settings["fastcc_medium"])
    keep = mod.bool_series(inventory.selected_in_full_model) & (
        inventory.reaction_support_class.isin(mod.STRICT_ALLOWED_SUPPORT)
        | inventory.effective_protection_level.isin(["hard_protect", "soft_protect"])
    )
    if set(inventory.loc[keep, "rxn_id"]) != baseline:
        raise ValueError("Frozen FASTCC membership does not reconstruct the strict baseline")

    def cached_fastcc(model, **kwargs):
        return SimpleNamespace(reactions=[r for r in model.reactions if r.id in consistent])

    mod.fastcc = cached_fastcc
    mod.milp = solve_recorded
    mod.task_support_milp = support_wrapper
    mod.build_model_from_keep = build_model
    mod.validate_task = validate_task
    dump(out / "solver_records.json", [])
    dump(out / "provenance.json", {
        "tissue": prefix, "python": platform.python_version(), "cobra": cobra.__version__,
        "cplex": cplex.__version__, "scipy": scipy.__version__, "numpy": np.__version__,
        "pandas": pd.__version__, "baseline_reactions": len(baseline), "fastcc_reactions": len(consistent),
        "fastcc_source": "frozen membership", "input_manifest_sha256": mod.sha256_file(data / "SHA256SUMS"),
        "generic_model_sha256": expected["model_sha256"], "code_sha256": {
            name: mod.sha256_file(Path(__file__).with_name(name))
            for name in ("run_tissue.py", "cplex_adapter.py", "extraction.py")},
    })
    candidate = mod.main([
        "--project-root", str(data), "--model", str(generic), "--chunk5-dir", str(data),
        "--reaction-scores", str(scores), "--output-dir", str(out), "--tissue-class", settings["tissue_class"],
        "--tissue-name", settings["tissue_name"], "--output-prefix", prefix, "--cobra-solver", "cplex",
        "--final-model-tag", "CPLEX_Tol1e9_CPM2Prev75", "--milp-time-limit", "240", "--milp-gap", "0.001"
    ])
    summary = json.loads((out / f"chunk6_{prefix}_required_extraction_summary.json").read_text())
    if summary["freeze_status"] == "finalized":
        candidate = mod.load_matlab_model(str(out / (summary["final_stem"] + ".mat")))
    candidate.solver = "cplex"
    cfg = candidate.solver.problem.parameters
    cfg.threads.set(1)
    cfg.simplex.tolerances.feasibility.set(1e-9)
    cfg.simplex.tolerances.optimality.set(1e-9)
    cfg.mip.tolerances.integrality.set(1e-9)
    outcomes = mod.validation_frame(candidate, media, tasks, 1e-6).set_index("task_id")
    outcomes.to_csv(out / f"{prefix}_tight_task_validation.tsv", sep="\t")
    target = pd.read_csv(data / "expected_tasks.tsv", sep="\t").set_index("task_id")
    counts = {k: len(getattr(candidate, k)) for k in ("reactions", "metabolites", "genes")}
    failures = []
    if not outcomes.index.is_unique or set(outcomes.index) != set(target.index):
        failures.append("task identifiers")
    else:
        actual = outcomes.loc[target.index]
        for column in ("expected_outcome", "status", "task_met"):
            if not actual[column].equals(target[column]):
                failures.append("task " + column)
        if not np.allclose(pd.to_numeric(actual.objective_flux_max), target.objective_flux_max,
                           rtol=1e-6, atol=1e-7, equal_nan=True):
            failures.append("task maximum flux")
    if counts != expected["counts"]:
        failures.append("model dimensions")
    if summary["freeze_status"] != expected["freeze_status"]:
        failures.append("model disposition")
    milps = {record["task_id"]: record for record in RECORDS}
    if set(milps) != set(expected["milp"]):
        failures.append("MILP task set")
    for task, ref in expected["milp"].items():
        if task not in milps:
            continue
        record = milps[task]
        fields_match = all(record[key] == ref[key] for key in ("formulation_sha256", "native_status"))
        obj = record["objective"]
        objective_matches = (obj is None and ref["objective"] is None) or (
            obj is not None and ref["objective"] is not None and math.isclose(obj, ref["objective"], abs_tol=1e-7, rel_tol=1e-7))
        fixed_ok = not record["solver_success"] or record["fixed_binary_feasible"]
        if not (fields_match and objective_matches and fixed_ok):
            failures.append("MILP " + task)
    structure = compare_model(candidate, mod.load_matlab_model(str(published))) if published else {}
    if structure:
        failures.append("accepted model structure")
    receipt = {"tissue": prefix, "matches_release": not failures, "differences": failures,
               "expected_accepted": expected["accepted"], "freeze_status": summary["freeze_status"],
               "tasks_checked": len(outcomes), "milps_checked": len(milps), "counts": counts,
               "model_structure_differences": structure, "reload_check": summary["reload_check"],
               "reference_model_sha256": expected["published_sha256"]}
    dump(out / "validation.json", receipt)
    print(json.dumps(receipt), flush=True)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tissue", required=True, help="An output_prefix in atlas_inputs/tissues.tsv.")
    parser.add_argument("--input-dir", required=True, type=Path, help="Extracted atlas_inputs directory.")
    parser.add_argument("--models-dir", type=Path, default=Path(__file__).resolve().parents[2] / "models",
                        help="Release models directory containing generic and tissues.")
    parser.add_argument("--output-dir", required=True, type=Path, help="Parent for a new tissue output directory.")
    replay(parser.parse_args())
