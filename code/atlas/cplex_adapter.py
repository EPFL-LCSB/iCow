import hashlib
import time
from types import SimpleNamespace
import cplex
import numpy as np
from scipy.sparse import csr_matrix, vstack

def canonical(c, integrality, bounds, constraints):
    A = vstack([csr_matrix(x.A) for x in constraints], format="csr")
    A.sum_duplicates()
    A.eliminate_zeros()
    A.sort_indices()
    lo = np.concatenate([np.broadcast_to(x.lb, (x.A.shape[0],)) for x in constraints])
    hi = np.concatenate([np.broadcast_to(x.ub, (x.A.shape[0],)) for x in constraints])
    arrays = [np.asarray(x, dtype=np.float64) for x in
              [c, integrality, bounds.lb, bounds.ub, A.indptr, A.indices, A.data, lo, hi]]
    digest = hashlib.sha256()
    for a in arrays:
        digest.update(np.asarray(a.shape, dtype=np.int64).tobytes())
        digest.update(a.tobytes())
    return A, lo, hi, digest.hexdigest()

def cplex_solve(c, integrality, bounds, constraints, options, out=None):
    p = cplex.Cplex()
    log = (out / "cplex.log").open("w") if out else None
    for setter in [p.set_log_stream, p.set_results_stream, p.set_warning_stream, p.set_error_stream]:
        setter(log)
    p.objective.set_sense(p.objective.sense.minimize)
    assert set(np.unique(integrality)) <= {0, 1}
    binary = np.asarray(integrality) == 1
    assert np.all(np.asarray(bounds.lb)[binary] == 0) and np.all(np.asarray(bounds.ub)[binary] == 1)
    p.variables.add(obj=np.asarray(c).tolist(), lb=np.asarray(bounds.lb).tolist(),
                    ub=np.asarray(bounds.ub).tolist(), types="".join("B" if b else "C" for b in binary))
    A, lo, hi, fingerprint = canonical(c, integrality, bounds, constraints)
    rows, rhs, senses = [], [], []
    for i in range(A.shape[0]):
        start, stop = A.indptr[i:i+2]
        pair = cplex.SparsePair(ind=A.indices[start:stop].astype(int).tolist(), val=A.data[start:stop].tolist())
        if lo[i] == hi[i]:
            rows.append(pair); rhs.append(float(lo[i])); senses.append("E")
        else:
            if np.isfinite(lo[i]):
                rows.append(pair); rhs.append(float(lo[i])); senses.append("G")
            if np.isfinite(hi[i]):
                rows.append(pair); rhs.append(float(hi[i])); senses.append("L")
    p.linear_constraints.add(lin_expr=rows, senses="".join(senses), rhs=rhs)
    # Verify the CPLEX model received every coefficient, sense, bound and objective.
    actual_rows = p.linear_constraints.get_rows()
    assert len(rows) == len(actual_rows)
    for expected, actual in zip(rows, actual_rows):
        assert dict(zip(expected.ind, expected.val)) == dict(zip(actual.ind, actual.val))
    assert p.linear_constraints.get_senses() == senses
    assert np.array_equal(p.linear_constraints.get_rhs(), rhs)
    assert np.array_equal(p.objective.get_linear(), c)
    assert np.array_equal(p.variables.get_lower_bounds(), bounds.lb)
    assert np.array_equal(p.variables.get_upper_bounds(), bounds.ub)
    assert p.variables.get_types() == ["B" if b else "C" for b in binary]
    p.parameters.timelimit.set(float(options["time_limit"]))
    p.parameters.mip.tolerances.mipgap.set(float(options["mip_rel_gap"]))
    p.parameters.threads.set(4)
    p.parameters.mip.tolerances.integrality.set(1e-9)
    p.parameters.simplex.tolerances.feasibility.set(1e-9)
    p.parameters.simplex.tolerances.optimality.set(1e-9)
    params = {
        "time_limit": p.parameters.timelimit.get(),
        "relative_mip_gap": p.parameters.mip.tolerances.mipgap.get(),
        "absolute_mip_gap": p.parameters.mip.tolerances.absmipgap.get(),
        "feasibility_tolerance": p.parameters.simplex.tolerances.feasibility.get(),
        "optimality_tolerance": p.parameters.simplex.tolerances.optimality.get(),
        "integrality_tolerance": p.parameters.mip.tolerances.integrality.get(),
        "threads": p.parameters.threads.get(),
        "random_seed": p.parameters.randomseed.get(),
        "parallel_mode": p.parameters.parallel.get(),
    }
    if out:
        p.write(str(out / "formulation.sav"))
    start = time.perf_counter()
    p.solve()
    elapsed = time.perf_counter() - start
    native = p.solution.get_status()
    success = native in [p.solution.status.MIP_optimal, p.solution.status.optimal_tolerance]
    feasible = p.solution.is_primal_feasible()
    x = np.array(p.solution.get_values()) if feasible else None
    fun = p.solution.get_objective_value() if feasible else None
    result = SimpleNamespace(x=x, fun=fun, success=success, status=0 if success else 1,
                             message=p.solution.get_status_string())
    extra = {"native_status": native, "solver_message": result.message,
             "solve_seconds": elapsed, "parameters": params, "adapter_roundtrip_verified": True}
    if feasible:
        extra.update(mip_gap=p.solution.MIP.get_mip_relative_gap(),
                     mip_dual_bound=p.solution.MIP.get_best_objective(),
                     mip_node_count=p.solution.progress.get_num_nodes_processed())
    p.end()
    if log: log.close()
    return result, extra
