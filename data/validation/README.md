# CPLEX atlas acceptance

The November 30, 2026 run evaluated 62 candidate contexts. Sixty satisfied the acceptance criteria. The adipose and intramuscular fat candidates failed their assigned triacylglycerol synthesis/export tasks. Their dispositions are recorded in the accompanying input registry.

[Accepted contexts](accepted_contexts.tsv) lists the model identifier, context name, dimensions and number of applicable tasks. [Accepted tasks](accepted_tasks.tsv) contains one row per context and task at the final tight tolerance. The 958 rows include 776 positive tasks and 182 safeguards expected to fail. A true `task_met` means the observed outcome agreed with the task definition. A missing reaction can therefore satisfy a safeguard. Objective flux is given in the native units of each target and is empty where an optimization did not yield a value.

Run [verify_models.py](../../code/validation/verify_models.py) to check these tables against the catalog and distributed models.

The [model loading check](model_load_check.json) records SHA-256 and format validation of all 126 model files downloaded from the private review branch. It also records the CPLEX solve of the downloaded generic iCowV25 matTFA model, which reproduced the archived biomass optimum of 3.945324. The [liver replay result](liver_replay.json) records a new run from the distributed archive, including all 21 tasks, both rescue MILPs, model comparisons and MAT/SBML reloads.

The [plot reproduction check](figure_reproduction.json) records the values verified in the regenerated main Figure 3 and Extended Data Figure 3.
