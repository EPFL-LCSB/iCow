# Strict-expression atlas extraction

Reconstruct the 30 November 2026 atlas from the generic iCowV25 model, frozen tissue inputs and the CPLEX rescue procedure. The registry covers 62 candidate contexts. Sixty have accepted model pairs. Adipose and intramuscular fat have recorded task failures and produce a validation report.

## Environment

The reference run used 64-bit Linux, Python 3.10.19, COBRApy 0.29.1, optlang 1.8.3, python-libsbml 5.20.5, NumPy 2.2.6, pandas 2.3.3, SciPy 1.15.2 and IBM CPLEX 22.1.1.0. The extraction requires an IBM CPLEX installation with its Python API and a license that covers genome-scale problems. Each rescue MILP uses up to four threads. COBRA LP checks use one thread.

## Reproduce one context

Extract the accompanying `atlas_inputs` archive, and run the following command in the repository root. The inputs directory contains `tissues.tsv` and one folder per candidate context. The default reference model location is the repository's `models` directory. Use `--models-dir` to select a different copy of the released models.

```bash
python code/atlas/run_tissue.py \
  --tissue liver \
  --input-dir /path/to/atlas_inputs \
  --output-dir /path/to/new-results
```

Choose a new output directory or one without the selected tissue subdirectory. Each run creates a new tissue directory and preserves prior attempts. To replay the entire registry sequentially, use the batch driver.

```bash
python code/atlas/run_atlas.py \
  --input-dir /path/to/atlas_inputs \
  --output-dir /path/to/new-atlas-results
```

## Inputs and validation

The replay reuses frozen cGTEx reaction scores, task definitions, media, core/protection tables and FASTCC membership. Before solving, it checks input digests, reconstructs the strict baseline and compares it with the recorded membership. It then solves rescue MILPs using 240 seconds per task, a relative gap of 0.001 and feasibility, optimality and integrality tolerances of 1e-9. Each successful binary selection receives an independent LP feasibility check. The runner reloads the final MAT and SBML exports and rechecks task LPs at 1e-9.

`validation.json` reports differences from the released CPLEX results. Checks cover the reaction, metabolite and gene identifiers, reaction bounds, stoichiometry, gene rules, model dimensions, task outcomes, task fluxes, MILP formulations, native statuses and objective values. The two blocked contexts are checked against their recorded disposition and numerical summaries. Each tissue directory also contains provenance, task tables, inventories and solver records. Accepted tissues include regenerated MAT/SBML pairs. A replay exits unsuccessfully upon a mismatch.
