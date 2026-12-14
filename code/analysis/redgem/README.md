# Matched bovine and human redGEM reductions

The study used the generic V22 bovine model and the thermodynamically curated human model supplied with redHUMAN. Both reductions use `case_Cow`, seven selected subsystems plus the electron transport chain, L = 3 and D = 1. The input models retain their original exchange bounds. redGEMX, lumpGEM, thermodynamics and postprocessing are disabled.

Install the redGEM, matTFA and COBRA toolboxes and CPLEX with its MATLAB interface. Add the toolboxes and this folder to the MATLAB path. Set `CPLEX_MATLAB` to the CPLEX MATLAB interface, `MATTFA_ROOT` to matTFA, and `REDGEM_THERMO_DB` to the compatible DB_AlbertyUpdate MAT file. redGEM also loads the curated cofactor file `metpairsHUMAN.mat` via the MATLAB search path. Run in a writable directory with a `GEMs` subdirectory, set `ICOW_STUDY_INPUTS` to the unpacked archive, and provide the redHUMAN model at `HUMAN_RED_MODEL`.

```bash
mkdir -p GEMs
cp "$ICOW_STUDY_INPUTS/checkpoints/iCowV22.mat" GEMs/
cp "$HUMAN_RED_MODEL" GEMs/GEM_Recon3_thermocurated_redHUMAN.mat
matlab -batch "get_iRedCow; get_redHUMAN_recon3"
```

redGEM names the resulting MATs and their variables by run time. Pass the two generated files and their variable names to `../compare_reactions.py redgem --models LEFT_MAT LEFT_VARIABLE RIGHT_MAT RIGHT_VARIABLE`. The original reductions share 547 reaction IDs out of 719 and 903. For immediate verification, run the same comparison on the supplied identifiers with `python ../compare_reactions.py redgem`.

The case and parameter scripts adapt EPFL-LCSB redGEM/redHUMAN examples. This release adapts installation paths and preserves the upstream Apache-2.0 terms in LICENSE-redGEM.txt. [redGEM](https://github.com/EPFL-LCSB/redgem) · [redHUMAN](https://github.com/EPFL-LCSB/redhuman)
