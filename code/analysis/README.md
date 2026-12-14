# Comparative analyses

Run from the repository root. Python 3 is sufficient for the stored identifier comparisons. Reading MATLAB v5 and v7.3 models also requires NumPy, SciPy and h5py.

```bash
python code/analysis/compare_reactions.py brown_swiss_v3
python code/analysis/compare_reactions.py redgem
python code/analysis/reaction_classes.py models/generic/iCowV25.xml "$BTASBML_SBML"
python code/analysis/memote/report_scores.py "$ICOW_STUDY_INPUTS/memote/icow.json" "$ICOW_STUDY_INPUTS/memote/recon3d.json"
```

The Brown Swiss comparison uses the exact identifiers in the two V3 drafts. iCow contains 7,966 and iCow.ch contains 8,079, with 7,936 shared. The redGEM reductions contain 719 bovine and 903 human reactions, with 547 identifiers shared. Both commands accept `--models LEFT_MAT LEFT_VARIABLE RIGHT_MAT RIGHT_VARIABLE` to inspect regenerated outputs. [Brown Swiss reconstruction](brown_swiss/README.md) · [redGEM reproduction](redgem/README.md)

The SBML classification script reads the published BtaSBML2986 XML from its provider (see the external input index). It classifies boundary, transport and biochemical reactions from their participants and compartments. Among biochemical reactions, iCow has 5,782 with a GPR and 23 without, and BtaSBML2986 has 5,431 with a GPR and 1,145 without.

The MEMOTE reader accepts original snapshot HTML or the corresponding numerical payloads in the archive. The published study compared iCow (83.2791%) and Recon3D (86.4821%) from locally generated reports with the published 79.0% for BtaSBML2986 (Lee et al., Fig. 4B). To generate a new snapshot in a separate MEMOTE environment, run `memote report snapshot --filename report.html models/generic/iCowV25.xml`. The saved reports record Python 3.7.12 and COBRApy 0.28.0. Tool versions can affect a new score.
