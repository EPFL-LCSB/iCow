# Generic iCow reconstruction and curation

The numbered folders contain MATLAB code cells from the study's original live scripts and their helpers. The source records contain manual selections, worksheet inputs and variables carried between cells. Execute each relevant cell with its named inputs loaded in MATLAB. These scripts document the historical reconstruction. The fixed, annotated iCowV25 model in the repository is the entry point for downstream analysis.

| Stage | Inputs and operation | Result |
|---|---|---|
| 01 homology | Load the Recon3D-derived template as `recon`, its RefSeq mapping table and the ARS-UCD2.0 and GRCh38.p14 proteomes. Use RAVEN for bidirectional BLAST and KEGG105 profiles. The strict homology call in `Script.m` uses reciprocal best hits. | Strict scaffold |
| 02 KEGG mapping | Use `GetKEGG.m` and `UnknownKeggMapping.m` for identifiers and equations. `AddingScript.m` filters predicted proteins, integrates KEGG evidence, adds earlier bovine-draft reactions and the biomass objective. The archive contains recorded additions, curated gene mappings and the iCowV3 checkpoint. | V1–V5 |
| 03 medium and transport | `Script.m` and `CompAssigning.m` use the Recon3D exchange and transport definitions, the 44-component medium in the workflow inputs and saved duplicate-reaction groups. | V6–V9 |
| 04 balance and bounds | Load the V9 state and the culprit lists for ATP, carbon and oxygen. The archive records the selected bound changes and correction evidence. | V10–V13 |
| 05 biomass gap filling | The surviving working scripts show biomass-building-block checks, candidate testing and addition under RPMI. The archive supplies the recorded solution workbook, 13 selected gap-filled reactions and exchange completion. | V14–V16 |
| 06 task curation | `Script.m` tests positive functions and safeguards. Use the manual gap-filling worksheet and the exact recorded additions, deletions and bound changes. | V17–V21 |
| 07 core comparison | The V22 checkpoint is the model used for redGEM. See [comparative analyses](../analysis/README.md). | V22 |
| 08 annotation | `Script.m` and `fetchGeneAnnotations.m` capture the annotation workflow. The archive lists invalid reactions and orphaned species/genes removed at V23 and fields added through V25. | V23–V25 |

See [external inputs](../../data/workflow_inputs/external_inputs.tsv) and [checkpoint dimensions](../../data/workflow_inputs/reconstruction_checkpoints.tsv). Older worksheets used in interactive sessions are represented by their recorded scientific curation tables where available. In particular, stage 05 survives as scripts from an earlier run and the actual selected solutions. An unattended rerun of every manual step from raw templates has not been established.

Initialize COBRA and add the RAVEN, COBRA, matTFA and NICEgame directories required by the stage to the MATLAB path.

| Workflow stage | Recorded solver selection |
|---|---|
| Stage 04 balance and bounds | The ATP, carbon and oxygen checks select Gurobi through RAVEN. Biomass-building-block LP cells select IBM CPLEX through COBRA's `cplexlp` interface. |
| Stage 05 biomass gap filling | The archived MATLAB scripts select the `cplex_direct` and `cplexlp` interfaces at different steps. |
| Stage 06 task curation | The archived cells use the solver configured in the MATLAB session. |
| Stage 07 redGEM | The redGEM parameters specify the CPLEX MATLAB interface and LCSB scaling. |
| Context-specific reconstruction | The [tissue runner](../atlas/README.md) uses IBM CPLEX for FASTCC, extraction and task testing. |

Set `MATTFA_ROOT`, `NICEGAME_ROOT` and, when replaying the archived gap-filling cells, `CURATION_HELPERS_ROOT` to the corresponding local tool or study helper directories. The upstream models and databases retain their original terms. The generic template model checksum identifies the exact historical local input, and its byte-identical availability from the current VMH site has not been verified.
