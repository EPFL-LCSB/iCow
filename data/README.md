# Study data

The [publication workbooks and source tables](publication/) document the figures and supplementary results. The [CPLEX validation tables](validation/) describe all 958 recorded task outcomes for the distributed atlas. The [workflow inputs](workflow_inputs/) identify upstream resources, reconstruction checkpoints and reference memberships.

## Companion archives

| Archive | Contents |
|---|---|
| atlas_inputs.zip | Frozen expression scores, media, protection and task definitions, FASTCC memberships and numerical references for tissue extraction. |
| study_inputs.zip | Original curation evidence, Brown Swiss annotation and mapping outputs, two generic reconstruction checkpoints and model-quality summaries. |

Use the [companion-file manifest](companion_manifest.tsv) to check the downloads. Extract each archive with its top-level folder intact. Within either folder, run `sha256sum -c CONTENTS.sha256` to check each input. The [source registry](workflow_inputs/external_inputs.tsv) gives accessions, providers and reference digests for externally obtained data.
