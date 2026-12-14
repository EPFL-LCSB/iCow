# cGTEx expression processing

Start from the FarmGTEx cattle V0 read-count matrix and metadata. Source filenames, versions, checksums and access links are in `../../data/workflow_inputs/external_inputs.tsv`. The Ensembl-to-model bridge in the companion study inputs preserves the exact evidence used for the submission. Ensembl release 108 supplies the bovine gene identifiers.

Use Python 3.10 or newer with NumPy, pandas, SciPy and openpyxl. The R step uses edgeR, data.table and matrixStats, and calls the Linux utility `sha256sum`. Run from the repository root with `ICOW_STUDY_INPUTS` set to the unpacked study inputs. Supply the downloaded files in the locations shown below. Set `WORK` to a writable directory for results.

```bash
mkdir -p "$WORK/cGTEx/CountData" "$WORK/bridge"
cp models/generic/iCowV25.mat "$WORK/iCowV25.mat"
cp "$COUNT_MATRIX" "$WORK/cGTEx/CountData/Count.8742samples_27607genes.txt"
cp "$SAMPLE_METADATA" "$WORK/cGTEx/Metadata_FarmGTEx_cattle_V0.xlsx"
cp "$ICOW_STUDY_INPUTS/transcriptomics/gene_bridge_primary.tsv" "$WORK/bridge/"
python code/transcriptomics/chunk1_sample_qc.py --project-root "$WORK" --output-dir qc
python code/transcriptomics/prepare_expression.py --project-root "$WORK" --list
python code/transcriptomics/prepare_expression.py --project-root "$WORK" --prefix liver
```

Omit `--prefix liver` to process all eligible groups. The read-count and metadata files share 8,642 samples. The group filters select 62 tissues or cell types with 4,969 qualifying samples. Grouped edgeR TMM normalization and a detection threshold of CPM > 0.1 precede scoring. High-confidence expression requires median CPM ≥ 2 and prevalence ≥ 0.75. The workflow writes expression, reaction scores, medium, task definitions, and protected/core candidate tables to `$WORK/expression/<prefix>/`. The task panel is derived from tissue class and name. Model generation and feasibility tests use the CPLEX-backed runner documented in [the atlas workflow](../atlas/README.md).

To rebuild the evidence bridge from its providers, run `python code/transcriptomics/chunk2_gene_bridge.py --project-root "$WORK" --resources-dir resources --output-dir bridge`. This fetches Ensembl 108 and NCBI cross-references. Current NCBI snapshots can differ. Compare resource digests against `../../data/workflow_inputs/mapping_resource_hashes.tsv`. The study bridge links 1,592 cGTEx loci to 2,550 iCow identifiers.
