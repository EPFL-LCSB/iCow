# Brown Swiss reconstruction through V3

The publication compares like-for-like drafts immediately after the homology/KEGG merge. The [model catalog](../../../models/README.md) provides the frozen iCow.ch V3 used for that comparison and the final Brown Swiss reconstruction aligned to iCowV25. Set `ICOW_STUDY_INPUTS` to the extracted study data, `RAVEN_ROOT` to the RAVEN installation and `KEGG105_HMM_ROOT` to the authorized extracted euk90_kegg105 directory containing `hmms/`. The MATLAB stages use RAVEN, BLASTP and HMMER. Run from `code/analysis/brown_swiss/` in a writable checkout.

1. The archive supplies the study EGAPx annotation outputs, `complete.proteins.faa` and `complete.genomic.gff`. To regenerate them, use assembly GCA_914753205.1 with NCBI EGAPx 0.5.2, support data egapxsupportdata_20251017, Nextflow 25.10.4 and Apptainer 1.4.5. Run `python 01_genome_annotation/run_annotation.py --genome "$GENOME_FASTA" --egapx "$EGAPX_ROOT/ui/egapx.py" --work "$SCRATCH" --output "$ANNOTATION_OUT"`. The run used ProSplign and taxonomy 9913.
2. Prepare one protein per locus and a RefSeq-indexed human template. Set `TEMPLATE_MAT` to the source Recon3D-derived MAT identified in the external input index. The template preparer checks the full reaction-ID inventory. Set `HUMAN_FASTA` to the uncompressed GRCh38.p14 protein FASTA. Obtain the extra accession-version records listed in `../../../data/workflow_inputs/supplemental_refseq_accessions.txt` from NCBI Protein as `REFSEQ_SUPPLEMENT`.

```bash
d=02_draft_reconstruction/inputs
mkdir -p "$d"
python 02_draft_reconstruction/scripts/prepare_brown_swiss_proteome.py --proteins "$ICOW_STUDY_INPUTS/brown_swiss/annotation/complete.proteins.faa" --gff "$ICOW_STUDY_INPUTS/brown_swiss/annotation/complete.genomic.gff" --out-fasta "$d/brown_swiss_representative_proteins.faa" --mapping-tsv "$d/selected.tsv" --summary-json "$d/selection.json"
matlab -batch "addpath('02_draft_reconstruction/scripts'); prepare_template(getenv('TEMPLATE_MAT'),getenv('ICOW_STUDY_INPUTS'),'02_draft_reconstruction/inputs/reconLociUpdated.mat')"
python 02_draft_reconstruction/scripts/prepare_recon_human_reference.py --recon-mat "$d/reconLociUpdated.mat" --source-fasta "$HUMAN_FASTA" --supplement-fasta "$REFSEQ_SUPPLEMENT" --out-fasta "$d/recon3d_human_reference.faa" --mapping-tsv "$d/refseq.tsv" --missing-list "$d/missing.txt" --summary-json "$d/reference.json"
```

3. Run the MATLAB stages in order. The scripts check the representative gene count, HMM coverage, model dimensions and gene associations. The merge obtains historical iCow reaction definitions from the archived generic V3 donor.

```bash
matlab -batch "run('02_draft_reconstruction/scripts/run_bidirectional_homology.m')"
matlab -batch "run('03_kegg_reconstruction/scripts/run_brown_swiss_kegg.m')"
matlab -batch "run('04_kegg_bigg_merge/scripts/build_brown_swiss_merged_draft.m')"
python ../compare_reactions.py brown_swiss_v3 --models "$ICOW_STUDY_INPUTS/checkpoints/iCowV3.mat" iCow 04_kegg_bigg_merge/results/BrownSwissV3_merged_homology_KEGG.mat brownSwissV3
```

The study annotation yielded 25,860 protein isoforms and 19,938 representative loci. The strict reciprocal homology draft contained 5,630 reactions. The two KEGG integration steps increased the total to 6,655 and 8,079. [EGAPx](https://github.com/ncbi/egapx) · [RAVEN](https://github.com/SysBioChalmers/RAVEN)
