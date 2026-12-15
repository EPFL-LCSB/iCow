# iCow

iCow is a genome-scale reconstruction of bovine metabolism. This repository accompanies *iCow enables an atlas of genome-scale metabolic models across bovine tissues and cell types*, by Omar Keshk, Evangelia Vayena, Kazuma Miyai, Maria Masid and Vassily Hatzimanikatis.

<a href="figures/main/Figure1.pdf"><img src="figures/main/Figure1_preview.png" width="660" alt="Figure 1. Reconstruction of the bovine metabolic model iCow and derivation of 60 tissue and cell-context models."></a>

## Download a model

The [model catalog](models/README.md) links to MATLAB and SBML files for generic iCowV25 and all 60 tissue and cell models accepted in the November 30, 2026 CPLEX run. It also includes two [Brown Swiss (iCow.ch) reconstructions](models/brown_swiss/). V3 is the MATLAB model used in Figure 2C and Supplementary Table 1. The final model aligned to iCowV25 is available in MATLAB and SBML. An [experimental thermodynamic model of generic iCowV25](models/README.md#thermodynamic-model-of-generic-icowv25) is available as a MATLAB file. The [release manifest](models/manifest.tsv) records the file sizes and SHA-256 checksums.

To inspect the liver model in a checkout with COBRApy installed, run the following from the repository root.

```python
from pathlib import Path
from cobra.io import read_sbml_model

liver = read_sbml_model(str(next(Path("models/tissues/liver").glob("*.xml"))))
print(len(liver.reactions), len(liver.metabolites), len(liver.genes))
# 8296 6106 2479
```

## Workflows and data

| Study material | Location |
|---|---|
| Generic reconstruction, curation and annotation | [Reconstruction code](code/reconstruction/) and [workflow inputs](data/workflow_inputs/) |
| Brown Swiss and central-network comparisons | [Comparative analyses](code/analysis/) |
| cGTEx preprocessing, expression calls and reaction scoring | [Transcriptomics](code/transcriptomics/) |
| CPLEX tissue reconstruction, environment and liver example | [Atlas workflow](code/atlas/README.md) |
| CPLEX context inventories and 958 recorded task outcomes | [Validation tables](data/validation/) |
| Main Figures 1–6, Extended Data 1–4 and Supplementary Figures 1–4 | [Publication figures](figures/) and [plotting workflows](plotting/) |
| Nine supplementary tables and ten figure source-data workbooks | [Publication data](data/publication/) |

The companion data package provides the frozen `atlas_inputs` and the reconstruction `study_inputs`. Extract the archives and follow the workflow instructions for their locations. Provider-held resources are identified in the source inventory. The genome-scale CPLEX example requires a suitable IBM license. Reading the distributed models and verifying their checksums do not require a CPLEX license.

## Verify the model collection

From the repository root, run the standard-library check below. To load all models and verify the tissue model dimensions against the recorded results, add `--load` in a Python environment with COBRApy, SciPy and GLPK installed.

```bash
python code/validation/verify_models.py --workers 4
```

## Citation and reuse

Cite the accompanying manuscript when using the workflow or models. The first-party code is available under Apache-2.0. The authors' models, figures and scientific datasets are available under CC BY 4.0 to the extent the authors control those rights. [Citation metadata](CITATION.cff) · [Software license](LICENSE) · [Scientific materials license](LICENSE-DATA.md) · [Third-party notices](NOTICE.md)
