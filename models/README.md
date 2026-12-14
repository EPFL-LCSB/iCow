# iCow models

Select a format to open the GitHub file page and download the raw file. The [manifest](manifest.tsv) gives the size and SHA-256 checksum of each download.

## Brown Swiss (iCow.ch)

| Model | Use | Reactions | Metabolites | Genes | Download |
|---|---|---:|---:|---:|---|
| iCow.ch V3 | Matched draft comparison in Figure 2C and Supplementary Table 1 | 8,079 | 6,578 | 2,484 | [MAT](brown_swiss/BrownSwissV3_merged_homology_KEGG.mat) |
| iCow.ch aligned to iCowV25 | Final whole-animal Brown Swiss reconstruction | 10,974 | 7,435 | 2,401 | [MAT](brown_swiss/BrownSwiss_structural_V25_aligned.mat) · [SBML](brown_swiss/BrownSwiss_structural_V25_aligned.xml) |

The MATLAB files contain the original RAVEN model structures, named `brownSwissV3` and `brownSwissStructural`, respectively. The V3 count of 2,484 genes comes from the stored `genes` array. Its gene–reaction rules reference 29 additional legacy identifiers, which COBRApy includes when it reports 2,513 genes. V3 has no assigned flux objective. Use its stored reaction identifiers for the published V3 comparison. Two inherited V3 annotation vectors, `csense` and `isTrans`, have lengths that differ from the metabolite and reaction counts, respectively.

## Thermodynamic model of generic iCowV25

[Download the experimental iCowV25 matTFA model (MAT)](thermodynamic/iCowV25_matTFA_converted.mat). The October 26, 2026 conversion uses the original Recon3 thermodynamic database and the generic iCowV25 network. The saved MATLAB structure, `tfaCheckpoint`, includes the stoichiometric matrix, reaction-energy estimates and the full mixed-integer optimization problem.

Thermodynamic estimates cover 5,185 of 10,919 reactions. Preparation adjusted proton coefficients in 703 reactions, raising the biomass optimum from 3.709734 to 3.945324. CPLEX reached the latter value with the thermodynamic constraints in place and no reaction-energy relaxation. Four reaction-energy estimates differed by more than 0.0001 kcal/mol in the independent pyTFA comparison (`13_CIS_RETNte`, `FE3R2e`, `FERO` and `r0016`). These differences remain open in this experimental version.

With matTFA and its CPLEX interface on the MATLAB path, run this from the repository root to solve the saved model.

```matlab
data = load('models/thermodynamic/iCowV25_matTFA_converted.mat', 'tfaCheckpoint');
solution = solveTFAmodelCplex(data.tfaCheckpoint);
disp(solution.val)  % approximately 3.945324
```

## Generic iCowV25 and the CPLEX tissue atlas

The atlas contains the 60 tissue and cell models accepted in the November 30, 2026 CPLEX run.

| Model | MATLAB | SBML |
|---|---|---|
| iCowV25 | [MAT](generic/iCowV25.mat) | [SBML](generic/iCowV25.xml) |
| adrenal | [MAT](tissues/adrenal/iCow_adrenal_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/adrenal/iCow_adrenal_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| ampulla | [MAT](tissues/ampulla/iCow_ampulla_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/ampulla/iCow_ampulla_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| blood | [MAT](tissues/blood/iCow_blood_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/blood/iCow_blood_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| brain | [MAT](tissues/brain/iCow_brain_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/brain/iCow_brain_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| cervix | [MAT](tissues/cervix/iCow_cervix_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/cervix/iCow_cervix_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| chorion | [MAT](tissues/chorion/iCow_chorion_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/chorion/iCow_chorion_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| colon | [MAT](tissues/colon/iCow_colon_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/colon/iCow_colon_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| conceptus | [MAT](tissues/conceptus/iCow_conceptus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/conceptus/iCow_conceptus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| corpus_luteum | [MAT](tissues/corpus_luteum/iCow_corpus_luteum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/corpus_luteum/iCow_corpus_luteum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| duodenum | [MAT](tissues/duodenum/iCow_duodenum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/duodenum/iCow_duodenum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| ear | [MAT](tissues/ear/iCow_ear_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/ear/iCow_ear_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| embryo | [MAT](tissues/embryo/iCow_embryo_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/embryo/iCow_embryo_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| esc | [MAT](tissues/esc/iCow_esc_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/esc/iCow_esc_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| extra_embryonic_tissue | [MAT](tissues/extra_embryonic_tissue/iCow_extra_embryonic_tissue_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/extra_embryonic_tissue/iCow_extra_embryonic_tissue_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| fetal_muscle_fetal_muscle | [MAT](tissues/fetal_muscle_fetal_muscle/iCow_fetal_muscle_fetal_muscle_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/fetal_muscle_fetal_muscle/iCow_fetal_muscle_fetal_muscle_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| frontal_cortex | [MAT](tissues/frontal_cortex/iCow_frontal_cortex_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/frontal_cortex/iCow_frontal_cortex_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| heart | [MAT](tissues/heart/iCow_heart_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/heart/iCow_heart_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| hypothalamus | [MAT](tissues/hypothalamus/iCow_hypothalamus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/hypothalamus/iCow_hypothalamus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| ileocecal_valve | [MAT](tissues/ileocecal_valve/iCow_ileocecal_valve_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/ileocecal_valve/iCow_ileocecal_valve_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| ileum | [MAT](tissues/ileum/iCow_ileum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/ileum/iCow_ileum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| isthmus | [MAT](tissues/isthmus/iCow_isthmus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/isthmus/iCow_isthmus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| isthmus_epthelial_cell | [MAT](tissues/isthmus_epthelial_cell/iCow_isthmus_epthelial_cell_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/isthmus_epthelial_cell/iCow_isthmus_epthelial_cell_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| jejunal_epithelium | [MAT](tissues/jejunal_epithelium/iCow_jejunal_epithelium_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/jejunal_epithelium/iCow_jejunal_epithelium_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| jejunum | [MAT](tissues/jejunum/iCow_jejunum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/jejunum/iCow_jejunum_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| kidney | [MAT](tissues/kidney/iCow_kidney_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/kidney/iCow_kidney_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| leukocyte | [MAT](tissues/leukocyte/iCow_leukocyte_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/leukocyte/iCow_leukocyte_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| liver | [MAT](tissues/liver/iCow_liver_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/liver/iCow_liver_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| lung | [MAT](tissues/lung/iCow_lung_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/lung/iCow_lung_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| lymph_node | [MAT](tissues/lymph_node/iCow_lymph_node_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/lymph_node/iCow_lymph_node_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| macrophage | [MAT](tissues/macrophage/iCow_macrophage_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/macrophage/iCow_macrophage_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| mandibular_salivary_gland | [MAT](tissues/mandibular_salivary_gland/iCow_mandibular_salivary_gland_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/mandibular_salivary_gland/iCow_mandibular_salivary_gland_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| mdbk_cell | [MAT](tissues/mdbk_cell/iCow_mdbk_cell_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/mdbk_cell/iCow_mdbk_cell_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| muscle | [MAT](tissues/muscle/iCow_muscle_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/muscle/iCow_muscle_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| nasal_pharynx | [MAT](tissues/nasal_pharynx/iCow_nasal_pharynx_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/nasal_pharynx/iCow_nasal_pharynx_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| oocyte | [MAT](tissues/oocyte/iCow_oocyte_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/oocyte/iCow_oocyte_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| oocytes_granulosa_cells | [MAT](tissues/oocytes_granulosa_cells/iCow_oocytes_granulosa_cells_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/oocytes_granulosa_cells/iCow_oocytes_granulosa_cells_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| ovary | [MAT](tissues/ovary/iCow_ovary_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/ovary/iCow_ovary_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| oviduct | [MAT](tissues/oviduct/iCow_oviduct_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/oviduct/iCow_oviduct_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| palatine_tonsil | [MAT](tissues/palatine_tonsil/iCow_palatine_tonsil_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/palatine_tonsil/iCow_palatine_tonsil_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| parietal_lobe | [MAT](tissues/parietal_lobe/iCow_parietal_lobe_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/parietal_lobe/iCow_parietal_lobe_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| parotid_salivary_gland | [MAT](tissues/parotid_salivary_gland/iCow_parotid_salivary_gland_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/parotid_salivary_gland/iCow_parotid_salivary_gland_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| pbmc | [MAT](tissues/pbmc/iCow_pbmc_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/pbmc/iCow_pbmc_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| peripheral_blood_leukocyte | [MAT](tissues/peripheral_blood_leukocyte/iCow_peripheral_blood_leukocyte_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/peripheral_blood_leukocyte/iCow_peripheral_blood_leukocyte_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| pharyngeal_tonsil | [MAT](tissues/pharyngeal_tonsil/iCow_pharyngeal_tonsil_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/pharyngeal_tonsil/iCow_pharyngeal_tonsil_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| pituitary | [MAT](tissues/pituitary/iCow_pituitary_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/pituitary/iCow_pituitary_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| rumen | [MAT](tissues/rumen/iCow_rumen_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/rumen/iCow_rumen_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| rumen_papillae | [MAT](tissues/rumen_papillae/iCow_rumen_papillae_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/rumen_papillae/iCow_rumen_papillae_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| ruminal_epithelium | [MAT](tissues/ruminal_epithelium/iCow_ruminal_epithelium_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/ruminal_epithelium/iCow_ruminal_epithelium_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| skin | [MAT](tissues/skin/iCow_skin_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/skin/iCow_skin_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| skin_fibroblast | [MAT](tissues/skin_fibroblast/iCow_skin_fibroblast_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/skin_fibroblast/iCow_skin_fibroblast_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| small_intestine | [MAT](tissues/small_intestine/iCow_small_intestine_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/small_intestine/iCow_small_intestine_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| soft_palate | [MAT](tissues/soft_palate/iCow_soft_palate_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/soft_palate/iCow_soft_palate_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| spleen | [MAT](tissues/spleen/iCow_spleen_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/spleen/iCow_spleen_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| stem_cell | [MAT](tissues/stem_cell/iCow_stem_cell_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/stem_cell/iCow_stem_cell_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| testis_testis | [MAT](tissues/testis_testis/iCow_testis_testis_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/testis_testis/iCow_testis_testis_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| trabecular_meshwork | [MAT](tissues/trabecular_meshwork/iCow_trabecular_meshwork_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/trabecular_meshwork/iCow_trabecular_meshwork_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| uterine_cauruncle | [MAT](tissues/uterine_cauruncle/iCow_uterine_cauruncle_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/uterine_cauruncle/iCow_uterine_cauruncle_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| uterine_endometrium | [MAT](tissues/uterine_endometrium/iCow_uterine_endometrium_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/uterine_endometrium/iCow_uterine_endometrium_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| uterine_horn | [MAT](tissues/uterine_horn/iCow_uterine_horn_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/uterine_horn/iCow_uterine_horn_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
| uterus | [MAT](tissues/uterus/iCow_uterus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.mat) | [SBML](tissues/uterus/iCow_uterus_CPLEX_Tol1e9_CPM2Prev75_strict_functional_final.xml) |
