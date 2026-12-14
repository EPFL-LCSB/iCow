#!/usr/bin/env python3
"""Chunk 5 required task/media/protected sets for atlas tissue models."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import scipy.io as sio

DEFAULT_MODEL = "iCowV25.mat"
BASIC_EXCHANGES = [
    "EX_h2o_e", "EX_h_e", "EX_pi_e", "EX_o2_e", "EX_co2_e", "EX_hco3_e",
    "EX_na1_e", "EX_k_e", "EX_cl_e", "EX_ca2_e", "EX_mg2_e", "EX_nh4_e",
]
ALL_AA_EXCHANGES = [
    "EX_ala_L_e", "EX_arg_L_e", "EX_asn_L_e", "EX_asp_L_e", "EX_cys_L_e",
    "EX_gln_L_e", "EX_glu_L_e", "EX_gly_e", "EX_his_L_e", "EX_ile_L_e",
    "EX_leu_L_e", "EX_lys_L_e", "EX_met_L_e", "EX_phe_L_e", "EX_pro_L_e",
    "EX_ser_L_e", "EX_thr_L_e", "EX_trp_L_e", "EX_tyr_L_e", "EX_val_L_e",
]
ESSENTIAL_AA_EXCHANGES = [
    "EX_his_L_e", "EX_ile_L_e", "EX_leu_L_e", "EX_lys_L_e", "EX_met_L_e",
    "EX_phe_L_e", "EX_thr_L_e", "EX_trp_L_e", "EX_val_L_e",
]
COFACTOR_EXCHANGES = [
    "EX_chol_e", "EX_chsterol_e", "EX_inost_e", "EX_fol_e", "EX_thm_e",
    "EX_ribflv_e", "EX_btn_e", "EX_cbl1_e",
]
TRACE_UPTAKE = {"EX_fol_e", "EX_thm_e", "EX_ribflv_e", "EX_btn_e", "EX_cbl1_e"}
LIPID_EXCHANGES = ["EX_hdca_e", "EX_crn_e", "EX_ac_e", "EX_but_e", "EX_bhb_e", "EX_acac_e", "EX_glyc_e"]
PROTECTION_RANK = {"hard_protect": 3, "soft_protect": 2, "validation_only": 1, "negative_required": 0}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Build required atlas task/media/protected sets for one tissue.")
    p.add_argument("--project-root", default=".")
    p.add_argument("--model", default=DEFAULT_MODEL)
    p.add_argument("--reaction-scores", required=True)
    p.add_argument("--expression", required=True)
    p.add_argument("--output-dir", default=None)
    p.add_argument("--tissue-class", required=True)
    p.add_argument("--tissue-name", required=True)
    p.add_argument("--output-prefix", default=None)
    return p.parse_args()


def slugify(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_").lower()
    return slug or "tissue"


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_mat_value(value) -> str:
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return ""
        value = value.squeeze()
    text = "" if value is None else str(value).strip()
    return "" if text.lower() in {"nan", "none", "[]"} else text


def mat_vector(model, field: str) -> list[str]:
    return [normalize_mat_value(v) for v in np.atleast_1d(getattr(model, field))]


def find_exchange_rxns(model: dict[str, object]) -> set[str]:
    s_csc = model["S"].tocsc()
    return {rxn for j, rxn in enumerate(model["rxns"]) if rxn.startswith("EX_") and s_csc[:, j].nnz == 1}


def load_model(path: Path) -> dict[str, object]:
    model = sio.loadmat(path, squeeze_me=True, struct_as_record=False)["iCow"]
    rxns = mat_vector(model, "rxns")
    data = {
        "rxns": rxns,
        "rxn_names": mat_vector(model, "rxnNames"),
        "mets": mat_vector(model, "mets"),
        "met_names": mat_vector(model, "metNames"),
        "S": model.S.tocsr(),
        "lb": np.asarray(model.lb, dtype=float).ravel(),
        "ub": np.asarray(model.ub, dtype=float).ravel(),
        "c": np.asarray(model.c, dtype=float).ravel(),
        "b": np.asarray(model.b, dtype=float).ravel(),
        "rxn_index": {rxn: i for i, rxn in enumerate(rxns)},
    }
    data["exchange_rxn_ids"] = find_exchange_rxns(data)
    return data


def rxn_info(model: dict[str, object], rxn_id: str) -> dict[str, object]:
    idx = model["rxn_index"].get(rxn_id)
    if idx is None:
        return {"rxn_id": rxn_id, "rxn_index": None, "rxn_name": "", "exists_in_model": False, "model_lb": None, "model_ub": None, "is_exchange": rxn_id.startswith("EX_")}
    return {"rxn_id": rxn_id, "rxn_index": idx + 1, "rxn_name": model["rxn_names"][idx], "exists_in_model": True, "model_lb": float(model["lb"][idx]), "model_ub": float(model["ub"][idx]), "is_exchange": rxn_id in model["exchange_rxn_ids"]}


def split_semicolon(value: object) -> list[str]:
    if pd.isna(value) or not str(value).strip():
        return []
    return [part.strip() for part in str(value).split(";") if part.strip()]


def medium_rows(medium_id: str, rxn_ids: Iterable[str], role: str, rationale: str) -> list[dict[str, object]]:
    rows = []
    for rxn_id in dict.fromkeys(rxn_ids):
        rows.append({"medium_id": medium_id, "exchange_rxn_id": rxn_id, "component_role": role, "lower_bound": -1.0 if rxn_id in TRACE_UPTAKE else -20.0, "upper_bound": 50.0, "rationale": rationale})
    return rows


def build_media() -> pd.DataFrame:
    rows = []
    generic = [*BASIC_EXCHANGES, "EX_glc_D_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES, "EX_arachd_e", *LIPID_EXCHANGES]
    rows += medium_rows("global_viability_medium", generic, "global_input", "Generic medium for required global tasks.")
    rows += medium_rows("liver_portal_medium", [*BASIC_EXCHANGES, "EX_ppa_e", "EX_lac_L_e", "EX_ala_L_e", "EX_nh4_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES, "EX_hdca_e", "EX_crn_e", "EX_chsterol_e"], "liver_input", "Portal-hepatic medium.")
    rows += medium_rows("liver_urea_medium", [*BASIC_EXCHANGES, "EX_nh4_e", "EX_asp_L_e", *COFACTOR_EXCHANGES], "liver_urea_input", "Urea-cycle medium.")
    rows += medium_rows("liver_propionate_medium", [*BASIC_EXCHANGES, "EX_ppa_e", "EX_nh4_e", *COFACTOR_EXCHANGES], "liver_gng_input", "Propionate gluconeogenesis medium; no glucose uptake.")
    rows += medium_rows("liver_lactate_medium", [*BASIC_EXCHANGES, "EX_lac_L_e", "EX_nh4_e", *COFACTOR_EXCHANGES], "liver_gng_input", "Lactate gluconeogenesis medium; no glucose uptake.")
    rows += medium_rows("liver_alanine_medium", [*BASIC_EXCHANGES, "EX_ala_L_e", *COFACTOR_EXCHANGES], "liver_gng_input", "Alanine gluconeogenesis medium; no glucose uptake.")
    rows += medium_rows("fao_medium", [*BASIC_EXCHANGES, "EX_hdca_e", "EX_crn_e", *COFACTOR_EXCHANGES], "fatty_acid_input", "Palmitate/carnitine fatty-acid oxidation medium.")
    rows += medium_rows("muscle_medium", [*BASIC_EXCHANGES, "EX_glc_D_e", "EX_lac_L_e", "EX_hdca_e", "EX_crn_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "muscle_input", "Muscle energy medium.")
    rows += medium_rows("adipose_medium", [*BASIC_EXCHANGES, "EX_ac_e", "EX_glc_D_e", "EX_lac_L_e", "EX_glyc_e", "EX_hdca_e", "EX_crn_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "adipose_input", "Adipose lipogenesis/lipid handling medium.")
    rows += medium_rows("immune_medium", [*BASIC_EXCHANGES, "EX_glc_D_e", "EX_gln_L_e", "EX_arg_L_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "immune_input", "Immune-cell energy and arginine medium.")
    rows += medium_rows("forestomach_medium", [*BASIC_EXCHANGES, "EX_ac_e", "EX_ppa_e", "EX_but_e", "EX_bhb_e", "EX_acac_e", *COFACTOR_EXCHANGES], "forestomach_input", "Ruminant forestomach VFA medium.")
    rows += medium_rows("intestinal_medium", [*BASIC_EXCHANGES, "EX_glc_D_e", "EX_gln_L_e", "EX_glu_L_e", "EX_pro_L_e", "EX_but_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "intestinal_input", "Intestinal substrate medium.")
    rows += medium_rows("kidney_medium", [*BASIC_EXCHANGES, "EX_lac_L_e", "EX_gln_L_e", "EX_ala_L_e", "EX_bhb_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "kidney_input", "Renal gluconeogenesis/ammoniagenesis medium.")
    rows += medium_rows("uterus_medium", [*BASIC_EXCHANGES, "EX_arachd_e", "EX_glc_D_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "uterus_input", "Uterine prostaglandin medium.")
    rows += medium_rows("pregnancy_medium", [*BASIC_EXCHANGES, "EX_glc_D_e", "EX_sbt_D_e", "EX_chsterol_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "pregnancy_input", "Placenta/conceptus/embryo medium.")
    rows += medium_rows("steroid_medium", [*BASIC_EXCHANGES, "EX_chsterol_e", "EX_glc_D_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "steroid_input", "Steroidogenesis medium.")
    rows += medium_rows("brain_medium", [*BASIC_EXCHANGES, "EX_glc_D_e", "EX_bhb_e", "EX_acac_e", "EX_gln_L_e", "EX_glu_L_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "brain_input", "Brain/neuroendocrine energy medium.")
    rows += medium_rows("lung_medium", [*BASIC_EXCHANGES, "EX_chol_e", "EX_hdca_e", "EX_arachd_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "lung_input", "Lung surfactant/phospholipid medium.")
    rows += medium_rows("negative_minimal_medium", [*BASIC_EXCHANGES, "EX_glc_D_e", *ALL_AA_EXCHANGES, *COFACTOR_EXCHANGES], "negative_control_input", "Minimal medium for negative tasks; excludes the forbidden product substrate.")
    return pd.DataFrame(rows).drop_duplicates(["medium_id", "exchange_rxn_id"])


def task(task_id, name, layer, tissue, medium, target, required=None, anchors=None, rationale="", expected="pass", threshold=1e-6, task_class="required"):
    required = required or []
    anchors = anchors or []
    if expected == "pass" and threshold == 1e-6 and (target == "biomass" or target.startswith("EX_")):
        threshold = 1e-3
    return {"task_id": task_id, "task_name": name, "layer": layer, "tissue": tissue, "medium_id": medium, "protection_level": "negative_required" if expected == "fail" else "hard_protect", "task_class": task_class, "target_rxn_id": target, "target_direction": "secretion" if target.startswith("EX_") else "positive_flux", "target_threshold": threshold, "required_input_rxns": ";".join(required), "anchor_rxns": ";".join(anchors), "expected_outcome": expected, "use_in_chunk6_default_core": expected == "pass", "rationale": rationale, "source": "deep-research-report (4).md; PROJECT.md"}


def tissue_tokens(tissue_class: str, tissue_name: str) -> set[str]:
    text = f"{tissue_class} {tissue_name}".lower()
    return {tok for tok in re.split(r"[^a-z0-9]+", text) if tok} | {text.replace(" ", "_")}


def primary_fastcc_medium(tissue_class: str, tissue_name: str) -> str:
    toks = tissue_tokens(tissue_class, tissue_name)
    if "liver" in toks: return "liver_portal_medium"
    if "rumen" in toks or "ruminal" in toks: return "forestomach_medium"
    if any(x in toks for x in ["ileum", "jejunum", "duodenum", "colon", "small", "intestine", "ileocecal"]): return "intestinal_medium"
    if "kidney" in toks: return "kidney_medium"
    if "muscle" in toks: return "muscle_medium"
    if "adipose" in toks or "fat" in toks: return "adipose_medium"
    if any(x in toks for x in ["blood", "macrophage", "monocytes", "leukocyte", "lymph", "spleen", "pbmc", "tonsil"]): return "immune_medium"
    if any(x in toks for x in ["uterus", "uterine", "cervix", "oviduct"]): return "uterus_medium"
    if any(x in toks for x in ["ovary", "oocyte", "granulosa", "testis", "adrenal", "corpus"]): return "steroid_medium"
    if any(x in toks for x in ["placenta", "conceptus", "embryo", "chorion", "extra"]): return "pregnancy_medium"
    if any(x in toks for x in ["brain", "cortex", "hypothalamus", "pituitary", "frontal", "parietal"]): return "brain_medium"
    if "lung" in toks: return "lung_medium"
    return "global_viability_medium"


def build_tasks(tissue_class: str, tissue_name: str) -> pd.DataFrame:
    toks = tissue_tokens(tissue_class, tissue_name)
    tissue_label = f"{tissue_class}/{tissue_name}"
    tasks = [
        task("GLOBAL_ATPM", "Aerobic ATP maintenance", "global", "ALL", "global_viability_medium", "ATPM", threshold=1.07, anchors=["ATPM"], rationale="Hard global ATP maintenance."),
        task("GLOBAL_BIOMASS", "Biomass/precursor synthesis", "global", "ALL", "global_viability_medium", "biomass", anchors=["biomass"], rationale="Hard biomass/precursor/protein synthesis requirement."),
        task("GLOBAL_EAA_BIOMASS", "Essential amino-acid uptake supports biomass", "global", "ALL", "global_viability_medium", "biomass", required=ESSENTIAL_AA_EXCHANGES, anchors=["biomass", *ESSENTIAL_AA_EXCHANGES], rationale="Animals require essential amino-acid uptake."),
        task("GLOBAL_GTP_REPHOS", "GTP maintenance", "global", "ALL", "global_viability_medium", "NTP3", anchors=["NTP3"], rationale="Expanded global nucleotide maintenance."),
        task("GLOBAL_CTP_REPHOS", "CTP maintenance", "global", "ALL", "global_viability_medium", "NTP5", anchors=["NTP5"], rationale="Expanded global nucleotide maintenance."),
        task("GLOBAL_UTP_REPHOS", "UTP maintenance", "global", "ALL", "global_viability_medium", "NTP7", anchors=["NTP7"], rationale="Expanded global nucleotide maintenance."),
        task("GLOBAL_DTTP_REPHOS", "dTTP maintenance", "global", "ALL", "global_viability_medium", "NTP9", anchors=["NTP9"], rationale="Expanded global nucleotide maintenance."),
        task("GLOBAL_OXPHOS", "Mitochondrial respiratory-chain continuity", "global", "ALL", "global_viability_medium", "CYOOm3i", anchors=["CYOOm3i"], rationale="Global OXPHOS/TCA plausibility."),
        task("GLOBAL_PPP_G6PDH", "PPP NADPH support G6PDH", "global", "ALL", "global_viability_medium", "G6PDH2r", anchors=["G6PDH2r"], rationale="PPP/NADPH support."),
        task("GLOBAL_PPP_GND", "PPP oxidative decarboxylation", "global", "ALL", "global_viability_medium", "GND", anchors=["GND"], rationale="PPP/NADPH and ribose precursor support."),
        task("GLOBAL_PCHOL_SYNTH", "Phosphatidylcholine synthesis", "global", "ALL", "global_viability_medium", "CEPTC", anchors=["CHOLK", "CHLPCTD", "CEPTC"], rationale="Membrane phosphatidylcholine synthesis."),
    ]
    if "liver" in toks:
        tasks += [
            task("LIV_UREA", "Hepatic ammonia detoxification / urea cycle", "tissue", tissue_label, "liver_urea_medium", "EX_urea_e", ["EX_nh4_e", "EX_hco3_e", "EX_asp_L_e"], ["CBPSam", "OCBTm", "CITRtm", "ORNt4m", "ARGSS", "ARGSL", "ARGN", "UREAt"], "Liver urea-cycle task."),
            task("LIV_GNG_PPA", "Propionate-driven gluconeogenesis", "tissue", tissue_label, "liver_propionate_medium", "EX_glc_D_e", ["EX_ppa_e"], ["ACS2", "PPCOACm", "MMEm", "MMMm", "PCm", "PEPCKm", "FBP", "G6PPer"], "Ruminant liver propionate to glucose."),
            task("LIV_GNG_LAC", "Lactate gluconeogenesis", "tissue", tissue_label, "liver_lactate_medium", "EX_glc_D_e", ["EX_lac_L_e"], ["LDH_L", "PCm", "PEPCKm", "FBP", "G6PPer"], "Liver lactate gluconeogenesis."),
            task("LIV_GNG_ALA", "Alanine gluconeogenesis", "tissue", tissue_label, "liver_alanine_medium", "EX_glc_D_e", ["EX_ala_L_e"], ["ALATA_L", "PCm", "PEPCKm", "FBP", "G6PPer"], "Liver alanine gluconeogenesis."),
            task("LIV_FAO_HDCA", "Palmitate beta-oxidation", "tissue", tissue_label, "fao_medium", "ATPM", ["EX_hdca_e", "EX_crn_e"], ["FACOAL160i", "C160CPT1", "FAOXC160", "ATPM"], "Liver fatty-acid oxidation."),
            task("LIV_KETOGENESIS_ACAC", "Ketogenesis to acetoacetate", "tissue", tissue_label, "fao_medium", "EX_acac_e", ["EX_hdca_e"], ["ACACT1rm", "HMGCOASim", "HMGLm", "ACACt2m"], "Liver ketogenesis challenge now required."),
            task("LIV_GLYCOGEN_SYNTH", "Glycogen synthesis", "tissue", tissue_label, "liver_portal_medium", "GLGNS1", anchors=["GGNG", "GLGNS1"], rationale="Liver glycogen synthesis."),
            task("LIV_BILE_CHOLATE", "Bile/cholate export", "tissue", tissue_label, "liver_portal_medium", "EX_cholate_e", anchors=["CHOLATEt3", "BAAT1x", "EX_cholate_e"], rationale="Liver bile-acid/cholate task."),
        ]
    if "muscle" in toks:
        tasks += [
            task("MUS_LACTATE_EXPORT", "Glycolytic lactate export", "tissue", tissue_label, "muscle_medium", "EX_lac_L_e", ["EX_glc_D_e"], ["LDH_L"], "Muscle glycolytic ATP/lactate task."),
            task("MUS_GLYCOGEN_SYNTH", "Glycogen synthesis", "tissue", tissue_label, "muscle_medium", "GLGNS1", anchors=["GGNG", "GLGNS1"], rationale="Muscle glycogen synthesis."),
            task("MUS_GLYCOGEN_MOB", "Glycogen mobilisation", "tissue", tissue_label, "muscle_medium", "GLPASE1", anchors=["GLPASE1", "GLPASE2"], rationale="Muscle glycogen mobilisation."),
            task("MUS_FAO_HDCA", "Muscle fatty-acid oxidation", "tissue", tissue_label, "fao_medium", "ATPM", ["EX_hdca_e", "EX_crn_e"], ["FACOAL160i", "C160CPT1", "FAOXC160", "ATPM"], "Muscle fatty-acid oxidation."),
        ]
    if "adipose" in toks or "fat" in toks:
        tasks += [
            task("ADI_TAG_SYNTH", "TAG synthesis", "tissue", tissue_label, "adipose_medium", "DGAT", ["EX_ac_e"], ["DGAT"], "Adipose TAG synthesis/lipogenesis."),
            task("ADI_TAG_EXPORT", "TAG handling/export", "tissue", tissue_label, "adipose_medium", "EX_tag_hs_e", ["EX_ac_e"], ["DGAT", "TAGt", "EX_tag_hs_e"], "Adipose lipid handling."),
            task("ADI_GLYCEROL_RELEASE", "Glycerol release", "tissue", tissue_label, "adipose_medium", "EX_glyc_e", ["EX_glc_D_e"], ["G3PD1", "G3PT", "EX_glyc_e"], "Adipose glycerol handling."),
        ]
    immune = any(x in toks for x in ["blood", "macrophage", "monocytes", "leukocyte", "lymph", "spleen", "pbmc", "tonsil"])
    if immune:
        tasks += [
            task("IMM_LACTATE_EXPORT", "Immune glycolytic lactate export", "tissue", tissue_label, "immune_medium", "EX_lac_L_e", ["EX_glc_D_e"], ["LDH_L"], "Immune glycolytic task."),
            task("IMM_ARG_GLN_BIOMASS", "Arginine/glutamine supported biomass", "tissue", tissue_label, "immune_medium", "biomass", ["EX_arg_L_e", "EX_gln_L_e"], ["biomass"], "Immune arginine/glutamine support."),
        ]
    if "macrophage" in toks or "monocytes" in toks:
        tasks += [
            task("MAC_NO", "Arginine to nitric oxide", "tissue", tissue_label, "immune_medium", "EX_no_e", ["EX_arg_L_e"], ["NOS1", "NOS2", "EX_no_e"], "Macrophage NO/citrulline task."),
            task("MAC_CITR", "Arginine to citrulline", "tissue", tissue_label, "immune_medium", "EX_citr_L_e", ["EX_arg_L_e"], ["NOS1", "NOS2", "EX_citr_L_e"], "Macrophage citrulline task."),
            task("MAC_ORN_POLYAMINE", "Arginine/ornithine repair metabolism", "tissue", tissue_label, "immune_medium", "ORNDC", ["EX_arg_L_e"], ["ARGN", "ORNDC"], "Macrophage ornithine/polyamine task."),
        ]
    if "rumen" in toks or "ruminal" in toks:
        tasks += [
            task("RUM_ACETATE_ATP", "Rumen epithelial acetate oxidation", "tissue", tissue_label, "forestomach_medium", "ATPM", ["EX_ac_e"], ["ACSm", "CSm", "ATPM"], "Host metabolism of absorbed acetate."),
            task("RUM_BUT_BHB", "Butyrate ketogenesis to BHB", "tissue", tissue_label, "forestomach_medium", "EX_bhb_e", ["EX_but_e"], ["BUTt2r", "BDHm", "BHBt", "EX_bhb_e"], "Forestomach butyrate to BHB."),
            task("RUM_BUT_ACAC", "Butyrate ketogenesis to acetoacetate", "tissue", tissue_label, "forestomach_medium", "EX_acac_e", ["EX_but_e"], ["BUTt2r", "ACACT1rm", "HMGLm", "EX_acac_e"], "Forestomach butyrate to acetoacetate."),
            task("NEG_HOST_FERMENTATION_ACETATE", "Host cellulose fermentation to acetate should fail", "negative", tissue_label, "negative_minimal_medium", "EX_ac_e", ["EX_cellulose_e"], expected="fail", rationale="Host tissues must not ferment cellulose to acetate."),
        ]
    if any(x in toks for x in ["ileum", "jejunum", "duodenum", "colon", "small", "intestine", "ileocecal"]):
        tasks += [
            task("INT_GLN_ATP", "Intestinal glutamine oxidation support", "tissue", tissue_label, "intestinal_medium", "ATPM", ["EX_gln_L_e"], ["ATPM"], "Enterocyte glutamine oxidation support."),
            task("INT_CITR", "Intestinal citrulline synthesis", "tissue", tissue_label, "intestinal_medium", "EX_citr_L_e", ["EX_gln_L_e"], ["OCBT", "OCBTm", "EX_citr_L_e"], "Intestinal citrulline production."),
        ]
    if "colon" in toks or "caecum" in toks:
        tasks.append(task("COL_BUT_ATP", "Colonocyte butyrate oxidation", "tissue", tissue_label, "intestinal_medium", "ATPM", ["EX_but_e"], ["BUTt2r", "ATPM"], "Colon/hindgut butyrate oxidation."))
    if "kidney" in toks:
        tasks += [
            task("KID_NH4", "Renal ammoniagenesis", "tissue", tissue_label, "kidney_medium", "EX_nh4_e", ["EX_gln_L_e"], ["EX_nh4_e"], "Kidney glutamine ammoniagenesis."),
            task("KID_GNG_LAC", "Renal lactate gluconeogenesis", "tissue", tissue_label, "kidney_medium", "EX_glc_D_e", ["EX_lac_L_e"], ["LDH_L", "PCm", "PEPCKm"], "Renal gluconeogenesis."),
            task("KID_BHB_ATP", "Renal ketone utilisation", "tissue", tissue_label, "kidney_medium", "ATPM", ["EX_bhb_e"], ["BDH", "BDHm", "ATPM"], "Kidney ketone use."),
        ]
    if "heart" in toks:
        tasks += [
            task("HEART_FAO", "Heart fatty-acid oxidation", "tissue", tissue_label, "fao_medium", "ATPM", ["EX_hdca_e", "EX_crn_e"], ["FAOXC160", "ATPM"], "Heart FAO."),
            task("HEART_BHB_ATP", "Heart ketone utilisation", "tissue", tissue_label, "fao_medium", "ATPM", ["EX_bhb_e"], ["BDH", "BDHm", "ATPM"], "Heart ketone use."),
        ]
    if any(x in toks for x in ["uterus", "uterine", "cervix", "oviduct"]):
        tasks += [
            task("UTE_PGE2", "Prostaglandin E2 production/export", "tissue", tissue_label, "uterus_medium", "EX_prostge2_e", ["EX_arachd_e"], ["PGS", "PGSr", "PGESr", "PROSTGE2t", "EX_prostge2_e"], "Uterine/endometrial prostaglandin task."),
            task("UTE_PGF2", "Prostaglandin F2alpha production/export", "tissue", tissue_label, "uterus_medium", "EX_prostgf2_e", ["EX_arachd_e"], ["PGS", "PGSr", "PROSTGF2t", "EX_prostgf2_e"], "Uterine/endometrial prostaglandin task."),
        ]
    if any(x in toks for x in ["ovary", "oocyte", "granulosa"]):
        tasks += [
            task("OVR_ESTRADIOL", "Ovarian estradiol production", "tissue", tissue_label, "steroid_medium", "EX_estradiol_e", ["EX_chsterol_e"], ["EX_estradiol_e"], "Ovarian steroidogenesis."),
        ]
    if "corpus" in toks:
        tasks.append(task("CL_PROGESTERONE", "Corpus luteum progesterone production", "tissue", tissue_label, "steroid_medium", "EX_prgstrn_e", ["EX_chsterol_e"], ["EX_prgstrn_e"], "Corpus luteum progesterone task."))
    if "testis" in toks:
        tasks.append(task("TES_TESTOSTERONE", "Testis testosterone production", "tissue", tissue_label, "steroid_medium", "EX_tststerone_e", ["EX_chsterol_e"], ["EX_tststerone_e"], "Testis steroidogenesis."))
    if "adrenal" in toks:
        tasks += [
            task("ADR_CORTISOL", "Adrenal cortisol production", "tissue", tissue_label, "steroid_medium", "EX_crtsl_e", ["EX_chsterol_e"], ["EX_crtsl_e"], "Adrenal steroidogenesis."),
            task("ADR_ALDOSTERONE", "Adrenal aldosterone production", "tissue", tissue_label, "steroid_medium", "EX_aldstrn_e", ["EX_chsterol_e"], ["EX_aldstrn_e"], "Adrenal steroidogenesis."),
        ]
    if any(x in toks for x in ["placenta", "conceptus", "embryo", "chorion", "extra"]):
        tasks += [
            task("PREG_FRUCTOSE", "Pregnancy/conceptus fructose production", "tissue", tissue_label, "pregnancy_medium", "EX_fru_e", ["EX_glc_D_e"], ["SBTD_D2", "FRUt1r", "EX_fru_e"], "Ruminant conceptus/placenta fructose task."),
            task("PREG_STEROID", "Pregnancy steroid support", "tissue", tissue_label, "pregnancy_medium", "EX_prgstrn_e", ["EX_chsterol_e"], ["EX_prgstrn_e"], "Pregnancy steroid task."),
        ]
    if any(x in toks for x in ["brain", "cortex", "hypothalamus", "pituitary", "frontal", "parietal"]):
        tasks += [
            task("BRAIN_GLC_ATP", "Brain glucose oxidation support", "tissue", tissue_label, "brain_medium", "ATPM", ["EX_glc_D_e"], ["ATPM"], "Brain glucose energy task."),
            task("BRAIN_BHB_ATP", "Brain ketone utilisation", "tissue", tissue_label, "brain_medium", "ATPM", ["EX_bhb_e"], ["BDH", "BDHm", "ATPM"], "Brain ketone use task."),
        ]
    if "lung" in toks:
        tasks.append(task("LUNG_PCHOL_EXPORT", "Lung surfactant phosphatidylcholine support", "tissue", tissue_label, "lung_medium", "EX_pchol_hs_e", ["EX_chol_e", "EX_hdca_e"], ["CHOLK", "CHLPCTD", "CEPTC", "EX_pchol_hs_e"], "Lung surfactant phosphatidylcholine task."))
    if any(x in toks for x in ["skin", "ear"]):
        tasks.append(task("SKIN_PCHOL_LIPID", "Skin epithelial lipid/phosphatidylcholine support", "tissue", tissue_label, "global_viability_medium", "EX_pchol_hs_e", ["EX_chol_e", "EX_hdca_e"], ["CHOLK", "CHLPCTD", "CEPTC", "EX_pchol_hs_e"], "Skin barrier lipid support."))
    if "mammary" not in toks and "milk" not in toks:
        tasks.append(task("NEG_NONMAMMARY_LACTOSE", "Non-mammary lactose secretion should fail", "negative", tissue_label, "negative_minimal_medium", "EX_lcts_e", expected="fail", rationale="Prevent spurious milk/lactose task in non-mammary tissues."))
    if "liver" not in toks:
        tasks.append(task("NEG_EXTRAHEPATIC_BILE", "Extrahepatic cholate secretion should fail", "negative", tissue_label, "negative_minimal_medium", "EX_cholate_e", expected="fail", rationale="Prevent spurious bile-acid synthesis outside liver."))
    tasks.append(task("NEG_METHANOGENESIS", "Host methanogenesis should fail", "negative", tissue_label, "negative_minimal_medium", "EX_ch4_e", expected="fail", rationale="Methane production is microbial/archaeal, not host tissue."))
    return pd.DataFrame(tasks)


def build_resolution(model, media, tasks):
    rows = []
    for rxn_id in sorted(set(media["exchange_rxn_id"])):
        info = rxn_info(model, rxn_id)
        info.update({"identifier_type": "exchange_rxn", "source_context": "media", "source_ids": ";".join(sorted(media.loc[media.exchange_rxn_id.eq(rxn_id), "medium_id"].unique()))})
        rows.append(info)
    for _, task_row in tasks.iterrows():
        ids = [task_row.target_rxn_id, *split_semicolon(task_row.required_input_rxns), *split_semicolon(task_row.anchor_rxns)]
        for rxn_id in ids:
            info = rxn_info(model, rxn_id)
            info.update({"identifier_type": "rxn", "source_context": "task", "source_ids": task_row.task_id})
            rows.append(info)
    return pd.DataFrame(rows).drop_duplicates(["rxn_id", "source_context", "source_ids"])


def build_protected(model, media, tasks, scores):
    reasons = defaultdict(list)
    for _, row in media.iterrows():
        if row.exchange_rxn_id in model["rxn_index"]:
            reasons[row.exchange_rxn_id].append(("medium", "hard_protect", row.medium_id, "", row.rationale))
    for _, t in tasks[tasks.expected_outcome.eq("pass")].iterrows():
        for rxn_id in dict.fromkeys([t.target_rxn_id, *split_semicolon(t.required_input_rxns), *split_semicolon(t.anchor_rxns)]):
            if rxn_id in model["rxn_index"]:
                reasons[rxn_id].append((t.layer, "hard_protect", t.task_name, t.task_id, t.rationale))
    score_lookup = scores.set_index("rxn_id").to_dict(orient="index")
    rows = []
    for rxn_id, vals in sorted(reasons.items()):
        level = max((v[1] for v in vals), key=lambda x: PROTECTION_RANK.get(x, 0))
        info = rxn_info(model, rxn_id)
        score = score_lookup.get(rxn_id, {})
        rows.append({**info, "effective_protection_level": level, "source_layers": ";".join(sorted({v[0] for v in vals})), "reason_ids": ";".join(sorted({v[2] for v in vals if v[2]})), "task_ids": ";".join(sorted({v[3] for v in vals if v[3]})), "comments": " | ".join(sorted({v[4] for v in vals if v[4]})), "reaction_support_class": score.get("reaction_support_class", "not_scored"), "reaction_support_score": score.get("reaction_support_score", ""), "reaction_median_cpm_gpr_score": score.get("reaction_median_cpm_gpr_score", ""), "parse_status": score.get("parse_status", "not_scored"), "has_gpr": score.get("has_gpr", "")})
    return pd.DataFrame(rows)


def build_core(scores, protected):
    prot = protected.set_index("rxn_id").to_dict(orient="index") if len(protected) else {}
    rows = []
    for _, row in scores.iterrows():
        p = prot.get(row.rxn_id)
        protection = "none" if p is None else p["effective_protection_level"]
        hard = protection == "hard_protect"
        support = row.reaction_support_class
        reasons = []
        if support == "high_confidence": reasons.append("high_confidence_transcript_support")
        if hard: reasons.append("hard_required_task_or_medium")
        if not reasons: reasons.append(f"support_pool_{support}")
        rows.append({"rxn_index": row.rxn_index, "rxn_id": row.rxn_id, "rxn_name": row.rxn_name, "reaction_support_class": support, "reaction_support_score": row.reaction_support_score, "reaction_median_cpm_gpr_score": row.reaction_median_cpm_gpr_score, "parse_status": row.parse_status, "has_gpr": row.has_gpr, "effective_protection_level": protection, "chunk6_required_core": bool(support == "high_confidence" or hard), "chunk6_zero_penalty_support": False, "chunk6_validation_only": False, "core_candidate_reasons": ";".join(reasons), "task_ids": "" if p is None else p.get("task_ids", "")})
    return pd.DataFrame(rows)



def main() -> None:
    args = parse_args()
    root = Path(args.project_root).resolve(); prefix = args.output_prefix or slugify(args.tissue_name)
    model_path = root / args.model; scores_path = root / args.reaction_scores; expr_path = root / args.expression
    out = Path(args.output_dir) if args.output_dir else root / "results" / f"chunk5_required_tasks_{datetime.now().strftime('%Y%m%d_%H%M')}_{prefix}"
    if not out.is_absolute(): out = root / out
    out.mkdir(parents=True, exist_ok=True)
    model = load_model(model_path); scores = pd.read_csv(scores_path, sep="\t")
    media0 = build_media(); tasks = build_tasks(args.tissue_class, args.tissue_name)
    fastcc_medium = primary_fastcc_medium(args.tissue_class, args.tissue_name)
    resolution = build_resolution(model, media0, tasks)
    missing = resolution[~resolution.exists_in_model]
    media = media0[media0.exchange_rxn_id.isin(model["rxn_index"].keys())].copy()
    media_info = pd.DataFrame([rxn_info(model, r) for r in sorted(media.exchange_rxn_id.unique())])
    media = media.merge(media_info, left_on="exchange_rxn_id", right_on="rxn_id", how="left").drop(columns=["rxn_id"])
    protected = build_protected(model, media, tasks, scores)
    core = build_core(scores, protected)
    media.to_csv(out / f"{prefix}_media_components.tsv", sep="\t", index=False)
    tasks.to_csv(out / f"{prefix}_task_definitions.tsv", sep="\t", index=False)
    protected.to_csv(out / f"{prefix}_protected_reactions.tsv", sep="\t", index=False)
    core.to_csv(out / f"{prefix}_core_reaction_candidates.tsv", sep="\t", index=False)
    resolution.to_csv(out / f"{prefix}_identifier_resolution.tsv", sep="\t", index=False)

    summary = {"output_prefix": prefix, "tissue_class":args.tissue_class, "tissue_name":args.tissue_name,
               "fastcc_medium":fastcc_medium,"missing_identifiers":missing.to_dict(orient="records")}
    (out / f"chunk5_{prefix}_required_task_summary.json").write_text(json.dumps(summary,indent=2)+"\n")

if __name__=="__main__":
    main()
