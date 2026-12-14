#!/usr/bin/env python3
"""Create tissue-specific expression and reaction scores for eligible cGTEx groups."""
import argparse
from pathlib import Path
import re
import subprocess
import sys
import pandas as pd


def slugify(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "_", str(value)).strip("_").lower()
    return slug or "tissue"

def parse_bool(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series.fillna(False)
    return series.astype(str).str.lower().isin(["true", "1", "yes"])

def parse_number(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series.astype(str).str.replace(",", "", regex=False).str.replace("%", "", regex=False), errors="coerce")

def build_tissue_tables(qc_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    qc = pd.read_csv(qc_path, sep="\t")
    required = ["Sample", "Tissue_class", "Tissue_name", "pass_default_qc", "Clean reads", "Mapping rate", "detected_genes"]
    missing = [col for col in required if col not in qc.columns]
    if missing:
        raise RuntimeError("QC table missing columns: " + ", ".join(missing))
    qc = qc.copy()
    qc["pass_default_qc_bool"] = parse_bool(qc["pass_default_qc"])
    qc["clean_reads_num"] = parse_number(qc["Clean reads"])
    qc["mapping_rate_num"] = parse_number(qc["Mapping rate"])
    qc.loc[qc["mapping_rate_num"] > 1.5, "mapping_rate_num"] = qc.loc[qc["mapping_rate_num"] > 1.5, "mapping_rate_num"] / 100.0
    qc["detected_genes_num"] = parse_number(qc["detected_genes"])
    grouped = qc.groupby(["Tissue_class", "Tissue_name"], dropna=False).agg(
        all_samples=("Sample", "nunique"),
        default_qc_samples=("pass_default_qc_bool", "sum"),
        median_clean_reads=("clean_reads_num", "median"),
        median_mapping_rate=("mapping_rate_num", "median"),
        median_detected_genes=("detected_genes_num", "median"),
    ).reset_index()
    grouped["default_qc_samples"] = grouped["default_qc_samples"].astype(int)
    grouped["passes_atlas_qc"] = (
        (grouped["default_qc_samples"] >= 10)
        & (grouped["median_clean_reads"] >= 10_000_000)
        & (grouped["median_mapping_rate"] >= 0.6)
        & (grouped["median_detected_genes"] >= 10_000)
    )
    grouped["qc_failure_reasons"] = ""
    grouped.loc[grouped["default_qc_samples"] < 10, "qc_failure_reasons"] += ";default_qc_samples_lt_10"
    grouped.loc[grouped["median_clean_reads"] < 10_000_000, "qc_failure_reasons"] += ";median_clean_reads_lt_10M"
    grouped.loc[grouped["median_mapping_rate"] < 0.6, "qc_failure_reasons"] += ";median_mapping_lt_0.6"
    grouped.loc[grouped["median_detected_genes"] < 10_000, "qc_failure_reasons"] += ";median_detected_genes_lt_10k"
    grouped["qc_failure_reasons"] = grouped["qc_failure_reasons"].str.strip(";")
    grouped = grouped.sort_values(["passes_atlas_qc", "default_qc_samples", "Tissue_class", "Tissue_name"], ascending=[False, False, True, True]).reset_index(drop=True)

    base_prefixes = grouped["Tissue_name"].map(slugify)
    duplicate_prefixes = set(base_prefixes[base_prefixes.duplicated(keep=False)])
    prefixes = []
    for _, row in grouped.iterrows():
        base = slugify(row["Tissue_name"])
        if base in duplicate_prefixes:
            base = slugify(f"{row['Tissue_class']}_{row['Tissue_name']}")
        prefixes.append(base)
    grouped["output_prefix"] = prefixes
    usable = grouped[grouped["passes_atlas_qc"]].copy().reset_index(drop=True)
    flagged = grouped[(grouped["default_qc_samples"] >= 10) & ~grouped["passes_atlas_qc"]].copy().reset_index(drop=True)
    return usable, flagged
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root",required=True,type=Path,help="Working directory containing iCowV25.mat and cGTEx inputs")
    parser.add_argument("--prefix",help="Process one eligible tissue by output prefix")
    parser.add_argument("--list",action="store_true",help="Only write the tissue eligibility tables")
    a=parser.parse_args()
    root=a.project_root.resolve()
    scripts=Path(__file__).resolve().parent
    usable,flagged=build_tissue_tables(root/"qc/sample_alignment_qc.tsv")
    (root/"expression").mkdir(exist_ok=True)
    usable.to_csv(root/"expression/eligible.tsv",sep="\t",index=False)
    flagged.to_csv(root/"expression/flagged.tsv",sep="\t",index=False)
    if a.prefix:
        usable=usable[usable.output_prefix==a.prefix]
        if usable.empty:
            parser.error("Unknown or ineligible tissue prefix")
    if a.list:
        return
    for row in usable.itertuples(index=False):
        folder=Path("expression")/row.output_prefix
        subprocess.run(["Rscript",str(scripts/"chunk3_tissue_expression_summary.R"),"--project-root",str(root),
            "--tissue-class",row.Tissue_class,"--tissue-name",row.Tissue_name,"--output-dir",str(folder),
            "--output-prefix",row.output_prefix,"--detection-cpm","0.1","--high-cpm","2","--high-prevalence","0.75",
            "--absent-prevalence","0.2"],check=True)
        subprocess.run([sys.executable,str(scripts/"chunk4_tissue_reaction_scoring.py"),"--project-root",str(root),
            "--expression",str(folder/(row.output_prefix+"_icow_gene_expression_collapsed.tsv")),"--tissue",row.Tissue_name,
            "--output-prefix",row.output_prefix,"--output-dir",str(folder)],check=True)

        subprocess.run([sys.executable,str(scripts/"prepare_task_panel.py"),"--project-root",str(root),
            "--expression",str(folder/(row.output_prefix+"_icow_gene_expression_collapsed.tsv")),
            "--reaction-scores",str(folder/(row.output_prefix+"_reaction_expression_scores.tsv")),
            "--tissue-class",row.Tissue_class,"--tissue-name",row.Tissue_name,
            "--output-prefix",row.output_prefix,"--output-dir",str(folder)],check=True)

if __name__=="__main__":
    main()
