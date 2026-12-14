#!/usr/bin/env python3
"""Chunk 1 sample alignment and QC audit for cGTEx/iCow inputs."""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime
from pathlib import Path
from typing import Iterable

import pandas as pd


DEFAULT_COUNT = "cGTEx/CountData/Count.8742samples_27607genes.txt"
DEFAULT_METADATA = "cGTEx/Metadata_FarmGTEx_cattle_V0.xlsx"

HARD_CLEAN_READS = 500_000
HARD_MAPPING_RATE = 0.60
DEFAULT_CLEAN_READS = 10_000_000
DEFAULT_MAPPING_RATE = 0.70
SALVAGE_CLEAN_READS = 5_000_000
SALVAGE_MAPPING_RATE = 0.60
MIN_TISSUE_DEFAULT_N = 6
PREFERRED_TISSUE_DEFAULT_N = 10


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create Chunk 1 sample alignment and QC audit outputs."
    )
    parser.add_argument(
        "--project-root",
        default=".",
        help="9_ContextSpecificModels project root. Default: current directory.",
    )
    parser.add_argument(
        "--count-matrix",
        default=DEFAULT_COUNT,
        help=f"Raw count matrix path relative to project root. Default: {DEFAULT_COUNT}",
    )
    parser.add_argument(
        "--metadata",
        default=DEFAULT_METADATA,
        help=f"FarmGTEx metadata xlsx path relative to project root. Default: {DEFAULT_METADATA}",
    )
    parser.add_argument(
        "--output-dir",
        default=None,
        help="Output directory. Default: results/chunk1_sample_qc_<timestamp>.",
    )
    return parser.parse_args()


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_metadata(path: Path) -> pd.DataFrame:
    metadata = pd.read_excel(path, header=2)
    metadata.columns = [str(col).strip() for col in metadata.columns]
    if "Sample" not in metadata.columns:
        raise ValueError("Metadata file does not contain a 'Sample' column with header=2.")
    metadata["Sample"] = metadata["Sample"].astype(str).str.strip()
    metadata = metadata[metadata["Sample"].notna() & metadata["Sample"].ne("")]

    for col in ["Clean data", "Clean reads", "Mapping rate"]:
        if col in metadata.columns:
            metadata[col] = pd.to_numeric(metadata[col], errors="coerce")

    for col in [
        "Bioproject",
        "Subspecies",
        "breed class",
        "Tissue_name",
        "Tissue_class",
        "Tissue_categories",
        "LibraryLayout",
        "Sex",
        "Age",
    ]:
        if col in metadata.columns:
            metadata[col] = metadata[col].astype("string").fillna("Unknown")
    return metadata


def count_matrix_metrics(path: Path) -> tuple[pd.DataFrame, int]:
    records: list[dict[str, object]] = []
    with path.open("rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if len(header) < 2:
            raise ValueError("Count matrix header has fewer than two columns.")
        gene_count = len(header)
        for line_number, line in enumerate(handle, start=2):
            fields = line.rstrip("\n").split("\t")
            if not fields or fields[0] == "":
                continue
            sample = fields[0].strip()
            values = fields[1:]
            library_size = 0.0
            detected_genes = 0
            for value in values:
                if value == "":
                    count = 0.0
                else:
                    try:
                        count = float(value)
                    except ValueError as exc:
                        raise ValueError(
                            f"Non-numeric count at line {line_number}, sample {sample}"
                        ) from exc
                library_size += count
                if count > 0:
                    detected_genes += 1
            records.append(
                {
                    "Sample": sample,
                    "count_library_size": library_size,
                    "detected_genes": detected_genes,
                    "zero_count_library": library_size <= 0,
                }
            )
    return pd.DataFrame.from_records(records), gene_count


def reason_codes(row: pd.Series) -> str:
    reasons: list[str] = []
    if not row["in_count_matrix"]:
        reasons.append("metadata_only_no_count_row")
    if not row["in_metadata"]:
        reasons.append("count_only_no_metadata")
    if row["zero_count_library"]:
        reasons.append("zero_count_library")

    clean_reads = row.get("Clean reads")
    mapping_rate = row.get("Mapping rate")
    if pd.isna(clean_reads):
        reasons.append("missing_clean_reads")
    elif clean_reads <= HARD_CLEAN_READS:
        reasons.append("clean_reads_le_500k")
    elif clean_reads < DEFAULT_CLEAN_READS:
        reasons.append("clean_reads_500k_to_10M")

    if pd.isna(mapping_rate):
        reasons.append("missing_mapping_rate")
    elif mapping_rate < HARD_MAPPING_RATE:
        reasons.append("mapping_lt_60")
    elif mapping_rate < DEFAULT_MAPPING_RATE:
        reasons.append("mapping_60_to_70")

    if not reasons:
        reasons.append("pass_default_qc")
    return ";".join(reasons)


def summarize_tissues(qc: pd.DataFrame, group_cols: Iterable[str]) -> pd.DataFrame:
    group_cols = list(group_cols)
    rows: list[dict[str, object]] = []
    grouped = qc[qc["in_metadata"]].groupby(group_cols, dropna=False)
    for keys, sub in grouped:
        if not isinstance(keys, tuple):
            keys = (keys,)
        row = dict(zip(group_cols, keys, strict=True))
        row.update(
            {
                "metadata_samples": int(len(sub)),
                "samples_in_count_matrix": int(sub["in_count_matrix"].sum()),
                "default_qc_samples": int(sub["pass_default_qc"].sum()),
                "salvage_tier_samples": int(sub["salvage_tier_qc"].sum()),
                "hard_floor_fail_or_missing": int(
                    sub["fails_hard_floor_or_missing"].sum()
                ),
                "median_clean_reads": sub["Clean reads"].median(),
                "median_mapping_rate": sub["Mapping rate"].median(),
                "median_count_library_size": sub["count_library_size"].median(),
                "median_detected_genes": sub["detected_genes"].median(),
            }
        )
        row["meets_min_default_n_ge_6"] = (
            row["default_qc_samples"] >= MIN_TISSUE_DEFAULT_N
        )
        row["preferred_default_n_ge_10"] = (
            row["default_qc_samples"] >= PREFERRED_TISSUE_DEFAULT_N
        )
        rows.append(row)

    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(
            ["default_qc_samples", "salvage_tier_samples", "metadata_samples"],
            ascending=[False, False, False],
        )
    return out




def main() -> None:
    args = parse_args()
    project_root = Path(args.project_root).resolve()
    count_path = project_root / args.count_matrix
    metadata_path = project_root / args.metadata
    created_at = datetime.now().replace(microsecond=0).isoformat()

    if args.output_dir:
        output_dir = Path(args.output_dir)
        if not output_dir.is_absolute():
            output_dir = project_root / output_dir
    else:
        stamp = datetime.now().strftime("%Y%m%d_%H%M")
        output_dir = project_root / "results" / f"chunk1_sample_qc_{stamp}"
    output_dir.mkdir(parents=True, exist_ok=True)

    metadata = read_metadata(metadata_path)
    count_metrics, gene_count = count_matrix_metrics(count_path)

    metadata_unique = metadata.drop_duplicates("Sample", keep="first")
    count_unique = count_metrics.drop_duplicates("Sample", keep="first")

    qc = count_unique.merge(
        metadata_unique,
        on="Sample",
        how="outer",
        indicator=True,
        validate="one_to_one",
    )
    qc["in_count_matrix"] = qc["_merge"].isin(["left_only", "both"])
    qc["in_metadata"] = qc["_merge"].isin(["right_only", "both"])
    qc = qc.drop(columns=["_merge"])

    qc["count_library_size"] = pd.to_numeric(
        qc["count_library_size"], errors="coerce"
    )
    qc["detected_genes"] = pd.to_numeric(qc["detected_genes"], errors="coerce")
    qc["zero_count_library"] = (
        qc["zero_count_library"].where(qc["zero_count_library"].notna(), False).astype(bool)
    )
    qc["Clean reads"] = pd.to_numeric(qc["Clean reads"], errors="coerce")
    qc["Mapping rate"] = pd.to_numeric(qc["Mapping rate"], errors="coerce")

    qc["pass_original_hard_floor_clean_reads_gt_500k"] = (
        qc["Clean reads"] > HARD_CLEAN_READS
    )
    qc["pass_original_hard_floor_mapping_ge_60"] = (
        qc["Mapping rate"] >= HARD_MAPPING_RATE
    )
    qc["pass_original_hard_floor"] = (
        qc["in_count_matrix"]
        & qc["in_metadata"]
        & ~qc["zero_count_library"]
        & qc["pass_original_hard_floor_clean_reads_gt_500k"]
        & qc["pass_original_hard_floor_mapping_ge_60"]
    )
    qc["pass_default_clean_reads_ge_10M"] = qc["Clean reads"] >= DEFAULT_CLEAN_READS
    qc["pass_default_mapping_ge_70"] = qc["Mapping rate"] >= DEFAULT_MAPPING_RATE
    qc["pass_default_qc"] = (
        qc["pass_original_hard_floor"]
        & qc["pass_default_clean_reads_ge_10M"]
        & qc["pass_default_mapping_ge_70"]
    )
    qc["salvage_tier_qc"] = (
        qc["in_count_matrix"]
        & qc["in_metadata"]
        & ~qc["zero_count_library"]
        & ~qc["pass_default_qc"]
        & (qc["Clean reads"] >= SALVAGE_CLEAN_READS)
        & (qc["Mapping rate"] >= SALVAGE_MAPPING_RATE)
    )
    qc["fails_hard_floor_or_missing"] = ~qc["pass_original_hard_floor"]
    qc["qc_reason"] = qc.apply(reason_codes, axis=1)

    front_cols = [
        "Sample",
        "in_count_matrix",
        "in_metadata",
        "Bioproject",
        "Subspecies",
        "breed class",
        "Tissue_name",
        "Tissue_class",
        "Tissue_categories",
        "Clean data",
        "Clean reads",
        "Mapping rate",
        "LibraryLayout",
        "Sex",
        "Age",
        "count_library_size",
        "detected_genes",
        "zero_count_library",
        "pass_original_hard_floor",
        "pass_default_qc",
        "salvage_tier_qc",
        "fails_hard_floor_or_missing",
        "qc_reason",
    ]
    front_cols = [col for col in front_cols if col in qc.columns]
    qc = qc[front_cols + [col for col in qc.columns if col not in front_cols]]

    tissue_qc = summarize_tissues(qc, ["Tissue_class", "Tissue_name"])
    tissue_category_qc = summarize_tissues(qc, ["Tissue_categories", "Tissue_class"])

    count_only = qc[qc["in_count_matrix"] & ~qc["in_metadata"]]
    metadata_only = qc[~qc["in_count_matrix"] & qc["in_metadata"]]

    count_metrics.to_csv(
        output_dir / "count_matrix_sample_metrics.tsv", sep="\t", index=False
    )
    qc.to_csv(output_dir / "sample_alignment_qc.tsv", sep="\t", index=False)
    count_only.to_csv(output_dir / "count_only_samples.tsv", sep="\t", index=False)
    metadata_only.to_csv(output_dir / "metadata_only_samples.tsv", sep="\t", index=False)
    tissue_qc.to_csv(output_dir / "tissue_qc_summary.tsv", sep="\t", index=False)
    tissue_category_qc.to_csv(
        output_dir / "tissue_category_qc_summary.tsv", sep="\t", index=False
    )

    input_hashes = {
        args.count_matrix: sha256_file(count_path),
        args.metadata: sha256_file(metadata_path),
    }
    # The README uses default relative names because those are the project-standard paths.
    input_hashes.setdefault(DEFAULT_COUNT, input_hashes[args.count_matrix])
    input_hashes.setdefault(DEFAULT_METADATA, input_hashes[args.metadata])

    summary = {
        "created_at": created_at,
        "project_root": str(project_root),
        "inputs": {
            "count_matrix": args.count_matrix,
            "metadata": args.metadata,
        },
        "input_hashes": input_hashes,
        "dimensions": {
            "count_matrix_samples": int(len(count_metrics)),
            "count_matrix_unique_samples": int(count_metrics["Sample"].nunique()),
            "count_matrix_genes": int(gene_count),
            "metadata_rows": int(len(metadata)),
            "metadata_unique_samples": int(metadata["Sample"].nunique()),
            "sample_id_overlap": int(
                len(set(count_metrics["Sample"]).intersection(set(metadata["Sample"])))
            ),
            "count_only_samples": int(len(count_only)),
            "metadata_only_samples": int(len(metadata_only)),
        },
        "qc_thresholds": {
            "original_hard_floor_clean_reads": f">{HARD_CLEAN_READS}",
            "original_hard_floor_mapping_rate": f">={HARD_MAPPING_RATE}",
            "default_clean_reads": f">={DEFAULT_CLEAN_READS}",
            "default_mapping_rate": f">={DEFAULT_MAPPING_RATE}",
            "salvage_clean_reads": f">={SALVAGE_CLEAN_READS}",
            "salvage_mapping_rate": f">={SALVAGE_MAPPING_RATE}",
            "minimum_default_samples_per_tissue": MIN_TISSUE_DEFAULT_N,
            "preferred_default_samples_per_tissue": PREFERRED_TISSUE_DEFAULT_N,
        },
        "qc_counts": {
            "pass_default_qc": int(qc["pass_default_qc"].sum()),
            "salvage_tier_qc": int(qc["salvage_tier_qc"].sum()),
            "fails_hard_floor_or_missing": int(qc["fails_hard_floor_or_missing"].sum()),
            "zero_count_library": int(
                (qc["in_count_matrix"] & qc["zero_count_library"]).sum()
            ),
        },
    }

    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(output_dir)


if __name__ == "__main__":
    main()
