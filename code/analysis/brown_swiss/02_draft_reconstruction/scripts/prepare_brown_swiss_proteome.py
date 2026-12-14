#!/usr/bin/env python3
"""Select one auditable EGAPx protein isoform per Brown Swiss gene.

The output FASTA uses the stable EGAPx locus tag (for example,
``egapxtmp_000001``) as the BLAST identifier.  The original protein ID and
all selection metadata are retained in a TSV audit table.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO
from urllib.parse import unquote


LOCUS_RE = re.compile(r"(egapxtmp_\d+)-P(\d+)")


@dataclass(frozen=True)
class Protein:
    protein_id: str
    locus_tag: str
    isoform_number: int
    description: str
    sequence: str
    header_low_quality: bool


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_fasta(path: Path) -> Iterator[Protein]:
    header: str | None = None
    sequence: list[str] = []

    def make_record(raw_header: str, chunks: list[str]) -> Protein:
        protein_id = raw_header.split(maxsplit=1)[0]
        match = LOCUS_RE.search(protein_id)
        if not match:
            raise ValueError(f"Cannot derive EGAPx locus from FASTA ID: {protein_id}")
        seq = "".join(chunks).replace(" ", "").upper().rstrip("*")
        if not seq:
            raise ValueError(f"Empty protein sequence: {protein_id}")
        if not re.fullmatch(r"[A-Z*.-]+", seq):
            raise ValueError(f"Unexpected character in sequence: {protein_id}")
        return Protein(
            protein_id=protein_id,
            locus_tag=match.group(1),
            isoform_number=int(match.group(2)),
            description=raw_header,
            sequence=seq,
            header_low_quality="LOW QUALITY PROTEIN" in raw_header.upper(),
        )

    with open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield make_record(header, sequence)
                header = line[1:]
                sequence = []
            else:
                if header is None:
                    raise ValueError("Sequence encountered before the first FASTA header")
                sequence.append(line)
    if header is not None:
        yield make_record(header, sequence)


def parse_attributes(raw: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for field in raw.rstrip().split(";"):
        if not field:
            continue
        key, separator, value = field.partition("=")
        if separator:
            attributes[key] = unquote(value)
    return attributes


def parse_gff(path: Path) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:
    genes: dict[str, dict[str, str]] = {}
    proteins: dict[str, dict[str, str]] = {}
    with open_text(path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) != 9 or columns[2] not in {"gene", "mRNA"}:
                continue
            attributes = parse_attributes(columns[8])
            locus = attributes.get("locus_tag", "")
            if columns[2] == "gene" and locus:
                dbxref = attributes.get("Dbxref", "")
                orthologs = [
                    item.split(":", 1)[1]
                    for item in dbxref.split(",")
                    if item.startswith("NCBIOrtholog:")
                ]
                genes[locus] = {
                    "gene_symbol": attributes.get("gene", ""),
                    "gene_biotype": attributes.get("gene_biotype", ""),
                    "ncbi_ortholog": ",".join(orthologs),
                }
            elif columns[2] == "mRNA":
                protein_id = attributes.get("orig_protein_id", attributes.get("protein_id", ""))
                if protein_id:
                    exception = attributes.get("exception", "")
                    note = attributes.get("Note", "")
                    combined = f"{exception} {note}".lower()
                    proteins[protein_id] = {
                        "product": attributes.get("product", ""),
                        "model_evidence": attributes.get("model_evidence", ""),
                        "exception": exception,
                        "note": note,
                        "low_quality_region": str("low-quality sequence region" in combined),
                        "corrected_model": str(
                            "modified to adjust for inferred sequence discrepancies" in combined
                        ),
                        "frameshift_or_stop": str(
                            "frameshift" in combined or "premature stop" in combined
                        ),
                    }
    return genes, proteins


def truth(value: str) -> bool:
    return value == "True"


def selection_key(protein: Protein, metadata: dict[str, str]) -> tuple[int, int, int, int, int, int, str]:
    """Prefer an unflagged protein, then the longest and lowest isoform number."""
    return (
        int(protein.header_low_quality),
        int(truth(metadata.get("low_quality_region", "False"))),
        int(truth(metadata.get("frameshift_or_stop", "False"))),
        int(truth(metadata.get("corrected_model", "False"))),
        -len(protein.sequence),
        protein.isoform_number,
        protein.protein_id,
    )


def write_wrapped(handle: TextIO, sequence: str, width: int = 60) -> None:
    for start in range(0, len(sequence), width):
        handle.write(sequence[start : start + width] + "\n")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--proteins", required=True, type=Path)
    parser.add_argument("--gff", required=True, type=Path)
    parser.add_argument("--out-fasta", required=True, type=Path)
    parser.add_argument("--mapping-tsv", required=True, type=Path)
    parser.add_argument("--summary-json", required=True, type=Path)
    parser.add_argument("--expected-genes", type=int, default=19_938)
    args = parser.parse_args()

    gene_metadata, protein_metadata = parse_gff(args.gff)
    grouped: dict[str, list[Protein]] = defaultdict(list)
    seen_protein_ids: set[str] = set()
    for protein in parse_fasta(args.proteins):
        if protein.protein_id in seen_protein_ids:
            raise ValueError(f"Duplicate protein ID: {protein.protein_id}")
        seen_protein_ids.add(protein.protein_id)
        grouped[protein.locus_tag].append(protein)

    if len(grouped) != args.expected_genes:
        raise ValueError(
            f"Expected {args.expected_genes:,} protein-coding loci, found {len(grouped):,}"
        )

    selected: dict[str, Protein] = {}
    for locus, candidates in grouped.items():
        selected[locus] = min(
            candidates,
            key=lambda item: selection_key(item, protein_metadata.get(item.protein_id, {})),
        )

    for path in (args.out_fasta, args.mapping_tsv, args.summary_json):
        path.parent.mkdir(parents=True, exist_ok=True)

    ordered_loci = sorted(selected, key=lambda item: int(item.rsplit("_", 1)[1]))
    with args.out_fasta.open("w", encoding="utf-8") as fasta_handle:
        for locus in ordered_loci:
            protein = selected[locus]
            metadata = protein_metadata.get(protein.protein_id, {})
            flagged = any(
                (
                    protein.header_low_quality,
                    truth(metadata.get("low_quality_region", "False")),
                    truth(metadata.get("frameshift_or_stop", "False")),
                    truth(metadata.get("corrected_model", "False")),
                )
            )
            fasta_handle.write(
                f">{locus} source_protein={protein.protein_id} "
                f"length={len(protein.sequence)} flagged={int(flagged)}\n"
            )
            write_wrapped(fasta_handle, protein.sequence)

    fieldnames = [
        "gene_id",
        "gene_symbol",
        "ncbi_ortholog",
        "gene_biotype",
        "selected_protein_id",
        "selected_length_aa",
        "selected_header_low_quality",
        "selected_low_quality_region",
        "selected_corrected_model",
        "selected_frameshift_or_stop",
        "product",
        "model_evidence",
        "isoform_count",
        "all_protein_ids",
    ]
    with args.mapping_tsv.open("w", encoding="utf-8", newline="") as mapping_handle:
        writer = csv.DictWriter(mapping_handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for locus in ordered_loci:
            protein = selected[locus]
            gene = gene_metadata.get(locus, {})
            metadata = protein_metadata.get(protein.protein_id, {})
            writer.writerow(
                {
                    "gene_id": locus,
                    "gene_symbol": gene.get("gene_symbol", ""),
                    "ncbi_ortholog": gene.get("ncbi_ortholog", ""),
                    "gene_biotype": gene.get("gene_biotype", ""),
                    "selected_protein_id": protein.protein_id,
                    "selected_length_aa": len(protein.sequence),
                    "selected_header_low_quality": protein.header_low_quality,
                    "selected_low_quality_region": metadata.get("low_quality_region", "False"),
                    "selected_corrected_model": metadata.get("corrected_model", "False"),
                    "selected_frameshift_or_stop": metadata.get("frameshift_or_stop", "False"),
                    "product": metadata.get("product", ""),
                    "model_evidence": metadata.get("model_evidence", ""),
                    "isoform_count": len(grouped[locus]),
                    "all_protein_ids": ",".join(
                        item.protein_id
                        for item in sorted(grouped[locus], key=lambda item: item.isoform_number)
                    ),
                }
            )

    selected_flagged = 0
    selected_low_quality_headers = 0
    multi_isoform_genes = 0
    for locus, protein in selected.items():
        metadata = protein_metadata.get(protein.protein_id, {})
        flags = (
            protein.header_low_quality,
            truth(metadata.get("low_quality_region", "False")),
            truth(metadata.get("frameshift_or_stop", "False")),
            truth(metadata.get("corrected_model", "False")),
        )
        selected_flagged += int(any(flags))
        selected_low_quality_headers += int(protein.header_low_quality)
        multi_isoform_genes += int(len(grouped[locus]) > 1)

    summary = {
        "source_proteins": str(args.proteins),
        "source_gff": str(args.gff),
        "source_proteins_sha256": sha256(args.proteins),
        "source_gff_sha256": sha256(args.gff),
        "input_protein_isoforms": len(seen_protein_ids),
        "output_gene_representatives": len(selected),
        "multi_isoform_genes": multi_isoform_genes,
        "selected_flagged_models": selected_flagged,
        "selected_low_quality_fasta_headers": selected_low_quality_headers,
        "output_fasta": str(args.out_fasta),
        "output_fasta_sha256": sha256(args.out_fasta),
        "mapping_tsv": str(args.mapping_tsv),
        "selection_rule": [
            "prefer no LOW QUALITY PROTEIN header",
            "prefer no low-quality-sequence exception",
            "prefer no frameshift/premature-stop flag",
            "prefer no inferred-sequence-discrepancy correction",
            "prefer longest protein",
            "prefer lowest EGAPx isoform number",
        ],
    }
    args.summary_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
