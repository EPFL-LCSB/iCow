#!/usr/bin/env python3
"""Build a compact human FASTA containing exactly the proteins in Recon GPRs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
from typing import Iterator

from scipy.io import loadmat


REFSEQ_RE = re.compile(r"NP_\d+(?:\.\d+)?")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_fasta(path: Path) -> Iterator[tuple[str, str, str]]:
    header: str | None = None
    chunks: list[str] = []

    def emit(raw_header: str, sequence_chunks: list[str]) -> tuple[str, str, str]:
        identifier = raw_header.split(maxsplit=1)[0]
        sequence = "".join(sequence_chunks).replace(" ", "").upper().rstrip("*")
        if not sequence:
            raise ValueError(f"Empty sequence in {path}: {identifier}")
        return identifier, raw_header, sequence

    with path.open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield emit(header, chunks)
                header = line[1:]
                chunks = []
            else:
                if header is None:
                    raise ValueError(f"Sequence before FASTA header in {path}")
                chunks.append(line)
    if header is not None:
        yield emit(header, chunks)


def extract_template_ids(recon_mat: Path) -> list[str]:
    model = loadmat(recon_mat, squeeze_me=True, struct_as_record=False)["recon"]
    identifiers: set[str] = set()
    for rule in model.grRules:
        identifiers.update(REFSEQ_RE.findall(str(rule)))
    if not identifiers:
        raise ValueError("No RefSeq protein identifiers were found in Recon grRules")
    return sorted(identifiers)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--recon-mat", required=True, type=Path)
    parser.add_argument("--source-fasta", required=True, type=Path)
    parser.add_argument("--supplement-fasta", action="append", default=[], type=Path)
    parser.add_argument("--out-fasta", required=True, type=Path)
    parser.add_argument("--mapping-tsv", required=True, type=Path)
    parser.add_argument("--missing-list", required=True, type=Path)
    parser.add_argument("--summary-json", required=True, type=Path)
    args = parser.parse_args()

    wanted = extract_template_ids(args.recon_mat)
    wanted_set = set(wanted)
    sequences: dict[str, tuple[str, str, Path]] = {}
    source_paths = [args.source_fasta, *args.supplement_fasta]
    for source_path in source_paths:
        if not source_path.exists():
            continue
        for identifier, header, sequence in parse_fasta(source_path):
            if identifier not in wanted_set:
                continue
            if identifier in sequences and sequences[identifier][1] != sequence:
                raise ValueError(f"Conflicting sequences for {identifier}")
            sequences[identifier] = (header, sequence, source_path)

    missing = sorted(wanted_set - sequences.keys())
    for path in (args.out_fasta, args.mapping_tsv, args.missing_list, args.summary_json):
        path.parent.mkdir(parents=True, exist_ok=True)
    args.missing_list.write_text("\n".join(missing) + ("\n" if missing else ""), encoding="utf-8")

    summary = {
        "recon_mat": str(args.recon_mat),
        "recon_mat_sha256": sha256(args.recon_mat),
        "required_refseq_proteins": len(wanted),
        "available_refseq_proteins": len(sequences),
        "missing_refseq_proteins": len(missing),
        "missing_accessions": missing,
        "source_fastas": [str(path) for path in source_paths if path.exists()],
    }
    args.summary_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if missing:
        print(json.dumps(summary, indent=2))
        return 2

    with args.out_fasta.open("w", encoding="utf-8") as fasta_handle, args.mapping_tsv.open(
        "w", encoding="utf-8", newline=""
    ) as mapping_handle:
        writer = csv.writer(mapping_handle, delimiter="\t")
        writer.writerow(["recon_refseq_protein", "sequence_length_aa", "source_fasta", "source_header"])
        for identifier in wanted:
            header, sequence, source_path = sequences[identifier]
            fasta_handle.write(f">{identifier} {header.partition(' ')[2]}\n")
            for start in range(0, len(sequence), 60):
                fasta_handle.write(sequence[start : start + 60] + "\n")
            writer.writerow([identifier, len(sequence), str(source_path), header])

    summary["out_fasta"] = str(args.out_fasta)
    summary["out_fasta_sha256"] = sha256(args.out_fasta)
    summary["mapping_tsv"] = str(args.mapping_tsv)
    args.summary_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
