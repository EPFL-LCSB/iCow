#!/usr/bin/env python3
"""Build the Chunk 2 cGTEx ENSBTAG to iCow gene bridge."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import scipy.io as sio


ENSEMBL_RELEASE = 108
TAX_ID = "9913"
COUNT_MATRIX = "cGTEx/CountData/Count.8742samples_27607genes.txt"
ICOW_MODEL = "iCowV25.mat"
ENSEMBL_GTF_URL = (
    "https://ftp.ensembl.org/pub/release-108/gtf/bos_taurus/"
    "Bos_taurus.ARS-UCD1.2.108.gtf.gz"
)
NCBI_URLS = {
    "gene2ensembl": "https://ftp.ncbi.nih.gov/gene/DATA/gene2ensembl.gz",
    "gene2refseq": "https://ftp.ncbi.nih.gov/gene/DATA/gene2refseq.gz",
    "gene_refseq_uniprot": (
        "https://ftp.ncbi.nih.gov/gene/DATA/gene_refseq_uniprotkb_collab.gz"
    ),
    "gene_history": "https://ftp.ncbi.nih.gov/gene/DATA/gene_history.gz",
    "gene_info": (
        "https://ftp.ncbi.nih.gov/gene/DATA/GENE_INFO/Mammalia/"
        "Bos_taurus.gene_info.gz"
    ),
}
BIOMART_ATTEMPT_URL = (
    "https://oct2022.archive.ensembl.org/biomart/martservice"
    "?type=attributes&dataset=btaurus_gene_ensembl"
)
ENSEMBL_MYSQL_BASE = (
    "https://ftp.ensembl.org/pub/release-108/mysql/bos_taurus_core_108_12"
)
ENSEMBL_MYSQL_FILES = [
    "gene.txt.gz",
    "transcript.txt.gz",
    "translation.txt.gz",
    "xref.txt.gz",
    "object_xref.txt.gz",
    "external_db.txt.gz",
]

GENE_COLS = [
    "ensembl_gene_dbid",
    "gene_biotype",
    "analysis_id",
    "seq_region_id",
    "seq_region_start",
    "seq_region_end",
    "seq_region_strand",
    "display_xref_id",
    "source",
    "description",
    "is_current",
    "canonical_transcript_id",
    "ensbtag",
    "ensembl_gene_version",
    "created_date",
    "modified_date",
]
TRANSCRIPT_COLS = [
    "transcript_id",
    "ensembl_gene_dbid",
    "analysis_id",
    "seq_region_id",
    "seq_region_start",
    "seq_region_end",
    "seq_region_strand",
    "display_xref_id",
    "source",
    "transcript_biotype",
    "description",
    "is_current",
    "canonical_translation_id",
    "ensembl_transcript_id",
    "ensembl_transcript_version",
    "created_date",
    "modified_date",
]
TRANSLATION_COLS = [
    "translation_id",
    "transcript_id",
    "seq_start",
    "start_exon_id",
    "seq_end",
    "end_exon_id",
    "ensembl_peptide_id",
    "ensembl_peptide_version",
    "created_date",
    "modified_date",
]
OBJECT_XREF_COLS = [
    "object_xref_id",
    "ensembl_id",
    "ensembl_object_type",
    "xref_id",
    "linkage_annotation",
    "analysis_id",
]
XREF_COLS = [
    "xref_id",
    "external_db_id",
    "dbprimary_acc",
    "display_label",
    "version",
    "description",
    "info_type",
    "info_text",
]
EXTERNAL_DB_COLS = [
    "external_db_id",
    "db_name",
    "db_release",
    "status",
    "priority",
    "db_display_name",
    "type",
    "secondary_db_name",
    "secondary_db_table",
    "description",
]

REFSEQ_RNA_DBS = {
    "RefSeq_mRNA",
    "RefSeq_mRNA_predicted",
    "RefSeq_ncRNA",
    "RefSeq_ncRNA_predicted",
    "RefSeq_rna",
    "RefSeq_rna_predicted",
}
REFSEQ_PEPTIDE_DBS = {"RefSeq_peptide", "RefSeq_peptide_predicted"}
UNIPROT_DBS = {
    "Uniprot/SPTREMBL",
    "Uniprot/SWISSPROT",
    "Uniprot/Varsplic",
    "UniProtKB_all",
    "Uniprot_isoform",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Create auditable ENSBTAG to iCow gene mapping tables."
    )
    parser.add_argument("--project-root", default=".")
    parser.add_argument("--output-dir", default=None)
    parser.add_argument("--resources-dir", default=None)
    parser.add_argument("--force-download", action="store_true")
    return parser.parse_args()


def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_metadata(url: str) -> dict[str, object]:
    out: dict[str, object] = {"url": url}
    try:
        request = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(request, timeout=30) as response:
            out["status"] = response.status
            out["content_length"] = response.headers.get("Content-Length")
            out["last_modified"] = response.headers.get("Last-Modified")
    except Exception as exc:  # noqa: BLE001 - provenance should keep the failure.
        out["head_error"] = repr(exc)
    return out


def download_binary(url: str, dest: Path, force: bool = False) -> None:
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    with urllib.request.urlopen(url, timeout=120) as response, tmp.open("wb") as out:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    tmp.replace(dest)


def filter_ncbi_gzip(
    url: str,
    dest: Path,
    tax_col: int,
    force: bool = False,
) -> int:
    if dest.exists() and dest.stat().st_size > 0 and not force:
        with gzip.open(dest, "rt") as handle:
            return sum(1 for line in handle if not line.startswith("#"))

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    kept = 0
    with urllib.request.urlopen(url, timeout=240) as response:
        with gzip.open(response, "rt") as source, gzip.open(tmp, "wt") as out:
            header = source.readline()
            out.write(header)
            for line in source:
                fields = line.rstrip("\n").split("\t")
                if len(fields) > tax_col and fields[tax_col] == TAX_ID:
                    out.write(line)
                    kept += 1
    tmp.replace(dest)
    return kept


def read_count_gene_universe(path: Path) -> pd.DataFrame:
    with path.open("rt", encoding="utf-8") as handle:
        genes = handle.readline().rstrip("\n").split("\t")
    return pd.DataFrame({"ensbtag": genes, "count_matrix_order": range(1, len(genes) + 1)})


def normalize_mat_value(value: object) -> str:
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return ""
        value = value.squeeze()
    text = "" if value is None else str(value).strip()
    if text.lower() in {"nan", "none", "[]"}:
        return ""
    return text


def mat_vector(model: object, field: str) -> list[str]:
    return [normalize_mat_value(value) for value in np.atleast_1d(getattr(model, field))]


def split_tokens(value: str) -> list[str]:
    if not value:
        return []
    tokens: list[str] = []
    for token in re.split(r"[;|,]\s*", value):
        token = token.strip()
        if token and token not in {"-", "NA", "nan"}:
            tokens.append(token)
    return tokens


def strip_version(accession: str) -> str:
    return re.sub(r"\.\d+$", "", accession.strip())


def load_icow_authority(path: Path) -> pd.DataFrame:
    model = sio.loadmat(path, squeeze_me=True, struct_as_record=False)["iCow"]
    fields = [
        "genes",
        "geneEntrezID",
        "geneRefSeqID",
        "geneUniprotID",
        "geneKEGGID",
        "geneNCBIProteinID",
        "geneNCBIgi",
    ]
    vectors = {field: mat_vector(model, field) for field in fields}
    n = len(vectors["genes"])
    rows = []
    for i in range(n):
        rows.append(
            {
                "icow_gene_index": i + 1,
                "icow_gene_id": vectors["genes"][i],
                "geneEntrezID": vectors["geneEntrezID"][i],
                "geneRefSeqID": vectors["geneRefSeqID"][i],
                "geneUniprotID": vectors["geneUniprotID"][i],
                "geneKEGGID": vectors["geneKEGGID"][i],
                "geneNCBIProteinID": vectors["geneNCBIProteinID"][i],
                "geneNCBIgi": vectors["geneNCBIgi"][i],
            }
        )
    return pd.DataFrame(rows)


def parse_gtf_attributes(text: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for key, value in re.findall(r'([A-Za-z0-9_]+) "([^"]*)"', text):
        attrs[key] = value
    return attrs


def parse_ensembl_gtf(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    genes: dict[str, dict[str, str]] = {}
    tx_rows: dict[tuple[str, str, str], dict[str, str]] = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t", 8)
            if len(parts) != 9:
                continue
            chrom, source, feature, start, end, score, strand, frame, attr_text = parts
            attrs = parse_gtf_attributes(attr_text)
            gene_id = attrs.get("gene_id", "")
            if not gene_id:
                continue
            if feature == "gene":
                genes[gene_id] = {
                    "ensbtag": gene_id,
                    "ensembl_gene_id_version": (
                        f"{gene_id}.{attrs.get('gene_version')}"
                        if attrs.get("gene_version")
                        else gene_id
                    ),
                    "ensembl_gene_version": attrs.get("gene_version", ""),
                    "ensembl_gene_name": attrs.get("gene_name", ""),
                    "ensembl_gene_source": attrs.get("gene_source", source),
                    "ensembl_gene_biotype": attrs.get("gene_biotype", ""),
                    "ensembl_seqname": chrom,
                    "ensembl_start": start,
                    "ensembl_end": end,
                    "ensembl_strand": strand,
                }
            transcript_id = attrs.get("transcript_id", "")
            protein_id = attrs.get("protein_id", "")
            if transcript_id or protein_id:
                key = (gene_id, transcript_id, protein_id)
                row = tx_rows.setdefault(
                    key,
                    {
                        "ensbtag": gene_id,
                        "ensembl_transcript_id": transcript_id,
                        "ensembl_transcript_id_version": (
                            f"{transcript_id}.{attrs.get('transcript_version')}"
                            if transcript_id and attrs.get("transcript_version")
                            else transcript_id
                        ),
                        "ensembl_peptide_id": protein_id,
                        "ensembl_peptide_id_version": (
                            f"{protein_id}.{attrs.get('protein_version')}"
                            if protein_id and attrs.get("protein_version")
                            else protein_id
                        ),
                        "ensembl_transcript_biotype": attrs.get(
                            "transcript_biotype", ""
                        ),
                    },
                )
                if attrs.get("protein_version") and not row["ensembl_peptide_id_version"].endswith(
                    f".{attrs['protein_version']}"
                ):
                    row["ensembl_peptide_id_version"] = (
                        f"{protein_id}.{attrs['protein_version']}"
                    )
    return pd.DataFrame(genes.values()), pd.DataFrame(tx_rows.values())


def read_ncbi_table(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, na_filter=False, compression="gzip")
    df = df.rename(columns={col: col.lstrip("#") for col in df.columns})
    return df


def read_mysql_dump(path: Path, columns: list[str]) -> pd.DataFrame:
    return pd.read_csv(
        path,
        sep="\t",
        names=columns,
        dtype=str,
        na_filter=False,
        compression="gzip",
    ).replace({"\\N": ""})


def load_ensembl_mysql_tables(mysql_dir: Path) -> dict[str, pd.DataFrame]:
    tables = {
        "gene": read_mysql_dump(mysql_dir / "gene.txt.gz", GENE_COLS),
        "transcript": read_mysql_dump(mysql_dir / "transcript.txt.gz", TRANSCRIPT_COLS),
        "translation": read_mysql_dump(mysql_dir / "translation.txt.gz", TRANSLATION_COLS),
        "object_xref": read_mysql_dump(mysql_dir / "object_xref.txt.gz", OBJECT_XREF_COLS),
        "xref": read_mysql_dump(mysql_dir / "xref.txt.gz", XREF_COLS),
        "external_db": read_mysql_dump(mysql_dir / "external_db.txt.gz", EXTERNAL_DB_COLS),
    }
    return tables


def list_by_group(df: pd.DataFrame, key_col: str, value_col: str) -> dict[str, list[str]]:
    if df.empty:
        return {}
    return (
        df.groupby(key_col)[value_col]
        .apply(lambda s: sorted({x for x in s.astype(str) if x and x != "-"}))
        .to_dict()
    )


def build_ensembl_mysql_candidate_indexes(
    tables: dict[str, pd.DataFrame],
) -> dict[str, object]:
    gene = tables["gene"].copy()
    transcript = tables["transcript"].copy()
    translation = tables["translation"].copy()
    xref_join = (
        tables["object_xref"]
        .merge(tables["xref"], on="xref_id", how="left")
        .merge(tables["external_db"], on="external_db_id", how="left")
    )

    gene["ensembl_gene_id_version"] = gene.apply(
        lambda row: (
            f"{row['ensbtag']}.{row['ensembl_gene_version']}"
            if row["ensembl_gene_version"]
            else row["ensbtag"]
        ),
        axis=1,
    )
    transcript["ensembl_transcript_id_version"] = transcript.apply(
        lambda row: (
            f"{row['ensembl_transcript_id']}.{row['ensembl_transcript_version']}"
            if row["ensembl_transcript_version"]
            else row["ensembl_transcript_id"]
        ),
        axis=1,
    )
    translation["ensembl_peptide_id_version"] = translation.apply(
        lambda row: (
            f"{row['ensembl_peptide_id']}.{row['ensembl_peptide_version']}"
            if row["ensembl_peptide_version"]
            else row["ensembl_peptide_id"]
        ),
        axis=1,
    )

    gene_xref = xref_join[xref_join["ensembl_object_type"].eq("Gene")]
    transcript_xref = xref_join[xref_join["ensembl_object_type"].eq("Transcript")]
    translation_xref = xref_join[xref_join["ensembl_object_type"].eq("Translation")]

    gene_entrez = list_by_group(
        gene_xref[gene_xref["db_name"].eq("EntrezGene")],
        "ensembl_id",
        "dbprimary_acc",
    )
    gene_kegg = list_by_group(
        gene_xref[gene_xref["db_name"].eq("KEGG")],
        "ensembl_id",
        "dbprimary_acc",
    )
    gene_display = (
        gene[["ensembl_gene_dbid", "display_xref_id"]]
        .merge(
            tables["xref"][["xref_id", "display_label"]],
            left_on="display_xref_id",
            right_on="xref_id",
            how="left",
        )
        .set_index("ensembl_gene_dbid")["display_label"]
        .fillna("")
        .to_dict()
    )
    transcript_rna = list_by_group(
        transcript_xref[transcript_xref["db_name"].isin(REFSEQ_RNA_DBS)],
        "ensembl_id",
        "dbprimary_acc",
    )
    translation_peptide = list_by_group(
        translation_xref[translation_xref["db_name"].isin(REFSEQ_PEPTIDE_DBS)],
        "ensembl_id",
        "dbprimary_acc",
    )
    translation_uniprot = list_by_group(
        translation_xref[translation_xref["db_name"].isin(UNIPROT_DBS)],
        "ensembl_id",
        "dbprimary_acc",
    )

    return {
        "gene_by_ens": gene.set_index("ensbtag", drop=False).to_dict("index"),
        "transcript_by_gene": {
            key: sub
            for key, sub in transcript.groupby("ensembl_gene_dbid", dropna=False)
        },
        "translation_by_tx": {
            key: sub for key, sub in translation.groupby("transcript_id", dropna=False)
        },
        "gene_entrez": gene_entrez,
        "gene_kegg": gene_kegg,
        "gene_display": gene_display,
        "transcript_rna": transcript_rna,
        "translation_peptide": translation_peptide,
        "translation_uniprot": translation_uniprot,
        "xref_join": xref_join,
    }


def add_index(index: dict[str, set[str]], key: str, value: str) -> None:
    if key and key not in {"-", "NA"}:
        index[key].add(value)


def build_icow_indexes(icow: pd.DataFrame) -> dict[str, dict[str, set[str]]]:
    indexes: dict[str, dict[str, set[str]]] = {
        "protein_exact": defaultdict(set),
        "refseq_exact": defaultdict(set),
        "refseq_stripped": defaultdict(set),
        "entrez": defaultdict(set),
        "uniprot": defaultdict(set),
    }
    for row in icow.itertuples(index=False):
        icow_gene = row.icow_gene_id
        add_index(indexes["protein_exact"], row.icow_gene_id, icow_gene)
        add_index(indexes["protein_exact"], row.geneNCBIProteinID, icow_gene)
        for token in split_tokens(row.geneRefSeqID):
            add_index(indexes["refseq_exact"], token, icow_gene)
            add_index(indexes["refseq_stripped"], strip_version(token), icow_gene)
        for token in [row.icow_gene_id, row.geneNCBIProteinID]:
            add_index(indexes["refseq_stripped"], strip_version(token), icow_gene)
        for token in split_tokens(row.geneEntrezID):
            add_index(indexes["entrez"], token, icow_gene)
        for token in split_tokens(row.geneUniprotID):
            add_index(indexes["uniprot"], token, icow_gene)
            add_index(indexes["uniprot"], strip_version(token), icow_gene)
    return indexes


def match_icow(
    candidate: dict[str, str],
    indexes: dict[str, dict[str, set[str]]],
) -> dict[str, set[str]]:
    matches: dict[str, set[str]] = defaultdict(set)
    protein = candidate.get("protein_accession", "")
    rna = candidate.get("rna_accession", "")
    gene_id = candidate.get("entrez_gene_id", "")
    uniprots = split_tokens(candidate.get("uniprot_ids", ""))

    for token in [protein, rna]:
        if token and token != "-":
            matches["exact_protein_or_refseq"].update(indexes["protein_exact"].get(token, set()))
            matches["exact_protein_or_refseq"].update(indexes["refseq_exact"].get(token, set()))
            stripped = strip_version(token)
            if stripped != token:
                matches["version_stripped_refseq"].update(
                    indexes["refseq_stripped"].get(stripped, set())
                )
    if gene_id and gene_id != "-":
        matches["exact_entrez"].update(indexes["entrez"].get(gene_id, set()))
    for token in uniprots:
        matches["exact_uniprot"].update(indexes["uniprot"].get(token, set()))
        matches["exact_uniprot"].update(indexes["uniprot"].get(strip_version(token), set()))
    return matches


def best_rank(methods: Iterable[str]) -> int:
    ranks = {
        "exact_protein_or_refseq": 1,
        "exact_entrez": 3,
        "exact_uniprot": 4,
        "version_stripped_refseq": 5,
    }
    return min((ranks[m] for m in methods if m in ranks), default=99)


def choose_status(best: pd.DataFrame) -> str:
    if best.empty:
        return "unresolved"
    entrez_ids = {x for x in best["entrez_gene_id"].astype(str) if x and x != "-"}
    icow_ids = {x for x in best["icow_gene_id"].astype(str) if x}
    ranks = set(best["match_rank"].astype(int))
    proteins = {
        strip_version(x)
        for x in best["protein_accession"].astype(str)
        if x and x != "-"
    }
    if len(entrez_ids) > 1:
        return "ambiguous_multi_gene"
    if len(icow_ids) > 1 and len(entrez_ids) <= 1:
        return "multi_icow_same_gene"
    if ranks and min(ranks) == 5:
        return "exact_version_stripped"
    if len(proteins) > 1 and len(entrez_ids) == 1:
        return "multi_refseq_same_gene"
    return "exact"


def semicolon(values: Iterable[str]) -> str:
    tokens: set[str] = set()
    for value in values:
        for token in str(value).split(";"):
            token = token.strip()
            if token and token != "-":
                tokens.add(token)
    return ";".join(sorted(tokens))


def build_bridge(
    cgtex_genes: pd.DataFrame,
    gtf_genes: pd.DataFrame,
    gtf_tx: pd.DataFrame,
    gene2ensembl: pd.DataFrame,
    gene2refseq: pd.DataFrame,
    gene_info: pd.DataFrame,
    refseq_uniprot: pd.DataFrame,
    icow: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    indexes = build_icow_indexes(icow)

    gene_info_by_gene = gene_info.set_index("GeneID", drop=False).to_dict("index")
    uniprot_by_protein = (
        refseq_uniprot.groupby("NCBI_protein_accession")[
            "UniProtKB_protein_accession"
        ]
        .apply(lambda s: semicolon(s))
        .to_dict()
        if not refseq_uniprot.empty
        else {}
    )
    g2e_by_ens = {
        key: sub
        for key, sub in gene2ensembl.groupby("Ensembl_gene_identifier", dropna=False)
    }
    g2r_by_gene = {
        key: sub for key, sub in gene2refseq.groupby("GeneID", dropna=False)
    }
    gtf_gene_by_ens = gtf_genes.set_index("ensbtag", drop=False).to_dict("index")
    gtf_tx_by_ens = {key: sub for key, sub in gtf_tx.groupby("ensbtag", dropna=False)}

    long_rows: list[dict[str, object]] = []
    for gene in cgtex_genes.itertuples(index=False):
        ens = gene.ensbtag
        candidates: list[dict[str, str]] = []
        g2e_sub = g2e_by_ens.get(ens)
        if g2e_sub is not None and not g2e_sub.empty:
            for _, row in g2e_sub.iterrows():
                candidates.append(
                    {
                        "evidence_source": "NCBI_gene2ensembl",
                        "entrez_gene_id": row["GeneID"],
                        "rna_accession": row["RNA_nucleotide_accession.version"],
                        "ensembl_rna_id": row["Ensembl_rna_identifier"],
                        "protein_accession": row["protein_accession.version"],
                        "ensembl_protein_id": row["Ensembl_protein_identifier"],
                    }
                )
            gene_ids = sorted(set(g2e_sub["GeneID"]))
            for gene_id in gene_ids:
                g2r_sub = g2r_by_gene.get(gene_id)
                if g2r_sub is None:
                    continue
                for _, row in g2r_sub.iterrows():
                    candidates.append(
                        {
                            "evidence_source": "NCBI_gene2refseq",
                            "entrez_gene_id": row["GeneID"],
                            "rna_accession": row["RNA_nucleotide_accession.version"],
                            "ensembl_rna_id": "",
                            "protein_accession": row["protein_accession.version"],
                            "ensembl_protein_id": "",
                        }
                    )
        else:
            gtf_sub = gtf_tx_by_ens.get(ens)
            if gtf_sub is not None and not gtf_sub.empty:
                for row in gtf_sub.itertuples(index=False):
                    candidates.append(
                        {
                            "evidence_source": "Ensembl_GTF_only",
                            "entrez_gene_id": "",
                            "rna_accession": "",
                            "ensembl_rna_id": row.ensembl_transcript_id,
                            "protein_accession": "",
                            "ensembl_protein_id": row.ensembl_peptide_id,
                        }
                    )
            else:
                candidates.append(
                    {
                        "evidence_source": "cGTEx_only",
                        "entrez_gene_id": "",
                        "rna_accession": "",
                        "ensembl_rna_id": "",
                        "protein_accession": "",
                        "ensembl_protein_id": "",
                    }
                )

        seen_candidates: set[tuple[str, str, str, str, str, str]] = set()
        for cand in candidates:
            key = (
                cand["evidence_source"],
                cand["entrez_gene_id"],
                cand["rna_accession"],
                cand["ensembl_rna_id"],
                cand["protein_accession"],
                cand["ensembl_protein_id"],
            )
            if key in seen_candidates:
                continue
            seen_candidates.add(key)

            gene_info_row = gene_info_by_gene.get(cand["entrez_gene_id"], {})
            protein = cand.get("protein_accession", "")
            uniprot_ids = uniprot_by_protein.get(protein, "")
            cand["uniprot_ids"] = uniprot_ids
            matches = match_icow(cand, indexes)
            all_matched = sorted(set().union(*matches.values())) if matches else []
            gene_gtf = gtf_gene_by_ens.get(ens, {})
            base_row = {
                "ensbtag": ens,
                "count_matrix_order": gene.count_matrix_order,
                "ensembl_release": ENSEMBL_RELEASE,
                "ensembl_gene_id_version": gene_gtf.get(
                    "ensembl_gene_id_version", ""
                ),
                "ensembl_gene_name": gene_gtf.get("ensembl_gene_name", ""),
                "ensembl_gene_biotype": gene_gtf.get("ensembl_gene_biotype", ""),
                "evidence_source": cand["evidence_source"],
                "entrez_gene_id": cand["entrez_gene_id"],
                "ncbi_symbol": gene_info_row.get("Symbol", ""),
                "ncbi_description": gene_info_row.get("description", ""),
                "ncbi_type_of_gene": gene_info_row.get("type_of_gene", ""),
                "kegg_gene_id": (
                    f"bta:{cand['entrez_gene_id']}"
                    if cand["entrez_gene_id"] and cand["entrez_gene_id"] != "-"
                    else ""
                ),
                "rna_accession": cand["rna_accession"],
                "ensembl_rna_id": cand["ensembl_rna_id"],
                "protein_accession": protein,
                "protein_accession_stripped": strip_version(protein) if protein else "",
                "ensembl_protein_id": cand["ensembl_protein_id"],
                "uniprot_ids": uniprot_ids,
            }
            if all_matched:
                method_by_gene: dict[str, list[str]] = defaultdict(list)
                for method, genes in matches.items():
                    for icow_gene in genes:
                        method_by_gene[icow_gene].append(method)
                for icow_gene in all_matched:
                    methods = sorted(method_by_gene[icow_gene])
                    long_rows.append(
                        {
                            **base_row,
                            "icow_gene_id": icow_gene,
                            "match_methods": semicolon(methods),
                            "match_rank": best_rank(methods),
                        }
                    )
            else:
                long_rows.append(
                    {
                        **base_row,
                        "icow_gene_id": "",
                        "match_methods": "",
                        "match_rank": 99,
                    }
                )

    long = pd.DataFrame(long_rows)
    mapped = long[long["icow_gene_id"].astype(str).ne("")]
    primary_rows: list[dict[str, object]] = []
    for gene in cgtex_genes.itertuples(index=False):
        ens = gene.ensbtag
        sub = mapped[mapped["ensbtag"].eq(ens)]
        if sub.empty:
            all_sub = long[long["ensbtag"].eq(ens)]
            primary_rows.append(
                {
                    "ensbtag": ens,
                    "count_matrix_order": gene.count_matrix_order,
                    "mapping_status": "unresolved",
                    "best_match_rank": 99,
                    "primary_icow_gene_id": "",
                    "all_icow_gene_ids": "",
                    "entrez_gene_ids": semicolon(all_sub["entrez_gene_id"]),
                    "match_methods": "",
                    "evidence_sources": semicolon(all_sub["evidence_source"]),
                    "n_long_rows": int(len(all_sub)),
                    "n_icow_genes": 0,
                    "n_entrez_gene_ids": int(
                        len({x for x in all_sub["entrez_gene_id"].astype(str) if x and x != "-"})
                    ),
                }
            )
            continue

        min_rank = int(sub["match_rank"].min())
        best = sub[sub["match_rank"].eq(min_rank)]
        status = choose_status(best)
        primary_rows.append(
            {
                "ensbtag": ens,
                "count_matrix_order": gene.count_matrix_order,
                "mapping_status": status,
                "best_match_rank": min_rank,
                "primary_icow_gene_id": (
                    sorted(best["icow_gene_id"].astype(str).unique())[0]
                    if status in {"exact", "exact_version_stripped", "multi_refseq_same_gene"}
                    else ""
                ),
                "all_icow_gene_ids": semicolon(best["icow_gene_id"]),
                "entrez_gene_ids": semicolon(best["entrez_gene_id"]),
                "match_methods": semicolon(best["match_methods"]),
                "evidence_sources": semicolon(best["evidence_source"]),
                "n_long_rows": int(len(long[long["ensbtag"].eq(ens)])),
                "n_icow_genes": int(best["icow_gene_id"].nunique()),
                "n_entrez_gene_ids": int(
                    len({x for x in best["entrez_gene_id"].astype(str) if x and x != "-"})
                ),
            }
        )

    primary = pd.DataFrame(primary_rows)
    unmapped = primary[primary["mapping_status"].eq("unresolved")].copy()
    ambiguous = primary[primary["mapping_status"].eq("ambiguous_multi_gene")].copy()
    return long, primary, unmapped, ambiguous


def build_bridge_from_ensembl_mysql(
    cgtex_genes: pd.DataFrame,
    mysql_tables: dict[str, pd.DataFrame],
    gene_info: pd.DataFrame,
    refseq_uniprot: pd.DataFrame,
    icow: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    indexes = build_icow_indexes(icow)
    mysql = build_ensembl_mysql_candidate_indexes(mysql_tables)

    gene_info_by_gene = gene_info.set_index("GeneID", drop=False).to_dict("index")
    uniprot_by_protein = (
        refseq_uniprot.groupby("NCBI_protein_accession")[
            "UniProtKB_protein_accession"
        ]
        .apply(lambda s: semicolon(s))
        .to_dict()
        if not refseq_uniprot.empty
        else {}
    )

    long_rows: list[dict[str, object]] = []
    for gene in cgtex_genes.itertuples(index=False):
        ens = gene.ensbtag
        gene_row = mysql["gene_by_ens"].get(ens)
        candidates: list[dict[str, str]] = []

        if gene_row:
            gene_dbid = gene_row["ensembl_gene_dbid"]
            entrez_ids = mysql["gene_entrez"].get(gene_dbid, []) or [""]
            kegg_ids = mysql["gene_kegg"].get(gene_dbid, [])
            tx_sub = mysql["transcript_by_gene"].get(gene_dbid)

            if tx_sub is not None and not tx_sub.empty:
                for tx in tx_sub.itertuples(index=False):
                    tx_id = tx.transcript_id
                    rnas = mysql["transcript_rna"].get(tx_id, []) or [""]
                    tl_sub = mysql["translation_by_tx"].get(tx_id)
                    if tl_sub is None or tl_sub.empty:
                        for entrez in entrez_ids:
                            for rna in rnas:
                                candidates.append(
                                    {
                                        "evidence_source": "Ensembl108_mysql_xref",
                                        "entrez_gene_id": entrez,
                                        "kegg_gene_id": semicolon(kegg_ids)
                                        or (f"bta:{entrez}" if entrez else ""),
                                        "rna_accession": rna,
                                        "ensembl_rna_id": tx.ensembl_transcript_id,
                                        "ensembl_rna_id_version": tx.ensembl_transcript_id_version,
                                        "protein_accession": "",
                                        "ensembl_protein_id": "",
                                        "ensembl_protein_id_version": "",
                                        "uniprot_ids": "",
                                    }
                                )
                        continue

                    for tl in tl_sub.itertuples(index=False):
                        tl_id = tl.translation_id
                        peptides = mysql["translation_peptide"].get(tl_id, []) or [""]
                        uniprots = set(mysql["translation_uniprot"].get(tl_id, []))
                        for peptide in peptides:
                            uniprots.update(split_tokens(uniprot_by_protein.get(peptide, "")))
                            for entrez in entrez_ids:
                                for rna in rnas:
                                    candidates.append(
                                        {
                                            "evidence_source": "Ensembl108_mysql_xref",
                                            "entrez_gene_id": entrez,
                                            "kegg_gene_id": semicolon(kegg_ids)
                                            or (f"bta:{entrez}" if entrez else ""),
                                            "rna_accession": rna,
                                            "ensembl_rna_id": tx.ensembl_transcript_id,
                                            "ensembl_rna_id_version": tx.ensembl_transcript_id_version,
                                            "protein_accession": peptide,
                                            "ensembl_protein_id": tl.ensembl_peptide_id,
                                            "ensembl_protein_id_version": tl.ensembl_peptide_id_version,
                                            "uniprot_ids": semicolon(uniprots),
                                        }
                                    )
            else:
                for entrez in entrez_ids:
                    candidates.append(
                        {
                            "evidence_source": "Ensembl108_mysql_gene_only",
                            "entrez_gene_id": entrez,
                            "kegg_gene_id": semicolon(kegg_ids)
                            or (f"bta:{entrez}" if entrez else ""),
                            "rna_accession": "",
                            "ensembl_rna_id": "",
                            "ensembl_rna_id_version": "",
                            "protein_accession": "",
                            "ensembl_protein_id": "",
                            "ensembl_protein_id_version": "",
                            "uniprot_ids": "",
                        }
                    )
        else:
            candidates.append(
                {
                    "evidence_source": "cGTEx_only",
                    "entrez_gene_id": "",
                    "kegg_gene_id": "",
                    "rna_accession": "",
                    "ensembl_rna_id": "",
                    "ensembl_rna_id_version": "",
                    "protein_accession": "",
                    "ensembl_protein_id": "",
                    "ensembl_protein_id_version": "",
                    "uniprot_ids": "",
                }
            )

        seen_candidates: set[tuple[str, ...]] = set()
        for cand in candidates:
            key = tuple(cand.get(col, "") for col in sorted(cand))
            if key in seen_candidates:
                continue
            seen_candidates.add(key)

            gene_info_row = gene_info_by_gene.get(cand["entrez_gene_id"], {})
            matches = match_icow(cand, indexes)
            all_matched = sorted(set().union(*matches.values())) if matches else []
            gene_dbid = gene_row["ensembl_gene_dbid"] if gene_row else ""
            base_row = {
                "ensbtag": ens,
                "count_matrix_order": gene.count_matrix_order,
                "ensembl_release": ENSEMBL_RELEASE,
                "ensembl_gene_id_version": (
                    gene_row.get("ensembl_gene_id_version", "") if gene_row else ""
                ),
                "ensembl_gene_name": mysql["gene_display"].get(gene_dbid, "")
                or (gene_row.get("description", "") if gene_row else ""),
                "ensembl_gene_biotype": gene_row.get("gene_biotype", "") if gene_row else "",
                "evidence_source": cand["evidence_source"],
                "entrez_gene_id": cand["entrez_gene_id"],
                "ncbi_symbol": gene_info_row.get("Symbol", ""),
                "ncbi_description": gene_info_row.get("description", ""),
                "ncbi_type_of_gene": gene_info_row.get("type_of_gene", ""),
                "kegg_gene_id": cand["kegg_gene_id"],
                "rna_accession": cand["rna_accession"],
                "ensembl_rna_id": cand["ensembl_rna_id"],
                "ensembl_rna_id_version": cand["ensembl_rna_id_version"],
                "protein_accession": cand["protein_accession"],
                "protein_accession_stripped": strip_version(cand["protein_accession"])
                if cand["protein_accession"]
                else "",
                "ensembl_protein_id": cand["ensembl_protein_id"],
                "ensembl_protein_id_version": cand["ensembl_protein_id_version"],
                "uniprot_ids": cand["uniprot_ids"],
            }
            if all_matched:
                method_by_gene: dict[str, list[str]] = defaultdict(list)
                for method, genes in matches.items():
                    for icow_gene in genes:
                        method_by_gene[icow_gene].append(method)
                for icow_gene in all_matched:
                    methods = sorted(method_by_gene[icow_gene])
                    long_rows.append(
                        {
                            **base_row,
                            "icow_gene_id": icow_gene,
                            "match_methods": semicolon(methods),
                            "match_rank": best_rank(methods),
                        }
                    )
            else:
                long_rows.append(
                    {
                        **base_row,
                        "icow_gene_id": "",
                        "match_methods": "",
                        "match_rank": 99,
                    }
                )

    long = pd.DataFrame(long_rows)
    mapped = long[long["icow_gene_id"].astype(str).ne("")]
    mapped_by_ens = {key: sub for key, sub in mapped.groupby("ensbtag", dropna=False)}
    long_by_ens = {key: sub for key, sub in long.groupby("ensbtag", dropna=False)}

    primary_rows: list[dict[str, object]] = []
    for gene in cgtex_genes.itertuples(index=False):
        ens = gene.ensbtag
        sub = mapped_by_ens.get(ens, pd.DataFrame())
        all_sub = long_by_ens.get(ens, pd.DataFrame())
        if sub.empty:
            primary_rows.append(
                {
                    "ensbtag": ens,
                    "count_matrix_order": gene.count_matrix_order,
                    "mapping_status": "unresolved",
                    "best_match_rank": 99,
                    "primary_icow_gene_id": "",
                    "all_icow_gene_ids": "",
                    "entrez_gene_ids": semicolon(all_sub.get("entrez_gene_id", [])),
                    "match_methods": "",
                    "evidence_sources": semicolon(all_sub.get("evidence_source", [])),
                    "n_long_rows": int(len(all_sub)),
                    "n_icow_genes": 0,
                    "n_entrez_gene_ids": int(
                        len(
                            {
                                x
                                for x in all_sub.get("entrez_gene_id", pd.Series(dtype=str)).astype(str)
                                if x and x != "-"
                            }
                        )
                    ),
                }
            )
            continue

        min_rank = int(sub["match_rank"].min())
        best = sub[sub["match_rank"].eq(min_rank)]
        status = choose_status(best)
        primary_rows.append(
            {
                "ensbtag": ens,
                "count_matrix_order": gene.count_matrix_order,
                "mapping_status": status,
                "best_match_rank": min_rank,
                "primary_icow_gene_id": (
                    sorted(best["icow_gene_id"].astype(str).unique())[0]
                    if status
                    in {"exact", "exact_version_stripped", "multi_refseq_same_gene"}
                    else ""
                ),
                "all_icow_gene_ids": semicolon(best["icow_gene_id"]),
                "entrez_gene_ids": semicolon(best["entrez_gene_id"]),
                "match_methods": semicolon(best["match_methods"]),
                "evidence_sources": semicolon(best["evidence_source"]),
                "n_long_rows": int(len(all_sub)),
                "n_icow_genes": int(best["icow_gene_id"].nunique()),
                "n_entrez_gene_ids": int(
                    len({x for x in best["entrez_gene_id"].astype(str) if x and x != "-"})
                ),
            }
        )

    primary = pd.DataFrame(primary_rows)
    unmapped = primary[primary["mapping_status"].eq("unresolved")].copy()
    ambiguous = primary[primary["mapping_status"].eq("ambiguous_multi_gene")].copy()
    return long, primary, unmapped, ambiguous


def biomart_attempt() -> dict[str, object]:
    out = {"url": BIOMART_ATTEMPT_URL, "attempted_at": utc_now()}
    try:
        with urllib.request.urlopen(BIOMART_ATTEMPT_URL, timeout=30) as response:
            text = response.read(500).decode("utf-8", "replace")
            out["status"] = response.status
            out["first_500_chars"] = text
            out["usable"] = "Service unavailable" not in text and "attributes" in text
    except Exception as exc:  # noqa: BLE001
        out["error"] = repr(exc)
        out["usable"] = False
    return out




def main() -> None:
    args = parse_args()
    project_root = Path(args.project_root).resolve()
    stamp = datetime.now().strftime("%Y%m%d_%H%M")
    output_dir = (
        Path(args.output_dir)
        if args.output_dir
        else project_root / "results" / f"chunk2_gene_bridge_{stamp}"
    )
    if not output_dir.is_absolute():
        output_dir = project_root / output_dir
    resources_dir = (
        Path(args.resources_dir)
        if args.resources_dir
        else project_root / "resources" / f"chunk2_gene_mapping_{stamp}"
    )
    if not resources_dir.is_absolute():
        resources_dir = project_root / resources_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    resources_dir.mkdir(parents=True, exist_ok=True)

    source_meta = {"ensembl_gtf": source_metadata(ENSEMBL_GTF_URL)}
    source_meta.update({name: source_metadata(url) for name, url in NCBI_URLS.items()})
    source_meta["ensembl_mysql"] = {
        name: source_metadata(f"{ENSEMBL_MYSQL_BASE}/{name}")
        for name in ENSEMBL_MYSQL_FILES
    }

    gtf_path = resources_dir / "Bos_taurus.ARS-UCD1.2.108.gtf.gz"
    download_binary(ENSEMBL_GTF_URL, gtf_path, force=args.force_download)
    mysql_dir = resources_dir / "ensembl_mysql_bos_taurus_core_108_12"
    mysql_dir.mkdir(parents=True, exist_ok=True)
    for name in ENSEMBL_MYSQL_FILES:
        download_binary(
            f"{ENSEMBL_MYSQL_BASE}/{name}",
            mysql_dir / name,
            force=args.force_download,
        )
    filtered_paths = {
        "gene2ensembl": resources_dir / "gene2ensembl.Bos_taurus_9913.tsv.gz",
        "gene2refseq": resources_dir / "gene2refseq.Bos_taurus_9913.tsv.gz",
        "gene_refseq_uniprot": resources_dir
        / "gene_refseq_uniprotkb_collab.Bos_taurus_9913.tsv.gz",
        "gene_history": resources_dir / "gene_history.Bos_taurus_9913.tsv.gz",
        "gene_info": resources_dir / "Bos_taurus.gene_info.gz",
    }

    kept_rows = {
        "gene2ensembl": filter_ncbi_gzip(
            NCBI_URLS["gene2ensembl"],
            filtered_paths["gene2ensembl"],
            tax_col=0,
            force=args.force_download,
        ),
        "gene2refseq": filter_ncbi_gzip(
            NCBI_URLS["gene2refseq"],
            filtered_paths["gene2refseq"],
            tax_col=0,
            force=args.force_download,
        ),
        "gene_refseq_uniprot": filter_ncbi_gzip(
            NCBI_URLS["gene_refseq_uniprot"],
            filtered_paths["gene_refseq_uniprot"],
            tax_col=2,
            force=args.force_download,
        ),
        "gene_history": filter_ncbi_gzip(
            NCBI_URLS["gene_history"],
            filtered_paths["gene_history"],
            tax_col=0,
            force=args.force_download,
        ),
    }
    download_binary(NCBI_URLS["gene_info"], filtered_paths["gene_info"], force=args.force_download)

    cgtex_genes = read_count_gene_universe(project_root / COUNT_MATRIX)
    icow = load_icow_authority(project_root / ICOW_MODEL)
    gtf_genes, gtf_tx = parse_ensembl_gtf(gtf_path)
    mysql_tables = load_ensembl_mysql_tables(mysql_dir)
    gene2ensembl = read_ncbi_table(filtered_paths["gene2ensembl"])
    gene2refseq = read_ncbi_table(filtered_paths["gene2refseq"])
    refseq_uniprot = read_ncbi_table(filtered_paths["gene_refseq_uniprot"])
    gene_info = read_ncbi_table(filtered_paths["gene_info"])
    gene_history = read_ncbi_table(filtered_paths["gene_history"])

    long, primary, unmapped, ambiguous = build_bridge_from_ensembl_mysql(
        cgtex_genes,
        mysql_tables,
        gene_info,
        refseq_uniprot,
        icow,
    )

    cgtex_genes.to_csv(output_dir / "cgtex_gene_universe.tsv", sep="\t", index=False)
    icow.to_csv(output_dir / "icow_gene_authority.tsv", sep="\t", index=False)
    long.to_csv(output_dir / "gene_bridge_long.tsv", sep="\t", index=False)
    primary.to_csv(output_dir / "gene_bridge_primary.tsv", sep="\t", index=False)
    unmapped.to_csv(output_dir / "unmapped_ensbtag.tsv", sep="\t", index=False)
    ambiguous.to_csv(output_dir / "ambiguous_mappings.tsv", sep="\t", index=False)
    gtf_genes.to_csv(resources_dir / "ensembl108_gtf_gene_table.tsv", sep="\t", index=False)
    gtf_tx.to_csv(resources_dir / "ensembl108_gtf_transcript_peptide_table.tsv", sep="\t", index=False)
    mysql_tables["gene"].to_csv(
        resources_dir / "ensembl108_mysql_gene_table.tsv", sep="\t", index=False
    )
    mysql_tables["transcript"].to_csv(
        resources_dir / "ensembl108_mysql_transcript_table.tsv", sep="\t", index=False
    )
    mysql_tables["translation"].to_csv(
        resources_dir / "ensembl108_mysql_translation_table.tsv", sep="\t", index=False
    )

    resource_hashes = {
        "ensembl_gtf": sha256_file(gtf_path),
        **{
            f"ensembl_mysql/{name}": sha256_file(mysql_dir / name)
            for name in ENSEMBL_MYSQL_FILES
        },
        **{name: sha256_file(path) for name, path in filtered_paths.items()},
    }
    status_counts = primary["mapping_status"].value_counts().to_dict()
    nonambiguous_primary = primary[
        ~primary["mapping_status"].isin(["unresolved", "ambiguous_multi_gene"])
    ]
    unique_icow_nonambiguous: set[str] = set()
    for value in nonambiguous_primary["all_icow_gene_ids"].astype(str):
        unique_icow_nonambiguous.update(split_tokens(value))
    summary = {
        "created_at": datetime.now().replace(microsecond=0).isoformat(),
        "project_root": str(project_root),
        "output_dir": str(output_dir),
        "resources_dir": str(resources_dir),
        "inputs": {
            "count_matrix": COUNT_MATRIX,
            "icow_model": ICOW_MODEL,
            "ensembl_release": ENSEMBL_RELEASE,
            "tax_id": TAX_ID,
        },
        "input_hashes": {
            COUNT_MATRIX: sha256_file(project_root / COUNT_MATRIX),
            ICOW_MODEL: sha256_file(project_root / ICOW_MODEL),
        },
        "source_metadata": source_meta,
        "biomart_attempt": biomart_attempt(),
        "filtered_ncbi_rows": kept_rows,
        "resource_hashes": resource_hashes,
        "counts": {
            "cgtex_genes": int(len(cgtex_genes)),
            "icow_genes": int(len(icow)),
            "ensembl_gtf_genes": int(len(gtf_genes)),
            "ensembl_gtf_gene_overlap_with_cgtex": int(
                len(set(cgtex_genes["ensbtag"]) & set(gtf_genes["ensbtag"]))
            ),
            "gene2ensembl_rows": int(len(gene2ensembl)),
            "gene2refseq_rows": int(len(gene2refseq)),
            "gene_refseq_uniprot_rows": int(len(refseq_uniprot)),
            "gene_info_rows": int(len(gene_info)),
            "gene_history_rows": int(len(gene_history)),
            "ensembl_mysql_gene_rows": int(len(mysql_tables["gene"])),
            "ensembl_mysql_transcript_rows": int(len(mysql_tables["transcript"])),
            "ensembl_mysql_translation_rows": int(len(mysql_tables["translation"])),
            "ensembl_mysql_object_xref_rows": int(len(mysql_tables["object_xref"])),
            "ensembl_mysql_xref_rows": int(len(mysql_tables["xref"])),
            "gene_bridge_long_rows": int(len(long)),
            "gene_bridge_primary_rows": int(len(primary)),
            "cgtex_genes_with_nonambiguous_icow_mapping": int(
                len(nonambiguous_primary)
            ),
            "cgtex_genes_with_single_primary_assignment": int(
                primary["primary_icow_gene_id"].astype(str).ne("").sum()
            ),
            "unique_icow_genes_covered_nonambiguous": int(
                len(unique_icow_nonambiguous)
            ),
            "unique_icow_genes_total": int(len(icow)),
            "unresolved_genes": int(primary["mapping_status"].eq("unresolved").sum()),
            "ambiguous_multi_gene": int(
                primary["mapping_status"].eq("ambiguous_multi_gene").sum()
            ),
        },
        "mapping_status_counts": status_counts,
        "match_method_counts": long["match_methods"].value_counts().to_dict(),
    }
    (output_dir / "mapping_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(output_dir)


if __name__ == "__main__":
    main()
