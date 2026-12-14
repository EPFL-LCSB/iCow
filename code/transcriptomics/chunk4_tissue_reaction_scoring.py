#!/usr/bin/env python3
"""Chunk 4 tissue reaction scoring from iCow GPR rules."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import scipy.io as sio


DEFAULT_MODEL = "iCowV25.mat"

CLASS_SCORE = {
    "absent": 0.0,
    "uncertain": 0.5,
    "high_confidence": 1.0,
    "unknown": None,
}


@dataclass
class EvalResult:
    support_class: str
    support_score: float | None
    cpm_score: float | None
    genes: set[str]
    unknown_genes: set[str]
    absent_genes: set[str]
    uncertain_genes: set[str]
    high_confidence_genes: set[str]


class GprParser:
    def __init__(self, text: str):
        self.text = text or ""
        self.tokens = self._tokenize(self.text)
        self.pos = 0

    @staticmethod
    def _tokenize(text: str) -> list[str]:
        return re.findall(r"\(|\)|\bAND\b|\bOR\b|\band\b|\bor\b|[^\s()]+", text)

    def parse(self):
        if not self.tokens:
            return None
        node = self._parse_or()
        if self.pos != len(self.tokens):
            raise ValueError(
                f"Unexpected token {self.tokens[self.pos]!r} at position {self.pos}"
            )
        return node

    def _parse_or(self):
        node = self._parse_and()
        children = [node]
        while self._peek_lower() == "or":
            self.pos += 1
            children.append(self._parse_and())
        if len(children) == 1:
            return node
        return ("or", children)

    def _parse_and(self):
        node = self._parse_factor()
        children = [node]
        while self._peek_lower() == "and":
            self.pos += 1
            children.append(self._parse_factor())
        if len(children) == 1:
            return node
        return ("and", children)

    def _parse_factor(self):
        token = self._peek()
        if token is None:
            raise ValueError("Unexpected end of GPR")
        if token == "(":
            self.pos += 1
            node = self._parse_or()
            if self._peek() != ")":
                raise ValueError("Missing closing parenthesis")
            self.pos += 1
            return node
        if token == ")":
            raise ValueError("Unexpected closing parenthesis")
        if token.lower() in {"and", "or"}:
            raise ValueError(f"Unexpected operator {token!r}")
        self.pos += 1
        return ("gene", token)

    def _peek(self):
        if self.pos >= len(self.tokens):
            return None
        return self.tokens[self.pos]

    def _peek_lower(self):
        token = self._peek()
        return None if token is None else token.lower()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Score iCow reactions from tissue-specific GPR expression evidence.")
    parser.add_argument("--project-root", default=".")
    parser.add_argument("--model", default=DEFAULT_MODEL)
    parser.add_argument("--expression", required=True)
    parser.add_argument("--output-dir", default=None)
    parser.add_argument("--tissue", default="Liver")
    parser.add_argument("--output-prefix", default=None)
    return parser.parse_args()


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
    if text.lower() in {"nan", "none", "[]"}:
        return ""
    return text


def mat_vector(model, field: str) -> list[str]:
    return [normalize_mat_value(value) for value in np.atleast_1d(getattr(model, field))]


def load_model(path: Path) -> dict[str, object]:
    model = sio.loadmat(path, squeeze_me=True, struct_as_record=False)["iCow"]
    return {
        "rxns": mat_vector(model, "rxns"),
        "rxn_names": mat_vector(model, "rxnNames"),
        "gr_rules": mat_vector(model, "grRules"),
        "genes": mat_vector(model, "genes"),
        "rxn_gene_mat": model.rxnGeneMat,
    }


def load_expression(path: Path) -> dict[str, dict[str, object]]:
    df = pd.read_csv(path, sep="\t")
    required = {
        "icow_gene_id",
        "expression_class",
        "median_cpm",
        "median_logcpm",
        "detection_prevalence_cpm_gt_floor",
        "ensbtag_sources",
        "mapping_statuses",
    }
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(f"Expression table missing required columns: {missing}")
    return {
        row["icow_gene_id"]: row.to_dict()
        for _, row in df.iterrows()
        if isinstance(row["icow_gene_id"], str) and row["icow_gene_id"]
    }


def union_results(children: Iterable[EvalResult]) -> EvalResult:
    children = list(children)
    return EvalResult(
        support_class="",
        support_score=None,
        cpm_score=None,
        genes=set().union(*(child.genes for child in children)),
        unknown_genes=set().union(*(child.unknown_genes for child in children)),
        absent_genes=set().union(*(child.absent_genes for child in children)),
        uncertain_genes=set().union(*(child.uncertain_genes for child in children)),
        high_confidence_genes=set().union(
            *(child.high_confidence_genes for child in children)
        ),
    )


def eval_node(node, expr: dict[str, dict[str, object]]) -> EvalResult:
    kind = node[0]
    if kind == "gene":
        gene = node[1]
        row = expr.get(gene)
        if row is None:
            return EvalResult(
                support_class="unknown",
                support_score=None,
                cpm_score=None,
                genes={gene},
                unknown_genes={gene},
                absent_genes=set(),
                uncertain_genes=set(),
                high_confidence_genes=set(),
            )
        cls = str(row["expression_class"])
        score = CLASS_SCORE.get(cls)
        cpm = float(row["median_cpm"]) if pd.notna(row["median_cpm"]) else None
        return EvalResult(
            support_class=cls,
            support_score=score,
            cpm_score=cpm,
            genes={gene},
            unknown_genes=set(),
            absent_genes={gene} if cls == "absent" else set(),
            uncertain_genes={gene} if cls == "uncertain" else set(),
            high_confidence_genes={gene} if cls == "high_confidence" else set(),
        )

    op = kind
    child_results = [eval_node(child, expr) for child in node[1]]
    result = union_results(child_results)
    classes = [child.support_class for child in child_results]
    child_cpms = [child.cpm_score for child in child_results]

    if op == "and":
        if "absent" in classes:
            cls = "absent"
        elif "unknown" in classes:
            cls = "unknown"
        elif "uncertain" in classes:
            cls = "uncertain"
        else:
            cls = "high_confidence"
        cpm_score = None if any(cpm is None for cpm in child_cpms) else min(child_cpms)
    elif op == "or":
        if "high_confidence" in classes:
            cls = "high_confidence"
        elif "uncertain" in classes:
            cls = "uncertain"
        elif "unknown" in classes:
            cls = "unknown"
        else:
            cls = "absent"
        known_cpms = [cpm for cpm in child_cpms if cpm is not None]
        cpm_score = max(known_cpms) if known_cpms else None
    else:
        raise ValueError(f"Unknown GPR operation {op!r}")

    result.support_class = cls
    result.support_score = CLASS_SCORE[cls]
    result.cpm_score = cpm_score
    return result


def extract_genes_from_node(node) -> list[str]:
    if node is None:
        return []
    if node[0] == "gene":
        return [node[1]]
    genes: list[str] = []
    for child in node[1]:
        genes.extend(extract_genes_from_node(child))
    return genes


def slugify(value: str) -> str:
    slug = re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_").lower()
    return slug or "tissue"


def semicolon(values: Iterable[str]) -> str:
    return ";".join(sorted({str(v) for v in values if str(v)}))


def matrix_gene_ids(rxn_gene_mat, genes: list[str], row_index: int) -> list[str]:
    row = rxn_gene_mat[row_index]
    if hasattr(row, "nonzero"):
        cols = row.nonzero()[1] if len(row.nonzero()) > 1 else row.nonzero()[0]
    else:
        cols = np.where(np.asarray(row).ravel() != 0)[0]
    return [genes[int(col)] for col in cols]




def main() -> None:
    args = parse_args()
    project_root = Path(args.project_root).resolve()
    model_path = project_root / args.model
    expr_path = project_root / args.expression
    output_prefix = args.output_prefix or slugify(args.tissue)

    if args.output_dir:
        output_dir = Path(args.output_dir)
        if not output_dir.is_absolute():
            output_dir = project_root / output_dir
    else:
        stamp = datetime.now().strftime("%Y%m%d_%H%M")
        output_dir = (
            project_root
            / "results"
            / f"chunk4_reaction_scoring_{stamp}_{output_prefix}"
        )
    output_dir.mkdir(parents=True, exist_ok=True)

    model = load_model(model_path)
    expr = load_expression(expr_path)
    rxns = model["rxns"]
    rxn_names = model["rxn_names"]
    gr_rules = model["gr_rules"]
    genes = model["genes"]
    rxn_gene_mat = model["rxn_gene_mat"]

    score_rows: list[dict[str, object]] = []
    evidence_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []

    for idx, rxn_id in enumerate(rxns):
        gr_rule = gr_rules[idx] if idx < len(gr_rules) else ""
        rxn_name = rxn_names[idx] if idx < len(rxn_names) else ""
        matrix_genes = matrix_gene_ids(rxn_gene_mat, genes, idx)
        has_matrix_gpr = len(matrix_genes) > 0
        has_text_gpr = bool(gr_rule.strip())

        parse_status = "ok"
        parse_error = ""
        text_genes: list[str] = []
        result: EvalResult | None = None

        if not has_text_gpr and not has_matrix_gpr:
            parse_status = "non_gpr"
            support_class = "non_gpr"
            support_score = None
            cpm_score = None
            result = EvalResult(
                support_class="non_gpr",
                support_score=None,
                cpm_score=None,
                genes=set(),
                unknown_genes=set(),
                absent_genes=set(),
                uncertain_genes=set(),
                high_confidence_genes=set(),
            )
        elif not has_text_gpr and has_matrix_gpr:
            parse_status = "matrix_only_gpr"
            node = ("or", [("gene", gene) for gene in matrix_genes])
            text_genes = list(matrix_genes)
            result = eval_node(node, expr)
            support_class = result.support_class
            support_score = result.support_score
            cpm_score = result.cpm_score
        else:
            try:
                node = GprParser(gr_rule).parse()
                text_genes = extract_genes_from_node(node)
                result = eval_node(node, expr)
                support_class = result.support_class
                support_score = result.support_score
                cpm_score = result.cpm_score
            except Exception as exc:  # noqa: BLE001 - audit parser failures.
                parse_status = "parse_failure"
                parse_error = repr(exc)
                support_class = "parse_failure"
                support_score = None
                cpm_score = None
                result = EvalResult(
                    support_class="parse_failure",
                    support_score=None,
                    cpm_score=None,
                    genes=set(matrix_genes),
                    unknown_genes=set(matrix_genes),
                    absent_genes=set(),
                    uncertain_genes=set(),
                    high_confidence_genes=set(),
                )

        unique_text_genes = sorted(set(text_genes))
        matrix_gene_set = set(matrix_genes)
        text_gene_set = set(unique_text_genes)
        audit_rows.append(
            {
                "rxn_index": idx + 1,
                "rxn_id": rxn_id,
                "parse_status": parse_status,
                "parse_error": parse_error,
                "has_text_gpr": has_text_gpr,
                "has_matrix_gpr": has_matrix_gpr,
                "n_text_gene_mentions": len(text_genes),
                "n_unique_text_genes": len(unique_text_genes),
                "n_matrix_genes": len(matrix_genes),
                "text_minus_matrix_genes": semicolon(text_gene_set - matrix_gene_set),
                "matrix_minus_text_genes": semicolon(matrix_gene_set - text_gene_set),
                "gr_rule": gr_rule,
            }
        )

        known_genes = result.genes - result.unknown_genes if result else set()
        score_rows.append(
            {
                "rxn_index": idx + 1,
                "rxn_id": rxn_id,
                "rxn_name": rxn_name,
                "tissue": args.tissue,
        "output_prefix": output_prefix,
                "reaction_support_class": support_class,
                "reaction_support_score": support_score,
                "reaction_median_cpm_gpr_score": cpm_score,
                "parse_status": parse_status,
                "has_gpr": has_matrix_gpr or has_text_gpr,
                "n_gpr_genes": len(result.genes) if result else 0,
                "n_known_genes": len(known_genes),
                "n_unknown_genes": len(result.unknown_genes) if result else 0,
                "n_high_confidence_genes": len(result.high_confidence_genes)
                if result
                else 0,
                "n_uncertain_genes": len(result.uncertain_genes) if result else 0,
                "n_absent_genes": len(result.absent_genes) if result else 0,
                "high_confidence_genes": semicolon(result.high_confidence_genes)
                if result
                else "",
                "uncertain_genes": semicolon(result.uncertain_genes) if result else "",
                "absent_genes": semicolon(result.absent_genes) if result else "",
                "unknown_genes": semicolon(result.unknown_genes) if result else "",
                "gr_rule": gr_rule,
            }
        )

        for gene in sorted(result.genes if result else []):
            row = expr.get(gene)
            cls = "unknown" if row is None else row["expression_class"]
            evidence_rows.append(
                {
                    "rxn_index": idx + 1,
                    "rxn_id": rxn_id,
                    "rxn_name": rxn_name,
                    "icow_gene_id": gene,
                    "gene_expression_class": cls,
                    "gene_support_score": CLASS_SCORE.get(str(cls)),
                    "median_cpm": None if row is None else row["median_cpm"],
                    "median_logcpm": None if row is None else row["median_logcpm"],
                    "detection_prevalence_cpm_gt_floor": None
                    if row is None
                    else row["detection_prevalence_cpm_gt_floor"],
                    "ensbtag_sources": "" if row is None else row["ensbtag_sources"],
                    "mapping_statuses": "" if row is None else row["mapping_statuses"],
                    "gr_rule": gr_rule,
                }
            )

    scores = pd.DataFrame(score_rows)
    evidence = pd.DataFrame(evidence_rows)
    audit = pd.DataFrame(audit_rows)

    scores.to_csv(
        output_dir / f"{output_prefix}_reaction_expression_scores.tsv", sep="\t", index=False
    )
    evidence.to_csv(
        output_dir / f"{output_prefix}_reaction_gene_evidence.tsv", sep="\t", index=False
    )
    audit.to_csv(output_dir / f"{output_prefix}_gpr_parse_audit.tsv", sep="\t", index=False)

    gpr_scores = scores[
        scores["has_gpr"] & ~scores["parse_status"].eq("parse_failure")
    ]
    summary = {
        "created_at": datetime.now().replace(microsecond=0).isoformat(),
        "project_root": str(project_root),
        "model": args.model,
        "model_sha256": sha256_file(model_path),
        "expression": args.expression,
        "expression_sha256": sha256_file(expr_path),
        "tissue": args.tissue,
        "output_prefix": output_prefix,
        "defaults": {
            "and_rule": "min",
            "or_rule": "max",
            "high_confidence_gene_score": 1.0,
            "uncertain_gene_score": 0.5,
            "absent_gene_score": 0.0,
            "unknown_gene_score": None,
            "unknown_policy": "not_coerced_to_zero",
        },
        "counts": {
            "reactions_total": int(len(scores)),
            "gpr_reactions": int(scores["has_gpr"].sum()),
            "non_gpr_reactions": int((~scores["has_gpr"]).sum()),
            "parse_failures": int(scores["parse_status"].eq("parse_failure").sum()),
            "matrix_only_gpr_reactions": int(
                scores["parse_status"].eq("matrix_only_gpr").sum()
            ),
            "high_confidence_reactions": int(
                gpr_scores["reaction_support_class"].eq("high_confidence").sum()
            ),
            "uncertain_reactions": int(
                gpr_scores["reaction_support_class"].eq("uncertain").sum()
            ),
            "absent_reactions": int(
                gpr_scores["reaction_support_class"].eq("absent").sum()
            ),
            "unknown_reactions": int(
                gpr_scores["reaction_support_class"].eq("unknown").sum()
            ),
            "reaction_gene_evidence_rows": int(len(evidence)),
            "unique_genes_in_gprs": int(evidence["icow_gene_id"].nunique())
            if len(evidence)
            else 0,
            "unique_unknown_genes_in_gprs": int(
                evidence.loc[
                    evidence["gene_expression_class"].eq("unknown"), "icow_gene_id"
                ].nunique()
            )
            if len(evidence)
            else 0,
        },
        "reaction_support_class_counts": scores[
            "reaction_support_class"
        ].value_counts(dropna=False).to_dict(),
        "parse_status_counts": scores["parse_status"].value_counts(dropna=False).to_dict(),
    }
    (output_dir / "reaction_scoring_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(output_dir)


if __name__ == "__main__":
    main()
