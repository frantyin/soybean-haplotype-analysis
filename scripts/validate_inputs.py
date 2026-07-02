#!/usr/bin/env python3
"""Validate soybean haplotype manifests and optional population metadata."""

from __future__ import annotations

import argparse
import csv
import json
import re
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable, Mapping, Optional, Sequence


REQUIRED_COLUMNS = (
    "gene_id",
    "annotation_id",
    "assembly",
    "chromosome",
    "start",
    "end",
    "strand",
    "upstream_bp",
    "downstream_bp",
    "hap_start",
    "hap_end",
)


class ManifestError(ValueError):
    """Raised when a gene manifest violates its public contract."""


@dataclass(frozen=True)
class GeneRecord:
    gene_id: str
    annotation_id: str
    assembly: str
    chromosome: str
    start: int
    end: int
    strand: str
    upstream_bp: int
    downstream_bp: int
    ld_start: int
    ld_end: int
    hap_start: int
    hap_end: int

    def to_dict(self) -> dict:
        return asdict(self)


def normalize_chromosome(value: str) -> str:
    text = value.strip()
    full = re.fullmatch(r"glyma\.Wm82\.gnm2\.Gm(\d{1,2})", text, re.I)
    short = re.fullmatch(r"(?:chr)?(?:Gm)?(\d{1,2})", text, re.I)
    match = full or short
    if not match:
        raise ManifestError(f"unsupported chromosome: {value!r}")
    number = int(match.group(1))
    if not 1 <= number <= 20:
        raise ManifestError(f"soybean chromosome must be 1-20: {value!r}")
    return f"glyma.Wm82.gnm2.Gm{number:02d}"


def _parse_nonnegative(row: Mapping[str, str], key: str, line: int) -> int:
    try:
        value = int(row[key])
    except (KeyError, TypeError, ValueError) as exc:
        raise ManifestError(f"line {line}: {key} must be an integer") from exc
    if value < 0:
        raise ManifestError(f"line {line}: {key} must be nonnegative")
    return value


def load_gene_manifest(
    path: str | Path, expected_assembly: str, hap_flank_bp: int
) -> list[GeneRecord]:
    path = Path(path)
    if hap_flank_bp < 0:
        raise ManifestError("hap_flank_bp must be nonnegative")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = [name for name in REQUIRED_COLUMNS if name not in (reader.fieldnames or [])]
        if missing:
            raise ManifestError(f"missing manifest columns: {', '.join(missing)}")
        records: list[GeneRecord] = []
        seen: set[str] = set()
        for line, row in enumerate(reader, start=2):
            gene_id = (row.get("gene_id") or "").strip()
            if not gene_id:
                raise ManifestError(f"line {line}: gene_id is required")
            if not re.fullmatch(r"[A-Za-z0-9._-]+", gene_id):
                raise ManifestError(f"line {line}: unsafe gene_id {gene_id!r}")
            if gene_id in seen:
                raise ManifestError(f"line {line}: duplicate gene_id {gene_id}")
            seen.add(gene_id)
            assembly = (row.get("assembly") or "").strip()
            if assembly != expected_assembly:
                raise ManifestError(
                    f"line {line}: assembly mismatch: {assembly!r} != {expected_assembly!r}"
                )
            start = _parse_nonnegative(row, "start", line)
            end = _parse_nonnegative(row, "end", line)
            if start < 1 or start > end:
                raise ManifestError(f"line {line}: start must be <= end and >= 1")
            upstream = _parse_nonnegative(row, "upstream_bp", line)
            downstream = _parse_nonnegative(row, "downstream_bp", line)
            strand = (row.get("strand") or "").strip()
            if strand not in {"+", "-"}:
                raise ManifestError(f"line {line}: strand must be + or -")
            raw_hap_start = (row.get("hap_start") or "").strip()
            raw_hap_end = (row.get("hap_end") or "").strip()
            if bool(raw_hap_start) != bool(raw_hap_end):
                raise ManifestError(f"line {line}: hap_start and hap_end must both be set")
            if raw_hap_start:
                hap_start = int(raw_hap_start)
                hap_end = int(raw_hap_end)
                if hap_start < 1 or hap_start > hap_end:
                    raise ManifestError(f"line {line}: invalid haplotype interval")
            else:
                hap_start = max(1, start - hap_flank_bp)
                hap_end = end + hap_flank_bp
            records.append(
                GeneRecord(
                    gene_id=gene_id,
                    annotation_id=(row.get("annotation_id") or "").strip(),
                    assembly=assembly,
                    chromosome=normalize_chromosome(row["chromosome"]),
                    start=start,
                    end=end,
                    strand=strand,
                    upstream_bp=upstream,
                    downstream_bp=downstream,
                    ld_start=max(1, start - upstream),
                    ld_end=end + downstream,
                    hap_start=hap_start,
                    hap_end=hap_end,
                )
            )
    if not records:
        raise ManifestError("manifest contains no genes")
    return records


def validate_population_overlap(
    vcf_samples: Iterable[str], population_map: Mapping[str, str]
) -> dict:
    samples = set(vcf_samples)
    overlap = samples.intersection(population_map)
    coverage = len(overlap) / len(samples) if samples else 0.0
    if not overlap:
        status = "unavailable"
    elif coverage < 0.9:
        status = "warning"
    else:
        status = "verified"
    return {
        "status": status,
        "vcf_sample_count": len(samples),
        "metadata_sample_count": len(population_map),
        "overlap_count": len(overlap),
        "coverage": coverage,
    }


def validate_gene_contigs(
    genes: Iterable[GeneRecord], contigs: Iterable[str]
) -> dict[str, str]:
    available: dict[str, str] = {}
    for contig in contigs:
        try:
            available.setdefault(normalize_chromosome(contig), contig)
        except ManifestError:
            continue
    missing = sorted({gene.chromosome for gene in genes if gene.chromosome not in available})
    if missing:
        raise ManifestError(f"gene chromosome not present in VCF: {', '.join(missing)}")
    return {gene.chromosome: available[gene.chromosome] for gene in genes}


def validate_gff3_gene_coverage(path: str | Path, genes: Iterable[GeneRecord]) -> int:
    targets = list(genes)
    matched: set[str] = set()
    with Path(path).open(encoding="utf-8-sig") as handle:
        for raw_line in handle:
            if raw_line.startswith("#") or not raw_line.strip():
                continue
            fields = raw_line.rstrip("\n\r").split("\t")
            if len(fields) < 9:
                continue
            try:
                chromosome = normalize_chromosome(fields[0])
            except ManifestError:
                continue
            attributes = fields[8]
            for gene in targets:
                identifiers = [gene.gene_id, gene.annotation_id]
                if chromosome == gene.chromosome and any(
                    identifier and identifier in attributes for identifier in identifiers
                ):
                    matched.add(gene.gene_id)
    missing = sorted(gene.gene_id for gene in targets if gene.gene_id not in matched)
    if missing:
        raise ManifestError(f"GFF3 missing matching gene records: {', '.join(missing)}")
    return len(matched)


def _write_validated_manifest(
    genes: Sequence[GeneRecord], output_json: Path, output_tsv: Path,
    contig_mapping: Optional[Mapping[str, str]] = None,
) -> None:
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_json.open("w", encoding="utf-8") as handle:
        json.dump({"coordinate_system": "1-based-inclusive", "genes": [g.to_dict() for g in genes]}, handle, indent=2)
    fields = [
        "gene_id",
        "annotation_id",
        "assembly",
        "chromosome",
        "start",
        "end",
        "strand",
        "upstream_bp",
        "downstream_bp",
        "ld_start",
        "ld_end",
        "hap_start",
        "hap_end",
        "vcf_chromosome",
    ]
    _write_rows = []
    for gene in genes:
        row = gene.to_dict()
        row["vcf_chromosome"] = (contig_mapping or {}).get(gene.chromosome, gene.chromosome)
        _write_rows.append(row)
    with output_tsv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(_write_rows)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--hap-flank-bp", type=int, default=2000)
    parser.add_argument("--contig", action="append", default=[])
    parser.add_argument("--contigs-file", type=Path)
    parser.add_argument("--gff3", type=Path)
    parser.add_argument("--output-json", required=True, type=Path)
    parser.add_argument("--output-tsv", required=True, type=Path)
    args = parser.parse_args(argv)
    contigs = list(args.contig)
    if args.contigs_file:
        contigs.extend(
            line.strip() for line in args.contigs_file.read_text(encoding="utf-8").splitlines() if line.strip()
        )
    try:
        genes = load_gene_manifest(args.manifest, args.assembly, args.hap_flank_bp)
        mapping = validate_gene_contigs(genes, contigs) if contigs else None
        if args.gff3:
            validate_gff3_gene_coverage(args.gff3, genes)
        _write_validated_manifest(genes, args.output_json, args.output_tsv, mapping)
    except (ManifestError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
