#!/usr/bin/env python3
"""Phased genotype decoding and deterministic haplotype classification."""

from __future__ import annotations

import argparse
import re
import csv
import json
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Optional, Sequence

from validate_inputs import validate_population_overlap


class HaplotypeError(ValueError):
    """Raised when phased genotype data cannot define a haplotype."""


def decode_gt(gt: str, alleles: Sequence[str]) -> tuple[Optional[str], Optional[str]]:
    if "/" in gt or "|" not in gt:
        raise HaplotypeError(f"unphased genotype: {gt}")
    parts = gt.split("|")
    if len(parts) != 2:
        raise HaplotypeError(f"expected diploid phased genotype: {gt}")
    decoded: list[Optional[str]] = []
    for part in parts:
        if part == ".":
            decoded.append(None)
            continue
        if not re.fullmatch(r"\d+", part):
            raise HaplotypeError(f"invalid allele index: {part}")
        index = int(part)
        if index >= len(alleles):
            raise HaplotypeError(f"allele index {index} outside allele list")
        decoded.append(alleles[index])
    return decoded[0], decoded[1]


@dataclass(frozen=True)
class HaplotypeClassification:
    sequence_to_name: dict[str, str]
    full_counts: dict[str, int]
    display_counts: dict[str, int]
    network_sequences: dict[str, str]


@dataclass(frozen=True)
class ExtractedHaplotypes:
    variants: list[dict]
    sample_sequences: dict[str, tuple[Optional[str], Optional[str]]]
    audit: dict


def assign_haplotype_names(
    sequences: Iterable[str],
    min_display_frequency: float = 0.01,
    max_display: int = 12,
) -> HaplotypeClassification:
    if not 0 <= min_display_frequency <= 1:
        raise HaplotypeError("min_display_frequency must be between 0 and 1")
    if max_display < 1:
        raise HaplotypeError("max_display must be >= 1")
    counts = Counter(sequences)
    if not counts:
        raise HaplotypeError("no complete chromosome haplotypes")
    ordered = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    sequence_to_name = {sequence: f"Hap{index}" for index, (sequence, _) in enumerate(ordered, 1)}
    full_counts = {sequence_to_name[sequence]: count for sequence, count in ordered}
    total = sum(counts.values())
    displayed = [
        sequence
        for sequence, count in ordered
        if count / total >= min_display_frequency
    ][:max_display]
    display_counts = {
        sequence_to_name[sequence]: counts[sequence] for sequence in displayed
    }
    other = total - sum(display_counts.values())
    if other:
        display_counts["Other"] = other
    network_sequences = {
        sequence_to_name[sequence]: sequence for sequence in displayed
    }
    return HaplotypeClassification(
        sequence_to_name=sequence_to_name,
        full_counts=full_counts,
        display_counts=display_counts,
        network_sequences=network_sequences,
    )


def make_diplotype(hap1: Optional[str], hap2: Optional[str]) -> str:
    if not hap1 or not hap2:
        raise HaplotypeError("missing haplotype cannot define a diplotype")

    def key(name: str) -> tuple[int, str]:
        match = re.fullmatch(r"Hap(\d+)", name)
        return (int(match.group(1)), name) if match else (10**9, name)

    left, right = sorted((hap1, hap2), key=key)
    return f"{left}/{right}"


def extract_from_query_rows(
    samples: Sequence[str], rows: Iterable[Sequence[str]]
) -> ExtractedHaplotypes:
    chromosome_alleles = {
        sample: [[], []] for sample in samples
    }
    valid = {sample: [True, True] for sample in samples}
    variants: list[dict] = []
    for variant_index, row in enumerate(rows, start=1):
        if len(row) != 5 + len(samples):
            raise HaplotypeError(
                f"query row {variant_index} has {len(row)} fields; expected {5 + len(samples)}"
            )
        chromosome, position, variant_id, ref, alt = row[:5]
        allele_list = [ref] + alt.split(",")
        variants.append(
            {
                "index": variant_index,
                "chromosome": chromosome,
                "position": int(position),
                "variant_id": variant_id or f"{chromosome}:{position}:{ref}:{alt}",
                "ref": ref,
                "alt": alt,
            }
        )
        for sample, gt in zip(samples, row[5:]):
            decoded = decode_gt(gt, allele_list)
            for chromosome_index, allele in enumerate(decoded):
                if allele is None:
                    valid[sample][chromosome_index] = False
                else:
                    chromosome_alleles[sample][chromosome_index].append(allele)
    sample_sequences: dict[str, tuple[Optional[str], Optional[str]]] = {}
    complete = 0
    for sample in samples:
        result: list[Optional[str]] = []
        for chromosome_index in (0, 1):
            if valid[sample][chromosome_index] and variants:
                sequence = "".join(chromosome_alleles[sample][chromosome_index])
                complete += 1
                result.append(sequence)
            else:
                result.append(None)
        sample_sequences[sample] = (result[0], result[1])
    total_chromosomes = 2 * len(samples)
    return ExtractedHaplotypes(
        variants=variants,
        sample_sequences=sample_sequences,
        audit={
            "sample_count": len(samples),
            "variant_count": len(variants),
            "total_chromosomes": total_chromosomes,
            "complete_chromosomes": complete,
            "excluded_chromosomes": total_chromosomes - complete,
        },
    )


def _write_tsv(path: Path, fieldnames: Sequence[str], rows: Iterable[Mapping]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_haplotype_outputs(
    extracted: ExtractedHaplotypes,
    output_dir: str | Path,
    min_display_frequency: float = 0.01,
    max_display: int = 12,
    population_map: Optional[Mapping[str, str]] = None,
) -> dict:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    complete_sequences = [
        sequence
        for pair in extracted.sample_sequences.values()
        for sequence in pair
        if sequence is not None
    ]
    classification = assign_haplotype_names(
        complete_sequences,
        min_display_frequency=min_display_frequency,
        max_display=max_display,
    )
    total = len(complete_sequences)
    sequence_by_name = {
        name: sequence for sequence, name in classification.sequence_to_name.items()
    }
    displayed_names = set(classification.network_sequences)
    frequency_rows = []
    for name, count in classification.full_counts.items():
        frequency_rows.append(
            {
                "haplotype": name,
                "sequence": sequence_by_name[name],
                "count": count,
                "frequency": count / total,
                "display_category": name if name in displayed_names else "Other",
            }
        )
    _write_tsv(
        output_dir / "haplotype_frequency.tsv",
        ["haplotype", "sequence", "count", "frequency", "display_category"],
        frequency_rows,
    )
    display_rows = [
        {"category": name, "count": count, "frequency": count / total}
        for name, count in classification.display_counts.items()
    ]
    _write_tsv(
        output_dir / "haplotype_display_frequency.tsv",
        ["category", "count", "frequency"],
        display_rows,
    )
    positions = [variant["position"] for variant in extracted.variants]
    matrix_rows = []
    for name, sequence in classification.network_sequences.items():
        for position, allele in zip(positions, sequence):
            matrix_rows.append({"haplotype": name, "position": position, "allele": allele})
    _write_tsv(
        output_dir / "haplotype_matrix.tsv",
        ["haplotype", "position", "allele"],
        matrix_rows,
    )
    _write_tsv(
        output_dir / "variants.tsv",
        ["index", "chromosome", "position", "variant_id", "ref", "alt"],
        extracted.variants,
    )
    sample_rows = []
    for sample, pair in extracted.sample_sequences.items():
        names = [classification.sequence_to_name.get(sequence, "") if sequence else "" for sequence in pair]
        diplotype = make_diplotype(names[0], names[1]) if all(names) else ""
        sample_rows.append(
            {"sample_id": sample, "hap1": names[0], "hap2": names[1], "diplotype": diplotype}
        )
    _write_tsv(
        output_dir / "sample_haplotypes.tsv",
        ["sample_id", "hap1", "hap2", "diplotype"],
        sample_rows,
    )
    with (output_dir / "network_haplotypes.fasta").open("w", encoding="utf-8") as handle:
        for name, sequence in classification.network_sequences.items():
            handle.write(f">{name}\n{sequence}\n")

    population_result = {"status": "unavailable", "overlap_count": 0}
    if population_map is not None:
        population_result = validate_population_overlap(extracted.sample_sequences, population_map)
        pop_counts: Counter[tuple[str, str]] = Counter()
        for sample, pair in extracted.sample_sequences.items():
            population = population_map.get(sample)
            if not population:
                continue
            for sequence in pair:
                if sequence:
                    pop_counts[(population, classification.sequence_to_name[sequence])] += 1
        population_totals = Counter()
        for (population, _), count in pop_counts.items():
            population_totals[population] += count
        population_rows = [
            {
                "population": population,
                "haplotype": haplotype,
                "count": count,
                "frequency": count / population_totals[population],
            }
            for (population, haplotype), count in sorted(pop_counts.items())
        ]
        _write_tsv(
            output_dir / "population_frequency.tsv",
            ["population", "haplotype", "count", "frequency"],
            population_rows,
        )
    audit = dict(extracted.audit)
    audit["population"] = population_result
    with (output_dir / "haplotype_audit.json").open("w", encoding="utf-8") as handle:
        json.dump(audit, handle, indent=2, sort_keys=True)
    return {
        "variant_count": len(extracted.variants),
        "sample_count": len(extracted.sample_sequences),
        "complete_chromosomes": extracted.audit["complete_chromosomes"],
        "unique_haplotypes": len(classification.full_counts),
        "display_haplotypes": len(classification.network_sequences),
        "population_status": population_result["status"],
    }


def _load_population_map(path: Optional[Path]) -> Optional[dict[str, str]]:
    if path is None:
        return None
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter="\t")
        rows = list(reader)
    if rows and rows[0][:2] == ["sample_id", "population"]:
        rows = rows[1:]
    return {row[0]: row[1] for row in rows if len(row) >= 2 and row[0] and row[1]}


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples-file", required=True, type=Path)
    parser.add_argument("--query-file", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--population-map", type=Path)
    parser.add_argument("--min-display-frequency", type=float, default=0.01)
    parser.add_argument("--max-display", type=int, default=12)
    args = parser.parse_args(argv)
    samples = [
        line.strip()
        for line in args.samples_file.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    with args.query_file.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    try:
        extracted = extract_from_query_rows(samples, rows)
        if not extracted.variants:
            raise HaplotypeError("haplotype locus contains no variants")
        summary = write_haplotype_outputs(
            extracted,
            args.output_dir,
            min_display_frequency=args.min_display_frequency,
            max_display=args.max_display,
            population_map=_load_population_map(args.population_map),
        )
        with (args.output_dir / "summary.json").open("w", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=2, sort_keys=True)
    except (HaplotypeError, OSError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
