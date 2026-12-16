#!/usr/bin/env python3
"""Reproducible run fingerprints and research status aggregation."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Iterable, Mapping


def _hash_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_fingerprint(paths: Iterable[str | Path], parameters: Mapping) -> str:
    inputs = []
    for raw_path in paths:
        path = Path(raw_path).resolve()
        stat = path.stat()
        inputs.append(
            {
                "path": str(path),
                "size": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
                "sha256": _hash_file(path),
            }
        )
    payload = {"inputs": inputs, "parameters": parameters}
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def can_resume(stage_state: Mapping, current_fingerprint: str) -> bool:
    if stage_state.get("fingerprint") != current_fingerprint:
        return False
    components = stage_state.get("components")
    if components:
        return (
            components.get("qc") == "verified"
            and components.get("haplotypes") == "verified"
            and components.get("network") in {"verified", "warning"}
            and components.get("population") != "blocked"
        )
    return stage_state.get("status", stage_state.get("overall_status")) == "verified"


def aggregate_status(statuses: Iterable[str]) -> str:
    values = list(statuses)
    if not values:
        return "unavailable"
    if "blocked" in values:
        return "blocked"
    if values == ["unavailable"] or set(values) == {"unavailable"}:
        return "unavailable"
    if "warning" in values or "unavailable" in values:
        return "warning"
    return "verified"


def file_record(path: str | Path) -> dict:
    resolved = Path(path).resolve()
    stat = resolved.stat()
    return {
        "path": str(resolved),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "sha256": _hash_file(resolved),
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    fingerprint_parser = subparsers.add_parser("fingerprint")
    fingerprint_parser.add_argument("--input", action="append", required=True)
    fingerprint_parser.add_argument("--vcf", type=Path)
    fingerprint_parser.add_argument("--gff3", type=Path)
    fingerprint_parser.add_argument("--population-map", type=Path)
    fingerprint_parser.add_argument("--parameters-json", required=True)
    resume_parser = subparsers.add_parser("can-resume")
    resume_parser.add_argument("--state", required=True, type=Path)
    resume_parser.add_argument("--fingerprint", required=True)
    batch_parser = subparsers.add_parser("write-batch-manifest")
    batch_parser.add_argument("--validated-manifest", required=True, type=Path)
    batch_parser.add_argument("--vcf", required=True)
    batch_parser.add_argument("--gene-list", required=True)
    batch_parser.add_argument("--fingerprint", required=True)
    batch_parser.add_argument("--parameters-json", required=True)
    batch_parser.add_argument("--output", required=True, type=Path)
    manifest_parser = subparsers.add_parser("write-manifest")
    manifest_parser.add_argument("--batch-manifest", required=True, type=Path)
    manifest_parser.add_argument("--gene-id", required=True)
    manifest_parser.add_argument("--output", required=True, type=Path)
    status_parser = subparsers.add_parser("write-status")
    status_parser.add_argument("--output", required=True, type=Path)
    status_parser.add_argument("--fingerprint", required=True)
    status_parser.add_argument("--qc-input", type=int, required=True)
    status_parser.add_argument("--qc-passed", type=int, required=True)
    status_parser.add_argument("--hap-variants", type=int, required=True)
    status_parser.add_argument("--population-status", required=True)
    status_parser.add_argument("--phasing", required=True)
    status_parser.add_argument("--network", default="unavailable")
    args = parser.parse_args(argv)

    if args.command == "fingerprint":
        paths = list(args.input)
        if args.vcf is not None:
            paths.insert(0, args.vcf)
            # Check the sidecars beside the path passed to bcftools, including
            # when the VCF path is a symlink. Both index formats can coexist.
            for suffix in (".csi", ".tbi"):
                sidecar = Path(f"{args.vcf}{suffix}")
                if sidecar.is_file():
                    paths.append(sidecar)
        paths.extend(path for path in (args.gff3, args.population_map) if path is not None)
        print(build_fingerprint(paths, json.loads(args.parameters_json)))
        return 0
    if args.command == "can-resume":
        if not args.state.exists():
            return 1
        state = json.loads(args.state.read_text(encoding="utf-8"))
        return 0 if can_resume(state, args.fingerprint) else 1
    if args.command == "write-batch-manifest":
        validated = json.loads(args.validated_manifest.read_text(encoding="utf-8"))
        payload = {
            **validated,
            "parameters": json.loads(args.parameters_json),
            "inputs": {
                "vcf": file_record(args.vcf),
                "gene_list": file_record(args.gene_list),
            },
            "fingerprint": args.fingerprint,
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
        return 0
    if args.command == "write-manifest":
        batch = json.loads(args.batch_manifest.read_text(encoding="utf-8"))
        gene = next((item for item in batch["genes"] if item["gene_id"] == args.gene_id), None)
        if gene is None:
            parser.error(f"gene not found in validated manifest: {args.gene_id}")
        payload = {
            "coordinate_system": batch["coordinate_system"],
            "gene": gene,
            "parameters": batch["parameters"],
            "inputs": batch["inputs"],
            "fingerprint": batch["fingerprint"],
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
        return 0
    if args.command == "write-status":
        components = {
            "qc": "verified" if args.qc_passed > 0 else "unavailable",
            "haplotypes": "verified" if args.hap_variants >= 2 else "unavailable",
            "population": args.population_status,
            "network": args.network,
        }
        payload = {
            "fingerprint": args.fingerprint,
            "overall_status": aggregate_status(components.values()),
            "components": components,
            "metrics": {
                "input_variants": args.qc_input,
                "qc_variants": args.qc_passed,
                "haplotype_variants": args.hap_variants,
            },
            "phasing": args.phasing,
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(payload, indent=2, sort_keys=True), encoding="utf-8")
        return 0
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
