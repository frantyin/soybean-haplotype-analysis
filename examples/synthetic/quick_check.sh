#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Use the two known retained HAP rows, not a replacement for bcftools QC.
awk -F '\t' '$1 == "#CHROM" { for (i=10; i<=NF; i++) print $i }' "$here/toy.vcf" > "$work/samples.txt"
awk -F '\t' 'BEGIN { OFS="\t" }
  $1 == "1" && ($2 == 110 || $2 == 130) {
    printf "%s\t%s\t%s\t%s\t%s", $1, $2, $3, $4, $5
    for (i=10; i<=NF; i++) printf "\t%s", $i
    printf "\n"
  }' "$here/toy.vcf" > "$work/query.tsv"
python3 "$here/../../scripts/extract_haplotypes.py" \
  --samples-file "$work/samples.txt" --query-file "$work/query.tsv" \
  --population-map "$here/populations.tsv" --output-dir "$work/results"
python3 - "$work/results" <<'PY'
import csv
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])

def rows(name):
    with (root / name).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))

h = rows("haplotype_frequency.tsv")
assert {r["sequence"]: int(r["count"]) for r in h} == {"AC": 3, "GT": 3, "AT": 2}
names = {r["haplotype"]: r["sequence"] for r in h}
assert {
    r["sample_id"]: tuple(sorted(names[r[k]] for k in ("hap1", "hap2")))
    for r in rows("sample_haplotypes.tsv")
} == {
    "Toy01": ("AC", "AC"), "Toy02": ("AC", "GT"),
    "Toy03": ("GT", "GT"), "Toy04": ("AT", "AT"),
}
assert [r["position"] for r in rows("variants.tsv")] == ["110", "130"]
assert json.loads((root / "summary.json").read_text())["population_status"] == "verified"
print("Synthetic extractor check passed: 4 individuals, 8 chromosomes, 3 haplotypes.")
PY
