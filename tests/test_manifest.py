import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))

from validate_inputs import (  # noqa: E402
    ManifestError,
    load_gene_manifest,
    normalize_chromosome,
    validate_gff3_gene_coverage,
    validate_gene_contigs,
    validate_population_overlap,
)


HEADER = [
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
]


class ManifestTests(unittest.TestCase):
    def write_manifest(self, rows):
        tmp = tempfile.TemporaryDirectory()
        path = Path(tmp.name) / "genes.csv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=HEADER)
            writer.writeheader()
            writer.writerows(rows)
        self.addCleanup(tmp.cleanup)
        return path

    def valid_row(self, **overrides):
        row = {
            "gene_id": "Glyma.13G290100",
            "annotation_id": "glyma.Wm82.gnm2.ann1.Glyma.13G290100",
            "assembly": "Wm82.a2.v1",
            "chromosome": "Gm13",
            "start": "39027688",
            "end": "39031543",
            "strand": "+",
            "upstream_bp": "50000",
            "downstream_bp": "50000",
            "hap_start": "",
            "hap_end": "",
        }
        row.update(overrides)
        return row

    def test_normalizes_supported_soybean_chromosome_aliases(self):
        expected = "glyma.Wm82.gnm2.Gm13"
        for value in ("13", "chr13", "Gm13", expected):
            with self.subTest(value=value):
                self.assertEqual(normalize_chromosome(value), expected)

    def test_loads_manifest_and_derives_two_analysis_scales(self):
        genes = load_gene_manifest(
            self.write_manifest([self.valid_row()]),
            expected_assembly="Wm82.a2.v1",
            hap_flank_bp=2000,
        )
        gene = genes[0]
        self.assertEqual((gene.ld_start, gene.ld_end), (38977688, 39081543))
        self.assertEqual((gene.hap_start, gene.hap_end), (39025688, 39033543))
        self.assertEqual(gene.chromosome, "glyma.Wm82.gnm2.Gm13")

    def test_rejects_duplicate_gene_ids(self):
        path = self.write_manifest([self.valid_row(), self.valid_row()])
        with self.assertRaisesRegex(ManifestError, "duplicate gene_id"):
            load_gene_manifest(path, "Wm82.a2.v1", 2000)

    def test_rejects_gene_id_that_can_escape_output_directory(self):
        path = self.write_manifest([self.valid_row(gene_id="../escape")])
        with self.assertRaisesRegex(ManifestError, "unsafe gene_id"):
            load_gene_manifest(path, "Wm82.a2.v1", 2000)

    def test_rejects_invalid_coordinates_or_assembly(self):
        cases = [
            (self.valid_row(start="10", end="5"), "start must be <= end"),
            (self.valid_row(assembly="Wm82.a4.v1"), "assembly mismatch"),
            (self.valid_row(hap_start="10", hap_end=""), "hap_start and hap_end"),
        ]
        for row, message in cases:
            with self.subTest(message=message):
                with self.assertRaisesRegex(ManifestError, message):
                    load_gene_manifest(
                        self.write_manifest([row]), "Wm82.a2.v1", 2000
                    )

    def test_population_overlap_is_unavailable_when_ids_do_not_match(self):
        result = validate_population_overlap(
            ["Gm_H001", "Gm_H002"],
            {"SHX1B": "elite_cultivar", "SHX8B": "landrace"},
        )
        self.assertEqual(result["status"], "unavailable")
        self.assertEqual(result["overlap_count"], 0)

    def test_rejects_gene_chromosome_missing_from_vcf_contigs(self):
        genes = load_gene_manifest(
            self.write_manifest([self.valid_row()]), "Wm82.a2.v1", 2000
        )
        with self.assertRaisesRegex(ManifestError, "not present in VCF"):
            validate_gene_contigs(genes, {"glyma.Wm82.gnm2.Gm12"})

    def test_accepts_equivalent_vcf_contig_alias(self):
        genes = load_gene_manifest(
            self.write_manifest([self.valid_row()]), "Wm82.a2.v1", 2000
        )
        mapping = validate_gene_contigs(genes, {"Chr13"})
        self.assertEqual(mapping["glyma.Wm82.gnm2.Gm13"], "Chr13")

    def test_manifest_cli_writes_json_and_tsv_for_bash(self):
        path = self.write_manifest([self.valid_row()])
        with tempfile.TemporaryDirectory() as tmp:
            out_json = Path(tmp) / "manifest.json"
            out_tsv = Path(tmp) / "manifest.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPTS / "validate_inputs.py"),
                    "--manifest",
                    str(path),
                    "--assembly",
                    "Wm82.a2.v1",
                    "--hap-flank-bp",
                    "2000",
                    "--contig",
                    "glyma.Wm82.gnm2.Gm13",
                    "--output-json",
                    str(out_json),
                    "--output-tsv",
                    str(out_tsv),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            payload = json.loads(out_json.read_text())
            tsv = out_tsv.read_text()
            raw_tsv = out_tsv.read_bytes()
        self.assertEqual(payload["genes"][0]["hap_start"], 39025688)
        self.assertIn("ld_start\tld_end\thap_start\thap_end", tsv)
        self.assertNotIn(b"\r\n", raw_tsv)

    def test_gff3_requires_matching_gene_and_chromosome(self):
        genes = load_gene_manifest(
            self.write_manifest([self.valid_row()]), "Wm82.a2.v1", 2000
        )
        with tempfile.TemporaryDirectory() as tmp:
            good = Path(tmp) / "good.gff3"
            bad = Path(tmp) / "bad.gff3"
            good.write_text(
                "##gff-version 3\n"
                "Chr13\tsource\tgene\t39027688\t39031543\t.\t+\t.\t"
                "ID=glyma.Wm82.gnm2.ann1.Glyma.13G290100\n",
                encoding="utf-8",
            )
            bad.write_text(
                "Chr12\tsource\tgene\t1\t10\t.\t+\t.\tID=other\n",
                encoding="utf-8",
            )
            self.assertEqual(validate_gff3_gene_coverage(good, genes), 1)
            with self.assertRaisesRegex(ManifestError, "missing matching gene"):
                validate_gff3_gene_coverage(bad, genes)


if __name__ == "__main__":
    unittest.main()
