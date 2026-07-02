import sys
import tempfile
import subprocess
import json
import unittest
from pathlib import Path


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))

from extract_haplotypes import (  # noqa: E402
    HaplotypeError,
    assign_haplotype_names,
    extract_from_query_rows,
    decode_gt,
    make_diplotype,
    write_haplotype_outputs,
)


class GenotypeParsingTests(unittest.TestCase):
    def test_decodes_phased_ref_alt_and_multidigit_indices(self):
        alleles = ["A", "C"] + [f"X{i}" for i in range(2, 11)]
        self.assertEqual(decode_gt("0|1", alleles), ("A", "C"))
        self.assertEqual(decode_gt("1|0", alleles), ("C", "A"))
        self.assertEqual(decode_gt("10|1", alleles), ("X10", "C"))

    def test_returns_missing_per_chromosome(self):
        self.assertEqual(decode_gt("0|.", ["A", "C"]), ("A", None))
        self.assertEqual(decode_gt(".|.", ["A", "C"]), (None, None))

    def test_rejects_unphased_or_out_of_range_genotypes(self):
        with self.assertRaisesRegex(HaplotypeError, "unphased"):
            decode_gt("0/1", ["A", "C"])
        with self.assertRaisesRegex(HaplotypeError, "allele index"):
            decode_gt("0|2", ["A", "C"])


class HaplotypeClassificationTests(unittest.TestCase):
    def test_names_by_frequency_then_sequence_and_collapses_display_only(self):
        sequences = ["AC"] * 5 + ["AT"] * 3 + ["GC"] + ["GT"]
        result = assign_haplotype_names(
            sequences, min_display_frequency=0.20, max_display=2
        )
        self.assertEqual(result.sequence_to_name["AC"], "Hap1")
        self.assertEqual(result.sequence_to_name["AT"], "Hap2")
        self.assertEqual(result.sequence_to_name["GC"], "Hap3")
        self.assertEqual(result.full_counts["Hap3"], 1)
        self.assertEqual(result.display_counts, {"Hap1": 5, "Hap2": 3, "Other": 2})
        self.assertNotIn("Other", result.network_sequences)

    def test_tie_breaks_sequences_lexicographically(self):
        result = assign_haplotype_names(["TT", "AA", "TT", "AA"])
        self.assertEqual(result.sequence_to_name, {"AA": "Hap1", "TT": "Hap2"})

    def test_diplotype_is_canonical_and_rejects_missing_haplotype(self):
        self.assertEqual(make_diplotype("Hap10", "Hap2"), "Hap2/Hap10")
        with self.assertRaisesRegex(HaplotypeError, "missing"):
            make_diplotype("Hap1", None)

    def test_extracts_complete_chromosomes_and_audits_partial_missing(self):
        samples = ["S1", "S2"]
        rows = [
            ["Gm13", "100", "v1", "A", "G", "0|1", "0|0"],
            ["Gm13", "120", "v2", "C", "T", "1|1", "0|."],
        ]
        result = extract_from_query_rows(samples, rows)
        self.assertEqual(result.variants[0]["position"], 100)
        self.assertEqual(result.sample_sequences["S1"], ("AT", "GT"))
        self.assertEqual(result.sample_sequences["S2"], ("AC", None))
        self.assertEqual(result.audit["complete_chromosomes"], 3)
        self.assertEqual(result.audit["excluded_chromosomes"], 1)

    def test_writes_traceable_tables_and_never_puts_other_in_network_fasta(self):
        samples = ["S1", "S2", "S3"]
        rows = [
            ["Gm13", "100", "v1", "A", "G", "0|0", "0|0", "1|1"],
            ["Gm13", "120", "v2", "C", "T", "0|0", "0|1", "1|1"],
        ]
        extracted = extract_from_query_rows(samples, rows)
        with tempfile.TemporaryDirectory() as tmp:
            summary = write_haplotype_outputs(
                extracted,
                Path(tmp),
                min_display_frequency=0.20,
                max_display=2,
                population_map={"S1": "landrace", "S2": "cultivar"},
            )
            fasta = (Path(tmp) / "network_haplotypes.fasta").read_text()
            matrix = (Path(tmp) / "haplotype_matrix.tsv").read_text()
            samples_text = (Path(tmp) / "sample_haplotypes.tsv").read_text()
            pop_text = (Path(tmp) / "population_frequency.tsv").read_text()
        self.assertNotIn("Other", fasta)
        self.assertIn("position\tallele", matrix)
        self.assertIn("diplotype", samples_text)
        self.assertIn("population", pop_text)
        self.assertEqual(summary["variant_count"], 2)
        self.assertEqual(summary["population_status"], "warning")

    def test_extract_cli_consumes_query_and_sample_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            samples = root / "samples.txt"
            query = root / "query.tsv"
            output = root / "out"
            samples.write_text("S1\nS2\n", encoding="utf-8")
            query.write_text(
                "Gm13\t100\tv1\tA\tG\t0|1\t0|0\n"
                "Gm13\t120\tv2\tC\tT\t1|1\t0|0\n",
                encoding="utf-8",
            )
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPTS / "extract_haplotypes.py"),
                    "--samples-file",
                    str(samples),
                    "--query-file",
                    str(query),
                    "--output-dir",
                    str(output),
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            summary = json.loads((output / "summary.json").read_text())
        self.assertEqual(summary["sample_count"], 2)
        self.assertEqual(summary["variant_count"], 2)


if __name__ == "__main__":
    unittest.main()
