import contextlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))

from run_state import aggregate_status, build_fingerprint, can_resume, main  # noqa: E402


class RunStateTests(unittest.TestCase):
    def test_fingerprint_changes_with_parameters_or_input_content(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.vcf.gz"
            path.write_bytes(b"first")
            a = build_fingerprint([path], {"maf": 0.01})
            b = build_fingerprint([path], {"maf": 0.02})
            path.write_bytes(b"second")
            c = build_fingerprint([path], {"maf": 0.01})
        self.assertNotEqual(a, b)
        self.assertNotEqual(a, c)

    def test_batch_fingerprint_tracks_optional_contents_and_local_indexes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            vcf = root / "input.vcf.gz"
            genes = root / "genes.csv"
            gff3 = root / "annotation.gff3"
            population = root / "population.tsv"
            tbi = root / "input.vcf.gz.tbi"
            csi = root / "input.vcf.gz.csi"
            for path in (vcf, genes, gff3, population, tbi):
                path.write_bytes(b"first")

            def fingerprint():
                with contextlib.redirect_stdout(io.StringIO()) as output:
                    self.assertEqual(main([
                        "fingerprint", "--vcf", str(vcf), "--input", str(genes),
                        "--gff3", str(gff3), "--population-map", str(population),
                        "--parameters-json", "{}",
                    ]), 0)
                return output.getvalue().strip()

            for path in (gff3, population, tbi, csi):
                with self.subTest(path=path.name):
                    before = fingerprint()
                    self.assertTrue(can_resume({"fingerprint": before, "status": "verified"}, fingerprint()))
                    path.write_bytes(b"second")
                    self.assertFalse(can_resume({"fingerprint": before, "status": "verified"}, fingerprint()))

    def test_resume_requires_exact_fingerprint_and_verified_stage(self):
        self.assertTrue(can_resume({"fingerprint": "abc", "status": "verified"}, "abc"))
        self.assertFalse(can_resume({"fingerprint": "abc", "status": "warning"}, "abc"))
        self.assertFalse(can_resume({"fingerprint": "abc", "status": "verified"}, "xyz"))

    def test_resume_accepts_warning_caused_only_by_optional_unavailable_component(self):
        state = {
            "fingerprint": "abc",
            "overall_status": "warning",
            "components": {
                "qc": "verified",
                "haplotypes": "verified",
                "network": "verified",
                "population": "unavailable",
            },
        }
        self.assertTrue(can_resume(state, "abc"))

    def test_aggregate_status_uses_research_risk_order(self):
        self.assertEqual(aggregate_status(["verified", "unavailable"]), "warning")
        self.assertEqual(aggregate_status(["verified", "warning"]), "warning")
        self.assertEqual(aggregate_status(["verified", "blocked"]), "blocked")
        self.assertEqual(aggregate_status(["verified", "verified"]), "verified")


if __name__ == "__main__":
    unittest.main()
