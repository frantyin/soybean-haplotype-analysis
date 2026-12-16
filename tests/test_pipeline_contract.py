import os
import shutil
import subprocess
import tempfile
import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts" / "run_haplotype_batch.sh"


class PipelineContractTests(unittest.TestCase):
    def require_commands(self, *commands):
        missing = [name for name in commands if shutil.which(name) is None]
        if missing:
            self.skipTest("Run in Linux/WSL with required commands: " + ", ".join(missing))

    def run_checked(self, command, *, timeout=120):
        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=timeout,
            env={**os.environ, "SOYHAP_PLOT_DPI": "72"},
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return result

    def make_vcf(self, directory):
        source = directory / "synthetic.vcf"
        vcf = directory / "synthetic.vcf.gz"
        contig = "glyma.Wm82.gnm2.Gm13"
        source.write_text(
            "##fileformat=VCFv4.2\n"
            f"##contig=<ID={contig},length=50000000>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n"
            f"{contig}\t39024000\tv0\tT\tC\t.\tPASS\t.\tGT\t0|0\t0|1\t1|1\t0|0\n"
            f"{contig}\t39027800\tv1\tA\tG\t.\tPASS\t.\tGT\t0|0\t0|1\t1|1\t0|0\n"
            f"{contig}\t39028000\tv2\tC\tT\t.\tPASS\t.\tGT\t0|0\t0|1\t0|1\t1|1\n",
            encoding="utf-8",
        )
        self.run_checked(["bcftools", "view", "-Oz", "-o", str(vcf), str(source)])
        self.run_checked(["bcftools", "index", str(vcf)])
        return vcf

    def pipeline(self, manifest, vcf, output, *flags, timeout=120):
        return self.run_checked(
            ["bash", str(PIPELINE), "--gene-list", str(manifest), "--vcf", str(vcf),
             "--assembly", "Wm82.a2.v1", "--output", str(output), *flags],
            timeout=timeout,
        )

    def require_full_pipeline(self):
        self.require_commands("bash", "python3", "bcftools", "plink", "java", "Rscript", "R", "flock")

    def test_pipeline_help_exposes_approved_public_flags(self):
        self.require_commands("bash")
        result = self.run_checked(["bash", str(PIPELINE), "--help"])
        for flag in (
            "--gene-list",
            "--vcf",
            "--assembly",
            "--output",
            "--beagle",
            "--gff3",
            "--population-map",
            "--maf",
            "--max-site-missing",
            "--hap-flank-bp",
            "--threads",
            "--jobs",
            "--resume",
            "--force",
            "--dry-run",
        ):
            self.assertIn(flag, result.stdout)

    def test_dry_run_validates_indexed_vcf_and_reports_both_scales(self):
        self.require_commands("bash", "python3", "bcftools")
        manifest = ROOT / "assets" / "gene-list-template.csv"
        with tempfile.TemporaryDirectory(prefix="soyhap test ") as tmp:
            directory = Path(tmp)
            output = directory / "results"
            result = self.pipeline(manifest, self.make_vcf(directory), output, "--dry-run")
            self.assertFalse(output.exists())
        self.assertIn("Glyma.13G290100", result.stdout)
        self.assertIn("LD=glyma.Wm82.gnm2.Gm13:38977688-39081543", result.stdout)
        self.assertIn("HAP=glyma.Wm82.gnm2.Gm13:39025688-39033543", result.stdout)

    def test_core_pipeline_runs_on_existing_phased_vcf(self):
        self.require_full_pipeline()
        manifest = ROOT / "assets" / "gene-list-template.csv"
        with tempfile.TemporaryDirectory(prefix="soyhap test ") as tmp:
            directory = Path(tmp)
            output = directory / "results"
            self.pipeline(manifest, self.make_vcf(directory), output, "--threads", "2")
            gene = output / "Glyma.13G290100"
            status = json.loads((gene / "status.json").read_text())
            run_manifest = json.loads((gene / "run_manifest.json").read_text())
            hap_summary = json.loads(
                (gene / "03_haplotypes" / "summary.json").read_text()
            )
            batch = (output / "batch_summary.tsv").read_text()
            ld_header = (gene / "02_ld" / "ld_calculation.ld").read_text().splitlines()[0]
            figure_main = gene / "05_figures" / "figure_main.pdf"
            plot_status = json.loads((gene / "plot_status.json").read_text())
            self.assertTrue(figure_main.exists())
        self.assertIn(status["overall_status"], {"verified", "warning"})
        self.assertEqual(run_manifest["coordinate_system"], "1-based-inclusive")
        self.assertTrue(run_manifest["fingerprint"])
        self.assertEqual(hap_summary["sample_count"], 4)
        self.assertEqual(hap_summary["variant_count"], 2)
        self.assertIn("Glyma.13G290100", batch)
        self.assertIn("R2", ld_header)
        self.assertIn(plot_status["network_algorithm"], {"mjn", "haploNet", "fallback"})

    def test_refused_resume_preserves_existing_batch_and_gene_outputs(self):
        self.require_full_pipeline()
        manifest = ROOT / "assets" / "gene-list-template.csv"
        with tempfile.TemporaryDirectory(prefix="soyhap test ") as tmp:
            root = Path(tmp)
            vcf = self.make_vcf(root)
            output = root / "results"
            populations = root / "populations.tsv"
            populations.write_text(
                "sample_id\tpopulation\nS1\tWild\nS2\tWild\nS3\tCultivated\nS4\tCultivated\n",
                encoding="utf-8",
            )
            args = ["--threads", "1", "--population-map", str(populations)]
            self.pipeline(manifest, vcf, output, *args)
            resumed = self.pipeline(manifest, vcf, output, *args, "--resume")
            self.assertIn("resume: verified matching result", resumed.stdout)
            before = {
                p.relative_to(output): p.read_bytes()
                for p in output.rglob("*") if p.is_file()
            }
            populations.write_text(
                populations.read_text(encoding="utf-8").replace("S2\tWild", "S2\tCultivated"),
                encoding="utf-8",
            )
            refused = subprocess.run(
                ["bash", str(PIPELINE), "--gene-list", str(manifest), "--vcf", str(vcf),
                 "--assembly", "Wm82.a2.v1", "--output", str(output), *args, "--resume"],
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.assertNotEqual(refused.returncode, 0)
            self.assertIn("existing output does not match", refused.stderr)
            after = {
                p.relative_to(output): p.read_bytes()
                for p in output.rglob("*") if p.is_file()
            }
            self.assertEqual(before, after)

    def test_jobs_two_processes_two_gene_rows_without_summary_corruption(self):
        self.require_full_pipeline()
        source_manifest = (ROOT / "assets" / "gene-list-template.csv").read_text()
        second = source_manifest.splitlines()[1].replace(
            "Glyma.13G290100", "Glyma.13G290100_rep", 1
        ).replace(
            "glyma.Wm82.gnm2.ann1.Glyma.13G290100",
            "glyma.Wm82.gnm2.ann1.Glyma.13G290100_rep",
            1,
        )
        with tempfile.TemporaryDirectory(prefix="soyhap test ") as tmp:
            root = Path(tmp)
            manifest = root / "genes.csv"
            manifest.write_text(source_manifest.rstrip() + "\n" + second + "\n", encoding="utf-8")
            output = root / "results"
            self.pipeline(manifest, self.make_vcf(root), output, "--threads", "1", "--jobs", "2", timeout=180)
            rows = (output / "batch_summary.tsv").read_text().splitlines()
            self.assertEqual(len(rows), 3)
            self.assertTrue((output / "Glyma.13G290100" / "status.json").exists())
            self.assertTrue((output / "Glyma.13G290100_rep" / "status.json").exists())


if __name__ == "__main__":
    unittest.main()
