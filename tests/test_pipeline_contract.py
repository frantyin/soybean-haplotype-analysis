import subprocess
import tempfile
import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts" / "run_haplotype_batch.sh"


def wsl_path(path: Path) -> str:
    text = str(path.resolve())
    drive = text[0].lower()
    return f"/mnt/{drive}/" + text[3:].replace("\\", "/")


class PipelineContractTests(unittest.TestCase):
    def test_pipeline_help_exposes_approved_public_flags(self):
        result = subprocess.run(
            ["wsl.exe", "-e", "bash", wsl_path(PIPELINE), "--help"],
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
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

    def test_dry_run_validates_real_vcf_and_reports_both_scales(self):
        manifest = ROOT / "assets" / "gene-list-template.csv"
        vcf = Path(
            r"D:\Workspace\Projects\soybean-haplotype\data\Glyma13G290100_wide.vcf.gz"
        )
        command = (
            "conda activate soy-hap && "
            f"bash '{wsl_path(PIPELINE)}' "
            f"--gene-list '{wsl_path(manifest)}' "
            f"--vcf '{wsl_path(vcf)}' --assembly Wm82.a2.v1 "
            "--output /tmp/soyhap-dry-run --dry-run"
        )
        result = subprocess.run(
            ["wsl.exe", "-e", "bash", "-ic", command],
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Glyma.13G290100", result.stdout)
        self.assertIn("LD=glyma.Wm82.gnm2.Gm13:38977688-39081543", result.stdout)
        self.assertIn("HAP=glyma.Wm82.gnm2.Gm13:39025688-39033543", result.stdout)

    def test_core_pipeline_runs_on_existing_phased_vcf(self):
        manifest = ROOT / "assets" / "gene-list-template.csv"
        vcf = Path(
            r"D:\Workspace\Projects\soybean-haplotype\output\01_qc\cleaned_phased.vcf.gz"
        )
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "results"
            command = (
                "conda activate soy-hap && SOYHAP_PLOT_DPI=72 "
                f"bash '{wsl_path(PIPELINE)}' "
                f"--gene-list '{wsl_path(manifest)}' "
                f"--vcf '{wsl_path(vcf)}' --assembly Wm82.a2.v1 "
                f"--output '{wsl_path(output)}' --threads 2"
            )
            result = subprocess.run(
                ["wsl.exe", "-e", "bash", "-ic", command],
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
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
        self.assertEqual(hap_summary["sample_count"], 1007)
        self.assertEqual(hap_summary["variant_count"], 2)
        self.assertIn("Glyma.13G290100", batch)
        self.assertIn("R2", ld_header)
        self.assertIn(plot_status["network_algorithm"], {"mjn", "haploNet", "fallback"})

    def test_jobs_two_processes_two_gene_rows_without_summary_corruption(self):
        source_manifest = (ROOT / "assets" / "gene-list-template.csv").read_text()
        second = source_manifest.splitlines()[1].replace(
            "Glyma.13G290100", "Glyma.13G290100_rep", 1
        ).replace(
            "glyma.Wm82.gnm2.ann1.Glyma.13G290100",
            "glyma.Wm82.gnm2.ann1.Glyma.13G290100_rep",
            1,
        )
        vcf = Path(
            r"D:\Workspace\Projects\soybean-haplotype\output\01_qc\cleaned_phased.vcf.gz"
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            manifest = root / "genes.csv"
            manifest.write_text(source_manifest.rstrip() + "\n" + second + "\n")
            output = root / "results"
            command = (
                "conda activate soy-hap && SOYHAP_PLOT_DPI=72 "
                f"bash '{wsl_path(PIPELINE)}' --gene-list '{wsl_path(manifest)}' "
                f"--vcf '{wsl_path(vcf)}' --assembly Wm82.a2.v1 "
                f"--output '{wsl_path(output)}' --threads 1 --jobs 2"
            )
            result = subprocess.run(
                ["wsl.exe", "-e", "bash", "-ic", command],
                capture_output=True,
                text=True,
                timeout=180,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = (output / "batch_summary.tsv").read_text().splitlines()
            self.assertEqual(len(rows), 3)
            self.assertTrue((output / "Glyma.13G290100" / "status.json").exists())
            self.assertTrue((output / "Glyma.13G290100_rep" / "status.json").exists())


if __name__ == "__main__":
    unittest.main()
