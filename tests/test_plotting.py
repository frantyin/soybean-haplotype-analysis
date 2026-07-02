import csv
import json
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PLOTTER = ROOT / "scripts" / "plot_publication.R"


def wsl_path(path: Path) -> str:
    text = str(path.resolve())
    return f"/mnt/{text[0].lower()}/" + text[3:].replace("\\", "/")


def write_tsv(path: Path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class PublicationPlotTests(unittest.TestCase):
    def make_fixture(self, root: Path):
        gene = root / "Glyma.13G290100"
        (gene / "01_qc").mkdir(parents=True)
        (gene / "02_ld").mkdir()
        (gene / "03_haplotypes").mkdir()
        (gene / "04_plot_data").mkdir()
        (gene / "05_figures").mkdir()
        (gene / "01_qc" / "genotypes.bim").write_text(
            "13\tv1\t0\t100\tA\tG\n13\tv2\t0\t120\tC\tT\n13\tv3\t0\t150\tG\tA\n",
            encoding="utf-8",
        )
        (gene / "02_ld" / "ld_calculation.ld").write_text(
            " CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2 DP\n"
            " 13 100 v1 13 120 v2 0.80 0.90\n"
            " 13 100 v1 13 150 v3 0.25 0.40\n"
            " 13 120 v2 13 150 v3 0.50 0.70\n",
            encoding="utf-8",
        )
        write_tsv(
            gene / "03_haplotypes" / "variants.tsv",
            ["index", "chromosome", "position", "variant_id", "ref", "alt"],
            [
                {"index": 1, "chromosome": "13", "position": 100, "variant_id": "v1", "ref": "A", "alt": "G"},
                {"index": 2, "chromosome": "13", "position": 120, "variant_id": "v2", "ref": "C", "alt": "T"},
            ],
        )
        write_tsv(
            gene / "03_haplotypes" / "haplotype_matrix.tsv",
            ["haplotype", "position", "allele"],
            [
                {"haplotype": "Hap1", "position": 100, "allele": "A"},
                {"haplotype": "Hap1", "position": 120, "allele": "C"},
                {"haplotype": "Hap2", "position": 100, "allele": "G"},
                {"haplotype": "Hap2", "position": 120, "allele": "T"},
            ],
        )
        write_tsv(
            gene / "03_haplotypes" / "haplotype_frequency.tsv",
            ["haplotype", "sequence", "count", "frequency", "display_category"],
            [
                {"haplotype": "Hap1", "sequence": "AC", "count": 70, "frequency": 0.7, "display_category": "Hap1"},
                {"haplotype": "Hap2", "sequence": "GT", "count": 30, "frequency": 0.3, "display_category": "Hap2"},
            ],
        )
        write_tsv(
            gene / "03_haplotypes" / "haplotype_display_frequency.tsv",
            ["category", "count", "frequency"],
            [
                {"category": "Hap1", "count": 70, "frequency": 0.7},
                {"category": "Hap2", "count": 30, "frequency": 0.3},
            ],
        )
        (gene / "03_haplotypes" / "network_haplotypes.fasta").write_text(
            ">Hap1\nAC\n>Hap2\nGT\n", encoding="utf-8"
        )
        write_tsv(
            gene / "03_haplotypes" / "population_frequency.tsv",
            ["population", "haplotype", "count", "frequency"],
            [],
        )
        return gene

    def test_renders_composite_and_individual_panels_in_all_formats(self):
        with tempfile.TemporaryDirectory() as tmp:
            gene = self.make_fixture(Path(tmp))
            command = (
                "conda activate soy-hap && "
                f"Rscript '{wsl_path(PLOTTER)}' --gene-dir '{wsl_path(gene)}' "
                "--gene-id Glyma.13G290100 --annotation-id ann.Glyma.13G290100 "
                "--gene-start 105 --gene-end 140 --strand + --ld-start 90 --ld-end 160 --dpi 72"
            )
            result = subprocess.run(
                ["wsl.exe", "-e", "bash", "-ic", command],
                capture_output=True,
                text=True,
                timeout=120,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            figures = gene / "05_figures"
            expected = (
                "figure_main",
                "panel_a_locus_haplotypes",
                "panel_b_ld_heatmap",
                "panel_c_haplotype_network",
                "panel_d_haplotype_frequency",
                "ld_vs_distance",
            )
            for stem in expected:
                for extension in ("pdf", "svg", "png", "tiff"):
                    path = figures / f"{stem}.{extension}"
                    self.assertTrue(path.exists(), str(path))
                    self.assertGreater(path.stat().st_size, 100)
            plot_status = json.loads((gene / "plot_status.json").read_text())
            ld_pairs = gene / "04_plot_data" / "ld_pairs.tsv"
            self.assertTrue(ld_pairs.exists())
            self.assertFalse(plot_status["population_panel"])
            self.assertFalse((figures / "panel_e_population_frequency.pdf").exists())
        self.assertIn(plot_status["network_algorithm"], {"mjn", "haploNet", "fallback"})


if __name__ == "__main__":
    unittest.main()
