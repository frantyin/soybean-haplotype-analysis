import re
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class SkillContractTests(unittest.TestCase):
    def test_skill_frontmatter_is_trigger_focused_and_has_no_placeholders(self):
        text = (ROOT / "SKILL.md").read_text(encoding="utf-8")
        self.assertNotIn("TODO", text)
        match = re.match(r"---\n(.*?)\n---", text, re.S)
        self.assertIsNotNone(match)
        frontmatter = match.group(1)
        self.assertIn("name: soybean-haplotype-analysis", frontmatter)
        self.assertRegex(frontmatter, r"description: Use when ")
        self.assertEqual(
            [line.split(":", 1)[0] for line in frontmatter.splitlines() if ":" in line],
            ["name", "description"],
        )

    def test_skill_references_all_required_operational_resources(self):
        text = (ROOT / "SKILL.md").read_text(encoding="utf-8")
        required = (
            "scripts/run_haplotype_batch.sh",
            "references/input-contract.md",
            "references/method-and-status.md",
            "references/figure-spec.md",
            "assets/gene-list-template.csv",
        )
        for relative in required:
            self.assertIn(relative, text)
            self.assertTrue((ROOT / relative).exists(), relative)

    def test_openai_metadata_mentions_installed_skill(self):
        text = (ROOT / "agents" / "openai.yaml").read_text(encoding="utf-8")
        self.assertIn("$soybean-haplotype-analysis", text)
        self.assertNotIn("TODO", text)


if __name__ == "__main__":
    unittest.main()
