import importlib.util
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]


def load(path):
    name = Path(path).stem
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


hooks = load("generators/docs_seo_hooks.py")
indexnow = load("release/indexnow.py")


class Files:
    def get_file_from_path(self, path):
        return type("File", (), {"url": path[:-3] + "/"}) if path.endswith(".md") else None


class SeoHookTests(unittest.TestCase):
    def test_description_skips_code_lists_tables_and_notes(self):
        markdown = (
            "# Title\n\n```python\ncode\n\nmore code\n```\n\n- item\n  continued\n\n"
            "| a |\n|---|\n\n!!! note\n    hidden\n\n"
            "Read [SMILES](x.md) with `parse` and get **typed** errors back from every call.\n"
        )
        self.assertEqual(
            hooks.describe(markdown, "Title"),
            "Read SMILES with parse and get typed errors back from every call.",
        )

    def test_description_is_bounded(self):
        self.assertLessEqual(len(hooks.describe("word " * 100, "T")), hooks.DESCRIPTION_LIMIT)

    def test_relative_links_become_absolute_outside_code(self):
        out = hooks.absolute_links(
            "[a](../b.md#c) [d](https://e.example)\n```\n[f](g.md)\n```",
            "reference/page.md",
            "https://site/",
            Files(),
        )
        self.assertIn("[a](https://site/b/#c) [d](https://e.example)", out)
        self.assertIn("[f](g.md)", out)

    def test_json_ld_cannot_close_the_script_tag(self):
        data = hooks.structured_data("u", "</script>", "d", "x.md", "https://site/")
        self.assertNotIn("<", data)
        self.assertEqual(json.loads(data)["headline"], "</script>")


class ComparisonPageTests(unittest.TestCase):
    def test_speed_figures_match_the_speed_page(self):
        docs = ROOT / "docs" / "reference"
        speed = (docs / "speed-comparison.md").read_text(encoding="utf-8")
        table = speed.split("## One million molecules", 1)[1].split("Each cell", 1)[0]
        figures = []
        for line in table.splitlines():
            cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
            if len(cells) == 4 and cells[1].endswith(" s"):
                figures.append((cells[1][:-2], cells[2][:-2], cells[3].rstrip("×")))
        self.assertEqual(len(figures), 3)
        for name, seconds, times in (
            ("rdkit-comparison.md", " s", "×"),
            ("rdkit-comparison-ja.md", " 秒", "倍"),
        ):
            text = (docs / name).read_text(encoding="utf-8")
            for ours, theirs, ratio in figures:
                row = f"| {ours}{seconds} | {theirs}{seconds} | {ratio}{times} |"
                self.assertIn(row, text, name)


class IndexNowTests(unittest.TestCase):
    URLS = [indexnow.SITE_URL, f"{indexnow.SITE_URL}reference/faq/"]

    def test_only_changed_pages_are_submitted(self):
        self.assertEqual(indexnow.select(["docs/reference/faq.md"], self.URLS), self.URLS[1:])
        self.assertEqual(indexnow.select(["crates/x.rs"], self.URLS), [])

    def test_layout_change_submits_everything(self):
        self.assertEqual(indexnow.select(["mkdocs.yml"], self.URLS), self.URLS)

    def test_key_file_matches_the_key(self):
        self.assertEqual((ROOT / "docs" / f"{indexnow.KEY}.txt").read_text(), indexnow.KEY)


if __name__ == "__main__":
    unittest.main()
