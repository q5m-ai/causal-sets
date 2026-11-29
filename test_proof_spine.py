"""Static website contract checks; no Lean validation or research theorem claims."""
import pathlib
import re
import subprocess
import unittest
from html.parser import HTMLParser
from urllib.parse import unquote, urlsplit

ROOT = pathlib.Path(__file__).resolve().parent
REVISION = "8b05befffd4a24fea3724f2d5ed41d33684b9fc5"


class Page(HTMLParser):
    def __init__(self, text):
        super().__init__()
        self.links, self.ids, self.refs = [], [], []
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.append(attrs["id"])
        for name in ("href", "src"):
            if name in attrs:
                self.refs.append(attrs[name])
        if tag == "a":
            self.links.append(attrs.get("href", ""))


def snapshot_and_addendum(text):
    # Only the named later assessment may cite a different revision.
    match = re.search(r'<aside id="curved-addendum"[^>]*>.*?</aside>', text, re.S)
    if not match:
        raise AssertionError("missing dated curved addendum")
    return text[:match.start()] + text[match.end():], match.group()


class ProofSpineTests(unittest.TestCase):
    def test_project_rename_contract(self):
        for name, suffix in (("index", ""), ("dimensions", "dimensions.html"), ("proof-spine", "proof-spine.html")):
            text = (ROOT / f"site/{name}.html").read_text()
            self.assertIn(f'<link rel="canonical" href="https://causal-sets.q5m.ai/{suffix}">', text)
            self.assertIn("Causal Sets", text)
            self.assertIn("causal-sets<span>.q5m.ai</span>", text)
            self.assertNotIn("causal-set-emergence.q5m.ai", text)
        # Runtime namespace/image identity is intentionally retained; both public
        # names reach the same Service during the separately gated cutover.
        ingress = (ROOT / "deploy/base/resources.yaml").read_text()
        self.assertIn("- host: causal-sets.q5m.ai", ingress)
        self.assertIn("- host: causal-set-emergence.q5m.ai", ingress)
        for file in ("q5m/health.sh", ".github/workflows/deploy-k3s.yml"):
            text = (ROOT / file).read_text()
            self.assertIn("<title>Causal Sets", text)
            self.assertNotIn("<title>Causal Set Emergence", text)

    def test_local_links_and_unique_ids(self):
        for path in (ROOT / "site").glob("*.html"):
            page = Page(path.read_text())
            self.assertEqual(len(page.ids), len(set(page.ids)), path.name)
            for ref in page.refs:
                url = urlsplit(ref)
                if url.scheme or url.netloc:
                    continue
                target = path.parent / unquote(url.path) if url.path else path
                self.assertTrue(target.is_file(), (path.name, ref))
                if url.fragment and target.suffix == ".html":
                    self.assertIn(unquote(url.fragment), Page(target.read_text()).ids, ref)

    def test_source_references_are_pinned_and_exist_at_assessed_main(self):
        text = (ROOT / "site/proof-spine.html").read_text()
        snapshot, addendum = snapshot_and_addendum(text)
        refs = Page(snapshot).links
        source_count = 0
        for ref in refs:
            if "/blob/" not in ref:
                continue
            match = re.fullmatch(r"https://github.com/q5m-ai/causal-set-emergence/blob/([0-9a-f]{40})/(.+?)(?:#.*)?", ref)
            self.assertIsNotNone(match, ref)
            revision, file = match.groups()
            self.assertEqual(revision, REVISION)
            result = subprocess.run(["git", "cat-file", "-e", f"{revision}:{file}"], cwd=ROOT, capture_output=True)
            self.assertEqual(result.returncode, 0, ref)
            fragment = urlsplit(ref).fragment
            if fragment and file.endswith(".md"):
                source = subprocess.check_output(["git", "show", f"{revision}:{file}"], cwd=ROOT, text=True)
                headings = re.findall(r"^#+ (.+)$", source, re.M)
                slugs = {re.sub(r"[^\w\- ]", "", heading.lower()).replace(" ", "-") for heading in headings}
                self.assertIn(fragment, slugs, ref)
            source_count += 1
        self.assertGreater(source_count, 35)
        self.assertIn('datetime="2026-10-03"', snapshot)
        self.assertIn('datetime="2026-11-29"', addendum)
        self.assertIn('limit not Lean-checked', addendum)
        revision, file = 'd41a062aba04552f1db42e9f3d59cb242ec6ed09', 'notes/curved-assembly.md'
        self.assertEqual(Page(addendum).links, [f'https://github.com/q5m-ai/causal-sets/blob/{revision}/{file}'])
        subprocess.run(['git', 'cat-file', '-e', f'{revision}:{file}'], cwd=ROOT, check=True)

    def test_page_contract_and_navigation(self):
        text = (ROOT / "site/proof-spine.html").read_text()
        for name in ("Conventional written proof", "Lean-checked result", "Symbolic / numerical evidence", "Conditional result", "Open obligation", "sample-wise", "independent human", "x₃ = 0", "including equality"):
            self.assertIn(name, text)
        self.assertEqual(len(re.findall(r'class="proof-step"', text)), 7)
        for name in ("index", "dimensions", "proof-spine"):
            self.assertIn('href="proof-spine.html"', (ROOT / f"site/{name}.html").read_text())

    def test_visual_is_the_hero_with_progressive_controls(self):
        text = (ROOT / "site/proof-spine.html").read_text()
        self.assertLess(text.index('id="example-lab"'), text.index('<main'))
        self.assertLess(text.index('id="spineStage"'), text.index('id="question"'))
        for name in ("fullscreen-view", "fullscreen-status", "controls-toggle", "close-controls", "scene-orientation"):
            self.assertIn(name, Page(text).ids)
        self.assertEqual(len(re.findall(r"data-guide=", text)), 4)
        self.assertIn('aria-controls="scene-controls"', text)
        self.assertIn('aria-controls="example-lab"', text)
        for phrase in ("not the shape of the universe", "time, not height", "no time-axis compression", "central duration is 0.75", "not the only admissible shape"):
            self.assertIn(phrase, text)
        self.assertIn('src="proof-spine-slice.svg"', text)
        self.assertIn('<noscript>', text)

    def test_math_is_not_parsed_as_html(self):
        text = (ROOT / "site/proof-spine.html").read_text()
        snapshot, addendum = snapshot_and_addendum(text.split("<main")[1])
        for section, count in ((snapshot, 121), (addendum, 2)):
            expressions = re.findall(r"\\\((.*?)\\\)|\\\[(.*?)\\\]", section, re.S)
            self.assertEqual(len(expressions), count)
            for expression in expressions:
                self.assertNotIn("<", "".join(expression), expression)

    def test_visual_math_model(self):
        subprocess.run(["node", "--test", "scripts/test-proof-spine.mjs"], cwd=ROOT, check=True, capture_output=True, text=True)


if __name__ == "__main__":
    unittest.main()
