import os
import subprocess
import sys
import unittest

from amira.citation import BIBTEX, CITATION

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class TestCitation(unittest.TestCase):
    def test_citation_option_prints_the_citation_and_exits(self):
        # --species is required, so this also checks that --citation works without it
        result = subprocess.run(
            [sys.executable, "-m", "amira", "--citation"],
            capture_output=True,
            text=True,
            cwd=REPO,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, CITATION)
        self.assertIn("10.1186/s13059-026-04301-w", result.stdout)

    def test_readme_has_the_same_bibtex(self):
        with open(os.path.join(REPO, "README.md")) as i:
            self.assertIn(BIBTEX, i.read())


if __name__ == "__main__":
    unittest.main()
