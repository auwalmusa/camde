"""The version and the DOI are written in several places; anyone who cites CAMDE must find the same ones in each."""
import re
from pathlib import Path

import camde

ROOT = Path(__file__).resolve().parents[1]


def test_every_file_gives_the_same_version():
    patterns = {"pyproject.toml": r'^version = "(.+)"$', "CITATION.cff": r"^version: (.+)$",
                "README.md": r"^  version = \{(.+)\},$"}
    found = {file: re.findall(pattern, (ROOT / file).read_text(encoding="utf-8"), re.MULTILINE)
             for file, pattern in patterns.items()}
    assert found == {file: [camde.__version__] for file in patterns}


def test_the_readme_and_the_citation_file_give_the_same_doi():
    cited = re.search(r"^doi: (.+)$", (ROOT / "CITATION.cff").read_text(encoding="utf-8"), re.MULTILINE)[1]
    readme = (ROOT / "README.md").read_text(encoding="utf-8").replace("%2F", "/")
    assert set(re.findall(r"10\.5281/zenodo\.\d+", readme)) == {cited}
