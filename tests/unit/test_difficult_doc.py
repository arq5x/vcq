"""``docs/difficult-regions.md`` is generated from the shipped regions."""

from __future__ import annotations

import importlib.util
import pathlib

from vcq.config import BUILDS
from vcq.difficult_table import doc_anchor
from vcq.scan.difficult import DifficultRegions

ROOT = pathlib.Path(__file__).resolve().parents[2]
PAGE = ROOT / "docs" / "difficult-regions.md"


def _script():
    spec = importlib.util.spec_from_file_location(
        "difficult_regions_doc", ROOT / "scripts" / "difficult_regions_doc.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_doc_matches_the_shipped_regions(tmp_path):
    out = tmp_path / "page.md"
    _script().main(["x", str(out)])
    assert out.read_text() == PAGE.read_text(), (
        "docs/difficult-regions.md is out of date; run `python scripts/difficult_regions_doc.py`"
    )


def test_every_doc_anchor_is_on_the_page():
    page = PAGE.read_text()
    for build in ("GRCh38", "GRCh37", "b37"):
        for region in DifficultRegions.shipped(BUILDS[build]).regions:
            anchor = doc_anchor(BUILDS[build].name, region.key).split("#", 1)[1]
            assert f'<a id="{anchor}"></a>' in page, anchor
