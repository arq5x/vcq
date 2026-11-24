"""Build the self-contained HTML report from result dictionaries.

The report is one file that opens offline: the results are embedded as
JSON and the charting library is inlined. This module does no statistics.
"""

from __future__ import annotations

import json
from importlib import resources


def _read(name: str) -> str:
    return resources.files("vcq.report").joinpath(name).read_text(encoding="utf-8")


def build_html(results: list[dict]) -> str:
    """Render one or more result dicts (from ``RunResult.to_dict``) to HTML."""
    template = _read("template.html")
    payload = json.dumps(results).replace("</", "<\\/")  # keep </script> out of the data
    return (
        template
        .replace("/*__PLOTLY__*/", _read("static/plotly.min.js"))
        .replace("/*__DATA__*/null", payload)
    )
