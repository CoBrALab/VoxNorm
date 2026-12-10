"""Sphinx configuration for the nm_pipeline documentation."""

import subprocess
from pathlib import Path

_ROOT = Path(__file__).resolve().parent.parent


def _version() -> str:
    try:
        out = subprocess.run(
            ["git", "describe", "--tags", "--always"],
            cwd=_ROOT, capture_output=True, text=True, check=True,
        ).stdout.strip()
        return out or "unversioned"
    except Exception:  # noqa: BLE001 - any git failure falls back
        return "unversioned"


project = "nm_pipeline"
author = "Olivier Parent"
copyright = "2026, Olivier Parent, McGill University"
release = _version()
version = release

extensions = [
    "myst_parser",
    "sphinx_copybutton",
]

myst_enable_extensions = [
    "colon_fence",
    "deflist",
    "fieldlist",
    "substitution",
    "attrs_block",
]
myst_heading_anchors = 3

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "adr"]  # ADRs are for maintainers, not the site

html_theme = "sphinx_rtd_theme"
html_theme_options = {
    "navigation_depth": 4,
    "collapse_navigation": False,
    "sticky_navigation": True,
}
html_static_path = ["_static"]
html_title = "nm_pipeline"

copybutton_prompt_text = r"\$ "
copybutton_prompt_is_regexp = True

nitpicky = False
suppress_warnings = ["myst.header"]
