# Configuration file for the Sphinx documentation builder.

import sys
from pathlib import Path

# Make the package importable from the repository root.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

# -- Project information -----------------------------------------------------
project = "VirNest"
author = "Daniele Pugno"
copyright = "2026, Daniele Pugno and the VirNest authors"
try:
    from importlib.metadata import version as _version
    release = _version("virnest")
except Exception:  # docs built without the package installed
    import re as _re
    release = _re.search(r'^version = "([^"]+)"', open("../pyproject.toml").read(), _re.M).group(1)

# -- General configuration ---------------------------------------------------
extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "myst_parser",
    "sphinx_copybutton",
]

# Heavy or conda-only dependencies are mocked so the API pages build without
# the full VirNest environment (e.g. on Read the Docs).
autodoc_mock_imports = [
    "graph_tool", "unifrac", "biom", "skbio", "toytree", "toyplot", "Bio",
    "networkx", "seaborn", "matplotlib", "sklearn", "scipy", "numpy", "pandas",
    "rich", "typer", "requests",
]
add_module_names = False
exclude_patterns = ["_build"]

# -- Options for HTML output -------------------------------------------------
html_theme = "furo"
html_static_path = ["_static"]
html_logo = "_static/img/virnest_logo.png"


def _plain_field_separators(app, doctree, docname):
    """Write "name: description" instead of "name – description" in parameter lists."""
    from docutils import nodes
    for field_list in doctree.findall(nodes.field_list):
        for text in list(field_list.findall(nodes.Text)):
            if text.astext() in (" -- ", " – ", " \u2013 "):
                text.parent.replace(text, nodes.Text(": "))


def setup(app):
    app.connect("doctree-resolved", _plain_field_separators)
