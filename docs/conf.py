# Configuration file for the Sphinx documentation builder.
# Place this at docs/conf.py

import os
import sys
# Ensure Sphinx can import your package from the project root
sys.path.insert(0, os.path.abspath('..'))

# -- Project information -----------------------------------------------------
project = 'Virnest'
author = 'Daniele Pugno'
release = '0.1.0'  # Full version, e.g. '1.2.3'

# -- General configuration ---------------------------------------------------
# Sphinx extensions to use
extensions = [
    'sphinx.ext.autodoc',    # Pull in docstrings
    'sphinx.ext.napoleon',   # Support Google/NumPy style docstrings
    'sphinx.ext.viewcode',   # Add links to source code
]

# Paths that contain templates, relative to this directory
templates_path = ['_templates']

# Patterns to exclude when looking for source files
exclude_patterns = []

# -- Options for HTML output -------------------------------------------------
# Choose a theme (requires sphinx-rtd-theme to be installed)
html_theme = 'sphinx_rtd_theme'

# Paths that contain custom static files (such as style sheets)
html_static_path = ['_static']

# If true, `:func:` etc. will be cross-referenced by module name
add_module_names = False
