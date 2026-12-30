import os
import sys

# The package is imported from the repository, not from an installation.
sys.path.insert(0, os.path.abspath('../..'))

# Not installed for the documentation build (see docs/requirements.txt).
autodoc_mock_imports = ['openmm', 'pdbfixer']

import mrbuilder

# -- Project information -----------------------------------------------------
project = 'MRBuilder'
copyright = '2026, Shanlong Li'
author = 'Shanlong Li'
release = mrbuilder.__version__
version = release

# -- General configuration ---------------------------------------------------
extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',
    'sphinx.ext.viewcode',
]

autodoc_member_order = 'bysource'
templates_path = ['_templates']
exclude_patterns = []

# -- Options for HTML output -------------------------------------------------
html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_theme_options = {
    'style_nav_header_background': '#881c1c'
}
