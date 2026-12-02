"""Sphinx configuration for the AGEL HST pipeline documentation."""
import os
import sys

sys.path.insert(0, os.path.abspath('..'))

project = 'AGEL HST pipeline'
author = 'AGEL collaboration'
extensions = ['myst_parser', 'sphinx.ext.autodoc', 'sphinx.ext.napoleon', 'sphinx.ext.viewcode']
source_suffix = {'.md': 'markdown', '.rst': 'restructuredtext'}
master_doc = 'index'
exclude_patterns = ['_build']

myst_enable_extensions = ['colon_fence', 'deflist']
myst_heading_anchors = 3

# The heavy scientific stack is not needed to document the code (and is not installed on Read the Docs).
autodoc_mock_imports = [
    'astropy', 'astroquery', 'drizzlepac', 'stwcs', 'photutils', 'astroscrappy', 'reproject', 'h5py',
    'lenstronomy', 'aplpy', 'scipy', 'skimage', 'matplotlib', 'seaborn', 'PIL', 'spherical_geometry',
    'pandas', 'numpy', 'yaml', 'tkinter', 'agel_data_compliance',
]
autodoc_member_order = 'bysource'
autodoc_default_options = {'members': True, 'undoc-members': False, 'show-inheritance': False}

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_theme_options = {'navigation_depth': 3}


def _literal_docstrings(app, what, name, obj, options, lines):
    """The docstrings are plain text, not reStructuredText: keep the summary line as prose and show the rest verbatim."""
    body = list(lines)
    while body and not body[0].strip():
        body.pop(0)
    if not body:
        return
    summary, rest = body[0], body[1:]
    while rest and not rest[0].strip():
        rest.pop(0)
    lines[:] = [summary, '']
    if rest:
        lines += ['.. code-block:: text', ''] + ['   ' + l if l.strip() else '' for l in rest] + ['']


def setup(app):
    app.connect('autodoc-process-docstring', _literal_docstrings)
