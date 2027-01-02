"""Sphinx configuration for the CFVTool educational documentation site."""

from datetime import datetime

project = "CFVTool"
author = "CFVTool Contributors"
copyright = f"{datetime.now().year}, {author}"
release = "1.0.0"

extensions = [
    "myst_parser",
    "sphinx_design",
    "sphinx_copybutton",
    "sphinx.ext.mathjax",
]

# MyST Markdown configuration (enables $...$, $$...$$, ::: cards/tabs/admonitions)
myst_enable_extensions = [
    "dollarmath",
    "amsmath",
    "colon_fence",
    "deflist",
    "attrs_inline",
    "substitution",
]
myst_heading_anchors = 3
myst_dmath_double_inline = True

# Exclude legacy top-level Doxygen markdown pages from Sphinx to avoid duplicate docs
# while keeping `cmake --build build --target doc` (Doxygen) 100% compatible.
exclude_patterns = [
    "_build",
    "Thumbs.db",
    ".DS_Store",
    "scripts",
    "boundary_conditions.md",
    "code_map.md",
    "discretization_operators.md",
    "fields.md",
    "fv_fundamentals.md",
    "mainpage.md",
    "mesh_and_indexing.md",
    "mesh_types.md",
    "solvers_and_pipeline.md",
    "sparse_assembly.md",
    "tutorial_diffusion.md",
    "visualization.md",
]

html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_js_files = ["sidebar-fix.js"]

# Textbook-style theme (PyData / Jupyter Book ecosystem)
html_theme = "sphinx_book_theme"
html_title = "CFVTool — Learn the Finite Volume Method"
html_short_title = "CFVTool"

html_theme_options = {
    "repository_url": "https://github.com/behzaadh/CFVTool",
    "repository_branch": "main",
    "path_to_docs": "docs",
    "use_repository_button": True,
    "use_issues_button": True,
    "use_download_button": True,
    "home_page_in_toc": True,
    "show_toc_level": 2,
    "navigation_with_keys": False,
    "extra_footer": (
        "<p>Educational Finite Volume Method (FVM) companion for <strong>CFVTool</strong> "
        "(C++17, Python, MATLAB, Julia). Based on Versteeg &amp; Malalasekera (2nd ed.), "
        "Moukalled et al. (2016) "
        "and the FiniteVolumeTransportPhenomena toolbox family.</p>"
    ),
}

# Copybutton: strip shell prompts automatically when copying commands
copybutton_prompt_text = r"\$ |>>> |\.\.\. "
copybutton_prompt_is_regexp = True

# MathJax 3 configuration for crisp equations
mathjax3_config = {
    "tex": {
        "inlineMath": [["$", "$"], ["\\(", "\\)"]],
        "displayMath": [["$$", "$$"], ["\\[", "\\]"]],
    }
}
