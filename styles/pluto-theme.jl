# ─────────────────────────────────────────────────────────────────────────────
# Site theme for the exported notebook pages.
#
# The notebook pages (01-*.jl … exported to HTML by PlutoSliderServer) can't
# read an external stylesheet the way index.html does — each export is a
# self-contained HTML file with Pluto's own CSS baked in. The supported way to
# theme them is to inject a <style> block FROM INSIDE the notebook, which Pluto
# embeds into the export.
#
# HOW TO USE
#   1. Copy the `begin … end` cell below into a new cell near the TOP of each
#      notebook (right after the title/frontmatter cell is a good spot).
#   2. Run the notebook locally (`import Pluto; Pluto.run()`) and tweak the
#      selectors/colours to taste — see the caveat on Pluto versions below.
#   3. Push; CI re-exports the page with the theme embedded.
#
# WHAT IT CAN AND CAN'T DO
#   Can:   page background, prose colour/font (Raleway), heading accent,
#          link colour, blockquote/admonition and code-block surfaces — i.e.
#          the palette from styles/reference/custom.css (#242424 / #cccccc /
#          #33C3F0 accent / #ffc107 headings).
#   Can't (cleanly): Pluto's top "Edit or run" toolbar and the cell brackets/
#          chrome, and MathJax internals — those carry high-specificity styles.
#          You match the palette and typography, not every pixel.
#
# CAVEAT: Pluto exposes CSS custom properties (e.g. --main-bg-color) but their
# names drift between Pluto versions, so this cell ALSO sets element-level
# overrides with !important as a fallback. If a colour doesn't take on your
# Pluto version, inspect the element in the browser and add its selector here.
# ─────────────────────────────────────────────────────────────────────────────

begin
    using HypertextLiteral

    @htl """
    <style>
    @import url('https://fonts.googleapis.com/css2?family=Raleway:wght@300;400;600;700&display=swap');

    /* Pluto CSS variables (names can vary by version — element rules below back these up) */
    :root {
        --main-bg-color: #242424;
        --pluto-output-color: #cccccc;
        --pluto-output-h-color: #ffffff;
        --rule-color: #3d3e42;
        --cursor-color: #33C3F0;
    }

    /* page background */
    html, body, main, pluto-notebook { background: #242424 !important; }

    /* prose — custom.css body colour + Raleway */
    pluto-output, pluto-output p, pluto-output li, pluto-output td, pluto-output th {
        color: #cccccc;
        font-family: "Raleway", -apple-system, system-ui, sans-serif;
    }

    /* headings — gold accent from custom.css toggle knob */
    pluto-output h1, pluto-output h2, pluto-output h3,
    pluto-output h4, pluto-output h5, pluto-output h6 {
        color: #ffc107;
        font-family: "Raleway", sans-serif;
        font-weight: 600;
    }
    pluto-output h1 {
        text-transform: uppercase; letter-spacing: .12rem;
        border-bottom: 1px solid #3d3e42; padding-bottom: .2em;
    }

    /* links — the #33C3F0 accent */
    pluto-output a { color: #33C3F0; }
    pluto-output a:hover { color: #5fd0f5; }

    /* callouts / admonitions / quotes on the surface colour */
    pluto-output blockquote, pluto-output .admonition {
        background: #28292c !important;
        border-left: 3px solid #33C3F0 !important;
        color: #bcbcbc;
    }

    /* code surfaces (JuliaMono stays; just darken the background) */
    pluto-output pre, pluto-output code, pluto-output .cm-editor {
        background: #1e1f22 !important;
    }
    </style>
    """
end
