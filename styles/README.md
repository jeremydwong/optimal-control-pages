# Styling

This site has **two** surfaces, styled two different ways, because they're
generated differently.

## 1. `index.html` — the landing page (full control)

Hand-written, so it takes the theme directly. It links
[`reference/normalize.css`](reference/normalize.css) and
[`reference/skeleton.css`](reference/skeleton.css) for the base reset + Raleway
typography, and reproduces the palette, `.docs-header` title, cards, and the
light/dark **toggle switch** from [`reference/custom.css`](reference/custom.css)
in an inline `<style>` block (each rule cited back to its source). `custom.css`
isn't linked wholesale because its bare `input`/`label` rules exist only for its
toggle and would misstyle other elements. Palette:

| token | value | source in `custom.css` |
| --- | --- | --- |
| background | `#242424` | `html { background-color }` |
| surface | `#28292c` | `:root { --dark }` |
| text | `#cccccc` | `body { color }` |
| accent | `#33C3F0` | `.navbar-link.active` / Skeleton `.button-primary` |
| heading gold | `#ffc107` | toggle checked-knob gradient |

## 2. The notebook pages (`01-*.jl` → exported HTML) — inject, don't link

Each Pluto export is a **self-contained HTML file with Pluto's own CSS baked
in**; there's no shared external stylesheet to drop in. To theme them, paste the
cell from [`pluto-theme.jl`](pluto-theme.jl) near the top of each notebook — it
emits an `@htl` `<style>` block that Pluto embeds into the export, overriding the
defaults with the same palette. See that file's header for what it can and can't
restyle (palette/typography: yes; Pluto's toolbar and MathJax internals: no) and
the note that Pluto's CSS-variable names drift between versions.

## Reference files

[`reference/`](reference/) holds the three uploaded stylesheets verbatim
(`normalize.css`, `skeleton.css`, `custom.css`) as the source of truth for the
palette and the toggle switch, shared with the sibling sites
(`fractions_for_6_year_olds`, `imaginary_numbers_for_teenagers`,
`quaternions_for_simulation`).
