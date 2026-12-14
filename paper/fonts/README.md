# Fonts for the figures

Latin Modern Sans (the OpenType version of Computer Modern Sans, the text font of the Bioinformatics LaTeX template),
so that the figures use the same typeface as the manuscript. Unmodified files from the Latin Modern distribution
(version 2.004, GUST e-foundry), redistributed under the GUST Font License (`GUST-FONT-LICENSE.txt`, LPPL 1.3c):

- `lmsans8-regular.otf`, `lmsans8-oblique.otf`: text at 8 pt (design size 8 pt)
- `lmsans10-bold.otf`: bold (panel letters, callout numbers)
- `lmroman8-italic.otf`: maths letters ($y$, $k$) in the editable PowerPoint versions of the schematics

`figstyle.setup()` registers them with matplotlib; mathematics uses matplotlib's bundled Computer Modern (`cm`).

The `.pptx` versions of the schematic figures (e.g. `figures/fig1_overview.pptx`, written by `make_fig1.py`) name
these fonts (LM Sans 8, LM Sans 10, LM Roman 8). Install the four `.otf` files on the machine that opens them
(Windows: right-click, Install; macOS: open in Font Book); otherwise PowerPoint substitutes another font.
