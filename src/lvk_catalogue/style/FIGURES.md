# Figure style: how James's figures look, and why

From the six favourite papers (Dynamic SBI, deep ensembles, dwarf galaxies,
Peregrine, Albatross; the blackjax paper's figures are co-author-made), the
matplotlib style file `templates/figures/ja-v1.5.mplstyle`, and the LaTeX
around 62 figures. Golden rule: **no figure may look AI-generated.**

## 1. Plots

| Choice | What James does | Why it works |
|---|---|---|
| Typeface | LaTeX-rendered serif (Computer Modern) for every label, tick and legend, set by the style file (`text.usetex`) | the figure reads as part of the paper, with the same glyphs as the body text and equations |
| Axes | a full box: ticks inward on all four sides, with minor ticks; **no grid** | measurement-instrument look; values readable from either side without visual clutter |
| Labels | symbol + unit in brackets: `$t$ [Myr]`, `$\mathcal{M}$ [M$_\odot$]`, `$d_L$ [Mpc]`; plain words only where there's no symbol ("Time [min]", "Training Set Size") | every axis is a quantity from the paper, written as in the paper |
| Panel identity | a short label **inside** the panel (bottom- or top-left: "Mass Loss", "Final Stream", `$q = M_2/M_1$`) rather than a title above it; titles only when a grid compares methods (Dynamic SBI Fig. 3) | saves vertical space; the label sits next to the data |
| Font size | large: 16–20 pt on a 6-inch canvas (style file), so labels are close to body-text size after scaling | readable when printed at column width |
| Colour | few hues, chosen deliberately, and consistent across a paper. Recurring: orange (`#ff6600`-like) for the main result, pink/magenta and purple for comparisons, light blue for data/training, black for truth/reference. Sequential data uses one perceptual ramp (plasma, or light → orange/purple). Never rainbow/jet | colour encodes the comparison, not decoration; one method keeps one colour throughout the paper |
| Uncertainty | 1D marginals as a single line with shaded 68/95% bands; truth or reference as a **dashed black vertical line**; 2D as contour lines over faint samples or step histograms; coverage as P–P curves against a dashed diagonal | the eye goes to the comparison (line vs dashed truth); shading carries the uncertainty without clutter |
| Legends | frameless; inside an empty region of the axes, or as one row under a multi-panel figure (deep ensembles KL figure) | no boxes competing with the data |
| Multi-panel grids | aligned axes, identical styling across panels, inner tick labels dropped where shared, `figure*` with `width=\linewidth` | small multiples: the reader compares like with like |
| Annotation | sparing and functional: a dashed zoom box between panels (Albatross), an arrow to "Start at $t = -t_{\rm age}$", the value of a threshold on a line ("$r_{\rm c,b} = 0.19$ kpc") | explains the one thing that needs explaining |

## 2. Schematics (Dynamic SBI Fig. 1, Peregrine and Albatross schematics)

- A **process figure**: numbered or named steps in rounded boxes, each with a bold capitalised header and two to four bullet points of real content (equations included), connected by heavy arrows or cycle arrows.
- **Grounded in the actual data:** the Peregrine schematic shows real posteriors shrinking round by round and real strain data in the margins. It's a figure of *this* analysis, not a generic flowchart.
- **A soft palette, one colour per role** (simulation, shared resources, training), echoed by the summary strips beneath each column.
- **Placement:** full width at the top of the introduction, with a caption opening "\textbf{Name of the method:} Summary figure detailing ...".

## 3. Placement and captions (measured)

- **Mostly `figure*` at full width:** Dynamic SBI 6/6, deep ensembles 8/8, Peregrine 11/12, Albatross 7/9. Single-column figures (`\columnwidth`, `0.99\columnwidth`) are used for single plots in letters and appendices.
- **Captions open with a bold title** in the recent papers, every caption in Dynamic SBI and deep ensembles: `\textbf{Comparison of DS-A, Round-based, and amortised methods.}` or `\textbf{Strong Gravitational Lensing:}`, then the text.
- **Captions guide panel by panel:** `\emph{Left:} ... \emph{Right:} ...` / `\emph{Left (corner plot):}`.
- **Captions are long and self-contained:** median 66 words. They name colours and line styles explicitly ("blue", "black", "orange", "pink", "dashed") and point to the section where the figure is discussed.
- Files are vector PDF wherever possible; PNG only for heavy scatter or images.

## 4. What makes a figure look AI-generated: never do these

- The default matplotlib look: DejaVu Sans, `tab10` colours, ticks only on the left and bottom, grey grids, seaborn themes.
- Titles on every panel that restate the axes ("Loss vs Epoch"), or a suptitle that repeats the caption.
- More hues than comparisons; rainbow/jet colormaps; gradient fills; shadows; rounded legend boxes with frames.
- Decorative schematics: icons, emoji, stock pictograms, glossy 3D boxes, or flowcharts that could illustrate any paper.
- Text boxes full of numbers placed over the data; arrows and callouts on everything.
- Axis labels without units, or written in prose ("Value of parameter").
- Fonts that are tiny once scaled, or that don't match the paper.
- 3D plots, pie charts, dual y-axes without need.
- Panel letters `(a)`, `(b)` *as a substitute* for a guided caption. James's captions use Left/Right/Top/Bottom.

## 5. Checklist for every new figure

1. `plt.style.use("templates/figures/ja-v1.5.mplstyle")`. If labels need amsmath, add it to `text.latex.preamble` after loading the style.
2. Colours from the paper's single colour map: the `colours:` block in its `skeleton.md` (role -> #rrggbb, required by `skeleton.py check`), read in plotting code with `templates/figures/paper_colours.py`. One map per paper, never a hard-coded colour in a figure script.
3. Every axis is symbol + [unit]; panel identity sits inside the panel.
4. Uncertainty shown as bands or contours; truth or reference dashed black.
5. Multi-panel → `figure*`, `width=\linewidth`, aligned and shared axes.
6. Caption: `\textbf{Title.}` or `\textbf{Title:}`, then a panel-by-panel guide naming colours and line styles, then what to conclude, plus the section that discusses it.
7. Save as PDF; check it at the printed size (column or text width) before using it.
