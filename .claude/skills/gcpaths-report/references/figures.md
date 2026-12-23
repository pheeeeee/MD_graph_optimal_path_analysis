# Stage 7: figures

Tables hold the values; figures let the reader see where the paths run. Show a picture as soon as a result set
exists, not only in the final report: the first question after "do we have the results?" was "where is the graph
with the optimal paths?".

`scripts/report.py` draws the figures below for any system, together with the tables (`report.md`). You look at
every one of them before it goes into the report.

## The figures

| File | Shows | Needs |
|---|---|---|
| `paths_routers.pdf` | (a) every residue that is in the router set of some condition (rows) by condition (columns), with the router share in every cell; (b) the share of every domain and named region | the summary tables |
| `paths_maps.pdf` | one panel per condition: chain traces in the background, every edge that carries at least 1 % of the optimal paths with a width proportional to its share, the routers of rank 3 or better circled and listed; a last panel that names the chains | residue positions |
| `contacts_scatter.pdf` | one panel per condition: router share with the weighted length against the share in the hop graph, one point per residue, with the residues named that differ most | the summary tables |
| `app_paths_runs.pdf`, `app_routers_runs.pdf` | one panel per run, drawn by the package's own tool: the contact graph, the edges on optimal paths, sources and targets marked; and the routers as circles | residue positions, the repository of the package |

The per-condition maps and the matrix belong in the section on the paths, the scatter in the section that separates
contacts from weights, the per-run maps in the appendix. The values drawn are written beside the tables
(`paths_routers_a.csv`, `paths_routers_b.csv`, `paths_maps_edges.csv`, `contacts_scatter.csv`).

## Positions and the view

The maps need one position per residue: a table `node, x, y, z`, named in `study.json` (`"report": {"positions":
...}`). Two ways to get it:

- the Cα positions of one reference structure (enough, and needs no trajectory), or
- mean positions over a trajectory: `python plotting/path_maps.py positions --topology top.pdb --trajectory
  traj.xtc --nodes nodes.csv --out maps` (needs MDAnalysis).

Say in the caption which. A project with simulations has a structure, so look for one before you conclude that
there are no positions. If there really is none, leave the maps out and say so in the report: `report.py` then
writes the other figures, which do not need positions. A layout computed from the contacts alone is allowed in
their place if you want a picture, on one condition: the text and every caption say that it is a schematic layout
and not a structure, and that a distance in it is not a distance in the molecule.

One view serves every map. "Up" points from the targets to the sources. "Right" is the widest direction of the
structure perpendicular to that, unless `study.json` names the chains that should lie left and right (`"view":
{"left": [...], "right": [...]}`; for the package's per-run maps `"map_right": "A,B>C,D"` with target groups). Choose
a view in which the parts of the structure that matter do not hide each other, and keep it for all figures.

Other settings of the block `report`: `names` (the words for sources, targets and the two sides of the target
region), `chain_colors`, `chain_order`, `domain_order`, `map_color_column`, `map_traces`, `positions_unit` and
`map_scale_bar`. The maps of each run colour the residues by `map_color_column` (default: `part`); with more than
about five values their legend is wider than the figure, so colour by a column with few values. They carry a scale
bar of 50 units of the positions when the positions are a structure and none when they are a schematic layout.
With up to three conditions the condition maps and the panel that names the chains stand in one row.

**Traces or dots.** The maps join the residues of a chain in the order of the node table, which draws the backbone
when the positions come from a structure. In a schematic layout, in which neighbours in the sequence are not
neighbours in space, such a line would cross the picture, and the residues are drawn as dots. `report.py` decides
from the positions: it draws traces when residues that follow each other in a chain lie as close as residues in
contact (the 90th percentile of their distances is not above that of the contacts). It prints the two ranges of
distances and its decision, and writes them to `paths_numbers.csv` for the caption. `"map_traces": true` or `false`
overrides the decision.

## Drawing rules that were learned the hard way

The script follows them. They also hold for any figure you add yourself.

- **One view for every map**, so that panels can be compared by eye.
- **Residues stay where they are.** Every panel is drawn on the positions of one structure, and the caption says
  that the panels differ only in the edges. Otherwise a reader takes a long edge for a large movement.
- **Widths and areas mean something.** Line width proportional to the share (the legend gives example widths),
  circle area proportional to the router share.
- **Do not rely on colour alone.** Several chain colours cannot all be told apart by colour-blind readers. A panel
  names each chain at a marked residue; in scatter plots each class has its own marker shape as well as its colour.
- **One hue for one quantity.** A matrix of shares uses a single sequential ramp, with the number printed in every
  cell and the cells of router-set members in bold. Text is dark grey or black, never the colour of a series.
- **Labels must be unambiguous.** A name next to a cloud of points is read as belonging to the nearest one. Names
  cover no point and no other name, are joined to their point by a thin line whenever another point is as near,
  and coinciding points share one block of names. Only a few points per panel are named (the three with the largest
  and the three with the smallest difference), and the caption says how they were chosen.
- **Same axes in every panel** of a figure.
- **Sizes for the page.** The figures are exactly as wide as the text (6.5 in) with fonts of 5 to 7 pt at that size,
  and fonts are embedded.
- **Same file every run.** The figures that `report.py` draws are written without a creation date, and the maps of
  the package tool with a fixed one, so that the same data give the same bytes. Otherwise every rerun changes the
  file, and a later upload sends unchanged pictures again. Do the same in figures of your own
  (`metadata={"CreationDate": None}`).

## Look at the result

Render each figure to PNG and open it (`pdftoppm -r 110 -png figure.pdf out`). Check for labels that overlap or
leave the panel, a title that touches the edge, a legend on top of data, and text too small to read. With many
conditions the matrix columns get narrow and the maps small: if a figure cannot be read, split the conditions over
two calls with two study files, or draw your own version from the value files.

Things the script cannot know and you have to judge:

- whether the automatic view shows the path from sources to targets or hides it behind another chain;
- whether chain names placed at the outermost residue of each chain are clear, or need `chain_colors` and a `view`;
- whether the named residues of the scatter are the ones the text talks about.

## One source of drawing code

Every figure is one function of `report.py`. If the project keeps a notebook, let it import the module, call
`configure("study.json")` and the same functions; a figure drawn by two pieces of code will differ sooner or later.
When a notebook executes these functions, the inline backend must be active (`%matplotlib inline`). With a
non-interactive backend set in the environment the notebook runs without error and stores no picture.
