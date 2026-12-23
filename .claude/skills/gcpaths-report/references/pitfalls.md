# Pitfalls

What went wrong, or nearly did, when this workflow was carried out. Each entry says what to do instead. Read the
first three parts before stage 3, the fourth before stage 6, the rest before stage 8.

## Inputs and runs

- **Two packages with one name.** A project can hold another package that is also imported as `gcpaths`. Check the
  import path and the version before every run, and record the commit. `run_all.sh` does.
- **Writing into the clone.** Running Python from a clone leaves `__pycache__` folders, and `git status` refreshes
  the index. Set `PYTHONDONTWRITEBYTECODE=1` and `GIT_OPTIONAL_LOCKS=0` for every command, the package tests
  included, and check at the end of a run that `git status --porcelain --ignored` is still empty.
- **The unit of the length.** With source–target distances far below 1, path lengths that differ can fall within the
  package's tie tolerance. Use a unit in which the distances are of order 1 or more.
- **Column names of the package.** `length`, `gc_length` and `min_gc` are named after GC. With another length they
  are summed lengths and exp(−largest edge length). Write this down once, or a caption will be wrong.
- **The node table changes after the runs.** Every manifest records the hash of `nodes.csv`. A region name added to
  it later makes the output check fail for every run. Put the labels that only the report needs (classes of edges,
  named regions) into the label table.
- **Whole numbers stored as floats.** A window or node column read from CSV as `0.0, 1.0` makes the package stop.
  `make_gc_edges.py` writes integers; a reader of your own has to.
- **Residues without an edge.** The node table lists every residue of the system. Taking the largest node number of
  an edge table as N loses the residues that never have an edge.
- **A file system that counts files.** Thousands of small output files can exhaust a file-count quota before the
  size quota. Check before a large job.
- **A warning that is not an error.** `gcpaths knockout` prints `RuntimeWarning: invalid value encountered in
  subtract` for a run in which some pair has no path: the difference of two infinite distances is taken and then
  masked. The results are unaffected. Judge a command by its `manifest.json` and by the output checks, not by a
  silent log.
- **Outputs made from other inputs.** The manifest of every command records the path and the hash of its input
  tables. Outputs copied in from another folder fail the path comparison of the output check even when the hashes
  agree. Run the commands on the input tables of the study itself.
- **An output folder inside the package outputs.** If a folder for summaries, tables or numbers resolves into the
  folder of the package outputs (through a symbolic link, or because both were named `results`), files land among
  the primary data. The scripts refuse; keep the layout of `templates/README.md`.

## What the graphs themselves tell you

`describe_graphs.py` prints a note for each of the properties below (stage 3, before the first run). A note is not a
failed check. It is a property of the graph set that changes what the report may say. Each one gets a line in the
plan, a sentence where the report describes the data, an item under Limits when it limits a comparison, and a place
in the final message when it touches what the user believes about their data.

- **Runs that agree too well** (`same weights`). Two independent simulations do not give the same weight to the
  last digit on most contacts. Find out what differs: the edges that differ are few, so list them and look where
  they lie. Usual causes are a file copied under a second name and a run built from another by changing some
  contacts.
  - *Identical tables* are an error; `check_outputs.py` fails. Do not go on with both.
  - *Nearly identical tables*: keep the run under the condition the user gave it, because the labels are theirs,
    and do not count it as a replica. The scripts still treat it as a run, so the text has to carry this: say
    wherever conditions are compared that the two runs are not independent, give the number of weights that differ
    and where they lie, say what the other runs of the condition show without it, and never present the agreement
    of the two runs as a confirmation. Put it first in the final message, with the question to the user. It is not
    a reason to stop: the analysis is the same either way, and a rerun without the run is cheap.
- **One list of contacts for all runs** (`same contacts`). The contacts were fixed when the graphs were built, from
  a reference structure or a list. Then nothing in the study can show contacts that change between runs or
  conditions, and the hop graph is one graph for all runs: what the comparison with the hop graph says about one
  run it says about all, and the column "also with the hop length" of the table of changes stays empty by
  construction. Say it once where the data are described, and under Limits.
- **Contacts that separate the conditions** (`contacts`, table `graph_contacts.csv`). If a few contacts are much
  shorter or longer in every run of a condition than in every run of the reference, the difference between the
  conditions is already in the graphs that were handed over. The path analysis then shows whether these contacts
  lie on the routes and whether the optimal paths follow them; it cannot say why their weights differ. Give the
  contacts in the report, as a table when they are few, and say this in the limits and in the final message. With
  one run per condition the same table lists differences between two runs, and many of them are noise.
- **Runs with fewer windows** (`windows`). Each run is averaged over its own windows, so the scripts need no
  change. The report says which run has fewer and, if known, why.
- **A value that repeats** (`repeated length`, `few lengths`). Weights measured in a simulation do not repeat. One
  value on many edges at an end of the range is a limit that was set when the graphs were built: the true weights
  lie beyond it, and the report says so. Weights rounded to few digits repeat everywhere and make optimal paths
  tie; `summarize.py` then stops (`adapting.md`, section 5).
- **Ends that are not connected** (`ends apart`, `no edge`, `no path`). The notes say before the runs which pairs
  will have no path, and whether a window has none at all. What to do is in the next part.
- **Classes that do not separate the weights** (`classes`). The stratified shuffle keeps the difference between the
  edges inside a `part` and the edges between parts. If the two do not differ, or another grouping of the residues
  separates the weights better, the test says little. And if the class "between parts" mixes the stiff interfaces
  inside a structural unit with the few soft interfaces between units, which every path has to cross, shuffled
  paths come out shorter than observed ones for that reason alone. Decide `part` with the table of the script
  before the first run, and run a second choice where a conclusion depends on it (`inputs.md`, section 3).

## Missing paths

- **Chain ends without edges.** When the graphs have no edge between consecutive residues, the last residues of a
  chain can have no edge at all in a window, or sit in a tiny separate piece. Pairs ending there have no path. Count
  them, name the residues, average over the pairs that have a path.
- **A window without any path.** The run value of every share is then undefined. Diagnose (which contacts between
  which parts are gone, window by window), exclude the run, keep its files, and say so in the report with numbers.
- **"No path" is information.** Do not add edges to make paths appear, and do not drop the window silently.

## Counting and ranking

- **Shared ranks.** Residues with equal shares share a rank; a "top 20" set can hold 23 residues, and the first rank
  can be held by three. Read every row of a rank. A sentence that names "the first-ranked residue" may be wrong.
- **Equal shares do not mean the same paths.** Check on the path lists before saying so.
- **End residues on other paths.** A source or target also lies between the ends of other pairs. The package does
  not rank them; they have a table of their own, with the pairs that have the residue as an end left out of the
  denominator.
- **Ends in region shares.** The two ends of a path do not count for a region share. Say it in the definitions.
- **A mean is not a typical run.** A residue can be in the router set of a condition through the mean of several
  runs and in the router set of only one of them. The rank tables print the number of runs beside the mean; say it
  in the text.
- **Quantities of the mean.** A rank correlation, an effective number of routers or an overlap computed from mean
  shares can lie outside the range of the single runs. Explain it where it is shown; do not "repair" it.
- **Many shortest paths in the hop graph.** The hop shares use the fractions over all shortest paths. A share in the
  hop graph is spread over more residues for this reason alone.
- **Few pairs.** With a handful of pairs a share moves in large steps and a quantile is a single pair. Quote counts.
- **A label is a claim.** A number filed under a name ("paths that go first into domain X") is only as true as
  the name. A route string merges consecutive residues of one domain and does not count steps. Check such a claim
  on the path lists.

## Claims

- **"Every", "all", "never", "only".** Check each window, run and condition. A contact that exists in every window
  can still carry no path in some conditions.
- **Loose summaries of numbers.** "Two thirds" for values that run from a half to five sixths is wrong for some of
  them. Give the values or the range. Number words also escape the audit of numbers, which reads digits.
- **One run per condition.** Differences between such conditions are differences between single runs. Never write
  them as an effect of the condition, and do not read a trend into an ordering of four values.
- **Window durations.** A variance measured over a longer window contains slower motions. Runs with different window
  durations are not on one scale; shares are unchanged only by a factor common to all edges of a window.
- **Runs with other settings.** If one run was simulated with different constraints or cut-offs, it stays in its
  condition, and the report says so wherever fluctuations are compared.
- **Shuffle p-values.** They are per residue or per pair, not corrected for their number, and cannot be smaller than
  1/(M+1). A residue above the shuffles is not thereby shown to be functionally important.
- **A removal is a calculation on the graph**, not a mutation. It says nothing about how the molecule would move
  without the residue.

## Figures and report

- **A notebook that stores no pictures.** With a non-interactive matplotlib backend set in the environment, a
  notebook executes without error and saves no figure. Use the inline backend inside the notebook.
- **PDFs that change on every run.** Matplotlib writes a creation date. `report.py` leaves it out; do the same in
  figures of your own, or every rerun looks like a changed figure to version control and to an upload.
- **Labels in crowded plots.** See `figures.md`: lines from names to points, shared blocks for coinciding points,
  few names per panel.
- **Tables that are only scaled down.** Restructure a wide table before shrinking it.
- **Raw symbols in LaTeX.** A Greek letter or an underscore typed into the text stops pdflatex. The tables are
  converted by the script; your sentences are not.
- **Summaries that drift.** A summary written before the last correction quotes old numbers. Its numbers go through
  the same check as the rest.

## Working habits

- **One local run before all runs.**
- **Tables before text; a picture with every result set.**
- **Never delete or overwrite data you did not create**, and treat excluded runs as kept, not removed.
- **Publishing is a separate act.** Push, upload or share only when asked, and say what went out.
- **Unpublished sources stay inside the project.** Region names, identifiers of manuscripts and results do not go
  into a public repository, a public issue or a shared template.
- **Write the record as you go**: plan revisions, README log, what was excluded and why. The next person, or the next
  session, has only the files.
