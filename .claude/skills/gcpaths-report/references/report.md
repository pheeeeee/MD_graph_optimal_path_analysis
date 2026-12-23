# Stage 8: the report

The report is the reader-facing account of the study. The project's README or log is the work record. Keep them
apart: the report describes the final, correct analysis and nothing about how you got there.

`scripts/report.py` writes every table, every figure and a file of further numbers from the summary tables.
`templates/report/` holds LaTeX skeletons of the sections: structure, definitions as equations and captions are
written out; every place to fill in is a red `\tofill{...}` with a note on what belongs there, and the skeleton
compiles before any table exists. You write the findings.

## Contents

1. Before writing
2. Structure
3. What each part contains
4. Writing rules
5. Names of residues and regions
6. Tables, figures and numbers
7. LaTeX practice
8. The summary
9. Text that the user supplies

## 1. Before writing

- If the project has its own skill or rules for reports, read them now. They decide where files go, how sections are
  added and how the report is built and published. Their template wins; copy only the session files of the skeleton.
- Read the report sections that already exist, so that notation, section numbering and cross-references continue.
- Decide the outline, write it down, then write. If the project wants an outline approved first, do that. The
  outline below was settled with the user for this kind of study and needs no new approval.
- Check `adapting.md`, section 7: which tables your study does not have. Delete their blocks from the skeleton.

## 2. Structure

Two result sections, a summary, an appendix. One section would be too long, and the two ask different questions.

| Part | Title (adapt the nouns) | Asks |
|---|---|---|
| Section on the paths | Optimal paths from the sources to the targets | how long are the paths, through which residues, regions and contacts do they run, where do they cross between domains and into the target region, what differs between conditions |
| Section on contacts and weights | Contacts or weights: what sets the paths | how much of the first section is given by the contact pattern alone, how much by the weights, and whether any residue is necessary |
| Summary | Summary | what a reader should take away, in a few paragraphs |
| Appendix | named regions; router sets in rank order; maps of each run; pairs with a path in every window; end residues on other paths | the detail behind the sections |

Every result section has the same skeleton:

1. An opening paragraph and the questions as a short list, with a pointer to each subsection.
2. **Definitions and data**: runs and conditions; which runs are not analysed and why; the length of an edge and of a
   path; sources, targets, pairs; every quantity as an equation; the averaging rule; the pairs with a path.
3. One subsection per question: a sentence that says which table or figure it reads, then findings as a list.
4. **Limits.**
5. **Data and programs**: graph set, package with version and commit, how the weight was given to it, the scripts,
   the result folders, the checks and their outcome.

A small study (two runs, a few dozen pairs) keeps this structure and gets shorter: fewer findings per subsection,
no subsection without a table to read. `report.py` writes the same tables for any size; keep in the main text the
ones a finding rests on and move the others to the appendix. It does not lose the definitions, the limits or the
check.

Without a reference condition there is no table of changes and no subsection on differences between conditions.
Describe how the runs differ, with their values side by side, as differences between runs. Do not make up a rule
for a "change" to fill the gap.

## 3. What each part contains

**Section on the paths** (figures `paths_routers`, `paths_maps`)

| Subsection | Content | Table or figure |
|---|---|---|
| Path length | median, window medians, 5–95 % range of the path length and its stiffness per condition; per target group; steps, fewest steps, extra steps; the weakest step and its class; the last window of runs that end in an event | `paths_length`, `paths_groups`, `paths_steps`, `paths_weakest` |
| Routers | how many residues carry paths; the router set by chain and domain; residues in every router set; the leading residues with the spread between replicas; first-ranked residue per run; shares by target group | `paths_routers` (a), `app_routers_*` |
| Regions | share of each domain and named region | `paths_routers` (b) |
| Paths | number of edges used, concentration on the busiest edges, the busiest edges, the step between domains | `paths_maps` |
| Entry and exit | exit chain or domain, entry module, entry through the module of the own target, first crossings with their length | `paths_entry`, `paths_entry_own`, `paths_crossings` |
| Differences between conditions | the rule as equations, the residues it lists, which also change in the hop graph | `paths_changes` |

**Section on contacts and weights** (figure `contacts_scatter`)

| Subsection | Content | Table |
|---|---|---|
| Hop graph | routers in common, rank correlation, concentration, examples above and below the diagonal | `contacts_hop` |
| Shuffled weights | routers against the shuffles per run; the residues of every router set; path lengths against shuffled lengths | `contacts_shuffle_routers`, `contacts_shuffle_common`, `contacts_shuffle_pairs` |
| Removal of a router | first-ranked residues; all removals; those that lose pairs | `contacts_knockout`, `contacts_knockout_extremes` |
| Another weight (if available) | router sets in common, correlations | `contacts_other` |

**Appendix**: `app_regions`, `app_routers_<condition>` (one per condition, on landscape pages), `app_paths_runs` and
`app_routers_runs` (figures), `app_windows`, `app_end_residues`.

## 4. Writing rules

- **State only what the data show.** Keep what is measured apart from what is interpreted. If something cannot be
  decided from the data, say that it cannot.
- **Do not generalize beyond what was run.** One run per condition is one run. Write "the run with the ligand", not
  "with the ligand"; "differs between the runs", not "increases with the dose".
- **Give spread and n.** Wherever a condition has replicas, give the smallest and largest run beside the mean.
  Wherever a share rests on few pairs, give the count.
- **Definitions before results**, as equations, so that the method can be read without the code.
- **Plain, precise sentences.** Short and declarative; no promotional adjectives; no claims of importance. One idea
  per list item, two or three sentences at most.
- **Numbers carry units**, ranges use an en dash, thousands a separator, percent a thin space before the sign in
  LaTeX (`7.7\,\%`). Use the same number of decimals for the same quantity everywhere.
- **Captions stand alone**: what is shown, over which runs and windows, how averaged, what marks and colours mean,
  how named points were chosen.
- **Events need their criterion.** If the text mentions a rupture, an unbinding or a lifetime, state the criterion
  that defines it, once per section.
- **The report shows the final analysis only.** Superseded versions, bugs and comparisons of old against new belong
  in the README log.
- **Explain surprising numbers where they appear.** For example, when a value computed from the mean of several runs
  lies outside the range of the single runs, say why in the definitions and in the caption.

## 5. Names of residues and regions

- Write chains and domains the way the project does, and the same way in text, tables and figures.
- Name a residue by domain, residue type and number, and add a region in brackets only where a published source
  defines that region and its residues, for example "N-lobe Thr160" or "C-lobe Tyr35 (activation loop)". The tables print residues this
  way from the node table and the label table. Print the table of named regions, with the source of every name, in
  the appendix (`app_regions`).
- Never invent region names, and do not describe a group of residues by a structural term the sources do not use.
- If the project's region table draws on unpublished material, do not copy that material or its identifier into
  anything that leaves the project.

## 6. Tables, figures and numbers

```bash
python scripts/report.py           # reads study.json and the summary tables
```

- It writes one tabular per table (`report/tables/<name>.tex`), each table again as CSV exactly as shown
  (`results/report/<name>.csv`), the figures (`report/figures/`), and `results/report/paths_numbers.csv` and
  `contacts_numbers.csv` with further numbers a text is likely to quote (name, value, unit, source).
- The block `report` of `study.json` sets the words of your study in headers and captions (`names`), the decimals
  of a length, LaTeX forms of names (`tex`), and the folders.
- **Write the text from the files.** Open the table CSVs and the numbers files and copy from there. When you need a
  number that is not there, compute it in a small script of your own from the summary tables and write it to a file
  first.
- Every number that you put into the text also goes, as you typed it, into `report/text_checks.py`
  (`verification.md`). Do this while you write, sentence by sentence; collecting them afterwards loses some.
- Spread stands on its own row under the value it belongs to ("range of its 4 runs"). Marks in cells are explained
  in the caption.
- If a table is too wide after `\resizebox`, restructure it before shrinking it: split it into blocks under one
  another, move a repeated label into a block title, or put it on a landscape page.

## 7. LaTeX practice

- Wide tables: `\resizebox{\linewidth}{!}{\input{tables/...}}`. Use it only for tables wider than the text; it also
  enlarges narrow ones. Very wide tables (the rank tables) go on landscape pages (`pdflscape`), one table per
  page with `\clearpage` between them: a second table in the same `landscape` environment is otherwise moved to a
  float page that is not turned and is cut at the page edge, and the log says nothing. Only the rendered page
  shows it.
- The skeleton has one switch for the kind of weight, `\ifstiffness` in `report.tex`: `\stiffnesstrue` for an
  edge length that is a variance, `\stiffnessfalse` for −ln of a correlation. Definitions, captions and limits
  follow it.
- Check which packages the report's preamble loads before using a command. A small TeX installation may lack fonts:
  with `fontenc` T1 and without `lmodern` the text is set in bitmap fonts (the skeleton loads `lmodern` if it is
  installed), and there may be no bold italic (never put emphasis inside bold).
- Text you type must be LaTeX: Greek letters in math mode (`$\gamma\varepsilon$`, not γε), underscores escaped
  (`epsilon\_g`), percent signs escaped. A raw Greek letter or underscore from a table name or from pasted text
  stops pdflatex. `report.py` converts the cells of its tables itself.
- Compile until references are stable (two or three passes), then search the log for `undefined`, `Overfull` and
  `Float too large`. All must be absent; a figure with a long caption can be too tall for the page, and then the
  caption is the thing to shorten. Search the section files for `\tofill{`: none may remain, and the compiled
  text shows no red note.
- LaTeX writes outside the report folder unless told otherwise: caches and generated fonts go to a folder of the
  TeX installation or of the home directory. Where nothing may be written outside the project, set `TEXMFVAR`,
  `TEXMFCACHE` and `VARTEXFONTS` to a folder of the study, as `templates/env.sh` does.
- Render the pages to images and look at every one: floats that drift pages away, tables too small to read, a
  figure cut at the margin. A sheet of small page images is enough for a first pass
  (`pdftoppm -r 40 -png report.pdf pages/p`), then open the pages with tables and figures at a readable size.
- The report states the counts of its own check through the macros of `tables/check_counts.tex`
  (`verification.md`, step 6). Compile once more after the last run of the check.
- Every `\ref` needs its `\label`; every table and figure is referred to in the text.

## 8. The summary

The summary is prose, not a list: three short paragraphs for a study of this size. The pattern that the user chose:

- first paragraph: where the paths run (the one or two most general facts, then how routes differ between targets
  and runs, with one concrete example);
- second paragraph: what the weights do (the weakest step, what happens before an event such as a rupture);
- third paragraph: contacts against weights and redundancy, then one sentence of interpretation that is clearly
  marked as such ("These results suggest ..."), and a last sentence that states the main limit ("With one simulation
  per condition and unequal window durations, the differences between runs cannot be attributed to ... alone").

Past tense, numbers with their ranges, no new result that the sections do not contain. Open the summary section with
one or two sentences that tie any shorthand ("interface", "path compliance", "unweighted graph") to the definitions
of the sections. Every number of the summary goes through the same check as the rest.

## 9. Text that the user supplies

When the user gives you text for the report (a summary, a paragraph), it is their text. Your part is to make sure
that it is true and that it fits the report.

1. **Check every statement against the primary files**, one by one, including "every", "none" and "only" (window by
   window, run by run). Do it with a script, and keep the script.
2. **A statement that holds goes in with their wording.** Change only what the conventions of the report require:
   the format of numbers and units, the way residues, chains and conditions are written in the rest of the report,
   and LaTeX typesetting. Do not improve the style.
3. **A statement that does not hold does not go in as it stands, and you do not repair it silently.** Write the
   smallest correction that makes it true (the right number; "in five of the six windows" for "in all windows"; two
   residues that share a rank for "the first-ranked residue"), put that in, and tell the user which statement it
   was, what the files give, and what you wrote. If no small correction exists, leave the sentence out and say so.
4. **A statement that is true but leaves something out** (a list of parts that does not add up to the whole, a
   number without its unit, a mean where the runs differ widely) stays as they wrote it. Name it in your message
   and offer the completion; it is their decision.
5. **A bridge to the report.** If their text uses terms the report defines differently or not at all, add one or
   two sentences before it that tie the terms to the definitions. Say that you added them. If there are no result
   sections yet, define the terms there in plain words.
6. **Their numbers go into `report/text_checks.py`** like any others.
7. **Tell them**, in this order: what did not hold and what you wrote instead; what held; what else you changed;
   what you left as they wrote it although a reader could stumble; how you checked; what you could not verify.
