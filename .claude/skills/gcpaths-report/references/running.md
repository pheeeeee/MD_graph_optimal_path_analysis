# Stages 1, 4 and 5: environment, runs, and checks of the outputs

## Contents

1. Environment and guards
2. The ten commands of one run
3. Order of work, timing, job scheduler
4. What a run leaves behind
5. Checks of the outputs
6. Missing paths, and which runs can be analysed

## 1. Environment and guards

- Python 3.9 or later with NumPy, SciPy, pandas and pyarrow; NetworkX for the independent checks, matplotlib for the
  figures, MDAnalysis only if residue positions are taken from a trajectory.
- The package can be installed (`pip install .`) or used from a clone without installing it. In a shared or
  reproducible project, prefer the clone: put `<clone>/src` first on `PYTHONPATH`, set `PYTHONDONTWRITEBYTECODE=1`,
  and nothing is written into the clone. Never install into a home directory or an environment you do not own
  without being asked.
- **Record the version**: repository URL, commit hash, package version, date. A branch name is not enough.
- **Guard every run** against the wrong code. Before the first command, check that
  - the clone is at the recorded commit and has no local change (`git status --porcelain` is empty), and
  - `gcpaths.__file__` lies inside that clone and `gcpaths.__version__` is the recorded one.
  This matters more than it looks: a project can hold two different packages with the same import name, and the
  wrong one will run without complaint. `scripts/run_all.sh` applies these guards.
- **Run the package tests once** in the environment you will use. They compare against NetworkX and brute force; if
  they fail, stop. Run them so that nothing is written into the clone or into a home directory:

  ```bash
  cd <clone>
  PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg MPLCONFIGDIR=<scratch>/mpl TMPDIR=<scratch> \
      python -m pytest -p no:cacheprovider --basetemp=<scratch>/pytest -q
  ```

  Without `PYTHONDONTWRITEBYTECODE=1` the tests leave `__pycache__` folders in the clone, and the last guard of
  `run_all.sh` then reports that a run wrote into the clone.
- Use one thread (`OMP_NUM_THREADS=1` and the like). The work is not parallel inside a run, and one thread makes the
  results bit-for-bit reproducible.
- Set `GIT_OPTIONAL_LOCKS=0` whenever you run `git status` on the clone, from the first look on: otherwise git
  refreshes the index of a repository you were told not to change.
- **Keep the environment in one file.** `templates/env.sh` sets everything above, and points the places where
  Python, matplotlib, fontconfig and LaTeX write on their own (`TMPDIR`, `MPLCONFIGDIR`, `XDG_CACHE_HOME`,
  `TEXMFVAR`, `TEXMFCACHE`) into a `.cache/` folder of the study. Copy it into the study, set its three marked
  values and source it before every command. `templates/study.sh` runs each stage with it (`bash study.sh inputs`,
  `run`, `check`, `summary`, `report`, `verify`) and stops at the first failure.

## 2. The ten commands of one run

All take `--edges <run>/edges.parquet --nodes nodes.csv --endpoints endpoints.csv --out <results>/<run>/<folder>`.

| Folder | Command | What it gives |
|---|---|---|
| `paths` | `gcpaths paths` | distance, number of optimal paths, one representative path and the share of optimal paths through every node, per window and pair |
| `paths_hop` | `gcpaths paths --length unit` | the same with every edge of length 1: the fewest steps |
| `betweenness` | `gcpaths betweenness` | share of optimal paths through every node, per window and for the run |
| `betweenness_hop` | `gcpaths betweenness --length unit` | the same in the hop graph |
| `shuffle` | `gcpaths shuffle --n-shuffles 1000 --key <run> --check-exact 10` | z and p-values per node and per pair against shuffled weights |
| `shuffle_stratified` | the same with `--stratify` | shuffled within and between the classes of `part` |
| `knockout` | `gcpaths knockout` | added length and lost pairs when a node is removed, per target group |
| `routes` | `gcpaths routes` | domain sequence of every path, domain occupancy, entry module |
| `routers` | `python router_ranking/rank_routers.py --top 20` | the residues of rank 20 or better, with names |
| `routers_hop` | the same with `--length unit` | the same in the hop graph |

Settings: the package defaults (`--tol 1e-9`, `--seed 0`, `--eps 1e-12`), 1,000 shuffles, the run name as shuffle
key, the first 10 shuffles recounted exactly, no per-pair knockout table. Write them into the plan; the manifests
record them.

`scripts/run_all.sh` runs the ten commands for one run. It skips a command whose folder already holds a
`manifest.json`, redoes one that was interrupted, and applies the guards of section 1:

```bash
GCPATHS_COMMIT=<hash> PYTHON=/path/to/python bash scripts/run_all.sh <run> <inputs dir> <results dir>
```

By default it uses the repository that holds the script as the clone; `GCPATHS_CLONE` names another one. All later
scripts expect the ten folder names of the table.

## 3. Order of work, timing, job scheduler

1. Package tests.
2. Input tables and their checks (`inputs.md`): `python scripts/check_outputs.py --inputs-only`.
3. **One run, locally, every command.** Note the time of each command and the largest memory (`study.sh run`
   writes both into the log of the run, when GNU `time` is installed). Run the output checks on it. Only then
   launch the rest; a mistake in the inputs costs one run instead of all.
4. All runs. They are independent, one core each.
5. Output checks on all runs.

For scale, on one core: 113 residues, 6 windows and 48 pairs took 30 s per run; 802 residues, 4 windows and 2,208
pairs took 5.5 minutes, nearly all of it in the two shuffle tests, with 0.3 GB of memory and 133 MB of files (the
two `shuffle_null.npz` hold most of it). Time grows with windows × shuffles × pairs.

On a cluster, follow the site's rules: no long work on a login node, and use the site's job scripts or skills if it
has them. An array job with one task per run is the natural shape (`templates/jobs/gcpaths_array.sbatch` is a SLURM
example with the site-specific lines left open); give it the measured time with a margin, and never choose a paid
queue without asking. Without a scheduler, a loop over the runs on one core each does the same. Before a job that
writes many files, check the file-count quota of the file system, not only its size.

**After an interruption** (a session that ended, a job that was killed) nothing has to be guessed:

1. Check the clone: the commit recorded in the plan, and `git status --porcelain` empty. `templates/env.sh` holds
   the commit as a fixed value for this reason.
2. Run the same stage again. A folder of a run that holds a `manifest.json` is complete and is skipped; a folder
   without one is the rest of an interrupted command and is written again.
3. Run the output checks. They compare every output file with the hash in its manifest.
4. Summary tables, report tables, figures and checks are made from the outputs and can simply be made again.

## 4. What a run leaves behind

```
<results>/<run>/
├── paths/                optimal_paths.parquet, path_fractions.parquet
├── paths_hop/            the same with the hop length
├── betweenness/          betweenness.parquet           (window −1 is the run value)
├── betweenness_hop/
├── shuffle/              shuffle_residues.parquet, shuffle_pairs.parquet, shuffle_null.npz
├── shuffle_stratified/
├── knockout/             knockout_windows.parquet, knockout_run.parquet
├── routes/               routes, route_shares, occupancy, occupancy_mean, entry, entry_mean (.parquet)
├── routers/              top_routers.csv
└── routers_hop/
```

Every folder also holds the `manifest.json` of its command. These files are the *primary outputs*: summaries are
built from them, and the final check of the report goes back to them. Keep the folder of the package outputs free of
anything else; the scripts of the skill refuse to write into it.

## 5. Checks of the outputs

The package checks itself inside every analysis. `scripts/check_outputs.py` adds, for every run of `study.json`:

```bash
python scripts/check_outputs.py                 # all runs; --runs <run> for one; --inputs-only before any run
```

- **E1 to E3, the input tables** (`inputs.md`, section 7).
- **E4, manifests.** Every folder has one, written by the expected command; the settings are the planned ones and
  the same in every run; the hashes and paths of the inputs are those of the input tables of this study; every
  output file is there with the hash of its manifest; one package version.
- **E7, internal consistency.** The same pairs have a path with both lengths; the hop distance is a whole number
  and equals the steps of the hop path; no weighted path has fewer steps; the betweenness table equals the observed
  values of both shuffle tables; the entry shares of a pair sum to 1.

It writes `checks.csv`, and `notes.csv` with what it noticed between runs, into the check folder beside the summary
folder (`results/gcpaths_check/` in the default layout; a second study file gets a check folder of its own), and
ends with status 1 if a check fails. Distances and betweenness are computed a second time, with NetworkX, by
`check_summary.py` at stage 6, and the table of pairs with and without a path comes from `reachability.py` (next
section).

## 6. Missing paths, and which runs can be analysed

`optimal_paths.parquet` marks every pair as reachable or not, with a reason: the source has no edge in this window,
the target has no edge, or the two lie in different pieces of the graph. `scripts/reachability.py` tabulates this:

```bash
python scripts/reachability.py --results <results dir> --nodes nodes.csv --endpoints endpoints.csv --out reachability.csv
```

`describe_graphs.py` has already told you at stage 3 which pairs are not connected at all (`inputs.md`, section 7);
this table confirms it from the outputs and gives the reasons. Read it before any summary:

- **A few missing pairs are normal** when the ends are chain termini and the graphs have no edge between consecutive
  residues: the last residue of a chain can lose all its contacts in a window, or sit in a two-residue piece.
  Averages are taken over the pairs that have a path. Report the count, the reasons and the residues concerned.
- **A window in which no pair has a path** makes the run value of every share undefined (the package returns NaN,
  and `summarize.py` stops). Find out why before deciding anything: count the edges that join the parts of the
  structure which every path must cross, window by window. A typical cause is a run in which the structure comes
  apart within short windows, so that the contacts between two parts dwindle and then vanish.
- **Default decision:** leave such a run out of the analysis as a whole, and with it the other runs of its
  condition if they show the same decay. Take them out of `study.json`. Keep all their files. State in the report
  which runs are not analysed and give the numbers that show why. Record the decision in the plan's revision log.
  Do not delete anything, and do not patch the graphs to make paths appear.
- If most runs are affected, the premise of the task is in question: stop and tell the user (see SKILL.md).
