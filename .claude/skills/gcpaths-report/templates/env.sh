# Environment of a study. Copy this file into the study folder, set the five marked values, and source it from
# the study folder before any command:   source ./env.sh
#
# With it, nothing is written outside the study folder: caches, temporary files and generated fonts go to .cache/,
# and nothing is written into the clone of the package.

export PYTHON=python                                  # SET: the interpreter (NumPy, SciPy, pandas, pyarrow, NetworkX, matplotlib)
export GCPATHS_CLONE=/path/to/clone                   # SET: the clone of the gcpaths repository (not changed by any command)
export PDFLATEX=pdflatex                              # SET: the pdflatex to compile the report with

export STUDY=$PWD
export S=$GCPATHS_CLONE/.claude/skills/gcpaths-report/scripts        # the scripts of the skill; they are not edited
export GIT_OPTIONAL_LOCKS=0                           # git status must not refresh the index of the clone
export GCPATHS_COMMIT=SET_THE_COMMIT                  # SET: the commit of the clone that the plan records, read once when
#   the study starts (GIT_OPTIONAL_LOCKS=0 git -C "$GCPATHS_CLONE" rev-parse HEAD). run_all.sh stops when the clone
#   is at another commit or has a local change. Do not read it from the clone here: the guard would compare the
#   clone with itself, and a clone that moved between two sessions would go unnoticed.
export GCPATHS_VERSION=SET_THE_VERSION                # SET: gcpaths.__version__ at that commit, for example 0.1.0
export PYTHONPATH=$GCPATHS_CLONE/src
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1   # one thread: same bits every run
export MPLBACKEND=Agg

export TMPDIR=$STUDY/.cache/tmp
export MPLCONFIGDIR=$STUDY/.cache/matplotlib
export XDG_CACHE_HOME=$STUDY/.cache/xdg XDG_CONFIG_HOME=$STUDY/.cache/xdg-config          # fontconfig and the like
export TEXMFVAR=$STUDY/.cache/texmf-var TEXMFCACHE=$STUDY/.cache/texmf-var                # LaTeX: caches, generated fonts
export VARTEXFONTS=$STUDY/.cache/texmf-var/fonts
mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" "$XDG_CONFIG_HOME" "$TEXMFVAR"
