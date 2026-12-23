#!/bin/bash
# The ten gcpaths commands of one run: optimal paths and betweenness with the weighted length and with the hop
# length, the shuffle test plain and stratified, knockout, domain routes, and the router ranking with both lengths.
#
#   bash run_all.sh <run> <inputs dir> <results dir>
#
#   <run>           name of the run; also the shuffle key
#   <inputs dir>    holds nodes.csv, endpoints.csv and <run>/edges.parquet
#                   (or <run>/nodes.csv and <run>/endpoints.csv, if the runs do not share their nodes)
#   <results dir>   the outputs go to <results dir>/<run>/<folder>/
#
# Environment (all optional):
#   PYTHON           the interpreter (default: python)
#   GCPATHS_CLONE    a clone of the gcpaths repository to use without installing it (default: the repository that
#                    holds this script). Its src/ is put first on PYTHONPATH and nothing is written into it.
#                    Set GCPATHS_CLONE=installed to use the installed package; router ranking then needs RANK_ROUTERS.
#   GCPATHS_COMMIT   stop unless the clone is at this commit and has no local change
#   GCPATHS_VERSION  stop unless gcpaths.__version__ is this
#   RANK_ROUTERS     path of rank_routers.py (default: <clone>/router_ranking/rank_routers.py)
#   N_SHUFFLES       shuffles per window (default 1000)        TOP   ranks kept by the router ranking (default 20)
#
# A command whose folder already holds a manifest.json is complete and is skipped, so the script can be run again
# after an interruption. A folder without a manifest is the rest of an interrupted command and is written again.
set -euo pipefail

RUN=${1:?usage: run_all.sh <run> <inputs dir> <results dir>}
IN=${2:?usage: run_all.sh <run> <inputs dir> <results dir>}
OUT=${3:?usage: run_all.sh <run> <inputs dir> <results dir>}/$RUN
PYTHON=${PYTHON:-python}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CLONE=${GCPATHS_CLONE:-$(cd "$HERE/../../../.." && pwd)}
N_SHUFFLES=${N_SHUFFLES:-1000}
TOP=${TOP:-20}

EDGES=$IN/$RUN/edges.parquet
NODES=$IN/nodes.csv;      [[ -f $IN/$RUN/nodes.csv ]] && NODES=$IN/$RUN/nodes.csv
ENDS=$IN/endpoints.csv;   [[ -f $IN/$RUN/endpoints.csv ]] && ENDS=$IN/$RUN/endpoints.csv
for f in "$EDGES" "$NODES" "$ENDS"; do
    [[ -f $f ]] || { echo "missing input $f" >&2; exit 2; }
done

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export GIT_OPTIONAL_LOCKS=0                  # git status below must not touch the index of the clone

# Guards: the code that runs is the code that was recorded.
if [[ $CLONE != installed ]]; then
    [[ -d $CLONE/src/gcpaths ]] || { echo "$CLONE is not a clone of the gcpaths repository" >&2; exit 3; }
    export PYTHONPATH=$CLONE/src${PYTHONPATH:+:$PYTHONPATH}
    RANK_ROUTERS=${RANK_ROUTERS:-$CLONE/router_ranking/rank_routers.py}
    if [[ -n ${GCPATHS_COMMIT:-} ]]; then
        [[ $(git -C "$CLONE" rev-parse HEAD) == "$GCPATHS_COMMIT" ]] || { echo "the clone is not at commit $GCPATHS_COMMIT" >&2; exit 3; }
        [[ -z $(git -C "$CLONE" status --porcelain) ]] || { echo "the clone has local changes" >&2; exit 3; }
    fi
fi
"$PYTHON" - "$CLONE" "${GCPATHS_VERSION:-}" <<'PY'
import os
import sys

import gcpaths

clone, version = sys.argv[1], sys.argv[2]
if clone != "installed":
    src = os.path.realpath(os.path.join(clone, "src")) + os.sep
    assert os.path.realpath(gcpaths.__file__).startswith(src), f"gcpaths is imported from {gcpaths.__file__}, not from {src}"
assert not version or gcpaths.__version__ == version, f"gcpaths version {gcpaths.__version__}, expected {version}"
print(f"gcpaths {gcpaths.__version__} from {gcpaths.__file__}")
PY

step() {                       # step <folder> <command ...>: one command into $OUT/<folder>, unless it is complete
    local dir=$OUT/$1
    shift
    if [[ -f $dir/manifest.json ]]; then
        echo "[$(date +%T)] skip $(basename "$dir"): complete"
        return
    fi
    local again=()
    [[ -d $dir ]] && again=(--overwrite)                         # rest of an interrupted command
    local t0=$SECONDS
    "$@" --edges "$EDGES" --nodes "$NODES" --endpoints "$ENDS" --out "$dir" ${again[@]+"${again[@]}"}
    [[ -f $dir/manifest.json ]] || { echo "$(basename "$dir"): no manifest written" >&2; exit 4; }
    echo "[$(date +%T)] done $(basename "$dir"): $((SECONDS - t0)) s"
}

echo "run $RUN on $(hostname), start $(date '+%F %T'), output $OUT"
GC=("$PYTHON" -m gcpaths)

step paths              "${GC[@]}" paths
step paths_hop          "${GC[@]}" paths --length unit
step betweenness        "${GC[@]}" betweenness
step betweenness_hop    "${GC[@]}" betweenness --length unit
step shuffle            "${GC[@]}" shuffle --n-shuffles "$N_SHUFFLES" --key "$RUN" --check-exact 10
step shuffle_stratified "${GC[@]}" shuffle --n-shuffles "$N_SHUFFLES" --key "$RUN" --check-exact 10 --stratify
step knockout           "${GC[@]}" knockout
step routes             "${GC[@]}" routes
if [[ -n ${RANK_ROUTERS:-} && -f ${RANK_ROUTERS:-} ]]; then
    # the ranking prints the residue columns of the node table that exist (it stops if one it is told to print is missing)
    NAMES=$("$PYTHON" -c 'import sys, pandas as pd; c = pd.read_csv(sys.argv[1], nrows=0).columns; print(",".join(x for x in ("segid", "resid", "resname") if x in c))' "$NODES")
    step routers        "$PYTHON" "$RANK_ROUTERS" --top "$TOP" --residue-columns "$NAMES"
    step routers_hop    "$PYTHON" "$RANK_ROUTERS" --top "$TOP" --residue-columns "$NAMES" --length unit
else
    echo "router ranking skipped: set RANK_ROUTERS to router_ranking/rank_routers.py of the repository" >&2
fi

if [[ $CLONE != installed && -d $CLONE/.git ]]; then
    [[ -z $(git -C "$CLONE" status --porcelain --ignored -- src router_ranking plotting) ]] || { echo "the run wrote into the clone" >&2; exit 5; }
fi
echo "run $RUN complete: $(find "$OUT" -type f | wc -l) files, total $SECONDS s, end $(date '+%F %T')"
