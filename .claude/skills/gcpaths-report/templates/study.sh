#!/bin/bash
# The stages of a gcpaths study, one command per stage. Copy this file and env.sh into the study folder and run it
# from there. A stage stops at its first failure: that is its gate.
#
#   bash study.sh inputs             stage 3: checks of the input tables, then the description of the graphs
#   bash study.sh run RUN [RUN ...]  stage 4: the ten commands of the runs named (one run first, then "run all")
#   bash study.sh check [RUN ...]    stage 5: checks of the outputs; pairs with and without a path (default: all runs)
#   bash study.sh summary            stage 6: summary tables and their recomputation from the edge tables
#   bash study.sh report             stages 7 and 8: tables, figures and numbers; compiles report/report.tex
#   bash study.sh verify             stage 9: check of the report, test of the check, audit; compiles again
#
# The input tables themselves are yours to make before "inputs" (make_node_tables.py, make_gc_edges.py per run, or a
# reader of your own): keep those commands in a script of the study.
#
# Settings, all optional, as environment variables:
#   CONFIG=study_b.json        another study file in the same folder (second_classes.py writes one). Its logs get the
#                              name of the file as a prefix, so they do not replace those of study.json. Its "verify"
#                              checks its own tables only; the audit of the whole report runs with study.json
#   TEXT_CHECKS=FILE           the file with the numbers of the text (default: text_checks.py beside report.tex)
#   NO_FIGURES=1               "report": tables and numbers only
#   ALLOW="4 20 1,000"         "verify": numbers of the text that are settings and not results
#   CHECKED_EXTRA="FILE ..."   "verify": result tables of the check of other study files that the same report draws on
#   VALUES_EXTRA="PATH ..."    "verify": further CSV files with values of the report, or folders of them (the numbers
#                              folder of another study file)
#   OWN_TABLES="NAME ..."      "verify": tables of your own in the numbers folder whose cells the text checks cover
#
# After an interruption run the same stage again: a run folder with a manifest.json is complete and is skipped.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
source ./env.sh
CONFIG=${CONFIG:-study.json}
eval "$("$PYTHON" - "$CONFIG" <<'PY'
import json, shlex, sys
c = json.load(open(sys.argv[1]))
r = c.get("report", {})
summary = c.get("summary", "results/gcpaths_summary")
head, _, name = summary.rpartition("/")
check = (head + "/" if head else "") + (name[:-len("_summary")] if name.endswith("_summary") else name) + "_check"
for key, value in (("INPUTS", c.get("inputs", "data/gcpaths_inputs")), ("RESULTS", c.get("results", "results/gcpaths")),
                   ("CHECK", check), ("NUMBERS", r.get("numbers", "results/report")),
                   ("TABLES", r.get("tables", "report/tables"))):
    print(f"{key}={shlex.quote(value)}")
print("RUNS=(" + " ".join(shlex.quote(x["run"]) for x in c["runs"]) + ")")
PY
)"
REPORT=$(dirname "$TABLES")                  # the folder with report.tex
TEXT=${TEXT_CHECKS:-$REPORT/text_checks.py}
TAG=""                                       # prefix of the logs of another study file
[[ $CONFIG == study.json ]] || TAG="$(basename "${CONFIG%.json}")_"
mkdir -p logs

compile() {                                  # three passes; then what must be empty before the report is finished
    [[ -f $REPORT/report.tex ]] || { echo "no $REPORT/report.tex yet: copy the skeleton (templates/report/)"; return 0; }
    (cd "$REPORT" && for pass in 1 2 3; do "$PDFLATEX" -interaction=nonstopmode -halt-on-error report.tex > /dev/null \
        || { tail -30 report.log; exit 1; }; done)
    echo "report.log: $(grep -c 'undefined\|Overfull\|Float too large' "$REPORT/report.log" || true) lines with 'undefined', 'Overfull' or 'Float too large'"
    local left
    left=$( { cat "$REPORT"/sessions/*.tex; sed -n '/\\begin{document}/,$p' "$REPORT/report.tex"; } | grep -c '\\tofill{' || true)
    echo "text: $left places left to fill (sessions, and title, date and abstract of report.tex)"
    grep -o 'Output written.*' "$REPORT/report.log" || true
}

step() {                                     # one script of the skill: the whole output to logs/, its last lines here
    local name=$1 lines=$2
    shift 2
    "$PYTHON" "$S/$name.py" --config "$CONFIG" "$@" > "logs/$TAG$name.log" 2>&1 || { tail -40 "logs/$TAG$name.log"; exit 1; }
    tail -n "$lines" "logs/$TAG$name.log"
}

case ${1:?stage: inputs | run | check | summary | report | verify} in
inputs)
    step check_outputs 1 --inputs-only
    step describe_graphs 60
    ;;
run)
    shift
    [[ ${1:-} == all ]] && set -- "${RUNS[@]}"
    [[ $# -gt 0 ]] || { echo "name the runs, or: run all"; exit 2; }
    timed=()                                 # with GNU time the log also holds the largest memory of the run
    [[ -x /usr/bin/time ]] && timed=(/usr/bin/time -v)
    for run in "$@"; do
        log="logs/${TAG}run_$run.log"        # appended to: a restart does not replace the record of the first pass
        echo "=== $(date '+%Y-%m-%d %H:%M:%S') run_all.sh $run $INPUTS $RESULTS" >> "$log"
        start=$SECONDS
        ${timed[@]+"${timed[@]}"} bash "$S/run_all.sh" "$run" "$INPUTS" "$RESULTS" >> "$log" 2>&1 || { tail -40 "$log"; exit 1; }
        memory=$(grep 'Maximum resident set size' "$log" | tail -1 | awk '{printf "%.0f MB", $NF / 1024}' || true)
        echo "$run: done in $((SECONDS - start)) s${memory:+, largest memory $memory} ($log)"
    done
    ;;
check)
    shift
    [[ $# -gt 0 ]] || set -- "${RUNS[@]}"
    step check_outputs 2 --runs "$@"
    "$PYTHON" "$S/reachability.py" --results "$RESULTS" --nodes "$INPUTS/nodes.csv" --endpoints "$INPUTS/endpoints.csv" \
        --runs "$@" --out "$CHECK/reachability.csv"
    ;;
summary)
    step summarize 2 --overwrite
    step check_summary 1
    ;;
report)
    if [[ -n ${NO_FIGURES:-} ]]; then step report 0 --no-figures; else step report 0; fi
    grep -E '^(wrote|positions:|--- .*numbers)' "logs/${TAG}report.log" || true
    compile
    ;;
verify)
    typed=()
    [[ -f $TEXT ]] && typed=(--text-checks "$TEXT")
    read -r -a allow <<< "${ALLOW:-}"
    read -r -a checked <<< "${CHECKED_EXTRA:-}"
    read -r -a values <<< "${VALUES_EXTRA:-}"
    read -r -a own <<< "${OWN_TABLES:-}"
    step check_report 1 ${typed[@]+"${typed[@]}"}
    step test_the_check 1 ${typed[@]+"${typed[@]}"} --per-table 3 ${own[@]+--own-tables "${own[@]}"}
    if [[ -n $TAG ]]; then                   # another study file: its tables are part of a report that study.json owns
        echo "the audit of the whole report runs with the first study file:"
        echo "  CHECKED_EXTRA=$NUMBERS/check_report.csv VALUES_EXTRA=$NUMBERS bash study.sh verify"
        exit 0
    fi
    extra=()
    for path in ${values[@]+"${values[@]}"}; do
        if [[ -d $path ]]; then
            for f in "$path"/*.csv; do [[ $(basename "$f") == check* ]] || extra+=("$f"); done
        else
            extra+=("$path")
        fi
    done
    "$PYTHON" "$S/audit_numbers.py" --tex "$REPORT"/report.tex "$REPORT"/sessions/*.tex --values "$NUMBERS" \
        ${extra[@]+--extra "${extra[@]}"} --allow ${allow[@]+"${allow[@]}"} \
        --checked "$NUMBERS/check_report.csv" ${checked[@]+"${checked[@]}"}
    compile                                  # after the check: the report prints the counts that the check just wrote
    ;;
*)
    echo "unknown stage $1"; exit 2
    ;;
esac
