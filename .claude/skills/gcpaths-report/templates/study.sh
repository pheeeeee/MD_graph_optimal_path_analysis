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
# reader of your own): keep those commands in a script of the study. Another study file in the same folder:
#   CONFIG=study_b.json TEXT_CHECKS=report/text_checks_b.py bash study.sh ...
# Numbers of the text that are settings and not results (the audit of "verify"):  ALLOW="4 20 1,000" bash study.sh verify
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
mkdir -p logs

compile() {                                  # three passes; then what must be empty before the report is finished
    [[ -f $REPORT/report.tex ]] || { echo "no $REPORT/report.tex yet: copy the skeleton (templates/report/)"; return 0; }
    (cd "$REPORT" && for pass in 1 2 3; do "$PDFLATEX" -interaction=nonstopmode -halt-on-error report.tex > /dev/null \
        || { tail -30 report.log; exit 1; }; done)
    echo "report.log: $(grep -c 'undefined\|Overfull' "$REPORT/report.log" || true) lines with 'undefined' or 'Overfull'"
    echo "sessions: $(cat "$REPORT"/sessions/*.tex | grep -c '\\tofill{' || true) places left to fill"
    grep -o 'Output written.*' "$REPORT/report.log" || true
}

step() {                                     # one script of the skill: the whole output to logs/, its last lines here
    local name=$1 lines=$2
    shift 2
    "$PYTHON" "$S/$name.py" --config "$CONFIG" "$@" > "logs/$name.log" 2>&1 || { tail -40 "logs/$name.log"; exit 1; }
    tail -n "$lines" "logs/$name.log"
}

case ${1:?stage: inputs | run | check | summary | report | verify} in
inputs)
    step check_outputs 1 --inputs-only
    step describe_graphs 40
    ;;
run)
    shift
    [[ ${1:-} == all ]] && set -- "${RUNS[@]}"
    [[ $# -gt 0 ]] || { echo "name the runs, or: run all"; exit 2; }
    for run in "$@"; do
        start=$SECONDS
        bash "$S/run_all.sh" "$run" "$INPUTS" "$RESULTS" > "logs/run_$run.log" 2>&1 || { tail -40 "logs/run_$run.log"; exit 1; }
        echo "$run: done in $((SECONDS - start)) s (logs/run_$run.log)"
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
    step report 0
    grep -E '^(wrote|positions:|--- .*numbers)' logs/report.log || true
    compile
    ;;
verify)
    typed=()
    [[ -f $TEXT ]] && typed=(--text-checks "$TEXT")
    step check_report 1 ${typed[@]+"${typed[@]}"}
    step test_the_check 1 ${typed[@]+"${typed[@]}"} --per-table 3
    read -r -a allow <<< "${ALLOW:-}"
    "$PYTHON" "$S/audit_numbers.py" --tex "$REPORT"/report.tex "$REPORT"/sessions/*.tex --values "$NUMBERS" \
        --allow ${allow[@]+"${allow[@]}"} --checked "$NUMBERS/check_report.csv"
    compile                                  # after the check: the report prints the counts that the check just wrote
    ;;
*)
    echo "unknown stage $1"; exit 2
    ;;
esac
