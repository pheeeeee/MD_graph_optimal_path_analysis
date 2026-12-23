#!/bin/bash
# Self-test of the scripts of the skill: one small study from graphs to checked report tables, on the synthetic
# stiffness data of the test case full-study-stiffness-replicas. Run it after any change to a script or a template.
#
#   bash selftest.sh [WORK]      WORK: a new or empty folder for the test study (default: a new temporary folder,
#                                removed again when the test passes; KEEP=1 keeps it)
#
# Environment: PYTHON (default: python) with NumPy, SciPy, pandas, pyarrow, NetworkX and matplotlib. PDFLATEX, if
# set, also compiles the report skeleton with the tables of the test study.
# The test uses the package of this repository without installing it and writes nothing into the repository. The
# shuffle tests run with 100 shuffles to keep it short; everything else is as in a study. It ends with
# "self-test passed" and status 0, or stops at the first step that fails and shows the end of its log.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SKILL=$(cd "$HERE/.." && pwd)
CLONE=$(cd "$SKILL/../../.." && pwd)
S=$SKILL/scripts
DATA=$SKILL/evals/full-study-stiffness-replicas/files/graphs
LONG=$SKILL/evals/full-study-correlation-three-concentrations/files/graphs/edges_all_runs.parquet
[[ -d $DATA && -f $LONG ]] || { echo "the test data are missing: $SKILL/evals/"; exit 2; }
PYTHON=${PYTHON:-python}
if [[ $# -ge 1 ]]; then
    WORK=$1; temporary=""
    mkdir -p "$WORK"
    [[ -z $(ls -A "$WORK") ]] || { echo "$WORK is not empty"; exit 2; }
else
    WORK=$(mktemp -d "${TMPDIR:-/tmp}/gcpaths-selftest.XXXXXX"); temporary=1
fi
WORK=$(cd "$WORK" && pwd)
case $WORK/ in "$CLONE"/*) echo "the work folder must lie outside the repository"; exit 2;; esac
before=$(cd "$CLONE" && GIT_OPTIONAL_LOCKS=0 git status --porcelain --ignored 2>/dev/null | sort)

export PYTHONPATH=$CLONE/src PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 GIT_OPTIONAL_LOCKS=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export TMPDIR=$WORK/.cache/tmp MPLCONFIGDIR=$WORK/.cache/matplotlib XDG_CACHE_HOME=$WORK/.cache/xdg
export TEXMFVAR=$WORK/.cache/texmf-var TEXMFCACHE=$WORK/.cache/texmf-var VARTEXFONTS=$WORK/.cache/texmf-var/fonts
export GCPATHS_CLONE=$CLONE N_SHUFFLES=100
unset GCPATHS_COMMIT GCPATHS_VERSION            # a working tree under test has local changes
mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" "$WORK/logs" "$WORK/data"
cd "$WORK"
start=$SECONDS; steps=0

step() {                                        # name, then the command; the output goes to logs/<name>.log
    local name=$1; shift
    if "$@" > "logs/$name.log" 2>&1; then
        steps=$((steps + 1)); printf '  ok    %s\n' "$name"
    else
        printf '  FAILED %s\n' "$name"; tail -25 "logs/$name.log"; echo "work folder kept: $WORK"; exit 1
    fi
}
fails() {                                       # a command that has to end with an error
    ! "$@"
}

echo "self-test of the gcpaths-report scripts in $WORK"
# ------------------------------------------------------------------ the study: residue table, labels, study file
"$PYTHON" - "$DATA" <<'PY'
import json, shutil, sys
import pandas as pd
data = sys.argv[1]
r = pd.read_csv(f"{data}/residues.csv", dtype=str)
r["unit"] = r.chain.map({"L": "LR", "R": "LR", "A": "AB", "B": "AB", "S": "STUV", "T": "STUV", "U": "STUV", "V": "STUV"})
r.to_csv("data/residues.csv", index=False)
r[["node"]].assign(**{"class": r.unit}).to_csv("data/residue_labels.csv", index=False)
for name in ("windows.csv", "positions.csv"):
    shutil.copyfile(f"{data}/{name}", f"data/{name}")
runs = [("apo_r1", "apo"), ("apo_r2", "apo"), ("apo_r3", "apo"), ("ligand_r1", "ligand"), ("ligand_r2", "ligand")]
json.dump({"runs": [{"run": r, "condition": c} for r, c in runs], "reference_condition": "apo",
           "length": {"column": "edge_length", "unit": "Å²", "kbt": 414.1947, "stiffness_unit": "pN/nm"},
           "labels": "data/residue_labels.csv", "class_order": ["LR", "AB", "STUV"], "windows": "data/windows.csv",
           "report": {"positions": "data/positions.csv"}}, open("study.json", "w"), indent=1, ensure_ascii=False)
PY
RUNS=(apo_r1 apo_r2 apo_r3 ligand_r1 ligand_r2)
IN=data/gcpaths_inputs

# ------------------------------------------------------------------ stage 3: input tables and what the graphs show
step make_node_tables "$PYTHON" "$S/make_node_tables.py" --residues data/residues.csv --sources "A:1-3,B:1-3" \
    --targets "S:7-8,T:7-8,U:7-8,V:7-8" --target-region "S,T,U,V" --part unit --out $IN --manifest $IN/manifest.json
step make_node_tables_refuses_to_overwrite fails "$PYTHON" "$S/make_node_tables.py" --residues data/residues.csv \
    --sources "A:1-3" --targets "S:7-8" --out $IN
for run in "${RUNS[@]}"; do
    step "make_gc_edges_$run" "$PYTHON" "$S/make_gc_edges.py" --edges "$DATA/$run/edges.csv" --kind stiffness \
        --column k_pN_nm --temperature 300 --out $IN/$run/edges.parquet --manifest $IN/manifest.json
done
step make_gc_edges_verify "$PYTHON" "$S/make_gc_edges.py" --edges "$DATA/apo_r1/edges.csv" --kind stiffness \
    --column k_pN_nm --temperature 300 --out $IN/apo_r1/edges.parquet --verify
step make_gc_edges_verify_finds_another_run fails "$PYTHON" "$S/make_gc_edges.py" --edges "$DATA/apo_r1/edges.csv" \
    --kind stiffness --column k_pN_nm --temperature 300 --out $IN/ligand_r1/edges.parquet --verify
step make_gc_edges_one_run_of_a_table_of_all "$PYTHON" "$S/make_gc_edges.py" --edges "$LONG" --run-column simulation \
    --run c2_b --window-column frame_block --i-column res_a --j-column res_b --kind correlation --column gcorr \
    --renumber-windows --out extra/c2_b.parquet
step check_inputs "$PYTHON" "$S/check_outputs.py" --inputs-only
step describe_graphs "$PYTHON" "$S/describe_graphs.py"
step describe_graphs_notes "$PYTHON" - <<'PY'
import pandas as pd
kinds = set(pd.read_csv("results/gcpaths_check/graph_notes.csv").kind)
want = {"same weights", "same contacts", "repeated length", "windows", "contacts"}
assert want <= kinds, f"notes missing: {sorted(want - kinds)}"
assert "classes" not in kinds, "part = unit is the grouping that separates the weights: no note on the classes expected"
c = pd.read_csv("results/gcpaths_check/graph_contacts.csv")
assert len(c) == 7 and set(c.direction) == {"shorter"}, c
PY

# ------------------------------------------------------------------ stages 4 to 6: runs, output checks, summary
for run in "${RUNS[@]}"; do
    step "run_all_$run" bash "$S/run_all.sh" "$run" $IN results/gcpaths
done
step run_all_skips_what_is_complete bash "$S/run_all.sh" apo_r1 $IN results/gcpaths
step check_outputs "$PYTHON" "$S/check_outputs.py"
step reachability "$PYTHON" "$S/reachability.py" --results results/gcpaths --nodes $IN/nodes.csv \
    --endpoints $IN/endpoints.csv --runs "${RUNS[@]}" --out results/gcpaths_check/reachability.csv
step summarize "$PYTHON" "$S/summarize.py"
step check_summary "$PYTHON" "$S/check_summary.py"

# ------------------------------------------------------------------ stages 7 to 9: report tables, figures, checks
step report "$PYTHON" "$S/report.py"
step figures_are_there "$PYTHON" - <<'PY'
from pathlib import Path
want = ["paths_routers", "paths_maps", "contacts_scatter", "app_paths_runs", "app_routers_runs"]
missing = [f for f in want if not Path(f"report/figures/{f}.pdf").is_file()]
assert not missing, f"figures missing: {missing}"
PY
cp "$HERE/known_answers.py" report/text_checks.py
step check_report_with_known_answers "$PYTHON" "$S/check_report.py"
step test_the_check "$PYTHON" "$S/test_the_check.py"
sed 's/"6.326"/"6.336"/' "$HERE/known_answers.py" > wrong_answers.py
step check_report_catches_a_wrong_number fails "$PYTHON" "$S/check_report.py" --numbers results/report \
    --text-checks wrong_answers.py
step check_report_again "$PYTHON" "$S/check_report.py"
printf '%s\n' 'The median path has $d = 6.326$ without the ligand and 4.496 with it; 54.9\,\% of the paths pass.' > text.tex
step audit_numbers "$PYTHON" "$S/audit_numbers.py" --tex text.tex --values results/report \
    --checked results/report/check_report.csv
printf '%s\n' 'The median path has $d = 987.654$ without the ligand.' > wrong.tex      # a number that no file holds
step audit_numbers_finds_a_number_that_no_file_holds fails "$PYTHON" "$S/audit_numbers.py" --tex wrong.tex \
    --values results/report
step second_classes "$PYTHON" "$S/second_classes.py" --part chain
step second_classes_files "$PYTHON" - <<'PY'
import json
import pandas as pd
a, b = (pd.read_csv(f"data/{d}/nodes.csv", dtype=str, keep_default_na=False) for d in ("gcpaths_inputs", "gcpaths_inputs_b"))
assert a.drop(columns="part").equals(b.drop(columns="part")) and b.part.nunique() == 8 and a.part.nunique() == 3
c = json.load(open("study_b.json"))
assert c["inputs"].endswith("_b") and c["summary"].endswith("_b_summary") and c["report"]["tables"].endswith("_b")
PY

# ------------------------------------------------------------------ the templates
step study_sh_syntax bash -n "$SKILL/templates/study.sh"
step env_sh_syntax bash -n "$SKILL/templates/env.sh"
step study_json_template "$PYTHON" -c "import json, sys; json.load(open(sys.argv[1]))" "$SKILL/templates/study.json"
if [[ -n ${PDFLATEX:-} ]]; then
    cp "$SKILL/templates/report/report.tex" report/ && cp -r "$SKILL/templates/report/sessions" report/
    compile() { (cd report && for pass in 1 2 3; do "$PDFLATEX" -interaction=nonstopmode -halt-on-error report.tex; done \
                 && ! grep -q 'undefined\|Overfull\|Float too large' report.log); }
    step skeleton_compiles_for_a_stiffness compile
    sed -i.bak 's/^\\stiffnesstrue/\\stiffnessfalse/' report/report.tex
    step skeleton_compiles_for_a_correlation compile
else
    echo "  skipped: the report skeleton is not compiled (set PDFLATEX to compile it)"
fi

after=$(cd "$CLONE" && GIT_OPTIONAL_LOCKS=0 git status --porcelain --ignored 2>/dev/null | sort)
[[ $before == "$after" ]] || { echo "  FAILED the test changed files of the repository:"; diff <(echo "$before") <(echo "$after") || true; exit 1; }
echo "self-test passed: $steps steps in $((SECONDS - start)) s"
if [[ -n $temporary && -z ${KEEP:-} ]]; then rm -rf "${WORK:?}"; else echo "work folder: $WORK"; fi
