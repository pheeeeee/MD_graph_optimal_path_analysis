#!/bin/bash
#SBATCH --job-name=gcpaths
#SBATCH --account=<ACCOUNT>
#SBATCH -N 1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH -q <QOS>
#SBATCH --array=0-<NUMBER OF RUNS MINUS 1>
#SBATCH -D <STUDY DIRECTORY>
#SBATCH -o logs/gcpaths_%A_%a.out
#SBATCH -e logs/gcpaths_%A_%a.err

# The ten gcpaths commands of every run as a SLURM array: task t = run t of the list below (scripts/run_all.sh of
# the skill). Use it only when the runs are too long to do in a loop: with a few hundred residues a run takes less
# than a minute.
#
#   cd <STUDY DIRECTORY> && mkdir -p logs && sbatch jobs/gcpaths_array.sbatch
#   sbatch --array=5 jobs/gcpaths_array.sbatch       # redo single tasks
#
# Before submitting: fill in the account, the QOS and the study directory with the values of your site (never a paid
# queue without asking), the runs, and the time and memory measured on one run made locally. A command whose folder
# holds a manifest.json is complete and is skipped, so a task can be submitted again.

set -euo pipefail
RUNS=(<RUN 1> <RUN 2> <RUN 3>)
SKILL=<CLONE OF THE GCPATHS REPOSITORY>/.claude/skills/gcpaths-report
export PYTHON=<PYTHON INTERPRETER>
export GCPATHS_COMMIT=<COMMIT OF THE CLONE>

RUN=${RUNS[$SLURM_ARRAY_TASK_ID]:?no run for array task $SLURM_ARRAY_TASK_ID}
echo "host $(hostname), job ${SLURM_JOB_ID} (array ${SLURM_ARRAY_JOB_ID}[${SLURM_ARRAY_TASK_ID}]), run ${RUN}, start $(date)"
bash "$SKILL/scripts/run_all.sh" "$RUN" data/gcpaths_inputs results/gcpaths
echo "end $(date)"
