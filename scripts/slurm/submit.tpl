#!/bin/bash
# SLURM job array of a hyperGalton2D sweep, written by scripts/launch.py from this template.
# The double-underscore placeholders are filled by launch.py from the [slurm] table of the sweep file;
# edit the #SBATCH lines freely (account, QOS, constraints, mail) as the cluster needs.
#
#SBATCH --job-name=__JOB_NAME__
#SBATCH --partition=__PARTITION__
#SBATCH --output=__LOG_DIR__/%A_%a.out
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=__MEM_PER_CPU__
#SBATCH --time=__TIME__
#SBATCH --array=__ARRAY__

echo "SLURM_JOBID: " $SLURM_JOBID
echo "SLURM_ARRAY_TASK_ID: " $SLURM_ARRAY_TASK_ID
echo "SLURM_ARRAY_JOB_ID: " $SLURM_ARRAY_JOB_ID
echo "host: " $(hostname)

# Runs __RUNS_PER_TASK__ consecutive lines of the task list (one run directory each).
__RUN_TASK__ __TASKS__ $SLURM_ARRAY_TASK_ID __RUNS_PER_TASK__ __BINARY__
