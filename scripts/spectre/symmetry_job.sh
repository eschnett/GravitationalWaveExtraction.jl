#!/bin/bash
#SBATCH --partition=amddebugq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --exclusive
#SBATCH --cpus-per-task=64
#SBATCH --time=0:30:00
#SBATCH --job-name=spectre-cce
#SBATCH --output=/mnt/beegfs/eschnetter/claude/treewaveextract-spectre/spectre-cce-%j.out
# SpECTRE's CCE on the Teukolsky wave's worldtubes that GravitationalWaveExtraction wrote, at
# R = 50 and 100, one after the other on one core: the job as it ran on Symmetry
# (Perimeter Institute) on 2026-12-30, job 659767. A single small stand-alone test.
#
# `base` holds DATA/ (the two TeukolskyCceRXXXX.h5), spectre/ (this directory's
# run_spectre_cce.sh and YAML files), SimWatch's writers/simwatch.sh, and this file.
# Submit from there:  jobid=$(sbatch --parsable job.sh)
#                     simwatch_queued "$PWD/spectre-cce-$jobid" "SpECTRE CCE" "$jobid"
set -uo pipefail
base=/mnt/beegfs/eschnetter/claude/treewaveextract-spectre
. "$base/simwatch.sh"
rundir="$base/spectre-cce-$SLURM_JOB_ID"
mkdir -p "$rundir"
trap 'simwatch_terminated "$rundir"; exit 143' TERM
simwatch_mark "$rundir" running "SpECTRE CCE on the Teukolsky worldtubes, on $(hostname)"
echo "start $(date) on $(hostname)"; lscpu | grep "Model name"
SPECTRE=/home/eschnetter/claude/spectre-cce/v2026.11.17/CceExecutables \
DATA="$base/DATA" INPUTS="$base/spectre" bash "$base/spectre/run_spectre_cce.sh"
rc=$?
echo "end $(date), exit code $rc"
if [ $rc -eq 0 ]; then
    simwatch_mark "$rundir" finished "both radii done"
else
    simwatch_mark "$rundir" failed "exit code $rc on $(hostname)"
fi
exit $rc
