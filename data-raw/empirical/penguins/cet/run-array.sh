#!/bin/bash
# Penguin CET pipeline: production chains as a Slurm array on Hamilton.
#
#   sbatch -J evotempo-penguin-cet --array=1-16 run-array.sh
#
# Task t runs cell (t - 1) %% 4 + 1 (cells (0,0), (0,1), (1,0), (1,1)),
# replicate (t - 1) %/% 4 + 1.  Each task runs run-chain.R, which writes a
# checkpoint after every segment and stops cleanly after CET_HOURS (default
# 70); resubmitting the same array continues every unfinished chain from its
# checkpoint (finished chains exit at once).  Settings pass through the
# environment (see run-chain.R), e.g.
#   sbatch -J evotempo-penguin-cet --array=1-16 \
#     --export=ALL,CET_NITER=200000,CET_THIN=100 run-array.sh
# Ladder rungs and power-posterior chains: set CET_CELL (a label such as
# b0.5g1) and/or CET_POWER, and use --array=1-<reps>.
# Log: $W/out/run-<cell>[_mkv<variant>][_t<power>]-<rep>.txt, appended to.
#SBATCH -p shared
#SBATCH -c 1
#SBATCH --mem=3G
#SBATCH --time=3-00:00:00
#SBATCH -o /nobackup/pjjg18/evotempo-penguin-cet/logs/%x-%A_%a.out
set +e; set +o pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
module purge; module load r/4.5.1 gcc/14.2
W=${W:-/nobackup/pjjg18/evotempo-penguin-cet}
SRC=${SRC:-$W/src}
LIB=${LIB:-$W/lib-$(cat $W/out/build-sha.txt)}
export R_LIBS=$LIB:/nobackup/pjjg18/evotempo-dev/lib
export CET_OUT=${CET_OUT:-$W/runs}
cd $SRC
t=$SLURM_ARRAY_TASK_ID
if [ -n "$CET_CELL" ]; then
  cell=$CET_CELL; rep=$t
else
  cell=$(( (t - 1) % 4 + 1 )); rep=$(( (t - 1) / 4 + 1 ))
fi
# One log per chain (#77, PR43d-11): the Mkv variant and the power are in its
# name, as in the chain label, so that the chains of a cell and replicate do
# not append to one file.  The production chains (default variant, power 1)
# keep run-<cell>-<rep>.txt, which a resubmitted array goes on appending to.
tag=""
if [ -n "$CET_MKV" ] && [ "$CET_MKV" != pattern ]; then tag=_mkv$CET_MKV; fi
if [ -n "$CET_POWER" ] && [ "$CET_POWER" != 1 ]; then tag=${tag}_t$CET_POWER; fi
log=$W/out/run-$cell$tag-$rep.txt
Rscript data-raw/empirical/penguins/cet/run-chain.R $cell $rep >> $log 2>&1
echo "$(date) exit $?" >> $log
