#!/bin/bash
#SBATCH -J bp5fd_conv_p3
#SBATCH -o bp5fd_conv_p3_%j.out
#SBATCH -e bp5fd_conv_p3_%j.err
#SBATCH -p gg
#SBATCH -N 12
#SBATCH -n 1728
#SBATCH -t 36:00:00
#SBATCH -A EAR24034
# BP5-FD convergence study, run conv_p3_1000m: p = 3 on the 1000 m mesh to
# 310 yr (past event 2), config/fd_cycle/bp5_fd_conv_p3_1000m_event2.toml
# (Chunhui Zhao, 2026-11-29: "what's the plan to improve the match").
# Event 2: 291.81 yr at p = 2 / 1000 m, 300.00 yr at p = 4 / 2500 m;
# BICyclE 297.13, SBEM 297.31 yr.  This run separates order from mesh.
# vista_fd_p2_1800yr_scec.sbatch with these changes: the p = 3 deck and
# prefix; 12 nodes (1728 ranks) instead of 4; the run folder
# $SCRATCH/scec_bp5/fd_conv_p3_1000m_<job id> and the new H-matrix file
# $SCRATCH/scec_bp5/bp5_fd_p3_1000m_h1e-10.bin; no SCEC export at the end
# (a test run, not an upload).  36 h job limit (Vista's Dec 1 07:00-22:00 CT
# maintenance blocks any 48 h job submitted after Nov 29 13:00 CT), 35 h
# driver wall limit per link, restart in place:
#   first link (no argument):  a fresh run in $SCRATCH/scec_bp5/fd_conv_p3_1000m_<job id>
#   later link ($1 = that folder): --restart from its last checkpoint
# Size, estimated from the p = 2 run (not measured): fault DOFs per face
# 10 against 6 and volume DOFs per tet 20 against 10, so about 1.7x the
# fault unknowns and 2x the volume unknowns.  p = 2 used 110-120 GiB per
# node on 4 nodes with a 38 GiB H-matrix; at about 2.2x the memory, 12
# nodes give about 85-95 GiB per node, below Vista's 118.8 GiB commit limit.
# The H-matrix (eps 1e-10, estimated 90-110 GiB) is built and written by
# the first link.  The time step shrinks with the order (cfl x C(3) h /
# (p^2 c_p)); the first link's log gives the real step size and rate.
# Binaries: vista_build.sbatch at this code (git diff <built> HEAD may touch
# only config/fd_cycle and jobs/fd_cycle).
# Cost: 12 nodes x <= 36 h on gg = <= 144 SU per link (EAR24034).
# Submit only on Chunhui Zhao's typed go for this job.
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NVPL_BLAS_NUM_THREADS=1 NVPL_LAPACK_NUM_THREADS=1
export HDF5_USE_FILE_LOCKING=FALSE
MODULES="gcc/13.2.0 openmpi/5.0.11 nvpl/26.9 cmake/3.31.5"
RUN=${1:-}
DECK=config/fd_cycle/bp5_fd_conv_p3_1000m_event2.toml
PREFIX=conv_p3_1000m
WALL=${FDC_WALL_S:-126000}                                # 35 h
HCACHE=$SCRATCH/scec_bp5/bp5_fd_p3_1000m_h1e-10.bin
ROOT=$(cd "$SLURM_SUBMIT_DIR/../../../.." && pwd)          # repository root
cd "$ROOT" || exit 2

# ---- GitHub-first guard (CLAUDE.md), and the binaries match this code ----
# No fetch: the compute nodes may have no internet (vista_build.sbatch).
[ -z "$(git status --porcelain --untracked-files=no)" ] \
   || { echo "ERROR: uncommitted changes in $ROOT"; git status --short; exit 2; }
[ -n "$(git branch -r --contains HEAD)" ] \
   || { echo "ERROR: HEAD $(git rev-parse --short HEAD) is not on GitHub"; exit 2; }
HEAD=$(git rev-parse HEAD)
BUILT=$(cat miniapps/seas/BUILD_COMMIT_VISTA 2>/dev/null)
git cat-file -e "$BUILT^{commit}" 2>/dev/null \
   || { echo "ERROR: binaries built at '$BUILT', not a commit here; run vista_build.sbatch"; exit 2; }
CODE=$(git diff --name-only "$BUILT" HEAD | grep -v -E '^miniapps/seas/(config|jobs)/fd_cycle/')
[ -z "$CODE" ] || { echo "ERROR: code changed since the build at $BUILT:"; echo "$CODE"; exit 2; }
echo "commit $HEAD, binaries built at $BUILT"

# ---- this link: fresh, or a restart in place ----
RESTART=()
if [ -z "$RUN" ]; then
   OUT=$SCRATCH/scec_bp5/fd_conv_p3_1000m_$SLURM_JOB_ID
   [ ! -e "$OUT" ] || { echo "ERROR: $OUT exists"; exit 2; }
   mkdir -p "$OUT" || exit 2
   echo "first link: a fresh run in $OUT"
else
   OUT=$RUN
   [ ! -e "$OUT/DONE" ] || { echo "chain finished: $OUT reached tfinal; nothing to do"; exit 0; }
   [ -f "$OUT/${PREFIX}_checkpoint_r0.txt" ] \
      || { echo "ERROR: no checkpoint $OUT/${PREFIX}_checkpoint_r0.txt"; exit 2; }
   NCK=$(ls "$OUT/${PREFIX}"_checkpoint_r*.txt | wc -l)
   [ "$NCK" = "$SLURM_NTASKS" ] \
      || { echo "ERROR: $NCK rank checkpoints in $OUT for $SLURM_NTASKS ranks"; exit 2; }
   STEPS=$(grep -m1 -h '^step ' "$OUT/${PREFIX}"_checkpoint_r*.txt | sort -u)
   [ "$(echo "$STEPS" | wc -l)" = 1 ] \
      || { echo "ERROR: the rank checkpoints in $OUT disagree:"; echo "$STEPS"; exit 2; }
   echo "continuing $OUT from its checkpoint at QD $STEPS"
   RESTART=(--restart "$OUT/$PREFIX")
fi
mkdir -p "$(dirname "$HCACHE")" || exit 2
[ -f "$HCACHE" ] && echo "H-matrix: reading $HCACHE ($(stat -c %s "$HCACHE") B)" \
   || echo "H-matrix: $HCACHE not found; this run builds and writes it"

module purge
for m in $MODULES; do module load $m || exit 2; done
cd miniapps/seas
echo "host $(hostname)  nodes $SLURM_JOB_NODELIST  ranks $SLURM_NTASKS  output $OUT  wall limit $WALL s"
LOG=$OUT/run_$SLURM_JOB_ID.log
srun --overlap -N "$SLURM_NNODES" -n "$SLURM_NNODES" --ntasks-per-node=1 \
   "$ROOT/miniapps/seas/jobs/fd_cycle/vista_memlog.sh" 60 > "$OUT/memlog_$SLURM_JOB_ID.txt" 2>&1 &
MEMLOG=$!
trap 'kill $MEMLOG 2>/dev/null' EXIT
s=$(date +%s)
ibrun ./seas_fd_cycle_driver \
   --deck "$DECK" --output-dir "$OUT" "${RESTART[@]}" --qd-green-hcache "$HCACHE" \
   --wall-limit "$WALL" --log-every 1000 > "$LOG" 2>&1
rc=$?
echo "seas_fd_cycle_driver exit $rc after $(( $(date +%s) - s )) s"
grep -E "restarted from|QD stages|Green|LTS:|benchmark output|snapshots:|wall limit .* reached" "$LOG"
grep -A12 "dynamic phase [0-9]* summary" "$LOG"
grep -E "QD -> dynamic at|back to QD at|STOP|\[QD-GREEN\]" "$LOG"
for f in switch catalog events; do echo "--- ${PREFIX}_$f.txt"; cat "$OUT/${PREFIX}_$f.txt"; done
grep -A10 "=== fd_cycle summary" "$LOG"
ls -la "$OUT"/*.vtkhdf 2>/dev/null
# The outcome from the log as well as the exit code, which comes through
# ibrun and mpirun: a wall-limit stop is exit 8 whatever code arrives, and
# exit 0 counts as the end only when the driver's summary says "status:
# done", which it prints when the QD run reaches t_final (this job passes
# no --max-steps).  The summary's final time has 3 digits only, so it is
# shown, not compared with t_final (1094928 reached t_final and failed
# that comparison: exit 9, no DONE, no SCEC files).
if [ $rc -ne 8 ] && grep -q "s reached at step .*checkpoint written, stopping" "$LOG"; then
   echo "the log shows the wall-limit stop (exit code $rc): treated as exit 8"; rc=8
fi
if [ $rc -eq 0 ]; then
   grep -E "^  (t_final|final time|status): " "$LOG"
   grep -q "^  status: done$" "$LOG" \
      || { echo "ERROR: exit 0 but the summary does not say 'status: done'"; rc=9; }
fi
if [ $rc -eq 0 ]; then
   touch "$OUT/DONE"; echo "reached tfinal: the run is finished (no SCEC export: a test run)"
elif [ $rc -eq 8 ]; then
   echo "stopped at the wall limit; the next link continues from its checkpoint"
   rc=0
else
   echo "ERROR: driver exit $rc; the chain stops here"
fi
exit $rc
