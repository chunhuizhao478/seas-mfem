#!/bin/bash
#SBATCH -J bp5_okada_static
#SBATCH -o bp5_okada_static_%j.out
#SBATCH -e bp5_okada_static_%j.err
#SBATCH -p gg
#SBATCH -N 4
#SBATCH -n 576
#SBATCH -t 02:00:00
#SBATCH -A EAR24034
# The static Okada check of the BP5 dip stress near the free surface
# (plan rev 2, /mnt/project-files/scec-database/bp5-dip-okada/
# bp5-dip-okada-plan-rev2.pdf; Chunhui Zhao, 2026-11-30: "approve the
# Okada plan"): tests/cycle/test_bp5_okada_static.cpp, built by this job at
# this commit, then three runs with the decks' MUMPS solver:
#   R2a  bp5_qd_p4_2500m_1800yr.toml at p = 3
#   R2b  bp5_qd_p4_2500m_1800yr.toml at p = 4 (the production p4 set-up)
#   R3   bp5_qd_p2_1800yr.toml at p = 2 (1000 m, the production p2 set-up)
# Each run: two static solves (the deck's operator, and the same with
# Okada's displacement on the Dirichlet faces), the station interpolation
# at 669 points, Okada's sums split over the ranks; writes
# $OUT/<run>_points.csv and its log.  No driver, deck or production file is
# touched; the build adds only this test's object and binary.
# Clone: $WORK/seas-mfem-scec-benchmarks (no running or queued job uses
# it; the bp5qd clone runs 1178510, 1179792 and holds 1179717).
# Size and time, from the QD logs on 4 gg nodes, 576 ranks: MUMPS analysis
# + factorisation 30.3 s (p4 2500 m, 1176246) and 20.3 s (p2 1000 m,
# 1162850); FD p3 1000 m 159 s (1179792).  This test factorises one
# operator at a time (P, then K) and builds no H-matrix, so it needs less
# memory than those runs (166-205 GiB per node with the H-matrix).  Parts:
# MFEM build (unmeasured on Vista; about 15 min at 64 jobs is a guess), test
# build, then per run 2 factorisations and solves (<= 6 min at p3 2500 m
# by the 159 s above) and Okada's sums (669 points over 576 ranks, about
# 1 s per point per rank in the cloud).  Sum < 45 min; limit 2 h.
# Cost: 4 nodes x <= 2 h on gg = <= 8 SU (EAR24034).
# Submit only on Chunhui Zhao's typed go for this job.
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NVPL_BLAS_NUM_THREADS=1 NVPL_LAPACK_NUM_THREADS=1
export HDF5_USE_FILE_LOCKING=FALSE
MODULES="gcc/13.2.0 openmpi/5.0.11 nvpl/26.9 cmake/3.31.5"
ROOT=$(cd "$SLURM_SUBMIT_DIR/../../../.." && pwd)          # repository root
cd "$ROOT" || exit 2

# ---- GitHub-first guard (CLAUDE.md) ----
# No fetch: the compute nodes may have no internet (vista_build.sbatch).
[ -z "$(git status --porcelain --untracked-files=no)" ] \
   || { echo "ERROR: uncommitted changes in $ROOT"; git status --short; exit 2; }
[ -n "$(git branch -r --contains HEAD)" ] \
   || { echo "ERROR: HEAD $(git rev-parse --short HEAD) is not on GitHub"; exit 2; }
echo "commit $(git rev-parse HEAD)"

OUT=$SCRATCH/scec_bp5/okada_static_$SLURM_JOB_ID
[ ! -e "$OUT" ] || { echo "ERROR: $OUT exists"; exit 2; }
mkdir -p "$OUT" || exit 2

module purge
for m in $MODULES; do module load $m || exit 2; done

# ---- MFEM with MUMPS, then the test, built at this commit ----
# This clone (seas-mfem-scec-benchmarks, idle) has no PETSc/MUMPS build of
# its own; the only one is the bp5qd clone's (built by vista_build.sbatch
# for that clone).  It is linked here as this clone's deps folder, read
# only, and MFEM is configured against it by build_vista.sh's mfem stage
# (which appends to this clone's deps/build_provenance.txt, nothing else
# outside this checkout).  OKADA_PETSC overrides the source of the link.
DEPS_ROOT=$ROOT-deps
PETSC_PREFIX=$DEPS_ROOT/petsc-3.24.6
OKADA_PETSC=${OKADA_PETSC:-$(dirname "$ROOT")/seas-mfem-scec-benchmarks-bp5qd-deps/petsc-3.24.6}
if [ ! -e "$PETSC_PREFIX" ]; then
   [ -f "$OKADA_PETSC/lib/petsc/conf/petscvariables" ] \
      || { echo "ERROR: no PETSc build at $OKADA_PETSC"; exit 2; }
   mkdir -p "$DEPS_ROOT" && ln -s "$OKADA_PETSC" "$PETSC_PREFIX" || exit 2
   echo "linked $PETSC_PREFIX -> $OKADA_PETSC"
fi
grep -q "^#define PETSC_HAVE_MUMPS 1" "$PETSC_PREFIX/include/petscconf.h" \
   || { echo "ERROR: $PETSC_PREFIX has no MUMPS"; exit 2; }
s=$(date +%s)
JOBS=64 STAGE=mfem DEPS_ROOT="$DEPS_ROOT" bash "$ROOT/miniapps/seas/jobs/fd_cycle/build_vista.sh" \
   > "$OUT/build_mfem.log" 2>&1 \
   || { echo "ERROR: MFEM build failed"; tail -40 "$OUT/build_mfem.log"; exit 2; }
grep -E '^MFEM_USE_(MPI|PETSC|MUMPS) ' "$ROOT/config/config.mk"
echo "MFEM build $(( $(date +%s) - s )) s"

cd miniapps/seas
# The shared Makefile has no header dependencies (build_vista.sh deletes all
# objects for that reason), so the objects this binary links are deleted
# and rebuilt; the clone's other objects and binaries are not touched.
MK="make -f cycle/cycle.mk SEAS_FS_LIB= HDF5_DIR=$PETSC_PREFIX CYCLE_BASE=HEAD"
rm -f tests/cycle/test_bp5_okada_static.o spatial/code/spatial_friction.o \
      dynamic/heterogeneous_material.o io/material_coefficients.o io/data_field_3d.o \
      dynamic/lts_partition.o dynamic/lts_clustering.o seas_test_bp5_okada_static
s=$(date +%s)
$MK -j 32 seas_test_bp5_okada_static > "$OUT/build.log" 2>&1 \
   || { echo "ERROR: build failed"; tail -40 "$OUT/build.log"; exit 2; }
echo "test build $(( $(date +%s) - s )) s"
echo "host $(hostname)  nodes $SLURM_JOB_NODELIST  ranks $SLURM_NTASKS  output $OUT"

rc=0
run() {   # tag deck order
   local s=$(date +%s)
   ibrun ./seas_test_bp5_okada_static --deck "$2" --order "$3" --solver deck \
      --out "$OUT/$1" > "$OUT/$1.log" 2>&1
   local r=$?
   echo "--- $1: $2, p = $3: exit $r after $(( $(date +%s) - s )) s"
   grep -E "^(P solve|K solve|Okada sums|C0|G |points|K total|K stress|P total|P stress|truncation)" "$OUT/$1.log"
   [ $r -eq 0 ] || rc=$r
}
run R2a_p3_2500m config/fd_cycle/bp5_qd_p4_2500m_1800yr.toml 3
run R2b_p4_2500m config/fd_cycle/bp5_qd_p4_2500m_1800yr.toml 4
run R3_p2_1000m  config/fd_cycle/bp5_qd_p2_1800yr.toml 2
ls -la "$OUT"
exit $rc
