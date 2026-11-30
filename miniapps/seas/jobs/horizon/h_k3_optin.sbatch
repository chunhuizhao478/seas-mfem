#!/bin/bash
#SBATCH -J h_k3_optin
#SBATCH -o h_k3_optin_%j.out
#SBATCH -e h_k3_optin_%j.err
#SBATCH -p gpu
#SBATCH -N 1
#SBATCH -n 4
#SBATCH -t 03:00:00
#SBATCH -A EAR24034

# Wave plan rev7, phase K3 on Horizon, second job (one GB200 node, 4 GPUs):
# the team layout with blocks over 48 KB of shared memory
# (NitscheSipgOperator::SetSharedMemoryOptIn, dynamic shared memory; p = 6
# with Kelvin-Voigt needs 51,264 bytes for one element).  The first job,
# h_k3_build.sbatch (112334), measured the device's opt-in limit (232,448
# bytes) and ran everything without the opt-in.  Every part runs; the job
# exits 1 when any failed.
#
#   [1] build    as h_k3_build.sbatch [2]: build_horizon.sh MODE=cuda, STAGE
#                "hdf5 mfem seas"; DEPS_ROOT is read, never built here
#   [2] ptxas    as h_k3_build.sbatch [3], with the TeamDyn_<P, NM> kernels
#                (the opt-in launch) as a group of their own; a note when
#                no kernel name carries TeamDyn_<6, 2
#   [3] K1b      seas_test_nitsche_sipg_mf --device cuda --shared-optin on
#                the 4^3 box, p = 1 to 6, as h_k3_build.sbatch [4] (--tol
#                1e-12, 1 rank and 4 ranks): the team batches the first job
#                skipped for their size now run where the block has at most
#                1024 threads and fits the device's opt-in limit.  At p = 6
#                the [E] and [KE] checks of team1 must be in the log.  A
#                batch the device refuses for the kernel's registers
#                (threads per block, cudaFuncGetAttributes) is skipped
#                with a line, which the job prints.
#   [4] driver   TPV205 1000 m, 4 ranks on 4 GPUs, --device cuda
#                --matrix-free 1 --device-fault 1, 50 steps:
#                  p6_optin   p = 6, --mf-shared-optin 1, layout auto: must
#                             run to the end with a team batch of 1 or
#                             more in its log (the first job ran this case
#                             with --mf-layout element, 94.6 ms per step)
#                  p6_refuse  p = 6 without the opt-in, layout auto: must
#                             stop with the "use the element layout" message
#                             (the default path is as before)
#                  p5_optin   p = 5, --mf-shared-optin 1 (the first job's p5
#                             ran without it, 20.1 ms per step)
#                Run checks, not results (no reference at these orders).
#
# Settings and output as h_k3_build.sbatch: jobs/horizon/h_dyn_env.sh with
# DYN_HOME defaulting to $SCRATCH; output in $SCRATCH/wave_k3/.
#
#   cd <clone>/miniapps/seas && sbatch jobs/horizon/h_k3_optin.sbatch
# Cost: 1 GB200 node x <= 3 h.  Timed parts of job 112334 (3983 s in all):
# build 228 s, ptxas 77 s, driver p5 849 s, p6 2124 s (1804 s of it set-up
# in step 1).  Here: build + ptxas ~300 s, K1b 12 runs (not timed apart in
# 112334; under 3983 - 228 - 77 - 3400 = 278 s there), driver p6_optin
# ~1800 s set-up + steps, p6_refuse up to the same set-up, p5_optin ~850 s:
# about 5000 s, and 6100 s if the build is the 1074 s of a tree from
# scratch.

set -uo pipefail
export LC_ALL=C LANG=C
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
: "${SCRATCH:?h_k3_optin: SCRATCH is not set}"
export DYN_HOME="${DYN_HOME:-$SCRATCH}"
source "${SLURM_SUBMIT_DIR}/jobs/horizon/h_dyn_env.sh" || exit 1
ROOT=$(cd "$SLURM_SUBMIT_DIR/../.." && pwd)              # submitted from miniapps/seas
# shellcheck source=../vista/d1_env.sh
source "$ROOT/miniapps/seas/jobs/vista/d1_env.sh"
T0=$(date +%s)

# Other jobs of this user in this clone (they would build or run on the
# same tree)
Q=$(squeue -h -u "$USER" -o "%i %E %Z") || { echo "ERROR: squeue failed"; exit 2; }
OTHERS=$(awk -v me="$SLURM_JOB_ID" -v r="$ROOT" '$1 != me && index($2, ":" me "(") == 0 && (($3 == r) || index($3, r "/") == 1) {print $1}' <<< "$Q" | tr '\n' ' ')
[ -z "$OTHERS" ] || { echo "ERROR: jobs $OTHERS are queued or running in $ROOT; use another clone or wait"; exit 2; }

d1_guard "$ROOT"
[ "$(git -C "$ROOT" rev-parse HEAD)" = "$(git -C "$ROOT" rev-parse '@{u}' 2>/dev/null)" ] \
   || { echo "ERROR: $ROOT HEAD is not its upstream; pull first"; exit 2; }
SHA=$(git -C "$ROOT" rev-parse HEAD)
OUT=$SCRATCH/wave_k3/h_k3_optin_$SLURM_JOB_ID
mkdir -p "$OUT" || exit 2
echo "job $SLURM_JOB_ID on $(hostname), $(date -u +%FT%TZ); checkout $ROOT at $SHA"
[ -d "$DEPS_ROOT" ] || { echo "ERROR: no $DEPS_ROOT (the CUDA PETSc); this job does not build it"; exit 2; }

fail=0
d1_gh_modules
NGPU=$(nvidia-smi -L | grep -c '^GPU ')
{ echo "job $SLURM_JOB_ID on $(hostname), $(date -u +%FT%TZ), commit $SHA ($ROOT)"
  echo "modules: $(module -t list 2>&1 | tr '\n' ' ')"
  nvidia-smi --query-gpu=name,compute_mode,driver_version,memory.total --format=csv,noheader; } | tee "$OUT/RUN_INFO.txt"

# ---- [1] the build
cd "$ROOT" || exit 2
rm -f miniapps/seas/BUILD_COMMIT_CUDA
TB=$(date +%s)
if ! MODE=cuda GPU_ARCH="$GPU_ARCH" STAGE="hdf5 mfem seas" WITH_HDF5=1 \
      DEPS_ROOT="$DEPS_ROOT" HDF5_ROOT="$HDF5_ROOT" \
      PROVENANCE_FILE="$OUT/build_provenance_cuda.txt" \
      SEAS_TARGETS="seas_nitsche_dyn_driver seas_test_nitsche_sipg_mf" JOBS=72 \
      bash build_horizon.sh > "$OUT/build.log" 2>&1; then
   echo "BUILD: FAIL ($OUT/build.log)"; tail -40 "$OUT/build.log"; exit 1
fi
grep -q '^MFEM_USE_CUDA *= YES' config/config.mk || { echo "ERROR: $ROOT is not a CUDA build"; exit 2; }
git rev-parse HEAD > miniapps/seas/BUILD_COMMIT_CUDA
echo "BUILD: done at $SHA in $(( $(date +%s) - TB )) s"

cd "$ROOT/miniapps/seas" || exit 2
d1_gh_modules

# ---- [2] registers and spills of the device kernels (-Xptxas -v)
# The compile line is make's own for the unit test's object (HDF5_DIR as
# build_horizon.sh passes it: HDF5_ROOT/hdf5-<version>-cuda), with the
# output moved to $OUT and -Xptxas -v added.
CMD=$(make -n -W tests/unit/test_nitsche_sipg_mf.cpp HDF5_DIR="$HDF5_ROOT/hdf5-1.14.6-cuda" SEAS_FS_LIB= \
         tests/unit/test_nitsche_sipg_mf.o 2>/dev/null | sed -e ':a' -e '/\\$/N; s/\\\n//; ta' \
      | grep -m1 -- '-c tests/unit/test_nitsche_sipg_mf.cpp')
if [ -z "$CMD" ]; then
   echo "PTXAS: FAIL (no compile line from make -n)"; fail=1
else
   CMD=${CMD/-o tests\/unit\/test_nitsche_sipg_mf.o/-o $OUT/ptxas_test.o}
   TP=$(date +%s)
   echo "$CMD -Xptxas -v" > "$OUT/ptxas_cmd.txt"
   if eval "$CMD -Xptxas -v" > "$OUT/ptxas.log" 2>&1; then
      rm -f "$OUT/ptxas_test.o"
      NK=$(grep -c 'Used [0-9]* registers' "$OUT/ptxas.log")
      MAXR=$(grep -o 'Used [0-9]* registers' "$OUT/ptxas.log" | awk '{print $2}' | sort -n | tail -1)
      NSP=$(grep -c '[1-9][0-9]* bytes spill stores' "$OUT/ptxas.log")
      echo "PTXAS: $NK kernels in $(( $(date +%s) - TP )) s; most registers ${MAXR:-?}; $NSP kernels with spill stores (raw log $OUT/ptxas.log)"
      # per kernel: registers, spill-store bytes, demangled entry function
      { c++filt 2>/dev/null < "$OUT/ptxas.log" || cat "$OUT/ptxas.log"; } | awk '
         /entry function|Function properties for/ { name = $0; sub(/.*(entry function|Function properties for) */, "", name) }
         match($0, /[0-9]+ bytes spill stores/) { sp = substr($0, RSTART, RLENGTH); sub(/ .*/, "", sp) }
         /Used [0-9]+ registers/ { r = $0; sub(/.*Used /, "", r); sub(/ registers.*/, "", r); print r, sp + 0, name; sp = 0 }
      ' > "$OUT/ptxas_kernels.txt"
      # per order: the kernels are lambdas in Apply_<P, NM> (element layout),
      # Team_<P, NM, BZ, GHOST>, NitscheMass::ApplyDevice_<ND> and
      # DampingDevice_<ND>; group on that name and its first two numbers
      awk '{ k = "other"
             if (match($0, /(Apply_|Team_|TeamDyn_|ApplyDevice_|DampingDevice_)<[0-9]+(, *[0-9]+)?/)) { k = substr($0, RSTART, RLENGTH) ">" }
             n[k]++; if ($1 > r[k]) { r[k] = $1 } if ($2 > s[k]) { s[k] = $2 } }
           END { for (k in n) { printf "   %-28s %3d kernels, most registers %3d, most spill-store bytes %d\n", k, n[k], r[k], s[k] } }' \
         "$OUT/ptxas_kernels.txt" | sort
      grep -q -E '(Apply_|Team_)<[1-6]' "$OUT/ptxas_kernels.txt" \
         || { echo "PTXAS: FAIL (no kernel name carries Apply_<P or Team_<P: per-order grouping not possible, see $OUT/ptxas_kernels.txt)"; fail=1; }
      # the kernels with spills: the name line (demangled, cut) and its numbers
      grep -B3 '[1-9][0-9]* bytes spill stores' "$OUT/ptxas.log" | grep -E 'Function properties|entry function|spill|Used' \
         | { c++filt 2>/dev/null || cat; } | cut -c1-400 | sed 's/^/   /' | head -200
      grep -q -E 'TeamDyn_<6, *2' "$OUT/ptxas_kernels.txt" \
         || echo "PTXAS: NOTE (no kernel name carries TeamDyn_<6, 2 in $OUT/ptxas_kernels.txt; part [3] shows whether it ran)"
      [ "$NK" -gt 0 ] || { echo "PTXAS: FAIL (no 'Used N registers' line: the log format is not the expected one)"; fail=1; }
   else
      echo "PTXAS: FAIL (compile, $OUT/ptxas.log)"; tail -20 "$OUT/ptxas.log"; fail=1
   fi
fi

# ---- [3] K1b on the GPU with the opt-in
# run NAME NRANKS ARGS...: one unit-test run, its log in $OUT/NAME.log
run () {
   local name=$1 n=$2 t rc
   shift 2
   t=$(date +%s)
   ibrun -n "$n" -o 0 ./seas_test_nitsche_sipg_mf "$@" > "$OUT/$name.log" 2>&1
   rc=$?
   echo "$name ($n rank(s)): exit $rc in $(( $(date +%s) - t )) s; $(grep -a 'PASSED, ' "$OUT/$name.log" | tail -1); device line: $(grep -a -i -m1 'device' "$OUT/$name.log" | cut -c1-160)"
   echo "   worst [K] [E] [KE] rel err $(grep -a -E '\[K\]|\[E\]|\[KE\]' "$OUT/$name.log" | sed -n 's/.*rel err //p' | awk '{print $1}' | sort -g | tail -1); [A] $(grep -a '\[A\]' "$OUT/$name.log" | sed -n 's/.*rel err //p' | awk '{print $1}' | sort -g | tail -1); device against host $(grep -a 'device against host' "$OUT/$name.log" | sed -n 's/.*rel err //p' | awk '{print $1}' | sort -g | tail -1)"
   grep -a -E 'FAILED:|skipped' "$OUT/$name.log" | sed 's/^/   /'
   [ "$rc" = 0 ] || fail=1
}
CHECK=(--cart 4 --natural 1 --absorbing 2 --dirichlet 3 --hetero 0.2 --layout both --batch 1,2,4,8 --mfem-ref --tol 1e-12 --device cuda --shared-optin)
for P in 1 2 3 4 5 6; do
   for n in 1 4; do
      if [ "$n" -gt "$NGPU" ]; then
         echo "k1b_optin_p${P}_np$n: NOT RUN ($NGPU GPU(s) on this node)"; fail=1; continue
      fi
      run "k1b_optin_p${P}_np$n" "$n" --order "$P" "${CHECK[@]}"
      L="$OUT/k1b_optin_p${P}_np$n.log"
      echo "   $(grep -a -m1 'shared-memory opt-in' "$L" | cut -c1-200)"
      grep -a -q 'shared-memory opt-in' "$L" || { echo "K1b p$P np$n: FAIL (no opt-in line in $L)"; fail=1; }
      if [ "$P" = 6 ]; then
         for c in '[E]' '[KE]'; do
            grep -a -F "PASSED: $c" "$L" | grep -a -q '(team1)' \
               || { echo "K1b p6 np$n: FAIL (no passed $c (team1) line in $L: the block over 48 KB did not run)"; fail=1; }
         done
      fi
   done
done

# ---- [4] the driver on 4 GPUs, 50 steps
MESH=tpv205/mesh/tpv2053d_1000m.msh
[ -f "$MESH" ] || cp -v "$MESH_SRC/$MESH" "$MESH"
s=$(sha256sum "$MESH" 2>/dev/null)
want=$(grep ' tpv205/mesh/tpv2053d_1000m.msh$' <<< "$D1_MESH_SHA256")
# drv NAME ORDER ARGS...: one driver run in $OUT/driver_NAME; sets rc
drv () {
   local name=$1 P=$2 t
   shift 2
   O="$OUT/driver_$name"; mkdir -p "$O/run"
   t=$(date +%s)
   nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -l 5 > "$O/gpu_mem.csv" 2>/dev/null &
   SMI=$!
   ibrun -n 4 -o 0 ./seas_nitsche_dyn_driver --config tpv205/configs/tpv205_nitsche.toml --mesh "$MESH" \
         --order "$P" --output-dir "$O/run" --log-every 10 --device cuda --matrix-free 1 \
         --device-fault 1 --max-steps 50 "$@" > "$O/driver.log" 2>&1
   rc=$?
   kill "$SMI" 2>/dev/null; wait "$SMI" 2>/dev/null
   echo "driver_$name (4 ranks, 4 GPUs): exit $rc in $(( $(date +%s) - t )) s; $(d=$(grep -a '=== done' "$O/driver.log" | cut -c1-120); echo "${d:-no done line}")"
   grep -a -E 'matrix-free K u|time in ode.Step|fault on the device: ' "$O/driver.log" | cut -c1-700 | sed 's/^/   /'
   echo "   peak GPU memory (MiB, sampled every 5 s, largest over the 4 GPUs): $(awk -F', *' '$2 > m {m = $2} END {print m + 0}' "$O/gpu_mem.csv")"
}
if [ "$s" != "$want" ]; then
   echo "DRIVER: FAIL ($MESH is not D0a's mesh: '$s')"; fail=1
elif [ "$NGPU" -lt 4 ]; then
   echo "DRIVER: NOT RUN ($NGPU GPU(s) on this node)"; fail=1
else
   echo "$s"
   for name in p6_optin p5_optin; do
      drv "$name" "${name:1:1}" --mf-shared-optin 1
      if [ "$rc" != 0 ] || ! grep -a -q '=== done: 50 steps' "$O/driver.log" ||
         ! grep -a -q 'fault on the device: ' "$O/driver.log" ||
         ! grep -a 'matrix-free K u' "$O/driver.log" | grep -a -q 'layout auto, team blocks over 48 KB allowed' ||
         ! grep -a -q -E 'layout auto, team batch [1248]\)' "$O/driver.log"; then
         echo "DRIVER $name: FAIL ($O/driver.log)"; tail -15 "$O/driver.log" | cut -c1-300; fail=1
      fi
   done
   drv p6_refuse 6
   if [ "$rc" = 0 ] || ! grep -a -q 'use the element layout' "$O/driver.log"; then
      echo "DRIVER p6_refuse: FAIL (exit $rc; expected a stop with 'use the element layout', $O/driver.log)"
      tail -15 "$O/driver.log" | cut -c1-300; fail=1
   else
      echo "   p6_refuse stopped as expected: $(grep -a -m1 'use the element layout' "$O/driver.log" | cut -c1-260)"
   fi
fi

echo "K3 opt-in checks: $([ $fail = 0 ] && echo PASS || echo FAIL); commit $SHA; logs in $OUT; total $(( $(date +%s) - T0 )) s"
exit $fail
