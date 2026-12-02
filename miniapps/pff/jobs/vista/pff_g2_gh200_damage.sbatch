#!/bin/bash
# pff G2 GPU test on one Vista GH200 node: the damage step on the device
# ([damage_solver] assembly = auto: device kernels under -d cuda, the C2 host
# code under -d cpu). Plan: /mnt/project-files/pff_g2/G2_PLAN.md (rev 4).
#   0. Unit tests on cpu and cuda first (test_device_damage: device A, b and
#      residual vs the host path, EliminateBC on the GPU-built A; test_bound_
#      constrained_qp; test_explicit_operator). The job stops if one fails.
#   1. nsys (if found): 1 GPU, section eta 1 to 1.5 us, memcpy counts and
#      bytes by direction (hypre included), G2_PLAN 10.2.
#   2. Whole runs to TF (default 10 us): spe_hftc 2D section eta 1 and
#      eta 0.3, cmame 2D solid; 1 GPU (cuda1) vs 72 Grace cores, the host
#      CPU of the GPU node (cpu72, C2 host path); CSVs compared (reported).
#   3. Per-solve gate: the damage problem of two steps per case is dumped by
#      a cpu72 host run (-dds) and solved again on cuda1 (device) and cpu1
#      (host) and cpu1 (device); d compared by coordinates, gate 1e-8 vs the
#      dump, and 1e-12 for cpu1 device vs cpu1 host (SolveDevice vs Solve)
#      (tests/verification/compare_damage_solves.py; active sets reported).
# Build: $WORK/pff_build_gpu (BUILD_NOTES.txt, env_gpu.sh).
# Submit from Vista: mkdir -p $SCRATCH/pff/logs && sbatch $WORK/pff_build_gpu/seas-mfem/miniapps/pff/jobs/vista/pff_g2_gh200_damage.sbatch
# Results: $SCRATCH/pff/g2_gh200_<jobid> only.
#SBATCH -J pff_g2_gh200
#SBATCH -p gh
#SBATCH -N 1
#SBATCH -n 72
#SBATCH -t 01:00:00
#SBATCH -A EAR20006
#SBATCH -o /scratch/10024/zhaochun/pff/logs/%x_%j.out
#SBATCH -e /scratch/10024/zhaochun/pff/logs/%x_%j.err
set -eo pipefail   # -u after the module commands (Lmod reads unset variables)

SRC=$WORK/pff_build_gpu/seas-mfem
PFF=$SRC/miniapps/pff
TF=${TF:-1e-5}
RUN=$SCRATCH/pff/g2_gh200_${SLURM_JOB_ID}
CMP=$PFF/tests/verification/compare_damage_solves.py
declare -A CFG=( [sec1]=$PFF/spe_hftc/configs/verification/c2_section_eta1.toml
                 [sec03]=$PFF/spe_hftc/configs/verification/c2_section_eta0p3.toml
                 [cmsol]=$PFF/cmame_revision/configs/2d_solid_benchmark.toml )
# dump steps: the first QP step with >= 2 iterates and the step with the most
# iterates in the C2 host run to 10 us (cloud, 2026-12-02); this replaces the
# plan's "pulse peak", which lies outside the 10 us window (G2 notes)
declare -A DUMPS=( [sec1]="34 198" [sec03]="63 140" [cmsol]="0 309" )
BINS="$PFF/pff_driver $PFF/tests/unit/test_device_damage $PFF/tests/unit/test_bound_constrained_qp $PFF/tests/unit/test_explicit_operator"

source "$WORK/pff_build_gpu/env_gpu.sh"
module list 2>&1
set -u

# ---- commit guard: run only a pushed, clean checkout --------------------------
head=$(git -C "$SRC" rev-parse HEAD)
[ -z "$(git -C "$SRC" status --porcelain --untracked-files=no)" ] || { echo "commit guard: tracked changes in $SRC"; git -C "$SRC" status --short; exit 1; }
git -C "$SRC" branch -r --contains "$head" | grep -q "origin/cdms" || { echo "commit guard: $head not on origin/cdms"; exit 1; }
echo "commit $head (clean, on origin/cdms)"
# binary guard: newer than the commit and up to date with this checkout
ctime=$(git -C "$SRC" log -1 --format=%ct)
for b in $BINS; do
   [ "$(stat -c %Y "$b")" -ge "$ctime" ] || { echo "binary guard: $b is older than commit $head"; exit 1; }
done
MFEM_GPU=$WORK/pff_build_gpu/mfem-build-make
[ -f "$MFEM_GPU/config/config.mk" ] || { echo "binary guard: no $MFEM_GPU/config/config.mk"; exit 1; }
make -q -C "$PFF" MFEM_BUILD_DIR="$MFEM_GPU" pff_driver tests/unit/test_device_damage \
     tests/unit/test_bound_constrained_qp tests/unit/test_explicit_operator \
   || { echo "binary guard: binaries out of date with $SRC (rebuild first)"; exit 1; }

mkdir -p "$RUN"
cd "$RUN"
echo "$head" > COMMIT
cp "$0" job.sbatch 2>/dev/null || cp "$PFF/jobs/vista/pff_g2_gh200_damage.sbatch" job.sbatch
nvidia-smi 2>&1 | tee nvidia-smi.txt || true

# ---- 0. unit tests on cpu and cuda: stop on failure --------------------------------
for t in test_device_damage test_bound_constrained_qp test_explicit_operator; do
   for dev in cpu cuda; do
      echo "=== $t $dev"
      ibrun -n 1 -o 0 "$PFF/tests/unit/$t" $dev > "unit_${t}_$dev.log" 2>&1 \
         || { echo "  FAILED"; tail -30 "unit_${t}_$dev.log"; exit 1; }
      grep "passed," "unit_${t}_$dev.log"
   done
done

rc=0
run() {   # run <tag> <np> <device> <extra args...>
   local tag=$1 np=$2 dev=$3; shift 3
   echo "=== $tag: np $np, -d $dev $*"
   local t0=$(date +%s.%N)
   ibrun -n "$np" -o 0 "$PFF/pff_driver" -d "$dev" -o "$RUN/$tag" "$@" \
         > "$tag.log" 2>&1 || { echo "  FAILED (see $tag.log)"; tail -30 "$tag.log"; rc=1; return 0; }
   local t1=$(date +%s.%N)
   grep -E "^Device configuration|damage step:|^done:|damage QP solves|^damage-input|^damage-dump" "$tag.log" | sed 's/^/  /'
   echo "  wall $(awk -v a="$t0" -v b="$t1" 'BEGIN{printf "%.1f", b - a}') s (incl. setup)"
}

# ---- 1. nsys: transfers on the GPU path (reported) ----------------------------------
# R1 (hypre RAP, EliminateBC and AMG stay on the GPU) is settled only here:
# a missing or failed nsys makes the job rc = 1.
# Vista has no nsight-systems module; nsys ships in the NVHPC tree that matches
# cuda/12.8 (nvidia 25.3, Nsight Systems 2025.1.1; login-node check 2026-12-02).
NSYS_DIR=/home1/apps/nvidia/Linux_aarch64/25.3/profilers/Nsight_Systems/bin
command -v nsys > /dev/null || { [ -x "$NSYS_DIR/nsys" ] && export PATH="$NSYS_DIR:$PATH"; } || true
if command -v nsys > /dev/null; then
   echo "=== nsys ($(command -v nsys)): section eta 1, 1 GPU, to 1.5 us"
   if ibrun -n 1 -o 0 nsys profile -t cuda --stats=true -o "$RUN/nsys_sec1" -f true \
        "$PFF/pff_driver" -d cuda -c "${CFG[sec1]}" -tf 1.5e-6 -o "$RUN/nsys_sec1_out" \
        > nsys_sec1.log 2>&1; then
      grep -B2 -A12 "MemOps Summary (by Size)\|MemOps Summary (by Time)\|cuda_gpu_mem_size_sum\|cuda_gpu_mem_time_sum" nsys_sec1.log | head -40 || true
   else
      echo "  nsys FAILED: R1 not settled"; tail -20 nsys_sec1.log; rc=1
   fi
else
   echo "=== nsys not found (PATH, $NSYS_DIR): R1 not settled"; rc=1
fi

# ---- 2. whole runs: cuda1 vs cpu72 (host CPU of the GPU node) ----------------------
for k in sec1 sec03 cmsol; do
   run ${k}_cuda1 1  cuda -c "${CFG[$k]}" -tf "$TF"
   run ${k}_cpu72 72 cpu  -c "${CFG[$k]}" -tf "$TF"
done

# ---- 3. per-solve gate ----------------------------------------------------------
for k in sec1 sec03 cmsol; do
   for s in ${DUMPS[$k]}; do
      run dump_${k}_$s 72 cpu -c "${CFG[$k]}" -da host -dds "$s" -tf "$TF"
      dd="$RUN/dump_${k}_$s/damage_dump"
      [ -f "$dd/d.0.txt" ] || { echo "  no dump at step $s"; rc=1; continue; }
      run re_${k}_${s}_cuda1 1 cuda -c "${CFG[$k]}" -da device -ddi "$dd"
      run re_${k}_${s}_cpu1  1 cpu  -c "${CFG[$k]}" -da host   -ddi "$dd"
      run re_${k}_${s}_cpu1dev 1 cpu -c "${CFG[$k]}" -da device -ddi "$dd"
      for o in cuda1 cpu1; do
         echo -n "  gate $k step $s $o vs cpu72 dump: "
         python3 "$CMP" "$dd" "$RUN/re_${k}_${s}_$o/damage_solve" 1e-8 || rc=1
      done
      # G2_PLAN 10.1: SolveDevice vs Solve on the same dumped problem, CPU
      echo -n "  gate $k step $s cpu1 device vs cpu1 host: "
      python3 "$CMP" "$RUN/re_${k}_${s}_cpu1/damage_solve" "$RUN/re_${k}_${s}_cpu1dev/damage_solve" 1e-12 || rc=1
   done
done

# ---- compare whole-run CSVs (reported, G2_PLAN 9.4 units) -----------------------------
python3 - "$RUN" <<'PY'
import csv, glob, sys
run = sys.argv[1]
def load(tag):
    f = glob.glob(f"{run}/{tag}/*.csv")
    return list(csv.DictReader(open(f[0]))) if f else None
energy = {"kinetic", "elastic", "external_work", "damping_work", "kv_work", "energy_error",
          "shadow_energy", "shadow_input", "shadow_dissipated", "shadow_error", "crack_energy",
          "mass_damping_work", "confinement_work"}
for k in ["sec1", "sec03", "cmsol"]:
    A, B = load(f"{k}_cpu72"), load(f"{k}_cuda1")
    if A is None or B is None:
        print(f"{k}: missing CSV"); continue
    if len(A) != len(B):
        print(f"{k}: ROW COUNT MISMATCH {len(A)} / {len(B)} (compared the common rows)")
    print(f"{k}: cuda1 (1 GH200) vs cpu72 (72 Grace cores, host CPU of the GPU node), {len(A)} / {len(B)} rows")
    wext = max(abs(float(r["external_work"])) for r in A) or 1.0
    for c in A[0]:
        if c in ("step", "t", "dt"): continue
        d = max(abs(float(a[c]) - float(b[c])) for a, b in zip(A, B))
        if c in energy: print(f"  {c:20s} {d / wext:.3e} (/ max W_ext)")
        elif c in ("fracture_extent", "extent_090", "damage_qp_its"):
            n = sum(1 for a, b in zip(A, B) if a[c] != b[c])
            print(f"  {c:20s} max |diff| {d:.3e}, {n} steps differ")
        else:
            s = max(abs(float(r[c])) for r in A) or 1.0
            print(f"  {c:20s} {d / s:.3e} (rel)")
PY
echo "finished $(date), rc=$rc"
exit $rc
