#!/bin/bash
#SBATCH --job-name=astr-keep-f2-preflight
#SBATCH --partition=kshdnormal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=2
#SBATCH --gres=dcu:4
#SBATCH --time=01:00:00
#SBATCH --output=keep-f2-preflight-%j.log

set -eo pipefail
work=$(cd "$SLURM_SUBMIT_DIR" && pwd -P)
cd "$work"
source "$work/stack.sh"
sha256sum -c astr.sha256
export OMP_NUM_THREADS=1
export OMPI_MCA_orte_tmpdir_base="$TMPDIR" OMPI_MCA_osc=pt2pt
export OMPI_MCA_pml=ucx OMPI_MCA_coll=^cuda,hcoll,ucc OMPI_MCA_opal_cuda_support=0
export OMPI_MCA_io=romio321 OMPI_MCA_plm_slurm_args="--jobid=$SLURM_JOB_ID --overlap"
export UCX_MODULE_DIR="$ucx/lib/ucx" UCX_MEMTYPE_CACHE=n UCX_PROTO_ENABLE=y
export UCX_TLS=rc,posix,sysv,self,rocm UCX_MAX_RNDV_RAILS=1 HSA_ENABLE_SDMA=1
unset UCX_NET_DEVICES UCX_LOG_FILE HSA_TOOLS_LIB AMD_SERIALIZE_KERNEL AMD_SERIALIZE_COPY
export ASTR_FORCE_MPI_TOPOLOGY=4,1,1 ASTR_GPU_HALO_TRANSPORT=device ASTR_GPU_COMPACT_TRANSPORT=device-aware
export ASTR_GPU_SYNC_MODE=dependency ASTR_GPU_COMPACT_SYNC=dependency
export ASTR_TGV_COMPLETE_STATS_INTERVAL=0 ASTR_BENCHMARK_WALL_WINDOW=5,10
ulimit -c 0
run="$work/run_$SLURM_JOB_ID"
mkdir "$run"
printf 'case\twarmup_steps\ttimed_steps\tseconds\tseconds_per_step\n' > "$run/summary.tsv"
hostname
lscpu
for scheme in 643e 643c; do
    for number in 1 2 3 5; do
        name="$scheme-case$number-gpu"
        cp -R "$work/inputs/timing/$name" "$run/$name"
        (
            cd "$run/$name"
            "$mpi/bin/mpiexec" -np 4 --map-by ppr:4:node:PE=1 --bind-to core --report-bindings \
                "$work/bin/astr" run > run.log 2>&1
        )
        awk -v name="$name" '
            /^ASTR_GPU_CPP rank=[0-3] backend=/ {distinct[$2]=1}
            /^ASTR_TIMESTEP complete_step=/ {steps++}
            /^ASTR_BENCHMARK_WALL_WINDOW / {
                if ($2!=5 || $3!=10 || $4+0<=0 || $5+0<=0) exit 1
                windows++; elapsed=$4; mean=$5
            }
            END {
                if (length(distinct)!=4 || steps!=15 || windows!=1) exit 1
                printf "%s\t5\t10\t%s\t%s\n", name, elapsed, mean
            }
        ' "$run/$name/run.log" >> "$run/summary.tsv"
    done
done
cat "$run/summary.tsv"
