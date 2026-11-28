#!/bin/bash

# 1. Check if the input file was provided
if [ -z "$1" ]; then
    echo "Usage: ./run_namd.sh <script_name.inp> [dependency_job_id] [walltime] [cpu]"
    echo "Examples:"
    echo "  ./run_namd.sh step4_eq_part1.inp 12:00:00"
    echo "  ./run_namd.sh step4_eq_part2.inp 11616601"
    echo "  ./run_namd.sh step4_eq_part3.inp 11616601 02:00:00"
    echo "  ./run_namd.sh step6_production.inp 4-00:00:00 cpu   (CPU queue, 1 full node)"
    exit 1
fi

INP_FILE="$1"
# Strip the .inp extension to get the base name
BASENAME="${INP_FILE%.inp}"
shift # Remove the input file from the argument list

# Default values
WALLTIME="06:00:00"
DEP_FLAG=""
USE_CPU=0

# 2. Smartly parse the remaining optional arguments
for arg in "$@"; do
    if [[ "$arg" == *":"* ]]; then
        # If it contains a colon, treat it as the walltime limit
        WALLTIME="$arg"
    elif [[ "$arg" =~ ^[0-9]+$ ]]; then
        # If it contains only numbers, treat it as the SLURM Job ID
        DEP_FLAG="--dependency=afterok:$arg"
        echo "Linking $INP_FILE to wait for Job ID: $arg"
    elif [[ "$arg" == "cpu" ]]; then
        USE_CPU=1
    fi
done

# GPU (default) or CPU resources
if [[ $USE_CPU -eq 1 ]]; then
    SBATCH_RES="#SBATCH --partition=sequana_cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive"
    NAMD_MODULE="namd/3.0.1_multicore-avx512_sequana"
    NAMD_CMD="namd3 +p48 +setcpuaffinity"
else
    SBATCH_RES="#SBATCH --partition=sequana_gpu
#SBATCH --gres=gpu:1"
    NAMD_MODULE="namd/3.0.1_multicore-cuda_sequana"
    NAMD_CMD="namd3 +p12 +devices 0"
fi

# 3. Feed the dynamic variables directly into sbatch
sbatch $DEP_FLAG \
    --job-name="$BASENAME" \
    --output="${BASENAME}-%j.out" \
    --error="${BASENAME}-%j.err" <<EOF
#!/bin/bash
#SBATCH --nodes=1
$SBATCH_RES
#SBATCH --time=$WALLTIME

module purge
module load $NAMD_MODULE

# Note: \$SLURM_SUBMIT_DIR is escaped so it evaluates on the compute node
cd \$SLURM_SUBMIT_DIR

echo "======================================================"
echo "Starting NAMD 3 Job: $INP_FILE"
echo "Job ID: \$SLURM_JOB_ID"
echo "Requested Time Limit: $WALLTIME"
echo "======================================================"

$NAMD_CMD $INP_FILE > ${BASENAME}.log
NAMD_RC=\$?

echo "======================================================"
echo "Job finished at \$(date) with status \$NAMD_RC"
echo "======================================================"
exit \$NAMD_RC
EOF
