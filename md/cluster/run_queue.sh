#!/bin/bash
# =====================================================================
# run_queue.sh -- submit ONE SLURM job that keeps every GPU busy by
# pulling tasks from a plain-text queue file on the shared filesystem.
#
#   ./run_queue.sh <walltime> <nodes> <gpus_per_node> <queuefile> [jobname]
#
# When a NAMD run finishes, that GPU's worker immediately pops the next
# eligible task and starts a fresh NAMD instance on it.  The SLURM job is
# never interrupted, so no queue position is lost between simulations.
# The queue file can be EDITED WHILE THE JOB RUNS: append new tasks and
# the next free GPU picks them up.
#
# Queue file format, one task per line (whitespace separated):
#
#   <est_hours>  <wait_file|->  <dir>  <input1[+input2...]>
#
#   est_hours   refuse to start this task unless that many hours remain in
#               the allocation, so a run is never truncated by wall time
#   wait_file   '-' or a path that must EXIST before the task is eligible
#               (a lightweight dependency, e.g. ../kora_eq.restart.coor)
#   dir         working directory, absolute or relative to the queue file
#   inputs      NAMD inputs; '+' joins them to run SEQUENTIALLY on that GPU
#
# Lines starting with # are ignored.  Popped tasks move to <queue>.running
# and then to <queue>.done or <queue>.failed, so the queue file always
# shows what is left to do.
# =====================================================================
set -u
WALL="$1"; NODES="$2"; GPN="$3"; QFILE="$4"; JOBNAME="${5:-queue}"
QFILE=$(cd "$(dirname "$QFILE")" && pwd)/$(basename "$QFILE")
QDIR=$(dirname "$QFILE")
SUBMITDIR=$(cd "$(dirname "$0")" && pwd)
[ -f "$QFILE" ] || { echo "queue file not found: $QFILE"; exit 1; }

EXTRA=""
[ -n "${QUEUE_NODELIST:-}" ] && EXTRA="--nodelist=$QUEUE_NODELIST"
[ -n "${QUEUE_MAIL:-}" ] && EXTRA="$EXTRA --mail-user=$QUEUE_MAIL --mail-type=BEGIN,END,FAIL,TIME_LIMIT_90"

sbatch $EXTRA --job-name="$JOBNAME" \
       --output="$SUBMITDIR/${JOBNAME}-%j.out" --error="$SUBMITDIR/${JOBNAME}-%j.err" <<EOF
#!/bin/bash
#SBATCH --nodes=$NODES
#SBATCH --ntasks-per-node=1
#SBATCH --partition=sequana_gpu
#SBATCH --gres=gpu:$GPN
#SBATCH --time=$WALL

export QFILE="$QFILE"
export QDIR="$QDIR"
export GPN="$GPN"
export WALL="$WALL"
export JOBSTART=\$(date +%s)
srun --ntasks=$NODES --ntasks-per-node=1 --cpu-bind=none bash "$SUBMITDIR/node_agent.sh"
EOF
