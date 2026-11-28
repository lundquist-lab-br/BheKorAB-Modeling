#!/bin/bash
# node_agent.sh -- one instance per node, started by srun from run_queue.sh.
# Spawns $GPN workers, one per GPU; each worker pops tasks from $QFILE until
# the queue is empty or too little wall time remains.
set -u
if [ -z "${QUEUE_TEST:-}" ]; then
  module purge
  module load namd/3.0.1_multicore-cuda_sequana
fi
NAMD="${NAMD_CMD:-namd3}"

HOSTN=$(hostname -s)
LOCK="$QDIR/.queue.lock"
: > /dev/null

# ---- wall-clock deadline -------------------------------------------------
wall_seconds() {
  local w="$1" d=0 h=0 m=0 s=0
  if [[ "$w" == *-* ]]; then d=${w%%-*}; w=${w#*-}; fi
  IFS=: read -r a b cc <<< "$w"
  if [ -n "${cc:-}" ]; then h=$a; m=$b; s=$cc; else h=0; m=$a; s=${b:-0}; fi
  echo $(( 10#$d*86400 + 10#$h*3600 + 10#$m*60 + 10#$s ))
}
DEADLINE=$(( JOBSTART + $(wall_seconds "$WALL") ))
remaining() { echo $(( DEADLINE - $(date +%s) )); }

# ---- cores granted to this node ------------------------------------------
CORES=($(python3 -c "
import re
m=re.search(r'Cpus_allowed_list:\s*(\S+)',open('/proc/self/status').read()).group(1)
o=[]
for p in m.split(','):
    if '-' in p:
        a,b=p.split('-'); o+=range(int(a),int(b)+1)
    else: o.append(int(p))
print(' '.join(map(str,o)))"))
NC=${#CORES[@]}
PER=$(( NC / GPN ))
echo "[$HOSTN] gpus ${CUDA_VISIBLE_DEVICES:-?}  $NC cores -> $PER per worker  deadline $(date -d @$DEADLINE 2>/dev/null || echo $DEADLINE)"

# ---- atomic pop ----------------------------------------------------------
# prints "est_hours|wait|dir|inputs" of the first ELIGIBLE task, or nothing.
pop_task() {
  local remain_h=$1 line est wait dir inputs got=""
  exec 9>"$LOCK"; flock 9
  while IFS= read -r line; do
    [[ -z "${line// }" || "${line:0:1}" == "#" ]] && continue
    read -r est wait dir inputs <<< "$line"
    [[ "$dir" != /* ]] && dir="$QDIR/$dir"
    if [ "$wait" != "-" ]; then
      local wf="$wait"; [[ "$wf" != /* ]] && wf="$dir/$wf"
      [ -e "$wf" ] || continue
    fi
    awk -v a="$est" -v b="$remain_h" 'BEGIN{exit !(a<=b)}' || continue
    got="$line"; break
  done < "$QFILE"
  if [ -n "$got" ]; then
    grep -vxF -- "$got" "$QFILE" > "$QFILE.tmp" && mv "$QFILE.tmp" "$QFILE"
    echo "$(date '+%F %T') $HOSTN $got" >> "$QFILE.running"
    read -r est wait dir inputs <<< "$got"
    [[ "$dir" != /* ]] && dir="$QDIR/$dir"
    printf '%s|%s|%s|%s\n' "$est" "$wait" "$dir" "$inputs"
  fi
  flock -u 9
}
pending_count() { grep -cvE '^\s*(#|$)' "$QFILE" 2>/dev/null || echo 0; }

# ---- worker --------------------------------------------------------------
worker() {
  local g=$1
  local slice=$(IFS=,; echo "${CORES[*]:$((g*PER)):$PER}")
  local idle=0
  while :; do
    local remain=$(remaining)
    [ "$remain" -lt 600 ] && { echo "[$HOSTN gpu $g] under 10 min left, stopping"; break; }
    local remain_h=$(awk -v r="$remain" 'BEGIN{printf "%.3f", r/3600.0}')
    local task=$(pop_task "$remain_h")
    if [ -z "$task" ]; then
      if [ "$(pending_count)" -gt 0 ]; then
        idle=$((idle+1))
        [ $((idle % 30)) -eq 1 ] && echo "[$HOSTN gpu $g] nothing eligible yet (${remain_h} h left), waiting"
        sleep 60; continue
      fi
      echo "[$HOSTN gpu $g] queue empty, exiting"; break
    fi
    idle=0
    IFS='|' read -r est wait dir inputs <<< "$task"
    cd "$dir" || { echo "[$HOSTN gpu $g] BAD DIR $dir"; continue; }
    local ok=1
    IFS='+' read -ra INS <<< "$inputs"
    for f in "${INS[@]}"; do
      local b=${f%.inp}
      echo "[$HOSTN gpu $g] START $dir/$f $(date '+%F %T')"
      $NAMD +p"$PER" +devices "$g" +setcpuaffinity +pemap "$slice" "$f" > "$b.log" 2>&1
      local rc=$?
      if [ $rc -ne 0 ] || ! grep -q 'End of program' "$b.log"; then
        echo "[$HOSTN gpu $g] FAIL $dir/$f rc=$rc"
        echo "$(date '+%F %T') $HOSTN rc=$rc $est $wait $dir $inputs" >> "$QFILE.failed"
        ok=0; break
      fi
      echo "[$HOSTN gpu $g] DONE  $dir/$f $(date '+%F %T')"
    done
    [ $ok -eq 1 ] && echo "$(date '+%F %T') $HOSTN $est $wait $dir $inputs" >> "$QFILE.done"
  done
}

for ((g=0; g<GPN; g++)); do worker "$g" & done
wait
echo "[$HOSTN] agent finished $(date '+%F %T')"
