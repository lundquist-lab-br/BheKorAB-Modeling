#!/bin/bash
# sdstatus.sh -- status of your SLURM jobs on Santos Dumont, with NAMD progress.
#
# Usage:
#   sdstatus.sh                 print the report
#   sdstatus.sh --mail ADDR     print it and email it
#   sdstatus.sh --root DIR      also scan DIR (depth 3) for recent NAMD logs
#   sdstatus.sh --age MIN       "recent" means touched within MIN minutes (default 90)
#
# NAMD progress is read from the logs of each RUNNING job: the job's StdOut is
# parsed for the directories run_packed.sh launched, and the newest *.log in
# each is scanned for its last TIMING line.  Jobs that are not NAMD simply show
# nothing.  Read-only; takes a couple of seconds.
set -u
ME=$(whoami)
MAILTO=""; AGE=90; ROOTS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --mail) MAILTO="$2"; shift 2 ;;
    --root) ROOTS+=("$2"); shift 2 ;;
    --age)  AGE="$2"; shift 2 ;;
    -h|--help) sed -n '2,14p' "$0"; exit 0 ;;
    *) echo "unknown option $1" >&2; exit 1 ;;
  esac
done

namd_line() {   # $1 = logfile
  local f="$1" line dt
  line=$(tac "$f" 2>/dev/null | grep -am1 "^TIMING") || return
  [ -z "$line" ] && return
  dt=$(grep -am1 "^Info: TIMESTEP" "$f" | awk '{print $3}')
  [ -z "$dt" ] && dt=2
  echo "$line" | awk -v f="$f" -v dt="$dt" '{
      step=$2
      for (i=1;i<=NF;i++) {
                if ($i=="ns/days,") rate=$(i-1)
        if ($i=="hours")    hrs=$(i-1)
      }
      n=split(f,p,"/"); short=p[n-2] "/" p[n-1] "/" p[n]
      printf "  %-44s %8.1f ns  %6.1f ns/day  %6.1f h left\n", short, step*dt/1000000.0, rate, hrs
  }'
}

report() {
echo "SLURM status for $ME on $(hostname) at $(date '+%Y-%m-%d %H:%M %Z')"
echo
nr=$(squeue -h -u "$ME" -t RUNNING | wc -l)
np=$(squeue -h -u "$ME" -t PENDING | wc -l)

echo "RUNNING ($nr)"
if [ "$nr" -gt 0 ]; then
  squeue -u "$ME" -t RUNNING -o "  %.10i  %14j  %12N  %.11M  %.11L  %.19e"
else
  echo "  none"
fi
echo
echo "PENDING ($np)"
if [ "$np" -gt 0 ]; then
  squeue -u "$ME" -t PENDING -o "  %.10i  %14j  %.11l  %28R"
  echo "  estimated starts (scheduler guess, usually pessimistic):"
  squeue -h -u "$ME" -t PENDING --start -o "    %.10i  %.20S"
else
  echo "  none"
fi
echo
echo "NAMD PROGRESS"
found=0
for jid in $(squeue -h -u "$ME" -t RUNNING -o "%i"); do
  info=$(scontrol show job "$jid" 2>/dev/null)
  out=$(echo "$info"  | tr ' ' '\n' | sed -n 's/^StdOut=//p')
  wd=$(echo "$info"   | tr ' ' '\n' | sed -n 's/^WorkDir=//p')
  dirs=$(grep -ho '^launched [^ ]*' "$out" 2>/dev/null | awk '{print $2}' | sort -u)
  [ -z "$dirs" ] && dirs="$wd"
  for d in $dirs; do
    case "$d" in /*) dd="$d" ;; *) dd="$wd/$d" ;; esac
    f=$(ls -t "$dd"/*.log 2>/dev/null | head -1)
    [ -n "${f:-}" ] && { namd_line "$f"; found=1; }
  done
done
for r in ${ROOTS[@]+"${ROOTS[@]}"}; do
  while IFS= read -r f; do namd_line "$f"; found=1; done \
    < <(find "$r" -maxdepth 3 -name '*.log' -mmin -"$AGE" -size +1k 2>/dev/null | sort)
done
[ "$found" -eq 0 ] && echo "  no running NAMD job found"
echo
echo "FINISHED IN THE LAST 24 H"
sacct -u "$ME" -S now-24hours -X -o JobID%12,JobName%16,State%18,Elapsed%10,End%20 2>/dev/null \
  | grep -Ev "[[:space:]](RUNNING|PENDING)[[:space:]]" | sed 's/^/  /'
}

OUT=$(report)
echo "$OUT"
if [ -n "$MAILTO" ]; then
  nr=$(squeue -h -u "$ME" -t RUNNING | wc -l); np=$(squeue -h -u "$ME" -t PENDING | wc -l)
  if [ -x "$HOME/sdmail.py" ]; then
    echo "$OUT" | python3 "$HOME/sdmail.py" -s "SDumont: $nr running, $np queued" "$MAILTO"
  else
    echo "$OUT" | mail -s "SDumont: $nr running, $np queued" "$MAILTO"
  fi
  echo "(emailed to $MAILTO)"
fi
