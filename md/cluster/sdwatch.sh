#!/bin/bash
# sdwatch.sh -- email the sdstatus.sh report on a fixed interval until the queue empties.
#
#   sdwatch.sh ADDR [INTERVAL_SECONDS] [MAX_IDLE_CHECKS]
#
# Intended to be run detached under screen:
#   screen -dmS sdwatch bash ~/sdwatch.sh you@example.com 7200
#   screen -ls                      # confirm it is alive
#   screen -S sdwatch -X quit       # stop it
#
# It stops by itself once squeue has been empty for MAX_IDLE_CHECKS consecutive
# checks (default 2), so it cannot be left mailing forever after the campaign ends.
set -u
ADDR="${1:?usage: sdwatch.sh ADDR [INTERVAL] [MAX_IDLE]}"
INT="${2:-7200}"
MAXIDLE="${3:-2}"
ME=$(whoami)
idle=0
echo "sdwatch started on $(hostname) at $(date), every ${INT}s, mailing $ADDR"
while true; do
  n=$(squeue -h -u "$ME" 2>/dev/null | wc -l)
  "$HOME/sdstatus.sh" --mail "$ADDR" >/dev/null 2>&1
  if [ "$n" -eq 0 ]; then idle=$((idle+1)); else idle=0; fi
  if [ "$idle" -ge "$MAXIDLE" ]; then
    printf 'No jobs running or queued for %d consecutive checks.\nsdwatch on %s is stopping.\n' \
      "$MAXIDLE" "$(hostname)" | mail -s "SDumont: watch stopped, queue empty" "$ADDR"
    echo "queue empty ${MAXIDLE}x, stopping at $(date)"
    exit 0
  fi
  sleep "$INT"
done
