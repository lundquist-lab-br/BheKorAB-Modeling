#!/bin/bash
# Submit equilibration + production for every replica of every condition.
# Each production run is 30 ns; at the ~70 ns/day expected for a 50k-atom box
# on one V100 that is ~10 h, so no restart chaining is needed.
# Usage: ./submit_all.sh [conditions...]   (default: both)
set -u
CONDS=${@:-"kcl50 kcl50_mg10"}
for c in $CONDS; do
  for r in 1 2 3 4 5 6 7 8; do
    d="$c/rep$r"
    [ -d "$d" ] || { echo "missing $d"; continue; }
    ( cd "$d" && ln -sf ../../run_namd.sh . 2>/dev/null
      EQ=$(./run_namd.sh ds1_eq.inp 06:00:00 | awk '{print $NF}')
      echo "$c rep$r : eq job $EQ"
      ./run_namd.sh ds1_prod.inp "$EQ" 14:00:00 | sed "s/^/  $c rep$r prod: /" )
  done
done
