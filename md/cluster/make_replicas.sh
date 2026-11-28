#!/bin/bash
# Seeded replicas of the apo production run. Usage: ./make_replicas.sh N
N=${1:-3}
for i in $(seq 1 $N); do
  SEED=$(( 20261105 + i * 7919 ))
  sed -e "s/^outputName .*/outputName              step5_apo_production_rep${i}/" \
      -e "/^binVelocities/d" \
      -e "s/^binCoordinates\(.*\)/binCoordinates\1\ntemperature             \$temp\nseed                    ${SEED}/" \
      step5_apo_production.inp > step5_apo_production_rep${i}.inp
  echo "wrote step5_apo_production_rep${i}.inp (seed ${SEED})"
done
