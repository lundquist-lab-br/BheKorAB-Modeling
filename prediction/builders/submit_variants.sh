#!/bin/bash
# Upload the three tetramer variant YAMLs and submit them at 100 models each.
# Run from the directory holding the YAML files.
#   TAMARIND_USER   the account the Tamarind file store is keyed by
#   T, P            tamarind CLI and python from the environment it is installed in
set -u
T=${T:-tamarind}
P=${P:-python3}
: "${TAMARIND_USER:?set TAMARIND_USER to the account the uploaded files live under}"

for V in v1_noKorA v2_oneside v3_bothsides; do
  Y=boltz_korab_tetramer_${V}.yaml
  J=job_tet_${V}.json
  echo "=== $V"
  $T --profile default --no-json files upload "$Y"
  $P - "$Y" "$J" <<'PY'
import json, os, sys
y, j = sys.argv[1], sys.argv[2]
d = json.load(open('job_tetramer_195.json'))
d['yamlFile'] = os.environ['TAMARIND_USER'] + '/' + y
d['numSamples'] = 100
json.dump(d, open(j, 'w'), indent=1)
PY
  $T --profile default --no-json validate boltz --input "$J" | tail -1
  $T --profile default --no-json submit boltz --input "$J" --name "korab_tet_${V}_100" | tail -1
done
