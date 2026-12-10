#!/bin/bash
# chain_surface.sh - the three engines the retired desktop node carried, one after another, at nice 15 and -j3
# (GOALS.md G26): OpenFOAM-14, then AdditiveFOAM (needs it), then ExaCA. A failed step is reported and the next independent one still runs (ExaCA needs neither).
cd "$(dirname "$0")"
export JOBS="${JOBS:-3}"
bad=0; skip_foam=0
for s in openfoam14.sh additivefoam.sh exaca.sh; do
  [ "$s" = additivefoam.sh ] && [ $skip_foam = 1 ] && { echo "=== SKIPPED $s (OpenFOAM failed)"; continue; }
  echo "=== $(date -Is) $s"
  nice -n 15 bash "./$s" || { echo "=== FAILED $s"; bad=1; [ "$s" = openfoam14.sh ] && skip_foam=1; }
done
echo "=== $(date -Is) chain done, failures: $bad"; exit $bad
