#!/usr/bin/env bash
# Strong scaling for DEM benchmark (OpenMP). Run next to dem_sim binary.
# (Avoid "set -o pipefail" and keep LF line endings — some cluster shells choke on CRLF or old bash.)
set -e

OUT_DIR="${OUT_DIR:-results}"
mkdir -p "$OUT_DIR"

PARTICLES="${PARTICLES:-1500}"
STEPS="${STEPS:-800}"
REPEATS="${REPEATS:-4}"
THREAD_LIST="${THREAD_LIST:-1 2 4 8 16 32}"

CSV="${OUT_DIR}/dem_strong_scaling.csv"
echo "threads,seconds_mean" > "$CSV"

for T in $THREAD_LIST; do
  export OMP_NUM_THREADS="$T"
  export OMP_PROC_BIND="${OMP_PROC_BIND:-spread}"
  export OMP_PLACES="${OMP_PLACES:-cores}"
  echo "=== OMP_NUM_THREADS=$T ==="
  ./dem_sim --mode benchmark --particles "$PARTICLES" --steps "$STEPS" --repeats "$REPEATS" --csv | tee -a "$CSV"
done

echo "Wrote $CSV"
